#include "pch.h"
#include "crystal_embedding.h"
#include "crystal_energies.h"
#include "gaussian_atom.h"
#include "SALTED_predictor.h"
#include "basis_set.h"
#include "options.h"
#include "tshb_block.h"
#include <bite/density_fitting.hpp>
#include <dusk/d4.hpp>

namespace {
	//image of central atom parent under operation op at x; w shares a position between the images that all put an atom there
	struct image_atom { int parent, op; d3 x; double w; bool close; };

	vec2 cartesian_rotation(const crystal_energies::symop& op, const vec2& M, const vec2& Mi)
	{
		vec2 R(3, vec(3, 0.0));
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				for (int k = 0; k < 3; k++)
					for (int l = 0; l < 3; l++) R[i][j] += M[i][k] * op.rot[k][l] * Mi[l][j];
		return R;
	}

	d3 mul(const vec2& A, const d3& x)
	{
		return { A[0][0] * x[0] + A[0][1] * x[1] + A[0][2] * x[2], A[1][0] * x[0] + A[1][1] * x[1] + A[1][2] * x[2], A[2][0] * x[0] + A[2][1] * x[1] + A[2][2] * x[2] };
	}

	double dist2(const d3& a, const d3& b) { return (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]); }

	//1 / number of images that put an atom on the position of atom a: below 1 on special positions and for grown atoms. source: the operation and the atom that
	//give atom a its density. With only part of the symmetry copies in an SCF, equivalent atoms differ: the one with the most atoms around it knows its partners
	vec site_weights(const std::vector<crystal_energies::symop>& ops, const vec2& M, const vec2& Mi, const std::vector<bite::Atom>& at, std::vector<std::pair<int, int>>& source)
	{
		vec w(at.size()), around(at.size(), 0.0);
		for (int a = 0; a < static_cast<int>(at.size()); a++)
			for (int b = 0; b < static_cast<int>(at.size()); b++)
				if (a != b) around[a] += std::pow(dist2(at[a].position, at[b].position), -3);
		source.resize(at.size());
		for (int a = 0; a < static_cast<int>(at.size()); a++) {
			const d3 fa = mul(Mi, at[a].position);
			int n = 0;
			double best = 0.0;
			for (int s = 0; s < static_cast<int>(ops.size()); s++)
				for (int b = 0; b < static_cast<int>(at.size()); b++) {
					if (at[b].Z != at[a].Z) continue;
					const d3 fb = mul(Mi, at[b].position);
					d3 d;
					for (int x = 0; x < 3; x++) {
						d[x] = ops[s].rot[x][0] * fb[0] + ops[s].rot[x][1] * fb[1] + ops[s].rot[x][2] * fb[2] + ops[s].trans[x] - fa[x];
						d[x] -= std::round(d[x]);
					}
					if (dist2(mul(M, d), d3{ 0, 0, 0 }) >= 0.04) continue;
					n++;
					if (around[b] > best * (1.0 + 1e-4)) best = around[b], source[a] = { s, b };
				}
			w[a] = 1.0 / n;
		}
		return w;
	}

	//Operations that send the whole central molecule to the same atoms (up to a lattice translation) as an earlier one are left out;
	//w becomes the share of a position per image that is left
	ivec distinct_images(const std::vector<crystal_energies::symop>& ops, const vec2& M, const vec2& Mi, const std::vector<bite::Atom>& at, vec& w)
	{
		const int na = static_cast<int>(at.size());
		ivec kept;
		std::vector<std::vector<d3>> f(ops.size(), std::vector<d3>(na));
		for (int s = 0; s < static_cast<int>(ops.size()); s++) {
			for (int a = 0; a < na; a++) {
				const d3 x = mul(Mi, at[a].position);
				for (int i = 0; i < 3; i++) f[s][a][i] = ops[s].rot[i][0] * x[0] + ops[s].rot[i][1] * x[1] + ops[s].rot[i][2] * x[2] + ops[s].trans[i];
			}
			const auto same = [&](const int k) {
				d3 n{ 0, 0, 0 };
				for (int a = 0; a < na; a++)
					for (int i = 0; i < 3; i++) n[i] += (f[s][a][i] - f[k][a][i]) / na;
				for (int i = 0; i < 3; i++) n[i] = std::round(n[i]);
				for (int a = 0; a < na; a++)
					if (std::none_of(f[k].begin(), f[k].end(), [&](const d3& g) { return dist2(mul(M, { f[s][a][0] - g[0] - n[0], f[s][a][1] - g[1] - n[1], f[s][a][2] - g[2] - n[2] }), d3{ 0, 0, 0 }) < 0.04; })) return false;
				return true;
			};
			if (std::none_of(kept.begin(), kept.end(), same)) kept.push_back(s);
		}
		for (int a = 0; a < na; a++) w[a] *= static_cast<double>(ops.size()) / kept.size();
		return kept;
	}

	//Every atom of the crystal whose image has its centroid within cutoff of the centroid c0, the first nc atoms (the molecule of the SCF) left out. The weight falls linearly over
	//the outer half, the mean of spheres of these radii, without the jumps of a single one; cutoff grows where that half would reach close atoms
	std::vector<image_atom> crystal_atoms(const ivec& kept, const std::vector<vec2>& R, const std::vector<crystal_energies::symop>& ops, const vec2& M, const vec2& Mi,
		const std::vector<bite::Atom>& at, const vec& w, const d3& c0, const int nc, const double radius, double cutoff)
	{
		std::vector<image_atom> out;
		const int na = static_cast<int>(at.size());
		for (int a = 0; a < na; a++) cutoff = std::max(cutoff, 2.0 * (radius + 2.0 * std::sqrt(dist2(at[a].position, c0))));
		for (int o = 0; o < static_cast<int>(kept.size()); o++) {
			const int s = kept[o];
			const d3 t0 = mul(M, { ops[s].trans[0], ops[s].trans[1], ops[s].trans[2] }), c = mul(R[s], c0), f = mul(Mi, { c[0] + t0[0] - c0[0], c[1] + t0[1] - c0[1], c[2] + t0[2] - c0[2] });
			int lo[3], hi[3];
			for (int x = 0; x < 3; x++) {
				const double r = cutoff * std::sqrt(Mi[x][0] * Mi[x][0] + Mi[x][1] * Mi[x][1] + Mi[x][2] * Mi[x][2]);
				lo[x] = static_cast<int>(std::ceil(-f[x] - r)), hi[x] = static_cast<int>(std::floor(-f[x] + r));
			}
			for (int i = lo[0]; i <= hi[0]; i++)
				for (int j = lo[1]; j <= hi[1]; j++)
					for (int k = lo[2]; k <= hi[2]; k++) {
						const d3 n = mul(M, { double(i), double(j), double(k) }), t{ t0[0] + n[0], t0[1] + n[1], t0[2] + n[2] };
						const double dc = std::sqrt(dist2({ c[0] + t[0], c[1] + t[1], c[2] + t[2] }, c0));
						if (dc >= cutoff) continue;
						for (int b = 0; b < na; b++) {
							d3 x = mul(R[s], at[b].position);
							for (int y = 0; y < 3; y++) x[y] += t[y];
							double d2 = DBL_MAX;
							for (int a = 0; a < nc; a++) d2 = std::min(d2, dist2(x, at[a].position));
							if (d2 > 0.04) out.push_back({ b, s, x, w[b] * std::min(1.0, 2.0 - 2.0 * dc / cutoff), d2 < radius * radius });
						}
					}
		}
		return out;
	}

	//One atom's density: shells (the centre is set where they are used), coefficients, and the nuclear charge they belong to
	struct atom_density { std::vector<bite::Shell> shells; vec c; double Z = 0.0; };

	//net charge q and dipole (x, y, z, pointing to plus) of an atom, a.u.
	std::array<double, 4> charge_and_dipole(const atom_density& d)
	{
		std::array<double, 4> q{ d.Z, 0.0, 0.0, 0.0 };
		for (int s = 0, k = 0; s < static_cast<int>(d.shells.size()); k += 2 * d.shells[s].l + 1, s++)
			for (int p = 0; p < static_cast<int>(d.shells[s].exponents.size()) && d.shells[s].l < 2; p++) {
				const int l = d.shells[s].l;
				const double I = d.shells[s].coefficients[p] * std::tgamma(l + 1.5) / (2.0 * std::pow(d.shells[s].exponents[p], l + 1.5)) * std::sqrt(constants::FOUR_PI / (2 * l + 1));
				if (l == 0) q[0] -= I * d.c[k];
				else q[1] -= I * d.c[k + 2], q[2] -= I * d.c[k], q[3] -= I * d.c[k + 1];
			}
		return q;
	}

	//number of the molecule of every atom, by bonds: the lowest atom in it
	ivec molecules(const std::vector<bite::Atom>& at)
	{
		ivec m(at.size());
		std::iota(m.begin(), m.end(), 0);
		for (int a = 0; a < static_cast<int>(at.size()); a++)
			for (int b = 0; b < a; b++)
				if (m[a] != m[b] && dist2(at[a].position, at[b].position) < std::pow(constants::ang2bohr(constants::covalent_radii[at[a].Z] + constants::covalent_radii[at[b].Z] + 0.25), 2))
					std::replace(m.begin(), m.end(), std::max(m[a], m[b]), int(std::min(m[a], m[b])));
		return m;
	}

	std::vector<atom_density> split_atoms(const std::vector<atom>& atoms, const vec& c, const int n)
	{
		const aux_density_table t(atoms);
		std::vector<atom_density> d(n);
		for (int a = 0; a < n; a++) {
			d[a].Z = t.Z[a];
			for (int s = t.sh_start[a]; s < t.sh_start[a + 1]; s++) {
				d[a].shells.push_back({ t.sh_l[s], {}, vec(t.pr_exp.begin() + t.pr_start[s], t.pr_exp.begin() + t.pr_start[s + 1]), vec(t.pr_norm.begin() + t.pr_start[s], t.pr_norm.begin() + t.pr_start[s + 1]) });
				for (int m = 0; m < 2 * t.sh_l[s] + 1; m++) d[a].c.push_back(c.empty() ? 0.0 : c[t.coef_off[s] + m]);
			}
		}
		return d;
	}

	//SALTED densities of the atoms at, predicted in the cluster of the atoms env around them; the atoms with a weight w carry the charge Q together
	std::vector<atom_density> predict(const embedding_task& task, const std::vector<bite::Atom>& at, const std::vector<image_atom>& env, const vec& w, const double Q, std::ostream& log)
	{
		options opt;
		opt.SALTED = true;
		opt.salted_model_dir = task.source;
		opt.salted_model_dirs = { task.source };
		WFN cluster(e_origin::NOT_YET_DEFINED);
		vec scope;
		std::vector<d3> placed;
		const int na = static_cast<int>(at.size());
		const auto add = [&](const int Z, const d3& x, const double s) {
			cluster.push_back_atom(constants::atnr2letter(Z) + std::to_string(placed.size() + 1), x[0], x[1], x[2], Z);
			placed.push_back(x), scope.push_back(s);
		};
		for (int a = 0; a < na; a++) add(at[a].Z, at[a].position, w[a]);
		for (int i = 0; i < static_cast<int>(env.size()); i++)
			if (env[i].close && (env[i].w > 0.99 || std::none_of(placed.begin(), placed.end(), [&](const d3& p) { return dist2(p, env[i].x) < 0.04; })))
				add(at[env[i].parent].Z, env[i].x, 0.0);
		SALTEDPredictor SP(cluster, opt);
		if (!SP.basis_set_loaded()) load_basis_into_WFN(SP.wavy, BasisSetLibrary::get_basis_set(SP.get_dfbasis_name()));
		SP.set_charge_scope(scope);
		vec c = SP.gen_SALTED_densities();
		//the predictor drops atoms it has no model or no neighbours for; at the rim of the cluster that is harmless
		bool whole = SP.wavy.get_ncen() >= na;
		for (int a = 0; whole && a < na; a++)
			whole = SP.wavy.get_atom_charge(a) == at[a].Z && dist2({ SP.wavy.get_atom_coordinate(a, 0), SP.wavy.get_atom_coordinate(a, 1), SP.wavy.get_atom_coordinate(a, 2) }, at[a].position) < 1e-12;
		err_checkf(whole, "embedding: the SALTED model does not cover every atom of the asymmetric unit", log);
		scope.resize(SP.wavy.get_ncen());  //zero beyond the asymmetric unit
		double n = -Q;
		for (int a = 0; a < na; a++) n += w[a] * (at[a].Z - SP.wavy.get_atom_ECP_electrons(a));
		SALTED_Utils::population_charge_correction(SP.wavy.get_atoms(), c, n, &scope);
		//a prediction shares the electrons between ions (0.8 for NH4+): each molecule takes the nearest whole charge where these add up to Q, the change evenly in
		//the s functions of 0.4 that carry the induced dipoles too
		std::vector<atom_density> d = split_atoms(SP.wavy.get_atoms(), c, na);
		const ivec mol = molecules(at);
		vec q(na, 0.0), size(na, 0.0);
		double sum = -Q;
		for (int a = 0; a < na; a++)
			if (w[a] != 0.0) q[mol[a]] += charge_and_dipole(d[a])[0], size[mol[a]] += 1.0;
		for (int a = 0; a < na; a++)
			if (w[a] != 0.0) sum += w[a] * std::round(q[mol[a]]) / size[mol[a]];
		for (int a = 0; a < na && std::abs(sum) < 1e-6; a++)
			if (w[a] != 0.0) d[a].shells.push_back({ 0, {}, { 0.4 }, { 1.0 } }), d[a].c.push_back((q[mol[a]] - std::round(q[mol[a]])) / size[mol[a]] * std::sqrt(constants::FOUR_PI) * std::pow(0.4 / constants::PI, 1.5));
		log << "  prediction of " << na << " atoms in a cluster of " << SP.wavy.get_ncen() << "\n";
		return d;
	}

	//The file an earlier cycle wrote, beside the input or in the cwd, where Olex2 keeps what it takes out of Wfn_job
	std::filesystem::path cycle_file(const std::filesystem::path& f) { return std::filesystem::exists(f) ? f : f.filename(); }

	//Densities of the atoms at[a0..a1) from the .tshb an earlier cycle wrote (add_cycle_density). Empty when there is no file or its elements, their order
	//or their places (1 bohr) are not these
	std::vector<atom_density> read_cycle_density(const std::filesystem::path& file, const std::vector<bite::Atom>& at, const int a0, const int a1, std::ostream& log)
	{
		const std::filesystem::path f = cycle_file(file);
		if (!std::filesystem::exists(f)) return {};
		const tshb_block b(f);
		const double au = constants::ang2bohr(1.0);
		std::vector<atom_density> d(a1 - a0);
		bool same = static_cast<int>(b.scatterer_size()) == a1 - a0;
		for (int a = 0; same && a < a1 - a0; a++) {
			const tshb_record& t = b.get_record(a);
			d3 x{ DBL_MAX, 0, 0 };
			std::istringstream(t.label.substr(t.label.find(' ') + 1)) >> x[0] >> x[1] >> x[2];
			same = t.Z == at[a0 + a].Z && dist2(x, at[a0 + a].position) < 1.0;
			d[a].Z = t.Z;
			for (int i = 0; i < static_cast<int>(t.f_terms.size()); i++) d[a].Z -= t.f_terms[i][0];
			for (int s = 0; s < static_cast<int>(t.shells.size()); s++) {
				d[a].shells.push_back({ t.shells[s].l, {}, { t.shells[s].alpha / (au * au) }, { std::pow(au, -(t.shells[s].l + 3)) } });
				d[a].c.insert(d[a].c.end(), t.shells[s].c.begin(), t.shells[s].c.end());
			}
		}
		log << "  " << f.string() << (same ? ": density of the previous cycle\n" : " belongs to other atoms and is not used\n");
		if (!same) d.clear();
		return d;
	}

	double potential(const std::vector<bite::Shell>& s, const double* c, const d3& x)
	{
		double p = 0.0;
		for (int i = 0, k = 0; i < static_cast<int>(s.size()); i++) {
			const double d[3] = { x[0] - s[i].center[0], x[1] - s[i].center[1], x[2] - s[i].center[2] };
			for (int m = -s[i].l; m <= s[i].l; m++, k++)
				if (c[k] != 0.0)
					for (int e = 0; e < static_cast<int>(s[i].exponents.size()); e++) p += c[k] * DensityFitting::aux_potential(s[i].exponents[e], s[i].coefficients[e], s[i].l, m, d);
		}
		return p;
	}

	bite::Basis raw_basis(const std::vector<bite::Shell>& s) { return bite::Basis(s, bite::Angular::Spherical, bite::Normalization::Raw); }

	//The crystal around the molecule of an SCF, linear in the coefficients c of the central atoms: V = V_nuc + sum c_P (mn|P)
	class crystal_field : public dusk::Perturbation
	{
	public:
		crystal_field(const embedding_task& task, const dusk::SCF& scf, std::ostream& log);
		double evaluate(const dusk::Matrix& D, dusk::Matrix& F) override
		{
			if (!fit) {
				F = V;
				return std::inner_product(V.a.begin(), V.a.end(), D.a.begin(), e0);
			}
			//the crystal's density is this one: U = (D V[D] + E_nuc[D]) / 2 per molecule, whose derivative is V[D]. The crystal follows once a multipole
			//of an atom has moved by 5e-3 a.u.
			const vec c = completed(fit->fit(orb, D.a));
			const vec2 q = moments(c);
			double change = q_old.empty() ? 1.0 : 0.0;
			for (int a = 0; a < static_cast<int>(q_old.size()); a++)
				for (int m = 0; m < 9; m++) change = std::max(change, std::abs(q[a][m] - q_old[a][m]));
			if (change > 5e-3) build(c), q_old = q;
			F = V;
			return 0.5 * std::inner_product(V.a.begin(), V.a.end(), D.a.begin(), e0);
		}
	private:
		const bite::Basis& orb;
		bite::ExecOptions exec;
		int na, nc, nbf;  //atoms of the asymmetric unit, of which the first nc are the molecule of the SCF
		double repulsion;
		d3 c0{ 0, 0, 0 }, E{ 0, 0, 0 };
		std::vector<d3> x;
		std::vector<vec2> R;
		std::map<std::pair<int, int>, vec2> Y;
		std::vector<std::pair<int, int>> source;
		vec site, Z, Z_aux, V_nuc, r1;
		vec2 q_old;
		std::vector<image_atom> env;
		std::vector<bite::Shell> own, shells, distant;
		ivec own_start;
		double e_nuc = 0.0, e0 = 0.0, per_volume = 0.0;
		dusk::Matrix V;
		std::unique_ptr<bite::DensityFitter> fit;
		void rotated(const int op, const int l, const double* c, const double f, double* out) const
		{
			const vec2& d = Y.at({ op, l });
			for (int i = 0; i < 2 * l + 1; i++)
				for (int j = 0; j < 2 * l + 1; j++) out[i] += f * d[i][j] * c[j];
		}
		vec2 moments(const vec& c) const;
		vec completed(const vec& c) const;
		void polarise(std::vector<atom_density>& d, const vec& missing, const std::vector<image_atom>& around, const std::vector<bite::Atom>& at, std::ostream& log) const;
		void add_distant(const vec2& q);
		double nuclear_energy(const std::vector<bite::Shell>& s, const vec& c) const;
		void build(const vec& c);
	};

	//electrons' multipoles q_lm (Racah) of every central atom to l = 2, its nucleus in q_00
	vec2 crystal_field::moments(const vec& c) const
	{
		vec2 q(na, vec(9, 0.0));
		for (int a = 0, k = 0; a < na; a++) {
			for (int s = own_start[a]; s < own_start[a + 1]; s++) {
				const int l = own[s].l;
				double I = 0.0;
				for (int p = 0; p < static_cast<int>(own[s].exponents.size()); p++) I += own[s].coefficients[p] * std::tgamma(l + 1.5) / (2.0 * std::pow(own[s].exponents[p], l + 1.5));
				for (int m = 0; m < 2 * l + 1; m++, k++)
					if (l < 3) q[a][l * l + m] += std::sqrt(constants::FOUR_PI / (2 * l + 1)) * I * c[k];
			}
			q[a][0] -= Z_aux[a];
		}
		return q;
	}

	//Every atom takes the coefficients of its source, and what is missing to a neutral asymmetric unit goes evenly into the most diffuse s functions
	vec crystal_field::completed(const vec& c) const
	{
		ivec first(own.size() + 1, 0);
		for (int s = 0; s < static_cast<int>(own.size()); s++) first[s + 1] = first[s] + 2 * own[s].l + 1;
		vec out(c.size(), 0.0);
		for (int a = 0; a < na; a++) {
			const int b = source[a].second;
			const bool same = own_start[b + 1] - own_start[b] == own_start[a + 1] - own_start[a] && first[own_start[b + 1]] - first[own_start[b]] == first[own_start[a + 1]] - first[own_start[a]];
			for (int s = own_start[a]; s < own_start[a + 1]; s++)
				if (same) rotated(source[a].first, own[s].l, c.data() + first[own_start[b] + s - own_start[a]], 1.0, out.data() + first[s]);
				else std::copy(c.begin() + first[s], c.begin() + first[s + 1], out.begin() + first[s]);
		}
		const vec2 q = moments(out);
		double net = 0.0, n = 0.0;
		for (int a = 0; a < na; a++) net -= site[a] * q[a][0], n += site[a];
		for (int a = 0; a < na; a++) {
			int k = -1;
			for (int s = own_start[a]; s < own_start[a + 1]; s++)
				if (own[s].l == 0 && (k < 0 || own[s].exponents.back() < own[k].exponents.back())) k = s;
			double I = 0.0;
			for (int p = 0; p < static_cast<int>(own[k].exponents.size()); p++) I += own[k].coefficients[p] * std::pow(constants::PI / own[k].exponents[p], 1.5) / std::sqrt(constants::FOUR_PI);
			out[first[k]] += net / n / I;
		}
		return out;
	}

	//Dipoles that the field of the other molecules induces on the atoms, from D4 polarisabilities (the charge- and coordination-scaled C6 in the
	//London formula, excitation energy 0.58 Hartree) coupled among themselves through the crystal, Thole's exponential damping (0.39). They go on top of the
	//prediction as a p shell with exponent 0.4
	void crystal_field::polarise(std::vector<atom_density>& d, const vec& missing, const std::vector<image_atom>& around, const std::vector<bite::Atom>& at, std::ostream& log) const
	{
		dusk::Molecule mol;
		mol.atoms = at;
		const std::vector<double> c6 = dusk::d4_dispersion(mol, dusk::d4_parameters("pbe0")).c6;
		const int n = 3 * na;
		vec alpha(na), A(static_cast<size_t>(n) * n, 0.0), mu(n, 0.0);
		std::vector<std::array<double, 4>> q(na);
		const ivec molecule = molecules(at);
		for (int a = 0; a < na; a++) alpha[a] = std::sqrt(4.0 * c6[a * na + a] / (3.0 * 0.58)), q[a] = charge_and_dipole(d[a]);
		//field at a of the charge and dipole of b at y, turned by T, and the coupling of the induced dipoles
		const auto pair = [&](const int a, const int b, const d3& y, const vec2& T, const double w, const bool permanent) {
			const d3 r{ x[a][0] - y[0], x[a][1] - y[1], x[a][2] - y[2] };
			const double r1 = std::sqrt(dist2(x[a], y)), u = 0.39 * r1 * r1 * r1 / std::sqrt(alpha[a] * alpha[b]), e = std::exp(-u);
			const double f3 = w * (1.0 - e) / std::pow(r1, 3), f5 = 3.0 * w * (1.0 - (1.0 + u) * e) / std::pow(r1, 5);
			for (int i = 0; i < 3; i++) {
				if (permanent) mu[3 * a + i] += f3 * q[b][0] * r[i];
				for (int k = 0; k < 3; k++) {
					double t = 0.0;
					for (int j = 0; j < 3; j++) t += (f5 * r[i] * r[j] - (i == j ? f3 : 0.0)) * T[j][k];
					A[(3 * a + i) * n + 3 * b + k] -= t;
					if (permanent) mu[3 * a + i] += t * q[b][1 + k];
				}
			}
		};
		const vec2 one = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
#pragma omp parallel for schedule(dynamic)
		for (int a = 0; a < na; a++) {
			for (int b = 0; b < na; b++)
				if (a != b) pair(a, b, x[b], one, 1.0, molecule[a] != molecule[b]);
			for (int i = 0; i < static_cast<int>(around.size()); i++) pair(a, around[i].parent, around[i].x, R[around[i].op], around[i].w, true);
			for (int i = 0; i < 3; i++) {
				for (int b = 0; b < na; b++)
					for (int k = 0; k < 3; k++)
						for (int s = 0; s < static_cast<int>(R.size()); s++) {
							const double P = constants::FOUR_PI / 3.0 * per_volume * site[b] * R[s][i][k];
							mu[3 * a + i] += P * (q[b][0] * (x[b][k] - c0[k]) + q[b][1 + k]), A[(3 * a + i) * n + 3 * b + k] -= P;
						}
				const double p = missing[a] != 0.0 ? alpha[a] : 0.0;
				for (int b = 0; b < n; b++) A[(3 * a + i) * n + b] *= p;
				A[(3 * a + i) * n + 3 * a + i] += 1.0, mu[3 * a + i] *= p;
			}
		}
		solve_linear_system(A, n, mu);
		d3 sum{ 0, 0, 0 };
		for (int a = 0; a < na; a++) {
			if (missing[a] == 0.0) continue;
			d[a].shells.push_back({ 1, {}, { 0.4 }, { 2.0 * std::pow(0.4, 2.5) / std::tgamma(2.5) / std::sqrt(constants::FOUR_PI / 3.0) } });
			for (int i = 0; i < 3; i++) d[a].c.push_back(-mu[3 * a + (i + 1) % 3]), sum[i] += mu[3 * a + i];
		}
		log << "  induced dipole of " << std::sqrt(dist2(sum, d3{ 0, 0, 0 })) << " a.u. added to the prediction\n";
	}

	//The distant atoms with the moments q, each a Gaussian per l with that moment, and the field 4 pi P / 3, which takes the sum over a sphere to the
	//tin-foil limit.
	void crystal_field::add_distant(const vec2& q)
	{
		if (!distant.empty()) {
			const bite::Basis aux = raw_basis(distant);
			vec c(aux.nbf(), 0.0);
			for (int i = 0, k = 0; i < static_cast<int>(env.size()); i++)
				for (int l = 0; l < 3 && !env[i].close; k += 2 * l + 1, l++) rotated(env[i].op, l, q[env[i].parent].data() + l * l, env[i].w, c.data() + k);
			const vec J = bite::contract_3c_coefficients(orb, aux, bite::FitMetric::Coulomb, c, exec);
			cblas_daxpy(nbf * nbf, 1.0, J.data(), 1, V.a.data(), 1);
			e0 -= nuclear_energy(distant, c);
		}
		d3 mu{ 0, 0, 0 };
		for (int a = 0; a < na; a++) {
			const double p[3] = { q[a][3], q[a][1], q[a][2] };
			for (int i = 0; i < 3; i++) mu[i] -= site[a] * (q[a][0] * (x[a][i] - c0[i]) + p[i]);
		}
		E = { 0, 0, 0 };
		for (int s = 0; s < static_cast<int>(R.size()); s++) {
			const d3 m = mul(R[s], mu);
			for (int i = 0; i < 3; i++) E[i] += constants::FOUR_PI / 3.0 * m[i] * per_volume;
		}
		for (int i = 0; i < 3; i++) {
			cblas_daxpy(nbf * nbf, E[i], r1.data() + static_cast<size_t>(i) * nbf * nbf, 1, V.a.data(), 1);
			for (int a = 0; a < nc; a++) e0 -= E[i] * Z[a] * (x[a][i] - c0[i]);
		}
	}

	//sum_A Z_A phi(R_A) of the shells s with the coefficients c, electrons counted positive
	double crystal_field::nuclear_energy(const std::vector<bite::Shell>& s, const vec& c) const
	{
		double e = 0.0;
#pragma omp parallel for reduction(+ : e)
		for (int a = 0; a < nc; a++) e += Z[a] * potential(s, c.data(), x[a]);
		return e;
	}

	void crystal_field::build(const vec& c)
	{
		V.a = V_nuc, e0 = e_nuc;
		if (!shells.empty()) {
			const bite::Basis aux = raw_basis(shells);
			vec c_env(aux.nbf(), 0.0);
			ivec first(na + 1, 0);
			for (int a = 0; a < na; a++) {
				first[a + 1] = first[a];
				for (int s = own_start[a]; s < own_start[a + 1]; s++) first[a + 1] += 2 * own[s].l + 1;
			}
			for (int i = 0, k = 0; i < static_cast<int>(env.size()); i++) {
				if (!env[i].close) continue;
				const int a = env[i].parent;
				for (int s = own_start[a], j = first[a]; s < own_start[a + 1]; s++) {
					rotated(env[i].op, own[s].l, c.data() + j, env[i].w, c_env.data() + k);
					j += 2 * own[s].l + 1, k += 2 * own[s].l + 1;
				}
			}
			const vec J = bite::contract_3c_coefficients(orb, aux, bite::FitMetric::Coulomb, c_env, exec);
			cblas_daxpy(nbf * nbf, 1.0, J.data(), 1, V.a.data(), 1);
			if (repulsion != 0.0) {
				const vec S = bite::contract_3c_coefficients(orb, aux, bite::FitMetric::Overlap, c_env, exec);
				cblas_daxpy(nbf * nbf, repulsion, S.data(), 1, V.a.data(), 1);
			}
			e0 -= nuclear_energy(shells, c_env);
		}
		add_distant(moments(c));
	}

	crystal_field::crystal_field(const embedding_task& task, const dusk::SCF& scf, std::ostream& log)
		: orb(scf.basis()), nc(static_cast<int>(scf.molecule().atoms.size())), nbf(static_cast<int>(scf.basis().nbf())), repulsion(task.repulsion), V(scf.basis().nbf(), scf.basis().nbf())
	{
		const auto t0 = std::chrono::steady_clock::now();
		const auto lap = [&t0]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
		std::vector<bite::Atom> at = scf.molecule().atoms;
		const bool charges = task.kind == "charges";
		exec.nthreads = scf.options().threads;
		log << "Crystal embedding (" << task.kind << ", " << task.source.string() << "), Pauli repulsion K = " << repulsion << " Hartree bohr^3 (provisional)\n";
		ivec species = { 0, nc };
		for (int i = 0; i < static_cast<int>(task.partners.size()); i++) {
			const std::vector<bite::Atom> p = dusk::read_xyz(task.partners[i]).atoms;
			at.insert(at.end(), p.begin(), p.end()), species.push_back(static_cast<int>(at.size()));
		}
		na = static_cast<int>(at.size());
		const cell uc(task.cif, log, false, true);  //true: keep operations whose rotations repeat, as glide planes do after an inversion
		const std::vector<crystal_energies::symop> ops = crystal_energies::symops(uc);
		const vec2 M = crystal_energies::cell_matrix(uc), Mi = crystal_energies::inverse3(M);
		for (int s = 0; s < static_cast<int>(ops.size()); s++) R.push_back(cartesian_rotation(ops[s], M, Mi));
		for (int a = 0; a < na; a++) {
			x.push_back(at[a].position);
			if (a < nc) Z.push_back(scf.molecule().z_eff(a));
			for (int i = 0; i < 3; i++) c0[i] += x[a][i] / na;
		}
		per_volume = std::abs(Mi[0][0] * (Mi[1][1] * Mi[2][2] - Mi[1][2] * Mi[2][1]) - Mi[0][1] * (Mi[1][0] * Mi[2][2] - Mi[1][2] * Mi[2][0]) + Mi[0][2] * (Mi[1][0] * Mi[2][1] - Mi[1][1] * Mi[2][0]));
		site = site_weights(ops, M, Mi, at, source);
		vec w = site;
		const ivec kept = distinct_images(ops, M, Mi, at, w);
		const double radius = constants::ang2bohr(task.radius);
		env = crystal_atoms(kept, R, ops, M, Mi, at, w, c0, nc, charges ? 0.0 : radius, constants::ang2bohr(task.cutoff));
		r1 = bite::multipole(orb, c0, 1, exec);
		vec c;
		vec2 q(na, vec(9, 0.0));
		own_start.assign(na + 1, 0);
		if (charges) {
			std::ifstream f(task.source);
			for (int a = 0; a < na; a++) {
				err_checkf(static_cast<bool>(f >> q[a][0]), "embedding: " + task.source.string() + " needs one charge per atom", log);
				q[a][0] *= -1.0;
			}
		}
		else {
			std::vector<atom_density> d(na);
			vec missing = site;
			double Q = 0.0;
			for (int i = 0; task.cycle && i + 1 < static_cast<int>(species.size()); i++) {
				const std::vector<atom_density> f = read_cycle_density(i == 0 ? task.density : std::filesystem::path(task.partners[i - 1]).replace_extension(".owf.tshb"), at, species[i], species[i + 1], log);
				for (int a = 0; a < static_cast<int>(f.size()); a++) d[species[i] + a] = f[a], Q -= site[species[i] + a] * charge_and_dipole(f[a])[0], missing[species[i] + a] = 0.0;
			}
			const bool known = std::all_of(missing.begin(), missing.end(), [](const double m) { return m == 0.0; });
			if (!known && task.kind == "self") {
				err_checkf(species.size() == 2, "embedding = \"self\" cannot start a crystal of several molecules; give the first cycle a SALTED model", log);
				WFN aux(e_origin::NOT_YET_DEFINED);
				for (int a = 0; a < na; a++) aux.push_back_atom(constants::atnr2letter(at[a].Z), x[a][0], x[a][1], x[a][2], at[a].Z);
				load_basis_into_WFN(aux, BasisSetLibrary::get_basis_set(task.source.string()));
				d = split_atoms(aux.get_atoms(), {}, na);
				for (int a = 0; a < na; a++) d[a].Z = Z[a];
			}
			else if (!known) {
				const std::vector<image_atom> around = crystal_atoms(kept, R, ops, M, Mi, at, w, c0, na, radius, constants::ang2bohr(task.cutoff));
				const std::vector<atom_density> f = predict(task, at, around, missing, Q, log);
				for (int a = 0; a < na; a++)
					if (missing[a] != 0.0) d[a] = f[a];
				const double t_predict = lap();
				if (task.response) {
					polarise(d, missing, around, at, log);
					log << "  induced dipoles in " << std::fixed << std::setprecision(3) << lap() - t_predict << " s" << std::defaultfloat << "\n";
				}
			}
			for (int a = 0; a < na; a++) {
				Z_aux.push_back(d[a].Z), own_start[a + 1] = own_start[a] + static_cast<int>(d[a].shells.size());
				for (int s = 0; s < static_cast<int>(d[a].shells.size()); s++) own.push_back(d[a].shells[s]), own.back().center = x[a];
				c.insert(c.end(), d[a].c.begin(), d[a].c.end());
			}
			if (!known && task.kind == "self") {
				bite::FitOptions o;
				o.exec = exec, o.conserve_charge = true;
				fit = std::make_unique<bite::DensityFitter>(raw_basis(own), o);
			}
			else q = moments(c);
		}
		//with grown atoms the density of an SCF need not add up to a neutral asymmetric unit (completed), without them it has to
		const bool grown = std::any_of(site.begin(), site.end(), [](const double w) { return w < 0.999; });
		double net = fit ? scf.molecule().charge : 0.0;
		for (int a = 0; a < na && !fit; a++) net -= site[a] * q[a][0];
		err_checkf(std::abs(net) < (grown && !charges ? 0.6 : 1e-2), "embedding: the asymmetric unit carries a charge of " + std::to_string(net) + "; the molecule (and embedding_partners) have to hold all its atoms", log);
		int lmax = 2, n_close = 0;
		for (int s = 0; s < static_cast<int>(own.size()); s++) lmax = std::max(lmax, own[s].l);
		for (int s = 0; s < static_cast<int>(R.size()); s++)
			for (int l = 0; l <= lmax; l++) Y[{ s, l }] = crystal_energies::real_sh_rotation(l, R[s]);
		if (!charges && !fit) c = completed(c);
		const double t_density = lap();
		const double exponent = charges ? 1e8 : 1.0;
		std::vector<bite::PointCharge> nuclei;
		for (int i = 0; i < static_cast<int>(env.size()); i++) {
			for (int l = 0; l < 3 && !env[i].close; l++)
				distant.push_back({ l, env[i].x, { exponent }, { 2.0 * std::pow(exponent, l + 1.5) / std::tgamma(l + 1.5) / std::sqrt(constants::FOUR_PI / (2 * l + 1)) } });
			if (!env[i].close) continue;
			const int a = env[i].parent;
			for (int s = own_start[a]; s < own_start[a + 1]; s++) shells.push_back(own[s]), shells.back().center = env[i].x;
			nuclei.push_back({ env[i].w * Z_aux[a], env[i].x }), n_close++;
			for (int b = 0; b < nc; b++) e_nuc += Z[b] * nuclei.back().charge / std::sqrt(dist2(x[b], env[i].x));
		}
		V_nuc = nuclei.empty() ? vec(static_cast<size_t>(nbf) * nbf, 0.0) : bite::nuclear(orb, nuclei, exec);
		if (charges) V.a = V_nuc, add_distant(q);
		else if (!fit) build(c);
		log << "  " << n_close << " atoms with their density, " << env.size() - n_close << " as multipoles; field to the tin-foil limit " << E[0] << " " << E[1] << " " << E[2] << " a.u.\n  density " << std::fixed << std::setprecision(2) << t_density
			<< " s, field " << lap() - t_density << " s" << std::defaultfloat << std::endl;
	}
}

void add_crystal_embedding(const embedding_task& task, dusk::SCF& scf, std::ostream& log)
{
	scf.add_perturbation(std::make_shared<crystal_field>(task, scf, log));
}

void write_cycle_density(const embedding_task& task, const dusk::SCF& scf, const dusk::Matrix& D, const std::string& basis, std::ostream& log)
{
	const std::vector<bite::Atom>& at = scf.molecule().atoms;
	const int na = static_cast<int>(at.size());
	WFN aux(e_origin::NOT_YET_DEFINED);
	for (int a = 0; a < na; a++) aux.push_back_atom(constants::atnr2letter(at[a].Z), at[a].position[0], at[a].position[1], at[a].position[2], at[a].Z);
	load_basis_into_WFN(aux, BasisSetLibrary::get_basis_set(basis));
	std::vector<bite::Shell> shells;
	const std::vector<atom_density> d = split_atoms(aux.get_atoms(), {}, na);
	for (int a = 0; a < na; a++)
		for (int s = 0; s < static_cast<int>(d[a].shells.size()); s++) shells.push_back(d[a].shells[s]), shells.back().center = at[a].position;
	bite::FitOptions o;
	o.exec.nthreads = scf.options().threads, o.conserve_charge = true;
	const vec c = bite::DensityFitter(raw_basis(shells), o).fit(scf.basis(), D.a);
	ScattererLabels keys;
	svec labels(na);
	ivec all(na);
	for (int a = 0; a < na; a++) {
		std::ostringstream l;
		l << constants::atnr2letter(at[a].Z) << std::fixed << std::setprecision(5) << " " << at[a].position[0] << " " << at[a].position[1] << " " << at[a].position[2];
		labels[a] = l.str(), all[a] = a;
		keys.push_back(labels[a]);
		aux.set_atom_ECP_electrons(a, at[a].Z - static_cast<int>(std::lround(scf.molecule().z_eff(a))));
	}
	Gaussian_Molecule(aux, c).tshb(labels, keys, all, aux, 0, false).write(task.density);
	log << "Density for the next cycle in " << task.density.string() << std::endl;
}
