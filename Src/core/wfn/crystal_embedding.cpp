#include "pch.h"
#include "crystal_embedding.h"
#include "crystal_energies.h"
#include "gaussian_atom.h"
#include "SALTED_predictor.h"
#include "basis_set.h"
#include "options.h"
#include <bite/density_fitting.hpp>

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

	//1 / number of images that put an atom on the position of central atom a: below 1 on special positions and for grown atoms
	vec site_weights(const std::vector<crystal_energies::symop>& ops, const vec2& M, const vec2& Mi, const std::vector<bite::Atom>& at)
	{
		vec w(at.size());
		for (int a = 0; a < static_cast<int>(at.size()); a++) {
			const d3 fa = mul(Mi, at[a].position);
			int n = 0;
			for (int s = 0; s < static_cast<int>(ops.size()); s++)
				for (int b = 0; b < static_cast<int>(at.size()); b++) {
					if (at[b].Z != at[a].Z) continue;
					const d3 fb = mul(Mi, at[b].position);
					d3 d;
					for (int x = 0; x < 3; x++) {
						d[x] = ops[s].rot[x][0] * fb[0] + ops[s].rot[x][1] * fb[1] + ops[s].rot[x][2] * fb[2] + ops[s].trans[x] - fa[x];
						d[x] -= std::round(d[x]);
					}
					if (dist2(mul(M, d), d3{ 0, 0, 0 }) < 0.04) n++;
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

	//Every atom of the crystal whose image has its centroid within cutoff of the centroid c0, the central atoms left out. The weight falls linearly over
	//the outer half, the mean of spheres of these radii, without the jumps of a single one; cutoff grows where that half would reach close atoms
	std::vector<image_atom> crystal_atoms(const ivec& kept, const std::vector<vec2>& R, const std::vector<crystal_energies::symop>& ops, const vec2& M, const vec2& Mi,
		const std::vector<bite::Atom>& at, const vec& w, const d3& c0, const double radius, double cutoff)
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
							for (int a = 0; a < na; a++) d2 = std::min(d2, dist2(x, at[a].position));
							if (d2 > 0.04) out.push_back({ b, s, x, w[b] * std::min(1.0, 2.0 - 2.0 * dc / cutoff), d2 < radius * radius });
						}
					}
		}
		return out;
	}

	//Coefficients of the central atoms, predicted in the cluster of all neighbour atoms within the radius of explicit densities
	Gaussian_Molecule predict(const embedding_task& task, const std::vector<bite::Atom>& at, const std::vector<image_atom>& env, const vec& w, std::ostream& log)
	{
		options opt;
		opt.SALTED = true;
		opt.salted_model_dir = task.source;
		opt.salted_model_dirs = { task.source };
		WFN cluster(e_origin::NOT_YET_DEFINED);
		vec scope;
		std::vector<d3> placed;
		const auto add = [&](const int Z, const d3& x, const double s) {
			cluster.push_back_atom(constants::atnr2letter(Z) + std::to_string(placed.size() + 1), x[0], x[1], x[2], Z);
			placed.push_back(x), scope.push_back(s);
		};
		for (int a = 0; a < static_cast<int>(at.size()); a++) add(at[a].Z, at[a].position, w[a]);
		for (int i = 0; i < static_cast<int>(env.size()); i++)
			if (env[i].close && (env[i].w > 0.99 || std::none_of(placed.begin(), placed.end(), [&](const d3& p) { return dist2(p, env[i].x) < 0.04; })))
				add(at[env[i].parent].Z, env[i].x, 0.0);
		SALTEDPredictor SP(cluster, opt);
		if (!SP.basis_set_loaded()) load_basis_into_WFN(SP.wavy, BasisSetLibrary::get_basis_set(SP.get_dfbasis_name()));
		SP.set_charge_scope(scope);
		vec c = SP.gen_SALTED_densities();
		//the predictor drops atoms it has no model or no neighbours for; at the rim of the cluster that is harmless
		bool whole = SP.wavy.get_ncen() >= static_cast<int>(at.size());
		for (int a = 0; whole && a < static_cast<int>(at.size()); a++)
			whole = SP.wavy.get_atom_charge(a) == at[a].Z && dist2({ SP.wavy.get_atom_coordinate(a, 0), SP.wavy.get_atom_coordinate(a, 1), SP.wavy.get_atom_coordinate(a, 2) }, at[a].position) < 1e-12;
		err_checkf(whole, "embedding: the SALTED model does not cover every atom of the central molecule", log);
		const aux_density_table all(SP.wavy.get_atoms());
		const std::vector<atom> atoms = SP.wavy.get_atoms();
		WFN centre(e_origin::NOT_YET_DEFINED);
		centre.set_atoms(std::vector<atom>(atoms.begin(), atoms.begin() + at.size()));
		centre.set_ncen(static_cast<int>(at.size()));
		if (at.size() < atoms.size()) c.resize(all.coef_off[all.sh_start[at.size()]]);
		log << "  prediction of " << at.size() << " central atoms in a cluster of " << atoms.size() << "\n";
		return Gaussian_Molecule(centre, c);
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
			//the crystal's density is this one: U = (D V[D] + E_nuc[D]) / 2 per molecule, whose derivative is V[D]
			build(fit->fit(orb, D.a));
			F = V;
			return 0.5 * std::inner_product(V.a.begin(), V.a.end(), D.a.begin(), e0);
		}
	private:
		const bite::Basis& orb;
		bite::ExecOptions exec;
		int na, nbf;
		double repulsion;
		d3 c0{ 0, 0, 0 }, E{ 0, 0, 0 };
		std::vector<d3> x;
		std::vector<vec2> R;
		std::map<std::pair<int, int>, vec2> Y;
		vec site, Z, Z_aux, V_nuc, V_far, r1;
		vec2 q_far;
		std::vector<image_atom> env;
		std::vector<bite::Shell> own, shells, distant;
		ivec own_start;
		double e_nuc = 0.0, e_far = 0.0, e0 = 0.0, per_volume = 0.0;
		dusk::Matrix V;
		std::unique_ptr<bite::DensityFitter> fit;
		void rotated(const int op, const int l, const double* c, const double f, double* out) const
		{
			const vec2& d = Y.at({ op, l });
			for (int i = 0; i < 2 * l + 1; i++)
				for (int j = 0; j < 2 * l + 1; j++) out[i] += f * d[i][j] * c[j];
		}
		vec2 moments(const vec& c) const;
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

	//The distant atoms with the moments q, each a Gaussian per l with that moment, and the field 4 pi P / 3, which takes the sum over a sphere to the
	//tin-foil limit. In a self-consistent crystal they follow the moments in steps of 5e-3 a.u.
	void crystal_field::add_distant(const vec2& q)
	{
		double change = q_far.empty() ? 1.0 : 0.0;
		for (int a = 0; a < static_cast<int>(q_far.size()); a++)
			for (int m = 0; m < 9; m++) change = std::max(change, std::abs(q[a][m] - q_far[a][m]));
		if (change > 5e-3) {
			q_far = q, e_far = 0.0;
			V_far.assign(static_cast<size_t>(nbf) * nbf, 0.0);
			if (!distant.empty()) {
				const bite::Basis aux = raw_basis(distant);
				vec c(aux.nbf(), 0.0);
				for (int i = 0, k = 0; i < static_cast<int>(env.size()); i++)
					for (int l = 0; l < 3 && !env[i].close; k += 2 * l + 1, l++) rotated(env[i].op, l, q[env[i].parent].data() + l * l, env[i].w, c.data() + k);
				V_far = bite::contract_3c_coefficients(orb, aux, bite::FitMetric::Coulomb, c, exec);
				e_far -= nuclear_energy(distant, c);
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
				cblas_daxpy(nbf * nbf, E[i], r1.data() + static_cast<size_t>(i) * nbf * nbf, 1, V_far.data(), 1);
				for (int a = 0; a < na; a++) e_far -= E[i] * Z[a] * (x[a][i] - c0[i]);
			}
		}
		cblas_daxpy(nbf * nbf, 1.0, V_far.data(), 1, V.a.data(), 1);
		e0 += e_far;
	}

	//sum_A Z_A phi(R_A) of the shells s with the coefficients c, electrons counted positive
	double crystal_field::nuclear_energy(const std::vector<bite::Shell>& s, const vec& c) const
	{
		double e = 0.0;
#pragma omp parallel for reduction(+ : e)
		for (int a = 0; a < na; a++) e += Z[a] * potential(s, c.data(), x[a]);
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
		: orb(scf.basis()), na(static_cast<int>(scf.molecule().atoms.size())), nbf(static_cast<int>(scf.basis().nbf())), repulsion(task.repulsion), V(scf.basis().nbf(), scf.basis().nbf())
	{
		const auto t0 = std::chrono::steady_clock::now();
		const auto lap = [&t0]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
		const std::vector<bite::Atom>& at = scf.molecule().atoms;
		const bool charges = task.kind == "charges", self = task.kind == "self";
		exec.nthreads = scf.options().threads;
		log << "Crystal embedding (" << task.kind << ", " << task.source.string() << ")\n";
		const cell uc(task.cif, log, false, true);  //true: keep operations whose rotations repeat, as glide planes do after an inversion
		const std::vector<crystal_energies::symop> ops = crystal_energies::symops(uc);
		const vec2 M = crystal_energies::cell_matrix(uc), Mi = crystal_energies::inverse3(M);
		for (int s = 0; s < static_cast<int>(ops.size()); s++) R.push_back(cartesian_rotation(ops[s], M, Mi));
		for (int a = 0; a < na; a++) {
			x.push_back(at[a].position), Z.push_back(scf.molecule().z_eff(a));
			for (int i = 0; i < 3; i++) c0[i] += x[a][i] / na;
		}
		per_volume = std::abs(Mi[0][0] * (Mi[1][1] * Mi[2][2] - Mi[1][2] * Mi[2][1]) - Mi[0][1] * (Mi[1][0] * Mi[2][2] - Mi[1][2] * Mi[2][0]) + Mi[0][2] * (Mi[1][0] * Mi[2][1] - Mi[1][1] * Mi[2][0]));
		site = site_weights(ops, M, Mi, at);
		vec w = site;
		const ivec kept = distinct_images(ops, M, Mi, at, w);
		env = crystal_atoms(kept, R, ops, M, Mi, at, w, c0, charges ? 0.0 : constants::ang2bohr(task.radius), constants::ang2bohr(task.cutoff));
		r1 = bite::multipole(orb, c0, 1, exec);
		vec c;
		vec2 q(na, vec(9, 0.0));
		double net = 0.0;
		own_start.assign(na + 1, 0);
		if (charges) {
			std::ifstream f(task.source);
			for (int a = 0; a < na; a++) {
				err_checkf(static_cast<bool>(f >> q[a][0]), "embedding: " + task.source.string() + " needs one charge per atom", log);
				q[a][0] *= -1.0;
			}
		}
		else {
			WFN aux(e_origin::NOT_YET_DEFINED);
			if (self) {
				for (int a = 0; a < na; a++) aux.push_back_atom(constants::atnr2letter(at[a].Z), x[a][0], x[a][1], x[a][2], at[a].Z);
				load_basis_into_WFN(aux, BasisSetLibrary::get_basis_set(task.source.string()));
			}
			else {
				const Gaussian_Molecule mol = predict(task, at, env, site, log);
				aux = mol.basis(), c = mol.coefficients();
			}
			const aux_density_table t(aux.get_atoms());
			for (int a = 0; a < na; a++) {
				Z_aux.push_back(self ? Z[a] : t.Z[a]), own_start[a + 1] = t.sh_start[a + 1];
				for (int s = t.sh_start[a]; s < t.sh_start[a + 1]; s++)
					own.push_back({ t.sh_l[s], x[a], vec(t.pr_exp.begin() + t.pr_start[s], t.pr_exp.begin() + t.pr_start[s + 1]), vec(t.pr_norm.begin() + t.pr_start[s], t.pr_norm.begin() + t.pr_start[s + 1]) });
			}
			if (self) {
				bite::FitOptions o;
				o.exec = exec, o.conserve_charge = true;
				fit = std::make_unique<bite::DensityFitter>(raw_basis(own), o);
			}
			else q = moments(c);
		}
		if (self) net = scf.molecule().charge;
		else
			for (int a = 0; a < na; a++) net -= site[a] * q[a][0];
		err_checkf(std::abs(net) < 1e-2, "embedding: the asymmetric unit carries a charge of " + std::to_string(net) + "; the molecule has to hold all its atoms", log);
		int lmax = 2, n_close = 0;
		for (int s = 0; s < static_cast<int>(own.size()); s++) lmax = std::max(lmax, own[s].l);
		for (int s = 0; s < static_cast<int>(kept.size()); s++)
			for (int l = 0; l <= lmax; l++) Y[{ kept[s], l }] = crystal_energies::real_sh_rotation(l, R[kept[s]]);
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
			for (int b = 0; b < na; b++) e_nuc += Z[b] * nuclei.back().charge / std::sqrt(dist2(x[b], env[i].x));
		}
		V_nuc = nuclei.empty() ? vec(static_cast<size_t>(nbf) * nbf, 0.0) : bite::nuclear(orb, nuclei, exec);
		if (charges) V.a = V_nuc, add_distant(q);
		else if (!self) build(c);
		log << "  " << n_close << " atoms with their density, " << env.size() - n_close << " as multipoles; field to the tin-foil limit " << E[0] << " " << E[1] << " " << E[2] << " a.u.\n  density " << std::fixed << std::setprecision(2) << t_density
			<< " s, field " << lap() - t_density << " s" << std::defaultfloat << std::endl;
	}
}

void add_crystal_embedding(const embedding_task& task, dusk::SCF& scf, std::ostream& log)
{
	scf.add_perturbation(std::make_shared<crystal_field>(task, scf, log));
}
