#include "pch.h"
#include "eqc.h"
#include "convenience.h"
#include "wfn_class.h"
#include "section_log.h"
#include "citations.h"
#include "nos_math.h"
#include "nocv.h"
#include "cube.h"
#include "properties.h"
#include "gto_integrals.h"
#include <dusk/scf.hpp>
#include <dusk/ecp.hpp>
#include <dusk/mp2.hpp>
#include <bite/drivers.hpp>
#include <bite/fock.hpp>

namespace eqc
{
	bool use_packaged_basis_dir(const std::filesystem::path &exe_dir)
	{
		const char *env = std::getenv("DUSK_BASIS_DIR");
		if (env && *env) return false;
		std::error_code ec;
		const std::filesystem::path dir = exe_dir / "basis";
		if (!std::filesystem::is_directory(dir, ec)) return false;
		dusk::set_basis_directory(dir);
		return true;
	}

	double covalency(const double x, const double v)
	{
		if (x < 0.0) return 100.0 * std::abs(x) / (std::abs(v) + std::abs(x));
		if (x > 0.0) return 100.0 * v / (v - x);
		return std::numeric_limits<double>::quiet_NaN();
	}

	reaction react(const std::vector<terms> &reactants, const terms &product)
	{
		double E = 0.0, nX = 0.0, Vnn = 0.0, Eee = 0.0;
		for (const terms &t : reactants)
		{
			E += t.E;
			nX += t.nX;
			Vnn += t.Vnn;
			Eee += t.Eee();
		}
		reaction r;
		r.dE = product.E - E;
		r.dnX = product.nX - nX;
		r.dVnn = product.Vnn - Vnn;
		r.dEee = product.Eee() - Eee;
		r.Q = 2.0 * r.dnX / r.dE - 1.0;
		r.covalency = covalency(r.dnX, r.dV());
		r.dEeeE = 100.0 * (std::abs(product.Eee() / product.E) - std::abs(Eee / E));
		r.n = product.n;
		return r;
	}

	double nuclear_repulsion(const ivec &Z, const std::vector<d3> &pos)
	{
		double V = 0.0;
		for (size_t i = 0; i < Z.size(); i++)
			for (size_t j = 0; j < i; j++)
			{
				const double dx = pos[i][0] - pos[j][0], dy = pos[i][1] - pos[j][1], dz = pos[i][2] - pos[j][2];
				V += Z[i] * Z[j] / std::sqrt(dx * dx + dy * dy + dz * dz);
			}
		return V;
	}

	double orca_energy(const std::string &out_file)
	{
		std::ifstream f(out_file);
		double E = std::numeric_limits<double>::quiet_NaN();
		const std::string key = "FINAL SINGLE POINT ENERGY";
		for (std::string line; std::getline(f, line);)
		{
			const size_t p = line.find(key);
			if (p != std::string::npos)
				E = std::stod(line.substr(p + key.size()));
		}
		return E;
	}

	namespace
	{
		//One wavefunction of the analysis: its terms and where they came from
		struct entry
		{
			std::string name, program;
			terms t;
			int iterations = -1, cold_iterations = -1;  //-1: no SCF ran
			bool converged = true;
		};

		//Twice the orbital energy sum over the doubly occupied orbitals, or alpha plus beta
		double orbital_energy_sum(const dusk::Wavefunction &w)
		{
			double s = 0.0;
			if (!w.unrestricted)
				for (int i = 0; i < w.nalpha; i++) s += 2.0 * w.eps[0][i];
			else
			{
				for (int i = 0; i < w.nalpha; i++) s += w.eps[0][i];
				for (int i = 0; i < w.nbeta; i++) s += w.eps[1][i];
			}
			return s;
		}

		//Half the spin-summed density, the one matrix a closed-shell Fock build takes
		dusk::Matrix half_density(const dusk::Wavefunction &w)
		{
			if (!w.unrestricted) return w.D[0];
			dusk::Matrix D = w.D[0];
			for (size_t i = 0; i < D.size(); i++) D.a[i] = 0.5 * (D.a[i] + w.D[1].a[i]);
			return D;
		}

		terms dusk_terms(const dusk::Result &r, const dusk::Molecule &mol)
		{
			terms t;
			t.E = r.energy;
			t.nX = orbital_energy_sum(r.wfn);
			ivec Z;
			std::vector<d3> pos;
			for (const bite::Atom &a : mol.atoms)
			{
				Z.push_back(a.Z);
				pos.push_back(a.position);
				t.n += a.Z;
			}
			t.Vnn = nuclear_repulsion(Z, pos);
			t.n -= mol.charge;
			return t;
		}

		dusk::Options settings(const options &opt, const bool unrestricted)
		{
			dusk::Options o;
			//a double hybrid's SCF is its SCF part only, without the MP2 term of its energy
			bool dh = false;
			try { dh = dusk::is_double_hybrid(opt.eqc_method); }
			catch (const std::exception&) {}
			err_checkf(!dh, "-eqc_method " + opt.eqc_method + " is a double hybrid; EQC has no MP2 term for it", std::cout);
			o.method = opt.eqc_method;
			o.reference = unrestricted ? dusk::Reference::Unrestricted : dusk::Reference::Restricted;
			//Orbital energies are linear in the density error, E only quadratic: nX needs the tight commutator
			o.convergence.energy = 1e-10;
			o.convergence.commutator = 1e-9;
			o.warm_start_second_order = false;
			o.threads = std::max(0, opt.threads); //-1 (unset) is DUSK's 0, the OpenMP default
			o.memory_mb = opt.dusk_memory_mb();
			o.verbosity = 0;
			return o;
		}

		//Guess from a given density: H + 2J[D_half] - K[D_half] (the HF two-electron part, also for DFT),
		//diagonalised; a restricted guess, so both spins of an unrestricted run take the same orbitals
		dusk::Wavefunction seed_density(const dusk::SCF &scf, const dusk::Matrix &D_half, const int threads)
		{
			const int n = static_cast<int>(D_half.rows);
			bite::ExecOptions e;
			e.nthreads = threads;
			const bite::JKResult jk = bite::build_jk(scf.basis(), std::span<const double>(D_half.data(), n * n), true, true, e);
			//H, J, K and S are symmetric, so their storage order does not matter
			const dusk::Matrix &H = scf.core_hamiltonian();
			vec F(static_cast<size_t>(n) * n), S(scf.overlap().a), eps(n);
			for (size_t i = 0; i < F.size(); i++) F[i] = H.a[i] + 2.0 * jk.J[i] - jk.K[i];
			if (!try_make_generalized_Eigenvalues(F, S, eps))
				throw std::runtime_error("EQC: the seed Fock matrix could not be diagonalised");
			dusk::Wavefunction w;
			w.nbf = w.nmo = n;
			w.C[0] = dusk::Matrix(n, n);
			w.C[0].a = std::move(F); //eigenvectors as columns, row-major, as dusk stores C
			w.eps[0] = std::move(eps);
			return w;
		}

		//Seeds from orbitals, a density block or DUSK's own guess. e_first is iteration 1, i.e. E of the seed itself.
		dusk::Result converge(const dusk::Molecule &mol, const bite::Basis &basis, const std::vector<bite::EcpCenter> &ecp,
			const dusk::Options &o, const dusk::Wavefunction *orbitals, const dusk::Matrix *D_half, double *e_first = nullptr)
		{
			dusk::SCF scf(mol, basis, o);
			scf.set_ecp(ecp);
			if (orbitals) scf.set_guess(*orbitals);
			else if (D_half) scf.set_guess(seed_density(scf, *D_half, o.threads));
			bool first = true;
			if (e_first)
				scf.set_iteration_callback([&](const dusk::IterationInfo &i) {
					if (first) *e_first = i.energy;
					first = false;
				});
			return scf.run();
		}

		//The radial norm of r^l exp(-a r^2)
		double gto_norm(const int l, const double a)
		{
			return std::sqrt(2.0 * std::pow(2.0 * a, l + 1.5) / std::tgamma(l + 1.5));
		}

		//The gbw's basis. ORCA stores normalised contractions; bite takes them per normalised primitive and normalises itself.
		bite::Basis gbw_basis(const WFN &w)
		{
			std::vector<bite::Shell> shells;
			for (int a = 0; a < w.get_ncen(); a++)
			{
				const atom at = w.get_atom(a);
				const d3 p = at.get_pos();
				const std::vector<basis_set_entry> basis = at.get_basis_set();
				for (size_t s = 0; s < basis.size();)
				{
					bite::Shell sh;
					sh.l = static_cast<int>(basis[s].get_type()) - 1;
					sh.center = { p[0], p[1], p[2] };
					sh.atom = a;
					const unsigned int shell = basis[s].get_shell();
					for (; s < basis.size() && basis[s].get_shell() == shell; s++)
					{
						sh.exponents.push_back(basis[s].get_exponent());
						sh.coefficients.push_back(basis[s].get_coefficient() / gto_norm(sh.l, sh.exponents.back()));
					}
					shells.push_back(sh);
				}
			}
			return bite::Basis(shells, bite::Angular::Spherical);
		}

		//Same shells, order and exponents (1e-6 relative): the gbw coefficients then belong to this basis
		std::string basis_mismatch(const bite::Basis &a, const bite::Basis &b)
		{
			const auto x = a.input_shells(), y = b.input_shells();
			if (x.size() != y.size())
				return std::to_string(x.size()) + " shells against " + std::to_string(y.size());
			for (size_t s = 0; s < x.size(); s++)
			{
				bool same = x[s].l == y[s].l && x[s].ncontr == y[s].ncontr && x[s].exponents.size() == y[s].exponents.size() && x[s].atom == y[s].atom;
				for (size_t p = 0; same && p < x[s].exponents.size(); p++)
					same = std::abs(x[s].exponents[p] - y[s].exponents[p]) <= 1e-6 * x[s].exponents[p];
				if (!same) return "shell " + std::to_string(s + 1) + " differs";
			}
			return "";
		}

		//What the parent was read from, in the words of the report
		std::string source(const WFN &w) { return w.get_origin() == e_origin::fchk ? "fchk" : "gbw"; }

		//The reader already orders m = -l..l but keeps ORCA's phases (orca_pure_sign_flips)
		dusk::Wavefunction gbw_orbitals(const WFN &w, const bite::Basis &basis)
		{
			const int nbf = static_cast<int>(basis.nbf());
			const int ops = w.get_is_unrestricted() ? 2 : 1;
			//an fchk of ours has empty orbitals behind the nbf of its pure basis
			ivec mos[2];
			for (int k = 0; k < w.get_nmo(); k++) mos[ops == 2 ? w.get_MO_op(k) : 0].push_back(k);
			err_checkf(static_cast<int>(w.get_MO_sph().extent(0)) == ops * nbf && static_cast<int>(w.get_MO_sph().extent(1)) >= nbf
				&& static_cast<int>(mos[0].size()) >= nbf && (ops == 1 || static_cast<int>(mos[1].size()) >= nbf),
				"-eqc needs the " + source(w) + "'s spherical coefficients for " + std::to_string(nbf) + " basis functions", std::cout);
			dusk::Wavefunction mo;
			mo.nbf = mo.nmo = nbf;
			mo.unrestricted = ops == 2;
			int n_occ[2] = { 0, 0 };
			for (int s = 0; s < ops; s++)
			{
				mo.C[s] = dusk::Matrix(nbf, nbf);
				mo.eps[s].resize(nbf);
				for (int r = 0; r < nbf; r++)
					for (int c = 0; c < nbf; c++)
						mo.C[s](r, c) = w.get_MO_sph()(s * nbf + r, c);
				for (int j = 0; j < nbf; j++)
				{
					const int k = mos[s][j];
					mo.eps[s][j] = w.get_MO_energy(k);
					const double o = w.get_MO_occ(k);
					err_checkf(ops == 2 || o < 0.5 || o > 1.5, "-eqc: the " + source(w) + " is restricted open-shell, which DUSK does not converge yet (its ROHF is experimental); run UHF/UKS", std::cout);
					if (o > 0.5)
					{
						err_checkf(j == n_occ[s], "-eqc: the " + source(w) + "'s occupied orbitals are not the lowest ones", std::cout);
						n_occ[s]++;
					}
				}
			}
			mo.nalpha = n_occ[0];
			mo.nbeta = ops == 2 ? n_occ[1] : n_occ[0];
			for (size_t s = 0; s < basis.nshell() && origin_has_orca_pure_phases(w.get_origin()); s++)
			{
				const bite::ShellView sh = basis.shell(s);
				const int l = sh.l, f = static_cast<int>(sh.offset);
				for (int m = 3; m <= l; m++)
					if (orca_pure_sign_flips(m))
						for (int spin = 0; spin < ops; spin++)
							for (int c = 0; c < nbf; c++)
							{
								mo.C[spin](f + l + m, c) *= -1.0;
								mo.C[spin](f + l - m, c) *= -1.0;
							}
			}
			//A Cartesian shell of an fchk leaves its functions short of the norm bite gives them; the coefficients make up for it
			size_t row = 0;
			for (int a = 0; a < w.get_ncen() && w.get_origin() == e_origin::fchk; a++)
			{
				const atom at = w.get_atom(a);
				const std::vector<basis_set_entry> &b = at.get_basis_set();
				for (size_t p = 0, q; p < b.size(); p = q)
				{
					const int l = static_cast<int>(b[p].get_type()) - 1;
					double n2 = 0.0, full = 1.0 / (constants::FOUR_PI * constants::sph2cart_norm2[l]);
					for (q = p; q < b.size() && b[q].get_shell() == b[p].get_shell();) q++;
					for (size_t i = p; i < q; i++)
						for (size_t j = p; j < q; j++)
							n2 += b[i].get_coefficient() / gto_norm(l, b[i].get_exponent()) * b[j].get_coefficient() / gto_norm(l, b[j].get_exponent())
								* std::pow(2.0 * std::sqrt(b[i].get_exponent() * b[j].get_exponent()) / (b[i].get_exponent() + b[j].get_exponent()), l + 1.5);
					for (int k = 3; k <= 2 * l + 1; k += 2) full *= k;
					for (int m = 0; m < 2 * l + 1; m++, row++)
						for (int spin = 0; spin < ops; spin++)
							for (int c = 0; c < nbf; c++) mo.C[spin](row, c) *= std::sqrt(n2 / full);
				}
			}
			return mo;
		}

		//max |C_occ^T S C_occ - 1| over both spins: zero when the coefficients belong to this basis
		double orthonormality_error(const dusk::Wavefunction &mo, const vec &S, const int nbf)
		{
			double err = 0.0;
			dMatrix2 Sm(nbf, nbf);
			std::copy(S.begin(), S.end(), Sm.data());
			for (int s = 0; s < (mo.unrestricted ? 2 : 1); s++)
			{
				const int n = s == 0 ? mo.nalpha : mo.nbeta;
				if (n == 0) continue;
				const dusk::Matrix &Cs = mo.C[s];
				dMatrix2 C(Cs.rows, n);
				for (size_t p = 0; p < Cs.rows; p++)
					for (int k = 0; k < n; k++) C(p, k) = Cs(p, k);
				const dMatrix2 CtSC = dot<dMatrix2>(C, dot<dMatrix2>(Sm, C), true, false);
				for (int i = 0; i < n; i++)
					for (int j = 0; j < n; j++) err = std::max(err, std::abs(CtSC(i, j) - (i == j ? 1.0 : 0.0)));
			}
			return err;
		}

		struct fragment
		{
			dusk::Molecule mol;
			bite::Basis basis;
			ivec ao;  //parent AO index of every fragment AO
		};

		fragment cut(const dusk::Molecule &parent, const bite::Basis &pb, ivec atoms, const int charge, const int mult)
		{
			std::sort(atoms.begin(), atoms.end());
			dusk::Molecule mol;
			mol.charge = charge;
			mol.multiplicity = mult;
			ivec where(parent.atoms.size(), -1);
			for (int i = 0; i < static_cast<int>(atoms.size()); i++)
			{
				where[atoms[i]] = i;
				mol.atoms.push_back(parent.atoms[atoms[i]]);
			}
			std::vector<bite::Shell> shells;
			ivec ao;
			for (size_t s = 0; s < pb.nshell(); s++)
			{
				bite::Shell sh = pb.input_shells()[s];
				if (where[sh.atom] < 0) continue;
				sh.atom = where[sh.atom];
				shells.push_back(sh);
				for (int k = 0; k < pb.shell(s).nfunc; k++) ao.push_back(static_cast<int>(pb.offset(s)) + k);
			}
			return { mol, bite::Basis(shells, pb.angular(), pb.normalization()), ao };
		}

		dMatrix2 to_la(const dusk::Matrix &a)
		{
			dMatrix2 b(a.rows, a.cols);
			std::copy(a.a.begin(), a.a.end(), b.data());
			return b;
		}

		struct mode1_out
		{
			nocv::result nocv;
			std::vector<entry> rows;  //parent first
			double e_orca = 0.0, e_seed = 0.0, ortho = 0.0;
			double nx_orca = 0.0;  //nX from the gbw's own orbital energies, the mixed-program check
		};

		//Delta E = electrostatic + Pauli + orbital and the NOCVs. The fragment orbitals, orthogonalised, are the guess of an SCF of one
		//Fock build, which gives their energy and Fock matrix on the grid of the parent
		nocv::result ets_nocv(const options &opt, const dusk::Molecule &mol, const bite::Basis &basis, const std::vector<bite::EcpCenter> &ecp, const dusk::Result &parent,
			const std::vector<fragment> &frag, const std::vector<dusk::Result> &res)
		{
			nocv::result out;
			const int n = static_cast<int>(basis.nbf()), nf = static_cast<int>(frag.size());
			ivec excess, ao_frag(n, 0);
			int charge = 0;
			for (int i = 0; i < nf; i++) {
				excess.push_back(frag[i].mol.multiplicity - 1);
				charge += frag[i].mol.charge;
				for (const int a : frag[i].ao) ao_frag[a] = i;
			}
			const ivec up = nocv::couple_spins(excess, mol.multiplicity - 1);
			if (up.empty() || charge != mol.charge || parent.wfn.nmo != parent.wfn.nbf) {
				std::cout << "ETS-NOCV: skipped, " << (charge != mol.charge ? "the charges of the fragments do not add up to the parent's" : up.empty() ? "the spins of the fragments cannot couple to the parent's" : "the basis is linearly dependent") << std::endl;
				return out;
			}
			const bool open = parent.wfn.unrestricted || std::any_of(excess.begin(), excess.end(), [](const int e) { return e > 0; });
			const int ns = open ? 2 : 1;
			dusk::Options o = settings(opt, open);
			o.max_iterations = 1;
			dusk::SCF scf(mol, basis, o);
			scf.set_ecp(ecp);
			const dMatrix2 S = to_la(scf.overlap()), H = to_la(scf.core_hamiltonian());
			dMatrix2 rho(n, n);
			std::vector<dMatrix2> P0(ns), F0;
			dusk::Wavefunction w;
			w.nbf = w.nmo = n;
			w.unrestricted = open;
			vec sv;
			dMatrix2 U;
			la::sym_eig(S, sv, U);
			const dMatrix2 half = la::sym_function(sv, U, [](const double x) { return std::sqrt(x); }), inv = la::sym_function(sv, U, [](const double x) { return 1.0 / std::sqrt(x); });
			for (int s = 0; s < ns; s++) {
				int no = 0;
				const auto spin = [&](const int i) { return up[i] > 0 ? s : 1 - s; };
				const auto count = [&](const int i) { return spin(i) == 0 ? res[i].wfn.nalpha : res[i].wfn.nbeta; };
				for (int i = 0; i < nf; i++) no += count(i);
				dMatrix2 C(n, no);
				for (int i = 0, k = 0; i < nf; k += count(i++)) {
					const dusk::Matrix &c = res[i].wfn.C[res[i].wfn.unrestricted ? spin(i) : 0];
					for (int a = 0; a < static_cast<int>(frag[i].ao.size()); a++)
						for (int j = 0; j < count(i); j++) C(frag[i].ao[a], k + j) = c(a, j);
				}
				la::add_to(rho, la::mm(C, C, false, true), open ? 1.0 : 2.0);
				P0[s] = nocv::orthogonalised_density(C, S);
				//eigenvalues 1 and 0 of the density in the Loewdin basis: occupied and virtual orbitals
				vec occ;
				dMatrix2 V;
				la::sym_eig(la::congruence(half, P0[s]), occ, V);
				const dMatrix2 L = la::mm(inv, V);
				w.C[s] = dusk::Matrix(n, n);
				w.eps[s].assign(n, 0.0);
				for (int a = 0; a < n; a++)
					for (int j = 0; j < n; j++) w.C[s](a, j) = L(a, n - 1 - j);
				(s == 0 ? w.nalpha : w.nbeta) = no;
			}
			if (!open) w.nbeta = w.nalpha;
			double E0 = 0.0;
			scf.set_guess(w);
			scf.set_iteration_callback([&](const dusk::IterationInfo &i) { if (i.iteration == 1) E0 = i.energy; });
			scf.set_fock_projector([&](std::vector<dusk::Matrix> &F) { if (F0.empty()) for (const dusk::Matrix &f : F) F0.push_back(to_la(f)); });
			scf.run();
			//electrostatic: the frozen fragment densities and nuclei; kinetic energies and a fragment's own terms cancel
			bite::ExecOptions e;
			e.nthreads = o.threads;
			const bite::JKResult jk = bite::build_jk(basis, std::span<const double>(rho.data(), static_cast<size_t>(n) * n), true, false, e);
			double frags = 0.0;
			out.electrostatic = parent.components.at("nuclear");
			for (int i = 0; i < n * n; i++) out.electrostatic += rho.data()[i] * (H.data()[i] + 0.5 * jk.J[i]);
			for (const dusk::Result &r : res) {
				frags += r.energy;
				out.electrostatic -= r.components.at("nuclear") + r.components.at("one_electron") + r.components.at("coulomb");
			}
			out.pauli = E0 - frags - out.electrostatic;
			out.orbital = parent.energy - E0;
			for (int s = 0; s < ns; s++) {
				const int t = parent.wfn.unrestricted ? s : 0;
				const dMatrix2 dP = la::add(to_la(parent.wfn.D[t]), P0[s], -1.0);
				dMatrix2 F = la::add(to_la(parent.wfn.F[t]), F0[s]);
				la::scale(F, 0.5);
				out.spins.push_back(nocv::pairs(dP, F, S, ao_frag));
			}
			return out;
		}

		//v (phi+^2 - phi-^2) of the first pairs, the NOCVs expanded in the orbitals of the gbw
		void nocv_cubes(const options &opt, const WFN &wavy, const dusk::Wavefunction &mo, const vec &S, const nocv::result &r)
		{
			const int n = static_cast<int>(mo.nbf), ns = static_cast<int>(r.spins.size());
			const dMatrix2 CS = la::mm(to_la(mo.C[0]), reshape<dMatrix2>(S, Shape2D(n, n)), true);
			properties_options g = opt.properties;
			readxyzMinMax_fromWFN(wavy, g, false);
			WFN w(wavy);
			for (int s = 0; s < ns; s++)
				for (int k = 0; k < std::min(opt.eqc_nocv_cube, static_cast<int>(r.spins[s].size())); k++) {
					const nocv::pair &p = r.spins[s][k];
					cube q[2];
					for (int x = 0; x < 2; x++) {
						const vec c = la::mv(CS, x == 0 ? p.plus : p.minus);
						for (int e = 0; e < wavy.get_nex(); e++) {
							double v = 0.0;
							for (int i = 0; i < n; i++) v += c[i] * wavy.get_MO_coef(i, e);
							w.set_MO_coef(0, e, v);
						}
						q[x] = cube(g.NbSteps, wavy.get_ncen(), true);
						q[x].give_parent_wfn(w);
						for (int i = 0; i < 3; i++) {
							q[x].set_origin(i, g.MinMax[i]);
							q[x].set_vector(i, i, constants::ang2bohr(g.resolution));
						}
						Calc_MO(q[x], 0, w, g.radius, std::cout, false);
					}
					const double f = (ns == 1 ? 2.0 : 1.0) * p.v;
					for (int i = 0; i < g.NbSteps[0]; i++)
						for (int j = 0; j < g.NbSteps[1]; j++)
							for (int l = 0; l < g.NbSteps[2]; l++)
								q[0].set_value(i, j, l, f * (std::pow(q[0].get_value(i, j, l), 2) - std::pow(q[1].get_value(i, j, l), 2)));
					q[0].set_path((opt.wfn.parent_path() / opt.wfn.stem()).string() + "_NOCV_" + (ns == 1 ? "" : s == 0 ? "alpha_" : "beta_") + std::to_string(k + 1) + ".cube");
					q[0].write_file(true);
					std::cout << "  wrote " << q[0].get_path().filename().string() << "\n";
				}
		}

		mode1_out mode1(const options &opt, const WFN &w, const dusk::Molecule &mol, const bite::Basis &basis, const dusk::Wavefunction &gbw_mo)
		{
			mode1_out out;
			const std::string label = opt.eqc_method == "hf" ? "HF" : opt.eqc_method;
			//A named basis carries its ECPs; the gbw's own basis has none (run refuses ECPs without -eqc_basis)
			const auto ecp = [&](const dusk::Molecule &m) { return opt.eqc_basis.empty() ? std::vector<bite::EcpCenter>() : dusk::load_ecp(m, opt.eqc_basis); };
			const int nbf = static_cast<int>(basis.nbf());
			const vec S = bite::overlap(basis);
			out.ortho = orthonormality_error(gbw_mo, S, nbf);
			const bool usable = out.ortho < 1e-6;
			if (!usable)
				std::cout << "The " << source(w) << " orbitals are not orthonormal in the rebuilt basis (max |C^T S C - 1| = "
				<< std::scientific << std::setprecision(2) << out.ortho << std::fixed
				<< "); the parent starts from DUSK's own guess instead" << std::endl;
			out.nx_orca = orbital_energy_sum(gbw_mo);
			const dusk::Options o = settings(opt, gbw_mo.unrestricted);
			const dusk::Result parent = converge(mol, basis, ecp(mol), o, usable ? &gbw_mo : nullptr, nullptr, usable ? &out.e_seed : nullptr);
			if (!usable) out.e_seed = std::numeric_limits<double>::quiet_NaN();
			out.e_orca = orca_energy((w.get_path().parent_path() / (w.get_path().stem().string() + ".out")).string());
			if (std::isnan(out.e_orca))
				out.e_orca = orca_energy((w.get_path().parent_path() / (w.get_path().stem().string() + ".log")).string());
			entry p{ "parent", (opt.scf ? "SCF of -dusk, DUSK " : w.get_origin() == e_origin::fchk ? "fchk, re-converged in DUSK " : "ORCA gbw, re-converged in DUSK ") + label, dusk_terms(parent, mol), parent.iterations, -1, parent.converged };
			if (opt.eqc_cold)
				p.cold_iterations = converge(mol, basis, ecp(mol), o, nullptr, nullptr).iterations;
			out.rows.push_back(p);
			const dusk::Matrix D_parent = half_density(parent.wfn);
			std::vector<fragment> frags;
			std::vector<dusk::Result> results;
			for (size_t i = 0; i < opt.eqc_frags.size(); i++)
			{
				const auto &fr = opt.eqc_frags[i];
				const fragment f = cut(mol, basis, fr.atoms, fr.charge, fr.mult);
				dusk::Matrix D(f.ao.size(), f.ao.size());
				for (size_t r = 0; r < f.ao.size(); r++)
					for (size_t c = 0; c < f.ao.size(); c++)
						D(r, c) = D_parent(f.ao[r], f.ao[c]);
				const dusk::Options fo = settings(opt, fr.mult > 1);
				const dusk::Result res = converge(f.mol, f.basis, ecp(f.mol), fo, nullptr, &D);
				entry e{ "fragment " + std::to_string(i + 1), "DUSK " + label + ", seeded from the parent", dusk_terms(res, f.mol),
					res.iterations, -1, res.converged };
				if (opt.eqc_cold)
					e.cold_iterations = converge(f.mol, f.basis, ecp(f.mol), fo, nullptr, nullptr).iterations;
				out.rows.push_back(e);
				frags.push_back(f);
				results.push_back(res);
			}
			out.nocv = ets_nocv(opt, mol, basis, ecp(mol), parent, frags, results);
			return out;
		}

		//Mode 2: all from the file; wfn, gbw and molden take E from the ORCA output beside them
		entry file_entry(const std::filesystem::path &path, const std::string &name)
		{
			WFN w(path);
			entry e;
			e.name = name;
			e.program = path.filename().string();
			double E = w.get_total_energy();
			if (E == 0.0)
			{
				E = orca_energy((path.parent_path() / (path.stem().string() + ".out")).string());
				e.program += " + " + path.stem().string() + ".out";
			}
			err_checkf(!std::isnan(E), "-eqc_wfn: " + path.string() + " carries no total energy, and no ORCA .out with one sits next to it", std::cout);
			e.t.E = E;
			double n = 0.0;
			for (int k = 0; k < w.get_nmo(); k++)
			{
				e.t.nX += w.get_MO_occ(k) * w.get_MO_energy(k);
				n += w.get_MO_occ(k);
			}
			ivec Z;
			std::vector<d3> pos;
			int ecp = 0;
			for (int a = 0; a < w.get_ncen(); a++)
			{
				const atom at = w.get_atom(a);
				Z.push_back(at.get_charge());
				const d3 p = at.get_pos();
				pos.push_back({ p[0], p[1], p[2] });
				ecp += at.get_ECP_electrons();
			}
			e.t.Vnn = nuclear_repulsion(Z, pos);
			e.t.n = static_cast<int>(std::lround(n)) + ecp;
			return e;
		}

		void print(const std::vector<entry> &rows, const std::string &mode_line)
		{
			using std::setw;
			std::cout << "\n" << mode_line << "\n\n"
				<< "Terms per wavefunction (eV; Eee = Vnn - (E - nX))\n"
				<< std::left << setw(12) << "" << std::right << setw(5) << "n" << setw(18) << "E" << setw(18) << "nX"
				<< setw(18) << "Vnn" << setw(18) << "Eee" << setw(7) << "iter" << setw(7) << "cold" << "  source\n";
			for (const entry &e : rows)
			{
				std::cout << std::left << setw(12) << e.name << std::right << setw(5) << e.t.n << std::fixed << std::setprecision(6)
					<< setw(18) << e.t.E * hartree2eV << setw(18) << e.t.nX * hartree2eV << setw(18) << e.t.Vnn * hartree2eV
					<< setw(18) << e.t.Eee() * hartree2eV;
				const auto it = [](const int i) { return i < 0 ? std::string("-") : std::to_string(i); };
				std::cout << setw(7) << it(e.iterations) << setw(7) << it(e.cold_iterations) << "  " << e.program
					<< (e.converged ? "" : " (NOT CONVERGED)") << "\n";
			}
			std::vector<terms> reactants;
			for (size_t i = 1; i < rows.size(); i++) reactants.push_back(rows[i].t);
			const reaction r = react(reactants, rows[0].t);
			const double n = r.n;
			std::cout << "\nFragments -> parent, products minus reactants (eV), as X-analysis -m 2 prints it\n"
				<< std::setprecision(6)
				<< "  Delta E          " << setw(14) << r.dE * hartree2eV << "\n"
				<< "  Delta(nX-bar)    " << setw(14) << r.dnX * hartree2eV << "\n"
				<< "  Delta(Vnn-Eee)   " << setw(14) << r.dV() * hartree2eV << "\n"
				<< "  Delta(E/n)       " << setw(14) << r.dE * hartree2eV / n << "\n"
				<< "  Delta(X-bar)     " << setw(14) << r.dnX * hartree2eV / n << "\n"
				<< "  Delta(Vnn/n)     " << setw(14) << r.dVnn * hartree2eV / n << "\n"
				<< "  Delta(Eee/n)     " << setw(14) << r.dEee * hartree2eV / n << "\n"
				<< "  Delta(Vnn-Eee)/n " << setw(14) << r.dV() * hartree2eV / n << "\n"
				<< "  Q                " << setw(14) << r.Q << "\n"
				<< "  Delta|Eee/E| (%) " << setw(14) << r.dEeeE << "\n"
				<< "  Covalency (%)    " << setw(14) << r.covalency << "\n"
				<< "  Ionicity (%)     " << setw(14) << 100.0 - r.covalency << std::endl;
		}
	}

	int run(const options &given)
	{
		options opt = given;
		const section_log::section file(opt.eqc_wfns.empty() ? opt.wfn : opt.eqc_wfns[0], "eqc", "EQC energy decomposition analysis", { citations::Method::EQC }, opt.no_date);
		const section_log::tee to_file("eqc");
		citations::cite(citations::Method::EQC);
		std::vector<entry> rows;
		std::string mode_line;
		nocv::result nocv;
		if (!opt.eqc_wfns.empty())
		{
			err_checkf(opt.eqc_wfns.size() >= 3, "-eqc_wfn wants the parent first and then at least two fragments", std::cout);
			std::cout << "EQC analysis, Mode 2: parent and fragments read from files" << std::endl;
			for (size_t i = 0; i < opt.eqc_wfns.size(); i++)
				rows.push_back(file_entry(opt.eqc_wfns[i], i == 0 ? "parent" : "fragment " + std::to_string(i)));
			mode_line = "Mode 2 (external wavefunctions): every term read from its file, no SCF run";
		}
		else
		{
			err_checkf(opt.eqc_frags.size() >= 2, "-eqc needs at least two -eqc_frag <atoms> <charge> <multiplicity>, or -eqc_wfn files", std::cout);
			const WFN w = opt.scf ? WFN(*opt.scf) : WFN(opt.wfn);
			err_checkf(opt.scf || w.get_origin() == e_origin::gbw || w.get_origin() == e_origin::fchk, "-eqc with -eqc_frag starts from an ORCA .gbw, a .fchk with a pure basis or the SCF of -dusk <toml>; for other files use -eqc_wfn", std::cout);
			if (opt.scf) {
				err_checkf(!w.get_method().empty(), "-eqc needs HF or a functional as the method of -dusk", std::cout);
				opt.eqc_method = w.get_method();
				if (opt.eqc_basis.empty() && w.get_nr_ECP_electrons() > 0) opt.eqc_basis = w.get_basis_set_name();
			}
			ivec seen(w.get_ncen(), 0);
			for (const auto &f : opt.eqc_frags)
				for (const int a : f.atoms)
				{
					err_checkf(a >= 0 && a < w.get_ncen(), "-eqc_frag: atom " + std::to_string(a) + " does not exist (indices are 0-based)", std::cout);
					seen[a]++;
				}
			for (int i = 0; i < static_cast<int>(opt.eqc_frags.size()); i++) {
				int ne = -opt.eqc_frags[i].charge;
				for (const int a : opt.eqc_frags[i].atoms) ne += w.get_atom_charge(a);
				err_checkf((ne + opt.eqc_frags[i].mult) % 2 == 1, "-eqc_frag: fragment " + std::to_string(i + 1) + " has " + std::to_string(ne) + " electrons, which charge and multiplicity do not fit", std::cout);
			}
			for (int a = 0; a < w.get_ncen(); a++)
				err_checkf(seen[a] == 1, "-eqc_frag: atom " + std::to_string(a) + " is in " + std::to_string(seen[a]) + " fragments, it must be in exactly one", std::cout);
			dusk::Molecule mol;
			int Z = 0, ecp = 0;
			for (int a = 0; a < w.get_ncen(); a++)
			{
				const atom at = w.get_atom(a);
				const d3 p = at.get_pos();
				mol.atoms.push_back({ at.get_charge(), { p[0], p[1], p[2] } });
				Z += at.get_charge();
				ecp += at.get_ECP_electrons();
			}
			double n_explicit = 0.0, n_a = 0.0, n_b = 0.0;
			for (int k = 0; k < w.get_nmo(); k++)
			{
				const double o = w.get_MO_occ(k);
				n_explicit += o;
				if (w.get_MO_op(k) == 1) n_b += o;
				else if (w.get_is_unrestricted()) n_a += o;
			}
			const int charge = Z - ecp - static_cast<int>(std::lround(n_explicit));
			const int mult = w.get_is_unrestricted() ? static_cast<int>(std::lround(std::abs(n_a - n_b))) + 1 : 1;
			mol.charge = charge;
			mol.multiplicity = mult;
			err_checkf(ecp == 0 || !opt.eqc_basis.empty(), "The " + source(w) + " uses ECPs, whose parameters it does not store in a form DUSK reads; name the basis with -eqc_basis (e.g. -eqc_basis def2-svp)", std::cout);
			const bite::Basis basis = opt.eqc_basis.empty() || opt.scf ? gbw_basis(w) : dusk::load_basis(mol, opt.eqc_basis);
			if (!opt.eqc_basis.empty() && !opt.scf)
			{
				const std::string why = basis_mismatch(basis, gbw_basis(w));
				err_checkf(why.empty(), "-eqc_basis " + opt.eqc_basis + " is not the basis of the " + source(w) + ": " + why, std::cout);
			}
			const dusk::Wavefunction gbw_mo = gbw_orbitals(w, basis);
			std::cout << "EQC analysis, Mode 1: " << opt.wfn.filename().string() << ", charge " << charge << ", multiplicity " << mult
				<< ", " << basis.nbf() << " basis functions (" << (opt.scf ? w.get_basis_set_name() : opt.eqc_basis.empty() ? "from the " + source(w) : opt.eqc_basis) << "), "
				<< opt.eqc_frags.size() << " fragments, method " << opt.eqc_method << std::endl;
			const mode1_out m = mode1(opt, w, mol, basis, gbw_mo);
			rows = m.rows;
			nocv = m.nocv;
			if (opt.eqc_nocv_cube > 0 && !nocv.spins.empty()) nocv_cubes(opt, w, gbw_mo, bite::overlap(basis), nocv);
			const double e_dusk = rows[0].t.E;
			std::ostringstream s;
			//E(ORCA) comes from the .out beside the gbw, which need not be there
			const bool have_orca = !std::isnan(m.e_orca);
			s << std::fixed << std::setprecision(9) << "Parent: ";
			if (have_orca) s << "E(ORCA) " << m.e_orca;
			else if (opt.scf) s << "no ORCA run";
			else s << "E(ORCA) n/a (no " << opt.wfn.stem().string() << ".out)";
			s << ", E(DUSK) at the " << (opt.scf ? "given" : source(w)) << " orbitals " << m.e_seed << ", E(DUSK) converged " << e_dusk << " hartree\n        "
				<< std::scientific << std::setprecision(3);
			if (have_orca) s << "E(DUSK) - E(ORCA) " << e_dusk - m.e_orca << ", ";
			s << "E(DUSK, " << (opt.scf ? "given" : source(w)) << " orbitals) - E(DUSK) " << m.e_seed - e_dusk << ", nX(DUSK) - nX(" << (opt.scf ? "given" : w.get_origin() == e_origin::fchk ? "fchk" : "ORCA") << ") " << rows[0].t.nX - m.nx_orca
				<< "\n        " << (opt.scf ? "given" : source(w)) << " max|C^T S C - 1| " << m.ortho << ", " << rows[0].iterations << " iterations to re-converge\n"
				<< "Mode 1 (seeded): parent from the " << (opt.scf ? "SCF of -dusk" : w.get_origin() == e_origin::fchk ? "fchk" : "ORCA gbw") << " re-converged in DUSK, fragments converged in DUSK from the parent's density block; SCF iterations";
			for (const entry &e : rows) s << " " << e.name << " " << e.iterations << (e.cold_iterations >= 0 ? " (cold " + std::to_string(e.cold_iterations) + ")" : "");
			mode_line = s.str();
		}
		print(rows, mode_line);
		if (!nocv.spins.empty()) nocv::print(nocv, std::cout);
		return 0;
	}
}
