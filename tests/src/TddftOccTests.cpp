#include "pch.h"
#include <gtest/gtest.h>

#include "core/wfn/ccsd_density.h"
#include "core/wfn/td_density.h"
#include "core/wfn/wfn_class.h"
#include "core/wfn/wfn_dusk.h"
#include "core/wfn/basis_set.h"
#include "core/integration/AtomGrid.h"
#include <dusk/tddft.hpp>
#include <bite/drivers.hpp>
#undef I

#include <chrono>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

//DUSK's TDA and RPA, singlet and triplet, on HF, PBE and PBE0 against PySCF tdscf (tests/tddft_occ/tddft_reference.py,
//def2-SVP): the five lowest excitation energies, the singlet oscillator strengths and the Mulliken charges of the
//first singlet's unrelaxed difference density. The DFT references use PySCF's grid level 9 and DUSK its level 4,
//ten times cheaper than level 5 and still inside every limit; what is left between them is the grid of the ground state and the kernel
namespace
{
	namespace fs = std::filesystem;
	fs::path td_dir() { return nos_test_repo_root() / "tests" / "tddft_occ"; }

	std::map<std::string, std::vector<double>> read_ref(const std::string& name)
	{
		std::map<std::string, std::vector<double>> r;
		std::ifstream in(td_dir() / ("ref_" + name + ".txt"));
		for (std::string line; std::getline(in, line);)
		{
			std::stringstream l(line);
			std::string key;
			l >> key;
			for (double v; l >> v;) r[key].push_back(v);
		}
		return r;
	}

	struct td_ground
	{
		bite::Basis basis;
		dusk::SCF scf;
		dusk::Result r;
	};

	//PySCF's names of the test, DUSK's (libxc's) where DUSK has no alias
	std::string dusk_method(const std::string& method) { return method == "cam-b3lyp" ? "hyb_gga_xc_cam_b3lyp" : method; }

	td_ground ground(const std::string& xyz, const std::string& method, const int mult = 1)
	{
		const dusk::Molecule mol = dusk::read_xyz(td_dir() / xyz, 0, mult);
		const bite::Basis basis = dusk::load_basis(mol, "def2-svp");
		dusk::Options o;
		o.method = dusk_method(method);
		o.reference = mult == 1 ? dusk::Reference::Restricted : dusk::Reference::Unrestricted;
		o.grid_level = 4;
		o.verbosity = 0;
		o.convergence.energy = 1e-12;
		o.convergence.commutator = 1e-9;
		o.convergence.gradient = 1e-8;
		o.convergence.density_rms = 1e-10;
		o.convergence.density_max = 1e-9;
		dusk::SCF scf(mol, basis, o);
		dusk::Result r = scf.run();
		EXPECT_TRUE(r.converged) << xyz << " " << method;
		return td_ground{ basis, std::move(scf), std::move(r) };
	}

	dusk::TDResult solve(td_ground& g, const bool tda, const bool triplet, const dusk::TDSolver solver, const int nroots = 5, const bool relaxed = false)
	{
		dusk::TDOptions o;
		o.nroots = nroots;
		o.kind = tda ? dusk::TDKind::TDA : dusk::TDKind::RPA;
		o.triplet = triplet;
		o.solver = solver;
		o.residual = 1e-8;
		o.relaxed = relaxed;
		return dusk::tddft(g.scf, g.r, o);
	}

	//sum_mn M_mn O_mn with O row-major n x n
	double contract(const vec& M, const double* O)
	{
		double s = 0;
		for (size_t i = 0; i < M.size(); i++) s += M[i] * O[i];
		return s;
	}

	//<mu|r_c|nu>, component c of bite's order-1 multipole (x, y, z)
	vec dipole(const bite::Basis& b, const int c)
	{
		const size_t n = b.nbf();
		const vec m = bite::multipole(b, { 0, 0, 0 }, 1);
		return vec(m.begin() + c * n * n, m.begin() + (c + 1) * n * n);
	}

	vec mulliken(const td_ground& g, const std::array<dusk::Matrix, 2>& dd)
	{
		const dusk::Matrix& S = g.scf.overlap();
		const int n = static_cast<int>(S.rows);
		vec q;
		for (int s = 0; s < static_cast<int>(g.basis.nshell()); s++) {
			const bite::ShellView v = g.basis.shell(s);
			if (v.atom >= static_cast<int>(q.size())) q.resize(v.atom + 1, 0.0);
			for (int m = static_cast<int>(v.offset); m < static_cast<int>(v.offset) + v.nfunc; m++)
				for (int k = 0; k < n; k++) q[v.atom] += (dd[0](m, k) + dd[1](m, k)) * S(k, m);
		}
		return q;
	}

	void check(const std::string& mol, const std::string& method, const double etol, const double ftol, const double qtol)
	{
		std::string tag = method;
		tag.erase(std::remove(tag.begin(), tag.end(), '-'), tag.end());
		const auto ref = read_ref(mol + "_" + tag);
		ASSERT_FALSE(ref.empty()) << "missing reference " << mol << " " << method;
		td_ground w = ground(mol + ".xyz", method);
		EXPECT_NEAR(w.r.energy, ref.at("energy")[0], method == "hf" ? 1e-8 : 1e-5) << "ground state";
		std::cout << "[tddft] " << mol << " " << method << " ground dE " << w.r.energy - ref.at("energy")[0] << "\n";
		//the dense matrices cost one product per orbital pair: with a DFT kernel beyond water, and for the meta-GGAs
		//(a finite-difference kernel per pair), the Davidson alone meets the reference
		const bool dense = method == "hf" || (mol == "water" && method != "tpss" && method != "r2scan");
		for (const char* kind : { "tda", "rpa" })
			for (const char* spin : { "singlet", "triplet" })
			{
				const bool tda = std::string(kind) == "tda", triplet = std::string(spin) == "triplet";
				const dusk::TDResult r = solve(w, tda, triplet, dense ? dusk::TDSolver::Dense : dusk::TDSolver::Davidson);
				const std::string key = std::string(kind) + "_" + spin;
				ASSERT_GE(r.states.size(), 5u) << key;
				//the Davidson on the products reproduces the dense path
				const dusk::TDResult rd = dense ? solve(w, tda, triplet, dusk::TDSolver::Davidson) : r;
				double dd = 0, dfd = 0;
				for (int i = 0; i < 5 && dense; i++)
				{
					EXPECT_NEAR(rd.states[i].energy, r.states[i].energy, 1e-8) << key << " Davidson root " << i;
					EXPECT_NEAR(rd.states[i].oscillator_strength, r.states[i].oscillator_strength, 1e-7) << key << " Davidson f " << i;
					dd = std::max(dd, std::abs(rd.states[i].energy - r.states[i].energy));
					dfd = std::max(dfd, std::abs(rd.states[i].oscillator_strength - r.states[i].oscillator_strength));
				}
				std::cout << "[davidson] " << mol << " " << method << " " << key << " max|dE| " << dd << " max|df| " << dfd << " iterations " << rd.iterations << " products " << rd.products << " skipped " << r.skipped << "\n";
				const auto& e = ref.at(key + "_e");
				double de = 0, df = 0, dqm = 0;
				for (int i = 0; i < 5; i++)
				{
					EXPECT_NEAR(r.states[i].energy, e[i], etol) << key << " root " << i;
					de = std::max(de, std::abs(r.states[i].energy - e[i]));
				}
				if (triplet)
				{
					std::cout << "[tddft] " << mol << " " << method << " " << key << " max|dE| " << de << "\n";
					continue;
				}
				const auto& f = ref.at(key + "_f");
				for (int i = 0; i < 5; i++)
				{
					EXPECT_NEAR(r.states[i].oscillator_strength, f[i], ftol) << key << " f " << i;
					df = std::max(df, std::abs(r.states[i].oscillator_strength - f[i]));
				}
				const auto q = mulliken(w, r.states[0].difference_density);
				const auto& dq = ref.at(key + "_dq");
				double sum = 0;
				for (int a = 0; a < static_cast<int>(q.size()); a++)
				{
					EXPECT_NEAR(q[a], dq[a], qtol) << key << " difference population of atom " << a;
					dqm = std::max(dqm, std::abs(q[a] - dq[a]));
					sum += q[a];
				}
				EXPECT_NEAR(sum, 0.0, 1e-10);
				std::cout << "[tddft] " << mol << " " << method << " " << key << " max|dE| " << de << " max|df| " << df << " max|dq| " << dqm << "\n";
			}
	}

	//The doublet methyl radical (UHF and UKS, def2-SVP, DUSK's level-4 grid) against tests/tddft_occ/tddft_uks_reference.py
	//(PySCF get_ab diagonalised densely, grid level 9): the five lowest TDA and RPA roots and oscillator strengths (1e-5)
	void check_uks(const std::string& method, const double etol)
	{
		const auto ref = read_ref("ch3_" + method + "_uks");
		ASSERT_FALSE(ref.empty()) << "missing reference ch3 " << method;
		td_ground w = ground("ch3.xyz", method, 2);
		EXPECT_NEAR(w.r.energy, ref.at("energy")[0], method == "hf" ? 1e-8 : 1e-5) << "ground state";
		std::cout << "[tddft-uks] ground " << method << " dE " << w.r.energy - ref.at("energy")[0] << "\n";
		for (const char* kind : { "tda", "rpa" })
		{
			const dusk::TDResult r = solve(w, std::string(kind) == "tda", false, dusk::TDSolver::Auto);
			ASSERT_GE(r.states.size(), 5u) << kind;
			const auto& e = ref.at(std::string(kind) + "_e");
			const auto& f = ref.at(std::string(kind) + "_f");
			double de = 0, df = 0;
			for (int i = 0; i < 5; i++)
			{
				EXPECT_NEAR(r.states[i].energy, e[i], etol) << kind << " root " << i;
				EXPECT_NEAR(r.states[i].oscillator_strength, f[i], 1e-5) << kind << " f " << i;
				de = std::max(de, std::abs(r.states[i].energy - e[i]));
				df = std::max(df, std::abs(r.states[i].oscillator_strength - f[i]));
			}
			for (int i = 0; i < 5; i++) std::cout << "[tddft-uks-root] " << method << " " << kind << " " << i << " dusk " << std::setprecision(12) << r.states[i].energy << " pyscf " << e[i] << " d " << r.states[i].energy - e[i] << std::setprecision(6) << "\n";
			std::cout << "[tddft-uks] ch3 " << method << " " << kind << " max|dE| " << de << " max|df| " << df << " iterations " << r.iterations << " products " << r.products << "\n";
		}
	}

	std::map<std::string, std::map<std::string, double>> read_relaxed()
	{
		std::map<std::string, std::map<std::string, double>> r;
		std::ifstream in(td_dir() / "ref_water_relaxed.txt");
		for (std::string line; std::getline(in, line);)
		{
			std::stringstream l(line);
			std::string key, k;
			double v;
			l >> key;
			while (l >> k >> v) r[key][k] = v;
		}
		return r;
	}

	//tr(dP z) of per-spin AO difference densities
	double dz_of(const bite::Basis& b, const std::array<dusk::Matrix, 2>& dP)
	{
		const vec z = dipole(b, 2);
		return contract(dP[0].a, z.data()) + contract(dP[1].a, z.data());
	}

	//the basis the -occ route runs on for xyz: BasisSetLibrary's set as dusk_bite_basis gives it
	bite::Basis route_basis(const fs::path& xyz, const std::string& name)
	{
		const dusk::Molecule mol = dusk::read_xyz(xyz);
		ivec Z;
		std::vector<d3> pos;
		for (int a = 0; a < static_cast<int>(mol.atoms.size()); a++) {
			Z.push_back(mol.atoms[a].Z);
			pos.push_back(mol.atoms[a].position);
		}
		return dusk_bite_basis(dusk_input(Z, pos, 0, 1, *BasisSetLibrary::get_basis_set(name)));
	}

	//"  root k: <omega> Eh = ... eV, f = <f>" of the -occ route's log
	void logged_root(const std::string& log, const int k, double& omega, double& f)
	{
		const std::string tag = "  root " + std::to_string(k) + ": ";
		const size_t at = log.find(tag);
		ASSERT_NE(at, std::string::npos) << log;
		omega = std::stod(log.substr(at + tag.size()));
		f = std::stod(log.substr(log.find("f = ", at) + 4));
	}

	//Becke-partitioned atomic grids (NoSpherA2's AtomGrid, 590-point Lebedev) for the atoms of xyz and the shells of b
	void molecular_grid(const fs::path& xyz, const bite::Basis& b, vec& x, vec& y, vec& z, vec& w)
	{
		const dusk::Molecule mol = dusk::read_xyz(xyz);
		const int na = static_cast<int>(mol.atoms.size());
		vec ax(na), ay(na), az(na);
		ivec Z(na);
		for (int a = 0; a < na; a++) {
			ax[a] = mol.atoms[a].position[0];
			ay[a] = mol.atoms[a].position[1];
			az[a] = mol.atoms[a].position[2];
			Z[a] = mol.atoms[a].Z;
		}
		std::ostringstream log;
		const vec chi;
		const auto& sh = b.input_shells();
		for (int a = 0; a < na; a++) {
			double alpha_min[9] = { 0.0 }, alpha_max = 0.0;
			int max_l = 0;
			for (int s = 0; s < static_cast<int>(sh.size()); s++) {
				if (sh[s].atom != a) continue;
				const int l = sh[s].l;
				max_l = std::max(max_l, l);
				for (int e = 0; e < static_cast<int>(sh[s].exponents.size()); e++) {
					const double ex = sh[s].exponents[e];
					alpha_max = std::max(alpha_max, ex);
					if (alpha_min[l] == 0.0 || ex < alpha_min[l]) alpha_min[l] = ex;
				}
			}
			AtomGrid g(1e-12, 590, 590, Z[a], alpha_max, max_l, alpha_min, log);
			const int n = g.get_num_grid_points();
			vec gx(n), gy(n), gz(n), aw(n), bw(n), tw(n);
			g.get_grid(na, a, ax.data(), ay.data(), az.data(), Z.data(), gx.data(), gy.data(), gz.data(), aw.data(), bw.data(), tw.data(), chi);
			x.insert(x.end(), gx.begin(), gx.end());
			y.insert(y.end(), gy.begin(), gy.end());
			z.insert(z.end(), gz.begin(), gz.end());
			w.insert(w.end(), bw.begin(), bw.end());
		}
	}

	fs::path fresh_dir(const std::string& name)
	{
		const fs::path dir = fs::temp_directory_path() / (name + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
		fs::create_directories(dir);
		return dir;
	}
}

TEST(TddftOccTests, MethylRadicalUhfMatchesPyscf) { check_uks("hf", 1e-7); }
//2e-6: the E' pair (beta e' -> p_z) follows the UKS orbital energies, which differ from PySCF's at equal total energy
TEST(TddftOccTests, MethylRadicalUksPbeMatchesPyscf) { check_uks("pbe", 2e-6); }
TEST(TddftOccTests, MethylRadicalUksPbe0MatchesPyscf) { check_uks("pbe0", 2e-6); }

//The Z-vector relaxed difference density of water's first singlet (HF to 1e-7, PBE and PBE0 to 1e-6: the grids): tr(dP z) equals d omega / dF_z of PySCF's
//finite-field roots (tests/tddft_occ/tddft_relaxed_reference.py), and the unrelaxed one PySCF's unrelaxed value
TEST(TddftOccTests, RelaxedDensityMatchesFiniteField)
{
	const auto ref = read_relaxed();
	ASSERT_FALSE(ref.empty());
	for (const char* method : { "hf", "pbe", "pbe0" })
	{
		td_ground w = ground("water.xyz", method);
		for (const char* kind : { "tda", "rpa" })
		{
			const dusk::TDResult r = solve(w, std::string(kind) == "tda", false, dusk::TDSolver::Auto, 3, true);
			const dusk::ExcitedState& s = r.states[0];
			const auto& e = ref.at(std::string(method) + "_" + kind);
			const double rel = dz_of(w.basis, s.relaxed_difference_density), unrel = dz_of(w.basis, s.difference_density);
			std::cout << "[relaxed] water " << method << " " << kind << " omega " << s.energy << " (PySCF " << e.at("omega") << ") relaxed dz " << std::setprecision(10) << rel << " (finite field " << e.at("relaxed_dz") << ") unrelaxed " << unrel << " (" << e.at("unrelaxed_dz") << "), " << r.products << " products" << std::setprecision(6) << "\n";
			EXPECT_NEAR(unrel, e.at("unrelaxed_dz"), 1e-6) << method << " " << kind;
			EXPECT_NEAR(rel, e.at("relaxed_dz"), std::string(method) == "hf" ? 1e-7 : 1e-6) << method << " " << kind;
		}
	}
}

//B3LYP through the product path: the exchange fraction (0.2) on the K builds of the transition densities and the
//kernel of its semilocal part; the Davidson matches the dense matrices to 1e-8 Eh on water and formaldehyde
TEST(TddftOccTests, B3lypProductsMatchTheDenseMatrices)
{
	for (const char* mol : { "water.xyz", "formaldehyde.xyz" })
	{
		td_ground w = ground(mol, "b3lyp");
		for (int v = 0; v < 4; v++)
		{
			const bool tda = v < 2, triplet = v % 2;
			const auto r = solve(w, tda, triplet, dusk::TDSolver::Dense);
			const auto rd = solve(w, tda, triplet, dusk::TDSolver::Davidson);
			double dd = 0;
			for (int i = 0; i < 5; i++)
			{
				EXPECT_NEAR(rd.states[i].energy, r.states[i].energy, 1e-8) << mol << " variant " << v << " root " << i;
				EXPECT_NEAR(rd.states[i].oscillator_strength, r.states[i].oscillator_strength, 1e-7) << mol << " variant " << v << " f " << i;
				dd = std::max(dd, std::abs(rd.states[i].energy - r.states[i].energy));
			}
			std::cout << "[davidson] " << mol << " b3lyp " << (tda ? "tda" : "rpa") << (triplet ? " triplet" : " singlet") << " max|dE| " << dd << " omega0 " << std::setprecision(10) << r.states[0].energy << std::setprecision(6) << "\n";
		}
	}
}

TEST(TddftOccTests, WaterHfMatchesPyscf) { check("water", "hf", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, FormaldehydeHfMatchesPyscf) { check("formaldehyde", "hf", 1e-6, 1e-5, 1e-5); }
//its lowest RPA triplet is imaginary (a triplet instability of RHF ethylene): DUSK skips it as PySCF does
TEST(TddftOccTests, EthyleneHfMatchesPyscf) { check("ethylene", "hf", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, WaterPbeMatchesPyscf) { check("water", "pbe", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, WaterPbe0MatchesPyscf) { check("water", "pbe0", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, FormaldehydePbe0MatchesPyscf) { check("formaldehyde", "pbe0", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, EthylenePbeMatchesPyscf) { check("ethylene", "pbe", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, EthylenePbe0MatchesPyscf) { check("ethylene", "pbe0", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, FormaldehydePbeMatchesPyscf) { check("formaldehyde", "pbe", 1e-6, 1e-5, 1e-5); }

//-occ with method = "tddft": the toml route gives the roots PySCF gives (on grid level 5, dft_grid_max_angular = 590,
//hence 1e-6 with the route's default SCF convergence) and natural orbitals that hold the electrons
TEST(TddftOccTests, OccInputGivesTheExcitedStateDensity)
{
	const fs::path dir = fresh_dir("nos_tddft_occ_");
	std::ofstream(dir / "td.toml") << "threads = 2\n[scf]\ninput = \"" << (td_dir() / "water.xyz").generic_string()
		<< "\"\nmethod = \"tddft\"\nbasis = \"def2-svp\"\nmultiplicity = 1\nspherical = true\ndft_grid_max_angular = 590\ntd_functional = \"pbe0\"\ntd_roots = 3\n";
	std::ostringstream log;
	const WFN wave = wavefunction_from_toml(dir / "td.toml", 0, dir / "td_scf.log", log);
	const auto ref = read_ref("water_pbe0");
	for (int i = 0; i < 3; i++) {
		double omega = 0, f = 0;
		logged_root(log.str(), i, omega, f);
		EXPECT_NEAR(omega, ref.at("rpa_singlet_e")[i], 1e-6) << i;
	}
	double sum = 0;
	for (int i = 0; i < wave.get_nmo(); i++) sum += wave.get_MO_occ(i);
	EXPECT_NEAR(sum, 10.0, 1e-10);
	EXPECT_TRUE(fs::exists(dir / "td.molden"));
	EXPECT_TRUE(fs::exists(dir / "td.td_dens"));
	std::error_code ec;
	fs::remove_all(dir, ec);
}

//The -occ route writes <stem>.molden and <stem>.td_dens; the transition dipole of the exported AO transition density
//(bite's dipole integrals) is the solver's to 1e-10, and over the natural orbitals NoSpherA2 reads from the molden
//(WFN::computeMO on Becke-partitioned 590-point atomic grids) to 2e-5; the difference density holds no charge and
//D0 + dD gives the molden's occupations (load_td_density checks that)
TEST(TddftOccTests, ExportedTransitionDensityGivesTheSolversDipole)
{
	const fs::path dir = fresh_dir("nos_tddft_td_dens_");
	const fs::path xyz = td_dir() / "formaldehyde.xyz";
	std::ofstream(dir / "h2co.toml") << "threads = 2\n[scf]\ninput = \"" << xyz.generic_string()
		<< "\"\nmethod = \"tddft\"\nbasis = \"def2-svp\"\nmultiplicity = 1\nspherical = true\ntd_functional = \"pbe\"\ntd_roots = 3\ntd_root = 2\n";
	std::ostringstream log;
	wavefunction_from_toml(dir / "h2co.toml", 0, dir / "h2co_scf.log", log);
	double omega = 0, f = 0;
	logged_root(log.str(), 2, omega, f);
	ASSERT_GT(f, 1e-3);
	WFN wave(dir / "h2co.molden");
	TdDensity t;
	std::ostringstream llog;
	ASSERT_TRUE(load_td_density(wave, t, llog)) << llog.str();
	EXPECT_EQ(t.root, 2);
	EXPECT_NEAR(t.omega, omega, 1e-8);
	EXPECT_NEAR(2.0 / 3.0 * t.omega * (t.mu[0] * t.mu[0] + t.mu[1] * t.mu[1] + t.mu[2] * t.mu[2]), f, 1e-6);
	const bite::Basis b = route_basis(xyz, "def2-svp");
	const vec S = bite::overlap(b, b);
	EXPECT_NEAR(contract(t.dD.container(), S.data()), 0.0, 1e-10);
	EXPECT_NEAR(contract(t.D0.container(), S.data()), 16.0, 1e-8);
	const dMatrix2 Tm = t.mo(t.T);
	vec x, y, z, w;
	molecular_grid(xyz, b, x, y, z, w);
	double mu_grid[3] = { 0, 0, 0 };
	for (int p = 0; p < static_cast<int>(w.size()); p++) {
		const d3 r = { x[p], y[p], z[p] };
		const double rho = td_density_at(wave, Tm, r) * w[p];
		for (int c = 0; c < 3; c++) mu_grid[c] += rho * r[c];
	}
	for (int c = 0; c < 3; c++) {
		EXPECT_NEAR(contract(t.T.container(), dipole(b, c).data()), t.mu[c], 1e-10) << c;
		EXPECT_NEAR(mu_grid[c], t.mu[c], 2e-5) << c;
	}
	std::error_code ec;
	fs::remove_all(dir, ec);
}

//td_relaxed = true: the -occ route writes the relaxed density (CIS on water, so no grid enters): the exported dD gives
//PySCF's finite-field d omega / dF_z to 2e-6 (the toml's default SCF convergence) and its natural orbitals hold the 10 electrons
TEST(TddftOccTests, RelaxedKeySelectsTheZVectorDensity)
{
	const fs::path dir = fresh_dir("nos_tddft_relaxed_");
	const fs::path xyz = td_dir() / "water.xyz";
	std::ofstream(dir / "w.toml") << "threads = 2\n[scf]\ninput = \"" << xyz.generic_string()
		<< "\"\nmethod = \"cis\"\nbasis = \"def2-svp\"\nmultiplicity = 1\nspherical = true\ntd_roots = 3\ntd_relaxed = true\n";
	std::ostringstream log;
	const WFN nat = wavefunction_from_toml(dir / "w.toml", 0, dir / "w_scf.log", log);
	WFN wave(dir / "w.molden");
	TdDensity t;
	std::ostringstream llog;
	ASSERT_TRUE(load_td_density(wave, t, llog)) << llog.str();
	EXPECT_NE(log.str().find("relaxed (Z-vector"), std::string::npos) << log.str();
	const vec zz = dipole(route_basis(xyz, "def2-svp"), 2);
	EXPECT_NEAR(contract(t.dD.container(), zz.data()), read_relaxed().at("hf_tda").at("relaxed_dz"), 2e-6);
	double sum = 0;
	for (int i = 0; i < nat.get_nmo(); i++) sum += nat.get_MO_occ(i);
	EXPECT_NEAR(sum, 10.0, 1e-8);
	std::error_code ec;
	fs::remove_all(dir, ec);
}

//-occ on the doublet methyl radical (CIS on UHF, unrelaxed and Z-vector relaxed): the wavefunction the route returns (what the HAR
//density is built from) holds the TOTAL excited-state density D0 + dD of the .td_dens file to 1e-8 and the electron counts per spin,
//the file reads back beside the molden with both spins' orbitals and occupations,
//and its spin density is that of an independent DUSK run (5e-5: the toml's SCF convergence against the test's tight one)
TEST(TddftOccTests, OpenShellOccRouteHoldsTheTotalAndSpinDensity)
{
	td_ground w = ground("ch3.xyz", "hf", 2);
	for (const bool relaxed : { false, true }) {
		const fs::path dir = fresh_dir("nos_tddft_uhf_");
		std::ofstream(dir / "m.toml") << "threads = 2\n[scf]\ninput = \"" << (td_dir() / "ch3.xyz").generic_string()
			<< "\"\nmethod = \"cis\"\nbasis = \"def2-svp\"\nmultiplicity = 2\nspherical = true\ntd_roots = 3\ntd_relaxed = " << (relaxed ? "true" : "false") << "\n";
		std::ostringstream log;
		const WFN wave = wavefunction_from_toml(dir / "m.toml", 0, dir / "m_scf.log", log);
		EXPECT_EQ(log.str().find("singlet"), std::string::npos) << log.str();
		EXPECT_TRUE(fs::exists(dir / "m.molden"));
		const dusk::TDResult res = solve(w, true, false, dusk::TDSolver::Auto, 3, relaxed);
		const auto& dd = relaxed ? res.states[0].relaxed_difference_density : res.states[0].difference_density;
		const int nbf = static_cast<int>(w.r.wfn.nbf), nmo = static_cast<int>(w.r.wfn.nmo);
		ASSERT_EQ(wave.get_nmo(), 2 * nmo);
		//AO spin densities of the written orbitals and occupations
		vec Da(nbf * nbf, 0.0), Db(nbf * nbf, 0.0);
		double na = 0, nb = 0;
		const dMatrix2& C = wave.get_MO_sph();
		for (int s = 0; s < 2; s++)
			for (int k = 0; k < nmo; k++) {
				const double o = wave.get_MO_occ(s * nmo + k);
				(s == 0 ? na : nb) += o;
				vec& Dm = s == 0 ? Da : Db;
				for (int i = 0; i < nbf; i++)
					for (int j = 0; j < nbf; j++) Dm[i * nbf + j] += o * C(s * nbf + i, k) * C(s * nbf + j, k);
			}
		EXPECT_NEAR(na, w.r.wfn.nalpha, 1e-8);
		EXPECT_NEAR(nb, w.r.wfn.nbeta, 1e-8);
		//D0 + dD of the side file, read back beside the molden: both spins' orbitals and occupations
		TdDensity t;
		std::ostringstream llog;
		ASSERT_TRUE(load_td_density(WFN(dir / "m.molden"), t, llog)) << llog.str();
		ASSERT_EQ(static_cast<int>(t.Cb.extent(0)), nbf);
		for (int k = 0; k < 2 * nmo; k++) EXPECT_NEAR(t.occ[k], wave.get_MO_occ(k), 1e-10) << k;
		const dMatrix2 dm = wave.get_dm();
		double dtot = 0, dside = 0, dspin = 0, dtot_ref = 0;
		for (int i = 0; i < nbf * nbf; i++) {
			const double tot = Da[i] + Db[i];
			dtot = std::max(dtot, std::abs(tot - dm.data()[i]));
			dside = std::max(dside, std::abs(tot - (t.D0.data()[i] + t.dD.data()[i])));
			const double spin_ref = (w.r.wfn.D[0].a[i] + dd[0].a[i]) - (w.r.wfn.D[1].a[i] + dd[1].a[i]);
			dspin = std::max(dspin, std::abs(Da[i] - Db[i] - spin_ref));
			dtot_ref = std::max(dtot_ref, std::abs(tot - (w.r.wfn.D[0].a[i] + dd[0].a[i] + w.r.wfn.D[1].a[i] + dd[1].a[i])));
		}
		std::cout << "[tddft-uhf-density] relaxed " << relaxed << " |D_orbitals - D_wfn| " << dtot << " |D_orbitals - (D0+dD) of td_dens| " << dside
			<< " |D_orbitals - independent total| " << dtot_ref << " |spin - independent| " << dspin << "\n";
		EXPECT_LT(dtot, 1e-10);
		EXPECT_LT(dside, 1e-8);
		EXPECT_LT(dtot_ref, 5e-5);
		EXPECT_LT(dspin, 5e-5);
		std::error_code ec;
		fs::remove_all(dir, ec);
	}
}

//A later HAR cycle starts the DUSK SCF from the orbitals the previous cycle left in <stem>.owf.fchk (written beside the working
//directory); a missing, truncated or other-molecule file falls back to SAD, the energy is the same to 1e-8 either way
TEST(TddftOccTests, LaterCycleStartsFromThePreviousOrbitalsAndFallsBackToSad)
{
	const fs::path dir = fresh_dir("nos_guess_");
	const fs::path old = fs::current_path();
	const std::string water = (td_dir() / "water.xyz").generic_string();
	fs::current_path(dir);
	struct restore { fs::path p; ~restore() { fs::current_path(p); } } back{ old };
	std::ofstream("g.toml") << "threads = 2\n[scf]\ninput = \"" << water
		<< "\"\nmethod = \"hf\"\nbasis = \"def2-svp\"\nmultiplicity = 1\nspherical = true\noutput = \"fchk\"\n";
	const auto run = [&](bool& guessed, int& iterations, double& energy) {
		std::ostringstream log;
		wavefunction_from_toml(dir / "g.toml", 0, dir / "g_scf.log", log);
		std::ifstream f(dir / "g_scf.log");
		const std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
		guessed = text.find("start guess: the orbitals of") != std::string::npos;
		const size_t at = text.rfind("converged in ");
		ASSERT_NE(at, std::string::npos) << text;
		iterations = std::stoi(text.substr(at + 13));
		energy = std::stod(text.substr(text.find("E = ", at) + 4));
	};
	bool guessed = true;
	int it0 = 0, it1 = 0, it2 = 0, it3 = 0, it4 = 0;
	double e0 = 0, e1 = 0, e2 = 0, e3 = 0, e4 = 0;
	run(guessed, it0, e0);
	EXPECT_FALSE(guessed) << "the first cycle has no previous orbitals";
	ASSERT_TRUE(fs::exists("g.owf.fchk"));
	run(guessed, it1, e1);
	EXPECT_TRUE(guessed);
	EXPECT_LT(it1, it0);
	EXPECT_NEAR(e1, e0, 1e-8);
	//one H moved by 0.01 A: from the previous orbitals with DIIS, the energy as from SAD
	{
		const auto scf = [&](const double h, const std::string& guess) {
			std::ofstream("moved.xyz") << "3\n\nO 0 0 0.117\nH 0 0.757 " << h << "\nH 0 -0.757 -0.469\n";
			std::ofstream("s.toml") << "threads = 2\n[scf]\ninput = \"moved.xyz\"\nmethod = \"r2scan\"\nbasis = \"def2-svp\"\noutput = \"fchk\"\nguess = \"" << guess << "\"\n";
			std::ostringstream log;
			wavefunction_from_toml(dir / "s.toml", 0, dir / "s_scf.log", log);
			std::ifstream f(dir / "s_scf.log");
			return std::string((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
		};
		const auto E = [](const std::string& t) { return std::stod(t.substr(t.find("E = ", t.rfind("converged in ")) + 4)); };
		scf(-0.469, "sad");
		const std::string warm = scf(-0.479, "auto");
		EXPECT_NE(warm.find("start guess: the orbitals of"), std::string::npos) << warm;
		EXPECT_EQ(warm.find("TRAH"), std::string::npos) << warm;
		EXPECT_NEAR(E(warm), E(scf(-0.479, "sad")), 1e-7);
	}
	std::string text;
	{ std::ifstream f("g.owf.fchk"); text.assign((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>()); }
	//truncated in the orbitals
	{ std::ofstream("g.owf.fchk") << text.substr(0, text.find("Alpha MO coefficients") + 200); }
	run(guessed, it2, e2);
	EXPECT_FALSE(guessed);
	EXPECT_NEAR(e2, e0, 1e-8);
	//another molecule: the first atom's atomic number changed
	{
		std::ifstream f("g.owf.fchk");
		std::string whole((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
		const size_t head = whole.find("Atomic numbers"), val = whole.find('\n', head) + 1;
		whole[whole.find_first_not_of(' ', val)] = whole[whole.find_first_not_of(' ', val)] == '8' ? '9' : '8';
		std::ofstream("g.owf.fchk") << whole;
	}
	run(guessed, it3, e3);
	EXPECT_FALSE(guessed);
	EXPECT_NEAR(e3, e0, 1e-8);
	//cut off before the atomic numbers: falls back instead of stopping on the missing heading
	{ std::ofstream("g.owf.fchk") << text.substr(0, text.find("Atomic numbers")); }
	run(guessed, it3, e3);
	EXPECT_FALSE(guessed);
	EXPECT_NEAR(e3, e0, 1e-8);
	//guess = "sad" ignores a fitting file
	fs::remove("g.owf.fchk");
	std::ofstream("g.toml", std::ios::app) << "guess = \"sad\"\n";
	run(guessed, it4, e4);
	run(guessed, it4, e4);
	EXPECT_FALSE(guessed);
	EXPECT_NEAR(e4, e0, 1e-8);
	std::cout << "[guess] iterations: sad " << it0 << " previous orbitals " << it1 << " fallbacks " << it2 << " " << it3 << "\n";
	fs::current_path(old);
	std::error_code ec;
	fs::remove_all(dir, ec);
}

//Range-separated hybrids: exact exchange (alpha + beta) K - beta K_erf in the dense matrices and the products alike
//(the Davidson check in check())
TEST(TddftOccTests, WaterCamB3lypMatchesPyscf) { check("water", "cam-b3lyp", 1e-6, 1e-5, 1e-5); }
//wB97X: libxc 6.2.2 against PySCF's 7.1.2
TEST(TddftOccTests, WaterWb97xMatchesPyscf) { check("water", "wb97x", 5e-6, 1e-5, 1e-5); }

//Meta-GGAs through the products only (DUSK's meta-GGA kernels are finite differences of V_xc); r2SCAN: libxc 6.2.2
//against PySCF's 7.1.2
TEST(TddftOccTests, WaterTpssMatchesPyscf) { check("water", "tpss", 1e-6, 1e-5, 1e-5); }
TEST(TddftOccTests, WaterR2scanMatchesPyscf) { check("water", "r2scan", 1e-4, 5e-5, 5e-5); }
