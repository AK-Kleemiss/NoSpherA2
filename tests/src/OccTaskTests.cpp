//-occ's SCF tasks and options on DUSK: task = opt / freq / opt+freq, dispersion (D3, D4), the implicit solvent, X2C and COSX;
//task = path / ts / scan.
//Water HF/STO-3G against the literature minimum (r(OH) 0.989 A, HOH 100.0 deg, -74.965901 Eh) and harmonic frequencies (2170,
//4140, 4391 cm^-1, CCCBDB); analytic Hessians against central differences of gradients; dispersion energies against DUSK's own
//D3/D4 at the same geometry; and every refusal the keys bring.
#include "pch.h"
#include <gtest/gtest.h>

#include "core/wfn/ccsd_density.h"
#include "core/base/convenience.h"
#include "core/wfn/wfn_class.h"
#include <dusk/d3.hpp>
#include <dusk/d4.hpp>
#include <dusk/solvent.hpp>
#include <dusk/scf.hpp>
#undef I

#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>

namespace
{
	std::filesystem::path tmp_dir()
	{
		const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_occ_task_" + std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()));
		std::filesystem::create_directories(d);
		return d;
	}

	std::filesystem::path water_xyz() { return nos_test_repo_root() / "tests" / "ccsd_water" / "water.xyz"; }

	std::filesystem::path toml(const std::string& stem, const std::string& method, const std::string& basis, const std::string& extra, const std::filesystem::path& xyz = water_xyz())
	{
		const std::filesystem::path f = tmp_dir() / (stem + ".toml");
		std::ofstream(f) << "[scf]\ninput = \"" << xyz.generic_string() << "\"\nmethod = \"" << method << "\"\nbasis = \"" << basis << "\"\n" << extra;
		return f;
	}

	std::string read_text(const std::filesystem::path& f)
	{
		std::ifstream in(f);
		std::stringstream s;
		s << in.rdbuf();
		return s.str();
	}

	struct run
	{
		WFN wfn;
		std::string log, scf_log;
	};

	run occ(const std::filesystem::path& f)
	{
		std::ostringstream log;
		const std::filesystem::path s = tmp_dir() / (f.stem().string() + "_scf.log");
		WFN w = wavefunction_from_toml(f, 0, s, log);
		return { std::move(w), log.str(), read_text(s) };
	}

	double number_after(const std::string& text, const std::string& key)
	{
		const size_t at = text.find(key);
		if (at == std::string::npos) return NAN;
		return std::stod(text.substr(at + key.size()));
	}

	//the "mode k freq mass" lines of the frequency block
	vec frequencies(const std::string& log)
	{
		vec f;
		std::istringstream in(log);
		std::string line, w;
		while (std::getline(in, line)) {
			std::istringstream s(line);
			int k;
			double v;
			if (s >> w && w == "mode" && s >> k >> v) f.push_back(v);
		}
		return f;
	}

	struct water_geometry
	{
		double r1, r2, angle;
	};

	//the three atoms of an xyz file (angstrom), O first
	water_geometry geometry_of(const std::filesystem::path& xyz)
	{
		std::ifstream in(xyz);
		int n;
		std::string title, e;
		in >> n;
		std::getline(in, title);
		std::getline(in, title);
		d3 p[3];
		for (int a = 0; a < 3; a++) in >> e >> p[a][0] >> p[a][1] >> p[a][2];
		d3 u, v;
		for (int x = 0; x < 3; x++) u[x] = p[1][x] - p[0][x], v[x] = p[2][x] - p[0][x];
		const double r1 = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]), r2 = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
		return { r1, r2, std::acos((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (r1 * r2)) * 180.0 / constants::PI };
	}

	int frames(const std::filesystem::path& xyz)
	{
		std::ifstream in(xyz);
		std::string line;
		int n = 0;
		while (std::getline(in, line))
			if (line == "3") n++;
		return n;
	}

	//an xyz file (angstrom) in the test's folder
	std::filesystem::path structure(const std::string& name, const std::string& atoms)
	{
		const std::filesystem::path f = tmp_dir() / name;
		std::ofstream(f) << std::count(atoms.begin(), atoms.end(), '\n') << "\n" << name << "\n" << atoms;
		return f;
	}

	const std::string hcn = "C 0 0 0\nN 0 0 1.15\nH 0 0.05 -1.07\n", hnc = "C 0 0 0\nN 0 0 1.17\nH 0 0.05 2.16\n";

	//a file of a search, whole: every brace and bracket closed
	std::string whole_json(const std::filesystem::path& f)
	{
		const std::string t = read_text(f);
		EXPECT_FALSE(t.empty()) << f;
		EXPECT_EQ(std::count(t.begin(), t.end(), '{'), std::count(t.begin(), t.end(), '}')) << f;
		EXPECT_EQ(std::count(t.begin(), t.end(), '['), std::count(t.begin(), t.end(), ']')) << f;
		return t;
	}

	int count_of(const std::string& text, const std::string& what)
	{
		int n = 0;
		for (size_t at = text.find(what); at != std::string::npos; at = text.find(what, at + 1)) n++;
		return n;
	}

	constexpr double cm_per_hartree = 219474.6313705;
	const vec hf_sto3g_water_freq = { 2170.0, 4140.0, 4391.0 };
}

//the sets that had lost functions, HF of water against ORCA 6.1 (exact integrals): the first ones did not run at all
TEST(OccTaskTests, SetsWithSharedExponentsGiveOrcasEnergies)
{
	const std::vector<std::pair<std::string, double>> orca = { { "6-31G(d,p)", -76.022611067375 }, { "6-311G(d,p)", -76.046408744435 }, { "6-311++G(2d,2p)", -76.056113337137 },
		{ "x2c-SVPall", -75.959215364376 }, { "x2c-TZVPall", -76.055534238667 }, { "x2c-TZVPPall", -76.059010967295 } };
	for (int i = 0; i < static_cast<int>(orca.size()); i++)
		EXPECT_NEAR(occ(toml("set_" + std::to_string(i), "hf", orca[i].first, "")).wfn.get_total_energy(), orca[i].second, 1e-6) << orca[i].first;
	std::filesystem::remove_all(tmp_dir());
}

//task = "opt" reaches the HF/STO-3G minimum of water, writes it and every step, and the wavefunction is the one there
TEST(OccTaskTests, OptReachesTheHfSto3gMinimumOfWater)
{
	const run r = occ(toml("opt", "hf", "sto-3g", "task = \"opt\"\nopt_convergence = \"tight\"\n"));
	const std::filesystem::path xyz = tmp_dir() / "opt.opt.xyz", traj = tmp_dir() / "opt.opt_traj.xyz";
	ASSERT_TRUE(std::filesystem::exists(xyz)) << r.log;
	EXPECT_NE(r.log.find("Geometry optimisation (tight criteria)"), std::string::npos) << r.log;
	EXPECT_NE(r.scf_log.find("opt step "), std::string::npos);
	EXPECT_GE(frames(traj), 2);
	const water_geometry g = geometry_of(xyz);
	EXPECT_NEAR(g.r1, 0.989, 2e-3);
	EXPECT_NEAR(g.r2, g.r1, 1e-4);
	EXPECT_NEAR(g.angle, 100.0, 0.3);
	EXPECT_NEAR(r.wfn.get_total_energy(), -74.965901, 2e-5);
	std::ifstream in(xyz);
	int n;
	std::string title, e;
	in >> n;
	std::getline(in, title);
	std::getline(in, title);
	for (int a = 0; a < 3; a++) {
		double p[3];
		in >> e >> p[0] >> p[1] >> p[2];
		for (int x = 0; x < 3; x++) EXPECT_NEAR(constants::bohr2ang(r.wfn.get_atom_coordinate(a, x)), p[x], 1e-7) << a << " " << x;
	}
	in.close();
	std::cout << "r(OH) " << g.r1 << " A, HOH " << g.angle << " deg, E " << std::setprecision(10) << r.wfn.get_total_energy() << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//method = "uff": a flat drawing of methanol becomes a molecule, with the files of any optimisation and no wavefunction; water without bonds
TEST(OccTaskTests, UffCleansUpADrawing)
{
	const std::filesystem::path drawn = structure("drawn.xyz", "C 0 0 0\nO 1 0 0\nH 1.5 0.8 0\nH -1 0 0\nH 0 1 0\nH 0 -1 0\n");
	std::ostringstream log;
	const std::filesystem::path f = toml("uff", "uff", "", "task = \"opt\"\nbonds = \"1-2:1, 2-3:1, 1-4:1, 1-5:1, 1-6\"\n", drawn);
	ASSERT_TRUE(uff_from_toml(f, tmp_dir() / "uff_scf.log", log));
	EXPECT_NE(log.str().find("UFF force field, its default criteria): converged after"), std::string::npos) << log.str();
	EXPECT_NE(log.str().find("no wavefunction"), std::string::npos) << log.str();
	EXPECT_NE(read_text(tmp_dir() / "uff_scf.log").find("opt step   1"), std::string::npos);
	EXPECT_GT(count_of(read_text(tmp_dir() / "uff.opt_traj.xyz"), "step "), 5);
	std::ifstream in(tmp_dir() / "uff.opt.xyz");
	int n = 0;
	std::string title, e;
	in >> n;
	std::getline(in, title);
	std::getline(in, title);
	ASSERT_EQ(n, 6);
	EXPECT_NE(title.find("task=opt, UFF, E = "), std::string::npos) << title;
	std::vector<d3> p(6);
	for (int a = 0; a < 6; a++) in >> e >> p[a][0] >> p[a][1] >> p[a][2];
	in.close();
	const auto r = [&](const int a, const int b) { return std::sqrt(std::pow(p[a][0] - p[b][0], 2) + std::pow(p[a][1] - p[b][1], 2) + std::pow(p[a][2] - p[b][2], 2)); };
	EXPECT_NEAR(r(0, 1), 1.398, 0.005); //RDKit's UFF: 1.398, 0.992, 1.111
	EXPECT_NEAR(r(1, 2), 0.992, 0.005);
	for (int a = 3; a < 6; a++) {
		EXPECT_NEAR(r(0, a), 1.11, 0.01);
		for (int b = 3; b < a; b++) EXPECT_NEAR(r(a, b), 1.80, 0.04);
	}
	ASSERT_TRUE(uff_from_toml(toml("water", "uff", "", "task = \"opt\"\nopt_convergence = \"tight\"\n"), tmp_dir() / "water_scf.log", log));
	const water_geometry g = geometry_of(tmp_dir() / "water.opt.xyz");
	EXPECT_NEAR(g.r1, 0.990, 2e-3);
	EXPECT_NEAR(g.angle, 104.51, 0.05);
	EXPECT_FALSE(uff_from_toml(toml("hf", "hf", "sto-3g", "task = \"opt\"\n"), tmp_dir() / "hf_scf.log", log));
	EXPECT_FALSE(std::filesystem::exists(tmp_dir() / "hf.opt.xyz"));
	std::filesystem::remove_all(tmp_dir());
}

//The tight functions of Br on DUSK's fixed DFT grid: the analytic Hessian alone gives 794i cm^-1, differences of gradients 333.2 and
//experiment 325
TEST(OccTaskTests, AnalyticDftFrequencyOfBromineIsTheDifferences)
{
	const run r = occ(toml("br", "pbe", "def2-tzvp", "task = \"freq\"\nfreq_method = \"analytic\"\n", structure("br2.xyz", "Br 0 0 0\nBr 0 0 2.2813\n")));
	const vec w = frequencies(r.log);
	ASSERT_EQ(w.size(), 1u) << r.log;
	EXPECT_NEAR(w[0], 333.2, 2.0);
	EXPECT_NE(r.log.find("the fixed DFT grid held the atoms"), std::string::npos);
	std::filesystem::remove_all(tmp_dir());
}

//opt+freq with the analytic Hessian gives the literature frequencies of the minimum, central differences of gradients there
//the same ones, the zero-point energy is half their sum and the molden file holds them
TEST(OccTaskTests, AnalyticAndDifferenceFrequenciesOfWaterAgree)
{
	const run a = occ(toml("optfreq", "hf", "sto-3g", "task = \"opt+freq\"\nopt_convergence = \"tight\"\nfreq_method = \"analytic\"\n"));
	EXPECT_NE(a.log.find("analytic Hessian, 3 modes"), std::string::npos) << a.log;
	const vec fa = frequencies(a.log);
	ASSERT_EQ(fa.size(), 3u) << a.log;
	for (int k = 0; k < 3; k++) EXPECT_NEAR(fa[k], hf_sto3g_water_freq[k], 3.0) << k;
	EXPECT_NE(a.log.find("Relaxed force constants"), std::string::npos);
	EXPECT_EQ(a.log.find("WARNING: the largest gradient"), std::string::npos);
	double zpe = 0.0;
	for (int k = 0; k < 3; k++) zpe += 0.5 * fa[k] / cm_per_hartree;
	EXPECT_NEAR(number_after(a.log, "zero-point energy "), zpe, 1e-7);
	std::ifstream mf(tmp_dir() / "optfreq.freq.molden");
	std::string head, line;
	std::getline(mf, head);
	std::getline(mf, line);
	ASSERT_EQ(line, "[FREQ]");
	for (int k = 0; k < 3; k++) {
		double v;
		mf >> v;
		EXPECT_NEAR(v, fa[k], 1e-2) << k;
	}
	mf.close();
	const run d = occ(toml("fd", "hf", "sto-3g", "task = \"freq\"\nfreq_method = \"fd\"\n", tmp_dir() / "optfreq.opt.xyz"));
	EXPECT_NE(d.log.find("central differences of "), std::string::npos) << d.log;
	const vec fd = frequencies(d.log);
	ASSERT_EQ(fd.size(), 3u) << d.log;
	for (int k = 0; k < 3; k++) EXPECT_NEAR(fd[k], fa[k], 1.0) << k;
	std::cout << "analytic " << fa[0] << " " << fa[1] << " " << fa[2] << ", differences " << fd[0] << " " << fd[1] << " " << fd[2] << " cm^-1" << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//D3 and D4 are logged as DUSK computes them at the geometry and leave the SCF energy and wavefunction alone
TEST(OccTaskTests, DispersionIsLoggedAndLeavesTheScf)
{
	const run none = occ(toml("none", "hf", "def2-svp", ""));
	const run bj = occ(toml("bj", "hf", "def2-svp", "dispersion = \"d3bj\"\n"));
	const run zero = occ(toml("zero", "hf", "def2-svp", "dispersion = \"d3zero\"\n"));
	const run d4 = occ(toml("d4", "hf", "def2-svp", "dispersion = \"d4\"\n"));
	const dusk::Molecule mol = dusk::read_xyz(water_xyz());
	const double e_bj = dusk::d3_dispersion(mol, dusk::d3_parameters("hf", dusk::D3Damping::bj)).energy, e_zero = dusk::d3_dispersion(mol, dusk::d3_parameters("hf", dusk::D3Damping::zero)).energy,
		e_d4 = dusk::d4_dispersion(mol, dusk::d4_parameters("hf"), 0).energy;
	EXPECT_NEAR(number_after(bj.log, "E(dispersion D3BJ) = "), e_bj, 1e-10) << bj.log;
	EXPECT_NEAR(number_after(zero.log, "E(dispersion D3ZERO) = "), e_zero, 1e-10) << zero.log;
	EXPECT_NEAR(number_after(d4.log, "E(dispersion D4) = "), e_d4, 1e-10) << d4.log;
	for (const double e : { e_bj, e_zero, e_d4 }) {
		EXPECT_LT(e, 0.0);
		EXPECT_GT(e, -5e-3);
	}
	EXPECT_NE(bj.scf_log.find("DUSK options: dispersion d3bj"), std::string::npos) << bj.scf_log;
	EXPECT_EQ(none.scf_log.find("DUSK options:"), std::string::npos);
	for (const run* r : { &bj, &zero, &d4 }) EXPECT_NEAR(r->wfn.get_total_energy(), none.wfn.get_total_energy(), 1e-9);
	std::filesystem::remove_all(tmp_dir());
}

//With D3 or D4 the optimiser descends E(SCF) + E(dispersion): the energy it reports is the SCF energy of the final geometry plus its dispersion
//energy, and the analytic Hessian plus the dispersion's difference Hessian gives the frequencies central differences of the full gradient give
TEST(OccTaskTests, DispersionEntersTheOptimisationAndTheHessian)
{
	for (const auto& [key, name] : { std::pair<std::string, std::string>{ "d3bj", "D3BJ" }, { "d4", "D4" } }) {
		const run a = occ(toml(key + "opt", "hf", "sto-3g", "task = \"opt+freq\"\nopt_convergence = \"tight\"\ndispersion = \"" + key + "\"\nfreq_method = \"analytic\"\n"));
		const double e_opt = number_after(a.log, "energy and gradient evaluations, E = ");
		EXPECT_NEAR(e_opt, a.wfn.get_total_energy() + number_after(a.log, "E(dispersion " + name + ") = "), 1e-8) << a.log;
		const vec fa = frequencies(a.log);
		ASSERT_EQ(fa.size(), 3u) << a.log;
		const run d = occ(toml(key + "fd", "hf", "sto-3g", "task = \"freq\"\ndispersion = \"" + key + "\"\nfreq_method = \"fd\"\n", tmp_dir() / (key + "opt.opt.xyz")));
		const vec fd = frequencies(d.log);
		ASSERT_EQ(fd.size(), 3u) << d.log;
		for (int k = 0; k < 3; k++) EXPECT_NEAR(fd[k], fa[k], 1.0) << key << " " << k;
	}
	std::filesystem::remove_all(tmp_dir());
}

//Water in water: the reaction field lowers the SCF energy, E(solvation) is logged, a dielectric constant stands for the name,
//IEF-PCM is within 2 % of C-PCM's at this eps but not equal, and COSMO's (eps - 1)/(eps + 1/2) scales C-PCM's (eps - 1)/eps by about eps/(eps + 1/2)
TEST(OccTaskTests, ImplicitSolventLowersTheEnergy)
{
	const double eps = dusk::solvent_epsilon("water");
	std::ostringstream num;
	num << std::setprecision(17) << eps;
	const run gas = occ(toml("gas", "hf", "def2-svp", ""));
	const run cpcm = occ(toml("cpcm", "hf", "def2-svp", "solvent = \"water\"\n"));
	const run by_eps = occ(toml("eps", "hf", "def2-svp", "solvent = \"" + num.str() + "\"\n"));
	const run iefpcm = occ(toml("iefpcm", "hf", "def2-svp", "solvent = \"water\"\nsolvent_model = \"iefpcm\"\n"));
	const run cosmo = occ(toml("cosmo", "hf", "def2-svp", "solvent = \"water\"\nsolvent_model = \"cosmo\"\n"));
	const double es = number_after(cpcm.log, "E(solvation) = ");
	EXPECT_LT(es, -2e-3) << cpcm.log;
	EXPECT_GT(es, -3e-2);
	EXPECT_LT(cpcm.wfn.get_total_energy(), gas.wfn.get_total_energy());
	EXPECT_NE(cpcm.scf_log.find("DUSK options: solvent water (C-PCM, eps = "), std::string::npos) << cpcm.scf_log;
	EXPECT_NEAR(by_eps.wfn.get_total_energy(), cpcm.wfn.get_total_energy(), 1e-9);
	EXPECT_NE(iefpcm.scf_log.find("(IEF-PCM, eps = "), std::string::npos) << iefpcm.scf_log;
	EXPECT_NE(cosmo.scf_log.find("(COSMO, eps = "), std::string::npos) << cosmo.scf_log;
	const double ief = number_after(iefpcm.log, "E(solvation) = ") / es;
	EXPECT_GT(ief, 0.98);
	EXPECT_LT(ief, 0.999);
	const double ratio = number_after(cosmo.log, "E(solvation) = ") / es;
	EXPECT_NEAR(ratio, eps / (eps + 0.5), 2e-3) << ratio;
	std::cout << "E(solvation) C-PCM " << es << ", IEF-PCM/C-PCM " << number_after(iefpcm.log, "E(solvation) = ") / es << ", COSMO/C-PCM " << ratio << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//The reaction field has no analytic second derivative, so freq_method = "auto" with a solvent takes central differences of
//the solvated gradient: its frequencies are freq_method = "fd"'s, and not those of the gas phase
TEST(OccTaskTests, SolventFrequenciesGoByDifferences)
{
	const run a = occ(toml("auto", "hf", "sto-3g", "task = \"freq\"\nsolvent = \"water\"\n"));
	EXPECT_NE(a.log.find("central differences of "), std::string::npos) << a.log;
	const run d = occ(toml("fd", "hf", "sto-3g", "task = \"freq\"\nsolvent = \"water\"\nfreq_method = \"fd\"\n"));
	const run g = occ(toml("gas", "hf", "sto-3g", "task = \"freq\"\nfreq_method = \"fd\"\n"));
	const vec fa = frequencies(a.log), fd = frequencies(d.log), fg = frequencies(g.log);
	ASSERT_EQ(fa.size(), 3u) << a.log;
	ASSERT_EQ(fd.size(), 3u) << d.log;
	ASSERT_EQ(fg.size(), 3u) << g.log;
	double moved = 0.0;
	for (int k = 0; k < 3; k++) {
		EXPECT_NEAR(fa[k], fd[k], 1e-2) << k;
		moved = std::max(moved, std::abs(fa[k] - fg[k]));
	}
	EXPECT_GT(moved, 1.0);
	std::filesystem::remove_all(tmp_dir());
}

//the form Olex2 writes: output as a list, and the wavefunction beside the input, not in the working directory
TEST(OccTaskTests, OutputListAndPlace)
{
	const run r = occ(toml("listed", "hf", "sto-3g", "output = [\"fchk\"]\n"));
	const std::filesystem::path f = tmp_dir() / "listed.owf.fchk";
	ASSERT_TRUE(std::filesystem::exists(f)) << r.log;
	EXPECT_FALSE(std::filesystem::exists("listed.owf.fchk"));
	EXPECT_NEAR(WFN(f).get_total_energy(), r.wfn.get_total_energy(), 1e-6);
	std::filesystem::remove_all(tmp_dir());
}

//with a df-basis the exchange is COSX unless jk says otherwise; "ri" and "exact" give their own energies
TEST(OccTaskTests, CosxIsTheDefaultWithAFittingBasis)
{
	const std::string df = "df-basis = \"def2-universal-jkfit\"\n";
	const run def = occ(toml("def", "hf", "def2-svp", df)), cosx = occ(toml("cosx", "hf", "def2-svp", df + "jk = \"cosx\"\n")), ri = occ(toml("ri", "hf", "def2-svp", df + "jk = \"ri\"\n")),
		exact = occ(toml("exact", "hf", "def2-svp", df + "jk = \"exact\"\n")), four = occ(toml("four", "hf", "def2-svp", ""));
	EXPECT_NE(def.scf_log.find("cosx grid 1"), std::string::npos) << def.scf_log;
	EXPECT_EQ(ri.scf_log.find("cosx"), std::string::npos) << ri.scf_log;
	EXPECT_NEAR(def.wfn.get_total_energy(), cosx.wfn.get_total_energy(), 1e-9);
	EXPECT_GT(std::abs(def.wfn.get_total_energy() - ri.wfn.get_total_energy()), 1e-7);
	EXPECT_LT(std::abs(def.wfn.get_total_energy() - ri.wfn.get_total_energy()), 1e-3);
	EXPECT_NEAR(exact.wfn.get_total_energy(), four.wfn.get_total_energy(), 1e-9);
	std::cout << "E(COSX) - E(exact) " << def.wfn.get_total_energy() - exact.wfn.get_total_energy() << ", E(RI) - E(exact) " << ri.wfn.get_total_energy() - exact.wfn.get_total_energy() << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//sfX2C-1e lowers the energy of water by the scalar-relativistic correction of the oxygen core (about 0.05 Eh)
TEST(OccTaskTests, X2cLowersTheEnergyOfWater)
{
	const run nr = occ(toml("nr", "hf", "def2-svp", ""));
	const run x2c = occ(toml("x2c", "hf", "def2-svp", "relativistic = \"x2c\"\n"));
	EXPECT_NE(x2c.scf_log.find("DUSK options: x2c"), std::string::npos) << x2c.scf_log;
	const double d = x2c.wfn.get_total_energy() - nr.wfn.get_total_energy();
	EXPECT_LT(d, -0.03) << d;
	EXPECT_GT(d, -0.08) << d;
	std::cout << "E(X2C) - E " << d << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//X2C has DUSK's gradient (with a finite-difference X2C term) but no analytic Hessian: task = "opt+freq" optimises and takes the
//frequencies by differences, which for water stay within a few cm^-1 of the non-relativistic ones
TEST(OccTaskTests, X2cOptimisesAndTakesFrequenciesByDifferences)
{
	const run r = occ(toml("x2c", "hf", "sto-3g", "task = \"opt+freq\"\nopt_convergence = \"tight\"\nrelativistic = \"x2c\"\n"));
	EXPECT_NE(r.log.find("central differences of "), std::string::npos) << r.log;
	const water_geometry g = geometry_of(tmp_dir() / "x2c.opt.xyz");
	EXPECT_NEAR(g.r1, 0.989, 2e-3);
	EXPECT_NEAR(g.angle, 100.0, 0.3);
	const vec f = frequencies(r.log);
	ASSERT_EQ(f.size(), 3u) << r.log;
	for (int k = 0; k < 3; k++) EXPECT_NEAR(f[k], hf_sto3g_water_freq[k], 10.0) << k;
	std::cout << "X2C r(OH) " << g.r1 << " A, HOH " << g.angle << " deg, " << f[0] << " " << f[1] << " " << f[2] << " cm^-1" << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//COSX exchange reproduces the exact-exchange HF energy of water on grid 3 (7.7e-8 Eh off) and differs from it (and from grid 3)
//on grid 1, which an exact exchange would not; task = "opt" with COSX (grid 2, no overlap fit) reaches the exact-exchange minimum
TEST(OccTaskTests, CosxReproducesExactExchange)
{
	const run exact = occ(toml("exact", "hf", "def2-svp", ""));
	const run cosx = occ(toml("cosx", "hf", "def2-svp", "jk = \"cosx\"\ncosx_grid = 3\n"));
	const run coarse = occ(toml("coarse", "hf", "def2-svp", "jk = \"cosx\"\n"));
	EXPECT_NE(cosx.scf_log.find("DUSK options: cosx grid 3"), std::string::npos) << cosx.scf_log;
	EXPECT_NE(coarse.scf_log.find("DUSK options: cosx grid 1"), std::string::npos) << coarse.scf_log;
	const double d3 = cosx.wfn.get_total_energy() - exact.wfn.get_total_energy(), d1 = coarse.wfn.get_total_energy() - exact.wfn.get_total_energy();
	EXPECT_LT(std::abs(d3), 1e-6);
	EXPECT_GT(std::abs(d1 - d3), 1e-9);
	std::cout << "E(COSX) - E grid 3 " << d3 << ", grid 1 " << d1 << std::endl;
	const run opt = occ(toml("opt", "hf", "sto-3g", "task = \"opt\"\njk = \"cosx\"\n"));
	EXPECT_NE(opt.scf_log.find("cosx grid 2 without overlap fit"), std::string::npos) << opt.scf_log;
	const water_geometry g = geometry_of(tmp_dir() / "opt.opt.xyz");
	EXPECT_NEAR(g.r1, 0.989, 3e-3);
	EXPECT_NEAR(g.angle, 100.0, 0.5);
	std::cout << "COSX opt r(OH) " << g.r1 << " A, HOH " << g.angle << " deg" << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//closed-shell runs use the symmetry of the molecule: the energy is that of nosym = true
TEST(OccTaskTests, NosymGivesTheSameEnergy)
{
	const run sym = occ(toml("sym", "pbe", "def2-svp", "")), nosym = occ(toml("nosym", "pbe", "def2-svp", "nosym = true\n"));
	EXPECT_NEAR(sym.wfn.get_total_energy(), nosym.wfn.get_total_energy(), 1e-7);
	std::cout << "E(symmetry) - E(nosym) " << sym.wfn.get_total_energy() - nosym.wfn.get_total_energy() << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//sets the library has only fitting sets for: they come from DUSK's files (ORCA 6.1.1, HF NoRI VeryTightSCF, same geometry)
TEST(OccTaskTests, OrbitalBasisIsNeverAFittingSet)
{
	const std::vector<std::pair<std::string, double>> orca = { { "def2-svpd", -75.974221624061 }, { "aug-cc-pvtz", -76.060572877837 }, { "def2-QZVPPD", -76.067051802095 } };
	for (int i = 0; i < static_cast<int>(orca.size()); i++) {
		const run r = occ(toml("basis_" + std::to_string(i), "hf", orca[i].first, ""));
		EXPECT_NEAR(r.wfn.get_total_energy(), orca[i].second, 1e-6) << orca[i].first;
		EXPECT_NE(r.log.find("read from"), std::string::npos) << r.log;
	}
	std::filesystem::remove_all(tmp_dir());
}

//freq_temperature reaches the thermochemistry: the zero-point energy stays, U and H rise and G falls with T
TEST(OccTaskTests, ThermochemistryTakesTheTemperature)
{
	const std::string at = "task = \"freq\"\nfreq_method = \"analytic\"\n";
	const run cold = occ(toml("cold", "hf", "sto-3g", at));
	const run hot = occ(toml("hot", "hf", "sto-3g", at + "freq_temperature = 500\n"));
	EXPECT_NE(cold.log.find("298.15 K"), std::string::npos) << cold.log;
	EXPECT_NE(hot.log.find("500.00 K"), std::string::npos) << hot.log;
	EXPECT_NEAR(number_after(hot.log, "zero-point energy "), number_after(cold.log, "zero-point energy "), 1e-10);
	EXPECT_GT(number_after(hot.log, "\n  U "), number_after(cold.log, "\n  U "));
	EXPECT_GT(number_after(hot.log, "\n  H "), number_after(cold.log, "\n  H "));
	EXPECT_LT(number_after(hot.log, "\n  G "), number_after(cold.log, "\n  G "));
	std::filesystem::remove_all(tmp_dir());
}

//HCN to HNC over one transition state with one imaginary frequency; the files the program that shows them reads; the wavefunction is the one of the
//transition state. ORCA 7.0 (HF/def2-SVP, NoRI, VeryTightSCF, OptTS and Opt): barrier 0.07998825 Eh, -1199.75 cm^-1
TEST(OccTaskTests, PathFromHcnToHnc)
{
	structure("hnc.xyz", hnc);
	const run r = occ(toml("hcn", "hf", "def2-svp", "task = \"path\"\nxyz_end = \"hnc.xyz\"\npath_workers = 4\noutput = \"fchk\"\n", structure("hcn.xyz", hcn)));
	const std::string j = whole_json(tmp_dir() / "hcn.path.json");
	EXPECT_NE(j.find("\"format\": \"dusk-path-1\""), std::string::npos);
	EXPECT_NE(j.find("\"connected\": true"), std::string::npos) << r.log;
	EXPECT_NEAR(number_after(j, "\"barrier\": "), 0.07998825, 2e-5) << r.log;
	EXPECT_EQ(count_of(j, "\"imaginary\": 1"), 1) << j;
	EXPECT_EQ(count_of(j, "\"imaginary\": 0"), 2) << j;
	EXPECT_NEAR(number_after(j, "\"imaginary_frequency\": "), -1199.75, 5.0);
	EXPECT_NE(r.log.find("Route 1, barrier "), std::string::npos) << r.log;
	EXPECT_NE(r.log.find("forms N2-H3; breaks C1-H3"), std::string::npos) << r.log;
	EXPECT_NE(r.log.find("the wavefunction is the one of transition state 0"), std::string::npos) << r.log;
	EXPECT_NE(r.scf_log.find("path: transition state 0, E "), std::string::npos) << r.scf_log;
	EXPECT_GE(frames(tmp_dir() / "hcn.path.xyz"), 5);
	EXPECT_EQ(frames(tmp_dir() / "hcn.ts.xyz"), 1);
	for (const char* f : { "hcn.min0.freq.molden", "hcn.min1.freq.molden", "hcn.ts0.freq.molden" })
		EXPECT_NE(read_text(tmp_dir() / f).find("[FR-NORM-COORD]"), std::string::npos) << f;
	EXPECT_NEAR(r.wfn.get_total_energy(), number_after(j.substr(j.find("\"transition_states\"")), "\"energy\": "), 1e-7);
	EXPECT_NEAR(WFN(tmp_dir() / "hcn.owf.fchk").get_total_energy(), r.wfn.get_total_energy(), 1e-6);
	std::cout << r.log << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//the same in PBE with D3 and a fitting basis: the coarse search and its refinement, two calculations at a time, the correction in every energy
TEST(OccTaskTests, PathOfAFunctionalIsRefined)
{
	structure("hnc.xyz", hnc);
	const run r = occ(toml("pbe", "pbe", "def2-svp", "df-basis = \"def2-universal-jkfit\"\ndispersion = \"d3bj\"\ntask = \"path\"\nxyz_end = \"hnc.xyz\"\npath_workers = 2\npath_frequencies = false\n", structure("hcn.xyz", hcn)));
	const std::string j = whole_json(tmp_dir() / "pbe.path.json");
	EXPECT_NE(j.find("\"connected\": true"), std::string::npos) << r.log;
	EXPECT_NE(j.find("\"imaginary\": null"), std::string::npos);
	EXPECT_NEAR(r.wfn.get_total_energy() + number_after(r.log, "E(dispersion D3BJ) = "), number_after(j.substr(j.find("\"transition_states\"")), "\"energy\": "), 1e-6) << r.log;
	std::cout << r.log << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//Out of formaldehyde without naming a bond: to hydroxycarbene (100.7 kcal/mol) and to H2 + CO (103.5), as DUSK's own test finds them
TEST(OccTaskTests, TransitionStatesOutOfFormaldehyde)
{
	const run r = occ(toml("h2co", "hf", "def2-svp", "task = \"ts\"\nts_max_barrier = 110\nts_directions = 4\npath_explore = 1\npath_workers = 4\n",
		structure("h2co.xyz", "C 0 0 0\nO 0 0 1.2\nH 0 0.93 -0.55\nH 0 -0.93 -0.55\n")));
	const std::string j = whole_json(tmp_dir() / "h2co.path.json");
	EXPECT_NE(j.find("\"task\": \"ts\""), std::string::npos);
	EXPECT_NE(j.find("\"routes\": []"), std::string::npos);
	EXPECT_EQ(j.find("\"selection\": []"), std::string::npos) << r.log;
	const size_t at = r.log.find("what happens\n");
	ASSERT_NE(at, std::string::npos) << r.log;
	std::istringstream rows(r.log.substr(at + 13));
	double barriers[2] = { 0.0, 0.0 };
	for (int i = 0; i < 2; i++) {
		int ts, from, to;
		std::string line;
		rows >> ts >> from >> to >> barriers[i];
		std::getline(rows, line);
	}
	EXPECT_NEAR(barriers[0], 100.7, 0.2) << r.log;
	EXPECT_NEAR(barriers[1], 103.5, 0.2) << r.log;
	EXPECT_EQ(count_of(r.log, "no transition state)"), 0) << r.log;
	std::cout << r.log << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//The dihedral of hydrogen peroxide from 90 degrees to trans; the wavefunction is the one of the last point
TEST(OccTaskTests, ScanOfHydrogenPeroxidesDihedral)
{
	const run r = occ(toml("h2o2", "hf", "def2-svp", "task = \"scan\"\nscan_atoms = \"1,2,3,4\"\nscan_from = 90\nscan_to = 180\nscan_points = 3\n",
		structure("h2o2.xyz", "H 0.9 0.3 0.1\nO 0 0 0\nO 0 0 1.4\nH -0.2 0.9 1.6\n")));
	const std::string j = whole_json(tmp_dir() / "h2o2.scan.json");
	EXPECT_NE(j.find("\"format\": \"dusk-scan-1\""), std::string::npos);
	EXPECT_NE(j.find("\"unit\": \"degree\""), std::string::npos);
	EXPECT_NE(j.find("\"scan_atoms\": [0, 1, 2, 3]"), std::string::npos);
	EXPECT_NE(j.find("\"converged\": [true, true, true]"), std::string::npos) << j;
	EXPECT_NE(j.find("\"values\": [90, 135, 180]"), std::string::npos) << j;
	EXPECT_NE(r.scf_log.find("scan: point 3 of 3, step "), std::string::npos) << r.scf_log;
	std::istringstream e(j.substr(j.find("\"energies\": [") + 13));
	double E[3];
	char comma;
	e >> E[0] >> comma >> E[1] >> comma >> E[2];
	EXPECT_NEAR(r.wfn.get_total_energy(), E[2], 1e-7);
	for (int a = 0; a < 4; a++)
		for (int b = 0; b < a; b++) EXPECT_GT(std::hypot(r.wfn.get_atom_coordinate(a, 0) - r.wfn.get_atom_coordinate(b, 0), r.wfn.get_atom_coordinate(a, 1) - r.wfn.get_atom_coordinate(b, 1), r.wfn.get_atom_coordinate(a, 2) - r.wfn.get_atom_coordinate(b, 2)), 1.7);
	std::cout << r.log << std::endl;
	std::filesystem::remove_all(tmp_dir());
}

//scan_relax = false: one calculation per point, the N-H bonds of ammonia keep their length through the inversion, flat half way
TEST(OccTaskTests, UnrelaxedScanOfAmmoniasInversion)
{
	const run r = occ(toml("nh3", "hf", "sto-3g", "task = \"scan\"\nscan_atoms = \"2,1,3,4\"\nscan_from = 120\nscan_to = 240\nscan_points = 5\nscan_relax = false\n",
		structure("nh3.xyz", "N 0 0 0.116\nH 0 0.9397 -0.2707\nH 0.8138 -0.4698 -0.2707\nH -0.8138 -0.4698 -0.2707\n")));
	const std::string j = whole_json(tmp_dir() / "nh3.scan.json");
	EXPECT_NE(j.find("\"values\": [120, 150, 180, 210, 240]"), std::string::npos) << j;
	EXPECT_NE(r.scf_log.find("scan: point 5 of 5, step 0"), std::string::npos) << r.scf_log;
	EXPECT_EQ(r.scf_log.find(", step 1,"), std::string::npos) << r.scf_log;
	std::istringstream e(j.substr(j.find("\"energies\": [") + 13));
	double E[5];
	char comma;
	for (int k = 0; k < 5; k++) e >> E[k] >> comma;
	EXPECT_GT(E[2], E[1]);
	EXPECT_GT(E[2], E[3]);
	EXPECT_GT(E[1], E[0]);
	for (int a = 1; a < 4; a++)
		EXPECT_NEAR(std::sqrt(std::pow(r.wfn.get_atom_coordinate(a, 0) - r.wfn.get_atom_coordinate(0, 0), 2) + std::pow(r.wfn.get_atom_coordinate(a, 1) - r.wfn.get_atom_coordinate(0, 1), 2)
			+ std::pow(r.wfn.get_atom_coordinate(a, 2) - r.wfn.get_atom_coordinate(0, 2), 2)), constants::ang2bohr(1.0162), 1e-3);
	std::filesystem::remove_all(tmp_dir());
}

//path_start takes element symbols in any case, as input and xyz_end do
TEST(OccTaskTests, PathStartTakesSymbolsInAnyCase)
{
	structure("hnc.xyz", hnc);
	std::ofstream(tmp_dir() / "way.xyz") << "3\n\nc 0 0 0\nn 0 0 1.15\nh 0 0.05 -1.07\n3\n\nc 0 0 0\nn 0 0 1.19\nh 0 1.15 0.4\n3\n\nc 0 0 0\nn 0 0 1.17\nh 0 0.05 2.16\n";
	const run r = occ(toml("start", "hf", "sto-3g", "task = \"path\"\nxyz_end = \"hnc.xyz\"\npath_start = \"way.xyz\"\npath_workers = 4\npath_frequencies = false\n", structure("hcn.xyz", hcn)));
	EXPECT_NE(r.log.find("the wavefunction is the one of transition state 0"), std::string::npos) << r.log;
	std::filesystem::remove_all(tmp_dir());
}

//HCN in PBE/STO-3G: the barrier (65.6 kcal/mol) is above ts_max_barrier, but within what the search on the coarse grid keeps for the refinement to
//decide. A run whose only transition state is dropped there is no success
TEST(OccTaskDeathTest, TransitionStateDroppedInTheRefinement)
{
	const std::filesystem::path f = toml("dropped", "pbe", "sto-3g", "task = \"ts\"\nts_max_barrier = 65\npath_workers = 4\npath_frequencies = false\n", structure("hcn.xyz", hcn));
	EXPECT_EXIT(wavefunction_from_toml(f, 0, tmp_dir() / "dropped_scf.log", std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "above ts_max_barrier after the refinement; what was found is in");
	const std::string j = whole_json(tmp_dir() / "dropped.path.json");
	EXPECT_NE(j.find("\"connected\": false"), std::string::npos) << j;
	EXPECT_NE(j.find("\"selection\": []"), std::string::npos) << j;
	EXPECT_EQ(j.find("\"transition_states\": []"), std::string::npos) << j;
	std::filesystem::remove_all(tmp_dir());
}

//The hydrogens of water pushed onto each other: the last point has linearly dependent functions and no gradient. The points before it are those of a
//scan that ends there
TEST(OccTaskDeathTest, FailedScanKeepsThePointsBefore)
{
	const std::string scan = "task = \"scan\"\nscan_atoms = \"2,3\"\nscan_from = 1.5\n";
	const std::filesystem::path f = toml("fails", "hf", "def2-svp", scan + "scan_to = 0.0001\nscan_points = 4\n");
	EXPECT_EXIT(wavefunction_from_toml(f, 0, tmp_dir() / "fails_scf.log", std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "ended early: .*linear dependencies.* 3 of 4 points, is in");
	occ(toml("whole", "hf", "def2-svp", scan + "scan_to = 0.50006666666666667\nscan_points = 3\n"));
	const std::string a = whole_json(tmp_dir() / "fails.scan.json"), b = whole_json(tmp_dir() / "whole.scan.json");
	EXPECT_NE(a.find("\"converged\": [true, true, true]"), std::string::npos) << a;
	for (const char* key : { "\"energies\": [", "\"forces\": [" }) {
		std::istringstream x(a.substr(a.find(key) + std::string(key).size())), y(b.substr(b.find(key) + std::string(key).size()));
		for (int i = 0; i < 3; i++) {
			double u = NAN, v = NAN;
			char comma;
			x >> u >> comma;
			y >> v >> comma;
			EXPECT_NEAR(u, v, 1e-6) << key << i;
		}
	}
	std::filesystem::remove_all(tmp_dir());
}

//Every combination the new keys cannot run stops before the SCF with a message naming why
TEST(OccTaskDeathTest, RefusedCombinations)
{
	const std::filesystem::path hi = nos_test_repo_root() / "tests" / "hi_occ" / "hi.xyz";
	const auto refused = [](const std::filesystem::path& f, const std::string& why) {
		EXPECT_EXIT(wavefunction_from_toml(f, 0, tmp_dir() / "refused_scf.log", std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), why) << f.stem().string();
	};
	const auto uff_refused = [](const std::filesystem::path& f, const std::string& why) {
		EXPECT_EXIT(uff_from_toml(f, tmp_dir() / "refused_scf.log", std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), why) << f.stem().string();
	};
	uff_refused(toml("uff_energy", "uff", "", ""), "it needs task = \"opt\", not \"energy\"");
	uff_refused(toml("uff_freq", "uff", "", "task = \"opt+freq\"\n"), "it needs task = \"opt\", not \"opt\\+freq\"");
	uff_refused(toml("uff_solvent", "uff", "", "task = \"opt\"\nsolvent = \"water\"\n"), "key 'scf.solvent' .* is not for method = \"uff\"");
	uff_refused(toml("uff_bonds", "uff", "", "task = \"opt\"\nbonds = \"O1-H2\"\n"), "bonds must be pairs of atom numbers");
	uff_refused(toml("uff_atom", "uff", "", "task = \"opt\"\nbonds = \"1-2:1, 1-4:1\"\n"), "bond 1-4 needs two different atoms from 1 to 3");
	uff_refused(toml("uff_steps", "uff", "", "task = \"opt\"\nopt_max_steps = 0\n"), "opt_max_steps must be positive");
	uff_refused(toml("uff_one_step", "uff", "", "task = \"opt\"\nopt_max_steps = 1\n"), "did not converge");
	refused(toml("uff_part", "uff", "", "task = \"opt\"\n"), "a force field without a wavefunction");
	refused(toml("hf_bonds", "hf", "sto-3g", "bonds = \"1-2:1, 1-3:1\"\n"), "key 'scf.bonds' .* is not read");
	refused(toml("rigid_back", "hf", "sto-3g", "task = \"scan\"\nscan_atoms = \"1,2\"\nscan_from = 0.9\nscan_to = 1.2\nscan_back = true\nscan_relax = false\n"), "scan_relax must be true for scan_back");
	refused(toml("external_none", "hf", "sto-3g", "task = \"ts\"\npath_external = \" \"\n"), "path_external must be the command line");
	refused(toml("external_gone", "hf", "sto-3g", "task = \"ts\"\npath_external = \"no-such-program-of-nospher-a2\"\n"), "external forces");
	refused(toml("no_basis", "hf", "def2-svpp", ""), "there is no orbital basis set called \"def2-svpp\"");
	refused(toml("guessed_basis", "hf", "cc-pv5z", ""), "there is no orbital basis set called \"cc-pv5z\"");
	refused(toml("no_iodine", "hf", "aug-cc-pvtz", "", hi), "has no functions for I");
	refused(toml("bad_task", "hf", "sto-3g", "task = \"irc\"\n"), "task must be energy, opt, freq, opt\\+freq, path, saddle, ts, explore or scan");
	refused(toml("ccsd_opt", "ccsd", "sto-3g", "task = \"opt\"\n"), "needs the gradient of an SCF energy");
	refused(toml("bad_conv", "hf", "sto-3g", "task = \"opt\"\nopt_convergence = \"verytight\"\n"), "opt_convergence must be normal, tight or loose");
	refused(toml("bad_freq", "hf", "sto-3g", "task = \"freq\"\nfreq_method = \"numerical\"\n"), "freq_method must be auto, analytic or fd");
	refused(toml("zero_steps", "hf", "sto-3g", "task = \"opt\"\nopt_max_steps = 0\n"), "must be positive");
	refused(toml("zero_kelvin", "hf", "sto-3g", "task = \"freq\"\nfreq_temperature = 0\n"), "must be positive");
	refused(toml("one_step", "hf", "sto-3g", "task = \"opt\"\nopt_max_steps = 1\n"), "geometry optimisation .* did not converge");
	refused(toml("vv10_hess", "wb97x-v", "sto-3g", "task = \"freq\"\nfreq_method = \"analytic\"\n"), "freq_method = \"analytic\": hessian_analytic");
	refused(toml("bad_solvent", "hf", "sto-3g", "solvent = \"lava\"\n"), "unknown solvent 'lava'");
	refused(toml("bad_disp", "hf", "sto-3g", "dispersion = \"d2\"\n"), "dispersion must be none, d3bj, d3zero or d4");
	refused(toml("mp2_disp", "mp2", "sto-3g", "dispersion = \"d3bj\"\n"), "takes none");
	refused(toml("dsd_own_d4", "revdsd-pbep86-d4", "sto-3g", "dispersion = \"d3bj\"\n"), "includes its D4 dispersion already");
	refused(toml("dsd_d4", "dsd-pbep86", "sto-3g", "dispersion = \"d4\"\n"), "another DSD-PBEP86 parametrisation");
	refused(toml("model_only", "hf", "sto-3g", "solvent_model = \"cpcm\"\n"), "solvent_model needs a solvent");
	refused(toml("bad_model", "hf", "sto-3g", "solvent = \"water\"\nsolvent_model = \"smd\"\n"), "solvent_model must be cpcm, iefpcm or cosmo");
	refused(toml("mp2_solvent", "mp2", "sto-3g", "solvent = \"water\"\n"), "do not carry the reaction field");
	refused(toml("solvent_hess", "hf", "sto-3g", "task = \"freq\"\nsolvent = \"water\"\nfreq_method = \"analytic\"\n"), "no analytic second derivative");
	refused(toml("bad_rel", "hf", "sto-3g", "relativistic = \"dkh2\"\n"), "relativistic must be none or x2c");
	refused(toml("x2c_hess", "hf", "sto-3g", "task = \"freq\"\nrelativistic = \"x2c\"\nfreq_method = \"analytic\"\n"), "x2c.* has no analytic Hessian");
	refused(toml("x2c_ecp", "hf", "def2-svp", "relativistic = \"x2c\"\n", hi), "needs an all-electron basis");
	refused(toml("bad_jk", "hf", "sto-3g", "jk = \"rijk\"\n"), "jk must be auto, cosx, ri or exact");
	refused(toml("ri_no_df", "hf", "sto-3g", "jk = \"ri\"\n"), "needs a df-basis");
	refused(toml("ccsd_cosx", "ccsd", "sto-3g", "jk = \"cosx\"\n"), "needs exact exchange");
	refused(toml("grid_only", "hf", "sto-3g", "cosx_grid = 2\n"), "cosx_grid needs jk");
	refused(toml("nosym", "hf", "sto-3g", "nosym = maybe\n"), "nosym must be true or false");
	refused(toml("grid_range", "hf", "sto-3g", "jk = \"cosx\"\ncosx_grid = 6\n"), "cosx_grid must be 1..5");
	refused(toml("cosx_opt", "hf", "sto-3g", "task = \"opt\"\njk = \"cosx\"\ncosx_grid = 1\n"), "needs cosx_grid >= 2");
	refused(toml("no_end", "hf", "sto-3g", "task = \"path\"\n"), "xyz_end must be given");
	structure("hcn.xyz", hcn);
	refused(toml("two_molecules", "hf", "sto-3g", "task = \"path\"\nxyz_end = \"hcn.xyz\"\n"), "xyz_end must be a structure with the atoms of input");
	refused(toml("zero_barrier", "hf", "sto-3g", "task = \"ts\"\nts_max_barrier = 0\n"), "ts_max_barrier must be positive");
	refused(toml("one_atom", "hf", "sto-3g", "task = \"scan\"\nscan_atoms = \"1\"\nscan_from = 1\nscan_to = 2\n"), "scan_atoms must be 2, 3 or 4 atom numbers");
	refused(toml("no_range", "hf", "sto-3g", "task = \"scan\"\nscan_atoms = \"1,2\"\n"), "needs scan_from and scan_to");
	refused(toml("misplaced", "hf", "sto-3g", "task = \"ts\"\nscan_points = 3\n"), "scan_points' of .* is not read by the DUSK driver for task = \"ts\"");
	refused(toml("search_steps", "hf", "sto-3g", "task = \"ts\"\nopt_max_steps = 3\n"), "does not use opt_max_steps");
	refused(toml("mp2_path", "mp2", "sto-3g", "task = \"ts\"\n"), "needs the gradient of an SCF energy");
	refused(toml("same_end", "hf", "sto-3g", "task = \"path\"\nxyz_end = \"" + water_xyz().generic_string() + "\"\n"), "both structures are the same minimum; what was found is in");
	refused(toml("cosx_hess", "hf", "sto-3g", "task = \"freq\"\njk = \"cosx\"\nfreq_method = \"analytic\"\n"), "has no analytic Hessian");
	std::filesystem::remove_all(tmp_dir());
}

//The SCF log can be followed: an iteration is in the file before the last one is done
TEST(OccTaskTests, IterationsReachTheLogWhileTheScfRuns)
{
	const std::filesystem::path f = toml("follow", "pbe0", "def2-tzvp", ""), s = tmp_dir() / "follow_scf.log";
	std::filesystem::remove(s);
	std::atomic<bool> done = false;
	std::thread scf([&] { std::ostringstream log; wavefunction_from_toml(f, 0, s, log); done = true; });
	bool seen = false;
	while (!done && !seen) {
		const std::string text = read_text(s);
		seen = text.find("\n   2 ") != std::string::npos && text.find("converged") == std::string::npos;
		std::this_thread::sleep_for(std::chrono::milliseconds(2));
	}
	scf.join();
	EXPECT_TRUE(seen) << read_text(s);
}
