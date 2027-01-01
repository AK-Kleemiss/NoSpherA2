//-occ <toml> with -fba, -partition, -eli_analysis or -qtaim: SCF and analysis in one run, equal to the analysis of the file the
//SCF wrote
#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/nbo/cobi.h"
#include "core/nbo/iao.h"
#include "core/nbo/ibo.h"
#include "core/nbo/nao.h"
#include "core/wfn/wfn_class.h"

namespace
{
	int run_nos(const std::filesystem::path& dir, std::vector<std::string> args)
	{
		args.insert(args.begin(), "NoSpherA2");
		std::vector<char*> argv;
		for (std::string& a : args) argv.push_back(a.data());
		const std::filesystem::path back = std::filesystem::current_path();
		std::streambuf* out = std::cout.rdbuf();
		std::filesystem::current_path(dir);
		testing::internal::CaptureStdout();
		const int rc = run_app(static_cast<int>(argv.size()), argv.data());
		testing::internal::GetCapturedStdout();
		std::cout.rdbuf(out);
		std::filesystem::current_path(back);
		return rc;
	}

	std::filesystem::path job(const std::string& atoms, const int n, const std::string& extra)
	{
		const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_occ_fba_" + std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()));
		std::filesystem::remove_all(d);
		std::filesystem::create_directories(d);
		std::ofstream(d / "m.xyz") << n << "\n\n" << atoms;
		std::ofstream(d / "m.toml") << "[scf]\ninput = \"m.xyz\"\nmethod = \"hf\"\nbasis = \"def2-svp\"\noutput = \"molden\"\n" << extra;
		return d;
	}

	//the result lines without the name of the wavefunction and without the signs of rounded zeros
	std::string results(const std::filesystem::path& f)
	{
		std::ifstream in(f);
		std::string s, all;
		while (std::getline(in, s)) {
			if (s.find("Wavefunction") != std::string::npos || s.find("sweeps") != std::string::npos) continue;
			all += std::regex_replace(s, std::regex("-(0\\.0+)(?![0-9])"), " $1") + "\n";
		}
		return all;
	}

	const char* water = "O 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n";

	//IAO charges of atoms 1 and 2 and ICOBI between them
	void expect_iao(const std::string& atoms, const int n, const double* ref)
	{
		const std::filesystem::path d = job(atoms, n, "");
		ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-cobi", "-no_date"}), 0);
		const std::string log = results(d / "NoSpherA2.log");
		std::smatch q, b;
		ASSERT_TRUE(std::regex_search(log, q, std::regex("sum of ICOBI.*\n +\\S+ +(\\S+) +\\S+ +\\S+\n +\\S+ +(\\S+)"))) << atoms;
		ASSERT_TRUE(std::regex_search(log, b, std::regex("\n +[A-Z][a-z]?1-[A-Z]2 +\\S+ +(\\S+)"))) << atoms;
		EXPECT_NEAR(std::stod(q[1]), ref[0], 2e-3) << atoms;
		EXPECT_NEAR(std::stod(q[2]), ref[1], 2e-3) << atoms;
		EXPECT_NEAR(std::stod(b[1]), ref[2], 2e-3) << atoms;
		std::filesystem::remove_all(d);
	}
}

TEST(OccAnalysisTests, FullBondingAnalysisOfTheScfInMemoryIsTheFiles)
{
	const std::filesystem::path d = job(water, 3, "");
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-fba", "-no_date"}), 0);
	ASSERT_TRUE(std::filesystem::exists(d / "m.owf.molden"));
	ASSERT_EQ(run_nos(d, {"-fba", "m.owf.molden", "-no_date"}), 0);
	for (const char* k : {"rgbi", "ibo", "cobi", "partition"}) {
		const std::string a = results(d / (std::string("m.") + k + "_log")), b = results(d / (std::string("m.owf.") + k + "_log"));
		EXPECT_GT(a.size(), 500u) << k;
		EXPECT_EQ(std::regex_replace(a, std::regex("m\\.cobi"), "m.owf.cobi"), b) << k;
	}
	for (const char* k : {"m.qtaim_log", "m.eli_log", "m.nbo_log", "m.native.nbo.json", "m.cobi_mo", "m.cobi_curve"})
		EXPECT_TRUE(std::filesystem::exists(d / k)) << k;
	std::filesystem::remove_all(d);
}

//a radical has no IBOs here; the run says so and goes on
TEST(OccAnalysisTests, OpenShellSkipsTheIbosOnly)
{
	const std::filesystem::path d = job("N 0 0 0\nO 0 0 1.15\n", 2, "multiplicity = 2\n");
	ASSERT_EQ(run_nos(d, {"-fba", "-cobi_atoms", "N1,O2", "-dusk", "m.toml", "-no_date"}), 0);
	EXPECT_NE(results(d / "m.ibo_log").find("skipped: an open shell"), std::string::npos);
	EXPECT_NE(results(d / "m.cobi_log").find("ICOBI(2) N1-O2"), std::string::npos);
	EXPECT_TRUE(std::filesystem::exists(d / "m.nbo_log"));
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-npa", "-no_date"}), 0);
	std::filesystem::remove_all(d);
}

TEST(OccAnalysisDeathTest, TwoWavefunctionsAreRefused)
{
	const std::filesystem::path d = job(water, 3, "");
	const std::string w = (nos_test_repo_root() / "tests" / "TFVC" / "water.gbw").string();
	EXPECT_EXIT(run_nos(d, {"-wfn", w, "-occ", "m.toml", "-fba", "-no_date"}), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "");
	EXPECT_FALSE(std::filesystem::exists(d / "m.owf.molden"));
	std::filesystem::remove_all(d);
}

//both bonds of HF2- and the one of H2 are longer than 1.25 covalent radii with 0.23 A for H
TEST(OccAnalysisTests, RobyGouldKeepsTheBondsOfHydrogen)
{
	std::filesystem::path d = job("F 0 0 1.142\nH 0 0 0\nF 0 0 -1.142\n", 3, "charge = -1\n");
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-rgbi", "-no_date"}), 0);
	EXPECT_TRUE(std::regex_search(results(d / "m.rgbi_log"), std::regex("0 -   1    F -  H")));
	EXPECT_TRUE(std::regex_search(results(d / "m.rgbi_log"), std::regex("2 -   1    F -  H")));
	d = job("H 0 0 0.367\nH 0 0 -0.367\n", 2, "");
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-rgbi", "-no_date"}), 0);
	std::smatch m;
	const std::string s = results(d / "m.rgbi_log");
	ASSERT_TRUE(std::regex_search(s, m, std::regex("H -  H +\\S+ +\\S+ +\\S+ +\\S+ +(\\S+) +(\\S+)")));
	EXPECT_NEAR(std::stod(m[1]), 1.0, 0.03);
	EXPECT_NEAR(std::stod(m[2]), 0.0, 1e-3);
	std::filesystem::remove_all(d);
}

//IAO charge of the metal and of its first neighbour and ICOBI between them, against PySCF with the same minao.csv; they need the
//2p of Zn, the 4d of Zr and the 5s of Pd in it
TEST(OccAnalysisTests, MinaoHasTheShellsOfZincZirconiumAndPalladium)
{
	const char* atoms[3] = { "Zn 0 0 0\nC 0 0 1.943\nH 1.02 0 2.338\nH -.51 .883 2.338\nH -.51 -.883 2.338\nC 0 0 -1.943\nH 1.02 0 -2.338\nH -.51 .883 -2.338\nH -.51 -.883 -2.338\n",
		"Zr 0 0 0\nH 1.05 1.05 1.05\nH -1.05 -1.05 1.05\nH -1.05 1.05 -1.05\nH 1.05 -1.05 -1.05\n", "Pd 0 0 0\nH 0 0 1.6\nH 0 0 -1.6\n" };
	const int n[3] = { 9, 5, 3 };
	const double ref[3][3] = { { 1.2719, -0.9704, 0.4656 }, { 1.5789, -0.3947, 0.8433 }, { 0.9479, -0.4740, 0.4986 } };
	for (int m = 0; m < 3; m++) expect_iao(atoms[m], n[m], ref[m]);
}

//The same for shells the published MINAO does not have: all electrons of K, 5d over the 46-electron core of La, 4f and 5d over the
//28-electron core of Lu
TEST(OccAnalysisTests, MinaoHasPotassiumAndTheLanthanides)
{
	const char* atoms[3] = { "K 0 0 0\nH 0 0 2.24\n", "La 0 0 0\nH 2.1 0 0\nH -1.05 1.8187 0\nH -1.05 -1.8187 0\n", "Lu 0 0 0\nH 1.92 0 0\nH -.96 1.6628 0\nH -.96 -1.6628 0\n" };
	const int n[3] = { 2, 4, 4 };
	const double ref[3][3] = { { 0.6481, -0.6481, 0.5799 }, { 1.3838, -0.4613, 0.7781 }, { 1.5630, -0.5210, 0.6834 } };
	for (int m = 0; m < 3; m++) expect_iao(atoms[m], n[m], ref[m]);
}

//DUSK's molden has normalised g primitives, ORCA's has them over sqrt(3): both read as the same density. The fchk is right either way
TEST(OccAnalysisTests, GFunctionsOfDusksMoldenKeepTheElectrons)
{
	const std::filesystem::path d = job("N 0 0 0\nN 0 0 1.1\n", 2, "");
	vec rho;
	for (const std::string o : { "molden", "fchk" }) {
		std::ofstream(d / "m.toml") << "[scf]\ninput = \"m.xyz\"\nmethod = \"hf\"\nbasis = \"def2-qzvppd\"\noutput = \"" << o << "\"\n";
		ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-no_date"}), 0);
		const WFN w(d / ("m.owf." + o));
		EXPECT_NEAR(natural_population_analysis(w).total.population, 14.0, 1e-5) << o;
		rho.push_back(w.compute_dens({ 0.3, 0.9, 0.6 }));
	}
	EXPECT_NEAR(rho[0], rho[1], 1e-7);
}

//A charged molecule with an ECP: nothing but [Pseudo] says that the electrons of the core are missing
TEST(OccAnalysisTests, MoldenOfAnAnionStatesTheEcpCore)
{
	const std::filesystem::path d = job("I 0 0 0\n", 1, "charge = -1\n");
	ASSERT_EQ(run_nos(d, {"-dusk", "m.toml", "-no_date"}), 0);
	const WFN w(d / "m.owf.molden");
	EXPECT_EQ(w.get_atom_ECP_electrons(0), 28);
	EXPECT_NEAR(natural_population_analysis(w).total.population, 26.0, 1e-5);
}

//One wrong MO coefficient: NPA and NBO stop instead of printing charges that do not add up
TEST(OccAnalysisDeathTest, NaturalChargesThatDoNotAddUp)
{
	const std::filesystem::path d = job(water, 3, "");
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-no_date"}), 0);
	std::ifstream in(d / "m.owf.molden");
	std::ofstream out(d / "bad.molden");
	std::string s;
	for (bool mo = false, done = false; std::getline(in, s); mo = mo || s.find("[MO]") != std::string::npos) {
		if (mo && !done && std::regex_search(s, std::regex("^ *1 "))) s = "1 1.05", done = true;
		out << s << "\n";
	}
	in.close(); //Windows runs the test again from its start for EXPECT_EXIT and has to write this file
	out.close();
	EXPECT_EXIT(run_nos(d, {"-npa_summary", "bad.molden", "-no_date"}), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "");
	EXPECT_NE(results(d / "NoSpherA2.log").find("natural charges add up"), std::string::npos);
	EXPECT_EXIT(run_nos(d, {"-nbo", "bad.molden", "-no_date"}), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "");
	EXPECT_NE(results(d / "NoSpherA2.log").find("does not describe this wavefunction"), std::string::npos);
}

//A lanthanide whose core potential holds the 4f shell has no MINAO: -ibo refuses it, -cobi takes NAOs
TEST(OccAnalysisTests, NoIaosForALanthanideWithTheFShellInItsCore)
{
	const std::filesystem::path d = job("Lu 0 0 0\nH 1.92 0 0\nH -.96 1.6628 0\nH -.96 -1.6628 0\n", 4, "");
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-no_date"}), 0);
	WFN w(d / "m.owf.molden");
	EXPECT_EQ(iao_refusal(w), "");
	w.set_atom_ECP_electrons(0, 60);
	EXPECT_NE(iao_refusal(w).find("4f"), std::string::npos);
}

//The weighted charge of d0 metals and lanthanides against an independent NumPy implementation on the same IAOs (PBE0/def2-SVP, planar MF3
//at 1.84, 2.10 and 2.03 A); IAO charge, IBOs and ICOBI are untouched, and without d shells both charges are the same
TEST(OccAnalysisTests, WeightedIaoChargesOfD0MetalsAndLanthanides)
{
	const struct { const char *metal; double d; int mult; double iao, weighted; } ref[3] = { { "Sc", 1.84, 1, 1.5719, 2.0623 }, { "La", 2.1, 1, 1.6608, 2.2078 }, { "Gd", 2.03, 8, 1.6456, 2.1915 } };
	for (const auto& m : ref) {
		std::ostringstream xyz;
		xyz << m.metal << " 0 0 0\nF " << m.d << " 0 0\nF " << -0.5 * m.d << " " << m.d * std::sqrt(0.75) << " 0\nF " << -0.5 * m.d << " " << -m.d * std::sqrt(0.75) << " 0\n";
		const std::filesystem::path d = job(xyz.str(), 4, "multiplicity = " + std::to_string(m.mult) + "\n");
		std::string toml = results(d / "m.toml");
		std::ofstream(d / "m.toml") << toml.replace(toml.find("\"hf\""), 4, "\"pbe0\"");
		ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-no_date"}), 0);
		const CobiResult r = cobi_matrices(WFN(d / "m.owf.molden"));
		EXPECT_NEAR(r.charge[0], m.iao, 1e-3) << m.metal;
		EXPECT_NEAR(r.charge_w[0], m.weighted, 1e-3) << m.metal;
		EXPECT_NEAR(std::accumulate(r.charge_w.begin(), r.charge_w.end(), 0.0), 0.0, 1e-4) << m.metal;
	}
	const std::filesystem::path d = job(water, 3, "");
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-no_date"}), 0);
	const IBOResult r = intrinsic_bond_orbitals(WFN(d / "m.owf.molden"));
	for (int a = 0; a < 3; a++) EXPECT_NEAR(r.charge[a], r.charge_w[a], 1e-9);
}
