//COBI/ICOBI (core/nbo/cobi.h) on DUSK wavefunctions: closed forms, sums over the orbitals, and the indices of an independent
//PySCF 2.x calculation (HF/def2-SVP, lo.iao with MINAO, every permutation of the centres summed)
#include "pch.h"
#include <gtest/gtest.h>

#include "core/nbo/cobi.h"
#include "core/wfn/ccsd_density.h"
#include "core/wfn/fchk.h"
#include "core/wfn/wfn_class.h"

namespace
{
	WFN scf(const std::string& name, const std::string& atoms, const int n, const int charge, const int mult, const std::string& basis = "def2-svp", const std::string& method = "")
	{
		const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_cobi_" + std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()) + "_" + name);
		std::filesystem::create_directories(d);
		std::ofstream(d / "m.xyz") << n << "\n\n" << atoms;
		std::ofstream(d / "m.toml") << "[scf]\ninput = \"m.xyz\"\nmethod = \"" << (!method.empty() ? method : mult > 1 ? "uhf" : "rhf") << "\"\nbasis = \"" << basis << "\"\ncharge = " << charge << "\nmultiplicity = " << mult << "\n";
		std::ostringstream log;
		WFN w = wavefunction_from_toml(d / "m.toml", 2000, d / "scf.log", log);
		std::filesystem::remove_all(d);
		return w;
	}

	const char* h3 = "H 0.505181 0 0\nH -0.252591 0.437500 0\nH -0.252591 -0.437500 0\n";
	const char* hf2 = "H 0 0 0\nF 0 0 1.145\nF 0 0 -1.145\n";
	const char* b2h6 = "B 0 0 0.882\nB 0 0 -0.882\nH 0.976 0 0\nH -0.976 0 0\nH 0 1.037 1.478\nH 0 1.037 -1.478\nH 0 -1.037 1.478\nH 0 -1.037 -1.478\n";

	double orbital_sum(const CobiResult& r, const ivec& atoms)
	{
		const vec2 w = cobi_orbitals(r, atoms);
		double sum = 0.0;
		for (int s = 0; s < static_cast<int>(w.size()); s++)
			for (int j = 0; j < static_cast<int>(w[s].size()); j++) sum += r.occ[s][j] * w[s][j];
		return sum;
	}
}

//One IAO per H: a doubly occupied orbital over two or three equal centres gives 1 and 4/9, and 1.5 (2/3)^3 = 4/9 over all three
TEST(CobiTests, EqualCentresGiveTheClosedForms)
{
	EXPECT_NEAR(icobi(cobi_matrices(scf("h2", "H 0 0 0\nH 0 0 0.742\n", 2, 0, 1)), {0, 1}), 1.0, 1e-8);
	EXPECT_NEAR(icobi(cobi_matrices(scf("h2p", "H 0 0 0\nH 0 0 1.057\n", 2, 1, 2)), {0, 1}), 0.5, 1e-8);
	const CobiResult r = cobi_matrices(scf("h3", h3, 3, 1, 1));
	EXPECT_NEAR(icobi(r, {0, 1}), 4.0 / 9.0, 1e-5);
	EXPECT_NEAR(icobi(r, {0, 1, 2}), 4.0 / 9.0, 1e-5);
}

TEST(CobiTests, MatchesPySCF)
{
	const WFN b = scf("b2h6", b2h6, 8, 0, 1), f = scf("hf2", hf2, 3, -1, 1), o = scf("o2", "O 0 0 0\nO 0 0 1.208\n", 2, 0, 3);
	CobiResult r = cobi_matrices(b);
	EXPECT_NEAR(icobi(r, {0, 1}), 0.643843, 2e-5);
	EXPECT_NEAR(icobi(r, {0, 2}), 0.480666, 2e-5);
	EXPECT_NEAR(icobi(r, {0, 2, 1}), 0.395425, 2e-5);
	EXPECT_NEAR(icohp(r, 0, 1), -8.73255, 1e-3);
	r = cobi_matrices(b, CobiBasis::Loewdin);
	EXPECT_NEAR(icobi(r, {0, 1}), 0.764980, 2e-5);
	EXPECT_NEAR(icobi(r, {0, 2, 1}), 0.409128, 2e-5);
	r = cobi_matrices(f);
	EXPECT_NEAR(icobi(r, {0, 1}), 0.408029, 2e-5);
	EXPECT_NEAR(icobi(r, {1, 0, 2}), -0.174774, 2e-5);
	r = cobi_matrices(o);
	EXPECT_NEAR(icobi(r, {0, 1}), 2.0, 1e-5);
	EXPECT_NEAR(icohp(r, 0, 1), -36.89468, 1e-3);
	EXPECT_NEAR(icobi(cobi_matrices(o, CobiBasis::Loewdin), {0, 1}), 2.392621, 2e-5);
}

//LOBSTER's published O-O ICOHPs, one list per spin: -6.13 and -9.13 eV in solid O2 (Kasamatsu, Kato & Sugino, arXiv:1606.08568, plot of IpCOHP,
//U = 0). Counting both orders of the pair would give more than twice as much
TEST(CobiTests, IcohpIsLobsters)
{
	const CobiResult r = cobi_matrices(scf("o2", "O 0 0 0\nO 0 0 1.23\n", 2, 0, 3, "def2-tzvp", "pbe"));
	EXPECT_NEAR(icohp(r, 0, 1, 0), -7.78, 0.03);
	EXPECT_NEAR(icohp(r, 0, 1, 1), -11.50, 0.03);
	EXPECT_LT(icohp(r, 0, 1, 0) / -6.13, 1.4);
	EXPECT_LT(icohp(r, 0, 1, 1) / -9.13, 1.4);
	EXPECT_NEAR(icohp(r, 0, 1, 0) + icohp(r, 0, 1, 1), icohp(r, 0, 1), 1e-10);
}

//In every basis: the occupied orbitals add up to the index, the order of the atoms is immaterial, the charges add up to the
//molecule's, and twice the ICOHP over all pairs plus the on-site terms is the sum of the occupied orbital energies
TEST(CobiTests, SumsOverOrbitalsAndPairs)
{
	for (const WFN& w : {scf("hf2", hf2, 3, -1, 1), scf("no", "N 0 0 0\nO 0 0 1.15\n", 2, 0, 2)})
		for (const CobiBasis b : {CobiBasis::IAO, CobiBasis::NAO, CobiBasis::Loewdin}) {
			const CobiResult r = cobi_matrices(w, b);
			const int n = w.get_ncen();
			EXPECT_TRUE(r.note.empty()) << r.note;
			EXPECT_NEAR(orbital_sum(r, {0, 1}), icobi(r, {0, 1}), 1e-9);
			if (n == 3) {
				EXPECT_NEAR(orbital_sum(r, {1, 0, 2}), icobi(r, {1, 0, 2}), 1e-9);
				EXPECT_NEAR(icobi(r, {2, 1, 0}), icobi(r, {1, 0, 2}), 1e-12);
			}
			EXPECT_NEAR(std::accumulate(r.charge.begin(), r.charge.end(), 0.0), n == 3 ? -1.0 : 0.0, 1e-6);
			ASSERT_EQ(r.H.size(), r.P.size());
			double e = 0.0, sum = 0.0;
			for (int s = 0; s < static_cast<int>(r.P.size()); s++) {
				for (int j = 0; j < static_cast<int>(r.occ[s].size()); j++) e += r.weight * r.occ[s][j] * r.energy[s][j];
				for (int i = 0; i < static_cast<int>(r.atom.size()); i++)
					for (int j = 0; j < static_cast<int>(r.atom.size()); j++)
						if (r.atom[i] == r.atom[j]) sum += r.weight * r.P[s](i, j) * r.H[s](i, j);
			}
			for (int a = 0; a < n; a++)
				for (int c = a + 1; c < n; c++) sum += 2.0 * icohp(r, a, c) / (1000.0 * constants::keV_per_hartree);
			EXPECT_NEAR(sum, e, 1e-6);
		}
}

//MINAO has no core shells for Rb: NAOs instead, and it says why. An fchk keeps its orbitals over the contracted basis, so
//it has the IAOs and the energies of each orbital
TEST(CobiTests, FallsBackToNaos)
{
	const CobiResult k = cobi_matrices(scf("rbf", "Rb 0 0 0\nF 0 0 2.27\n", 2, 0, 1, "sto-3g"));
	EXPECT_EQ(k.basis, CobiBasis::NAO);
	EXPECT_NE(k.note.find("MINAO"), std::string::npos) << k.note;
	EXPECT_NEAR(icobi(k, {0, 1}), 0.608, 0.01);
	const auto p = nos_test_repo_root() / "tests" / "ch3_occ" / "ch3.owf.fchk";
	if (!std::filesystem::exists(p)) GTEST_SKIP() << "tests/ch3_occ/ch3.owf.fchk not found";
	const CobiResult c = cobi_matrices(WFN(p));
	EXPECT_EQ(c.basis, CobiBasis::IAO) << c.note;
	EXPECT_EQ(c.H.size(), 2u);
	EXPECT_NEAR(icobi(c, {0, 1}), 0.94, 0.05);
}

//-fchk took the energies of the beta orbitals from behind as many orbitals as there are Cartesian functions
TEST(CobiTests, OpenShellEnergiesSurviveTheFchk)
{
	WFN w(nos_test_repo_root() / "tests" / "RGBI_groups" / "nh3li.gbw", false);
	std::ostringstream log;
	w.assign_charge(w.calculate_charge());
	ASSERT_TRUE(w.guess_multiplicity(log));
	const auto p = std::filesystem::temp_directory_path() / "nosphera2_cobi_energies.fchk";
	ASSERT_TRUE(free_fchk(log, p, "", w, false, true)) << log.str();
	const CobiResult a = cobi_matrices(w), b = cobi_matrices(WFN(p));
	std::filesystem::remove(p);
	ASSERT_EQ(a.energy.size(), 2u);
	ASSERT_EQ(b.energy.size(), 2u) << b.note;
	for (int s = 0; s < 2; s++) {
		ASSERT_EQ(a.energy[s].size(), b.energy[s].size()) << s;
		for (int j = 0; j < static_cast<int>(a.energy[s].size()); j++) EXPECT_NEAR(a.energy[s][j], b.energy[s][j], 1e-7) << s << " " << j;
	}
	EXPECT_NEAR(icohp(a, 0, 1), icohp(b, 0, 1), 1e-6);
}

TEST(CobiDeathTest, RefusesRepeatedAndMissingAtoms)
{
	const CobiResult r = cobi_matrices(scf("h2", "H 0 0 0\nH 0 0 0.742\n", 2, 0, 1));
	const auto refuse = [&r](const ivec& atoms) {
		std::cout.rdbuf(std::cerr.rdbuf());  //EXPECT_EXIT matches stderr
		icobi(r, atoms);
	};
	EXPECT_EXIT(refuse({0, 0}), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "different atoms");
	EXPECT_EXIT(refuse({0, 2}), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "different atoms");
}
