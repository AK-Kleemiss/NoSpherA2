#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/wfn/ccsd_density.h"
#include "core/wfn/wfn_class.h"
#include "core/analysis/igmh.h"

//delta G of IGMH for acetylene (B3LYP/def2-SVP) against an independent PySCF evaluation on a level 6 grid with Multiwfn's
//free C atom (ours is Thakkar's, 0.6 % on C-C), and the convergence of our grid. Multiwfn's manual (B3LYP/6-31G**) has C-C 1.274, C-H 0.468, C...H 0.111, H...H 0.015
TEST(IgmhTests, AcetyleneIsPyscfs)
{
	const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_igmh_" + std::to_string(::testing::UnitTest::GetInstance()->random_seed()));
	std::filesystem::create_directories(d);
	std::ofstream(d / "m.xyz") << "4\n\nC 0 0 0.6027\nC 0 0 -0.6027\nH 0 0 1.6684\nH 0 0 -1.6684\n";
	std::ofstream(d / "m.toml") << "[scf]\ninput = \"" << (d / "m.xyz").generic_string() << "\"\nmethod = \"b3lyp\"\nbasis = \"def2-svp\"\n";
	std::ostringstream log;
	const WFN w = wavefunction_from_toml(d / "m.toml", 1000.0, d / "scf.log", log);
	double inter, fine;
	const vec2 G = igmh_pairs(w, { 0, 2 }, { 1, 3 }, inter);
	EXPECT_NEAR(G[0][0], 1.2746, 1e-2);
	EXPECT_NEAR(G[0][1], 0.1115, 3e-3);
	EXPECT_NEAR(G[1][0], G[0][1], 1e-4);
	const vec2 H = igmh_pairs(w, { 0 }, { 2 }, fine);
	EXPECT_NEAR(H[0][0], 0.4850, 4e-3);
	EXPECT_NEAR(G[1][1], 0.0140, 1e-3);
	const vec2 F = igmh_pairs(w, { 0, 2 }, { 1, 3 }, fine, 4);
	for (int a = 0; a < 2; a++)
		for (int b = 0; b < 2; b++) EXPECT_NEAR(G[a][b], F[a][b], 1e-3);
	EXPECT_NEAR(inter, fine, 1e-3);
	EXPECT_GT(inter, 1.0);
	std::filesystem::remove_all(d);
}
