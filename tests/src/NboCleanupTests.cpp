#include "pch.h"

#include "core/nbo/nbo.h"
#include "core/base/constants.h"
#include "core/wfn/wfn_class.h"


namespace {
	std::vector<atom> atoms_at(const std::vector<std::pair<int, std::array<double, 3>>>& at)
	{
		WFN w;
		for (const auto& a : at)
			w.push_back_atom(constants::atnr2letter(a.first), constants::ang2bohr(a.second[0]), constants::ang2bohr(a.second[1]),
							 constants::ang2bohr(a.second[2]), a.first);
		return w.get_atoms();
	}
}

TEST(NboCleanupTests, BondablePairsNeverBondThroughAnAtomOnTheLine)
{
	//Ni-C 1.80 A, C-O 1.15 A: at the NRT scale 1.75 the Ni-O distance is inside the cut either way
	const bvec2 lin = bondable_pairs(atoms_at({ { 28, { 0, 0, 0 } }, { 6, { 0, 0, 1.8 } }, { 8, { 0, 0, 2.95 } } }), 1.75);
	EXPECT_TRUE(lin[0][1] && lin[1][0] && lin[1][2] && lin[2][1]);
	EXPECT_FALSE(lin[0][2] || lin[2][0]);
	const double a = 60.0 * constants::PI / 180.0;
	const bvec2 bent = bondable_pairs(atoms_at({ { 28, { 0, 0, 0 } }, { 6, { 0, 0, 1.8 } },
												 { 8, { 1.15 * std::sin(a), 0, 1.8 + 1.15 * std::cos(a) } } }), 1.75);
	EXPECT_TRUE(bent[0][2] && bent[2][0]);
	EXPECT_FALSE(bondable_pairs(atoms_at({ { 28, { 0, 0, 0 } }, { 6, { 0, 0, 1.8 } }, { 8, { 0, 0, 2.95 } } }), 1.3)[0][2]);
	for (int i = 0; i < 3; i++) EXPECT_FALSE(lin[i][i]);
}

TEST(NboCleanupTests, BondablePairsGiveALonelyAtomItsNearestNeighbour)
{
	//1.5 A is far beyond 1.3 (r_H + r_H); H2 is 10 A from H1 and 11.5 A from H0
	const bvec2 b = bondable_pairs(atoms_at({ { 1, { 0, 0, 0 } }, { 1, { 1.5, 0, 0 } }, { 1, { 11.5, 0, 0 } } }), 1.3);
	EXPECT_TRUE(b[0][1] && b[1][0]);
	EXPECT_TRUE(b[1][2] && b[2][1]);
	EXPECT_FALSE(b[0][2] || b[2][0]);
	//O-H 0.96 A is bondable, H...H 1.52 A in water is not, and nobody needs a fallback
	const double h = 104.5 * constants::PI / 360.0;
	const bvec2 w = bondable_pairs(atoms_at({ { 8, { 0, 0, 0 } }, { 1, { 0.96 * std::sin(h), 0, 0.96 * std::cos(h) } },
											  { 1, { -0.96 * std::sin(h), 0, 0.96 * std::cos(h) } } }));
	EXPECT_TRUE(w[0][1] && w[0][2]);
	EXPECT_FALSE(w[1][2]);
}
