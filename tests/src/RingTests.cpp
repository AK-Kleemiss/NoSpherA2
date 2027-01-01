#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/analysis/rings.h"

//Ring search and ring indices on graphs and numbers known by hand

namespace
{
	ivec2 graph(const int n, const std::vector<std::array<int, 2>>& bonds)
	{
		ivec2 g(n);
		for (const auto& b : bonds) g[b[0]].push_back(b[1]), g[b[1]].push_back(b[0]);
		return g;
	}

	ivec sizes(const ivec2& rings)
	{
		ivec s;
		for (const ivec& r : rings) s.push_back(static_cast<int>(r.size()));
		std::sort(s.begin(), s.end());
		return s;
	}
}

TEST(RingTests, EveryShortestCycleOnce)
{
	EXPECT_EQ(sizes(smallest_rings(graph(10, { {0,1},{1,2},{2,3},{3,4},{4,5},{5,0},{4,6},{6,7},{7,8},{8,9},{9,5} }))), (ivec{ 6, 6 })) << "naphthalene";
	EXPECT_EQ(sizes(smallest_rings(graph(10, { {0,1},{1,2},{2,3},{3,4},{4,0},{4,5},{5,6},{6,7},{7,8},{8,9},{9,0} }))), (ivec{ 5, 7 })) << "azulene";
	EXPECT_EQ(sizes(smallest_rings(graph(8, { {0,1},{1,2},{2,3},{3,0},{4,5},{5,6},{6,7},{7,4},{0,4},{1,5},{2,6},{3,7} }))), (ivec{ 4, 4, 4, 4, 4, 4 })) << "cubane";
	EXPECT_TRUE(smallest_rings(graph(5, { {0,1},{1,2},{1,3},{3,4} })).empty()) << "a tree";
	EXPECT_TRUE(smallest_rings(graph(12, { {0,1},{1,2},{2,3},{3,4},{4,5},{5,6},{6,7},{7,8},{8,9},{9,10},{10,11},{11,0} })).empty()) << "longer than 10";
	const ivec2 r = smallest_rings(graph(6, { {0,3},{3,1},{1,4},{4,2},{2,5},{5,0} }));
	ASSERT_EQ(r.size(), 1u);
	for (int i = 0; i < 6; i++) EXPECT_EQ(std::abs(r[0][i] / 3 - r[0][(i + 1) % 6] / 3), 1) << "not in ring order";
}

//Atom 0 lies above a five-membered ring, bound to all of it or to four atoms (the ring bonds of the fifth then close M-C-C-C)
TEST(RingTests, LigandRingsOfAHalfSandwich)
{
	std::vector<std::array<int, 2>> bonds{ {1,2},{2,3},{3,4},{4,5},{5,1},{0,1},{0,2},{0,3},{0,4} };
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(6, bonds), { 26, 6, 6, 6, 6, 6 })), (ivec{ 3, 3, 3, 4, 5 }));
	bonds.push_back({ 0,5 });
	EXPECT_EQ(sizes(smallest_rings(graph(6, bonds))), (ivec{ 3, 3, 3, 3, 3 }));
	const ivec2 r = rings_and_ligand_rings(graph(6, bonds), { 26, 6, 6, 6, 6, 6 });
	EXPECT_EQ(sizes(r), (ivec{ 3, 3, 3, 3, 3, 5 }));
	EXPECT_EQ(r.back().size(), 5u) << "the ligand rings come last";
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(6, bonds), { 6, 6, 6, 6, 6, 6 })), (ivec{ 3, 3, 3, 3, 3 })) << "no metal, nothing added";
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(5, { {0,1},{1,2},{2,3},{3,4},{4,0} }), { 30, 7, 6, 6, 7 })), (ivec{ 5 })) << "a chelate ring";
}

//CpSi+ and CpGe+ bind the whole ring, silicon in a cage or in a ring of its own binds few atoms of a piece
TEST(RingTests, LigandRingsUnderSilicon)
{
	const std::vector<std::array<int, 2>> ring{ {1,2},{2,3},{3,4},{4,5},{5,1} };
	std::vector<std::array<int, 2>> bonds = ring;
	for (const int a : { 1, 2, 3, 4 }) bonds.push_back({ 0,a });
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(6, bonds), { 14, 6, 6, 6, 6, 6 })), (ivec{ 3, 3, 3, 4, 5 })) << "eta4";
	bonds.push_back({ 0,5 });
	for (const int Z : { 14, 15, 32, 33 }) {
		const ivec2 r = rings_and_ligand_rings(graph(6, bonds), { Z, 6, 6, 6, 6, 6 });
		EXPECT_EQ(sizes(r), (ivec{ 3, 3, 3, 3, 3, 5 })) << Z;
		EXPECT_EQ(r.back().size(), 5u) << Z;
	}
	for (int a = 1; a < 6; a++) bonds.push_back({ 6,a });
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(7, bonds), { 14, 6, 6, 6, 6, 6, 14 })).back(), 5) << "silicon on both sides";
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(7, bonds), { 26, 15, 15, 15, 15, 15, 26 })).back(), 5) << "P5 between two metals";
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(7, { {1,2},{2,3},{3,4},{4,5},{5,6},{6,1},{0,1},{0,4} }), { 14, 6, 6, 6, 6, 6, 6 })), (ivec{ 5, 5 })) << "7-silanorbornadiene, as with carbon";
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(5, { {0,1},{1,2},{2,3},{3,4},{4,0} }), { 14, 6, 6, 6, 6 })), (ivec{ 5 })) << "silole";
	EXPECT_EQ(sizes(rings_and_ligand_rings(graph(6, { {0,1},{0,2},{0,3},{0,4},{5,1},{5,2},{5,3},{5,4},{1,2},{2,3},{3,4},{4,1} }), ivec(6, 14))), ivec(8, 3)) << "Si6: no atom is a cap";
}

TEST(RingTests, IndicesOfARegularHexagon)
{
	WFN w(e_origin::NOT_YET_DEFINED);
	const double R = constants::ang2bohr(1.388 + 0.02);
	for (int a = 0; a < 6; a++) w.push_back_atom("C", R * std::cos(constants::PI * a / 3.0), R * std::sin(constants::PI * a / 3.0), 0.0, 6);
	dMatrix2 di(6, 6);
	for (int a = 0; a < 6; a++)
		for (int b = 0; b < 6; b++) di(a, b) = std::abs(a - b) == 3 ? 0.1 + 0.01 * std::min(a, b) : 1.5;
	vec valence(6, 4.0);
	valence[0] = 2.0;
	const ring_indices x = ring_aromaticity(w, { 0, 1, 2, 3, 4, 5 }, di, valence);
	const double rel = (1.5 - ring_reference_di(6, 6)) / ring_reference_di(6, 6);
	EXPECT_NEAR(x.PDI, 0.11, 1e-12);
	EXPECT_NEAR(x.HOMA, 1.0 - 257.7 * 0.02 * 0.02, 1e-6);
	EXPECT_NEAR(x.FLU, (4.0 + 2.0 * 4.0) / 6.0 * rel * rel, 1e-12) << "two bonds with a valence ratio of 2";
	EXPECT_TRUE(std::isnan(ring_aromaticity(w, { 0, 1, 2 }, di, valence).PDI));
}
