#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/analysis/nocv.h"

//ETS-NOCV: the pairs of a two-orbital bond known in closed form, the coupling of the fragments' spins, and the sum of the pairs
//against the orbital energy of the goldens of TomlIntegrationTests.Eqc*

TEST(NocvTests, TwoOrbitalBondInClosedForm)
{
	//atom 0 and 1 with one orbital each, overlap s, one electron per spin starting on atom 0 and ending in the bond
	const double s = 0.3;
	dMatrix2 S(2, 2), F(2, 2), C0(2, 1);
	S(0, 0) = S(1, 1) = 1.0, S(0, 1) = S(1, 0) = s;
	F(0, 0) = -0.5, F(1, 1) = -0.3, F(0, 1) = F(1, 0) = -0.4;
	C0(0, 0) = 1.0;
	dMatrix2 P0 = nocv::orthogonalised_density(C0, S), P(2, 2);
	EXPECT_NEAR(P0(0, 0), 1.0, 1e-12);
	for (int i = 0; i < 4; i++) P.data()[i] = 1.0 / (2.0 + 2.0 * s);
	const dMatrix2 dP = la::add(P, P0, -1.0);
	const std::vector<nocv::pair> p = nocv::pairs(dP, F, S, { 0, 1 });
	ASSERT_EQ(p.size(), 1u);
	//two normalised orbitals with overlap o differ by projectors with eigenvalues +- sqrt(1 - o^2)
	const double o = (1.0 + s) / std::sqrt(2.0 + 2.0 * s);
	EXPECT_NEAR(p[0].v, std::sqrt(1.0 - o * o), 1e-12);
	EXPECT_NEAR(p[0].E, la::trace(la::mm(dP, F)), 1e-12);
	EXPECT_NEAR(la::dotv(p[0].plus, la::mv(S, p[0].minus)), 0.0, 1e-12);
	EXPECT_NEAR(p[0].flow[0] + p[0].flow[1], 0.0, 1e-12);
	EXPECT_GT(p[0].flow[1], 0.0);
}

TEST(NocvTests, FragmentOrbitalsThatOverlapStayIdempotent)
{
	dMatrix2 S(3, 3), C(3, 2);
	S(0, 0) = S(1, 1) = S(2, 2) = 1.0, S(0, 1) = S(1, 0) = 0.4, S(1, 2) = S(2, 1) = 0.2, S(0, 2) = S(2, 0) = 0.1;
	C(0, 0) = C(1, 1) = 1.0;
	const dMatrix2 P = nocv::orthogonalised_density(C, S), PSP = la::mm(P, la::mm(S, P));
	for (int i = 0; i < 9; i++) EXPECT_NEAR(PSP.data()[i], P.data()[i], 1e-12);
	EXPECT_NEAR(la::trace(la::mm(P, S)), 2.0, 1e-12);
}

TEST(NocvTests, SpinsCoupleToTheParent)
{
	EXPECT_EQ(nocv::couple_spins({ 1, 1 }, 0), (ivec{ 1, -1 }));
	EXPECT_EQ(nocv::couple_spins({ 1, 1 }, 2), (ivec{ 1, 1 }));
	EXPECT_EQ(nocv::couple_spins({ 2, 1, 1 }, 0), (ivec{ 1, -1, -1 }));
	EXPECT_TRUE(nocv::couple_spins({ 2, 1 }, 0).empty());
}
