#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/analysis/force_constants.h"
#include "core/base/dense_la.h"
#include "core/base/constants.h"

//Relaxed force constants of model Hessians B^T F B built from internal force constants, whose compliance matrix is F^-1

namespace
{
	//F over the rows of B (internal coordinates x 3N)
	dMatrix2 hessian(const dMatrix2& B, const dMatrix2& F) { return la::mm(B, la::mm(F, B), true); }

	constexpr double to_mdyn = 15.56893;
}

TEST(ForceConstantTests, BentAndLinearTriatomicsGiveTheInverseForceField)
{
	//water-like, atoms O H H: two stretches and the bend, all three vibrations
	const double t = 0.91, d = 1.8;
	const d3 e1{ std::sin(t), 0, std::cos(t) }, e2{ -std::sin(t), 0, std::cos(t) };
	vec xyz(9, 0.0);
	dMatrix2 B(3, 9), F(3, 3);
	for (int x = 0; x < 3; x++) {
		xyz[3 + x] = d * e1[x], xyz[6 + x] = d * e2[x];
		const double c = std::cos(2 * t), s = std::sin(2 * t), b1 = (c * e1[x] - e2[x]) / (d * s), b2 = (c * e2[x] - e1[x]) / (d * s);
		B(0, 3 + x) = e1[x], B(0, x) = -e1[x], B(1, 6 + x) = e2[x], B(1, x) = -e2[x], B(2, 3 + x) = b1, B(2, 6 + x) = b2, B(2, x) = -b1 - b2;
	}
	F(0, 0) = 0.55, F(1, 1) = 0.45, F(0, 1) = F(1, 0) = -0.02, F(2, 2) = 0.16, F(0, 2) = F(2, 0) = 0.03, F(1, 2) = F(2, 1) = 0.05;
	vec w;
	dMatrix2 V;
	la::sym_eig(F, w, V);
	const dMatrix2 inverse = la::sym_function(w, V, [](const double x) { return 1.0 / x; });
	std::vector<bond_force> k = relaxed_force_constants({ 8, 1, 1 }, xyz, hessian(B, F));
	ASSERT_EQ(k.size(), 2u) << "H-H is no bond";
	EXPECT_NEAR(k[0].k, to_mdyn / inverse(0, 0), 1e-8);
	EXPECT_NEAR(k[1].k, to_mdyn / inverse(1, 1), 1e-8);
	//O=C=O: stretches with interaction and two bends
	const double r = 2.2;
	dMatrix2 L(4, 9), G(4, 4);
	L(0, 5) = 1, L(0, 2) = -1, L(1, 8) = -1, L(1, 2) = 1;
	for (int x = 0; x < 2; x++) L(2 + x, 3 + x) = L(2 + x, 6 + x) = 1 / r, L(2 + x, x) = -2 / r;
	G(0, 0) = G(1, 1) = 1.0, G(0, 1) = G(1, 0) = 0.08, G(2, 2) = G(3, 3) = 0.1;
	k = relaxed_force_constants({ 6, 8, 8 }, { 0, 0, 0, 0, 0, r, 0, 0, -r }, hessian(L, G));
	ASSERT_EQ(k.size(), 2u);
	EXPECT_NEAR(k[0].k, to_mdyn * (1.0 - 0.08 * 0.08), 1e-8);
}

TEST(ForceConstantTests, HydrogenBondsAreListedAndGeminalContactsAreNot)
{
	vec xyz = { -1.551, -0.1145, 0, -1.9343, 0.7625, 0, -0.5997, 0.0407, 0, 1.3506, 0.1115, 0, 1.6804, -0.3737, -0.7586, 1.6804, -0.3737, 0.7586 };
	for (double& x : xyz) x = constants::ang2bohr(x);
	const std::vector<bond_force> k = relaxed_force_constants({ 8, 1, 1, 8, 1, 1 }, xyz, la::identity(18));
	ASSERT_EQ(k.size(), 5u);
	int contacts = 0;
	for (const bond_force& f : k)
		if (f.hydrogen) contacts += f.a == 2 && f.b == 3 ? 1 : 100;
	EXPECT_EQ(contacts, 1);
}
