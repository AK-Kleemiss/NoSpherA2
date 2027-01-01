#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/nbo/pio.h"
#include "core/wfn/wfn_class.h"

//Principal interacting orbitals: a density block whose singular vectors are known, and the sum rule against the bond indices of a
//molecule

TEST(PioTests, SingularVectorsOfAKnownBlock)
{
	//two doubly occupied orbitals over five functions, 0-1 on atom 0, 2-3 on atom 1, 4 on atom 2
	const double c1 = 0.6, s1 = 0.8, c2 = std::sqrt(0.9), s2 = std::sqrt(0.1);
	CobiResult r;
	r.basis = CobiBasis::NAO;
	r.atom = { 0, 0, 1, 1, 2 };
	r.l = { 0, 1, 0, 1, 0 };
	r.weight = 2.0;
	r.P.push_back(dMatrix2(5, 5));
	const double a[2][5] = { { c1, 0, 0, s1, 0 }, { 0, c2, s2, 0, 0 } };
	for (int i = 0; i < 5; i++)
		for (int j = 0; j < 5; j++)
			for (int k = 0; k < 2; k++) r.P[0](i, j) += a[k][i] * a[k][j];
	for (const bool swap : { false, true }) {
		const ivec A = swap ? ivec{ 1, 2 } : ivec{ 0 }, B = swap ? ivec{ 0 } : ivec{ 1, 2 };
		const std::vector<PioPair> p = principal_interacting_orbitals(r, 0, A, B);
		ASSERT_EQ(p.size(), 2u);
		EXPECT_NEAR(p[0].index, 4.0 * c1 * c1 * s1 * s1, 1e-12);
		EXPECT_NEAR(p[1].index, 4.0 * c2 * c2 * s2 * s2, 1e-12);
		EXPECT_NEAR(p[0].n[swap], 2.0 * c1 * c1, 1e-12);
		EXPECT_NEAR(p[0].n[1 - swap], 2.0 * s1 * s1, 1e-12);
		EXPECT_NEAR(std::abs(p[0].u[swap][0]), 1.0, 1e-12);
		EXPECT_NEAR(std::abs(p[1].u[1 - swap][2]), 1.0, 1e-12);
	}
}

//Any cut through epoxide: the squared singular values add up to the two-centre indices across it
TEST(PioTests, IndicesAddUpToTheBondIndexOfTheCut)
{
	const WFN w(std::filesystem::path("../epoxide_gbw/epoxide.gbw"));
	const CobiResult r = cobi_matrices(w, CobiBasis::NAO);
	for (const ivec& A : { ivec{ 0 }, ivec{ 1 }, ivec{ 0, 1, 2 } }) {
		ivec B;
		double wiberg = 0.0, pio = 0.0;
		for (int b = 0; b < w.get_ncen(); b++)
			if (std::find(A.begin(), A.end(), b) == A.end()) B.push_back(b);
		for (const int a : A)
			for (const int b : B) wiberg += icobi(r, { a, b });
		for (const PioPair& p : principal_interacting_orbitals(r, 0, A, B)) pio += p.index;
		EXPECT_NEAR(pio, wiberg, 1e-8);
		EXPECT_GT(pio, 0.9);
	}
}
