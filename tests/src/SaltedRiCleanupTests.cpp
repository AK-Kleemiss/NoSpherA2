#include "pch.h"

#include "core/base/convenience.h"
#include "core/base/constants.h"
#include "core/wfn/basis_set.h"
#include "core/integration/gto_integrals.h"
#include "core/salted/SALTED_utilities.h"
#include "solid_harmonic_ref.h"

// cart2sph: s and p are the unit or Y00/Y1m-scaled PYPZPX permutation, higher l
// the real solid harmonics in cart order xx,xy,xz,yy,yz,zz and m = -l..l, whatever 'normalized' says
TEST(SaltedRiCleanupTests, Cart2SphIsTheRealSolidHarmonics)
{
	for (int l = 0; l <= bite::max_angular_momentum; l++)
		for (int n = 0; n < 2; n++) {
			const dMatrix2 got = cart2sph(l, n == 1);
			ASSERT_EQ(got.extent(0), (size_t)constants::n_cart(l)) << "l " << l;
			ASSERT_EQ(got.extent(1), (size_t)(2 * l + 1)) << "l " << l;
			const double f = n == 1 || l > 1 ? 1.0 : l == 0 ? 0.282094791773878143 : 0.488602511902919921;
			dMatrix2 want(got.extent(0), got.extent(1));
			double big = 0.0;
			int c = 0;
			for (int i = l; i >= 0; i--)
				for (int j = l - i; j >= 0; j--, c++)
					for (int m = -l; m <= l; m++) {
						want(c, m + l) = l == 0 ? f : l == 1 ? ((j == 1 && m == -1) || (l - i - j == 1 && m == 0) || (i == 1 && m == 1) ? f : 0.0) : nos_test_solid_harmonic(l, m, j, l - i - j);
						big = std::max(big, std::abs(want(c, m + l)));
					}
			for (int i = 0; i < (int)want.extent(0); i++)
				for (int m = 0; m < 2 * l + 1; m++)
					EXPECT_NEAR(got(i, m), want(i, m), 1e-13 * big) << "l " << l << " normalized " << n << " cart " << i << " m " << m - l;
		}
}

// lmax is the highest primitive type of the species, nmax[<label><l>] its number of distinct shells of that l
TEST(SaltedRiCleanupTests, LmaxNmaxCountDistinctShellsPerL)
{
	BasisSet b;
	const SimplePrimitive h[] = { { 0, 0, 3.0, 0.5, 0 }, { 0, 0, 1.0, 0.5, 0 }, { 0, 0, 0.3, 1.0, 1 }, { 0, 1, 0.8, 1.0, 2 }, { 0, 2, 0.5, 1.0, 3 }, { 0, 2, 0.2, 1.0, 4 } };
	for (int i = 0; i < 6; i++) b.add_owned_primitive(h[i]);
	b.set_range_for_element(0, 0, 6);
	const SimplePrimitive c[] = { { 0, 0, 9.0, 1.0, 0 }, { 0, 3, 1.1, 1.0, 1 } };
	for (int i = 0; i < 2; i++) b.add_owned_primitive(c[i]);
	b.set_range_for_element(5, 6, 2);
	std::unordered_map<std::string, int> lmax, nmax;
	SALTED_Utils::set_lmax_nmax(lmax, nmax, b, { "H", "C" });
	EXPECT_EQ(lmax["H"], 2);
	EXPECT_EQ(nmax["H0"], 2);
	EXPECT_EQ(nmax["H1"], 1);
	EXPECT_EQ(nmax["H2"], 2);
	EXPECT_EQ(lmax["C"], 3);
	EXPECT_EQ(nmax["C0"], 1);
	EXPECT_EQ(nmax["C1"], 0);
	EXPECT_EQ(nmax["C2"], 0);
	EXPECT_EQ(nmax["C3"], 1);
	EXPECT_EQ(SALTED_Utils::get_lmax_max(lmax), 3);
}
