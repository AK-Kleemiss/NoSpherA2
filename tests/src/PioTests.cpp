#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/nbo/pio.h"
#include "core/wfn/wfn_class.h"
#include "core/wfn/fchk.h"
#include "core/nbo/iao.h"
#include "core/analysis/eqc.h"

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

namespace
{
	//a file of the tree as this program's own .fchk, closed again before the caller reads it
	std::filesystem::path as_fchk(const std::filesystem::path &input, const std::string &name)
	{
		const std::filesystem::path out = std::filesystem::temp_directory_path() / name;
		std::ostringstream log;
		WFN w(input, false);
		w.assign_charge(w.calculate_charge());
		EXPECT_TRUE(w.guess_multiplicity(log)) << input;
		EXPECT_TRUE(free_fchk(log, out, "", w, false, true)) << input;
		return out;
	}
}

//The .fchk of a file holds every orbital over the contracted basis as the file does: the pictures of the pairs, which are
//C^T u, the IAO charges and the IBOs. O def2-QZVP brings f and g shells, where the signs of the two conventions differ.
TEST(PioTests, FchkKeepsTheOrbitalsOfThePictures)
{
	const std::filesystem::path root = nos_test_repo_root() / "tests";
	for (const std::filesystem::path &input : { root / "eqc_water_fg" / "water.gbw", root / "eqc_ethane" / "ethane.gbw" }) {
		const std::filesystem::path file = as_fchk(input, "nosphera2_pio_pictures.fchk");
		const WFN a(input, false), read(file, false), b(read); //-pio_cube and the IBOs work on copies
		std::filesystem::remove(file);
		const CobiResult ra = cobi_matrices(a, CobiBasis::NAO), rb = cobi_matrices(b, CobiBasis::NAO);
		ASSERT_EQ(rb.C.size(), 1u) << input;
		EXPECT_EQ(rb.H.size(), 1u) << input << ": the orbitals of the .fchk are not complete";
		EXPECT_EQ(rb.energy[0].size(), ra.energy[0].size()) << input << ": the zero orbitals of -fchk are in the table";
		ivec B;
		for (int k = 1; k < a.get_ncen(); k++) B.push_back(k);
		const std::vector<PioPair> pa = principal_interacting_orbitals(ra, 0, { 0 }, B), pb = principal_interacting_orbitals(rb, 0, { 0 }, B);
		EXPECT_NEAR(pa[0].index, pb[0].index, 1e-6);
		for (int x = 0; x < 2; x++) {
			const int n = static_cast<int>(a.get_nmo());
			vec ca(n, 0.0), cb(n, 0.0);
			double same = 0.0, norm = 0.0;
			for (int i = 0; i < n; i++) {
				for (int m = 0; m < static_cast<int>(ra.atom.size()); m++) {
					ca[i] += ra.C[0](m, i) * pa[0].u[x][m];
					cb[i] += rb.C[0](m, i) * pb[0].u[x][m];
				}
				//a virtual orbital may come back with the other sign only together with its primitives, which it does not
				same += ca[i] * cb[i];
				norm += cb[i] * cb[i];
			}
			EXPECT_NEAR(norm, 1.0, 1e-6) << input;
			EXPECT_NEAR(std::abs(same), 1.0, 1e-5) << input;
		}
		EXPECT_EQ(iao_refusal(b), "") << input;
		const CobiResult ia = cobi_matrices(a), ib = cobi_matrices(b);
		ASSERT_EQ(ib.basis, CobiBasis::IAO) << ib.note;
		for (int k = 0; k < a.get_ncen(); k++) EXPECT_NEAR(ia.charge[k], ib.charge[k], 1e-6);
	}
}

//-eqc from an .fchk starts at the orbitals of the file: orthonormal in the rebuilt basis, and the energies of the .gbw
TEST(PioTests, BondEnergyStartsFromAnFchk)
{
	const std::filesystem::path file = as_fchk(nos_test_repo_root() / "tests" / "eqc_water_fg" / "water.gbw", "nosphera2_eqc.fchk");
	options opt;
	opt.wfn = file;
	opt.eqc = true;
	opt.no_date = true;
	opt.eqc_frags = { { { 0, 1 }, 0, 2 }, { { 2 }, 0, 2 } };
	testing::internal::CaptureStdout();
	const int rc = eqc::run(opt);
	const std::string out = testing::internal::GetCapturedStdout();
	std::filesystem::remove(file);
	std::filesystem::remove(std::filesystem::path(file).replace_extension(".eqc_log"));
	EXPECT_EQ(rc, 0);
	EXPECT_EQ(out.find("are not orthonormal"), std::string::npos) << out;
	EXPECT_NE(out.find("E(DUSK) converged -76.05909044"), std::string::npos) << out;
}
