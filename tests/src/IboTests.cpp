#include "pch.h"

#include "core/NoSpherA2.h"
#include "core/base/constants.h"
#include "core/base/dense_la.h"
#include "core/nbo/ibo.h"
#include "core/wfn/ccsd_density.h"
#include "core/wfn/wfn_class.h"

//IAO/IBO checks on closed-shell ORCA wavefunctions. parent.molden is orca_2mkl's conversion of parent.gbw
//(ORCA 6.1.1), so both readers must give the same IBOs.

namespace {

	std::filesystem::path fixture(const std::string& dir, const std::string& file)
	{
		const auto p = nos_test_repo_root() / "tests" / dir / file;
		return std::filesystem::exists(p) ? p : std::filesystem::path{};
	}

	int count(const IBOResult& r, const IBOKind k)
	{
		return static_cast<int>(std::count(r.kind.begin(), r.kind.end(), k));
	}

	//charges sum to the molecular charge, populations to one per IBO, U orthogonal
	void check_invariants(const IBOResult& r, const double charge)
	{
		const int n = static_cast<int>(r.mos.size());
		EXPECT_NEAR(std::accumulate(r.charge.begin(), r.charge.end(), 0.0), charge, 1e-8);
		for (int k = 0; k < n; k++) {
			double iao = 0.0, mul = 0.0;
			for (size_t a = 0; a < r.iao_pop.extent(0); a++)
				iao += r.iao_pop(a, k), mul += r.mulliken(a, k);
			EXPECT_NEAR(iao, 1.0, 1e-8) << k;
			EXPECT_NEAR(mul, 1.0, 1e-8) << k;
			for (int l = 0; l < n; l++) {
				double d = 0.0;
				for (int i = 0; i < n; i++)
					d += r.U(i, k) * r.U(i, l);
				EXPECT_NEAR(d, k == l ? 1.0 : 0.0, 1e-10) << k << "," << l;
			}
		}
	}
}

//C2H4O: 3 cores, the two O lone pairs, C-C, two C-O and four C-H bonds
TEST(IboTests, EpoxideClassification)
{
	const auto p = fixture("epoxide_gbw", "epoxide.gbw");
	if (p.empty()) GTEST_SKIP() << "tests/epoxide_gbw/epoxide.gbw not found";
	WFN wavy(p);
	const IBOResult r = intrinsic_bond_orbitals(wavy);
	ASSERT_EQ(r.mos.size(), 12u);
	check_invariants(r, 0.0);
	EXPECT_EQ(count(r, IBOKind::Core), 3);
	EXPECT_EQ(count(r, IBOKind::LonePair), 2);
	EXPECT_EQ(count(r, IBOKind::Bond), 7);
	for (int k = 0; k < 12; k++) {
		if (r.kind[k] == IBOKind::LonePair) EXPECT_EQ(r.centres[k][0], 0);
		if (r.kind[k] != IBOKind::Bond) continue;
		EXPECT_GT(r.iao_pop(r.centres[k][0], k) + r.iao_pop(r.centres[k][1], k), 0.85) << k;
	}
	EXPECT_GT(r.found.f, r.functional_start);
	//the cores do not mix with the lone pairs of their atom: O 1s and C 1s keep their canonical energies to 0.3 Eh
	EXPECT_NEAR(r.energy[0], wavy.get_MO_energy(0), 0.3);
	EXPECT_NEAR(r.energy[1], wavy.get_MO_energy(1), 0.3);
	EXPECT_EQ(ibo_selection(r, "C2:C5").size(), 1u);
	EXPECT_EQ(ibo_selection(r, "1:2,O1:C5").size(), 2u);
	EXPECT_EQ(ibo_selection(r, "all,3").size(), 13u);
}

//The IBOs as primitive coefficients rotate the occupied space: the density at any point is unchanged and each
//IBO equals sum_i U(i, k) phi_i.
TEST(IboTests, IboWavefunctionKeepsTheDensity)
{
	const auto p = fixture("epoxide_gbw", "epoxide.gbw");
	if (p.empty()) GTEST_SKIP() << "tests/epoxide_gbw/epoxide.gbw not found";
	WFN wavy(p);
	const IBOResult r = intrinsic_bond_orbitals(wavy);
	const WFN w = ibo_wfn(wavy, r);
	const int n = static_cast<int>(r.mos.size());
	for (const d3& x : {d3{0.5, 13.2, 1.6}, d3{0.0, 14.0, 3.0}, d3{-1.0, 13.5, 2.5}}) {
		vec phi(n);
		double rho = 0.0, rho_ibo = 0.0;
		for (int i = 0; i < n; i++) {
			phi[i] = wavy.computeMO(x, r.mos[i]);
			rho += 2.0 * phi[i] * phi[i];
		}
		for (int k = 0; k < n; k++) {
			double v = 0.0;
			for (int i = 0; i < n; i++)
				v += r.U(i, k) * phi[i];
			const double ibo = w.computeMO(x, r.mos[k]);
			EXPECT_NEAR(ibo, v, 1e-10) << k;
			rho_ibo += 2.0 * ibo * ibo;
		}
		EXPECT_NEAR(rho_ibo, rho, 1e-10);
	}
}

//CH3F, def2-SVP (d shells): gbw and the spherical molden of the same run give the same IBOs
TEST(IboTests, GbwAndMoldenAgree)
{
	const auto g = fixture("eqc_ch3f_pbe0", "parent.gbw"), m = fixture("eqc_ch3f_pbe0", "parent.molden");
	if (g.empty() || m.empty()) GTEST_SKIP() << "tests/eqc_ch3f_pbe0/parent.gbw or parent.molden not found";
	WFN wg(g), wm(m);
	const IBOResult a = intrinsic_bond_orbitals(wg), b = intrinsic_bond_orbitals(wm);
	check_invariants(a, 0.0);
	ASSERT_EQ(a.mos.size(), 9u);
	ASSERT_EQ(b.mos.size(), 9u);
	EXPECT_EQ(count(a, IBOKind::Core), 2);
	EXPECT_EQ(count(a, IBOKind::LonePair), 3);
	EXPECT_EQ(count(a, IBOKind::Bond), 4);
	EXPECT_EQ(ibo_selection(a, "C1:F2").size(), 1u);
	for (size_t at = 0; at < a.charge.size(); at++)
		EXPECT_NEAR(a.charge[at], b.charge[at], 1e-6) << at;
	EXPECT_NEAR(a.found.f, b.found.f, 1e-6);
	for (int k = 0; k < 9; k++) {
		EXPECT_EQ(a.kind[k], b.kind[k]) << k;
		EXPECT_EQ(a.centres[k], b.centres[k]) << k;
		EXPECT_NEAR(a.energy[k], b.energy[k], 1e-6) << k;
		for (size_t at = 0; at < a.charge.size(); at++)
			EXPECT_NEAR(a.mulliken(at, k), b.mulliken(at, k), 1e-5) << k << "," << at;
	}
}

//The Boys functional of a linear molecule is almost flat: Jacobi sweeps alone creep for more than 1000 sweeps
TEST(IboTests, BoysOfALinearMoleculeConverges)
{
	const auto p = fixture("ECP_HgI2", "HgI2_def2.gbw");
	if (p.empty()) GTEST_SKIP() << "tests/ECP_HgI2/HgI2_def2.gbw not found";
	const Localisation found = intrinsic_bond_orbitals(WFN(p), true).found;
	EXPECT_TRUE(found.maximum);
	EXPECT_EQ(found.same + found.equal + found.lower, 11);
	EXPECT_LT(found.sweeps, 11 * 500);
	const auto dir = std::filesystem::temp_directory_path() / "nos_ibo_boys", back = std::filesystem::current_path();
	std::filesystem::create_directories(dir);
	std::filesystem::copy_file(p, dir / "hgi2.gbw", std::filesystem::copy_options::overwrite_existing);
	std::filesystem::current_path(dir);
	std::vector<std::string> args = {"NoSpherA2", "-no_spin_eli", "-eli_contributions", "-eli_analysis", "hgi2.gbw", "-no_date"};
	std::vector<char*> argv;
	for (std::string& a : args) argv.push_back(a.data());
	EXPECT_EQ(run_app(static_cast<int>(argv.size()), argv.data()), 0);
	std::filesystem::current_path(back);
	std::ifstream in(dir / "hgi2.eli_log");
	const std::string log((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
	in.close();
	EXPECT_EQ(log.find("Boys-IBO skipped"), std::string::npos);
	EXPECT_NE(log.find("PM-IBO"), std::string::npos);
	std::filesystem::remove_all(dir);
}

namespace
{
	//IBOs of a molecule from DUSK's SCF; text: [scf] keys after input
	IBOResult ibo_of(const std::string& xyz, const int n, const std::string& text, const bool boys = false)
	{
		const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_ibo_" + std::to_string(::testing::UnitTest::GetInstance()->random_seed()));
		std::filesystem::create_directories(d);
		std::ofstream(d / "m.xyz") << n << "\n\n" << xyz;
		std::ofstream(d / "m.toml") << "[scf]\ninput = \"" << (d / "m.xyz").generic_string() << "\"\n" << text;
		std::ostringstream log;
		const WFN w = wavefunction_from_toml(d / "m.toml", 2000.0, d / "scf.log", log);
		std::filesystem::remove_all(d);
		return intrinsic_bond_orbitals(w, boys);
	}

	const std::string luf3 = "Lu 0 0 0\nF 1.97 0 0\nF -0.985 1.7060700455 0\nF -0.985 -1.7060700455 0\n";
	const std::string gaf3 = "Ga 0 0 0\nF 1.71 0 0\nF -0.855 1.480903 0\nF -0.855 -1.480903 0\n";
}

//Only filled reference shells are cores. The nearly empty 6s of Lu (HF) and 4p of Ga have a mean orbital energy below the outer core
//shell; taken for a core, they left one function of that shell among the valence orbitals and spread the bonds over the fluorines
TEST(IboTests, NearlyEmptyShellsAreNoCores)
{
	for (const auto& [xyz, text] : { std::pair<std::string, std::string>(luf3, "method = \"hf\"\nbasis = \"def2-svp\"\n"), std::pair<std::string, std::string>(gaf3, "method = \"pbe0\"\nbasis = \"def2-svp\"\n") }) {
		const IBOResult r = ibo_of(xyz, 4, text);
		EXPECT_EQ(count(r, IBOKind::Delocalised), 0);
		ASSERT_EQ(count(r, IBOKind::Bond), 3);
		vec bond;
		ivec partner;
		for (int k = 0; k < static_cast<int>(r.kind.size()); k++)
			if (r.kind[k] == IBOKind::Bond) {
				bond.push_back(r.iao_pop(0, k)), partner.push_back(r.centres[k][1]);
				EXPECT_EQ(r.centres[k][0], 0);
			}
		EXPECT_EQ(partner, (ivec{ 1, 2, 3 }));
		EXPECT_NEAR(bond[0], bond[1], 1e-3);
		EXPECT_NEAR(bond[0], bond[2], 1e-3);
	}
}

//The pi orbitals of C5H5- turn about the ring almost freely: sweeps alone creep, and where they end depends on the order of the atoms
//and the orientation. HF has no grid, so both wavefunctions are the same
TEST(IboTests, CyclopentadienylDoesNotDependOnOrderAndOrientation)
{
	const std::string text = "method = \"hf\"\nbasis = \"def2-svp\"\ncharge = -1\n";
	std::ostringstream a, b;
	a << std::fixed << std::setprecision(10), b << std::fixed << std::setprecision(10);
	for (int i = 0; i < 10; i++) {
		const double r = i % 2 ? 2.29 : 1.20, p = constants::TWO_PI * (i / 2) / 5.0, q = constants::TWO_PI * ((i / 2 * 2) % 5) / 5.0 + 0.3;
		a << (i % 2 ? "H " : "C ") << r * std::cos(p) << " " << r * std::sin(p) << " 0\n";
		b << (i % 2 ? "H " : "C ") << 0.6 * r * std::cos(q) << " " << r * std::sin(q) << " " << 0.8 * r * std::cos(q) << "\n";
	}
	const IBOResult x = ibo_of(a.str(), 10, text), y = ibo_of(b.str(), 10, text);
	EXPECT_TRUE(x.found.maximum);
	EXPECT_TRUE(y.found.maximum);
	EXPECT_LT(x.found.curvature, 1e-6);
	EXPECT_NEAR(x.found.f, y.found.f, 1e-6);
}

//SiCl4: four equal bonds and three lone pairs on every chlorine
TEST(IboTests, SiliconTetrachlorideIsTetrahedral)
{
	const double d = 2.02 / std::sqrt(3.0);
	std::ostringstream xyz;
	xyz << "Si 0 0 0\nCl " << d << " " << d << " " << d << "\nCl " << -d << " " << -d << " " << d << "\nCl " << -d << " " << d << " " << -d << "\nCl " << d << " " << -d << " " << -d << "\n";
	const IBOResult r = ibo_of(xyz.str(), 5, "method = \"hf\"\nbasis = \"def2-svp\"\n");
	EXPECT_TRUE(r.found.maximum);
	EXPECT_EQ(count(r, IBOKind::Bond), 4);
	EXPECT_EQ(count(r, IBOKind::LonePair), 12);
	vec si;
	for (int k = 0; k < static_cast<int>(r.kind.size()); k++)
		if (r.kind[k] == IBOKind::Bond) si.push_back(r.iao_pop(0, k));
	for (const double q : si) EXPECT_NEAR(q, si[0], 1e-4);
}

//A maximum is one: every rotation of random orbitals away from it lowers both functionals
TEST(IboTests, EveryRotationAwayFromTheMaximumLowersTheFunctional)
{
	const int n = 6, n2 = 12;
	std::mt19937 gen(3);
	std::normal_distribution<double> nd;
	dMatrix2 M(n2, n), V;
	for (int i = 0; i < n2 * n; i++) M.data()[i] = nd(gen);
	vec w;
	ASSERT_TRUE(la::sym_eig(la::mm(M, M, true), w, V));
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) V(i, j) /= std::sqrt(w[j]);
	LocalisationProblem ibo, boys;
	ibo.first = { 0, 3, 6, 9, 12 }, ibo.L = la::mm(M, V);
	for (int c = 0; c < 3; c++) {
		dMatrix2 R(n, n);
		for (int i = 0; i < n; i++)
			for (int j = 0; j <= i; j++) R(i, j) = R(j, i) = nd(gen);
		boys.O.push_back(R);
	}
	for (const bool b : { false, true }) {
		LocalisationProblem p = b ? boys : ibo;
		const Localisation r = localise(p, la::identity(n));
		EXPECT_TRUE(r.maximum);
		EXPECT_EQ(r.same + r.equal + r.lower, 11);
		if (b) for (dMatrix2& R : p.O) R = la::congruence(r.U, R);
		else p.L = la::mm(p.L, r.U);
		EXPECT_NEAR(localisation_functional(p), r.f, 1e-10);
		for (int t = 0; t < 40; t++) {
			dMatrix2 E = la::identity(n);
			for (int i = 0; i < n; i++)
				for (int j = 0; j < i; j++) {
					const double x = 0.01 * nd(gen), c = std::cos(x), s = std::sin(x);
					for (int k = 0; k < n; k++) {
						const double a = E(k, i), d = E(k, j);
						E(k, i) = c * a + s * d, E(k, j) = -s * a + c * d;
					}
				}
			LocalisationProblem q = p;
			if (b) for (dMatrix2& R : q.O) R = la::congruence(E, R);
			else q.L = la::mm(q.L, E);
			EXPECT_LT(localisation_functional(q), r.f);
		}
	}
}

//No rotation of one pair of these three orbitals raises the Boys functional above 3, but one of all three reaches 3.51. Sweeps leave
//them as they are, in exact numbers, so only the second-order step gets away
TEST(IboTests, BoysLeavesASaddlePoint)
{
	LocalisationProblem p;
	for (int c = 0; c < 3; c++) {
		dMatrix2 O(3, 3);
		O(c, c) = 1.0, O((c + 1) % 3, (c + 2) % 3) = O((c + 2) % 3, (c + 1) % 3) = 0.625;
		p.O.push_back(O);
	}
	EXPECT_EQ(localisation_functional(p), 3.0);
	const Localisation r = localise(p, la::identity(3), 0);
	EXPECT_TRUE(r.maximum);
	EXPECT_GT(r.steps, 0);
	EXPECT_NEAR(r.f, 3.51355, 1e-5);
}

//The orbitals of a degenerate shell come out of the SCF in any rotation. The Boys orbitals do not depend on it, even from one start
TEST(IboTests, BoysDoesNotDependOnTheRotationOfTheOrbitals)
{
	const int n = 8;
	std::mt19937 gen(5);
	std::normal_distribution<double> nd;
	for (int t = 0; t < 10; t++) {
		LocalisationProblem p, q;
		dMatrix2 M(n, n), V;
		for (int i = 0; i < n * n; i++) M.data()[i] = nd(gen);
		vec w;
		ASSERT_TRUE(la::sym_eig(la::mm(M, M, true), w, V));
		for (int c = 0; c < 3; c++) {
			dMatrix2 R(n, n);
			for (int i = 0; i < n; i++)
				for (int j = 0; j <= i; j++) R(i, j) = R(j, i) = nd(gen);
			p.O.push_back(R), q.O.push_back(la::congruence(V, R));
		}
		const Localisation a = localise(p, dMatrix2(), 0), b = localise(q, dMatrix2(), 0);
		EXPECT_TRUE(a.maximum && b.maximum);
		EXPECT_NEAR(a.f, b.f, 1e-9) << t;
		//V b.U = a.U but for the order and the signs of the orbitals
		const dMatrix2 D = la::mm(a.U, la::mm(V, b.U), true);
		for (int i = 0; i < n; i++) {
			double m = 0.0;
			for (int j = 0; j < n; j++) m = std::max(m, std::abs(D(i, j)));
			EXPECT_NEAR(m, 1.0, 1e-6) << t;
		}
	}
}

//The Boys functional of the allyl cation has two maxima, 0.0023 bohr^2 apart: the higher one is taken
TEST(IboTests, BoysTakesTheHigherMaximumOfTheAllylCation)
{
	const std::string xyz = "C -0.00000 0.00000 0.50154\nC 1.17847 0.00000 -0.20658\nC -1.17847 -0.00000 -0.20658\nH -0.00000 -0.00000 1.58601\nH 2.14469 -0.00000 0.29181\nH -2.14469 0.00000 0.29181\nH 1.17787 0.00000 -1.29401\nH -1.17787 -0.00000 -1.29401\n";
	const IBOResult r = ibo_of(xyz, 8, "method = \"hf\"\nbasis = \"def2-tzvp\"\ncharge = 1\n", true);
	EXPECT_TRUE(r.found.maximum);
	EXPECT_NEAR(r.found.f, 58.19171, 1e-4);
}
