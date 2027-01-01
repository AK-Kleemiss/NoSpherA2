#include "pch.h"
#include "core/nbo/nbo.h"
#include "core/wfn/wfn_class.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

//native_nbo() on a real wavefunction, checked by sum rules rather than a golden: a column read one
//position off agrees with a golden written from the same code, but not with the electron count.

namespace {

	std::filesystem::path ethane_fixture()
	{
		const auto p = nos_test_repo_root() / "tests" / "TFVC" / "ethane.gbw";
		return std::filesystem::exists(p) ? p : std::filesystem::path{};
	}

	std::filesystem::path fchk_fixture()
	{
		const auto p = nos_test_repo_root() / "tests" / "alanine_occ" / "alanine.owf.fchk";
		return std::filesystem::exists(p) ? p : std::filesystem::path{};
	}

	std::filesystem::path allyl_fixture(const std::string& name)
	{
		const auto p = nos_test_repo_root() / "tests" / "allyl_occ" / (name + ".owf.fchk");
		return std::filesystem::exists(p) ? p : std::filesystem::path{};
	}

	NboResults allyl_nrt(const std::filesystem::path& p)
	{
		WFN wavy(p);
		NboOptions options;
		options.nrt = true;
		std::ostringstream log;
		return native_nbo(wavy, options, log);
	}

	const NboBondOrder* bond_order(const NboResults& r, const std::string& spin, const int a, const int b)
	{
		for (const NboBondOrder& o : r.nrt.bond_orders)
			if (!o.diagonal && o.spin == spin && o.atom1 == a && o.atom2 == b) return &o;
		return nullptr;
	}

	//what nbo_cube_wfn logs per orbital: 1 - |t|^2 of the NAO -> AO -> MO expansion
	vec norms_lost(const std::string& log)
	{
		vec out;
		const std::string key = "norm lost in the MO expansion ";
		for (size_t at = log.find(key); at != std::string::npos; at = log.find(key, at + 1))
			out.push_back(std::stod(log.substr(at + key.size())));
		return out;
	}

	//"..., atoms (%): C1 55.32 H2 44.21, norm lost ..." -> the leading centre's label and share
	std::vector<std::pair<std::string, double>> leading_centres(const std::string& log)
	{
		std::vector<std::pair<std::string, double>> out;
		const std::string key = "atoms (%): ";
		for (size_t at = log.find(key); at != std::string::npos; at = log.find(key, at + 1)) {
			std::istringstream line(log.substr(at + key.size()));
			std::string label;
			double share = 0.0;
			line >> label >> share;
			out.emplace_back(label, share);
		}
		return out;
	}

	//first printed NBO of the given type in a spin block, 0 if the block has none
	int first_of(const NboResults& r, const std::string& spin, const std::string& type)
	{
		for (const NboOrbital& o : r.orbitals)
			if (o.spin == spin && o.type == type) return o.index;
		return 0;
	}

}  // namespace

//Ethane, closed shell, no ECP: the totals must reproduce the MO occupation sum and the charges the
//molecular charge.  core + valence + Rydberg == total catches an NAO the classifier puts in no class or
//two; the NAO table and the population table come from separate loops; NAO occupancies are eigenvalues
//of a one-particle density in an orthonormal basis, so lie in [0, 2].
TEST(NboNativeTests, TheNativePopulationsObeyTheirSumRules)
{
	const auto p = ethane_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/TFVC/ethane.gbw not found";

	WFN wavy(p);
	ASSERT_FALSE(wavy.get_has_ECPs()) << "the charge sum rule below assumes Z_eff == Z";
	const double electrons = wavy.count_nr_electrons();
	ASSERT_GT(electrons, 0.0);

	NboOptions options;  //no NRT: this is about the populations, and NRT has its own tests
	std::ostringstream log;
	const NboResults r = native_nbo(wavy, options, log);

	ASSERT_EQ(static_cast<int>(r.npa.size()), wavy.get_ncen());
	double total_sum = 0.0, charge_sum = 0.0;
	for (const NboAtomPopulation &a : r.npa) {
		EXPECT_NEAR(a.core + a.valence + a.rydberg, a.total, 1.0e-8)
			<< "atom " << a.index << " " << a.element << ": the NAO classes do not partition it";
		total_sum += a.total;
		charge_sum += a.charge;
	}
	EXPECT_NEAR(total_sum, electrons, 1.0e-6);
	EXPECT_NEAR(charge_sum, static_cast<double>(wavy.get_charge()), 1.0e-6);

	ASSERT_FALSE(r.nao.empty());
	double nao_sum = 0.0;
	for (const NboNao &n : r.nao) {
		EXPECT_GE(n.occupancy, -1.0e-8) << "NAO " << n.index << " holds a negative population";
		EXPECT_LE(n.occupancy, 2.0 + 1.0e-8) << "NAO " << n.index << " holds more than two electrons";
		nao_sum += n.occupancy;
	}
	EXPECT_NEAR(nao_sum, total_sum, 1.0e-6)
		<< "the NAO table and the population table disagree about how many electrons there are";
}

//Lewis, antibonds and Rydbergs together are an orthonormal basis of the NAO space, so the occupancies
//sum to Tr(gamma), the electron count.
TEST(NboNativeTests, EveryAcceptedOrbitalNamesRealCentres)
{
	const auto p = ethane_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/TFVC/ethane.gbw not found";

	WFN wavy(p);
	const double electrons = wavy.count_nr_electrons();
	NboOptions options;
	std::ostringstream log;
	const NboResults r = native_nbo(wavy, options, log);

	ASSERT_FALSE(r.orbitals.empty());
	double occupancy_sum = 0.0;
	for (const NboOrbital &o : r.orbitals) occupancy_sum += o.occupancy;
	EXPECT_NEAR(occupancy_sum, electrons, 1.0e-6);
	//<phi|gamma|phi> for normalised phi is bounded by gamma's largest eigenvalue, orthogonal or not
	for (const NboOrbital &o : r.orbitals) {
		EXPECT_GE(o.occupancy, -1.0e-8) << "orbital " << o.index << " " << o.type << " is negative";
		EXPECT_LE(o.occupancy, 2.0 + 1.0e-8) << "orbital " << o.index << " " << o.type << " is over two";
	}

	for (const NboOrbital &o : r.orbitals) {
		ASSERT_FALSE(o.centers.empty()) << "orbital " << o.index << " " << o.type << " has no centre";
		for (const int c : o.centers) {
			EXPECT_GE(c, 1);
			EXPECT_LE(c, static_cast<int>(wavy.get_ncen()));
		}
		if (o.centers.size() == 2)
			EXPECT_NE(o.centers[0], o.centers[1]) << "orbital " << o.index << " bonds an atom to itself";
	}
}

//A density whose Tr(P*S) is far from the electron count must be refused by name instead of yielding an
//NPA table with wrong charges. Without read_fchk's DM the .47 writer rebuilds the density from the
//primitives, where the first MO is stretched by 10 %.
//std::cout goes to stderr in the child: err_checkf writes to the stream it is handed and a death test
//matches stderr.
TEST(NboNativeTests, AnArchiveThatDoesNotDescribeTheWavefunctionIsRefusedByName)
{
	const auto p = fchk_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/alanine_occ/alanine.owf.fchk not found";
	const auto out = std::filesystem::temp_directory_path() / "nos_nbo_native_refusal.47";

	EXPECT_EXIT(
		{
			std::cout.rdbuf(std::cerr.rdbuf());
			WFN wavy(p);
			wavy.set_dm(dMatrix2());
			for (int i = 0; i < wavy.get_nex(); i++)
				wavy.set_MO_coef(0, i, 1.1 * wavy.get_MO_coef(0, i));
			wavy.write_nbo(out, false);
		},
		::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE),
		"does not describe this wavefunction");

	std::error_code ec;
	std::filesystem::remove(out, ec);
}

//The same closed-shell fchk with the DM read_fchk builds is a valid archive (a refusal exits the process).
//F = S C^T eps C S belongs to that density only if C is orthonormal in the archive's S: Tr(P F) = sum n_m eps_m.
TEST(NboNativeTests, ASphericalFchkWritesAnArchive)
{
	const auto p = fchk_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/alanine_occ/alanine.owf.fchk not found";
	const auto out = std::filesystem::temp_directory_path() / "nos_nbo_native_fchk.47";
	WFN wavy(p);
	wavy.write_nbo(out, false);
	ASSERT_TRUE(std::filesystem::exists(out));
	const NboInput in = read_file47(out);
	ASSERT_EQ(in.fock.size(), 1u);
	double tr = 0.0, sum = 0.0;
	for (int i = 0; i < in.n; i++)
		for (int j = 0; j < in.n; j++)
			tr += in.density[0](i, j) * in.fock[0](j, i);
	for (int m = 0; m < wavy.get_nmo(); m++)
		sum += wavy.get_MO_occ(m) * wavy.get_MO_energy(m);
	EXPECT_NEAR(tr, sum, 1e-6 * std::abs(sum));
	std::error_code ec;
	std::filesystem::remove(out, ec);
}

//-nrt_target 0 on ethane: the second cycle walks from the weighted structures and states the Frank-Wolfe floor of
//its fit at the warm start, which the fit cannot go below
TEST(NboNativeTests, AGrownNrtCycleStatesAFloorItsFitRespects)
{
	const auto p = ethane_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/TFVC/ethane.gbw not found";
	WFN wavy(p);
	NboOptions options;
	options.nrt = true;
	options.nrt_target = 0.0;
	std::ostringstream log;
	const NboResults r = native_nbo(wavy, options, log);
	int floors = 0;
	for (const std::string& n : r.nrt.notes) {
		const size_t b = n.find("bound before the fit ");
		if (b == std::string::npos) continue;
		floors++;
		EXPECT_LE(std::stod(n.substr(b + 21)), std::stod(n.substr(n.find("D(w) = ") + 7)) + 1e-6) << n;
	}
	EXPECT_GT(floors, 0);
	//-nrt_screen on every walk with a threshold no reduced cost reaches: each walk's structures get approximate
	//orbitals, wait and join 16 at a time between refits, and the end is the unscreened set and fit
	options.nrt_screen = 1e6;
	options.nrt_screen_min = 1;
	const NboResults s = native_nbo(wavy, options, log);
	EXPECT_EQ(s.nrt.structures_found, r.nrt.structures_found);
	EXPECT_NEAR(s.nrt.d_w, r.nrt.d_w, 1e-6);
	EXPECT_TRUE(std::any_of(s.nrt.notes.begin(), s.nrt.notes.end(), [](const std::string& n) { return n.rfind("-nrt_screen", 0) == 0; }));
	//-nrt_stall: nine builds whose mixing stopped gaining end before the cap, and the fit does not move
	options.nrt_screen = -1.0;
	options.nrt_stall = 20;
	const NboResults t = native_nbo(wavy, options, log);
	EXPECT_EQ(t.nrt.structures_found, r.nrt.structures_found);
	EXPECT_NEAR(t.nrt.d_w, r.nrt.d_w, 1e-6);
	EXPECT_TRUE(std::any_of(t.nrt.notes.begin(), t.nrt.notes.end(), [](const std::string& n) { return n.rfind("-nrt_stall", 0) == 0; }));
}

//CH3 doublet, `occ scf` B3LYP(VWN5)/def2-TZVP at the geometry of tests/nbo_reference_v2/data/ch3, where NBO 7
//splits each C-H bond 0.404/0.096 (covalent/ionic) in the spin holding the radical and 0.432/0.068 in the other,
//with D 0.0103 and 0.0065. OCC puts the radical in beta, NBO 7's ORCA run in alpha.
TEST(NboNativeTests, MethylRadicalSplitsItsBondsPerSpinAsNbo7Does)
{
	const auto p = nos_test_repo_root() / "tests" / "ch3_occ" / "ch3.owf.fchk";
	if (!std::filesystem::exists(p))
		GTEST_SKIP() << "tests/ch3_occ/ch3.owf.fchk not found";
	WFN wavy(p);
	NboOptions options;
	options.nrt = true;
	std::ostringstream log;
	const NboResults r = native_nbo(wavy, options, log);
	ASSERT_TRUE(r.open_shell);
	EXPECT_NEAR(r.npa[0].spin_density, -1.08333, 2e-3);
	int bonds = 0;
	for (const NboBondOrder& b : r.nrt.bond_orders) {
		if (b.diagonal || b.total == 0.0) continue;
		const double cov = b.spin == "beta" ? 0.404 : 0.432;
		EXPECT_NEAR(b.covalent, cov, 3e-3) << b.spin << " C1-H" << b.atom2;
		EXPECT_NEAR(b.covalent + b.ionic, 0.5, 1e-9);
		bonds++;
	}
	EXPECT_EQ(bonds, 6);
	ASSERT_EQ(r.nrt.spin_d.size(), 2u);
	EXPECT_GT(r.nrt.spin_d[1].d_0, r.nrt.spin_d[0].d_0) << "the radical's spin carries the larger D";
}

//-nbo_cube on the same CH3 doublet.  print_nbo numbers alpha then beta in one sequence, so a number
//alone has to find its spin block, and each block has to reach the primitives through its own $LCAOMO
//and its own spin's MOs.  Taking the wrong block is silent in every other respect - the cube still
//comes out, it is just the wrong orbital - but the expansion t = C_MO S x only recovers the whole NBO
//when C_MO is the block the orbital was found in, so the logged 1 - |t|^2 is what catches it.
TEST(NboNativeTests, OpenShellNboCubesComeFromTheirOwnSpinsMOs)
{
	const auto p = nos_test_repo_root() / "tests" / "ch3_occ" / "ch3.owf.fchk";
	if (!std::filesystem::exists(p))
		GTEST_SKIP() << "tests/ch3_occ/ch3.owf.fchk not found";
	WFN wavy(p);
	WFN copy(wavy);  //native_nbo renormalises the stored basis; the cubes take the untouched one
	NboOptions options;
	std::ostringstream log;
	NboOrbitalSpace space;
	const NboResults r = native_nbo(copy, options, log, &space);
	ASSERT_TRUE(r.open_shell);
	ASSERT_EQ(space.lewis.size(), 2u) << "an open shell leaves one orbital space per spin";
	ASSERT_EQ(space.lcaomo.size(), 2u);

	const int a = first_of(r, "alpha", "BD"), b = first_of(r, "beta", "BD");
	ASSERT_GT(a, 0);
	ASSERT_GT(b, 0);
	EXPECT_GT(b, a) << "beta is numbered after alpha in one running sequence";

	std::ostringstream cube_log;
	std::vector<std::pair<int, std::string>> picked;
	const WFN w = nbo_cube_wfn(wavy, r, space, std::to_string(a) + "," + std::to_string(b), false, picked, cube_log);
	ASSERT_EQ(picked.size(), 2u);
	EXPECT_NE(picked[0].second.find("alpha"), std::string::npos) << picked[0].second;
	EXPECT_NE(picked[1].second.find("beta"), std::string::npos) << picked[1].second;

	const vec lost = norms_lost(cube_log.str());
	ASSERT_EQ(lost.size(), 2u) << cube_log.str();
	for (const double l : lost)
		EXPECT_LT(std::abs(l), 1e-8) << "the expansion did not recover the NBO:\n" << cube_log.str();

	//A beta orbital is found in block 1 but printed with a number that counts from alpha, so its
	//coefficients come out of lewis[1].printed[number - 1 - base]. Drop that offset and the number
	//still resolves - to a different orbital of the same block - and nothing above notices. The atom
	//shares the cube is built from have to be the ones the NBO table reported for that very orbital.
	const auto lead = leading_centres(cube_log.str());
	ASSERT_EQ(lead.size(), 2u) << cube_log.str();
	for (size_t k = 0; k < 2; k++) {
		const NboOrbital& o = *std::find_if(r.orbitals.begin(), r.orbitals.end(),
											[&](const NboOrbital& x) { return x.index == picked[k].first; });
		const NboHybrid* best = nullptr;
		for (const NboHybrid& h : o.hybrids)
			if (!best || h.weight_percent > best->weight_percent) best = &h;
		ASSERT_NE(best, nullptr);
		EXPECT_EQ(lead[k].first, best->element + std::to_string(best->center)) << cube_log.str();
		EXPECT_NEAR(lead[k].second, best->weight_percent, 0.01) << cube_log.str();
	}

	//a doublet's alpha and beta C-H bonds are different orbitals, so the two slots must differ
	bool differ = false;
	for (int e = 0; e < wavy.get_nex() && !differ; e++)
		differ = std::abs(w.get_MO_coef(0, e) - w.get_MO_coef(1, e)) > 1e-8;
	EXPECT_TRUE(differ) << "both slots hold the same orbital";
}

//The closed-shell path through the same code: one block, numbers unchanged, no spin in the label.
TEST(NboNativeTests, ClosedShellNboCubesKeepOneUnlabelledBlock)
{
	const auto p = ethane_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/TFVC/ethane.gbw not found";
	WFN wavy(p);
	WFN copy(wavy);
	NboOptions options;
	std::ostringstream log;
	NboOrbitalSpace space;
	const NboResults r = native_nbo(copy, options, log, &space);
	ASSERT_FALSE(r.open_shell);
	ASSERT_EQ(space.lewis.size(), 1u);

	const int c = first_of(r, "", "BD");
	ASSERT_GT(c, 0);
	std::ostringstream cube_log;
	std::vector<std::pair<int, std::string>> picked;
	nbo_cube_wfn(wavy, r, space, std::to_string(c), false, picked, cube_log);
	ASSERT_EQ(picked.size(), 1u);
	EXPECT_EQ(picked[0].first, c);
	EXPECT_EQ(picked[0].second.find("alpha"), std::string::npos) << picked[0].second;
	const vec lost = norms_lost(cube_log.str());
	ASSERT_EQ(lost.size(), 1u) << cube_log.str();
	EXPECT_LT(std::abs(lost[0]), 1e-8) << cube_log.str();

	//a label names the bond whichever atom comes first
	const NboOrbital& o = *std::find_if(r.orbitals.begin(), r.orbitals.end(), [&](const NboOrbital& x) { return x.index == c; });
	const std::string first = o.hybrids[0].element + std::to_string(o.hybrids[0].center), second = o.hybrids[1].element + std::to_string(o.hybrids[1].center);
	for (const std::string& label : { "BD:" + first + "-" + second, "BD:" + second + "-" + first }) {
		nbo_cube_wfn(wavy, r, space, label + ",lewis", false, picked, cube_log);
		ASSERT_EQ(picked.size(), static_cast<size_t>(space.lewis[0].n_lewis) + 1) << label;
		EXPECT_EQ(picked[0].first, c) << label;
	}
}

//Allyl, `occ scf` B3LYP(VWN5)/def2-SVP at the geometry of tests/nbo_reference_v2/data/allyl made exactly C2v:
//the doublet, the cation, and the cation with C1-C2 0.006 A shorter than C1-C3 (allyl_cation_d), beyond the 0.01 A
//distance tolerance that pairs C2 with C3.  The parent's mirror image is one bond shift away: as a half-arrow
//intermediate it is walked through and lost, and with -nrt_no_mirror the mirror bonds come out 1.446 and 1.462.
TEST(NboNativeTests, TheAllylCationsMirrorStructuresWeighAlike)
{
	const auto p = allyl_fixture("allyl_cation");
	if (p.empty())
		GTEST_SKIP() << "tests/allyl_occ/allyl_cation.owf.fchk not found";
	const NboResults r = allyl_nrt(p);
	const NboBondOrder *a = bond_order(r, "", 1, 2), *b = bond_order(r, "", 1, 3);
	ASSERT_TRUE(a && b);
	EXPECT_NEAR(a->total, b->total, 1e-6);
	ASSERT_GE(r.nrt.weights.size(), 2u);
	EXPECT_NEAR(r.nrt.weights[0].weight_percent, r.nrt.weights[1].weight_percent, 1e-4);
	EXPECT_GT(r.nrt.weights[1].weight_percent, 30.0) << "the parent's mirror image is missing";
}

//In the spin without the radical the mirror is one bond shift away as well; NBO 7 weighs the two 42.76 % each
TEST(NboNativeTests, TheAllylRadicalIsSymmetricInEachSpin)
{
	const auto p = allyl_fixture("allyl");
	if (p.empty())
		GTEST_SKIP() << "tests/allyl_occ/allyl.owf.fchk not found";
	const NboResults r = allyl_nrt(p);
	ASSERT_TRUE(r.open_shell);
	for (const std::string spin : { "alpha", "beta" }) {
		const NboBondOrder *a = bond_order(r, spin, 1, 2), *b = bond_order(r, spin, 1, 3);
		ASSERT_TRUE(a && b) << spin;
		EXPECT_NEAR(a->total, b->total, 1e-6) << spin;
	}
	EXPECT_NEAR(r.npa[1].charge, r.npa[2].charge, 1e-6);
}

//The bisections of the bond order ranges run in parallel, one bond each: the number of threads may not show in them
TEST(NboNativeTests, BondOrderRangesDoNotDependOnTheThreads)
{
	const auto p = allyl_fixture("allyl");
	if (p.empty())
		GTEST_SKIP() << "tests/allyl_occ/allyl.owf.fchk not found";
	NboResults r[2];
	for (int i = 0; i < 2; i++) {
		WFN w(p);
		NboOptions opt;
		opt.nrt = true;
		opt.threads = i ? 4 : 1;
		std::ostringstream log;
		r[i] = native_nbo(w, opt, log);
	}
	ASSERT_EQ(r[0].nrt.bond_orders.size(), r[1].nrt.bond_orders.size());
	for (size_t i = 0; i < r[0].nrt.bond_orders.size(); i++) {
		const NboBondOrder &a = r[0].nrt.bond_orders[i], &b = r[1].nrt.bond_orders[i];
		EXPECT_NEAR(a.range_lo, b.range_lo, 1e-8) << a.atom1 << "-" << a.atom2;
		EXPECT_NEAR(a.range_hi, b.range_hi, 1e-8) << a.atom1 << "-" << a.atom2;
		if (a.diagonal) continue;
		EXPECT_LE(a.range_lo, a.total + 1e-6) << a.atom1 << "-" << a.atom2;
		EXPECT_GE(a.range_hi, a.total - 1e-6) << a.atom1 << "-" << a.atom2;
	}
}

//Nearly degenerate: no symmetry map pairs the two ends, so only the walk can supply the mirror and its neighbourhood.
//The result has to follow the symmetric one within the latter's 0.1 % D(w) range and lean the right way: the shorter
//bond carries the larger order and the NBO search's pi bond, and the positive charge leans to the far end, C3
TEST(NboNativeTests, ASlightlyDistortedAllylCationStaysNearTheSymmetricOne)
{
	const auto ps = allyl_fixture("allyl_cation"), pd = allyl_fixture("allyl_cation_d");
	if (ps.empty() || pd.empty())
		GTEST_SKIP() << "tests/allyl_occ/allyl_cation(_d).owf.fchk not found";
	const NboResults s = allyl_nrt(ps), d = allyl_nrt(pd);
	const NboBondOrder *s12 = bond_order(s, "", 1, 2), *d12 = bond_order(d, "", 1, 2), *d13 = bond_order(d, "", 1, 3);
	ASSERT_TRUE(s12 && d12 && d13);
	int pi = 0;
	for (const NboOrbital& o : d.orbitals)
		if (o.type == "BD" && o.centers == std::vector<int>{ 1, 2 }) pi++;
	EXPECT_EQ(pi, 2) << "the NBO search put the double bond on the longer C1-C3";
	EXPECT_GT(d12->total, d13->total);
	EXPECT_LT(d12->total - d13->total, 0.05);
	EXPECT_GT(d.npa[2].charge, d.npa[1].charge);
	EXPECT_NEAR(0.5 * (d12->total + d13->total), s12->total, 5e-3);
	EXPECT_NEAR(d.nrt.d_w, s.nrt.d_w, 5e-3 * s.nrt.d_w);
	for (const NboBondOrder* o : { d12, d13 }) {
		EXPECT_GE(o->total, s12->range_lo) << o->atom1 << "-" << o->atom2;
		EXPECT_LE(o->total, s12->range_hi) << o->atom1 << "-" << o->atom2;
	}
}

//HI from `occ scf` B3LYP(VWN5)/def2-TZVP: the fchk's "Nuclear charges" give iodine 25, Z minus its 28-electron ECP
//core. The atom keeps Z = 53 with the core as its ECP count, so NBO sees iodine and its 18 remaining core electrons.
TEST(NboNativeTests, AnEcpFchkKeepsTheElementAndItsCore)
{
	const auto p = nos_test_repo_root() / "tests" / "hi_occ" / "hi.owf.fchk";
	if (!std::filesystem::exists(p))
		GTEST_SKIP() << "tests/hi_occ/hi.owf.fchk not found";
	WFN wavy(p);
	EXPECT_EQ(wavy.get_atom_charge(0), 53);
	EXPECT_TRUE(wavy.get_has_ECPs());
	EXPECT_EQ(wavy.get_atom_ECP_electrons(0), 28);
	EXPECT_NEAR(wavy.count_nr_electrons(), 26.0, 1e-6);
	NboOptions options;
	std::ostringstream log;
	const NboResults r = native_nbo(wavy, options, log);
	ASSERT_EQ(r.npa.size(), 2u);
	EXPECT_EQ(r.npa[0].element, "I");
	EXPECT_NEAR(r.npa[0].core, 18.0, 1e-3);
	EXPECT_NEAR(r.npa[0].charge + r.npa[1].charge, 0.0, 1e-4);
	EXPECT_LT(std::abs(r.npa[0].charge), 0.5);
}

//A cartesian fchk declares more functions than the 2l+1 per shell Int_Params builds, and no
//normalisation constant maps one onto the other, so the reader names both counts; a spherical fchk
//stays silent, since a warning on every fchk is read by nobody.
TEST(NboNativeTests, ACartesianFchkNamesTheTwoCountsAndASphericalOneStaysQuiet)
{
	const auto cartesian = nos_test_repo_root() / "tests" / "NiP3_fchk" / "good.fchk";
	const auto spherical = fchk_fixture();
	if (!std::filesystem::exists(cartesian) || spherical.empty())
		GTEST_SKIP() << "tests/NiP3_fchk/good.fchk or tests/alanine_occ/alanine.owf.fchk not found";

	std::ostringstream loud;
	WFN cart;
	ASSERT_TRUE(cart.read_fchk(cartesian, loud, false));
	const std::string said = loud.str();
	EXPECT_NE(said.find("964 basis functions"), std::string::npos) << said;
	EXPECT_NE(said.find("857 spherical functions"), std::string::npos) << said;
	EXPECT_NE(said.find("cartesian"), std::string::npos) << said;

	std::ostringstream quiet;
	WFN sph;
	ASSERT_TRUE(sph.read_fchk(spherical, quiet, false));
	EXPECT_EQ(quiet.str().find("WARNING"), std::string::npos)
		<< "a spherical fchk needs no warning, and got: " << quiet.str();
}

namespace {

	std::filesystem::path write_text(const std::string& name, const std::string& text)
	{
		const auto p = std::filesystem::temp_directory_path() / name;
		std::ofstream(p) << text;
		return p;
	}

	//the Lewis set of a native result as -nrt_parent JSON, bare 1-based indices
	std::string lewis_json(const NboResults& r)
	{
		std::map<int, int> lp;
		std::map<std::pair<int, int>, int> bd;
		for (const NboOrbital& o : r.orbitals)
			if (o.type == "LP") lp[o.centers[0]]++;
			else if (o.type == "BD") bd[{ std::min(o.centers[0], o.centers[1]), std::max(o.centers[0], o.centers[1]) }]++;
		std::string s = "{\"format\": \"NoSpherA2 Lewis structure\", \"version\": 1, \"lone_pairs\": {";
		for (const auto& [a, n] : lp) s += (s.back() == '{' ? "\"" : ", \"") + std::to_string(a) + "\": " + std::to_string(n);
		s += "}, \"bonds\": [";
		for (const auto& [ab, n] : bd)
			s += (s.back() == '[' ? "[" : ", [") + std::to_string(ab.first) + ", " + std::to_string(ab.second) + ", " +
				 std::to_string(n) + "]";
		return s + "]}";
	}

	//O1 H2 H3 with one O core NAO: water's 5 pairs are 1 core + 2 lone pairs + 2 bonds
	NAOResult water_naos()
	{
		NAOResult nao;
		const int Z[3] = { 8, 1, 1 };
		for (int a = 0; a < 3; a++) {
			NAOAtom at;
			at.index = a;
			at.Z = Z[a];
			nao.atoms.push_back(at);
			NAO o;
			o.atom = a;
			o.type = a == 0 ? NAOClass::Core : NAOClass::Valence;
			nao.orbitals.push_back(o);
		}
		return nao;
	}

}  // namespace

//$CHOOSE with the search's own structure must change nothing: the constrained ladder looks only at the
//blocks the structure names, and the free ladder's choice was one of them at every step.
TEST(NboNativeTests, NrtParentFedTheSearchsOwnStructureReproducesTheWeights)
{
	const auto p = ethane_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/TFVC/ethane.gbw not found";
	WFN wavy(p);
	NboOptions free;
	free.nrt = true;
	std::ostringstream log0;
	const NboResults own = native_nbo(wavy, free, log0);
	ASSERT_TRUE(own.nrt.present);

	NboOptions chosen = free;
	chosen.nrt_parent = write_text("nos_nrt_parent_own.json", lewis_json(own));
	std::ostringstream log1;
	const NboResults again = native_nbo(wavy, chosen, log1);
	EXPECT_NE(log1.str().find("NRT parent from"), std::string::npos) << log1.str();
	EXPECT_NE(log1.str().find("the same structure"), std::string::npos) << log1.str();
	ASSERT_EQ(again.nrt.weights.size(), own.nrt.weights.size());
	for (size_t i = 0; i < own.nrt.weights.size(); i++)
		EXPECT_NEAR(again.nrt.weights[i].weight_fraction, own.nrt.weights[i].weight_fraction, 1.0e-10) << i;
	ASSERT_EQ(again.nrt.bond_orders.size(), own.nrt.bond_orders.size());
	for (size_t i = 0; i < own.nrt.bond_orders.size(); i++)
		EXPECT_NEAR(again.nrt.bond_orders[i].total, own.nrt.bond_orders[i].total, 1.0e-10) << i;
	std::filesystem::remove(chosen.nrt_parent);
}

//Ethane's hyperconjugative structure H(a)+ C=C H(b)-: the Lewis set must carry it and the log name the change.
TEST(NboNativeTests, NrtParentPlacesADifferentStructureAndTheLogSaysWhatChanged)
{
	const auto p = ethane_fixture();
	if (p.empty())
		GTEST_SKIP() << "tests/TFVC/ethane.gbw not found";
	WFN wavy(p);
	NboOptions free;
	free.nrt = true;
	std::ostringstream log0;
	const NboResults own = native_nbo(wavy, free, log0);
	int c1 = 0, c2 = 0, ha = 0, hb = 0;
	for (const NboOrbital& o : own.orbitals)
		if (o.type == "BD" && o.hybrids[0].element == "C" && o.hybrids[1].element == "C") {
			c1 = o.centers[0];
			c2 = o.centers[1];
		}
	ASSERT_GT(c1, 0);
	std::string bonds = "[\"C" + std::to_string(c1) + "\", \"C" + std::to_string(c2) + "\", 2]";
	for (const NboOrbital& o : own.orbitals) {
		if (o.type != "BD" || o.hybrids[0].element == o.hybrids[1].element) continue;
		const int c = o.hybrids[0].element == "C" ? o.centers[0] : o.centers[1];
		const int h = o.centers[0] + o.centers[1] - c;
		if (c == c1 && !ha) { ha = h; continue; }
		if (c == c2 && !hb) { hb = h; continue; }
		bonds += ", [\"C" + std::to_string(c) + "\", \"H" + std::to_string(h) + "\", 1]";
	}
	ASSERT_GT(ha * hb, 0);
	NboOptions chosen = free;
	chosen.nrt_parent = write_text("nos_nrt_parent_hyper.json",
		"{\"atoms\": 8, \"lone_pairs\": {\"H" + std::to_string(hb) + "\": 1}, \"bonds\": [" + bonds + "]}");
	std::ostringstream log1;
	const NboResults r = native_nbo(wavy, chosen, log1);
	int cc = 0, lp_hb = 0, bd_ha = 0;
	for (const NboOrbital& o : r.orbitals) {
		if (o.type == "BD" && o.centers == std::vector<int>{ std::min(c1, c2), std::max(c1, c2) }) cc++;
		if (o.type == "LP" && o.centers[0] == hb) lp_hb++;
		if (o.type == "BD" && (o.centers[0] == ha || o.centers[1] == ha)) bd_ha++;
	}
	EXPECT_EQ(cc, 2);
	EXPECT_EQ(lp_hb, 1);
	EXPECT_EQ(bd_ha, 0);
	EXPECT_TRUE(r.nrt.present);
	const std::string said = log1.str();
	EXPECT_NE(said.find("NRT parent from " + chosen.nrt_parent.string()), std::string::npos) << said;
	EXPECT_NE(said.find("4 entries differ"), std::string::npos) << said;
	std::filesystem::remove(chosen.nrt_parent);
}

TEST(NboNativeTests, NrtParentFilesAreReadOrRefusedWithTheOffendingEntry)
{
	const NAOResult nao = water_naos();
	const std::string head = "{\"format\": \"NoSpherA2 Lewis structure\", \"version\": 1, \"wavefunction\": \"water.gbw\", "
							 "\"atoms\": 3, \"lone_pairs\": {\"O1\": 2}, \"bonds\": ";
	const auto read = [&](const std::string& text, ivec2& topo, std::string* warned = nullptr, std::vector<ivec>* multi = nullptr) {
		const auto f = write_text("nos_nrt_parent_case.json", text);
		std::ostringstream log;
		const std::string why = read_lewis_structure(f, nao, 5, "water.gbw", topo, log, multi);
		if (warned) *warned = log.str();
		std::filesystem::remove(f);
		return why;
	};
	ivec2 topo;
	ASSERT_EQ(read(head + "[[\"O1\", \"H2\", 1], [3, \"o1\", 1]]}", topo), "");
	EXPECT_EQ(topo, (ivec2{ { 2, 1, 1 }, { 1, 0, 0 }, { 1, 0, 0 } }));
	//a whole .native.nbo.json, and a structure written for another file is used with a warning
	std::string warned;
	ASSERT_EQ(read("{\"name\": \"w\", \"parent_lewis\": {\"wavefunction\": \"other.gbw\", \"lone_pairs\": {\"1\": 2}, "
				   "\"bonds\": [[\"O1\", \"H2\", 1], [\"O1\", \"H3\", 1]]}}", topo, &warned), "");
	EXPECT_NE(warned.find("other.gbw"), std::string::npos) << warned;
	//a caller that takes k-centre units gets them sorted, 0-based, and their pair counted
	std::vector<ivec> multi;
	ASSERT_EQ(read(head + "[[\"O1\", \"H2\", 1]], \"three_centre\": [[\"H3\", \"O1\", \"H2\"]]}", topo, nullptr, &multi), "");
	EXPECT_EQ(topo, (ivec2{ { 2, 1, 0 }, { 1, 0, 0 }, { 0, 0, 0 } }));
	EXPECT_EQ(multi, (std::vector<ivec>{ { 0, 1, 2 } }));
	const std::vector<std::pair<std::string, std::string>> bad = {
		{ head + "[[\"O1\", \"H2\", 1], [\"O1\", \"H4\", 1]]}", "atom \"H4\" is outside 1..3" },
		{ head + "[[\"O1\", \"H2\", 1], [\"O1\", \"C3\", 1]]}", "atom 3 is H, not C" },
		{ head + "[[\"O1\", \"H2\", 1], [\"H2\", \"O1\", 1]]}", "[\"H2\",\"O1\",1] is listed twice" },
		{ head + "[[\"O1\", \"H2\", 4], [\"O1\", \"H3\", 1]]}", "the order must be 1, 2 or 3" },
		{ head + "[[\"O1\", \"H2\", 1]]}", "1 bond pairs + 2 lone pairs + 1 core pairs hold 8 electrons, "
										   "the wavefunction has 10: 1 pair(s) too few" },
		{ head + "[[\"O1\", \"H2\", 1], [\"O1\", \"H3\", 1]], \"three_centre\": [[\"O1\", \"H2\", \"H3\"]]}", "three_centre" },
		{ "{\"alpha\": {}, \"beta\": {}}", "closed-shell" },
		{ "{\"atoms\": 4, \"bonds\": []}", "\"atoms\" is 4, the wavefunction has 3" },
		{ "{\"lonepairs\": {}}", "unknown key \"lonepairs\"" },
		{ "{\"bonds\": [[\"O1\", \"H2\", 1]", "not valid JSON" },
	};
	for (const auto& [text, expected] : bad) {
		const std::string why = read(text, topo);
		EXPECT_NE(why.find(expected), std::string::npos) << text << "\n  gave: " << why;
		EXPECT_EQ(why.find('\n'), std::string::npos) << "not one line: " << why;
	}
}

//B2H6 (tests/TFVC/b2h6.inp): two-centre bonds leave a bridge H as a 0.9 e lone pair, which NBO 7's 3CBOND search also
//does. -nbo_centres 3 takes both B-H-B bridges (NBO 7 $CHOOSE: same 28/28/44 % weights), and NRT built on that parent
//fits the density far better than any two-centre resonance set: D(w) 1.19 -> 0.39, parent 30 % -> 82 %.
TEST(NboNativeTests, DiboraneBridgesAreThreeCentreBondsAndNrtKeepsThem)
{
	const auto p = nos_test_repo_root() / "tests" / "TFVC" / "b2h6.gbw";
	if (!std::filesystem::exists(p))
		GTEST_SKIP() << "tests/TFVC/b2h6.gbw not found";
	WFN wavy(p);
	NboOptions two;
	two.nrt = true;
	NboOptions three = two;
	three.max_centres = 3;
	std::ostringstream log2, log3;
	const NboResults r2 = native_nbo(wavy, two, log2);
	const NboResults r3 = native_nbo(wavy, three, log3);
	int bridges = 0;
	for (const NboOrbital& o : r3.orbitals)
		if (o.type == "3C") {
			bridges++;
			EXPECT_EQ(o.hybrids[0].element + o.hybrids[1].element + o.hybrids[2].element, "BBH");
		}
	EXPECT_EQ(bridges, 2) << log3.str();
	ASSERT_TRUE(r2.nrt.present);
	ASSERT_TRUE(r3.nrt.present);
	ASSERT_EQ(r3.nrt.parent_topo.size(), 1u);
	EXPECT_EQ(r3.nrt.parent_topo[0].multi.size(), 2u);
	EXPECT_LT(r3.nrt.d_w, 0.5 * r2.nrt.d_w);
	ASSERT_EQ(r3.nrt.spin_d.size(), 1u);
	EXPECT_GT(r3.nrt.spin_d[0].parent_percent, 70.0);
	//a B-H-B unit books its fitted two-centre Lewis assignments (B-Hb <-> Hb-B <-> B-B, one pair in all), so the
	//bridge pair is counted in full: B-Hb 0.37 each, B-B 0.61 over both bridges; the Wiberg index counted 0.48
	//covalency and nothing for B-B's share
	const NboBondOrder* bh = bond_order(r3, "", 1, 3);
	ASSERT_NE(bh, nullptr);
	EXPECT_NEAR(bh->total, 0.37, 0.03);
	const NboBondOrder* bb = bond_order(r3, "", 1, 2);
	ASSERT_NE(bb, nullptr);
	EXPECT_NEAR(bb->total, 0.61, 0.03);
	//-nbo_centres 4: NRT grows units to 4C, but every 4C unit in diborane is two disjoint B-H bonds restated
	//(4C B1-B2-H6-H7 = B1-H6 + B2-H7) and must be refused; one slipping through bought D(w) 0.425 -> 0.325 on freedom
	NboOptions four = three;
	four.max_centres = 4;
	std::ostringstream log4;
	const NboResults r4 = native_nbo(wavy, four, log4);
	ASSERT_TRUE(r4.nrt.present) << log4.str();
	EXPECT_NEAR(r4.nrt.d_w, r3.nrt.d_w, 1e-4) << log4.str();
}

//Ni(CO)4, B3LYP/def2-TZVP (def2-SVP does not show the second trap): NBO 7 puts one dative Ni-C bond
//and d10 lone pairs on Ni. The search used to accept a Ni d pair plus a C lone pair as Ni-C bonds
//(four electrons, two centres), and NRT then built the
//parent with a bond slot that took a d pair before the lone pairs were placed, so the parent it fitted
//was not the structure NBO found and dropped out of the weights.
TEST(NboNativeTests, NickelTetracarbonylKeepsOneDativeBondAndItsParent)
{
	const auto p = nos_test_repo_root() / "tests" / "NiCO4_gbw" / "ni_co_4.gbw";
	if (!std::filesystem::exists(p))
		GTEST_SKIP() << "tests/NiCO4_gbw/ni_co_4.gbw not found";
	WFN wavy(p);
	const double electrons = wavy.count_nr_electrons();
	NboOptions options;
	options.nrt = true;
	options.nrt_rotate = true;
	options.tm_pairs = 0;  //NBO 7's footing; the default 9 is the next test
	std::ostringstream log;
	const NboResults r = native_nbo(wavy, options, log);
	int ni_c = 0;
	double lewis = 0.0;
	for (const NboOrbital &o : r.orbitals) {
		if (o.type == "CR" || o.type == "LP" || o.type == "BD") lewis += o.occupancy;
		if (o.type == "BD" && o.centers.size() == 2) {
			const std::string a = r.npa[o.centers[0] - 1].element, b = r.npa[o.centers[1] - 1].element;
			if ((a == "Ni" && b == "C") || (a == "C" && b == "Ni")) ni_c++;
		}
	}
	EXPECT_EQ(ni_c, 1) << log.str();
	ASSERT_TRUE(r.nrt.present);
	//D(0) is the parent's residual: n_NAO D(0)^2 = rho_NL(parent) + 0.001 in NBO's units for an idempotent density
	ASSERT_EQ(r.nrt.spin_d.size(), 1u);
	const double d0 = r.nrt.spin_d[0].d_0;
	EXPECT_NEAR(static_cast<double>(r.nao.size()) * d0 * d0 - 0.001, electrons - lewis, 1.0e-3) << "NRT built a different parent than NBO found";
	//Td: one Ni-C and one C-O bond order however the walk's budget cut the candidates
	std::map<std::string, std::pair<double, double>> range;
	for (const NboBondOrder &b : r.nrt.bond_orders) {
		if (b.diagonal || b.total < 0.1) continue;
		std::string a = r.npa[b.atom1 - 1].element, c = r.npa[b.atom2 - 1].element;
		if (a > c) std::swap(a, c);
		auto it = range.emplace(a + "-" + c, std::make_pair(b.total, b.total)).first;
		it->second = { std::min(it->second.first, b.total), std::max(it->second.second, b.total) };
	}
	for (const auto &x : range)
		EXPECT_NEAR(x.second.first, x.second.second, 1e-6) << x.first;
	//every isometry holds in the NAO basis with ORCA's f phases, and images start from their source's orbitals rotated
	const auto noted = [&](const std::string &s) {
		return std::any_of(r.nrt.notes.begin(), r.nrt.notes.end(), [&](const std::string &n) { return n.find(s) != std::string::npos; });
	};
	EXPECT_FALSE(noted("miss the NAO density"));
	EXPECT_TRUE(noted("symmetry image's orbitals, rotated"));
	//Ni-C is barely determined: weights within 0.1 % of the optimal D(w) move it by more than 0.1 either way
	for (const NboBondOrder &b : r.nrt.bond_orders) {
		if (b.diagonal || b.total < 0.1) continue;
		EXPECT_LE(b.range_lo, b.total + 1e-9);
		EXPECT_GE(b.range_hi, b.total - 1e-9);
		if (r.npa[b.atom1 - 1].element == "Ni") EXPECT_GT(b.range_hi - b.range_lo, 0.2);
	}
}

//The default 18-electron cap: d10 stays five lone pairs (no Ni-C "bond" that is a d pair, 97 % Ni, as the staged
//relax once booked without -nbo_tm_pairs), four equal dative Ni-C, and NRT Ni-C > 1 with back-donation
TEST(NboNativeTests, NickelTetracarbonylDefaultCapShowsBackDonation)
{
	const auto p = nos_test_repo_root() / "tests" / "NiCO4_gbw" / "ni_co_4.gbw";
	if (!std::filesystem::exists(p))
		GTEST_SKIP() << "tests/NiCO4_gbw/ni_co_4.gbw not found";
	WFN wavy(p);
	NboOptions options;
	options.nrt = true;
	std::ostringstream log;
	const NboResults r = native_nbo(wavy, options, log);
	int ni_lp = 0, ni_c = 0;
	for (const NboOrbital &o : r.orbitals) {
		if (o.type == "LP" && r.npa[o.centers[0] - 1].element == "Ni") ni_lp++;
		if (o.type == "BD" && o.centers.size() == 2 && (r.npa[o.centers[0] - 1].element == "Ni" || r.npa[o.centers[1] - 1].element == "Ni")) ni_c++;
	}
	EXPECT_EQ(ni_lp, 5) << log.str();
	EXPECT_EQ(ni_c, 4) << log.str();
	ASSERT_TRUE(r.nrt.present);
	int n = 0;
	for (const NboBondOrder &b : r.nrt.bond_orders)
		if (!b.diagonal && r.npa[b.atom1 - 1].element == "Ni" && r.npa[b.atom2 - 1].element == "C") {
			EXPECT_GT(b.total, 1.0);
			n++;
		}
	EXPECT_EQ(n, 4);
}

//The Gram fill, the orbital sweeps and the weight fit split their work by column panels: one thread and four give the
//same bits, which is what keeps a speed-up from moving the resonance weights
TEST(NboNativeTests, NrtGivesTheSameBitsOnOneThreadAndOnFour)
{
	const auto p = nos_test_repo_root() / "tests" / "RGBI_groups" / "tef6_tzvp.gbw";
	if (!std::filesystem::exists(p))
		GTEST_SKIP() << "tests/RGBI_groups/tef6_tzvp.gbw not found";
	NboResults r[2];
	for (int t = 0; t < 2; t++) {
		WFN wavy(p);
		NboOptions options;
		options.nrt = true;
		options.threads = t == 0 ? 1 : 4;
		std::ostringstream log;
		r[t] = native_nbo(wavy, options, log);
	}
	ASSERT_TRUE(r[0].nrt.present);
	ASSERT_EQ(r[0].orbitals.size(), r[1].orbitals.size());
	for (size_t i = 0; i < r[0].orbitals.size(); i++)
		EXPECT_EQ(r[0].orbitals[i].occupancy, r[1].orbitals[i].occupancy) << i;
	ASSERT_EQ(r[0].nrt.weights.size(), r[1].nrt.weights.size());
	for (size_t i = 0; i < r[0].nrt.weights.size(); i++) {
		EXPECT_EQ(r[0].nrt.weights[i].structure, r[1].nrt.weights[i].structure) << i;
		EXPECT_EQ(r[0].nrt.weights[i].weight_percent, r[1].nrt.weights[i].weight_percent) << i;
	}
	ASSERT_EQ(r[0].nrt.bond_orders.size(), r[1].nrt.bond_orders.size());
	for (size_t i = 0; i < r[0].nrt.bond_orders.size(); i++)
		EXPECT_EQ(r[0].nrt.bond_orders[i].total, r[1].nrt.bond_orders[i].total) << i;
	//the numbers the build before the speed-ups printed that no orbital phase or choice among equivalent parents moves:
	//the NPA charge of Te and six equal Te-F bond orders inside their D(w) + 0.1 % range
	EXPECT_NEAR(r[0].npa[0].charge, 3.84845, 2e-5);
	int te_f = 0;
	double first = -1.0;
	for (const NboBondOrder &b : r[0].nrt.bond_orders)
		if (!b.diagonal && b.atom1 == 1) {
			if (first < 0.0) first = b.total;
			EXPECT_NEAR(b.total, first, 1e-6) << b.atom2;
			EXPECT_GT(b.total, 0.57);
			EXPECT_LT(b.total, 0.71);
			te_f++;
		}
	EXPECT_EQ(te_f, 6);
}
