//The SCF of NoSpherA2 on dusk: the basis NoSpherA2 hands it (its overlap against bite's), dusk's plain Hartree-Fock against
//the stored occ energies of dusk/tests/ref/occ_hf.json, a restart through the fchk NoSpherA2 writes, the second-order solver
//against DIIS, the settings file as dusk's options and a lambda scan through dusk_solver
#include "pch.h"
#include <gtest/gtest.h>

#include "core/xcw/dusk_scf.h"
#include "core/base/dense_la.h"
#include "core/xcw/eri_jk.h"
#include "core/wfn/wfn_dusk.h"
#include "core/wfn/basis_set.h"
#include <bite/drivers.hpp>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace
{
	struct molecule {
		ivec Z;
		std::vector<d3> pos; //angstrom
		int mult;
	};
	//the geometries of dusk/tests/ref/geom, which occ_hf.json's energies are of
	const molecule water = { { 8, 1, 1 }, { d3{ 0, 0, 0.11779 }, d3{ 0, 0.755453, -0.471161 }, d3{ 0, -0.755453, -0.471161 } }, 1 };
	const molecule methyl = { { 6, 1, 1, 1 }, { d3{ 0, 0, 0 }, d3{ 1.079, 0, 0 }, d3{ -0.5395, 0.934441, 0 }, d3{ -0.5395, -0.934441, 0 } }, 2 };

	dusk::Input input(const molecule& m, const std::string& basis_name) {
		std::vector<d3> pos = m.pos;
		for (int a = 0; a < (int)pos.size(); a++)
			for (int x = 0; x < 3; x++) pos[a][x] = constants::ang2bohr(pos[a][x]);
		dusk::Input in = dusk_input(m.Z, pos, 0, m.mult, *BasisSetLibrary::get_basis_set(basis_name));
		in.options.reference = m.mult == 1 ? dusk::Reference::Restricted : dusk::Reference::Unrestricted;
		in.options.convergence = dusk::Convergence::tight();
		in.options.integral_threshold = 1e-14;
		in.options.verbosity = 0;
		return in;
	}

	//dusk's options for a settings file read by loadXCWsettings, and what scf_options logged
	dusk::Options options_of(const std::string& text, std::string& log) {
		const auto p = std::filesystem::temp_directory_path() / ("nosphera2_dusk_settings_" + std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()) + ".txt");
		std::ofstream(p) << text;
		options opt;
		opt.xcw_settings_path = p;
		opt.do_XCW = true;
		std::stringstream out;
		std::streambuf* const old = std::cout.rdbuf(out.rdbuf());
		opt.loadXCWsettings();
		std::cout.rdbuf(old);
		std::filesystem::remove(p);
		std::ostringstream l;
		const dusk::Options o = scf_options(opt.xcw_settings, l);
		log = l.str();
		return o;
	}

	//The coupling of an XCW-like criterion c = (Tr(dm M) - t)^2 for a fixed symmetric M, dm = D / 2 as XCW_wrapper gets it,
	//counting the evaluations dusk let be incremental
	struct mock_coupling : SCF_coupling {
		dMatrix2 M;
		double t = 0, x = 0;
		int full = 0, incremental = 0, saves = 0, restores = 0;
		static double trace(const dMatrix2& A, const dMatrix2& B) {
			double s = 0;
			for (size_t i = 0; i < B.extent(0); i++)
				for (size_t j = 0; j < B.extent(1); j++) s += A(i, j) * B(i, j);
			return s;
		}
		void evaluate_cryst_crit(const dMatrix2& dm, const bool inc) override {
			(inc ? incremental : full)++;
			x = trace(dm, M) - t;
		}
		fit_quality cryst_crit() const override { return { x * x, x * x, 0, x * x, 0, 0, 0 }; }
		void perturbation_matrix(dMatrix2& P, const bool, const double, const bool) override { P = M; la::scale(P, x); }
		dMatrix2 perturbation_matrix_response(const dMatrix2& dD, const double lambda) override {
			dMatrix2 R = M;
			la::scale(R, lambda * trace(dD, M));
			return R;
		}
		void save_F_calc() override { saves++; }
		void restore_F_calc() override { restores++; }
	};
}

//The overlap dusk computes over the basis NoSpherA2 converted equals bite's over dusk_bite_basis, element by element, and
//every function up to f has unit norm
TEST(DuskBackendTests, OverlapMatchesBiteWithUnitNorm)
{
	const dusk::Input in = input(water, "def2-tzvp");
	const bite::Basis basis = dusk_bite_basis(in);
	ASSERT_EQ(basis.max_l(), 3);
	dMatrix2 S_bite(basis.nbf(), basis.nbf());
	bite::overlap(basis, S_bite.data());
	const dusk::SCF scf = dusk::make_scf(in);
	ASSERT_EQ(scf.basis().nbf(), basis.nbf());
	const cdMatrixRef2 S = dusk_view(scf.overlap());
	double d_max = 0.0, norm_max = 0.0;
	for (size_t i = 0; i < S.extent(0); i++) {
		norm_max = std::max(norm_max, std::abs(S(i, i) - 1.0));
		for (size_t j = 0; j < S.extent(1); j++) d_max = std::max(d_max, std::abs(S(i, j) - S_bite(i, j)));
	}
	EXPECT_LT(d_max, 1e-12);
	EXPECT_LT(norm_max, 1e-12);
	//and back: the storage change is its own inverse
	EXPECT_EQ(to_dusk(S_bite).a, std::vector<double>(S_bite.data(), S_bite.data() + S_bite.size()));
}

//occ_hf.json, water def2-TZVP RHF
TEST(DuskBackendTests, RestrictedHartreeFockMatchesTheStoredEnergy)
{
	const dusk::Result r = dusk::make_scf(input(water, "def2-tzvp")).run();
	ASSERT_TRUE(r.converged);
	EXPECT_NEAR(r.energy, -76.058966185624, 1e-7);
}

//occ_hf.json, methyl def2-SVP UHF
TEST(DuskBackendTests, UnrestrictedHartreeFockMatchesTheStoredEnergy)
{
	const dusk::Result r = dusk::make_scf(input(methyl, "def2-svp")).run();
	ASSERT_TRUE(r.converged);
	EXPECT_NEAR(r.energy, -39.532955446596, 1e-7);
}

//From converged orbitals, handed through the fchk write_pure_fchk writes and dusk_guess_from_fchk reads (XCW's load_wfn),
//there is nothing left to do
TEST(DuskBackendTests, WarmRestartThroughTheFchkStaysAtTheSolution)
{
	const dusk::Input in = input(water, "def2-svp");
	dusk::SCF scf = dusk::make_scf(in);
	const dusk::Result first = scf.run();
	ASSERT_TRUE(first.converged);
	ASSERT_EQ(first.wfn.nmo, first.wfn.nbf);
	const auto p = std::filesystem::temp_directory_path() / "nosphera2_dusk_warm_restart.fchk";
	write_pure_fchk(p, in, first.wfn, first.wfn.total_density(), first.energy);
	scf.set_guess(dusk_guess_from_fchk(p, scf.basis()));
	std::filesystem::remove(p);
	const dusk::Result warm = scf.run();
	ASSERT_TRUE(warm.converged);
	EXPECT_NEAR(warm.energy, first.energy, 1e-8);
	EXPECT_LE(warm.iterations, 3);
}

//The trust-region second-order solver from the first iteration ends where DIIS does: HF (exact Fock build of the density
//change), unrestricted (block-wise rotation), GGA (no exact exchange, the whole Hessian product through the XC response).
//A converged run that used it reports the lowest Hessian eigenvalue, so a run that quietly stayed with DIIS cannot pass
TEST(DuskBackendTests, SecondOrderSolverMatchesDiis)
{
	struct test_case { molecule m; std::string basis, method; double tol; };
	for (const test_case& c : { test_case{ water, "def2-svp", "hf", 1e-8 }, test_case{ methyl, "sto-3g", "hf", 1e-8 }, test_case{ water, "def2-svp", "pbe", 1e-7 } }) {
		dusk::Input in = input(c.m, c.basis);
		in.options.method = c.method;
		in.options.second_order = dusk::SecondOrder::Off;
		const dusk::Result diis = dusk::make_scf(in).run();
		in.options.second_order = dusk::SecondOrder::On;
		const dusk::Result trah = dusk::make_scf(in).run();
		ASSERT_TRUE(diis.converged && trah.converged) << c.basis << " " << c.method;
		EXPECT_FALSE(std::isnan(trah.lowest_hessian_eigenvalue)) << c.basis << " " << c.method;
		EXPECT_NEAR(trah.energy, diis.energy, c.tol) << c.basis << " " << c.method;
	}
}

//dusk's J/K hook driven by the host contraction of the packed integrals the device path uploads (the same layout and
//scaling as eri_gpu_JK): the restricted (one spin density) and unrestricted (two) SCF energies equal dusk's own
//builder's, the hook was called, and a J-only call (K null) gives the same J
TEST(DuskBackendTests, HostJkCallbackMatchesDusksBuilder)
{
	for (const molecule& m : { water, methyl }) {
		const dusk::Input in = input(m, "def2-svp");
		const dusk::Result own = dusk::make_scf(in).run();
		ASSERT_TRUE(own.converged);
		const bite::Basis ao = dusk_bite_basis(in);
		packed_eri E;
		E.screen(ao, in.options.integral_threshold);
		E.fill(ao, in.options.integral_threshold);
		ASSERT_EQ(E.n, static_cast<int>(ao.nbf()));
		ASSERT_GT(E.npairs(), 0);
		int calls = 0;
		dusk::SCF scf = dusk::make_scf(in);
		scf.set_jk_builder(jk_callback([&](const double* D, double* J, double* K) { calls++; E.jk(D, J, K); }, E.n));
		const dusk::Result hooked = scf.run();
		ASSERT_TRUE(hooked.converged);
		EXPECT_GT(calls, 0);
		EXPECT_NEAR(hooked.energy, own.energy, 1e-9) << m.mult;
		//J only: the callback hands the single build scratch for K
		const size_t n = ao.nbf();
		const dusk::Matrix D = to_dusk(half_density(hooked.wfn));
		dusk::Matrix J(n, n), J2(n, n), K(n, n);
		jk_callback([&](const double* d, double* j, double* k) { E.jk(d, j, k); }, E.n)(&D, 1, &J, &K);
		jk_callback([&](const double* d, double* j, double* k) { ASSERT_NE(k, nullptr); E.jk(d, j, k); }, E.n)(&D, 1, &J2, nullptr);
		EXPECT_TRUE(std::equal(J.data(), J.data() + n * n, J2.data()));
		double asym = 0;
		for (int i = 0; i < (int)n; i++)
			for (int j = 0; j < (int)n; j++) asym = std::max(asym, std::abs(K.data()[i * n + j] - K.data()[j * n + i]));
		EXPECT_LT(asym, 1e-12);
	}
}

//Which J/K builder the XCW SCF runs is logged: dusk's when the device is switched off and for density fitting, which
//dusk's hook refuses, whether or not this build has a device
TEST(DuskBackendTests, DeviceJkStaysWithDusksBuilderWhereItMust)
{
	mock_coupling c;
	const auto path = std::filesystem::temp_directory_path() / "nosphera2_dusk_device_jk_SCF.log";
	{
		XCW_log_writer writer(path.string());
		dusk::Input in = input(water, "def2-svp");
		const bite::Basis ao = dusk_bite_basis(in);
		dusk_solver off(in, writer, c);
		off.use_device_jk(ao, false, false);
		EXPECT_FALSE(off.device_jk());
		in.options.jk = dusk::JKMethod::RI;
		dusk_solver ri(in, writer, c);
		ri.use_device_jk(ao, true, false);
		EXPECT_FALSE(ri.device_jk());
	}
	std::ifstream f(path);
	const std::string log((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
	f.close();
	std::filesystem::remove(path);
	EXPECT_NE(log.find("XCW J/K builder: dusk (the device is switched off)"), std::string::npos);
	EXPECT_NE(log.find("XCW J/K builder: dusk (density fitting)"), std::string::npos);
}

//A settings file as NoSpherA2 reads it arrives in dusk's options: presets, the ladder switches and the stabilisers
TEST(DuskBackendTests, SettingsFileReachesDusk)
{
	std::string log;
	const dusk::Options o = options_of("basis_set def2-SVP params 1 uhf tight slow_conv stability_check nososcf DIIS_size 6 broken_symmetry 30 check_hessian", log);
	EXPECT_EQ(o.convergence.energy, 5e-7);
	EXPECT_EQ(o.convergence.commutator, 5e-6);
	EXPECT_EQ(o.convergence.gradient, 3e-5);
	EXPECT_EQ(o.convergence.density_rms, 1e-7);
	EXPECT_EQ(o.convergence.density_max, 1e-6);
	EXPECT_TRUE(o.convergence.gradient_norm && o.convergence.commutator_ao);
	EXPECT_EQ(o.reference, dusk::Reference::Unrestricted);
	EXPECT_TRUE(o.stability_check && o.check_hessian && o.confirm_convergence);
	EXPECT_FALSE(o.soscf);
	EXPECT_EQ(o.second_order, dusk::SecondOrder::Auto);
	EXPECT_EQ(o.second_order_start, o.soscf_start);
	EXPECT_EQ(o.diis_size, 6);
	EXPECT_EQ(o.broken_symmetry, 30.0);
	EXPECT_EQ(o.damping, 0.8);
	EXPECT_TRUE(o.damping_eases);
	EXPECT_EQ(o.damping_off, 1e-5);
	EXPECT_EQ(o.level_shift, 1.0);
	EXPECT_EQ(o.level_shift_off, 1e-5);
	EXPECT_EQ(o.rescues, 3);
	EXPECT_EQ(o.full_rebuild_drop, 10.0);
	const dusk::Options r = options_of("basis_set def2-SVP params 1 rohf nodiis notrah fast_conv", log);
	EXPECT_EQ(r.reference, dusk::Reference::RestrictedOpen);
	EXPECT_EQ(r.diis_size, 1);
	EXPECT_EQ(r.second_order, dusk::SecondOrder::Off);
	EXPECT_EQ(r.damping, 0.0);
	EXPECT_EQ(r.level_shift, 0.0);
	EXPECT_NE(log.find("EXPERIMENTAL"), std::string::npos);
}

//the size the table names is bite's, the way it names for the run follows memory_mb, and -no_date leaves it out
TEST(DuskBackendTests, IntegralCostTableNamesTheRouteOfTheRun)
{
	dusk::Input in = input(water, "def2-SVP");
	const std::shared_ptr<BasisSet> orbital = BasisSetLibrary::get_basis_set("def2-SVP");
	const bool keep = constants::hide_timings;
	const auto table = [&](const std::string& df = "") {
		std::ostringstream s;
		integral_cost_table(in, df, *orbital, true, s);
		return s.str();
	};
	constants::hide_timings = false;
	in.options.memory_mb = 100;
	const std::string stored = table();
	in.options.memory_mb = 0.01;
	in.options.spill = dusk::Spill::Never;
	const std::string direct = table();
	in.options.spill = dusk::Spill::Auto;
	const std::string scratch = table();
	in.options.eri_file = "water.dusk";
	const std::string file = table();
	in.options.memory_mb = 100;
	in.options.jk = dusk::JKMethod::RI;
	in.aux_basis = dusk_basis(*BasisSetLibrary::get_basis_set("def2-universal-jkfit"), in.atomic_numbers);
	const std::string fitted = table("def2-universal-jkfit");
	constants::hide_timings = true;
	const std::string hidden = table();
	constants::hide_timings = keep;
	EXPECT_NE(stored.find("integrals of 24 basis functions"), std::string::npos) << stored;
	EXPECT_NE(stored.find("This run: in memory."), std::string::npos) << stored;
	EXPECT_NE(direct.find("This run: recomputed."), std::string::npos) << direct;
	EXPECT_NE(scratch.find("This run: in a scratch file"), std::string::npos) << scratch;
	EXPECT_NE(file.find("This run: in the file water.dusk"), std::string::npos) << file;
	EXPECT_NE(fitted.find("This run: fitted, in memory."), std::string::npos) << fitted;
	EXPECT_TRUE(hidden.empty()) << hidden;
}

//Ethylene on the inversion centre of its P-1 cell: the overlap is invariant, a singlet whose spins sit on opposite halves is
//kept by the inversion with alpha and beta swapped and lost without, and orbitals held to it end at the free solution
TEST(DuskBackendTests, ClusterSymmetryKeepsOrSwapsTheSpins)
{
	const std::filesystem::path dir = nos_test_repo_root() / "tests" / "xcw_chemspace" / "cases" / "031_centro_00";
	std::ostringstream quiet;
	const cell c(dir / "model.cif", quiet, false, true);
	molecule ethylene{ {}, {}, 1 };
	std::ifstream f(dir / "grown.xyz");
	int n = 0;
	std::string line, element;
	f >> n;
	d3 p;
	while (f >> element >> p[0] >> p[1] >> p[2]) ethylene.Z.push_back(element == "C" ? 6 : 1), ethylene.pos.push_back(p);
	ASSERT_EQ(static_cast<int>(ethylene.Z.size()), n);
	dusk::Input in = input(ethylene, "def2-SVP");
	const bite::Basis ao = dusk_bite_basis(in);
	cluster_symmetry cluster(c, in, ao);
	ASSERT_EQ(cluster.order(), 2);
	const int nbf = static_cast<int>(ao.nbf());
	dMatrix2 S(nbf, nbf);
	const std::vector<double> overlap = bite::overlap(ao);
	std::copy(overlap.begin(), overlap.end(), S.data());
	EXPECT_LT(cluster.average(S), 1e-6);
	//u odd under the inversion: what one spin has more of on one half
	dMatrix2 u(nbf, nbf);
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j < nbf; j++) u(i, j) = 0.1 * std::sin(1.0 + i + j) * S(i, j);
	dMatrix2 even = u;
	cluster.average(even);
	std::vector<dusk::Matrix> F{ to_dusk(S), to_dusk(S) };
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j < nbf; j++) F[0](i, j) += u(i, j) - even(i, j), F[1](i, j) -= u(i, j) - even(i, j);
	std::vector<dusk::Matrix> kept = F, swapped = F;
	EXPECT_GT(cluster.project(kept), 1e-3);
	cluster.may_swap = true;
	EXPECT_LT(cluster.project(swapped), 1e-6);
	EXPECT_EQ(cluster.swap, (ivec{ 0, 1 }));
	//the SCF held to the inversion ends where the free one does
	const double free = dusk::make_scf(in).run().energy;
	dusk::SCF scf = dusk::make_scf(in);
	scf.set_fock_projector([&](std::vector<dusk::Matrix>& M) { cluster.project(M); });
	EXPECT_NEAR(scf.run().energy, free, 1e-7);
}

//A lambda scan through dusk_solver: the criterion evaluated incrementally in DIIS iterations and in full in second-order
//steps and the confirmation; the criterion falls as lambda grows
TEST(DuskBackendTests, LambdaScanThroughTheXcwTerm)
{
	mock_coupling c;
	dusk::Input in = input(water, "def2-svp");
	{
		const bite::Basis basis = dusk_bite_basis(in);
		c.M = dMatrix2(basis.nbf(), basis.nbf());
		bite::kinetic(basis, c.M.data());
	}
	options::SCF_settings s;
	std::ostringstream log;
	in.options = scf_options(s, log);
	const auto path = std::filesystem::temp_directory_path() / "nosphera2_dusk_scan_SCF.log";
	double last = 0;
	{
		XCW_log_writer writer(path.string());
		dusk_solver solver(std::move(in), writer, c);
		dusk::Wavefunction wfn;
		ASSERT_TRUE(solver.run(0.0, wfn, false));
		EXPECT_GT(c.incremental, 0);
		c.t = c.x + c.t - 0.05;
		last = 1e300;
		for (const double lambda : { 0.5, 1.0, 2.0 }) {
			ASSERT_TRUE(solver.run(lambda, wfn, true)) << "lambda " << lambda;
			EXPECT_LE(c.x * c.x, last + 1e-12);
			last = c.x * c.x;
		}
	}
	EXPECT_GT(c.full, 0);
	EXPECT_LE(c.restores, c.saves);
	EXPECT_LT(last, 0.05 * 0.05);
	std::filesystem::remove(path);
}
