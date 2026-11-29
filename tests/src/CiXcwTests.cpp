//CI_XCW_solver (Src/core/xcw/CI_XCW_solver.cpp): the CI weights of a fixed-orbital CAS(2,2) fitted to structure factors.
//The coupling here is XCW_wrapper's (calc_F_calc, eval_scale, calc_criteria, perturbation) over one structure_factors.
//The F^2 are made on the same grid from a known CI density (an inverse crime: the test checks the solver, not the model).
#include "pch.h"
#include <gtest/gtest.h>

#include "core/base/convenience.h"
#include "core/xcw/CI_XCW_solver.h"
#include "core/xcw/xcw_population.h"
#include <occ/qm/cc/tddft.h>
#include <random>
#include <chrono>
#include "core/xcw/structure_factors.h"
#include "core/xcw/SCF_solver.h"
#include "core/wfn/basis_set.h"
#include "core/base/tuning.h"
#include <occ/qm/hf.h>
#include <occ/qm/scf.h>
#include <spdlog/spdlog.h>
#undef I

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace
{
	std::string test_name()
	{
		return testing::UnitTest::GetInstance()->current_test_info()->name();
	}

	struct cout_capture {
		std::stringstream buf;
		std::streambuf* old;
		cout_capture() : old(std::cout.rdbuf(buf.rdbuf())) {}
		~cout_capture() { std::cout.rdbuf(old); }
	};

	struct cwd_guard {
		std::filesystem::path old;
		explicit cwd_guard(const std::filesystem::path& dir) : old(std::filesystem::current_path()) { std::filesystem::current_path(dir); }
		~cwd_guard() { std::filesystem::current_path(old); }
	};

	//XCW_wrapper's SCF_coupling over one structure_factors
	struct sf_coupling : SCF_coupling {
		structure_factors& sf;
		explicit sf_coupling(structure_factors& s) : sf(s) {}
		void evaluate_cryst_crit(const dMatrix2& dm_eff, const bool) override
		{
			sf.calc_F_calc(dm_eff);
			sf.eval_scale();
			sf.calc_criteria();
		}
		fit_quality cryst_crit() const override
		{
			return { sf.criterion(false), sf.quality_criteria.GooF2, sf.quality_criteria.R1, sf.criterion(true), sf.quality_criteria.R1_all, sf.quality_criteria.wR2, sf.quality_criteria.wR2_all };
		}
		void perturbation_matrix(occ::Mat& perturb, const bool unrestricted, const double, const bool) override
		{
			std::stringstream log;
			sf.perturbation(perturb, unrestricted, log, 0.0);
		}
		occ::Mat perturbation_matrix_response(const dMatrix2& dD_eff, const double lambda) override { return sf.perturbation_response(dD_eff, lambda); }
		void save_F_calc() override { sf.save_F_calc(); }
		void restore_F_calc() override { sf.restore_F_calc(); }
		bool grid_on_device() const override { return false; }
		bool F_calc_of(const dMatrix2& dm_eff, cvec& F) override
		{
			sf.calc_F_calc(dm_eff);
			F = sf.scatter_data.F_calc;
			return true;
		}
		void evaluate_cryst_crit_from(const cvec& F) override
		{
			sf.scatter_data.F_calc = F;
			sf.eval_scale();
			sf.calc_criteria();
		}
	};

	struct atom_in { std::string label, symbol; double x, y, z; };

	//A molecule centred in a cubic P1 cell of edge a (Angstrom), its reflections to dmin; intensities I and sigmas
	//from F when given, else 100 and 1
	struct p1_box {
		std::filesystem::path dir;
		double a;
		std::vector<atom_in> atoms;
		p1_box(const std::string& tag, const double a_in, const std::vector<atom_in>& at) : a(a_in), atoms(at)
		{
			dir = std::filesystem::temp_directory_path() / ("nosphera2_ci_xcw_" + test_name() + "_" + tag);
			std::filesystem::remove_all(dir);
			std::filesystem::create_directories(dir);
			std::ofstream o(dir / "box.cif");
			o << "data_box\n_cell_length_a " << a << "\n_cell_length_b " << a << "\n_cell_length_c " << a
				<< "\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_cell_volume " << a * a * a << "\n"
				<< "loop_\n_space_group_symop_operation_xyz\n'x, y, z'\n"
				<< "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n" << std::setprecision(12);
			for (int i = 0; i < static_cast<int>(atoms.size()); i++)
				o << atoms[i].label << " " << atoms[i].symbol << " " << 0.5 + atoms[i].x / a << " " << 0.5 + atoms[i].y / a << " " << 0.5 + atoms[i].z / a << "\n";
		}
		~p1_box() { std::filesystem::remove_all(dir); }
		void write_hkl(const double dmin, const std::vector<i3>& rows = {}, const vec& I = {}, const double rel_sigma = 0.01)
		{
			std::ofstream o(dir / "box.hkl");
			if (rows.empty()) {
				const int m = static_cast<int>(a / dmin) + 1;
				for (int h = -m; h <= m; h++)
					for (int k = -m; k <= m; k++)
						for (int l = -m; l <= m; l++)
							if ((h || k || l) && a / std::sqrt(double(h * h + k * k + l * l)) >= dmin)
								o << std::setw(4) << h << std::setw(4) << k << std::setw(4) << l << "  100.00    1.00\n";
				return;
			}
			//the reader splits I and sigma two digits after the first point
			o << std::fixed << std::setprecision(2);
			for (int r = 0; r < static_cast<int>(rows.size()); r++)
				o << std::setw(4) << rows[r][0] << std::setw(4) << rows[r][1] << std::setw(4) << rows[r][2] << " " << 1e4 * I[r] << " " << 1e4 * rel_sigma * I[r] + 0.01 << "\n";
		}
		options opts() const
		{
			std::ofstream(dir / "settings.txt") << "normal normal_conv params 1 basis_set sto-3g max_iter 100 charge 0 mult 1 f2 rhf start 0 step_size 0.01 end 0";
			options opt;
			opt.xcw_settings_path = dir / "settings.txt";
			opt.cif = dir / "box.cif";
			opt.hkl = dir / "box.hkl";
			opt.do_XCW = true;
			opt.use_gpu = false;
			opt.cpu_itensor_fp32 = false;
			opt.accuracy = 3;
			opt.no_date = true;
			opt.groups[0].push_back(0);
			return opt;
		}
	};

	//structure_factors on the box with its grid set up, and the occ basis in the order XCW uses
	struct sf_setup {
		options opt;
		std::unique_ptr<structure_factors> sf;
		occ::qm::AOBasis basis;
		explicit sf_setup(const p1_box& box) : opt(box.opts())
		{
			cwd_guard cwd(box.dir);
			cout_capture capture;
			opt.loadXCWsettings();
			sf = std::make_unique<structure_factors>(opt);
			const occ::core::Molecule mol = SCF_solver::setup_SCF_mol(sf->asym_atoms, 0, 1);
			basis = sf->orbital_basis->to_AOBasis(mol.atoms());
			sf->set_DW();
			sf->set_phases();
			sf->set_anom();
			sf->setup_grid(basis);
		}
	};

	occ::qm::Wavefunction rhf(const occ::qm::AOBasis& basis)
	{
		spdlog::set_level(spdlog::level::err);
		occ::qm::HartreeFock hf(basis);
		occ::qm::SCF<occ::qm::HartreeFock> scf(hf, occ::qm::SpinorbitalKind::Restricted);
		scf.convergence_settings.energy_threshold = 1e-11;
		scf.convergence_settings.commutator_threshold = 1e-8;
		scf.compute_scf_energy();
		return scf.wavefunction();
	}

	double criterion_of(structure_factors& sf, const dMatrix2& dm)
	{
		sf.calc_F_calc(dm);
		sf.eval_scale();
		sf.calc_criteria();
		return sf.criterion(false);
	}

	dMatrix2 to_dm(const occ::Mat& D)
	{
		dMatrix2 dm(D.rows(), D.cols());
		for (int i = 0; i < D.rows(); i++)
			for (int j = 0; j < D.cols(); j++) dm(i, j) = D(i, j);
		return dm;
	}

	std::vector<atom_in> h2(const double R) { return { { "H1", "H", 0, 0, -0.5 * R }, { "H2", "H", 0, 0, 0.5 * R } }; }

	//C=C along z, the second CH2 turned by twist degrees about it
	std::vector<atom_in> ethylene(const double twist)
	{
		const double cc = 1.339, ch = 1.086, hch = 117.6 * constants::PI / 180.0, t = twist * constants::PI / 180.0;
		const double hz = ch * std::cos(0.5 * hch), hy = ch * std::sin(0.5 * hch);
		return { { "C1", "C", 0, 0, -0.5 * cc }, { "C2", "C", 0, 0, 0.5 * cc },
			{ "H1", "H", 0, hy, -0.5 * cc - hz }, { "H2", "H", 0, -hy, -0.5 * cc - hz },
			{ "H3", "H", -hy * std::sin(t), hy * std::cos(t), 0.5 * cc + hz }, { "H4", "H", hy * std::sin(t), -hy * std::cos(t), 0.5 * cc + hz } };
	}
}

//The coupling's density is occ's restricted mo.D, half the total: the SCF-shaped call (mo.D) and the CI-shaped ones
//(C_int C_int^T + 1/2 C_act g C_act^T, occupied orbitals as internal or as an active pair with g = diag(2, 0)) give one
//F_calc and criterion, and the perturbation matrix is the criterion's derivative by the total density, so that
//d criterion / d g_tu = (C_act^T P C_act)_tu
TEST(CiXcwTests, RestrictedDensityNormalisationIsPinned)
{
	p1_box box("h2", 6.0, h2(1.4));
	box.write_hkl(0.9);
	sf_setup s(box);
	const occ::qm::Wavefunction w = rhf(s.basis);
	const int nbf = static_cast<int>(w.mo.C.rows());
	ASSERT_EQ(nbf, 2);
	const double c_scf = criterion_of(*s.sf, to_dm(w.mo.D));
	const cvec F_scf = s.sf->scatter_data.F_calc;
	dMatrix2 dm(nbf, nbf);
	occ::Mat g = occ::Mat::Zero(2, 2);
	g(0, 0) = 2.0;
	CI_XCW_solver::effective_dm(w.mo.C.leftCols(1), occ::Mat(nbf, 0), occ::Mat(0, 0), dm);
	const double c_int = criterion_of(*s.sf, dm);
	CI_XCW_solver::effective_dm(occ::Mat(nbf, 0), w.mo.C, g, dm);
	const double c_act = criterion_of(*s.sf, dm);
	double dF = 0.0;
	for (size_t r = 0; r < F_scf.size(); r++) dF = std::max(dF, std::abs(F_scf[r] - s.sf->scatter_data.F_calc[r]));
	EXPECT_GT(c_scf, 1.0);
	EXPECT_NEAR(c_int / c_scf, 1.0, 1e-12);
	EXPECT_NEAR(c_act / c_scf, 1.0, 1e-12);
	EXPECT_LT(dF, 1e-12);
	//central differences in g_00 and g_11 against C_act^T P C_act at g = diag(1.8, 0.2) (g_01 is zero by the inversion symmetry);
	//the criterion itself cannot see a factor 2 in the density, the scale takes it, but F_calc and P do
	g(0, 0) = 1.8;
	g(1, 1) = 0.2;
	CI_XCW_solver::effective_dm(occ::Mat(nbf, 0), w.mo.C, g, dm);
	criterion_of(*s.sf, dm);
	occ::Mat P;
	std::stringstream log;
	s.sf->perturbation(P, false, log, 0.0);
	const occ::Mat Pact = w.mo.C.transpose() * P * w.mo.C;
	const double hstep = 1e-4;
	auto crit_at = [&](const int t, const int u, const double d) {
		occ::Mat gg = g;
		gg(t, u) += d;
		if (t != u) gg(u, t) += d;
		CI_XCW_solver::effective_dm(occ::Mat(nbf, 0), w.mo.C, gg, dm);
		return criterion_of(*s.sf, dm);
	};
	const double d00 = (crit_at(0, 0, hstep) - crit_at(0, 0, -hstep)) / (2 * hstep), d11 = (crit_at(1, 1, hstep) - crit_at(1, 1, -hstep)) / (2 * hstep);
	EXPECT_NEAR(d00 / Pact(0, 0), 1.0, 1e-6);
	EXPECT_NEAR(d11 / Pact(1, 1), 1.0, 1e-6);
}

namespace
{
	struct weight_row { double lambda, closed, doubly, criterion, energy; int iterations; bool converged; };

	//F^2 of the CAS(2,2) ground state of as_true over C_act (internal C_int) on the box's reflections, then the fit
	//from the CI of as_start over the lambda ladder; the weights are those of the closed shell and of the doubly
	//excited determinant over the canonical active orbitals
	std::vector<weight_row> weights_against_lambda(p1_box& box, const int n_internal, const double dh11, const vec& lambdas, double& closed_true, double& doubly_true)
	{
		box.write_hkl(0.8);
		std::vector<i3> rows;
		vec I;
		occ::qm::Wavefunction w;
		occ::qm::cc::CIOptions ci;
		ci.n_internal = n_internal;
		ci.n_active = 2;
		occ::qm::cc::ActiveSpace as;
		{
			sf_setup s0(box);
			w = rhf(s0.basis);
			as = occ::qm::cc::active_space(w, ci);
			const occ::qm::cc::CIResult truth = occ::qm::cc::ci_solve(as, ci);
			const occ::Vec& c = truth.roots[0].c;
			closed_true = c[0] * c[0];
			doubly_true = c[3] * c[3];
			const int n = 2, nbf = static_cast<int>(w.mo.C.rows());
			occ::Mat g(n, n);
			for (int t = 0; t < n; t++)
				for (int u = 0; u < n; u++) g(t, u) = truth.roots[0].g1a[t * n + u] + truth.roots[0].g1b[t * n + u];
			dMatrix2 dm(nbf, nbf);
			CI_XCW_solver::effective_dm(w.mo.C.leftCols(n_internal), w.mo.C.middleCols(n_internal, n), g, dm);
			s0.sf->calc_F_calc(dm);
			rows.assign(s0.sf->scatter_data.hkl.begin(), s0.sf->scatter_data.hkl.end());
			for (size_t r = 0; r < rows.size(); r++) I.push_back(std::norm(s0.sf->scatter_data.F_calc[r]));
		}
		box.write_hkl(0.8, rows, I);
		sf_setup s(box);
		sf_coupling coupling(*s.sf);
		occ::qm::cc::ActiveSpace start = as;
		start.h(1, 1) += dh11;
		CI_XCW_solver solver(start, w.mo.C.leftCols(n_internal), w.mo.C.middleCols(n_internal, 2), ci, coupling);
		std::vector<weight_row> out;
		for (int k = 0; k < static_cast<int>(lambdas.size()); k++) {
			solver.lambda = lambdas[k];
			const bool conv = solver.run(k > 0);
			const occ::Vec& c = solver.root().c;
			out.push_back({ lambdas[k], c[0] * c[0], c[3] * c[3], solver.cryst_crit().criterion, solver.energy(), solver.iterations(), conv });
		}
		std::cerr << "CAS(2,2) " << test_name() << ": generating weights " << closed_true << " / " << doubly_true << "\n lambda  closed  doubly  criterion  E  iterations\n";
		for (int k = 0; k < static_cast<int>(out.size()); k++)
			std::cerr << std::setprecision(6) << " " << out[k].lambda << "  " << out[k].closed << "  " << out[k].doubly << "  " << out[k].criterion << "  " << std::setprecision(10) << out[k].energy << "  " << out[k].iterations << (out[k].converged ? "" : " (not converged)") << "\n";
		return out;
	}
}

//Stretched H2 (1.6 A) in a 6 A box, CAS(2,2) over the RHF orbitals; the start has h'_11 lowered by 0.15 Eh, which
//overweights the doubly excited determinant. With rising lambda the weights move to the generating ones
TEST(CiXcwTests, StretchedH2WeightsMoveTowardsTheGeneratingOnes)
{
	p1_box box("h2", 6.0, h2(1.6));
	double c_true = 0, d_true = 0;
	const auto rows = weights_against_lambda(box, 0, -0.15, { 0.0, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0 }, c_true, d_true);
	for (int k = 0; k < static_cast<int>(rows.size()); k++) EXPECT_TRUE(rows[k].converged) << "lambda " << rows[k].lambda;
	const double dev0 = std::abs(rows.front().doubly - d_true), dev1 = std::abs(rows.back().doubly - d_true);
	EXPECT_GT(dev0, 0.05);
	EXPECT_LT(dev1, 0.1 * dev0);
	EXPECT_NEAR(rows.back().doubly, d_true, 2e-3);
	for (int k = 1; k < static_cast<int>(rows.size()); k++) EXPECT_LE(std::abs(rows[k].doubly - d_true), std::abs(rows[k - 1].doubly - d_true) + 1e-6);
}

//Ethylene twisted by 80 degrees in an 8 A box, CAS(2,2) (pi, pi*) above seven internal orbitals; the start has h'_11
//raised by 0.2 Eh, which underweights the doubly excited determinant
TEST(CiXcwTests, TwistedEthyleneWeightsMoveTowardsTheGeneratingOnes)
{
	p1_box box("c2h4", 8.0, ethylene(80.0));
	double c_true = 0, d_true = 0;
	const auto rows = weights_against_lambda(box, 7, 0.2, { 0.0, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0 }, c_true, d_true);
	for (int k = 0; k < static_cast<int>(rows.size()); k++) EXPECT_TRUE(rows[k].converged) << "lambda " << rows[k].lambda;
	const double dev0 = std::abs(rows.front().doubly - d_true), dev1 = std::abs(rows.back().doubly - d_true);
	EXPECT_GT(dev0, 0.05);
	EXPECT_LT(dev1, 0.1 * dev0);
	EXPECT_NEAR(rows.back().doubly, d_true, 2e-3);
	for (int k = 1; k < static_cast<int>(rows.size()); k++) EXPECT_LE(std::abs(rows[k].doubly - d_true), std::abs(rows[k - 1].doubly - d_true) + 1e-6);
}

namespace
{
	//Water (sto-3g) in a 7 A box: F^2 of (1 - p) D0 + p D_exc, D_exc the unrelaxed CIS density of the first singlet, with
	//noise of rel_noise I when given; the fitted p from p = 0
	population_fit population_case(const double p_true, const double rel_noise, double& dcrit_fd, double& dcrit_P)
	{
		p1_box box("h2o", 7.0, { { "O1", "O", 0, 0, 0.1173 }, { "H1", "H", 0, 0.7572, -0.4692 }, { "H2", "H", 0, -0.7572, -0.4692 } });
		box.write_hkl(0.8);
		std::vector<i3> rows;
		vec I;
		dMatrix2 D0, Dx;
		{
			sf_setup s0(box);
			const occ::qm::Wavefunction w = rhf(s0.basis);
			occ::qm::cc::TDOptions o;
			o.tda = true;
			o.nroots = 1;
			const occ::qm::cc::TDResult td = occ::qm::cc::tddft(w, occ::qm::cc::TDKernel{}, o);
			const int no = td.n_occ, nmo = no + td.n_vir, nbf = static_cast<int>(w.mo.C.rows());
			const occ::Mat d0 = w.mo.C.leftCols(no) * w.mo.C.leftCols(no).transpose();
			const occ::Mat dx = d0 + 0.5 * w.mo.C * occ::qm::cc::td_difference_density(td.roots[0], no, nmo) * w.mo.C.transpose();
			D0 = to_dm(d0);
			Dx = to_dm(dx);
			dMatrix2 D(nbf, nbf);
			for (int i = 0; i < nbf; i++)
				for (int j = 0; j < nbf; j++) D(i, j) = (1.0 - p_true) * d0(i, j) + p_true * dx(i, j);
			s0.sf->calc_F_calc(D);
			rows.assign(s0.sf->scatter_data.hkl.begin(), s0.sf->scatter_data.hkl.end());
			std::mt19937 gen(11);
			std::normal_distribution<double> nd;
			for (size_t r = 0; r < rows.size(); r++) {
				const double i0 = std::norm(s0.sf->scatter_data.F_calc[r]);
				I.push_back(i0 * (1.0 + rel_noise * nd(gen)));
			}
		}
		box.write_hkl(0.8, rows, I);
		sf_setup s(box);
		sf_coupling coupling(*s.sf);
		double g = 0, gp = 0, gm = 0;
		const double h = 1e-5, x = 0.2;
		const double cp = population_criterion(coupling, D0, Dx, x + h, gp), cm = population_criterion(coupling, D0, Dx, x - h, gm);
		population_criterion(coupling, D0, Dx, x, g);
		dcrit_fd = (cp - cm) / (2 * h);
		dcrit_P = g;
		return fit_population(coupling, D0, Dx);
	}
}

//The population fit recovers p = 0.05 and 0.3 from noise-free F^2 (two-decimal intensities) to 1e-5 and from F^2 with
//1 % Gaussian noise to 5e-3; d criterion / dp from P matches central differences to 1e-5 relative
TEST(CiXcwTests, ExcitedStatePopulationIsRecovered)
{
	for (int k = 0; k < 4; k++) {
		const double p_true = k < 2 ? 0.05 : 0.3, noise = k % 2 ? 0.01 : 0.0;
		double fd = 0, fp = 0;
		const population_fit r = population_case(p_true, noise, fd, fp);
		std::cerr << "population: p_true " << p_true << ", noise " << noise << ": p = " << std::setprecision(8) << r.p << ", criterion " << r.criterion << ", " << r.iterations << " evaluations; dcrit/dp " << fp << " vs central difference " << fd << std::endl;
		EXPECT_NEAR(fp / fd, 1.0, 1e-5);
		EXPECT_NEAR(r.p, p_true, noise == 0.0 ? 1e-5 : 5e-3);
	}
}

//Cost of the CI pieces of a CI_XCW_solver Hessian product with the persistent CIOperator against the per-call
//ci_state / ci_sigma, CAS(10,10) of ethylene (63504 determinants); NOS_CI_BENCH=1 runs it. transition_g is checked
//against the 1-RDM of ci_state
TEST(CiXcwTests, OperatorReuseCost)
{
	if (!std::getenv("NOS_CI_BENCH")) GTEST_SKIP() << "NOS_CI_BENCH not set";
	p1_box box("c2h4", 8.0, ethylene(80.0));
	box.write_hkl(0.8);
	sf_setup s0(box);
	const occ::qm::Wavefunction w = rhf(s0.basis);
	occ::qm::cc::CIOptions ci;
	ci.n_internal = 3;
	ci.n_active = 10;
	const auto as = occ::qm::cc::active_space(w, ci);
	const auto r = occ::qm::cc::ci_solve(as, ci);
	const occ::Vec c = r.roots[0].c;
	auto t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) occ::qm::cc::ci_state(as, ci, c);
	const double t_old = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) occ::qm::cc::ci_sigma(as, ci, c);
	const double s_old = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	occ::qm::cc::CIOperator op(as, ci);
	t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) op.state(c);
	const double t_new = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) op.sigma(c);
	const double s_new = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) { op.state(c + 1e-3 * c); op.state(c - 1e-3 * c); }
	const double g_old = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) op.transition_g(c, c);
	const double g_new = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	const occ::qm::cc::CIRoot st = op.state(c);
	const occ::Mat g = op.transition_g(c, c);
	for (int t = 0; t < 10; t++)
		for (int u = 0; u < 10; u++) EXPECT_NEAR(0.5 * g(t, u), st.g1a[t * 10 + u] + st.g1b[t * 10 + u], 1e-12);
	std::cerr << "CAS(10,10) dim " << c.size() << ": state " << t_old << " -> " << t_new << " s, sigma " << s_old << " -> " << s_new << " s, transition g (two states) " << g_old << " -> " << g_new << " s" << std::endl;
}
