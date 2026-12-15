//CI_XCW_solver (Src/core/xcw/CI_XCW_solver.cpp): the CI weights of a fixed-orbital CAS(2,2) fitted to structure factors.
//The coupling here is XCW_wrapper's (calc_F_calc, eval_scale, calc_criteria, perturbation) over one structure_factors.
//The F^2 are made on the same grid from a known CI density (an inverse crime: the test checks the solver, not the model).
#include "pch.h"
#include <gtest/gtest.h>

#include "core/base/convenience.h"
#include "core/base/dense_la.h"
#include "core/xcw/CI_XCW_solver.h"
#include "core/xcw/xcw_population.h"
#include "core/xcw/structure_factors.h"
#include "core/wfn/wfn_dusk.h"
#include "core/wfn/basis_set.h"
#include <dusk/tddft.hpp>
#include <random>
#include <chrono>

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
		void perturbation_matrix(dMatrix2& perturb, const bool unrestricted, const double, const bool) override
		{
			std::stringstream log;
			sf.perturbation(perturb, unrestricted, log, 0.0);
		}
		dMatrix2 perturbation_matrix_response(const dMatrix2& dD_eff, const double lambda) override { return sf.perturbation_response(dD_eff, lambda); }
		void save_F_calc() override { sf.save_F_calc(); }
		void restore_F_calc() override { sf.restore_F_calc(); }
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

	//structure_factors on the box with its grid set up, and dusk's input and basis in the order XCW uses
	struct sf_setup {
		options opt;
		std::unique_ptr<structure_factors> sf;
		dusk::Input in;
		explicit sf_setup(const p1_box& box) : opt(box.opts())
		{
			cwd_guard cwd(box.dir);
			cout_capture capture;
			opt.loadXCWsettings();
			sf = std::make_unique<structure_factors>(opt);
			ivec Z;
			std::vector<d3> pos;
			for (int a = 0; a < static_cast<int>(sf->asym_atoms.size()); a++) {
				Z.push_back(sf->asym_atoms[a].type);
				pos.push_back(sf->asym_atoms[a].pos);
			}
			in = dusk_input(Z, pos, 0, 1, *sf->orbital_basis);
			sf->set_DW();
			sf->set_phases();
			sf->set_anom();
			sf->setup_grid(dusk_bite_basis(in));
		}
	};

	//The converged RHF and the SCF that made it, which dusk's CI and TDDFT take together
	struct rhf {
		dusk::SCF scf;
		dusk::Result r;
		dMatrix2 C;
		static dusk::Input tight(dusk::Input in)
		{
			in.options.verbosity = 0;
			in.options.convergence = dusk::Convergence::tight();
			in.options.convergence.energy = 1e-11;
			in.options.convergence.commutator = 1e-8;
			return in;
		}
		explicit rhf(const dusk::Input& in) : scf(dusk::make_scf(tight(in))), r(scf.run()), C(from_dusk(r.wfn.C[0])) {}
	};

	double criterion_of(structure_factors& sf, const dMatrix2& dm)
	{
		sf.calc_F_calc(dm);
		sf.eval_scale();
		sf.calc_criteria();
		return sf.criterion(false);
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

//The coupling's density is half the total: the SCF-shaped call (half_density) and the CI-shaped ones
//(C_int C_int^T + 1/2 C_act g C_act^T, occupied orbitals as internal or as an active pair with g = diag(2, 0)) give one
//F_calc and criterion, and the perturbation matrix is the criterion's derivative by the total density, so that
//d criterion / d g_tu = (C_act^T P C_act)_tu
TEST(CiXcwTests, RestrictedDensityNormalisationIsPinned)
{
	p1_box box("h2", 6.0, h2(1.4));
	box.write_hkl(0.9);
	sf_setup s(box);
	const rhf w(s.in);
	const int nbf = la::nrows(w.C);
	ASSERT_EQ(nbf, 2);
	const double c_scf = criterion_of(*s.sf, half_density(w.r.wfn));
	const cvec F_scf = s.sf->scatter_data.F_calc;
	dMatrix2 dm(nbf, nbf), g(2, 2);
	g(0, 0) = 2.0;
	CI_XCW_solver::effective_dm(la::block(w.C, 0, 0, nbf, 1), dMatrix2(nbf, 0), dMatrix2(0, 0), dm);
	const double c_int = criterion_of(*s.sf, dm);
	CI_XCW_solver::effective_dm(dMatrix2(nbf, 0), w.C, g, dm);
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
	CI_XCW_solver::effective_dm(dMatrix2(nbf, 0), w.C, g, dm);
	criterion_of(*s.sf, dm);
	dMatrix2 P;
	std::stringstream log;
	s.sf->perturbation(P, false, log, 0.0);
	const dMatrix2 Pact = la::congruence(w.C, P);
	const double hstep = 1e-4;
	auto crit_at = [&](const int t, const int u, const double d) {
		dMatrix2 gg = g;
		gg(t, u) += d;
		if (t != u) gg(u, t) += d;
		CI_XCW_solver::effective_dm(dMatrix2(nbf, 0), w.C, gg, dm);
		return criterion_of(*s.sf, dm);
	};
	const double d00 = (crit_at(0, 0, hstep) - crit_at(0, 0, -hstep)) / (2 * hstep), d11 = (crit_at(1, 1, hstep) - crit_at(1, 1, -hstep)) / (2 * hstep);
	EXPECT_NEAR(d00 / Pact(0, 0), 1.0, 1e-6);
	EXPECT_NEAR(d11 / Pact(1, 1), 1.0, 1e-6);
}

namespace
{
	struct weight_row { double lambda, closed, doubly, criterion, energy; int iterations; bool converged; };

	//F^2 of the CAS(2,2) ground state above n_internal orbitals on the box's reflections, then the fit from the CI
	//with h'_11 shifted by dh11 over the lambda ladder; the weights are those of the closed shell and of the doubly
	//excited determinant over the canonical active orbitals
	std::vector<weight_row> weights_against_lambda(p1_box& box, const int n_internal, const double dh11, const vec& lambdas, double& closed_true, double& doubly_true)
	{
		box.write_hkl(0.8);
		std::vector<i3> rows;
		vec I;
		dMatrix2 C;
		std::unique_ptr<dusk::CIOperator> start;
		dusk::CIOptions ci;
		ci.frozen_core = n_internal;
		ci.active_orbitals = 2;
		{
			sf_setup s0(box);
			rhf w(s0.in);
			C = w.C;
			start = std::make_unique<dusk::CIOperator>(w.scf, w.r, ci);
			const dusk::CIRoot truth = start->solve(1)[0];
			const vec& c = truth.c;
			closed_true = c[0] * c[0];
			doubly_true = c[3] * c[3];
			const int nbf = la::nrows(C);
			dMatrix2 dm(nbf, nbf);
			CI_XCW_solver::effective_dm(la::block(C, 0, 0, nbf, n_internal), la::block(C, 0, n_internal, nbf, 2), from_dusk(truth.dm1_total), dm);
			s0.sf->calc_F_calc(dm);
			rows.assign(s0.sf->scatter_data.hkl.begin(), s0.sf->scatter_data.hkl.end());
			for (size_t r = 0; r < rows.size(); r++) I.push_back(std::norm(s0.sf->scatter_data.F_calc[r]));
		}
		box.write_hkl(0.8, rows, I);
		sf_setup s(box);
		sf_coupling coupling(*s.sf);
		dusk::Matrix Fc = start->Fc();
		Fc(1, 1) += dh11;
		start->set_Fc(Fc);
		const int nbf = la::nrows(C);
		CI_XCW_solver solver(std::move(*start), la::block(C, 0, 0, nbf, n_internal), la::block(C, 0, n_internal, nbf, 2), coupling);
		std::vector<weight_row> out;
		for (int k = 0; k < static_cast<int>(lambdas.size()); k++) {
			solver.lambda = lambdas[k];
			const bool conv = solver.run(k > 0);
			const vec& c = solver.root().c;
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
			rhf w(s0.in);
			dusk::TDOptions o;
			o.kind = dusk::TDKind::TDA;
			o.nroots = 1;
			const dusk::TDResult td = dusk::tddft(w.scf, w.r, o);
			//a restricted singlet's alpha difference density is half the total change, as the coupling's densities are
			D0 = half_density(w.r.wfn);
			Dx = la::add(D0, from_dusk(td.states[0].difference_density[0]));
			const int nbf = la::nrows(D0);
			dMatrix2 D(nbf, nbf);
			for (int i = 0; i < nbf; i++)
				for (int j = 0; j < nbf; j++) D(i, j) = (1.0 - p_true) * D0(i, j) + p_true * Dx(i, j);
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

//Cost of the CI pieces of a CI_XCW_solver Hessian product on dusk's persistent CIOperator, CAS(10,10) of ethylene
//(63504 determinants); NOS_CI_BENCH=1 runs it. transition_dm1(c, c) is checked against the 1-RDM of state(c)
TEST(CiXcwTests, OperatorReuseCost)
{
	if (!std::getenv("NOS_CI_BENCH")) GTEST_SKIP() << "NOS_CI_BENCH not set";
	p1_box box("c2h4", 8.0, ethylene(80.0));
	box.write_hkl(0.8);
	sf_setup s0(box);
	rhf w(s0.in);
	dusk::CIOptions ci;
	ci.frozen_core = 3;
	ci.active_orbitals = 10;
	dusk::CIOperator op(w.scf, w.r, ci);
	const vec c = op.solve(1)[0].c;
	auto t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) op.state(c);
	const double t_state = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) op.sigma(c);
	const double t_sigma = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	t0 = std::chrono::steady_clock::now();
	for (int i = 0; i < 10; i++) op.transition_dm1(c, c);
	const double t_g = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 10;
	const dusk::CIRoot st = op.state(c);
	const dusk::Matrix g = op.transition_dm1(c, c);
	for (int t = 0; t < 10; t++)
		for (int u = 0; u < 10; u++) EXPECT_NEAR(g(t, u), st.dm1_total(t, u), 1e-12);
	std::cerr << "CAS(10,10) dim " << c.size() << ": state " << t_state << " s, sigma " << t_sigma << " s, transition 1-RDM " << t_g << " s" << std::endl;
}
