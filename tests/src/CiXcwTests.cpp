//CI_XCW_solver (Src/core/xcw/CI_XCW_solver.cpp): the CI weights of a fixed-orbital CAS(2,2) fitted to structure factors.
//The coupling here is XCW_wrapper's (calc_F_calc, eval_scale, calc_criteria, perturbation) over one structure_factors.
//The F^2 are made on the same grid from a known CI density (an inverse crime: the test checks the solver, not the model).
#include "pch.h"
#include <gtest/gtest.h>

#include "core/base/convenience.h"
#include "core/xcw/CI_XCW_solver.h"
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

