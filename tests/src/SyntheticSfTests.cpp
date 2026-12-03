//-synthetic_sf: structure_factors on a given reflection list against the same model read through an -hkl file, the
//Friedel mates with and without anomalous dispersion, the SHELX writer, the refusal without -hkl_min_max
//and the form factors of a cube of Gaussian atoms
#include "pch.h"
#include <gtest/gtest.h>

#include "core/xcw/structure_factors.h"
#include "core/tsc/synthetic_sf.h"

namespace
{
	std::string test_name()
	{
		return testing::UnitTest::GetInstance()->current_test_info()->name();
	}

	std::filesystem::path epoxide()
	{
		return nos_test_repo_root() / "tests" / "epoxide_gbw";
	}

	//a spherical Gaussian atom Z exp(-|k|^2 / 4) on every image of the enlarged list
	cvec2 gaussian_atoms(const structure_factors& sf)
	{
		cvec2 f(sf.model_data.ncen);
		for (int a = 0; a < sf.model_data.ncen; a++)
			for (int e = 0; e < sf.model_data.nr_enlarged; e++) {
				const double k2 = sf.k_pt[0][e] * sf.k_pt[0][e] + sf.k_pt[1][e] * sf.k_pt[1][e] + sf.k_pt[2][e] * sf.k_pt[2][e];
				f[a].push_back(cdouble(sf.asym_atoms[a].type * std::exp(-0.25 * k2), 0.0));
			}
		return f;
	}

	hkl_list box(const int h, const int k, const int l)
	{
		hkl_list hkl;
		for (int x = -h; x <= h; x++)
			for (int y = -k; y <= k; y++)
				for (int z = -l; z <= l; z++)
					if (x || y || z)
						hkl.emplace(i3{ x, y, z });
		return hkl;
	}

	cdouble F_of(const structure_factors& sf, const i3& h)
	{
		int r = 0;
		for (const i3& g : sf.scatter_data.hkl) {
			if (g == h)
				return sf.scatter_data.F_calc[r];
			r++;
		}
		ADD_FAILURE() << "no reflection " << h[0] << " " << h[1] << " " << h[2];
		return 0.0;
	}
}

//the reflections of epoxide.hkl handed over as a list build the model the file builds: the same images, Debye-Waller and
//phase factors and F_calc
TEST(SyntheticSfTests, AGivenListBuildsTheModelOfTheHklFile)
{
	const auto dir = std::filesystem::temp_directory_path() / ("nosphera2_synthetic_" + test_name());
	std::filesystem::create_directories(dir);
	std::ofstream(dir / "settings.txt") << "normal params 1 basis_set sto-3g charge 0 mult 1 rhf start 0 step_size 0.01 end 0";
	std::stringstream log;
	std::streambuf* const old_cout = std::cout.rdbuf(log.rdbuf());
	options opt;
	opt.xcw_settings_path = dir / "settings.txt";
	opt.cif = epoxide() / "epoxide.cif";
	opt.hkl = epoxide() / "epoxide.hkl";
	opt.do_XCW = true;
	opt.loadXCWsettings();
	structure_factors file_model(opt);
	options opt2;
	opt2.cif = opt.cif;
	const hkl_list measured = file_model.scatter_data.hkl;
	structure_factors list_model(opt2, &measured);
	std::cout.rdbuf(old_cout);
	std::filesystem::remove_all(dir);
	ASSERT_EQ(list_model.scatter_data.hkl, file_model.scatter_data.hkl);
	ASSERT_EQ(list_model.scatter_data.hkl_enlarged, file_model.scatter_data.hkl_enlarged);
	ASSERT_EQ(list_model.model_data.ncen, file_model.model_data.ncen);
	for (structure_factors* sf : { &file_model, &list_model }) {
		sf->set_DW();
		sf->set_phases();
		sf->set_anom();
		sf->calc_F_calc(gaussian_atoms(*sf));
	}
	for (int a = 0; a < file_model.model_data.ncen; a++) {
		EXPECT_DOUBLE_EQ(list_model.asym_atoms[a].sym_fact, file_model.asym_atoms[a].sym_fact);
		for (int e = 0; e < file_model.model_data.nr_enlarged; e++) {
			EXPECT_EQ(list_model.DW_facts[a][e], file_model.DW_facts[a][e]);
			EXPECT_EQ(list_model.phase_facts[a][e], file_model.phase_facts[a][e]);
		}
	}
	for (int r = 0; r < file_model.model_data.nr; r++)
		EXPECT_EQ(list_model.scatter_data.F_calc[r], file_model.scatter_data.F_calc[r]);
}

//epoxide is P2_1/n: without dispersion F(-h) = F(h)*, with f'' the mates are no longer conjugate, and the centre of
//symmetry still keeps |F(h)| = |F(-h)|
TEST(SyntheticSfTests, FriedelMatesWithAndWithoutDispersion)
{
	std::stringstream log;
	std::streambuf* const old_cout = std::cout.rdbuf(log.rdbuf());
	options opt;
	opt.cif = epoxide() / "epoxide.cif";
	const hkl_list hkl = box(2, 3, 2);
	structure_factors plain(opt, &hkl), anom(opt, &hkl);
	for (int a = 0; a < anom.model_data.ncen; a++)
		anom.asym_atoms[a].anom = anom.asym_atoms[a].type == 8 ? cdouble(0.05, 0.03) : cdouble(0.02, 0.01);
	for (structure_factors* sf : { &plain, &anom }) {
		sf->set_DW();
		sf->set_phases();
		sf->set_anom();
		sf->calc_F_calc(gaussian_atoms(*sf));
	}
	std::cout.rdbuf(old_cout);
	ASSERT_EQ(plain.scatter_data.hkl.size(), hkl.size());
	double conj_plain = 0.0, conj_anom = 0.0, modulus_anom = 0.0;
	for (const i3& h : hkl) {
		const i3 m{ -h[0], -h[1], -h[2] };
		conj_plain = std::max(conj_plain, std::abs(F_of(plain, m) - std::conj(F_of(plain, h))));
		conj_anom = std::max(conj_anom, std::abs(F_of(anom, m) - std::conj(F_of(anom, h))));
		modulus_anom = std::max(modulus_anom, std::abs(std::abs(F_of(anom, m)) - std::abs(F_of(anom, h))));
	}
	EXPECT_LT(conj_plain, 1e-10);
	EXPECT_GT(conj_anom, 1e-3);
	EXPECT_LT(modulus_anom, 1e-10);
}

//3I4,F8.2 per reflection in the list's order, the 0 0 0 line, and |F| scaled down by tens below 10000
TEST(SyntheticSfTests, WriterIsShelxWithoutSigma)
{
	const auto p = std::filesystem::temp_directory_path() / ("nosphera2_synthetic_" + test_name() + ".hkl");
	std::stringstream log;
	const hkl_list hkl = { i3{ -1, 0, 2 }, i3{ 0, 0, 1 }, i3{ 12, -13, 4 } };
	write_shelx_hkl(p, hkl, cvec{ cdouble(3.0, 4.0), cdouble(-12.346, 0.0), cdouble(0.0, 0.001) }, log);
	std::ifstream in(p);
	std::stringstream text;
	text << in.rdbuf();
	in.close();
	EXPECT_EQ(text.str(), "  -1   0   2    5.00\n   0   0   1   12.35\n  12 -13   4    0.00\n   0   0   0    0.00\n");
	write_shelx_hkl(p, hkl, cvec{ cdouble(250000.0, 0.0), cdouble(10.0, 0.0), cdouble(1.0, 0.0) }, log);
	in.open(p);
	text.str("");
	text << in.rdbuf();
	in.close();
	std::filesystem::remove(p);
	EXPECT_EQ(text.str(), "  -1   0   2 2500.00\n   0   0   1    0.10\n  12 -13   4    0.01\n   0   0   0    0.00\n");
	EXPECT_NE(log.str().find("written times 1e-02"), std::string::npos) << log.str();
}

//without -hkl_min_max there is no range to write
TEST(SyntheticSfDeathTest, RefusedWithoutTheBox)
{
	options opt;
	opt.wfn = epoxide() / "epoxide.gbw";
	opt.cif = epoxide() / "epoxide.cif";
	opt.synthetic_sf = true;
	std::stringstream log;
	EXPECT_EXIT(run_synthetic_sf(opt, nullptr, log), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), ".*");
}

namespace
{
	//Gaussian atoms Z (alpha / pi)^(3/2) exp(-alpha r^2) on every image of the model's atoms in the cell, as a cube of n points
	//per axis, one more with the last point repeating the first when dup; scale stretches the grid off the cell
	const double alpha = 1.5;
	void gaussian_cube(structure_factors& sf, const std::filesystem::path& path, const int n[3], const bool dup, vec2& frac, ivec& Z, const double scale = 1.0)
	{
		frac.clear(), Z.clear();
		const vec2 trans = sf.unit_cell.get_trans();
		for (int a = 0; a < sf.model_data.ncen; a++)
			for (int s = 0; s < static_cast<int>(sf.unit_cell.get_num_syms()); s++) {
				vec y(3);
				for (int i = 0; i < 3; i++) {
					y[i] = trans[i][s];
					for (int j = 0; j < 3; j++)
						y[i] += sf.unit_cell.get_sym(j, i, s) * sf.asym_atoms[a].frac_pos[j];
					y[i] -= std::floor(y[i]);
				}
				bool known = false;
				for (int x = 0; x < frac.size(); x++)
					known |= std::abs(frac[x][0] - y[0]) + std::abs(frac[x][1] - y[1]) + std::abs(frac[x][2] - y[2]) < 1e-6;
				if (!known)
					frac.push_back(y), Z.push_back(sf.asym_atoms[a].type);
			}
		const auto cart = [&](const double* d, const int j) { return d[0] * sf.unit_cell.get_cm(0, j) + d[1] * sf.unit_cell.get_cm(1, j) + d[2] * sf.unit_cell.get_cm(2, j); };
		std::ofstream out(path);
		out << "Gaussian atoms\ncube\n" << Z.size() << " 0.0 0.0 0.0\n" << std::scientific << std::setprecision(14);
		for (int i = 0; i < 3; i++)
			out << n[i] + dup << " " << scale * sf.unit_cell.get_cm(i, 0) / n[i] << " " << scale * sf.unit_cell.get_cm(i, 1) / n[i] << " " << scale * sf.unit_cell.get_cm(i, 2) / n[i] << "\n";
		for (int x = 0; x < Z.size(); x++)
			out << Z[x] << " " << double(Z[x]) << " " << cart(frac[x].data(), 0) << " " << cart(frac[x].data(), 1) << " " << cart(frac[x].data(), 2) << "\n";
		const double norm = std::pow(alpha / constants::PI, 1.5);
		for (int i = 0; i < n[0] + dup; i++)
			for (int j = 0; j < n[1] + dup; j++)
				for (int k = 0; k < n[2] + dup; k++) {
					double rho = 0.0;
					for (int x = 0; x < Z.size(); x++)
						for (int u = -1; u <= 1; u++)
							for (int v = -1; v <= 1; v++)
								for (int w = -1; w <= 1; w++) {
									const double d[3] = { double(i) / n[0] - frac[x][0] - u, double(j) / n[1] - frac[x][1] - v, double(k) / n[2] - frac[x][2] - w };
									const double r2 = cart(d, 0) * cart(d, 0) + cart(d, 1) * cart(d, 1) + cart(d, 2) * cart(d, 2);
									if (r2 < 64.0)
										rho += Z[x] * norm * std::exp(-alpha * r2);
								}
					out << rho << "\n";
				}
	}
}

//the static F the model sums from the cube's Hirshfeld atoms is the analytic transform of the Gaussian atoms
TEST(SyntheticSfTests, PeriodicStaticFIsTheTransformOfTheCube)
{
	const auto dir = std::filesystem::temp_directory_path() / ("nosphera2_synthetic_" + test_name());
	std::filesystem::create_directories(dir);
	std::stringstream log;
	std::streambuf* const old_cout = std::cout.rdbuf(log.rdbuf());
	options opt;
	opt.cif = epoxide() / "epoxide.cif";
	const hkl_list hkl = box(2, 3, 3);
	structure_factors sf(opt, &hkl);
	std::cout.rdbuf(old_cout);
	sf.set_phases();
	const int n[3] = { 36, 64, 50 };
	vec2 frac;
	ivec Z;
	gaussian_cube(sf, dir / "gauss.cube", n, false, frac, Z);
	periodic_form_factors(sf, dir / "gauss.cube", 2, log);
	std::filesystem::remove_all(dir);
	ASSERT_EQ(Z.size(), 4 * sf.model_data.ncen);
	EXPECT_NE(log.str().find("Hirshfeld charges"), std::string::npos);
	int r = 0;
	for (const i3& h : sf.scatter_data.hkl) {
		const double s = 1.0 / constants::ang2bohr(sf.unit_cell.get_d_of_hkl(h));
		cdouble F = 0.0;
		for (int x = 0; x < Z.size(); x++)
			F += Z[x] * std::exp(-constants::PI * constants::PI * s * s / alpha) * std::polar(1.0, constants::TWO_PI * (h[0] * frac[x][0] + h[1] * frac[x][1] + h[2] * frac[x][2]));
		EXPECT_NEAR(std::abs(sf.scatter_data.F_calc[r++] - F), 0.0, 1e-6) << h[0] << " " << h[1] << " " << h[2];
	}
}

//a cube whose last point of every axis repeats the first gives the form factors of the periodic one, and the run writes the box
TEST(SyntheticSfTests, PeriodicCubeMayRepeatItsFirstPoint)
{
	const auto dir = std::filesystem::temp_directory_path() / ("nosphera2_synthetic_" + test_name());
	std::filesystem::create_directories(dir);
	std::stringstream log;
	std::streambuf* const old_cout = std::cout.rdbuf(log.rdbuf());
	options opt;
	opt.cif = epoxide() / "epoxide.cif";
	const hkl_list hkl = box(1, 2, 2);
	structure_factors sf(opt, &hkl);
	sf.set_phases();
	const int n[3] = { 24, 40, 32 };
	vec2 frac;
	ivec Z;
	gaussian_cube(sf, dir / "periodic.cube", n, false, frac, Z);
	gaussian_cube(sf, dir / "repeated.cube", n, true, frac, Z);
	const cvec2 f = periodic_form_factors(sf, dir / "periodic.cube", 1, log), g = periodic_form_factors(sf, dir / "repeated.cube", 1, log);
	opt.wfn = dir / "repeated.cube";
	opt.hkl_min_max = { { -1, 1 }, { -2, 2 }, { -2, 2 } };
	opt.hkl_min_max_given = true;
	run_synthetic_sf(opt, nullptr, log);
	std::cout.rdbuf(old_cout);
	std::ifstream in(dir / "repeated_synthetic.hkl");
	int lines = 0;
	for (std::string line; std::getline(in, line);)
		lines++;
	in.close();
	std::filesystem::remove_all(dir);
	EXPECT_NE(log.str().find("repeated last point"), std::string::npos);
	EXPECT_EQ(lines, hkl.size() + 1);
	for (int a = 0; a < f.size(); a++)
		for (int e = 0; e < f[a].size(); e++)
			EXPECT_NEAR(std::abs(f[a][e] - g[a][e]), 0.0, 1e-12);
}

TEST(SyntheticSfDeathTest, PeriodicCubeOfAnotherCellIsRefused)
{
	const auto dir = std::filesystem::temp_directory_path() / ("nosphera2_synthetic_" + test_name());
	const auto stretched = [&]() {
		std::filesystem::create_directories(dir);
		std::stringstream log;
		std::cout.rdbuf(log.rdbuf());
		options opt;
		opt.cif = epoxide() / "epoxide.cif";
		const hkl_list hkl = box(1, 1, 1);
		structure_factors sf(opt, &hkl);
		const int n[3] = { 12, 20, 16 };
		vec2 frac;
		ivec Z;
		gaussian_cube(sf, dir / "stretched.cube", n, false, frac, Z, 1.02);
		periodic_form_factors(sf, dir / "stretched.cube", 1, log);
	};
	EXPECT_EXIT(stretched(), testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "");
	std::filesystem::remove_all(dir);
}
