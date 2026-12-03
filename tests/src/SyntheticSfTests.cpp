//-synthetic_sf: structure_factors on a given reflection list against the same model read through an -hkl file, the
//Friedel mates with and without anomalous dispersion, the SHELX writer and the refusal without -hkl_min_max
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
