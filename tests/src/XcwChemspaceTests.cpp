#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"

#include <array>
#include <cmath>
#include <fstream>
#include <regex>
#include <sstream>

//The default subset of scripts/xcw_chemspace_sweep.py (tests/xcw_chemspace/cases, written by its subset command): synthetic
//data from a larger-basis truth, fitted in process on two threads; every lambda converges, the criterion falls, |F| ends no
//further from the truth than at lambda 0 and the rows stay finite; a model with the wrong charge or an ECP basis is refused
namespace
{
	namespace fs = std::filesystem;

	struct xcw_case
	{
		std::string id, kind, flags;
		int planned = 0;
	};

	void PrintTo(const xcw_case& c, std::ostream* os) { *os << c.id; }

	fs::path cases_dir() { return nos_test_repo_root() / "tests" / "xcw_chemspace" / "cases"; }

	std::vector<xcw_case> xcw_cases()
	{
		std::vector<xcw_case> v;
		std::ifstream in(cases_dir() / "cases.txt");
		for (std::string line; std::getline(in, line);)
		{
			if (line.empty() || line[0] == '#') continue;
			std::stringstream s(line);
			xcw_case c;
			if (s >> c.id >> c.kind >> c.planned >> c.flags)
				v.push_back(c);
		}
		return v;
	}

	std::string text(const fs::path& p)
	{
		std::stringstream s;
		s << std::ifstream(p).rdbuf();
		return s.str();
	}

	//R of scale-free |F| against the truth, the relative scale fitted by least squares
	double r_truth(const std::string& fcalc, const std::map<std::array<int, 3>, double>& truth)
	{
		std::stringstream s(fcalc);
		std::string line;
		std::getline(s, line);
		double ab = 0, aa = 0;
		std::vector<std::pair<double, double>> v;
		for (std::array<int, 3> h; std::getline(s, line);)
		{
			std::stringstream l(line);
			double fo, sig, fc;
			std::string sigs;
			if (!(l >> h[0] >> h[1] >> h[2] >> fo >> sigs >> fc) || !truth.count(h)) continue;
			v.push_back({ fc, truth.at(h) });
			ab += fc * truth.at(h), aa += fc * fc;
		}
		double num = 0, den = 0;
		for (const auto& [a, b] : v)
			num += std::abs(ab / aa * a - b), den += b;
		return v.empty() ? 1e9 : num / den;
	}
}

class XcwChemspaceTests : public ::testing::TestWithParam<xcw_case> {};

TEST_P(XcwChemspaceTests, FitsTowardsTheTruth)
{
	const xcw_case& c = GetParam();
	const fs::path src = cases_dir() / c.id, dir = fs::temp_directory_path() / ("nos_xcw_chemspace_" + c.id + "_" +
		std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
	fs::create_directories(dir);
	for (const char* f : { "model.cif", "data.hkl", "fit.txt", "grown.xyz" })
		if (fs::exists(src / f))
			fs::copy_file(src / f, dir / f);
	std::vector<std::string> args = { "NoSpherA2", "-do_XCW", "-no_gpu", "-no_date", "-print_F", "-cpus", "2", "-cif", "model.cif",
		"-hkl", "data.hkl", "-XCW_settings", "fit.txt" };
	if (fs::exists(dir / "grown.xyz")) args.insert(args.end(), { "-xyz", "grown.xyz" });
	std::stringstream flags(c.flags);
	for (std::string f; std::getline(flags, f, ',');)
		if (f != "-") args.push_back(f);
	//error_check reports on stdout, which a death test cannot match: its exit code is the refusal
	if (c.kind == "ecp")
	{
		const fs::path previous = fs::current_path();
		fs::current_path(dir);
		std::vector<char*> argv;
		for (std::string& a : args) argv.push_back(a.data());
		EXPECT_EXIT(run_app(static_cast<int>(argv.size()), argv.data()), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), ".*");
		fs::current_path(previous);
		std::error_code ec;
		fs::remove_all(dir, ec);
		return;
	}
	std::vector<char*> argv;
	for (std::string& a : args) argv.push_back(a.data());
	const fs::path previous = fs::current_path();
	fs::current_path(dir);
	const int rc = run_app(static_cast<int>(argv.size()), argv.data());
	fs::current_path(previous);
	const std::string log = text(dir / "NoSpherA2.log");
	std::vector<fs::path> fcalc;
	for (const auto& e : fs::directory_iterator(dir))
		if (e.path().filename().string().find("_Fcalc.txt") != std::string::npos)
			fcalc.push_back(e.path());
	std::sort(fcalc.begin(), fcalc.end());
	std::map<std::array<int, 3>, double> truth;
	{
		std::ifstream in(src / "truth_F.txt");
		std::array<int, 3> h;
		for (double f; in >> h[0] >> h[1] >> h[2] >> f;)
			truth[h] = f;
	}
	const std::string first = fcalc.empty() ? "" : text(fcalc.front()), last = fcalc.empty() ? "" : text(fcalc.back());
	std::error_code ec;
	fs::remove_all(dir, ec);
	ASSERT_EQ(rc, 0);
	//the lambda rows of the console table
	std::vector<std::vector<double>> rows;
	const std::regex row("\\n (\\d+\\.\\d{5})\\t([^\\n]*)");
	for (std::sregex_iterator i(log.begin(), log.end(), row), end; i != end; ++i)
	{
		std::stringstream s((*i)[1].str() + " " + (*i)[2].str());
		std::vector<double> r;
		for (std::string t; s >> t;)
			r.push_back(std::stod(t));
		if (r.size() >= 11) rows.push_back(r);
	}
	ASSERT_EQ(static_cast<int>(rows.size()), c.planned) << "a converged row per lambda";
	for (const auto& r : rows)
		for (double x : r)
			EXPECT_TRUE(std::isfinite(x));
	EXPECT_LT(rows.back()[1], rows.front()[1]) << "criterion falls";
	ASSERT_EQ(static_cast<int>(fcalc.size()), c.planned);
	const double r0 = r_truth(first, truth), r1 = r_truth(last, truth);
	EXPECT_LE(r1, r0 * 1.0001) << "R against the truth at lambda 0 " << r0 << ", at the last " << r1;
}

INSTANTIATE_TEST_SUITE_P(Default, XcwChemspaceTests, ::testing::ValuesIn(xcw_cases()),
	[](const ::testing::TestParamInfo<xcw_case>& info) {
		std::string n = "x" + info.param.id;
		for (char& ch : n)
			if (!std::isalnum(static_cast<unsigned char>(ch))) ch = '_';
		return n;
	});
