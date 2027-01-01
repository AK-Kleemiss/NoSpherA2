//-occ <toml> with -fba, -partition, -eli_analysis or -qtaim: SCF and analysis in one run, equal to the analysis of the file the
//SCF wrote
#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"

namespace
{
	int run_nos(const std::filesystem::path& dir, std::vector<std::string> args)
	{
		args.insert(args.begin(), "NoSpherA2");
		std::vector<char*> argv;
		for (std::string& a : args) argv.push_back(a.data());
		const std::filesystem::path back = std::filesystem::current_path();
		std::streambuf* out = std::cout.rdbuf();
		std::filesystem::current_path(dir);
		testing::internal::CaptureStdout();
		const int rc = run_app(static_cast<int>(argv.size()), argv.data());
		testing::internal::GetCapturedStdout();
		std::cout.rdbuf(out);
		std::filesystem::current_path(back);
		return rc;
	}

	std::filesystem::path job(const std::string& atoms, const int n, const std::string& extra)
	{
		const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_occ_fba_" + std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()));
		std::filesystem::remove_all(d);
		std::filesystem::create_directories(d);
		std::ofstream(d / "m.xyz") << n << "\n\n" << atoms;
		std::ofstream(d / "m.toml") << "[scf]\ninput = \"m.xyz\"\nmethod = \"hf\"\nbasis = \"def2-svp\"\noutput = \"molden\"\n" << extra;
		return d;
	}

	//the result lines without the name of the wavefunction and without the signs of rounded zeros
	std::string results(const std::filesystem::path& f)
	{
		std::ifstream in(f);
		std::string s, all;
		while (std::getline(in, s)) {
			if (s.find("Wavefunction") != std::string::npos || s.find("sweeps") != std::string::npos) continue;
			all += std::regex_replace(s, std::regex("-(0\\.0+)(?![0-9])"), " $1") + "\n";
		}
		return all;
	}

	const char* water = "O 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n";
}

TEST(OccAnalysisTests, FullBondingAnalysisOfTheScfInMemoryIsTheFiles)
{
	const std::filesystem::path d = job(water, 3, "");
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-fba", "-no_date"}), 0);
	ASSERT_TRUE(std::filesystem::exists(d / "m.owf.molden"));
	ASSERT_EQ(run_nos(d, {"-fba", "m.owf.molden", "-no_date"}), 0);
	for (const char* k : {"rgbi", "partition"}) {
		const std::string a = results(d / (std::string("m.") + k + "_log")), b = results(d / (std::string("m.owf.") + k + "_log"));
		EXPECT_GT(a.size(), 500u) << k;
		EXPECT_EQ(a, b) << k;
	}
	for (const char* k : {"m.qtaim_log", "m.eli_log", "m.nbo_log", "m.native.nbo.json"})
		EXPECT_TRUE(std::filesystem::exists(d / k)) << k;
	std::filesystem::remove_all(d);
}

TEST(OccAnalysisTests, OpenShellKeepsItsBetaDensity)
{
	const std::filesystem::path d = job("N 0 0 0\nO 0 0 1.15\n", 2, "multiplicity = 2\n");
	ASSERT_EQ(run_nos(d, {"-fba", "-occ", "m.toml", "-no_date"}), 0);
	EXPECT_TRUE(std::filesystem::exists(d / "m.nbo_log"));
	ASSERT_EQ(run_nos(d, {"-occ", "m.toml", "-npa", "-no_date"}), 0);
	std::filesystem::remove_all(d);
}

TEST(OccAnalysisDeathTest, TwoWavefunctionsAreRefused)
{
	const std::filesystem::path d = job(water, 3, "");
	const std::string w = (nos_test_repo_root() / "tests" / "TFVC" / "water.gbw").string();
	EXPECT_EXIT(run_nos(d, {"-wfn", w, "-occ", "m.toml", "-fba", "-no_date"}), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "");
	EXPECT_FALSE(std::filesystem::exists(d / "m.owf.molden"));
	std::filesystem::remove_all(d);
}
