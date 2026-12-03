#include "pch.h"
#include <gtest/gtest.h>

#include "core/NoSpherA2.h"
#include "core/tsc/scattering_factors.h"

#include <cmath>
#include <fstream>
#include <regex>
#include <sstream>

//The default subset of scripts/chemspace_sweep.py (tests/chemspace/cases, written by its subset command): one small case
//per stratum and every partition, the SCF through -occ, checked on the oracles that need no reference program - exit
//code, a finite table with a row per atom, the valence electron count, the charge sum and F(000) - never on time
namespace
{
	namespace fs = std::filesystem;

	struct chem_case
	{
		std::string id, partition, stratum;
		double valence = 0;
		int charge = 0, core = 0, acc = 2;
	};

	void PrintTo(const chem_case& c, std::ostream* os) { *os << c.id; }

	fs::path cases_dir() { return nos_test_repo_root() / "tests" / "chemspace" / "cases"; }

	std::vector<chem_case> chem_cases()
	{
		std::vector<chem_case> v;
		std::ifstream in(cases_dir() / "cases.txt");
		for (std::string line; std::getline(in, line);)
		{
			if (line.empty() || line[0] == '#') continue;
			std::stringstream s(line);
			chem_case c;
			if (s >> c.id >> c.partition >> c.valence >> c.charge >> c.core >> c.acc >> c.stratum)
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

	double cif_length(const std::string& cif, const char axis)
	{
		std::smatch m;
		EXPECT_TRUE(std::regex_search(cif, m, std::regex(std::string("_cell_length_") + axis + "\\s+([0-9.]+)")));
		return m.empty() ? 1.0 : std::stod(m[1].str());
	}
}

class ChemspaceTests : public ::testing::TestWithParam<chem_case> {};

TEST_P(ChemspaceTests, PassesTheReferenceFreeOracles)
{
	const chem_case& c = GetParam();
	const fs::path src = cases_dir() / c.id, dir = fs::temp_directory_path() / ("nos_chemspace_" + c.id + "_" +
		std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
	fs::create_directories(dir);
	for (const char* f : { "mol.xyz", "mol.toml", "mol.cif", "low.hkl" })
		fs::copy_file(src / f, dir / f);
	std::vector<std::string> args = { "NoSpherA2", "-occ", "mol.toml", "-cif", "mol.cif", "-hkl", "low.hkl", "-acc", std::to_string(c.acc), "-no_gpu", "-no_date" };
	if (c.core > 0) args.insert(args.end(), { "-ECP", "1" });
	const std::map<std::string, std::string> flag = { {"becke", "-Becke"}, {"tfvc", "-TFVC"}, {"mbis", "-mbis"}, {"embis", "-embis"} };
	if (flag.count(c.partition)) args.push_back(flag.at(c.partition));
	std::vector<char*> argv;
	for (std::string& a : args) argv.push_back(a.data());
	const fs::path previous = fs::current_path();
	fs::current_path(dir);
	const int rc = run_app(static_cast<int>(argv.size()), argv.data());
	fs::current_path(previous);
	const std::string log = text(dir / "NoSpherA2.log"), cif = text(dir / "mol.cif");
	int atoms = 0;
	std::ifstream(dir / "mol.xyz") >> atoms;
	ASSERT_EQ(rc, 0) << log.substr(log.size() > 2000 ? log.size() - 2000 : 0);
	ASSERT_TRUE(fs::exists(dir / "experimental.tscb"));
	const itsc_block table(dir / "experimental.tscb");
	std::error_code ec;
	fs::remove_all(dir, ec);
	ASSERT_EQ(table.scatterer_size(), atoms) << "a row per atom";
	int bad = 0;
	for (int a = 0; a < atoms; a++)
		for (const cdouble& f : table.get_sf_for_scatterer(a))
			bad += !std::isfinite(f.real()) || !std::isfinite(f.imag());
	EXPECT_EQ(bad, 0) << "non-finite form factors";
	//GridManager's total carries every ECP atom's core; the valence density is the rest
	std::smatch m;
	ASSERT_TRUE(std::regex_search(log, m, std::regex("Total number of electrons:\\s*\\n\\s*\\w+:\\s*([-0-9.eE+]+)")));
	const double total = std::stod(m[1].str());
	EXPECT_NEAR(total - c.core, c.valence, 1e-3) << "valence electrons";
	//printed to 1e-3, so the sum carries up to 5e-4 per atom of rounding
	const size_t t0 = log.rfind("Table of Charges in electrons");
	ASSERT_NE(t0, std::string::npos);
	std::stringstream rows(log.substr(t0));
	std::string line;
	std::getline(rows, line), std::getline(rows, line);
	double sum = 0;
	int n = 0;
	for (std::string label, q; std::getline(rows, line) && (std::stringstream(line) >> label >> q) && label != "Total"; n++)
		sum += std::stod(q);
	EXPECT_EQ(n, atoms);
	EXPECT_NEAR(sum, c.charge, 1e-3 + 5e-4 * n) << "charge sum";
	//F(000) = sum of f(0): the six lowest orders along each axis, Lagrange-extrapolated in s^2 to s = 0, against the
	//integrated valence density plus the ECP cores added after the transform (the def2 core corrections integrate to zero)
	const double L[3] = { cif_length(cif, 'a'), cif_length(cif, 'b'), cif_length(cif, 'c') };
	double f0 = 0;
	for (int ax = 0; ax < 3; ax++)
	{
		double x[6], y[6];
		for (int o = 1; o <= 6; o++)
		{
			y[o - 1] = 0, x[o - 1] = std::pow(o / (2 * L[ax]), 2);
			for (int r = 0; r < static_cast<int>(table.reflection_size()); r++)
			{
				const auto h = table.get_indices(r);
				if (h[ax] == o && h[(ax + 1) % 3] == 0 && h[(ax + 2) % 3] == 0)
					for (int a = 0; a < atoms; a++)
						y[o - 1] += table.get_sf_for_scatterer(a)[r].real();
			}
		}
		for (int i = 0; i < 6; i++)
		{
			double l = 1;
			for (int j = 0; j < 6; j++)
				if (j != i) l *= x[j] / (x[j] - x[i]);
			f0 += y[i] * l / 3;
		}
	}
	EXPECT_NEAR(f0, total, 1e-3) << "F(000)";
}

INSTANTIATE_TEST_SUITE_P(Default, ChemspaceTests, ::testing::ValuesIn(chem_cases()),
	[](const ::testing::TestParamInfo<chem_case>& info) {
		std::string n = "c" + info.param.id;
		for (char& ch : n)
			if (!std::isalnum(static_cast<unsigned char>(ch))) ch = '_';
		return n;
	});
