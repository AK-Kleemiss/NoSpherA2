//embedding = charges | self | salted of an -occ input: the field of the crystal around the central molecule
#include "pch.h"
#include <gtest/gtest.h>

#include "core/wfn/ccsd_density.h"
#include "core/base/convenience.h"
#include "core/wfn/wfn_class.h"
#include "core/wfn/wfn_dusk.h"
#include "core/wfn/basis_set.h"
#undef I

#include <sstream>

namespace
{
	const char* water = "3\n\nO 1.0 1.2 0.9\nH 1.76 1.79 0.9\nH 0.24 1.79 1.1\n";

	std::filesystem::path dir()
	{
		const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_embedding_" + std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()));
		std::filesystem::create_directories(d);
		return d;
	}

	void write(const std::string& name, const std::string& text) { std::ofstream(dir() / name) << text; }

	std::string cif(const double a, const double beta, const std::string& ops)
	{
		const std::string l = std::to_string(a);
		return "data_x\n_cell_length_a " + l + "\n_cell_length_b " + l + "\n_cell_length_c " + l + "\n_cell_angle_alpha 90\n_cell_angle_beta " + std::to_string(beta)
			+ "\n_cell_angle_gamma 90\nloop_\n_symmetry_equiv_pos_as_xyz\n" + ops + "\n";
	}

	std::string last_log;

	//runs <stem of xyz>.toml
	double energy(const std::string& keys, const std::string& xyz = "m.xyz", const std::string& basis = "def2-svp")
	{
		const std::string toml = std::filesystem::path(xyz).stem().string() + ".toml";
		write(toml, "threads = 2\n[scf]\ninput = \"" + (dir() / xyz).generic_string() + "\"\nmethod = \"hf\"\nbasis = \"" + basis + "\"\ndf-basis = \"def2-universal-jkfit\"\njk = \"ri\"\nguess = \"sad\"\nnosym = true\n" + keys);
		std::ostringstream log;
		wavefunction_from_toml(dir() / toml, 0, dir() / "scf.log", log);
		last_log = log.str();
		std::ifstream f(dir() / "scf.log");
		const std::string t((std::istreambuf_iterator<char>(f)), {});
		return std::stod(t.substr(t.rfind("E = ") + 4));
	}

	std::string crystal(const std::string& kind) { return "embedding = \"" + kind + "\"\nembedding_cif = \"" + (dir() / "m.cif").generic_string() + "\"\n"; }
}

//a polar P1 crystal against DUSK with every neighbour listed and the field 4 pi P / 3 put in by hand
TEST(CrystalEmbeddingTests, ChargesAreTheLatticeSumToTheTinFoilLimit)
{
	write("m.xyz", water);
	write("m.cif", cif(6.0, 90.0, "'x,y,z'"));
	write("q.txt", "-0.8\n0.4\n0.4\n");
	const double E = energy(crystal("charges") + "embedding_cutoff = 13\nembedding_charges = \"" + (dir() / "q.txt").generic_string() + "\"\n");
	const double q[3] = { -0.8, 0.4, 0.4 }, b = constants::ang2bohr(1.0), a = 6.0 * b;
	const std::vector<d3> x = { { 1.0 * b, 1.2 * b, 0.9 * b }, { 1.76 * b, 1.79 * b, 0.9 * b }, { 0.24 * b, 1.79 * b, 1.1 * b } };
	dusk::Input in = dusk_input({ 8, 1, 1 }, x, 0, 1, *BasisSetLibrary::get_basis_set("def2-svp"));
	in.options.method = "hf";
	in.options.jk = dusk::JKMethod::RI;
	in.aux_basis = dusk_basis(*BasisSetLibrary::get_basis_set("def2-universal-jkfit"), { 8, 1, 1 });
	in.options.verbosity = 0;
	dusk::SCF scf = dusk::make_scf(in);
	std::vector<bite::PointCharge> pc;
	for (int i = -2; i < 3; i++)
		for (int j = -2; j < 3; j++)
			for (int k = -2; k < 3; k++)
				for (int c = 0; c < 3 && i * i + j * j + k * k > 0 && i * i + j * j + k * k < 5; c++)
					pc.push_back({ q[c] * std::min(1.0, 2.0 - 12.0 * std::sqrt(i * i + j * j + k * k) / 13.0), { x[c][0] + i * a, x[c][1] + j * a, x[c][2] + k * a } });
	scf.add_perturbation(dusk::point_charges(scf, pc));
	d3 F{ 0, 0, 0 };
	for (int c = 0; c < 3; c++)
		for (int i = 0; i < 3; i++) F[i] += constants::FOUR_PI / 3.0 * q[c] * x[c][i] / (a * a * a);
	scf.add_perturbation(dusk::electric_field(scf, F));
	EXPECT_NEAR(E, scf.run().energy, 1e-6);
}

//the same crystal with every neighbour as a fitted density and as multipoles, in a group with rotations, glide planes and inversion
TEST(CrystalEmbeddingTests, DensitiesAndMultipolesAgreeAtDistance)
{
	write("m.xyz", "3\n\nO 3.0 3.1 2.8\nH 3.76 3.69 2.8\nH 2.24 3.69 3.0\n");
	write("m.cif", cif(12.0, 100.0, "'x, y, z'\n'-x, y+1/2, -z+1/2'\n'-x, -y, -z'\n'x, -y-1/2, z-1/2'"));
	const double iso = energy(""), close = energy(crystal("self") + "embedding_radius = 11\n"), distant = energy(crystal("self") + "embedding_radius = 0\n");
	EXPECT_GT(std::abs(close - iso), 1e-5);
	EXPECT_NEAR(close, distant, 0.05 * std::abs(iso - close));
}

//half a molecule on a mirror plane is refused, the whole one runs: its images coincide and count once
TEST(CrystalEmbeddingTests, NeedsTheWholeAsymmetricUnit)
{
	write("m.xyz", "3\n\nO 0.0 1.2 0.9\nH 0.76 1.79 0.9\nH -0.76 1.79 0.9\n");
	write("m.cif", cif(5.0, 90.0, "'x,y,z'\n'-x,y,z'"));
	write("p1.cif", cif(5.0, 90.0, "'x,y,z'"));
	const std::string k = crystal("self");
	const double E = energy(k);
	EXPECT_NEAR(E, energy("embedding = \"self\"\nembedding_cif = \"" + (dir() / "p1.cif").generic_string() + "\"\n"), 1e-6);
	EXPECT_EXIT(energy(k + "charge = 1\nmultiplicity = 2\n"), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), ".*");
}

//SALTED neighbours of cysteine bind about as much as those with the density of the SCF
TEST(CrystalEmbeddingTests, SaltedNeighbours)
{
	const std::filesystem::path root = nos_test_repo_root() / "tests" / "SALTED";
	std::filesystem::copy_file(root / "test_cysteine.xyz", dir() / "cys.xyz", std::filesystem::copy_options::overwrite_existing);
	const std::string c = "embedding_radius = 4\nembedding_response = 0\nembedding_cif = \"" + (root / "test_cysteine.cif").generic_string() + "\"\n";
	const double iso = energy("", "cys.xyz", "sto-3g"), salted = energy("embedding = \"salted\"\n" + c + "embedding_model = \"" + (root / "Model").generic_string() + "\"\n", "cys.xyz", "sto-3g"), self = energy("embedding = \"self\"\n" + c, "cys.xyz", "sto-3g");
	EXPECT_NEAR(salted - iso, 2.0 * (self - iso), 0.3 * (iso - salted));
}

//the density a run leaves for the next one: a fixed point of the self-consistent crystal, refused by other atoms
TEST(CrystalEmbeddingTests, CyclesTakeTheLastDensity)
{
	write("m.xyz", water);
	write("m.cif", cif(5.0, 90.0, "'x,y,z'"));
	std::filesystem::remove(dir() / "m.owf.tshb");
	const std::string k = crystal("self") + "embedding_cycle = true\n";
	energy(k);
	EXPECT_EQ(last_log.find("previous cycle"), std::string::npos);
	const double second = energy(k);
	EXPECT_NE(last_log.find("previous cycle"), std::string::npos);
	EXPECT_NEAR(energy(k), second, 2e-6);
	write("m.xyz", "3\n\nH 1.76 1.79 0.9\nO 1.0 1.2 0.9\nH 0.24 1.79 1.1\n");
	energy(k);
	EXPECT_NE(last_log.find("other atoms"), std::string::npos);
}

//two molecules in the asymmetric unit, each in an SCF of its own in the density of the other: the same crystal as with both in one
TEST(CrystalEmbeddingTests, PartnersMakeTheSameCrystal)
{
	const std::string a = "O 1.0 1.2 0.9\nH 1.76 1.79 0.9\nH 0.24 1.79 1.1\n", b = "O 1.1 1.2 5.0\nH 1.1 0.6 5.75\nH 1.1 2.0 5.55\n";
	write("a.xyz", "3\n\n" + a), write("b.xyz", "3\n\n" + b), write("m.xyz", "6\n\n" + a + b);
	write("m.cif", cif(8.0, 90.0, "'x,y,z'\n'-x,y+1/2,-z'"));
	for (const char* f : { "a", "b", "m" }) std::filesystem::remove(dir() / (std::string(f) + ".owf.tshb"));
	const std::string k = crystal("salted") + "embedding_cycle = true\nembedding_repulsion = 0\nembedding_model = \"" + (nos_test_repo_root() / "tests" / "SALTED" / "Model").generic_string() + "\"\n";
	const auto others = [](const std::string& f) { return "embedding_partners = \"" + (dir() / f).generic_string() + "\"\n"; };
	double A = 0.0, B = 0.0;
	for (int i = 0; i < 4; i++) A = energy(k + others("b.xyz"), "a.xyz"), B = energy(k + others("a.xyz"), "b.xyz");
	const double iso = energy("", "a.xyz") + energy("", "b.xyz"), last = A + B;
	const double pair = energy("embedding = \"self\"\nembedding_repulsion = 0\nembedding_cif = \"" + (dir() / "m.cif").generic_string() + "\"\n");
	//the field of the partner acts in both SCFs: twice the interaction, as U = (D V + E_nuc) / 2 counts it once
	EXPECT_LT(pair, iso - 1e-3);
	EXPECT_NEAR(last - iso, 2.0 * (pair - iso), 0.15 * (iso - pair));
}

//the dipoles the crystal induces bring the first SCF on a prediction closer to the converged cycles
TEST(CrystalEmbeddingTests, InducedDipolesShortenTheCycles)
{
	write("m.xyz", water);
	write("m.cif", cif(4.6, 90.0, "'x,y,z'"));
	std::filesystem::remove(dir() / "m.owf.tshb");
	const std::string k = crystal("salted") + "embedding_model = \"" + (nos_test_repo_root() / "tests" / "SALTED" / "Model").generic_string() + "\"\n";
	const double bare = energy(k + "embedding_response = 0\n"), induced = energy(k);
	double last = 0.0;
	for (int i = 0; i < 5; i++) last = energy(k + "embedding_cycle = true\n");
	EXPECT_LT(std::abs(induced - last), 0.7 * std::abs(bare - last));
}

//N2 on an inversion centre with one of its two hydrogen-bonded waters: the fitted density is not that of a neutral asymmetric unit, its use in the crystal is
TEST(CrystalEmbeddingTests, PartlyGrownMoleculesStayNeutral)
{
	write("m.xyz", "5\n\nN 0.55 0.0 0.0\nN -0.55 0.0 0.0\nO 3.4 0.3 0.2\nH 2.5 0.1 0.1\nH 3.9 0.1 -0.6\n");
	write("m.cif", cif(8.0, 90.0, "'x,y,z'\n'-x,-y,-z'"));
	std::filesystem::remove(dir() / "m.owf.tshb");
	const std::string k = crystal("self") + "embedding_cycle = true\n";
	energy(k);
	double last = 0.0;
	for (int i = 0; i < 6; i++) last = energy(k);
	EXPECT_NE(last_log.find("previous cycle"), std::string::npos);
	EXPECT_NEAR(energy(k), last, 1e-5);
}
