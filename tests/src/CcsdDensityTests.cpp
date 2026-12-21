//CCSD densities from both sources NoSpherA2 reads: DUSK's CCSD with the Lambda-equation density (dusk::cc, the -occ
//driver in ccsd_density.cpp) and ORCA's unrelaxed CCSD natural orbitals (.mdci.nat). Water cc-pVDZ, all electrons, the
//geometry of tests/ccsd_water/water_ccsd.inp. References: PySCF RHF 1e-12, CCSD 1e-11, ccsd_lambda 1e-10, make_rdm1; for
//CCSD(T) ccsd_t, ccsd_t_lambda_slow 1e-10 and ccsd_t_rdm_slow in its response form (for_grad=True).
#include "pch.h"
#include <gtest/gtest.h>

#include "core/wfn/ccsd_density.h"
#include "core/base/convenience.h"
#include "core/wfn/basis_set.h"
#include "core/wfn/wfn_class.h"
#include "core/wfn/wfn_dusk.h"
#include "core/xcw/dusk_scf.h"
#include "core/base/dense_la.h"
#include <dusk/cc.hpp>
#include <dusk/mp2.hpp>
#include <dusk/mpn.hpp>
#undef I

#include <algorithm>
#include <array>
#include <sstream>

namespace
{
	constexpr double ref_e_corr = -0.2133274269;
	constexpr std::array<double, 24> ref_occ{
		1.999916791935, 1.984591127484, 1.973055495266, 1.966977132722, 1.964441817473, 0.026576000090,
		0.024606534618, 0.016958989231, 0.011482604142, 0.005877291267, 0.005610198708, 0.005102431406,
		0.004501850550, 0.004391650529, 0.001153986147, 0.001135571676, 0.000733257552, 0.000666305288,
		0.000595994224, 0.000541860862, 0.000498173499, 0.000488628631, 0.000056697599, 0.000039609101};
	constexpr double ref_e_t = -0.0030587074;  //ORCA 6.1.0 on the same job: -0.003058698
	constexpr std::array<double, 24> ref_t_occ{
		1.999915560472, 1.984126920375, 1.971987096386, 1.965109636192, 1.962228897254, 0.028145280442,
		0.025910267256, 0.017475185700, 0.011824173422, 0.006209180127, 0.005911724793, 0.005345731873,
		0.004639591047, 0.004522823917, 0.001290017319, 0.001240118379, 0.000812346188, 0.000788191094,
		0.000716511774, 0.000597192399, 0.000545450072, 0.000541000350, 0.000069385498, 0.000047717671};

	std::filesystem::path water_dir()
	{
		return nos_test_repo_root() / "tests" / "ccsd_water";
	}

	struct water_hf
	{
		dusk::Input in;
		dusk::SCF scf;
		dusk::Result r;
	};

	//the -occ path's SCF thresholds are looser than the references; the tests pin the Lambda code, not the SCF
	water_hf &tight_rhf()
	{
		static water_hf w = [] {
			const dusk::Molecule mol = dusk::read_xyz(water_dir() / "water.xyz");
			ivec Z;
			std::vector<d3> pos;
			for (int a = 0; a < static_cast<int>(mol.atoms.size()); a++)
			{
				Z.push_back(mol.atoms[a].Z);
				pos.push_back(mol.atoms[a].position);
			}
			dusk::Input in = dusk_input(Z, pos, 0, 1, *BasisSetLibrary::get_basis_set("cc-pvdz"));
			in.options.reference = dusk::Reference::Restricted;
			in.options.verbosity = 0;
			in.options.convergence.energy = 1e-12;
			in.options.convergence.commutator = 1e-9;
			in.options.convergence.gradient = 1e-8;
			in.options.convergence.density_rms = 1e-10;
			in.options.convergence.density_max = 1e-9;
			dusk::SCF scf = dusk::make_scf(in);
			dusk::Result r = scf.run();
			return water_hf{ std::move(in), std::move(scf), std::move(r) };
		}();
		return w;
	}

	//CCSD with (T) energy; the density is the CCSD one either way
	const dusk::CCResult &dusk_ccsd()
	{
		static const dusk::CCResult result = [] {
			water_hf &w = tight_rhf();
			dusk::CCOptions co;
			co.frozen_core = 0;
			co.triples = true;
			return dusk::cc(w.scf, w.r, co);
		}();
		return result;
	}

	//eigenvalues of S P S against S, P the total density: the natural occupations, descending
	vec natural_occupations(const std::array<dusk::Matrix, 2> &D)
	{
		const dusk::Matrix& Sd = tight_rhf().scf.overlap();
		const size_t n = Sd.rows;
		dMatrix2 S(n, n), P(n, n);
		std::copy(Sd.data(), Sd.data() + Sd.size(), S.data());
		for (size_t i = 0; i < n * n; i++) P.data()[i] = D[0].data()[i] + D[1].data()[i];
		const dMatrix2 SPS = la::mm(S, la::mm(P, S));
		vec A(SPS.data(), SPS.data() + SPS.size()), B(S.data(), S.data() + S.size()), occ(n);
		EXPECT_TRUE(try_make_generalized_Eigenvalues(A, B, occ));
		std::sort(occ.rbegin(), occ.rend());
		return occ;
	}

	//the natural orbitals of a correlated density through the -occ driver
	WFN from_toml(const std::filesystem::path &toml)
	{
		std::ostringstream log;
		return wavefunction_from_toml(toml, 0, std::filesystem::temp_directory_path() / ("nos_" + toml.stem().string() + "_scf.log"), log);
	}

	std::filesystem::path orca_nat()
	{
		return water_dir() / "water_ccsd.mdci.nat";
	}

	//a water cc-pVDZ -occ input in the temp directory, all electrons correlated
	std::filesystem::path water_toml(const std::string &name, const std::string &method, const std::string &extra)
	{
		const std::filesystem::path tmp = std::filesystem::temp_directory_path() / "nos_ccsd_tomls";
		std::filesystem::create_directories(tmp);
		const std::filesystem::path f = tmp / (name + ".toml");
		std::ofstream(f) << "[scf]\ninput = \"" << (water_dir() / "water.xyz").generic_string() << "\"\nmethod = \"" << method
			<< "\"\nbasis = \"cc-pvdz\"\nccsd_frozen_core = 0\n" << extra;
		return f;
	}

	//largest |rho_a / rho_b - 1| at nine points around the atoms of b
	double density_deviation(const WFN &a, const WFN &b)
	{
		double dev = 0.0;
		for (unsigned at = 0; at < static_cast<unsigned>(b.get_ncen()); at++)
			for (const d3 &shift : { d3{ 0.02, 0.0, 0.03 }, d3{ 0.6, 0.0, 0.3 }, d3{ 0.0, 0.4, -0.4 } })
			{
				const d3 p{ b.get_atom_coordinate(at, 0) + shift[0], b.get_atom_coordinate(at, 1) + shift[1], b.get_atom_coordinate(at, 2) + shift[2] };
				dev = std::max(dev, std::abs(a.compute_dens(p) / b.compute_dens(p) - 1.0));
			}
		return dev;
	}
}

//the amplitudes of the Lambda equations are not exposed by dusk::cc, so only energy and density are pinned
TEST(CcsdDensity, DuskLambdaDensityMatchesPyscf)
{
	ASSERT_TRUE(tight_rhf().r.converged);
	const dusk::CCResult &r = dusk_ccsd();
	EXPECT_NEAR(r.e_ccsd_corr, ref_e_corr, 1e-8);
	const vec occ = natural_occupations(r.D);
	ASSERT_EQ(occ.size(), ref_occ.size());
	double sum = 0.0;
	for (size_t k = 0; k < ref_occ.size(); k++)
	{
		EXPECT_NEAR(occ[k], ref_occ[k], 1e-8) << "natural orbital " << k;
		sum += occ[k];
	}
	EXPECT_NEAR(sum, 10.0, 1e-10);
}

//.nat goes to the gbw reader, and the occupations it hands on are ORCA's CCSD ones, not the 2/0 of the reference
TEST(CcsdDensity, OrcaNaturalOrbitalsCarryTheCcsdOccupations)
{
	if (!std::filesystem::exists(orca_nat())) GTEST_SKIP() << "fixture missing: " << orca_nat().string();
	const WFN orca(orca_nat());
	ASSERT_EQ(orca.get_nmo(), static_cast<int>(ref_occ.size()));
	std::vector<double> occ;
	for (int i = 0; i < orca.get_nmo(); i++) occ.push_back(orca.get_MO_occ(i));
	std::sort(occ.rbegin(), occ.rend());
	double sum = 0.0;
	for (size_t k = 0; k < ref_occ.size(); k++)
	{
		EXPECT_NEAR(occ[k], ref_occ[k], 1e-6) << "natural orbital " << k;
		sum += occ[k];
	}
	EXPECT_NEAR(sum, 10.0, 1e-6);
}

//ORCA's property file says which density a .mdci.nat holds; a CCSD(T) run's is MDCI(SD), and the log must say so
TEST(CcsdDensity, OrcaTriplesRunIsReportedAsCcsdDensity)
{
	if (!std::filesystem::exists(orca_nat())) GTEST_SKIP() << "fixture missing: " << orca_nat().string();
	const std::filesystem::path dir = std::filesystem::temp_directory_path() / "nos_mdci_density_label";
	std::filesystem::create_directories(dir);
	std::filesystem::copy_file(orca_nat(), dir / "w.mdci.nat", std::filesystem::copy_options::overwrite_existing);
	const auto read_with = [&](const std::string &energy_method) {
		std::ofstream(dir / "w.property.txt") << "   &Method [&Type \"String\"] \"" << energy_method << "\"\n"
			<< "   &Method [&Type \"String\"] \"MDCI(SD)\"\n   &Level [&Type \"String\"] \"Unrelaxed density\"\n";
		WFN wfn;
		std::ostringstream log;
		wfn.read_known_wavefunction_format(dir / "w.mdci.nat", log);
		return log.str();
	};
	const std::string ccsd = read_with("MDCI(SD)"), ccsd_t = read_with("MDCI(SD(T))");
	EXPECT_NE(ccsd.find("ORCA density in w.mdci.nat: MDCI(SD), Unrelaxed density"), std::string::npos) << ccsd;
	EXPECT_EQ(ccsd.find("WARNING"), std::string::npos) << ccsd;
	EXPECT_NE(ccsd_t.find("without (T)"), std::string::npos) << ccsd_t;
	std::filesystem::remove_all(dir);
}

//the two independent CCSD implementations must give one density, and that density must not be the HF one
TEST(CcsdDensity, DuskAndOrcaGiveTheSameDensity)
{
	if (!std::filesystem::exists(orca_nat())) GTEST_SKIP() << "fixture missing: " << orca_nat().string();
	const WFN dusk_wfn(from_toml(water_dir() / "water_ccsd.toml")), orca(orca_nat()), hf(wfn_from_dusk(tight_rhf().r, tight_rhf().in));
	ASSERT_EQ(dusk_wfn.get_ncen(), 3);
	for (unsigned a = 0; a < 3; a++)
		for (unsigned x = 0; x < 3; x++)
			ASSERT_NEAR(dusk_wfn.get_atom_coordinate(a, x), orca.get_atom_coordinate(a, x), 1e-5);

	auto at = [&](const unsigned a, const double dx, const double dy, const double dz) {
		return d3{ orca.get_atom_coordinate(a, 0) + dx, orca.get_atom_coordinate(a, 1) + dy, orca.get_atom_coordinate(a, 2) + dz };
	};
	std::vector<d3> points{ at(0, 0.02, 0.0, 0.03), at(0, 0.6, 0.0, 0.3), at(0, 0.0, 0.0, 1.5), at(1, 0.0, 0.05, 0.1), at(2, 0.0, -0.4, 0.4) };
	points.push_back(d3{ 0.5 * (points[0][0] + points[3][0]), 0.5 * (points[0][1] + points[3][1]), 0.5 * (points[0][2] + points[3][2]) });
	double hf_dev = 0.0;
	for (const d3 &p : points)
	{
		const double rho = orca.compute_dens(p);
		EXPECT_NEAR(dusk_wfn.compute_dens(p) / rho, 1.0, 1e-5) << "at " << p[0] << " " << p[1] << " " << p[2];
		hf_dev = std::max(hf_dev, std::abs(hf.compute_dens(p) / rho - 1.0));
	}
	EXPECT_GT(hf_dev, 1e-3);
}

//E(T) against PySCF's and ORCA's (T)
TEST(CcsdDensity, DuskTriplesEnergyMatchesPyscf)
{
	const dusk::CCResult &r = dusk_ccsd();
	EXPECT_NEAR(r.e_ccsd_corr, ref_e_corr, 1e-8);
	EXPECT_NEAR(r.e_triples, ref_e_t, 1e-9);
}

//the CCSD(T) density of -occ is DUSK's triples_density, the derivative of the orbital-invariant (T) (DUSK #46): PySCF's
//ccsd_t_rdm_slow with for_grad=True (ref_t_occ) and ORCA AutoCI's density. triples_semicanonical = false is the canonical
//formula's (for_grad=False, DUSK before #46), which misses the occupied-occupied and virtual-virtual (T) blocks: 1.1e-4
//off in the occupations
TEST(CcsdDensity, DuskTriplesDensityMatchesPyscfAndOrca)
{
	water_hf &w = tight_rhf();
	dusk::CCOptions co;
	co.frozen_core = 0;
	co.triples_density = true;
	const vec occ = natural_occupations(dusk::cc(w.scf, w.r, co).D);
	ASSERT_EQ(occ.size(), ref_t_occ.size());
	double sum = 0.0;
	for (size_t k = 0; k < ref_t_occ.size(); k++)
	{
		EXPECT_NEAR(occ[k], ref_t_occ[k], 1e-8) << "natural orbital " << k;
		sum += occ[k];
	}
	EXPECT_NEAR(sum, 10.0, 1e-10);
	co.triples_semicanonical = false;
	const vec canonical = natural_occupations(dusk::cc(w.scf, w.r, co).D);
	double dev = 0.0;
	for (size_t k = 0; k < ref_t_occ.size(); k++) dev = std::max(dev, std::abs(canonical[k] - ref_t_occ[k]));
	EXPECT_GT(dev, 5e-5);
	const std::filesystem::path json = water_dir() / "water_ccsdt_autoci.json";
	if (!std::filesystem::exists(json)) GTEST_SKIP() << "fixture missing: " << json.string();
	WFN orca;
	std::ostringstream log;
	ASSERT_TRUE(orca.read_orca_json_density(json, log));
	EXPECT_LT(density_deviation(from_toml(water_dir() / "water_ccsdt.toml"), orca), 1e-5);
}

//ORCA's CCSD(T) density is AutoCI's unrelaxed one (MDCI keeps the CCSD density), exported by orca_2json and read as
//natural orbitals of the job's gbw: PySCF's CCSD(T) occupations to ORCA's STol 1e-5, and a density away from the CCSD one
TEST(CcsdDensity, OrcaAutociTriplesDensityIsNotTheCcsdOne)
{
	const std::filesystem::path json = water_dir() / "water_ccsdt_autoci.json";
	if (!std::filesystem::exists(json)) GTEST_SKIP() << "fixture missing: " << json.string();
	WFN orca;
	std::ostringstream log;
	ASSERT_TRUE(orca.read_orca_json_density(json, log));
	EXPECT_NE(log.str().find("ORCA density autocipur"), std::string::npos) << log.str();
	ASSERT_EQ(orca.get_nmo(), static_cast<int>(ref_t_occ.size()));
	std::vector<double> occ;
	for (int i = 0; i < orca.get_nmo(); i++) occ.push_back(orca.get_MO_occ(i));
	std::sort(occ.rbegin(), occ.rend());
	for (size_t k = 0; k < ref_t_occ.size(); k++) EXPECT_NEAR(occ[k], ref_t_occ[k], 2e-6) << "natural orbital " << k;
	const WFN dusk_ccsd_wfn(from_toml(water_dir() / "water_ccsd.toml"));
	double ccsd_dev = 0.0;
	for (unsigned a = 0; a < 3; a++)
		for (const d3 &shift : { d3{ 0.02, 0.0, 0.03 }, d3{ 0.6, 0.0, 0.3 }, d3{ 0.0, 0.4, -0.4 } })
		{
			const d3 p{ orca.get_atom_coordinate(a, 0) + shift[0], orca.get_atom_coordinate(a, 1) + shift[1], orca.get_atom_coordinate(a, 2) + shift[2] };
			ccsd_dev = std::max(ccsd_dev, std::abs(dusk_ccsd_wfn.compute_dens(p) / orca.compute_dens(p) - 1.0));
		}
	EXPECT_GT(ccsd_dev, 1e-4);
}

//relaxed MP2 (Z-vector) density against ORCA 6.1.0's relaxed MP2 of the same job (water_mp2.inp, NoRI, Z_Tol 1e-9);
//with the 1s frozen its occupation rises above 2, as in ORCA
TEST(CcsdDensity, DuskRelaxedMp2DensityMatchesOrca)
{
	constexpr std::array<double, 24> ref_mp2_occ{
		1.99990672, 1.98705192, 1.97412587, 1.97059053, 1.96862196, 0.02309666, 0.02088708, 0.01730897,
		0.01033580, 0.00549425, 0.00515392, 0.00470589, 0.00410811, 0.00400362, 0.00092385, 0.00086708,
		0.00061265, 0.00051036, 0.00045376, 0.00045212, 0.00037840, 0.00034817, 0.00003161, 0.00003068};
	water_hf &w = tight_rhf();
	dusk::MP2Options mo;
	mo.frozen_core = 0;
	const dusk::MP2Result r = dusk::mp2(w.scf, w.r, mo);
	EXPECT_NEAR(r.e_corr, -0.204003541, 1e-7);
	const vec occ = natural_occupations(r.D_relaxed);
	ASSERT_EQ(occ.size(), ref_mp2_occ.size());
	double sum = 0.0;
	for (size_t k = 0; k < ref_mp2_occ.size(); k++)
	{
		EXPECT_NEAR(occ[k], ref_mp2_occ[k], 1e-6) << "natural orbital " << k;
		sum += occ[k];
	}
	EXPECT_NEAR(sum, 10.0, 1e-10);
	mo.frozen_core = 1;
	const dusk::MP2Result f = dusk::mp2(w.scf, w.r, mo);
	EXPECT_NEAR(f.e_corr, -0.201665956, 1e-7);
	const vec focc = natural_occupations(f.D_relaxed);
	EXPECT_NEAR(focc[0], 2.00000262, 1e-6);
	EXPECT_GT(focc[0], 2.0);
}

//.mp2nat goes to the gbw reader, the log names it from water_mp2.property.txt, and it is DUSK's relaxed MP2 density
TEST(CcsdDensity, OrcaMp2NatMatchesDuskRelaxedMp2)
{
	const std::filesystem::path nat = water_dir() / "water_mp2.mp2nat";
	if (!std::filesystem::exists(nat)) GTEST_SKIP() << "fixture missing: " << nat.string();
	WFN orca;
	std::ostringstream log;
	orca.read_known_wavefunction_format(nat, log);
	EXPECT_NE(log.str().find("ORCA density in water_mp2.mp2nat: MP2, Relaxed density"), std::string::npos) << log.str();
	EXPECT_EQ(log.str().find("WARNING"), std::string::npos) << log.str();
	const WFN dusk_wfn(from_toml(water_dir() / "water_mp2.toml")), hf(wfn_from_dusk(tight_rhf().r, tight_rhf().in));
	double hf_dev = 0.0;
	for (unsigned a = 0; a < 3; a++)
		for (const d3 &shift : { d3{ 0.02, 0.0, 0.03 }, d3{ 0.6, 0.0, 0.3 }, d3{ 0.0, 0.4, -0.4 } })
		{
			const d3 p{ orca.get_atom_coordinate(a, 0) + shift[0], orca.get_atom_coordinate(a, 1) + shift[1], orca.get_atom_coordinate(a, 2) + shift[2] };
			const double rho = orca.compute_dens(p);
			EXPECT_NEAR(dusk_wfn.compute_dens(p) / rho, 1.0, 1e-5) << "atom " << a;
			hf_dev = std::max(hf_dev, std::abs(hf.compute_dens(p) / rho - 1.0));
		}
	EXPECT_GT(hf_dev, 1e-3);
}

//ri-mp2 through -occ: DUSK's RI-MP2 relaxed density (fitted MP2 integrals in the df-basis, exact SCF and Z-vector), close
//to the exact relaxed MP2 density (the fitting error) but not equal to it; without a df-basis it is refused
TEST(CcsdDensity, RiMp2RelaxedDensityThroughOcc)
{
	const auto toml = [](const std::string &name, const std::string &method, const std::string &df) {
		const std::filesystem::path tmp = std::filesystem::temp_directory_path() / "nos_ccsd_tomls";
		std::filesystem::create_directories(tmp);
		const std::filesystem::path f = tmp / (name + ".toml");
		std::ofstream(f) << "[scf]\ninput = \"" << (water_dir() / "water.xyz").generic_string() << "\"\nmethod = \"" << method
			<< "\"\nbasis = \"def2-svp\"\nccsd_frozen_core = 1\n" << (df.empty() ? std::string() : "df-basis = \"" + df + "\"\n");
		return f;
	};
	std::ostringstream log;
	const WFN ri(wavefunction_from_toml(toml("ri_mp2_svp", "ri-mp2", "def2-svp-rifit"), 0, std::filesystem::temp_directory_path() / "nos_ri_mp2_svp_scf.log", log));
	EXPECT_NE(log.str().find("RI-MP2 with def2-svp-rifit"), std::string::npos) << log.str();
	{	//the SCF stays exact: its log names no RI
		std::ifstream scf_log(std::filesystem::temp_directory_path() / "nos_ri_mp2_svp_scf.log");
		const std::string text((std::istreambuf_iterator<char>(scf_log)), std::istreambuf_iterator<char>());
		EXPECT_NE(text.find("DUSK SCF of"), std::string::npos) << text;
		EXPECT_EQ(text.find("RI with"), std::string::npos) << text;
	}
	const WFN exact(from_toml(toml("mp2_svp", "mp2", "")));
	const double dev = density_deviation(ri, exact);
	EXPECT_LT(dev, 1e-3);
	EXPECT_GT(dev, 1e-9);
	EXPECT_EXIT(wavefunction_from_toml(toml("ri_mp2_nodf", "ri-mp2", ""), 0, std::filesystem::temp_directory_path() / "nos_ri_mp2_nodf_scf.log", std::cerr),
		::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "df-basis");
	//DF-CCSD itself is supported since the DF-CCSD patch; the (T) correction is still refused when fitted
	EXPECT_EXIT(wavefunction_from_toml(toml("df_ccsd_t", "df-ccsd(t)", "def2-svp-rifit"), 0, std::filesystem::temp_directory_path() / "nos_df_ccsd_t_scf.log", std::cerr),
		::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "needs density-fitted correlation");
}

//ORCA AutoCI's unrelaxed MP4 density (water_mp4_autoci.inp; that job's MOs are bit-identical to water_ccsdt_autoci's,
//so its gbw serves the MP4 json too) against the MP4 density of -occ; MP4(SDQ) is another density
TEST(CcsdDensity, DuskMp4DensityMatchesOrcaAutoci)
{
	water_hf &w = tight_rhf();
	dusk::MPnOptions po;
	po.method = dusk::MPnMethod::MP4;
	po.density = false;
	EXPECT_NEAR(dusk::mpn(w.scf, w.r, po).e_corr, -0.204003540949 - 0.006789427245 - 0.005233365840, 1e-7);
	const std::filesystem::path dir = water_dir(), json = dir / "water_mp4_autoci.json";
	if (!std::filesystem::exists(json)) GTEST_SKIP() << "fixture missing: " << json.string();
	const std::filesystem::path tmp = std::filesystem::temp_directory_path() / "nos_mp4_autoci";
	std::filesystem::create_directories(tmp);
	std::filesystem::copy_file(json, tmp / json.filename(), std::filesystem::copy_options::overwrite_existing);
	std::filesystem::copy_file(dir / "water_ccsdt_autoci.gbw", tmp / "water_mp4_autoci.gbw", std::filesystem::copy_options::overwrite_existing);
	WFN orca;
	std::ostringstream log;
	ASSERT_TRUE(orca.read_orca_json_density(tmp / json.filename(), log));
	EXPECT_EQ(orca.get_nmo(), 24);
	std::filesystem::remove_all(tmp);
	EXPECT_LT(density_deviation(from_toml(water_dir() / "water_mp4.toml"), orca), 1e-5);
	EXPECT_GT(density_deviation(from_toml(water_toml("mp4sdq", "mp4(sdq)", "")), orca), 1e-4);
}

//local CCSD keeping every LNO is canonical CCSD; the orbital-relaxed CCSD density is another one
TEST(CcsdDensity, LocalAndRelaxedCcsdDensities)
{
	const WFN canonical = from_toml(water_toml("canonical", "ccsd", ""));
	EXPECT_LT(density_deviation(from_toml(water_toml("local", "ccsd", "ccsd_local = true\nlno_threshold = 0\n")), canonical), 1e-8);
	std::ostringstream log;
	const WFN relaxed = wavefunction_from_toml(water_toml("relaxed", "ccsd", "ccsd_density = \"relaxed\"\n"), 0, std::filesystem::temp_directory_path() / "nos_relaxed_scf.log", log);
	EXPECT_NE(log.str().find("CCSD density (orbital-relaxed"), std::string::npos) << log.str();
	EXPECT_GT(density_deviation(relaxed, canonical), 1e-5);
}

//DF-CCSD (ccsd_backend = "df", or method = "df-ccsd"): every correlation integral fitted, the default fitting basis DUSK's
//AutoAux; its unrelaxed density is close to the exact-integral one but not equal (the fitting error), and a named df-basis
//replaces the default
TEST(CcsdDensity, FittedCcsdDensity)
{
	const WFN canonical = from_toml(water_toml("canonical", "ccsd", ""));
	std::ostringstream log;
	const WFN fitted = wavefunction_from_toml(water_toml("df_backend", "ccsd", "ccsd_backend = \"df\"\n"), 0, std::filesystem::temp_directory_path() / "nos_df_ccsd_scf.log", log);
	EXPECT_NE(log.str().find("CCSD density (unrelaxed, Lambda equations), density-fitted with AutoAux"), std::string::npos) << log.str();
	const double dev = density_deviation(fitted, canonical);
	EXPECT_LT(dev, 1e-3);
	EXPECT_GT(dev, 1e-9);
	EXPECT_NEAR(fitted.get_total_energy(), canonical.get_total_energy(), 1e-3);
	EXPECT_LT(density_deviation(from_toml(water_toml("df_method", "df-ccsd", "")), fitted), 1e-10);
	std::ostringstream named_log;
	const WFN named = wavefunction_from_toml(water_toml("df_named", "ccsd", "ccsd_backend = \"df\"\ndf-basis = \"def2-tzvp-rifit\"\n"), 0, std::filesystem::temp_directory_path() / "nos_df_ccsd_named_scf.log", named_log);
	EXPECT_NE(named_log.str().find("density-fitted with def2-tzvp-rifit"), std::string::npos) << named_log.str();
	EXPECT_LT(density_deviation(named, canonical), 1e-3);
	EXPECT_GT(density_deviation(named, fitted), 1e-9);
}

//HI def2-SVP: DUSK's def2 ECP on iodine gives ORCA 6.1's RHF energy, its 28 core electrons are the atom's ECP core, and the
//written fchk reads back as the same ECP wavefunction
TEST(CcsdDensity, EcpCoresReachTheWavefunction)
{
	const std::filesystem::path dir = nos_test_repo_root() / "tests" / "hi_occ", tmp = std::filesystem::temp_directory_path() / "nos_hi_ecp";
	std::filesystem::create_directories(tmp);
	std::filesystem::copy_file(dir / "hi.toml", tmp / "hi.toml", std::filesystem::copy_options::overwrite_existing);
	std::filesystem::copy_file(dir / "hi.xyz", tmp / "hi.xyz", std::filesystem::copy_options::overwrite_existing);
	const std::filesystem::path old_cwd = std::filesystem::current_path();
	std::filesystem::current_path(tmp);
	const WFN hi = from_toml(tmp / "hi.toml");
	std::filesystem::current_path(old_cwd);
	EXPECT_NEAR(hi.get_total_energy(), -297.231531663263, 1e-7);
	EXPECT_TRUE(hi.get_has_ECPs());
	EXPECT_EQ(hi.get_nr_ECP_electrons(), 28u);
	EXPECT_EQ(hi.get_nr_electrons(), 54u);
	const WFN back(tmp / "hi.owf.fchk");
	EXPECT_EQ(back.get_nr_ECP_electrons(), 28u);
	EXPECT_LT(density_deviation(back, hi), 1e-6);
	std::filesystem::remove_all(tmp);
}

//local CCSD needs a closed shell and is CCSD only; a relaxed density is for canonical CC; DF-CCSD is unrelaxed CCSD only
TEST(CcsdDensityDeathTest, CorrelatedDensitiesDuskLacksAreRefused)
{
	const std::filesystem::path log = std::filesystem::temp_directory_path() / "nos_ccsd_refusals_scf.log";
	EXPECT_EXIT(wavefunction_from_toml(water_toml("local_mp2", "mp2", "ccsd_local = true\n"), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "has none");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("local_uhf", "ccsd", "ccsd_local = true\nmultiplicity = 3\n"), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "closed-shell RHF");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("relaxed_mp3", "mp3", "ccsd_density = \"relaxed\"\n"), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "canonical ccsd");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("mp5", "mp5", ""), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "needs DUSK correlated densities");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("b2plyp", "b2plyp", ""), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "double hybrid");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("mpw2plyp", "mpw2plyp", ""), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "double hybrid");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("df_t", "ccsd(t)", "ccsd_backend = \"df\"\n"), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "needs exact integrals");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("df_relaxed", "df-ccsd", "ccsd_density = \"relaxed\"\n"), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "unrelaxed canonical density only");
	EXPECT_EXIT(wavefunction_from_toml(water_toml("bad_backend", "ccsd", "ccsd_backend = \"cholesky\"\n"), 0, log, std::cerr), ::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), "is not known");
}
