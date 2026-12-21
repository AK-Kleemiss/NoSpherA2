//The CCSD/CCSD(T) density requests of -occ on DUSK's spin-adapted and spin-blocked routes: relaxed CCSD (closed shell),
//CCSD(T) unrelaxed and relaxed (closed shell), CCSD(T) unrelaxed and relaxed CCSD/(T) on an unrestricted reference. The
//toml route (wavefunction_from_toml, DUSK's default spin_adapted = true) is compared at the points of the existing
//CcsdDensity tests (3 shifts per atom) with (a) PySCF 2.15.1 (RHF CCSD 1e-11, ccsd_t_lambda_slow 1e-10, ccsd_t_rdm_slow
//response form for_grad = True; UCCSD, uccsd_t_lambda, uccsd_t_rdm for_grad = True), for the unrelaxed densities, and
//(b) DUSK's own spin-orbital route (CCOptions::spin_adapted = false, tight SCF), for every density incl. the relaxed ones.
//Water cc-pVDZ (geometry of tests/ccsd_water) and planar CH3 doublet cc-pVDZ (C-H 1.079 A), all electrons correlated.
#include "pch.h"
#include <gtest/gtest.h>

#include "core/wfn/ccsd_density.h"
#include "core/base/convenience.h"
#include "core/base/nos_math.h"
#include "core/wfn/basis_set.h"
#include "core/wfn/wfn_class.h"
#include "core/wfn/wfn_dusk.h"
#include "core/xcw/dusk_scf.h"
#include <dusk/cc.hpp>
#include <dusk/mp2.hpp>
#undef I

#include <algorithm>
#include <array>
#include <sstream>

namespace
{
	//PySCF densities at the 3 shifts of every atom, atom order of the xyz files
	constexpr std::array<double, 9> pyscf_water_t{ 1.742274001502e+02, 9.207159207055e-01, 8.726141091384e-01, 3.722173215043e-01,
		1.533195837286e-01, 9.228738727582e-02, 3.722173215043e-01, 1.533195837286e-01, 1.644635129688e-01 };
	constexpr std::array<double, 12> pyscf_ch3_ccsd{ 8.192116731388e+01, 3.281878514052e-01, 4.216812339144e-01, 3.651474340761e-01, 8.629094875793e-02, 1.551310027911e-01, 3.718153370469e-01, 1.698520643546e-01, 1.218806712166e-01, 3.718153370468e-01, 1.698520643546e-01, 2.151948492981e-01 };
	constexpr std::array<double, 12> pyscf_ch3_t{ 8.192061634539e+01, 3.278679540182e-01, 4.215933901133e-01, 3.659259356493e-01, 8.645369931039e-02, 1.553104413273e-01, 3.725876020976e-01, 1.699235011378e-01, 1.220897887368e-01, 3.725876020975e-01, 1.699235011378e-01, 2.152873786996e-01 };
	constexpr double rel_tol = 1e-5;  //as DuskAndOrcaGiveTheSameDensity

	constexpr std::array<d3, 3> shifts{ d3{ 0.02, 0.0, 0.03 }, d3{ 0.6, 0.0, 0.3 }, d3{ 0.0, 0.4, -0.4 } };

	std::filesystem::path tmp_dir()
	{
		const std::filesystem::path d = std::filesystem::temp_directory_path() / ("nos_cc_routes_" + std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()));
		std::filesystem::create_directories(d);
		return d;
	}

	std::filesystem::path xyz_of(const std::string &molecule)
	{
		if (molecule == "water") return nos_test_repo_root() / "tests" / "ccsd_water" / "water.xyz";
		const std::filesystem::path f = tmp_dir() / "ch3.xyz";
		std::ofstream(f) << "4\nplanar CH3, C-H 1.079 A\nC 0.0 0.0 0.0\nH 1.079 0.0 0.0\nH -0.5395 0.934448 0.0\nH -0.5395 -0.934448 0.0\n";
		return f;
	}

	int multiplicity_of(const std::string &molecule) { return molecule == "water" ? 1 : 2; }

	//the toml route: DUSK's default (spin-adapted / spin-blocked) CC equations
	WFN route_wfn(const std::string &molecule, const std::string &method, const bool relaxed)
	{
		const std::filesystem::path f = tmp_dir() / (molecule + "_" + (method == "ccsd" ? "ccsd" : "ccsdt") + (relaxed ? "_rel" : "_unrel") + ".toml");
		std::ofstream(f) << "[scf]\ninput = \"" << xyz_of(molecule).generic_string() << "\"\nmethod = \"" << method
			<< "\"\nbasis = \"cc-pvdz\"\nmultiplicity = " << multiplicity_of(molecule) << "\nccsd_frozen_core = 0\n"
			<< (relaxed ? "ccsd_density = \"relaxed\"\n" : "");
		std::ostringstream log;
		return wavefunction_from_toml(f, 0, tmp_dir() / "scf.log", log);
	}

	struct tight_scf
	{
		dusk::Input in;
		dusk::SCF scf;
		dusk::Result r;
	};

	tight_scf &tight(const std::string &molecule)
	{
		static std::map<std::string, std::unique_ptr<tight_scf>> cache;
		auto &slot = cache[molecule];
		if (!slot)
		{
			const dusk::Molecule mol = dusk::read_xyz(xyz_of(molecule));
			ivec Z;
			std::vector<d3> pos;
			for (const auto &a : mol.atoms)
			{
				Z.push_back(a.Z);
				pos.push_back(a.position);
			}
			dusk::Input in = dusk_input(Z, pos, 0, multiplicity_of(molecule), *BasisSetLibrary::get_basis_set("cc-pvdz"));
			in.options.reference = multiplicity_of(molecule) == 1 ? dusk::Reference::Restricted : dusk::Reference::Unrestricted;
			in.options.verbosity = 0;
			in.options.convergence.energy = 1e-12;
			in.options.convergence.commutator = 1e-9;
			in.options.convergence.gradient = 1e-8;
			in.options.convergence.density_rms = 1e-10;
			in.options.convergence.density_max = 1e-9;
			dusk::SCF scf = dusk::make_scf(in);
			dusk::Result r = scf.run();
			slot = std::make_unique<tight_scf>(tight_scf{ std::move(in), std::move(scf), std::move(r) });
		}
		return *slot;
	}

	//natural orbitals of the AO spin densities, per spin for an unrestricted reference (as ccsd_density.cpp does)
	WFN wfn_of_density(tight_scf &t, const std::array<dusk::Matrix, 2> &D)
	{
		dusk::Wavefunction w = t.r.wfn;
		const int n = static_cast<int>(w.nbf);
		const dusk::Matrix &S = t.scf.overlap();
		const dMatrix2 Sm = reshape<dMatrix2>(S.a, Shape2D(n, n));
		std::array<vec, 2> occupations;
		for (int s = 0; s < (w.unrestricted ? 2 : 1); s++)
		{
			dMatrix2 P = reshape<dMatrix2>(D[w.unrestricted ? s : 0].a, Shape2D(n, n));
			if (!w.unrestricted)
				for (size_t i = 0; i < P.size(); i++) P.data()[i] += D[1].a[i];
			vec SPS = dot<dMatrix2>(Sm, dot<dMatrix2>(P, Sm)).container(), Sc = S.a, occ(n);
			EXPECT_TRUE(try_make_generalized_Eigenvalues(SPS, Sc, occ));
			w.C[s] = dusk::Matrix(n, n);
			occupations[s].resize(n);
			for (int k = 0; k < n; k++)
			{
				occupations[s][k] = occ[n - 1 - k];
				for (int i = 0; i < n; i++) w.C[s](i, k) = SPS[size_t(i) * n + n - 1 - k];
			}
			w.eps[s] = occupations[s];
			w.D[s] = D[s];
		}
		dusk::Result nat = t.r;
		nat.wfn = w;
		return wfn_from_dusk(nat, t.in, &occupations);
	}

	//the spin-orbital equations (spin_adapted = false) of the same density, tight SCF
	WFN spin_orbital_wfn(const std::string &molecule, const bool triples, const bool relaxed)
	{
		tight_scf &t = tight(molecule);
		EXPECT_TRUE(t.r.converged);
		dusk::CCOptions co;
		co.frozen_core = 0;
		co.triples = co.triples_density = triples;
		co.relaxed_density = relaxed;
		co.spin_adapted = false;
		const dusk::CCResult c = dusk::cc(t.scf, t.r, co);
		return wfn_of_density(t, relaxed ? c.D_relaxed : c.D);
	}

	std::vector<d3> points_of(const WFN &w)
	{
		std::vector<d3> p;
		for (unsigned a = 0; a < static_cast<unsigned>(w.get_ncen()); a++)
			for (const d3 &s : shifts) p.push_back(d3{ w.get_atom_coordinate(a, 0) + s[0], w.get_atom_coordinate(a, 1) + s[1], w.get_atom_coordinate(a, 2) + s[2] });
		return p;
	}

	//largest |rho_a / rho_b - 1| over the points of a
	double deviation(const WFN &a, const WFN &b)
	{
		double dev = 0.0;
		for (const d3 &p : points_of(a)) dev = std::max(dev, std::abs(a.compute_dens(p) / b.compute_dens(p) - 1.0));
		return dev;
	}

	template <size_t N>
	double deviation(const WFN &a, const std::array<double, N> &ref)
	{
		const std::vector<d3> p = points_of(a);
		EXPECT_EQ(p.size(), N);
		double dev = 0.0;
		for (size_t i = 0; i < std::min(N, p.size()); i++) dev = std::max(dev, std::abs(a.compute_dens(p[i]) / ref[i] - 1.0));
		return dev;
	}
}

//Z2: the closed-shell relaxed CCSD density against the spin-orbital relaxed one; it is not the unrelaxed one
TEST(CcDensityRoutes, ClosedShellRelaxedCcsd)
{
	const WFN relaxed = route_wfn("water", "ccsd", true);
	EXPECT_LT(deviation(relaxed, spin_orbital_wfn("water", false, true)), rel_tol);
	EXPECT_GT(deviation(relaxed, route_wfn("water", "ccsd", false)), 1e-5);
}

//AA1: the closed-shell unrelaxed CCSD(T) density against PySCF (response form) and the spin-orbital route
TEST(CcDensityRoutes, ClosedShellUnrelaxedTriples)
{
	const WFN t = route_wfn("water", "ccsd(t)", false);
	EXPECT_LT(deviation(t, pyscf_water_t), rel_tol);
	EXPECT_LT(deviation(t, spin_orbital_wfn("water", true, false)), rel_tol);
	EXPECT_GT(deviation(t, route_wfn("water", "ccsd", false)), 1e-4);
}

//AA4: the closed-shell relaxed CCSD(T) density against the spin-orbital relaxed one; it is neither the unrelaxed (T) nor the relaxed CCSD one
TEST(CcDensityRoutes, ClosedShellRelaxedTriples)
{
	const WFN t = route_wfn("water", "ccsd(t)", true);
	EXPECT_LT(deviation(t, spin_orbital_wfn("water", true, true)), rel_tol);
	EXPECT_GT(deviation(t, route_wfn("water", "ccsd(t)", false)), 1e-5);
	EXPECT_GT(deviation(t, route_wfn("water", "ccsd", true)), 1e-4);
}

//AB2: the UHF CCSD(T) density from spin-blocked amplitudes against PySCF (uccsd_t_rdm) and the spin-orbital route; the UHF CCSD one against PySCF
TEST(CcDensityRoutes, UhfUnrelaxedTriples)
{
	const WFN ccsd = route_wfn("ch3", "ccsd", false), t = route_wfn("ch3", "ccsd(t)", false);
	EXPECT_LT(deviation(ccsd, pyscf_ch3_ccsd), rel_tol);
	EXPECT_LT(deviation(t, pyscf_ch3_t), rel_tol);
	EXPECT_LT(deviation(t, spin_orbital_wfn("ch3", true, false)), rel_tol);
	EXPECT_GT(deviation(t, ccsd), 1e-4);
}

//AC1: relaxed UHF CCSD and CCSD(T) densities against the spin-orbital relaxed ones
TEST(CcDensityRoutes, UhfRelaxedCcsdAndTriples)
{
	const WFN ccsd = route_wfn("ch3", "ccsd", true), t = route_wfn("ch3", "ccsd(t)", true);
	EXPECT_LT(deviation(ccsd, spin_orbital_wfn("ch3", false, true)), rel_tol);
	EXPECT_LT(deviation(t, spin_orbital_wfn("ch3", true, true)), rel_tol);
	EXPECT_GT(deviation(ccsd, route_wfn("ch3", "ccsd", false)), 1e-5);
	EXPECT_GT(deviation(t, ccsd), 1e-4);
}

//AH4: -occ with a double hybrid writes DUSK's relaxed double-hybrid density (dusk::double_hybrid, relaxed_density = true): water
//B2PLYP/def2-SVP (frozen 1s, DUSK's chemical core) and the spin-component-scaled DSD-PBEP86 (c_os != c_ss), exact
//integrals and with RI-MP2 (df-basis def2-svp-rifit); it integrates to N and differs from the Kohn-Sham density
TEST(CcDensityRoutes, DoubleHybridRelaxedDensity)
{
	const dusk::Molecule mol = dusk::read_xyz(xyz_of("water"));
	ivec Z;
	std::vector<d3> pos;
	for (const auto &a : mol.atoms)
	{
		Z.push_back(a.Z);
		pos.push_back(a.position);
	}
	struct Case { std::string method, df; };
	for (const Case &c : { Case{ "b2plyp", "" }, Case{ "dsd-pbep86", "" }, Case{ "b2plyp", "def2-svp-rifit" }, Case{ "dsd-pbep86", "def2-svp-rifit" } })
	{
		dusk::Input in = dusk_input(Z, pos, 0, 1, *BasisSetLibrary::get_basis_set("def2-svp"));
		in.options.method = c.method;
		in.options.reference = dusk::Reference::Restricted;
		in.options.grid_level = 3;
		in.options.verbosity = 0;
		dusk::SCF scf = dusk::make_scf(in);
		const dusk::Result r = scf.run();
		ASSERT_TRUE(r.converged);
		std::optional<bite::Basis> ri;
		dusk::DoubleHybridOptions ho;
		ho.frozen_core = 1;
		ho.relaxed_density = true;
		if (!c.df.empty()) ri.emplace(dusk::basis(in, dusk_basis(*BasisSetLibrary::get_basis_set(c.df), Z))), ho.aux_basis = &*ri;
		const dusk::DoubleHybridResult dh = dusk::double_hybrid(scf, r, ho);
		double n = 0.0;
		for (int s = 0; s < 2; s++)
			for (size_t i = 0; i < dh.D_relaxed[s].a.size(); i++) n += dh.D_relaxed[s].a[i] * scf.overlap().a[i];
		EXPECT_NEAR(n, 10.0, 1e-8) << c.method;
		tight_scf t{ in, std::move(scf), r };
		const WFN expected = wfn_of_density(t, dh.D_relaxed);

		const std::filesystem::path f = tmp_dir() / ("dh_" + c.method + (c.df.empty() ? "" : "_ri") + ".toml");
		std::ofstream(f) << "[scf]\ninput = \"" << xyz_of("water").generic_string() << "\"\nmethod = \"" << c.method << "\"\nbasis = \"def2-svp\"\n"
			<< (c.df.empty() ? "" : "df-basis = \"" + c.df + "\"\n");
		std::ostringstream log;
		const WFN got = wavefunction_from_toml(f, 0, tmp_dir() / "scf.log", log);
		EXPECT_LT(deviation(got, expected), 1e-8) << c.method << " " << c.df;
		EXPECT_NEAR(got.get_total_energy(), dh.e_total, 1e-8) << c.method;
		//the correction is not negligible: the relaxed density is not the Kohn-Sham one
		const std::array<dusk::Matrix, 2> ks{ r.wfn.D[0], r.wfn.D[1].a.empty() ? r.wfn.D[0] : r.wfn.D[1] };
		EXPECT_GT(deviation(got, wfn_of_density(t, ks)), 1e-5) << c.method;
	}
}

//AH4: the dipole NoSpherA2 sees. Quadrature of WFN::compute_dens (Cartesian grid, 0.1 bohr) of the -occ density minus that of the Kohn-Sham
//density of the same SCF (nuclear cusps cancel in the difference) against DUSK's dipole difference of D_relaxed and D_KS
//(dusk_cli method=b2plyp density=relaxed frozen_core=1 xyz=tests/ccsd_water/water.xyz basis=def2-svp grid=3: -0.79063652 au along z,
//Kohn-Sham SCF dipole -0.80645796, difference +0.01582144); the electron count of both is the same. The settings match (grid level 3 =
//dft_grid_max_angular 302, frozen core = chemical core 1, exact integrals); the quadrature box is what limits the agreement: +-7 bohr leaves 7e-7 au
//(the diffuse tail of the density difference), +-10 bohr 3e-8 au (h = 0.1 and 0.05 agree to 1e-6). The earlier 5e-4 was only the tolerance
TEST(CcDensityRoutes, DoubleHybridRelaxedDipole)
{
	const dusk::Molecule mol = dusk::read_xyz(xyz_of("water"));
	ivec Z;
	std::vector<d3> pos;
	for (const auto &a : mol.atoms)
	{
		Z.push_back(a.Z);
		pos.push_back(a.position);
	}
	dusk::Input in = dusk_input(Z, pos, 0, 1, *BasisSetLibrary::get_basis_set("def2-svp"));
	in.options.method = "b2plyp";
	in.options.grid_level = 3;
	in.options.verbosity = 0;
	dusk::SCF scf = dusk::make_scf(in);
	const dusk::Result r = scf.run();
	ASSERT_TRUE(r.converged);
	tight_scf t{ in, std::move(scf), r };
	const WFN ks = wfn_of_density(t, { r.wfn.D[0], r.wfn.D[0] });

	const std::filesystem::path f = tmp_dir() / "dh_dipole.toml";
	std::ofstream(f) << "[scf]\ninput = \"" << xyz_of("water").generic_string() << "\"\nmethod = \"b2plyp\"\nbasis = \"def2-svp\"\n";
	std::ostringstream log;
	const WFN got = wavefunction_from_toml(f, 0, tmp_dir() / "scf.log", log);
	const double h = 0.1, box = 10.0;
	double dmu = 0.0, dne = 0.0;
	for (double x = -box + h / 2; x < box; x += h)
		for (double y = -box + h / 2; y < box; y += h)
			for (double z = -box + h / 2; z < box + 1.0; z += h)
			{
				const double drho = got.compute_dens(d3{ x, y, z }) - ks.compute_dens(d3{ x, y, z });
				dne += drho;
				dmu -= z * drho;
			}
	dmu *= h * h * h;
	dne *= h * h * h;
	EXPECT_NEAR(dne, 0.0, 1e-3);
	EXPECT_NEAR(dmu, 0.01582144, 1e-6) << "electron count difference " << dne;
}

//The double hybrid's frozen core is DUSK's chemical core (dusk_cli's and pyscf's): none for Li in LiH, where -occ's own table
//freezes Li 1s; energy and density are those of dusk::double_hybrid with its default frozen_core
TEST(CcDensityRoutes, DoubleHybridTakesDusksChemicalCore)
{
	const std::filesystem::path xyz = nos_test_repo_root() / "tests" / "ci_occ" / "lih.xyz";
	const dusk::Molecule mol = dusk::read_xyz(xyz);
	ivec Z;
	std::vector<d3> pos;
	for (int a = 0; a < static_cast<int>(mol.atoms.size()); a++)
	{
		Z.push_back(mol.atoms[a].Z);
		pos.push_back(mol.atoms[a].position);
	}
	dusk::Input in = dusk_input(Z, pos, 0, 1, *BasisSetLibrary::get_basis_set("def2-svp"));
	in.options.method = "b2plyp";
	in.options.grid_level = 3;
	in.options.verbosity = 0;
	dusk::SCF scf = dusk::make_scf(in);
	const dusk::Result r = scf.run();
	ASSERT_TRUE(r.converged);
	dusk::DoubleHybridOptions ho;
	ho.relaxed_density = true;
	const dusk::DoubleHybridResult dh = dusk::double_hybrid(scf, r, ho);
	EXPECT_EQ(dh.frozen_core, 0);
	tight_scf t{ in, std::move(scf), r };
	const WFN expected = wfn_of_density(t, dh.D_relaxed);
	const std::filesystem::path f = tmp_dir() / "dh_lih.toml";
	std::ofstream(f) << "[scf]\ninput = \"" << xyz.generic_string() << "\"\nmethod = \"b2plyp\"\nbasis = \"def2-svp\"\n";
	std::ostringstream log;
	const WFN got = wavefunction_from_toml(f, 0, tmp_dir() / "scf.log", log);
	EXPECT_NE(log.str().find("frozen core: 0 orbitals"), std::string::npos) << log.str();
	EXPECT_NE(log.str().find("MP2 part: canonical"), std::string::npos) << log.str();
	EXPECT_NEAR(got.get_total_energy(), dh.e_total, 1e-8);
	EXPECT_LT(deviation(got, expected), 1e-8);
}
