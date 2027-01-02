
#include "pch.h"

#include "core/base/convenience.h"
#include "core/base/constants.h"
#include "core/wfn/fchk.h"
#include "core/integration/AtomGrid.h"
#include "core/salted/SALTED_utilities.h"
#include "core/tsc/scattering_factors.h"
#include "core/base/nos_math.h"
#include "core/integration/GridManager.h"
#include "core/wfn/atoms.h"
#include "core/tsc/tsc_block.h"
#include "core/xcw/cell.h"
#include "core/wfn/wfn_class.h"
#include "core/properties/properties.h"
#include "core/integration/integrator.h"
#include "core/integration/integration_params.h"
#include "core/wfn/basis_set.h"
#include "core/analysis/geometry_aid.h"
#include "core/analysis/crystal_energies.h"
#include "core/NoSpherA2.h"
#include "core/properties/isosurface.h"
#include "core/base/npy.h"
#include "core/integration/gto_integrals.h"
#include "core/base/throughput.h"
#include "core/tsc/tsc_label_converter.h"
#include "core/base/sphere_lebedev_rule.h"
#include "core/wfn/wfn_dusk.h"
#include "core/base/dense_la.h"
#include <bite/drivers.hpp>
#undef I
#ifdef NOSPHERA2_USE_GPU
#include "core/gpu/blas_gpu.h"
#include "core/gpu/aux_density_gpu.h"
#endif


namespace NoSpherA2UnitTests
{
	TEST(GbwHighAngularTests, ReadsIFunctionFixtures)
	{
		const auto root = nos_test_repo_root();
		const std::array<std::string, 3> angles = { "71", "113", "149" };
		for (const auto& angle : angles) {
			const auto input = root / "tests" / "CuF2_i_func" / angle / "calc.gbw";
			if (!std::filesystem::exists(input)) GTEST_SKIP() << "Missing " << input;
			WFN wave(input, false);
			EXPECT_EQ(wave.get_nmo(), 670);
			EXPECT_GT(wave.get_nex(), 0);
			EXPECT_NE(std::find(wave.get_types().begin(), wave.get_types().end(), 56), wave.get_types().end());
			EXPECT_EQ(*std::max_element(wave.get_types().begin(), wave.get_types().end()), 84);
			const double density = wave.compute_dens({ 0.23, -0.41, 0.67 });
			EXPECT_TRUE(std::isfinite(density));
			EXPECT_GT(density, 0.0);
		}
	}

	//<x^a e^-ar^2 | x^b e^-br^2> along one axis, PA/PB the centre P = (aA+bB)/p relative to A and B
	static double prim_overlap_1d(const int a, const int b, const double PA, const double PB, const double p)
	{
		double s = 0;
		for (int i = 0; i <= a; i++)
			for (int j = i % 2; j <= b; j += 2)
			{
				double t = std::pow(PA, a - i) * std::pow(PB, b - j);
				for (int k = 1; k <= i; k++) t *= double(a - i + k) / k;
				for (int k = 1; k <= j; k++) t *= double(b - j + k) / k;
				for (int k = i + j - 1; k > 0; k -= 2) t *= k;
				s += t / std::pow(2 * p, (i + j) / 2);
			}
		return s * std::sqrt(constants::PI / p);
	}

	static vec2 primitive_overlap(const WFN& wave)
	{
		const int nex = wave.get_nex();
		vec2 S(nex, vec(nex));
#pragma omp parallel for schedule(dynamic)
		for (int a = 0; a < nex; a++)
		{
			int la[3], lb[3];
			constants::type2vector(wave.get_type(a), la);
			const double al = wave.get_exponent(a);
			for (int b = 0; b <= a; b++)
			{
				constants::type2vector(wave.get_type(b), lb);
				const double be = wave.get_exponent(b), p = al + be;
				double s = 1, AB2 = 0;
				for (int k = 0; k < 3; k++)
				{
					const double A = wave.get_atom_coordinate(wave.get_center(a) - 1, k), B = wave.get_atom_coordinate(wave.get_center(b) - 1, k), P = (al * A + be * B) / p;
					AB2 += (A - B) * (A - B);
					s *= prim_overlap_1d(la[k], lb[k], P - A, P - B, p);
				}
				S[a][b] = S[b][a] = s * std::exp(-al * be / p * AB2);
			}
		}
		return S;
	}

	//ORCA stores every contraction normalised, so each shell's m = 0 function and every occupied MO of the i-function
	//GBWs has unit norm under the analytic primitive overlap; this pins the h and i tables where the grid integral cannot
	TEST(GbwHighAngularTests, OccupiedMOsAreNormalised_full)
	{
		if (const char* env = std::getenv("RUN_FULL_TEST"); !env || std::string(env) == "0" || std::string(env) == "false")
			GTEST_SKIP() << "Set RUN_FULL_TEST=1 to build the primitive overlap of the CuF2 i-function GBWs";
		const auto root = nos_test_repo_root();
		const std::array<std::string, 3> angles = { "71", "113", "149" };
		for (const auto& angle : angles) {
			const auto input = root / "tests" / "CuF2_i_func" / angle / "calc.gbw";
			if (!std::filesystem::exists(input)) GTEST_SKIP() << "Missing " << input;
			WFN wave(input, false);
			wave.delete_unoccupied_MOs();
			const int nex = wave.get_nex(), nmo = wave.get_nmo();
			const vec2 S = primitive_overlap(wave);
			for (int at = 0; at < wave.get_ncen(); at++)
			{
				const atom& A = wave.get_atom(at);
				int prim = 0;
				for (int sh = 0; sh < (int)A.get_shellcount_size(); sh++)
				{
					const int n = A.get_shellcount(sh), l = A.get_basis_set_type(prim) - 1, nc = constants::n_cart(l), nsph = constants::n_spher(l);
					double norm = 0;
					for (int u = 0; u < n; u++)
						for (int v = 0; v < n; v++)
						{
							const double p = A.get_basis_set_exponent(prim + u) + A.get_basis_set_exponent(prim + v);
							double t = 0;
							for (int c1 = 0; c1 < nc; c1++)
								for (int c2 = 0; c2 < nc; c2++)
								{
									int e1[3], e2[3]; constants::type2vector(constants::first_type[l] + c1, e1); constants::type2vector(constants::first_type[l] + c2, e2);
									double o = 1;
									for (int k = 0; k < 3; k++) o *= prim_overlap_1d(e1[k], e2[k], 0, 0, p);
									t += constants::sph2cart(l)[c1 * nsph] * constants::sph2cart(l)[c2 * nsph] * o;
								}
							norm += A.get_basis_set_coefficient(prim + u) * A.get_basis_set_coefficient(prim + v) * t;
						}
					EXPECT_NEAR(norm, 1.0, 1e-12) << angle << " atom " << at << " shell " << sh << " l " << l;
					prim += n;
				}
			}
			double electrons = 0;
			for (int i = 0; i < nmo; i++)
			{
				double norm = 0;
				for (int a = 0; a < nex; a++)
				{
					double t = 0;
					for (int b = 0; b < nex; b++) t += S[a][b] * wave.get_MO_coef(i, b);
					norm += wave.get_MO_coef(i, a) * t;
				}
				EXPECT_NEAR(norm, 1.0, 1e-8) << angle << " MO " << i;
				electrons += wave.get_MO_occ(i) * norm;
			}
			EXPECT_NEAR(electrons, wave.get_nr_electrons(), 1e-6) << angle;
		}
	}

	TEST(GbwHighAngularTests, IntegratesElectronCount_full)
	{
		if (const char* env = std::getenv("RUN_FULL_TEST"); !env || std::string(env) == "0" || std::string(env) == "false")
			GTEST_SKIP() << "Set RUN_FULL_TEST=1 to integrate the CuF2 i-function densities on a Becke grid";
		const auto root = nos_test_repo_root();
		const std::array<std::string, 3> angles = { "71", "113", "149" };
		for (const auto& angle : angles) {
			const auto input = root / "tests" / "CuF2_i_func" / angle / "calc.gbw";
			if (!std::filesystem::exists(input)) GTEST_SKIP() << "Missing " << input;
			WFN wave(input, false);
			wave.delete_unoccupied_MOs();
			GridConfiguration config;
			config.partition_type = PartitionType::Becke;
			config.accuracy = 4;
			GridManager gm(config);
			ivec atom_list(wave.get_ncen());
			for (int i = 0; i < wave.get_ncen(); i++) atom_list[i] = i;
			gm.setup3DGridsForMolecule(wave, atom_list);
			const PartitionResults res = gm.calculatePartitionedCharges(wave);
			EXPECT_NEAR(res.overall_charges[PartitionResults::S_BECKE], wave.get_nr_electrons(), 1e-3) << angle;
		}
	}
	//H2 (positions in bohr) with the same shells per l on both atoms, one per primitive set, normalised to one
	static dusk::Input h2_input(const int lmax, const d3& A, const d3& B, const std::function<dusk::BasisShell(int)>& shell)
	{
		dusk::Input in;
		in.atomic_numbers = { 1, 1 };
		in.positions = { A, B };
		for (int l = 0; l <= lmax; l++) in.basis.elements[1].push_back(shell(l));
		in.options.reference = dusk::Reference::Restricted;
		in.options.verbosity = 0;
		return in;
	}
	//H2 in a made-up spherical basis with one primitive per l, converted through wfn_from_dusk: every MO keeps
	//unit norm and stays orthogonal to the others under the analytic primitive overlap, which pins the sph2cart tables,
	//the |m| phase flips and the type order for every l at once. DUSK's Hartree-Fock provides the MOs up to h; for
	//l = 10 the MOs are bite's overlap matrix Loewdin-orthonormalised with the lowest one doubly occupied
	static WFN dusk_h2(const int lmax)
	{
		const dusk::Input in = h2_input(lmax, { 0.0, 0.0, -0.7 }, { 0.0, 0.0, 0.7 }, [](const int l) { return dusk::BasisShell{ l, { l == 0 ? 1.2 : 0.8 + 0.1 * l }, { 1.0 }, 1 }; });
		if (lmax <= 5)
		{
			const dusk::Result r = dusk::make_scf(in).run();
			EXPECT_TRUE(r.converged) << "lmax " << lmax;
			return wfn_from_dusk(r, in);
		}
		const vec S = bite::overlap(dusk_bite_basis(in));
		const int n = static_cast<int>(std::lround(std::sqrt(double(S.size()))));
		dMatrix2 Sm(n, n), V;
		std::copy(S.begin(), S.end(), Sm.data());
		vec ev;
		EXPECT_TRUE(la::sym_eig(Sm, ev, V));
		const dMatrix2 C = la::sym_function(ev, V, [](const double e) { return 1.0 / std::sqrt(e); });
		dusk::Result r;
		dusk::Wavefunction& w = r.wfn;
		w.nbf = w.nmo = n;
		w.nalpha = w.nbeta = 1;
		w.C[0] = dusk::Matrix(n, n);
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) w.C[0](i, j) = C(i, j);
		w.eps[0].assign(n, 0.0);
		return wfn_from_dusk(r, in);
	}

	static void expect_orthonormal(const WFN& wave)
	{
		const int nex = wave.get_nex(), nmo = wave.get_nmo();
		const vec2 S = primitive_overlap(wave);
		vec2 SC(nmo, vec(nex));
		for (int i = 0; i < nmo; i++)
			for (int a = 0; a < nex; a++)
				for (int b = 0; b < nex; b++) SC[i][a] += S[a][b] * wave.get_MO_coef(i, b);
		double electrons = 0;
		for (int i = 0; i < nmo; i++)
			for (int j = 0; j <= i; j++)
			{
				double o = 0;
				for (int a = 0; a < nex; a++) o += wave.get_MO_coef(i, a) * SC[j][a];
				EXPECT_NEAR(o, i == j ? 1.0 : 0.0, 1e-8) << "MOs " << i << " " << j;
				if (i == j) electrons += wave.get_MO_occ(i) * o;
			}
		EXPECT_NEAR(electrons, 2.0, 1e-8);
	}

	TEST(DuskHighAngularTests, HartreeFockMOsAreOrthonormalToH)
	{
		const WFN wave = dusk_h2(5);
		EXPECT_EQ(wave.get_nex(), 2 * 56);
		EXPECT_EQ(wave.get_nmo(), 2 * 36);
		expect_orthonormal(wave);
	}

	TEST(DuskHighAngularTests, LoewdinMOsAreOrthonormalToL10)
	{
		const WFN wave = dusk_h2(10);
		EXPECT_EQ(wave.get_nex(), 2 * 286);
		EXPECT_EQ(wave.get_nmo(), 2 * 121);
		expect_orthonormal(wave);
	}

	static void expect_same_density(const WFN& a, const WFN& b, const double rtol, const std::string& what)
	{
		ASSERT_EQ(a.get_ncen(), b.get_ncen()) << what;
		for (int i = 0; i < a.get_ncen(); i++)
			for (const double r : { 0.3, 1.1, 2.5 })
			{
				const d3 pos{ a.get_atom_coordinate(i, 0) + r, a.get_atom_coordinate(i, 1) + 0.5 * r, a.get_atom_coordinate(i, 2) - 0.7 * r };
				const double da = a.compute_dens(pos);
				EXPECT_NEAR(da, b.compute_dens(pos), rtol * std::max(1.0, da)) << what << " atom " << i << " r " << r;
			}
	}

	//every format is written through write_wfn and write_wfx and read back
	TEST(FormatConsistencyTests, SameDensityFromEveryFormat)
	{
		const auto root = nos_test_repo_root() / "tests";
		{
			WFN a(root / "cytidine_tonto" / "stdout_cyt", false), b(root / "cytidine_tonto" / "cyt.wfn", false);
			//the H positions in the tonto output carry three decimals, cyt.wfn eight
			expect_same_density(a, b, 1e-3, "cytidine tonto vs its wfn");
		}
		const std::filesystem::path inputs[] = { root / "epoxide_gbw" / "epoxide.gbw", root / "epoxide_gbw_orca7" / "epoxide.gbw", root / "CuF2_i_func" / "71" / "calc.gbw", root / "molden_file" / "Sc_full.molden", root / "molden_file" / "Ce_full.molden", root / "NiP3_fchk" / "good.fchk", root / "alanine_occ" / "alanine.owf.fchk" };
		const auto tmp = std::filesystem::temp_directory_path() / "nosphera2_format_roundtrip.wfn", tmpx = std::filesystem::temp_directory_path() / "nosphera2_format_roundtrip.wfx";
		for (const auto& input : inputs)
		{
			WFN a(input, false);
			ASSERT_TRUE(a.write_wfn(tmp, false, true)) << input;
			ASSERT_TRUE(a.write_wfx(tmpx, true)) << input;
			WFN b(tmp, false), c(tmpx, false);
			expect_same_density(a, b, 1e-6, input.filename().string() + " vs its wfn");
			expect_same_density(a, c, 1e-6, input.filename().string() + " vs its wfx");
			EXPECT_EQ(a.get_nmo(true), c.get_nmo()) << input;
			EXPECT_EQ(a.get_nr_electrons(), c.get_nr_electrons()) << input;
		}
		std::filesystem::remove(tmp);
		std::filesystem::remove(tmpx);
	}

	//the primitive-expanded WFN back into a contracted cartesian fchk through free_fchk and read again: tonto with the
	//basis set from the library file, gbw and molden with the basis the file itself carries
	TEST(FormatConsistencyTests, FchkFullCircle)
	{
		const auto root = nos_test_repo_root() / "tests";
		const auto tmp = std::filesystem::temp_directory_path() / "nosphera2_fchk_full_circle.fchk";
		std::ostringstream log;
		for (const auto& input : { root / "NiP3_fchk" / "in.ffn", root / "epoxide_gbw" / "epoxide.gbw", root / "epoxide_gbw_orca7" / "epoxide.gbw", root / "molden_file" / "Sc_full.molden", root / "NiP3_fchk" / "good.fchk" })
		{
			WFN a(input, false);
			a.set_basis_set_name((root / "NiP3_fchk" / "def2-TZVP").string());
			a.assign_charge(a.calculate_charge());
			ASSERT_TRUE(a.guess_multiplicity(log)) << input;
			ASSERT_TRUE(free_fchk(log, tmp, "", a, false, true)) << input;
			WFN b(tmp, false);
			expect_same_density(a, b, 1e-6, input.filename().string() + " vs its fchk");
			EXPECT_EQ(a.get_nr_electrons(), b.get_nr_electrons()) << input;
		}
		std::filesystem::remove(tmp);
	}

	//an open shell with d functions has fewer orbitals of a spin than the fchk has Cartesian functions: each spin keeps its
	//own orbital energies, in the order of the gbw and ahead of the zero orbitals that fill the file up
	TEST(FormatConsistencyTests, FchkKeepsTheEnergiesOfBothSpins)
	{
		const auto tmp = std::filesystem::temp_directory_path() / "nosphera2_fchk_spins.fchk";
		std::ostringstream log;
		WFN a(nos_test_repo_root() / "tests" / "RGBI_groups" / "nh3li.gbw", false);
		a.assign_charge(a.calculate_charge());
		ASSERT_TRUE(a.guess_multiplicity(log));
		ASSERT_TRUE(free_fchk(log, tmp, "", a, false, true));
		const WFN b(tmp, false);
		std::filesystem::remove(tmp);
		for (int s = 0; s < 2; s++)
		{
			vec ea, eb;
			for (int i = 0; i < a.get_nmo(); i++)
				if (a.get_MO_op(i) == s) ea.push_back(a.get_MO_energy(i));
			for (int i = 0; i < b.get_nmo(); i++)
				if (b.get_MO_op(i) == s) eb.push_back(b.get_MO_energy(i));
			ASSERT_FALSE(ea.empty()) << s;
			ASSERT_GE(eb.size(), ea.size()) << s;
			for (size_t i = 0; i < ea.size(); i++) EXPECT_NEAR(ea[i], eb[i], 1e-7) << "spin " << s << ", orbital " << i;
		}
	}

	//HgI2 with def2 ECPs: the fchk holds the molecule's charge, not the 116 core electrons, and Gaussian's ECP-RNFroz, so it
	//reads back as the same ECP wavefunction; a file with the cores in the charge, as written before, is warned about
	TEST(FormatConsistencyTests, FchkKeepsTheEcp)
	{
		const auto tmp = std::filesystem::temp_directory_path() / "nosphera2_fchk_ecp.fchk";
		std::ostringstream log;
		WFN a(nos_test_repo_root() / "tests" / "ECP_HgI2" / "HgI2_def2.gbw", false);
		ASSERT_EQ(a.get_nr_ECP_electrons(), 116u);
		a.assign_charge(a.calculate_charge());
		EXPECT_EQ(a.get_charge(), 0);
		ASSERT_TRUE(a.guess_multiplicity(log));
		ASSERT_TRUE(free_fchk(log, tmp, "", a, false, true));
		WFN b(e_origin::NOT_YET_DEFINED);
		std::ostringstream read;
		b.read_known_wavefunction_format(tmp, read, false);
		expect_same_density(a, b, 1e-6, "HgI2_def2.gbw vs its fchk");
		EXPECT_EQ(b.get_charge(), 0);
		EXPECT_TRUE(b.get_has_ECPs());
		EXPECT_EQ(b.get_ECP_mode(), a.get_ECP_mode());
		for (int i = 0; i < 3; i++)
		{
			EXPECT_EQ(b.get_atom_charge(i), a.get_atom_charge(i));
			EXPECT_EQ(b.get_atom_ECP_electrons(i), a.get_atom_ECP_electrons(i));
		}
		EXPECT_EQ(read.str().find("a charge of +"), std::string::npos) << read.str();
		for (int i = 0; i < 3; i++)
			a.set_atom_ECP_electrons(i, 0);
		a.assign_charge(a.calculate_charge());
		EXPECT_EQ(a.get_charge(), 116);
		ASSERT_TRUE(free_fchk(log, tmp, "", a, false, true));
		WFN old(e_origin::NOT_YET_DEFINED);
		std::ostringstream old_read;
		old.read_known_wavefunction_format(tmp, old_read, false);
		EXPECT_NE(old_read.str().find("a charge of +116"), std::string::npos) << old_read.str();
		std::filesystem::remove(tmp);
	}

	//Ce with the 55-electron core of GFN-xTB: the parity is that of the 3 electrons left, not of all 58
	TEST(FormatConsistencyTests, OddEcpCoreKeepsTheMultiplicity)
	{
		WFN w(e_origin::NOT_YET_DEFINED);
		std::ostringstream log;
		w.push_back_atom("Ce", 0.0, 0.0, 0.0, 58);
		w.set_atom_ECP_electrons(0, 55);
		ASSERT_TRUE(w.guess_multiplicity(log));
		EXPECT_EQ(w.get_multi(), 2u) << log.str();
		//a multiplicity that cannot be is an error, not an endless count of electrons
		w.assign_multi(1);
		EXPECT_EXIT({ free_fchk(std::cout, std::filesystem::temp_directory_path() / "nosphera2_odd_core.fchk", "", w, false, true); },
			::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), ".*");
	}

	//the writer knows no h shell: water/cc-pV6Z used to give a file whose density is nan
	TEST(FormatConsistencyTests, FchkRefusesShellsBeyondG)
	{
		WFN w(nos_test_repo_root() / "tests" / "water_pv6z" / "water.gbw", false);
		std::ostringstream log;
		w.assign_charge(w.calculate_charge());
		ASSERT_TRUE(w.guess_multiplicity(log));
		EXPECT_EXIT({ free_fchk(std::cout, std::filesystem::temp_directory_path() / "nosphera2_h_shell.fchk", "", w, false, true); },
			::testing::ExitedWithCode(ERROR_CHECK_EXIT_CODE), ".*");
	}

	//accuracy 5 is the largest Becke grid; the fixture with the highest angular momentum of every format has to integrate to its electron count
	TEST(FormatConsistencyTests, ElectronCountOnLargestGrid_full)
	{
		if (const char* env = std::getenv("RUN_FULL_TEST"); !env || std::string(env) == "0" || std::string(env) == "false")
			GTEST_SKIP() << "Set RUN_FULL_TEST=1 to integrate every format on the accuracy 5 grid";
		const auto root = nos_test_repo_root() / "tests";
		const std::filesystem::path inputs[] = { root / "CuF2_i_func" / "71" / "calc.gbw", root / "molden_file" / "Ce_full.molden", root / "molden_file" / "Co2.molden", root / "NiP3_fchk" / "good.fchk", root / "alanine_occ" / "alanine.owf.fchk", root / "sucrose_fchk_SF" / "sucrose.fchk", root / "molden_file" / "Ce_full.wfn", root / "grown" / "water.wfx", root / "cytidine_tonto" / "stdout_cyt", root / "ptb_H_file" / "wfn.xtb" };
		for (const auto& input : inputs)
		{
			WFN wave(input, false);
			wave.delete_unoccupied_MOs();
			double electrons = 0;
			for (int i = 0; i < wave.get_nmo(); i++)
				electrons += wave.get_MO_occ(i);
			GridConfiguration config;
			config.partition_type = PartitionType::Becke;
			config.accuracy = 5;
			GridManager gm(config);
			ivec atom_list(wave.get_ncen());
			std::iota(atom_list.begin(), atom_list.end(), 0);
			gm.setup3DGridsForMolecule(wave, atom_list);
			const PartitionResults res = gm.calculatePartitionedCharges(wave);
			EXPECT_NEAR(res.overall_charges[PartitionResults::S_BECKE], electrons, 1e-4 * electrons) << input;
		}
	}
	//ORCA's molden (orca_2mkl -molden) of the cc-pV5Z CuF2 gbw, cut to the 47 occupied MOs: h and i shells as
	//pure functions in the gbw order, p shells as x, y, z; until 20 Sep 2026 the molden reader refused anything
	//beyond g and read p as z, x, y (the gbw order), which put in-plane and out-of-plane p on the same MO here
	TEST(FormatConsistencyTests, OrcaMoldenWithHAndIShellsMatchesGbw)
	{
		const auto root = nos_test_repo_root() / "tests" / "CuF2_i_func" / "71";
		WFN a(root / "calc.gbw", false), b(root / "calc_occupied.molden", false);
		a.delete_unoccupied_MOs();
		EXPECT_EQ(b.get_nmo(), 47);
		expect_same_density(a, b, 1e-6, "CuF2 i-function gbw vs its molden");
	}
	//write_pure_fchk writes fchk in the Gaussian convention, so the reader's pure conventions are checked against the bridge for
	//every l up to h, all in one basis that holds s to h on both atoms
	TEST(FormatConsistencyTests, DuskFchkMatchesBridge)
	{
		const int lmax = 5;
		const dusk::Input in = h2_input(lmax, { 0.0, 0.0, -0.7 }, { 0.0, 0.3, 0.7 }, [](const int l) { return dusk::BasisShell{ l, { 1.2, 0.5 + 0.1 * l }, { 0.4, 0.7 }, 1 }; });
		const dusk::Result r = dusk::make_scf(in).run();
		ASSERT_TRUE(r.converged);
		const auto tmp = std::filesystem::temp_directory_path() / ("nosphera2_dusk_roundtrip_l" + std::to_string(lmax) + ".fchk");
		write_pure_fchk(tmp, in, r.wfn, r.wfn.total_density(), r.energy);
		expect_same_density(wfn_from_dusk(r, in), WFN(tmp, false), 1e-6, "dusk pure fchk lmax " + std::to_string(lmax));
		std::filesystem::remove(tmp);
	}
	TEST(DuskHighAngularTests, IntegratesElectronCountToL10)
	{
		for (const int lmax : { 5, 10 })
		{
			WFN wave = dusk_h2(lmax);
			wave.delete_unoccupied_MOs();
			GridConfiguration config;
			config.partition_type = PartitionType::Becke;
			config.accuracy = 4;
			GridManager gm(config);
			ivec atom_list{ 0, 1 };
			gm.setup3DGridsForMolecule(wave, atom_list);
			const PartitionResults res = gm.calculatePartitionedCharges(wave);
			EXPECT_NEAR(res.overall_charges[PartitionResults::S_BECKE], 2.0, 1e-4) << "lmax " << lmax;
		}
	}

} // namespace NoSpherA2UnitTests
