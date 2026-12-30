//DUSK's determinant CASCI / full CI (dusk/ci.hpp) against PySCF 2.14: tests/ci_occ/ci_reference.py writes
//ref_<case>.txt from a 1e-12 RHF and fci.direct_spin1 (fix_spin_, conv_tol 1e-13) on the canonical orbitals, both in
//DUSK's cc-pVDZ (dusk/data/basis; PySCF's own Li cc-pVDZ differs). Compared: energies (1e-9); per root at 16 points
//rho_alpha, rho_beta and the on-top P2(r) of the spin-summed 2-RDM and of its alpha-beta block (1e-8; AO order and MO
//phases drop out); for water also G in the natural orbitals with each orbital's sign fixed by phi(r0) > 0 (5e-8: the
//NOs follow the 1e-9 SCF commutator of either side); and the CiRdm2 sum rules.
#include "pch.h"
#include <gtest/gtest.h>

#include "core/base/convenience.h"
#include "core/wfn/ccsd_density.h"
#include "core/analysis/ci_rdm2.h"
#include "core/wfn/wfn_class.h"
#include <dusk/ci.hpp>
#include <dusk/io.hpp>
#include <bite/grid.hpp>
#undef I

#include <fstream>
#include <map>
#include <sstream>

namespace
{
	std::filesystem::path ci_dir() { return nos_test_repo_root() / "tests" / "ci_occ"; }

	std::map<std::string, vec> read_ref(const std::string& name)
	{
		std::map<std::string, vec> r;
		std::ifstream in(ci_dir() / ("ref_" + name + ".txt"));
		std::string line;
		while (std::getline(in, line)) {
			std::istringstream l(line);
			std::string key, w;
			l >> key;
			if (key == "root") {
				l >> w;
				key += w;
				l >> w;
				key += "_" + w;
			}
			else if (key == "ncore") {
				double a, b, c;
				l >> a >> w >> b >> w >> c;
				r["ncore"] = { a };
				r["ncas"] = { b };
				r["nelecas"] = { c };
				continue;
			}
			double v;
			while (l >> v) r[key].push_back(v);
		}
		return r;
	}

	struct ci_ref
	{
		bite::Basis basis;
		dusk::SCF scf;
		dusk::Result r;
	};

	ci_ref tight_rhf(const std::string& xyz)
	{
		const dusk::Molecule mol = dusk::read_xyz(ci_dir() / xyz);
		const bite::Basis basis = dusk::load_basis(mol, "cc-pvdz");
		dusk::Options o;
		o.verbosity = 0;
		o.convergence.energy = 1e-12;
		o.convergence.commutator = 1e-9;
		o.convergence.gradient = 1e-8;
		o.convergence.density_rms = 1e-10;
		o.convergence.density_max = 1e-9;
		o.second_order = dusk::SecondOrder::Off; //as -occ: at these thresholds quasi-Newton steps leave the symmetric N2 at 2.0 A
		dusk::SCF scf(mol, basis, o);
		dusk::Result r = scf.run();
		EXPECT_TRUE(r.converged);
		return ci_ref{ basis, std::move(scf), std::move(r) };
	}

	//orbitals k0 .. k0 + n - 1 of the columns of C at p (bohr)
	vec orbitals_at(const bite::Basis& b, const dusk::Matrix& C, const int k0, const int n, const double* p)
	{
		vec ao(b.nbf()), phi(n, 0.0);
		bite::ao_values(b, 1, p, 0, ao.data());
		for (int t = 0; t < n; t++)
			for (int mu = 0; mu < static_cast<int>(ao.size()); mu++) phi[t] += C(mu, k0 + t) * ao[mu];
		return phi;
	}

	dusk::CIOptions active(const ci_ref& h, const int orbitals, const int electrons)
	{
		dusk::CIOptions o;
		o.frozen_core = electrons < 0 ? 0 : (h.r.wfn.nalpha + h.r.wfn.nbeta - electrons) / 2;
		o.active_orbitals = orbitals;
		o.active_electrons = electrons;
		o.multiplicity = 1;
		o.conv_residual = 1e-10; //residual / root gap is the density error: 1e-9 left 1.3e-8 in N2's second root at 2.0 A
		return o;
	}

	double element(const vec& G, const int n, const int t, const int u, const int v, const int w)
	{
		return G[((static_cast<size_t>(t) * n + u) * n + v) * n + w];
	}

	void check_case(const std::string& name, const std::string& xyz, const bool full_ci)
	{
		const std::map<std::string, vec> ref = read_ref(name);
		ASSERT_FALSE(ref.empty()) << "missing " << name;
		ci_ref h = tight_rhf(xyz);
		dusk::CIOptions o = active(h, full_ci ? -1 : static_cast<int>(ref.at("ncas")[0]), full_ci ? -1 : static_cast<int>(ref.at("nelecas")[0]));
		o.nroots = static_cast<int>(ref.at("nroots")[0]);
		const dusk::CIResult r = dusk::ci(h.scf, h.r, o);
		EXPECT_EQ(r.frozen_core, static_cast<int>(ref.at("ncore")[0]));
		ASSERT_EQ(static_cast<int>(r.roots.size()), o.nroots);
		const int n = r.active_orbitals, N = r.nalpha + r.nbeta;
		const vec& pts = ref.at("points");
		const int np = static_cast<int>(pts.size() / 3);
		//the RDMs of every root are over the canonical active orbitals
		vec2 phi(np);
		for (int p = 0; p < np; p++) phi[p] = orbitals_at(h.basis, h.r.wfn.C[0], r.frozen_core, n, &pts[static_cast<size_t>(p) * 3]);
		for (int k = 0; k < o.nroots; k++) {
			SCOPED_TRACE(name + " root " + std::to_string(k));
			const dusk::CIRoot& R = r.roots[k];
			EXPECT_NEAR(R.energy, ref.at("energies")[k], 1e-9);
			EXPECT_NEAR(R.s_squared, 0.0, 1e-7);
			const vec& G = R.dm2_total.a, & Gab = R.dm2[1].a, & ga = R.dm1[0].a, & gb = R.dm1[1].a;
			double sG = 0, sR = 0;
			for (int t = 0; t < n; t++)
				for (int v = 0; v < n; v++) sG += element(G, n, t, t, v, v);
			EXPECT_NEAR(sG, static_cast<double>(N) * (N - 1), 1e-9);
			//sum_v G_tuvv = (N - 1) gamma_tu
			for (int t = 0; t < n; t++)
				for (int u = 0; u < n; u++) {
					double s = 0;
					for (int v = 0; v < n; v++) s += element(G, n, t, u, v, v);
					sR = std::max(sR, std::abs(s - (N - 1) * (ga[static_cast<size_t>(t) * n + u] + gb[static_cast<size_t>(t) * n + u])));
				}
			EXPECT_LT(sR, 1e-9);
			const std::string rk = "root" + std::to_string(k) + "_";
			for (int p = 0; p < np; p++) {
				double ra = 0, rb = 0, p2 = 0, pab = 0;
				for (int t = 0; t < n; t++)
					for (int u = 0; u < n; u++) {
						const double pp = phi[p][t] * phi[p][u];
						ra += ga[static_cast<size_t>(t) * n + u] * pp;
						rb += gb[static_cast<size_t>(t) * n + u] * pp;
						for (int v = 0; v < n; v++)
							for (int w = 0; w < n; w++) {
								const double q = pp * phi[p][v] * phi[p][w];
								p2 += element(G, n, t, u, v, w) * q;
								pab += element(Gab, n, t, u, v, w) * q;
							}
					}
				EXPECT_NEAR(ra, ref.at(rk + "rho_a")[p], 1e-8);
				EXPECT_NEAR(rb, ref.at(rk + "rho_b")[p], 1e-8);
				EXPECT_NEAR(p2, ref.at(rk + "p2")[p], 1e-8);
				EXPECT_NEAR(pab, ref.at(rk + "p2ab")[p], 1e-8);
			}
		}
		if (ref.count("G_no")) {
			const dusk::CIRoot nat = dusk::rotate_rdms(r.roots[0], r.roots[0].U);
			const vec phi0 = orbitals_at(h.basis, nat.natural_orbitals, r.frozen_core, n, &pts[0]);
			vec sgn(n);
			for (int t = 0; t < n; t++) sgn[t] = phi0[t] < 0 ? -1.0 : 1.0;
			for (int t = 0; t < n; t++) EXPECT_NEAR(nat.occupations[r.frozen_core + t], ref.at("no_occ")[t], 1e-8);
			double worst = 0;
			const vec& G = ref.at("G_no");
			for (int t = 0; t < n; t++)
				for (int u = 0; u < n; u++)
					for (int v = 0; v < n; v++)
						for (int w = 0; w < n; w++)
							worst = std::max(worst, std::abs(sgn[t] * sgn[u] * sgn[v] * sgn[w] * element(nat.dm2_total.a, n, t, u, v, w)
								- G[((static_cast<size_t>(t) * n + u) * n + v) * n + w]));
			EXPECT_LT(worst, 5e-8);
		}
	}
}

TEST(CiOccTests, WaterCas44MatchesPyscf) { check_case("water_cas44", "water.xyz", false); }
TEST(CiOccTests, WaterCas66MatchesPyscf) { check_case("water_cas66", "water.xyz", false); }
TEST(CiOccTests, LiHFullCiMatchesPyscf) { check_case("lih_fci", "lih.xyz", true); }
TEST(CiOccTests, N2Cas66TwoRootsAt110MatchPyscf) { check_case("n2_110_cas66", "n2_110.xyz", false); }
TEST(CiOccTests, N2Cas66TwoRootsAt200MatchPyscf) { check_case("n2_200_cas66", "n2_200.xyz", false); }

//one determinant: CAS(6,3) of water holds only the RHF determinant, so the cumulant G_tuvw - (gamma_tu gamma_vw -
//1/2 gamma_tw gamma_vu) vanishes (closed shell, spin-summed) and the energy is the RHF one
TEST(CiOccTests, SingleDeterminantHasNoCumulant)
{
	ci_ref h = tight_rhf("water.xyz");
	const dusk::CIResult r = dusk::ci(h.scf, h.r, active(h, 3, 6));
	EXPECT_NEAR(r.roots[0].energy, h.r.energy, 1e-9);
	const int n = r.active_orbitals;
	const vec& G = r.roots[0].dm2_total.a;
	auto g = [&](const int a, const int b) { return r.roots[0].dm1_total.a[static_cast<size_t>(a) * n + b]; };
	double worst = 0;
	for (int t = 0; t < n; t++)
		for (int u = 0; u < n; u++)
			for (int v = 0; v < n; v++)
				for (int w = 0; w < n; w++)
					worst = std::max(worst, std::abs(element(G, n, t, u, v, w) - (g(t, u) * g(v, w) - 0.5 * g(t, w) * g(v, u))));
	EXPECT_LT(worst, 1e-12);
}

//The two sources of CiRdm2 agree: DUSK's CI vector written out as ORCA determinant strings (1a 1b 2a 2b ... order,
//so the coefficient takes the parity of moving every alpha past the betas below it) through ci_rdm2_from_dets, rotated
//to the natural orbitals, gives DUSK's own RDMs. The -occ route (molden + .ci_rdm2 beside the toml) is accepted by
//load_ci_rdm2, its molden's density is the CI's at the reference points and its 2-RDM's G_ttvv the CI's (1e-5: the
//route's SCF stops at commutator 1e-6)
TEST(CiOccTests, OccAndOrcaPrintSourcesGiveTheSameRdm2)
{
	ci_ref h = tight_rhf("water.xyz");
	const dusk::CIResult r = dusk::ci(h.scf, h.r, active(h, 4, 4));
	const int n = r.active_orbitals;
	const dusk::CIRoot nat = dusk::rotate_rdms(r.roots[0], r.roots[0].U);
	//ORCA strings from the canonical-orbital CI vector
	std::vector<std::pair<std::string, double>> dets;
	const vec& c = r.roots[0].c;
	const int nB = static_cast<int>(r.beta_strings.size());
	for (size_t ia = 0; ia < r.alpha_strings.size(); ia++)
		for (int ib = 0; ib < nB; ib++) {
			const double v = c[ia * nB + ib];
			if (v == 0.0) continue;
			const uint64_t a = r.alpha_strings[ia], b = r.beta_strings[ib];
			std::string s(n, '0');
			int swaps = 0, betas = 0;
			for (int t = 0; t < n; t++) {
				const bool x = a >> t & 1, y = b >> t & 1;
				if (x) swaps += betas;
				if (y) betas++;
				s[t] = x && y ? '2' : x ? 'u' : y ? 'd' : '0';
			}
			dets.emplace_back(s, swaps & 1 ? -v : v);
		}
	CiRdm2 orca;
	ci_rdm2_from_dets(dets, orca);
	//canonical -> natural, the rotation DUSK applied
	auto rot = [&](const vec& in, const int rank) {
		vec T = in;
		size_t pre = 1, post = T.size();
		for (int k = 0; k < rank; k++) {
			post /= n;
			vec out(T.size(), 0.0);
			for (size_t a = 0; a < pre; a++)
				for (int t = 0; t < n; t++)
					for (int j = 0; j < n; j++)
						for (size_t b = 0; b < post; b++) out[(a * n + j) * post + b] += r.roots[0].U(t, j) * T[(a * n + t) * post + b];
			T.swap(out);
			pre *= n;
		}
		return T;
	};
	const vec G = rot(orca.G, 4), Gab = rot(orca.Gab, 4), ga = rot(orca.g1[0], 2);
	double worst = 0;
	for (size_t i = 0; i < G.size(); i++) worst = std::max({ worst, std::abs(G[i] - nat.dm2_total.a[i]), std::abs(Gab[i] - nat.dm2[1].a[i]) });
	for (size_t i = 0; i < ga.size(); i++) worst = std::max(worst, std::abs(ga[i] - nat.dm1[0].a[i]));
	EXPECT_LT(worst, 1e-12);
	//the files the -occ route leaves are what load_ci_rdm2 reads
	const std::filesystem::path dir = std::filesystem::temp_directory_path() / "nos_ci_occ_feed";
	std::filesystem::remove_all(dir);
	std::filesystem::create_directories(dir);
	std::ofstream(dir / "water_cas.toml") << "threads = 2\n[scf]\ninput = \"" << (ci_dir() / "water.xyz").generic_string() << "\"\nmethod = \"casci\"\nbasis = \"cc-pvdz\"\n"
		"multiplicity = 1\nspherical = true\nci_active_orbitals = 4\nci_active_electrons = 4\n";
	std::ostringstream log;
	wavefunction_from_toml(dir / "water_cas.toml", 0, dir / "water_cas_scf.log", log);
	WFN w(dir / "water_cas.molden");
	const std::map<std::string, vec> ref = read_ref("water_cas44");
	const vec& pts = ref.at("points");
	for (size_t p = 0; p < pts.size() / 3; p++) {
		vec ao(h.basis.nbf());
		bite::ao_values(h.basis, 1, &pts[3 * p], 0, ao.data());
		double rho = 0;
		for (size_t m = 0; m < ao.size(); m++)
			for (size_t k = 0; k < ao.size(); k++) rho += (r.roots[0].D[0](m, k) + r.roots[0].D[1](m, k)) * ao[m] * ao[k];
		EXPECT_NEAR(w.compute_dens(d3{ pts[3 * p], pts[3 * p + 1], pts[3 * p + 2] }), rho, 1e-5 * std::max(1.0, rho)) << "point " << p;
	}
	CiRdm2 loaded;
	std::ostringstream why;
	ASSERT_TRUE(load_ci_rdm2(w, loaded, why)) << why.str() << log.str();
	EXPECT_EQ(loaded.first, r.frozen_core);
	EXPECT_EQ(loaded.n, n);
	//elements G_ttvv and Gab_ttvv do not depend on the natural orbitals' signs
	double same = 0;
	for (int t = 0; t < n; t++)
		for (int v = 0; v < n; v++) {
			const size_t i = loaded.at(t, t, v, v);
			same = std::max({ same, std::abs(loaded.G[i] - nat.dm2_total.a[i]), std::abs(loaded.Gab[i] - nat.dm2[1].a[i]) });
		}
	EXPECT_LT(same, 1e-5);
	std::filesystem::remove_all(dir);
}

//A DUSK molden is read with BITE's functions: normalised primitives, contractions renormalised by the reader (def2-SVP's
//coefficients are not unit); compute_dens screens primitives at density_accuracy
TEST(CiOccTests, DuskMoldenGivesTheScfDensity)
{
	const dusk::Molecule mol = dusk::read_xyz(ci_dir() / "water.xyz");
	const double pts[4][3] = { {-0.7, -0.6, -0.4}, {0.3, 0.2, 0.5}, {0.0, 1.0, -0.8}, {0.0, 0.0, 0.25} };
	for (const char* name : { "def2-svp", "cc-pvdz" }) {
		const bite::Basis basis = dusk::load_basis(mol, name);
		dusk::Options o;
		o.verbosity = 0;
		dusk::SCF scf(mol, basis, o);
		const dusk::Result r = scf.run();
		const std::filesystem::path f = std::filesystem::temp_directory_path() / (std::string("nos_dusk_") + name + ".molden");
		dusk::write_molden(f, mol, basis, r.wfn);
		WFN w(f);
		const dusk::Matrix D = r.wfn.total_density();
		for (int p = 0; p < 4; p++) {
			vec ao(basis.nbf());
			bite::ao_values(basis, 1, pts[p], 0, ao.data());
			double rho = 0;
			for (size_t m = 0; m < ao.size(); m++)
				for (size_t k = 0; k < ao.size(); k++) rho += D(m, k) * ao[m] * ao[k];
			EXPECT_NEAR(w.compute_dens(d3{ pts[p][0], pts[p][1], pts[p][2] }), rho, 1e-6 * rho) << name << " point " << p;
		}
		std::filesystem::remove(f);
	}
}
