//occ's determinant CASCI / full CI (occ/src/qm/cc/ci.cpp) against PySCF 2.14: tests/ci_occ/ci_reference.py writes
//ref_<case>.txt from a 1e-12 RHF and fci.direct_spin1 (fix_spin_, conv_tol 1e-13) on the canonical orbitals, both in
//occ's cc-pVDZ (PySCF's own Li cc-pVDZ differs). Compared: energies (1e-9); per root at 16 points rho_alpha,
//rho_beta and the on-top P2(r) of the spin-summed 2-RDM and of its alpha-beta block (1e-8; AO order and MO phases
//drop out); for water also G in the natural orbitals with each orbital's sign fixed by phi(r0) > 0 (5e-8: the NOs
//follow the 1e-9 SCF commutator of either side); and the CiRdm2 sum rules.
#include "pch.h"
#include <gtest/gtest.h>

#include "core/base/convenience.h"
#include "core/wfn/ccsd_density.h"
#include "core/analysis/ci_rdm2.h"
#include "core/wfn/wfn_class.h"
#include <occ/io/occ_input.h>
#include <occ/gto/gto.h>
#include <occ/io/xyz.h>
#include <occ/qm/cc/ci.h>
#include <occ/numint/molecular_grid.h>
#include <occ/qm/hf.h>
#include <occ/qm/scf.h>
#include <spdlog/spdlog.h>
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

	occ::qm::Wavefunction tight_rhf(const std::string& xyz)
	{
		spdlog::set_level(spdlog::level::err);
		std::stringstream s;
		s << std::ifstream(ci_dir() / xyz).rdbuf();
		const auto mol = occ::io::molecule_from_xyz_string(s.str());
		auto basis = occ::gto::AOBasis::load(mol.atoms(), "cc-pvdz");
		basis.set_pure(true);
		occ::qm::HartreeFock hf(basis);
		occ::qm::SCF<occ::qm::HartreeFock> scf(hf, occ::qm::SpinorbitalKind::Restricted);
		scf.convergence_settings.energy_threshold = 1e-12;
		scf.convergence_settings.commutator_threshold = 1e-9;
		scf.compute_scf_energy();
		return scf.wavefunction();
	}

	double element(const occ::Vec& G, const int n, const int t, const int u, const int v, const int w)
	{
		return G[((static_cast<size_t>(t) * n + u) * n + v) * n + w];
	}

	void check_case(const std::string& name, const std::string& xyz, const bool full_ci)
	{
		const std::map<std::string, vec> ref = read_ref(name);
		ASSERT_FALSE(ref.empty()) << "missing " << name;
		const occ::qm::Wavefunction scf = tight_rhf(xyz);
		occ::qm::cc::CIOptions o;
		o.nroots = static_cast<int>(ref.at("nroots")[0]);
		o.tol = 1e-10; //residual / root gap is the density error: 1e-9 left 1.3e-8 in N2's second root at 2.0 A
		if (full_ci)
			o.n_internal = 0;
		else {
			o.n_active = static_cast<int>(ref.at("ncas")[0]);
			o.n_active_electrons = static_cast<int>(ref.at("nelecas")[0]);
		}
		const occ::qm::cc::CIResult r = occ::qm::cc::casci(scf, o);
		EXPECT_EQ(r.n_internal, static_cast<int>(ref.at("ncore")[0]));
		ASSERT_EQ(static_cast<int>(r.roots.size()), o.nroots);
		const int n = r.n_active, N = r.n_alpha + r.n_beta;
		const vec& pts = ref.at("points");
		const int np = static_cast<int>(pts.size() / 3);
		occ::Mat3N P(3, np);
		for (int p = 0; p < np; p++)
			for (int d = 0; d < 3; d++) P(d, p) = pts[static_cast<size_t>(p) * 3 + d];
		const occ::Mat phi = occ::gto::evaluate_basis(scf.basis, P, 0).phi * r.natural.mo.C.middleCols(r.n_internal, n);
		for (int k = 0; k < o.nroots; k++) {
			SCOPED_TRACE(name + " root " + std::to_string(k));
			const occ::qm::cc::CIRoot& R = r.roots[k];
			EXPECT_NEAR(R.energy, ref.at("energies")[k], 1e-9);
			EXPECT_NEAR(R.s2, 0.0, 1e-7);
			double sG = 0, sR = 0;
			for (int t = 0; t < n; t++)
				for (int v = 0; v < n; v++) sG += element(R.G, n, t, t, v, v);
			EXPECT_NEAR(sG, static_cast<double>(N) * (N - 1), 1e-9);
			//sum_v G_tuvv = (N - 1) gamma_tu
			for (int t = 0; t < n; t++)
				for (int u = 0; u < n; u++) {
					double s = 0;
					for (int v = 0; v < n; v++) s += element(R.G, n, t, u, v, v);
					sR = std::max(sR, std::abs(s - (N - 1) * (R.g1a[static_cast<size_t>(t) * n + u] + R.g1b[static_cast<size_t>(t) * n + u])));
				}
			EXPECT_LT(sR, 1e-9);
			const std::string rk = "root" + std::to_string(k) + "_";
			for (int p = 0; p < np; p++) {
				double ra = 0, rb = 0, p2 = 0, pab = 0;
				for (int t = 0; t < n; t++)
					for (int u = 0; u < n; u++) {
						const double pp = phi(p, t) * phi(p, u);
						ra += R.g1a[static_cast<size_t>(t) * n + u] * pp;
						rb += R.g1b[static_cast<size_t>(t) * n + u] * pp;
						for (int v = 0; v < n; v++)
							for (int w = 0; w < n; w++) {
								const double q = pp * phi(p, v) * phi(p, w);
								p2 += element(R.G, n, t, u, v, w) * q;
								pab += element(R.Gab, n, t, u, v, w) * q;
							}
					}
				EXPECT_NEAR(ra, ref.at(rk + "rho_a")[p], 1e-8);
				EXPECT_NEAR(rb, ref.at(rk + "rho_b")[p], 1e-8);
				EXPECT_NEAR(p2, ref.at(rk + "p2")[p], 1e-8);
				EXPECT_NEAR(pab, ref.at(rk + "p2ab")[p], 1e-8);
			}
		}
		if (ref.count("G_no")) {
			vec sgn(n);
			for (int t = 0; t < n; t++) sgn[t] = phi(0, t) < 0 ? -1.0 : 1.0;
			for (int t = 0; t < n; t++) EXPECT_NEAR(r.occupations[r.n_internal + t], ref.at("no_occ")[t], 1e-8);
			double worst = 0;
			const vec& G = ref.at("G_no");
			for (int t = 0; t < n; t++)
				for (int u = 0; u < n; u++)
					for (int v = 0; v < n; v++)
						for (int w = 0; w < n; w++)
							worst = std::max(worst, std::abs(sgn[t] * sgn[u] * sgn[v] * sgn[w] * element(r.roots[0].G, n, t, u, v, w)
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
	const occ::qm::Wavefunction scf = tight_rhf("water.xyz");
	occ::qm::cc::CIOptions o;
	o.n_active = 3;
	o.n_active_electrons = 6;
	const occ::qm::cc::CIResult r = occ::qm::cc::casci(scf, o);
	EXPECT_NEAR(r.roots[0].energy, scf.energy.total, 1e-9);
	const int n = r.n_active;
	auto g = [&](const int a, const int b) { return r.roots[0].g1a[static_cast<size_t>(a) * n + b] + r.roots[0].g1b[static_cast<size_t>(a) * n + b]; };
	double worst = 0;
	for (int t = 0; t < n; t++)
		for (int u = 0; u < n; u++)
			for (int v = 0; v < n; v++)
				for (int w = 0; w < n; w++)
					worst = std::max(worst, std::abs(element(r.roots[0].G, n, t, u, v, w) - (g(t, u) * g(v, w) - 0.5 * g(t, w) * g(v, u))));
	EXPECT_LT(worst, 1e-12);
}

//The two sources of CiRdm2 agree: occ's CI vector written out as ORCA determinant strings (1a 1b 2a 2b ... order,
//so the coefficient takes the parity of moving every alpha past the betas below it) through ci_rdm2_from_dets, rotated
//to the natural orbitals, gives occ's own RDMs; and the -occ route (ci_from_occ_input: molden + .ci_rdm2 beside the
//toml) is accepted by load_ci_rdm2 with the same 2-RDM, so the exact DI/lambda and ELIA see identical input, and the
//density of the molden integrates to the 10 electrons (occ writes coefficients of normalised primitives, which the
//reader took as bare ones until it recognised occ's title: formaldehyde in def2-SVP integrated to 96.7 of 16)
TEST(CiOccTests, OccAndOrcaPrintSourcesGiveTheSameRdm2)
{
	const std::filesystem::path dir = std::filesystem::temp_directory_path() / "nos_ci_occ_feed";
	std::filesystem::remove_all(dir);
	std::filesystem::create_directories(dir);
	std::filesystem::copy_file(ci_dir() / "water.xyz", dir / "water.xyz");
	std::ofstream(dir / "water_cas.toml") << "threads = 2\n[scf]\ninput = \"water.xyz\"\nmethod = \"casci\"\nbasis = \"cc-pvdz\"\n"
		"multiplicity = 1\nspherical = true\nci_active_orbitals = 4\nci_active_electrons = 4\n";
	const std::filesystem::path cwd = std::filesystem::current_path();
	std::filesystem::current_path(dir);
	std::ostringstream log;
	occ::io::OccInput config = occ::io::read_occ_input_file((dir / "water_cas.toml").string());
	const occ::qm::cc::CIResult r = ci_from_occ_input((dir / "water_cas.toml").string(), config, log);
	std::filesystem::current_path(cwd);
	const int n = r.n_active;
	//ORCA strings from the canonical-orbital CI vector
	std::vector<std::pair<std::string, double>> dets;
	const occ::Vec& c = r.roots[0].c;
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
	//canonical -> natural, the rotation occ applied
	auto rot = [&](const vec& in, const int rank) {
		vec T = in;
		size_t pre = 1, post = T.size();
		for (int k = 0; k < rank; k++) {
			post /= n;
			vec out(T.size(), 0.0);
			for (size_t a = 0; a < pre; a++)
				for (int t = 0; t < n; t++)
					for (int j = 0; j < n; j++)
						for (size_t b = 0; b < post; b++) out[(a * n + j) * post + b] += r.U(t, j) * T[(a * n + t) * post + b];
			T.swap(out);
			pre *= n;
		}
		return T;
	};
	const vec G = rot(orca.G, 4), Gab = rot(orca.Gab, 4), ga = rot(orca.g1[0], 2);
	double worst = 0;
	for (size_t i = 0; i < G.size(); i++) worst = std::max({ worst, std::abs(G[i] - r.roots[0].G[i]), std::abs(Gab[i] - r.roots[0].Gab[i]) });
	for (size_t i = 0; i < ga.size(); i++) worst = std::max(worst, std::abs(ga[i] - r.roots[0].g1a[i]));
	EXPECT_LT(worst, 1e-12);
	//the files the -occ route left are what load_ci_rdm2 reads
	WFN w(dir / "water_cas.molden");
	occ::numint::MolecularGrid grid(r.natural.basis);
	grid.populate_molecular_grid_points();
	const auto& pts = grid.get_molecular_grid_points();
	double nel = 0;
	for (int p = 0; p < pts.weights().size(); p++) nel += w.compute_dens(d3{ pts.points()(0, p), pts.points()(1, p), pts.points()(2, p) }) * pts.weights()(p);
	EXPECT_NEAR(nel, 10.0, 1e-4);
	CiRdm2 loaded;
	std::ostringstream why;
	ASSERT_TRUE(load_ci_rdm2(w, loaded, why)) << why.str();
	EXPECT_EQ(loaded.first, r.n_internal);
	EXPECT_EQ(loaded.n, n);
	double same = 0;
	for (size_t i = 0; i < loaded.G.size(); i++) same = std::max({ same, std::abs(loaded.G[i] - r.roots[0].G[i]), std::abs(loaded.Gab[i] - r.roots[0].Gab[i]) });
	EXPECT_EQ(same, 0.0);
	std::filesystem::remove_all(dir);
}
