//Probability density analysis (-pda): |Psi|^2, its gradient, the matching of electrons, and the weights of H2, whose
//HF arrangements have to be 50 % covalent and 2 x 25 % ionic because the two electrons are independent. The CAS(2,2)
//weights in STO-3G were checked with a separate Python program (own sampler, own minimiser): 81.0, 9.7, 9.3 %.
#include "pch.h"
#include <gtest/gtest.h>

#include "core/analysis/ci_rdm2.h"
#include "core/analysis/pda.h"
#include "core/base/convenience.h"
#include "core/wfn/ccsd_density.h"
#include "core/wfn/wfn_class.h"

#include <fstream>
#include <random>
#include <sstream>

namespace
{
	//<name>.xyz and <name>.toml in an own folder, run through -occ's route; returns the path without extension
	std::filesystem::path dusk(const std::string& name, const std::string& xyz, const std::string& keys, double* energy = nullptr)
	{
		const std::filesystem::path dir = std::filesystem::temp_directory_path() / ("nos_pda_" + name);
		std::filesystem::remove_all(dir);
		std::filesystem::create_directories(dir);
		std::ofstream(dir / (name + ".xyz")) << xyz;
		std::ofstream(dir / (name + ".toml")) << "threads = 2\n[scf]\ninput = \"" << (dir / (name + ".xyz")).generic_string() << "\"\nmultiplicity = 1\nspherical = true\n" << keys;
		std::ostringstream log;
		wavefunction_from_toml(dir / (name + ".toml"), 0, dir / (name + "_scf.log"), log);
		const size_t e = log.str().find("root 0: E = ");
		if (energy) *energy = e == std::string::npos ? 0.0 : std::stod(log.str().substr(e + 12));
		return dir / name;
	}
	const std::string h2 = "2\n\nH 0 0 0\nH 0 0 0.7408\n", water = "3\n\nO 0 0 0\nH 0.7572 0.5865 0\nH -0.7572 0.5865 0\n";
	const std::string cas22 = "method = \"casci\"\nbasis = \"sto-3g\"\nci_active_orbitals = 2\nci_active_electrons = 2\n";
	const std::string cas44 = "method = \"casci\"\nbasis = \"cc-pvdz\"\nci_active_orbitals = 4\nci_active_electrons = 4\n";

	vec scattered(const WFN& w, const int n, const unsigned seed)
	{
		std::mt19937 rng(seed);
		std::normal_distribution<double> g;
		vec R(size_t(3) * n);
		for (int e = 0; e < n; e++)
			for (int x = 0; x < 3; x++) R[size_t(3) * e + x] = w.get_atom_coordinate(e % w.get_ncen(), x) + 0.6 * g(rng);
		return R;
	}

	void expect_gradient(const pda::psi& p, vec R, const double tolerance)
	{
		pda::psi::work k;
		vec g(R.size());
		p.minus_ln_p(R.data(), k, g.data());
		for (size_t i = 0; i < R.size(); i++) {
			const double x = R[i], h = 1e-4;
			R[i] = x + h;
			const double up = p.minus_ln_p(R.data(), k, nullptr);
			R[i] = x - h;
			const double down = p.minus_ln_p(R.data(), k, nullptr);
			R[i] = x;
			EXPECT_NEAR(g[i], (up - down) / (2 * h), tolerance * (1.0 + std::abs(g[i]))) << "coordinate " << i;
		}
	}

	double weight(const pda::result& r, const int a, const int b)
	{
		const auto it = r.bonds.at(0).weight.find({ a, b });
		return it == r.bonds.at(0).weight.end() ? 0.0 : it->second;
	}
}

TEST(Pda, OrbitalsAreTheWfnsAndTheGradientIsTheDerivative)
{
	const WFN w(nos_test_repo_root() / "tests" / "epoxide_gbw" / "epoxide.gbw");
	const pda::psi p(w);
	//computeMO leaves out primitives below the accuracy setting's cut-off, -pda has its own at exp(-46)
	const double cutoff = std::exchange(constants::exp_cutoff, -46.0);
	EXPECT_EQ(p.n_el[0], 12);
	EXPECT_EQ(p.n_el[1], 12);
	const vec R = scattered(w, p.n(), 5);
	vec phi(p.n_orb);
	for (int e = 0; e < p.n(); e++) {
		p.orbitals(&R[size_t(3) * e], phi.data(), nullptr);
		for (int m = 0; m < p.n_orb; m++) EXPECT_NEAR(phi[m], w.computeMO({ R[size_t(3) * e], R[size_t(3) * e + 1], R[size_t(3) * e + 2] }, m), 1e-10);
	}
	constants::exp_cutoff = cutoff;
	expect_gradient(p, R, 1e-5);
}

TEST(Pda, MatchFindsThePermutation)
{
	const vec A = { 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3 }, B = { 0, 0, 3.05, 0, 0, 0.1, 1, 0, 0, 0, 2, 0 };
	ivec q;
	EXPECT_NEAR(pda::match(A.data(), B.data(), 4, q), 0.1, 1e-12);
	EXPECT_EQ(q, (ivec{ 1, 2, 3, 0 }));
}

TEST(Pda, HydrogenWeights)
{
	const std::filesystem::path base = dusk("h2", h2, cas22);
	const WFN w(base.string() + ".molden");
	pda::settings s;
	s.samples = 6400;
	//the natural orbital of the CI is sigma_g in this basis: its determinant is HF's
	CiDets hf;
	hf.dets = { { "20", 1.0 } };
	const pda::result a = pda::analyse(w, pda::psi(w, hf), s);
	EXPECT_EQ(a.lost, 0);
	ASSERT_EQ(a.clusters.size(), 3u);
	EXPECT_NEAR(weight(a, 1, 1), 0.50, 0.03);
	EXPECT_NEAR(weight(a, 2, 0), 0.25, 0.03);
	EXPECT_NEAR(weight(a, 0, 2), 0.25, 0.03);
	CiDets ci;
	std::ostringstream log;
	ASSERT_TRUE(load_ci_dets(w, ci, log)) << log.str();
	const pda::result b = pda::analyse(w, pda::psi(w, ci), s);
	EXPECT_NEAR(weight(b, 1, 1), 0.815, 0.03);
	EXPECT_NEAR(weight(b, 2, 0) + weight(b, 0, 2), 0.185, 0.03);
	//the covalent pair is one alpha and one beta electron, whichever side the alpha one is on
	EXPECT_NEAR(b.clusters[0].corr[1], -1.0, 1e-12);
	EXPECT_EQ(pda::describe(w, b.bonded, pda::sites(w, b.bonded, b.clusters[0].R.data(), 2)), "H1-H2 1:1");
	//the same seed gives the same table
	EXPECT_EQ(pda::analyse(w, pda::psi(w, ci), s).clusters[0].weight, b.clusters[0].weight);
}

//DUSK's determinants over the canonical orbitals, in ORCA's phase, turned to the natural ones: they have to rebuild the
//2-RDM DUSK wrote itself. A phase slip in one alpha-beta string pair shows here and nowhere in the energies
TEST(Pda, DuskDeterminantsRebuildItsPairDensity)
{
	const std::filesystem::path base = dusk("water", water, cas44);
	const WFN w(base.string() + ".molden");
	std::ostringstream log;
	CiRdm2 r, own;
	CiDets d;
	ASSERT_TRUE(load_ci_rdm2(w, r, log)) << log.str();
	ASSERT_TRUE(load_ci_dets(w, d, log)) << log.str();
	EXPECT_EQ(d.first, 3);
	ci_rdm2_from_dets(d.dets, own);
	ASSERT_EQ(own.n, r.n);
	const int n = r.n;
	double worst = 0.0, largest = 0.0;
	for (int a = 0; a < n; a++)
		for (int b = 0; b < n; b++)
			for (int c = 0; c < n; c++)
				for (int e = 0; e < n; e++) {
					double v = 0.0;
					for (int t = 0; t < n; t++)
						for (int u = 0; u < n; u++)
							for (int x = 0; x < n; x++)
								for (int y = 0; y < n; y++) v += d.U[t * n + a] * d.U[u * n + b] * d.U[x * n + c] * d.U[y * n + e] * own.Gab[own.at(t, u, x, y)];
					worst = std::max(worst, std::abs(v - r.Gab[r.at(a, b, c, e)]));
					largest = std::max(largest, std::abs(v));
				}
	EXPECT_GT(largest, 0.5);
	EXPECT_LT(worst, 2e-6);
	expect_gradient(pda::psi(w, d), scattered(w, 10, 11), 1e-5);
	//the determinants are enough on their own, those of another active space are refused
	std::filesystem::remove(base.string() + ".ci_rdm2");
	CiDets again;
	EXPECT_TRUE(load_ci_dets(w, again, log)) << log.str();
	d.first = 2;
	ASSERT_TRUE(write_ci_dets(base.string() + ".ci_dets", d));
	EXPECT_FALSE(load_ci_dets(w, again, log));
}

//Psi = D1 + D2 where the matrix of D2 is singular: with an inverse in place of the adjugate the forces are noise there
TEST(Pda, GradientWhereOneDeterminantVanishes)
{
	const std::filesystem::path base = dusk("h2node", h2, cas22);
	const WFN w(base.string() + ".molden");
	CiDets d;
	d.dets = { { "20", 0.8 }, { "02", -0.6 } };
	const pda::psi p(w, d);
	const double mid = 0.5 * w.get_atom_coordinate(1, 2);
	expect_gradient(p, { 0.1, 0.0, mid, 0.0, 0.2, 0.3 }, 1e-6); //sigma_u is 0 for the first electron
	const WFN e(nos_test_repo_root() / "tests" / "epoxide_gbw" / "epoxide.gbw");
	const pda::psi q(e);
	vec R = scattered(e, q.n(), 9);
	pda::psi::work k;
	for (int x = 0; x < 3; x++) R[3 + x] = R[x] + (x == 0 ? 1e-7 : 0.0); //two alpha electrons all but on one point
	vec g(R.size());
	q.minus_ln_p(R.data(), k, g.data());
	//Psi is linear in their distance there: d(-ln p)/dx = -2 / d, equal and opposite to about d
	EXPECT_NEAR(g[3] * 1e-7, -2.0, 1e-3);
	EXPECT_NEAR(g[0] * 1e-7, 2.0, 1e-3);
}

TEST(Pda, WaterMaximaAreMaximaAndReadAsLewisStructure)
{
	const std::filesystem::path base = dusk("waterhf", water, "method = \"casci\"\nbasis = \"cc-pvdz\"\nci_active_orbitals = 2\nci_active_electrons = 2\n");
	const WFN w(base.string() + ".molden");
	CiDets hf;
	hf.first = 4;
	hf.dets = { { "20", 1.0 } };
	const pda::psi p(w, hf);
	pda::settings s;
	s.samples = 640;
	const pda::result r = pda::analyse(w, p, s);
	EXPECT_EQ(r.lost, 0);
	ASSERT_FALSE(r.clusters.empty());
	EXPECT_EQ(pda::describe(w, r.bonded, pda::sites(w, r.bonded, r.clusters[0].R.data(), 10)), "O1-H2 2:0, O1-H3 2:0, O1 4");
	//an alpha and a beta electron on every spot: they are coupled with each other and with nobody else
	const vec& R0 = r.clusters[0].R;
	for (int a = 0; a < 5; a++)
		for (int b = 5; b < 10; b++) {
			const bool together = std::hypot(R0[3 * a] - R0[3 * b], R0[3 * a + 1] - R0[3 * b + 1], R0[3 * a + 2] - R0[3 * b + 2]) < s.d_sim;
			EXPECT_NEAR(r.clusters[0].corr[a * 10 + b], together ? -1.0 : 0.0, 1e-12) << a << " " << b;
		}
	double sum = 0.0;
	std::mt19937 rng(1);
	std::normal_distribution<double> g;
	pda::psi::work k;
	for (const pda::cluster& c : r.clusters) {
		sum += c.weight;
		const double f = p.minus_ln_p(c.R.data(), k, nullptr);
		for (int t = 0; t < 50; t++) {
			vec R = c.R;
			for (double& x : R) x += 0.01 * g(rng);
			EXPECT_GT(p.minus_ln_p(R.data(), k, nullptr), f - 1e-5);
		}
	}
	EXPECT_NEAR(sum, 1.0, 1e-12);
}

//The unpaired electron above the plane of CH3 is as close to every C-H bond, and in the plane through the carbon,
//to rounding: it stays with the carbon. So it does when it leans to a hydrogen's far side, between the other two
TEST(Pda, AnElectronAsCloseToSeveralBondsIsInNone)
{
	const WFN w(nos_test_repo_root() / "tests" / "ch3_occ" / "ch3.owf.fchk");
	const ivec2 bonds = { { 0, 1 }, { 0, 2 }, { 0, 3 } };
	d3 C, a, b;
	for (int x = 0; x < 3; x++) {
		C[x] = w.get_atom_coordinate(0, x);
		a[x] = w.get_atom_coordinate(1, x) - w.get_atom_coordinate(3, x);
		b[x] = w.get_atom_coordinate(2, x) - w.get_atom_coordinate(3, x);
	}
	d3 up = { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
	const double l = std::hypot(up[0], up[1], up[2]);
	vec R(18);
	for (int x = 0; x < 3; x++) {
		R[x] = R[3 + x] = C[x];
		R[6 + x] = C[x] + 0.6 * up[x] / l;
		R[9 + x] = C[x] + 0.4 * (w.get_atom_coordinate(2, x) - C[x]);
		R[12 + x] = C[x] + 0.6 * up[x] / l + 1e-6 * (w.get_atom_coordinate(3, x) - C[x]);
		R[15 + x] = C[x] + 0.6 * up[x] / l - 0.06 * (w.get_atom_coordinate(3, x) - C[x]);
	}
	const std::vector<pda::site> s = pda::sites(w, bonds, R.data(), 6);
	EXPECT_EQ(s[0].kind, pda::site::core);
	EXPECT_EQ(s[1].kind, pda::site::core);
	for (const int e : { 2, 4, 5 }) {
		EXPECT_EQ(s[e].kind, pda::site::lone) << e;
		EXPECT_EQ(s[e].atom, 0) << e;
	}
	EXPECT_EQ(s[3].kind, pda::site::shared);
	EXPECT_EQ(s[3].bond, 1);
}

//The water CASCI(8,6) of ci_virtuals = "valence" lies between the one on canonical virtuals and ORCA 6.1.1's CASSCF(8,6)
TEST(Pda, ValenceVirtualsMakeABetterActiveSpace)
{
	const std::string cas86 = "method = \"casci\"\nbasis = \"cc-pvdz\"\nci_active_orbitals = 6\nci_active_electrons = 8\n";
	double E_canonical = 0.0, E_valence = 0.0;
	const WFN canonical(dusk("canonical", water, cas86, &E_canonical).string() + ".molden");
	const std::filesystem::path base = dusk("valence", water, cas86 + "ci_virtuals = \"valence\"\n", &E_valence);
	EXPECT_LT(E_valence, E_canonical - 0.03);
	EXPECT_GT(E_valence, -76.079744548); //ORCA CASSCF: no orbitals of this active space go below it
	const WFN valence(base.string() + ".molden");
	//the antibonding natural orbitals hold what the CASSCF ones hold (0.0228, 0.0219), not the 0.004 of the diffuse ones
	double low = 0.0, high = 0.0;
	for (int m = 5; m < 7; m++) {
		low += canonical.get_MO_occ(m);
		high += valence.get_MO_occ(m);
	}
	EXPECT_LT(low, 0.01);
	EXPECT_NEAR(high, 0.0434, 1e-3);
	CiDets d;
	std::ostringstream log;
	ASSERT_TRUE(load_ci_dets(valence, d, log)) << log.str(); //the determinants still fit the orbitals written
	EXPECT_NE(log.str().find("determinants"), std::string::npos);
}
