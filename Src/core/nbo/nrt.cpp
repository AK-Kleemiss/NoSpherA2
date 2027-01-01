#include "pch.h"
#include "nbo.h"
#include "dense_la.h"
#include "constants.h"
#include "wfn_class.h"

#include <chrono>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>

using namespace la;

//NRT minimizes ||Gamma - sum_a w_a Gamma_a||_F over simplex weights w.

namespace
{
	//Per-slot candidate budget
	constexpr int NRT_PER_SLOT = 64;

	//Leading eigenpair on block idx by warm-started power iteration; where that stalls or meets a negative dominant
	//eigenvalue, inverse iteration from the warm vector, and the full symmetric solve without one
	double leading_block(const dMatrix2& R, const ivec& idx, vec& v,
						 const dMatrix2* minus = nullptr, const vec* warm = nullptr)
	{
		const int k = static_cast<int>(idx.size());
		dMatrix2 B(k, k);
		for (int i = 0; i < k; i++)
			for (int j = 0; j < k; j++)
				B(i, j) = minus ? R(idx[i], idx[j]) - (*minus)(idx[i], idx[j])
								: R(idx[i], idx[j]);

		const auto embed = [&](const vec& x) {
			v.assign(R.extent(0), 0.0);
			for (int i = 0; i < k; i++) v[idx[i]] = x[i];
		};
		const auto normalize = [](vec& x) {
			const double nx = norm(x);
			for (double& e : x) e /= nx;
		};

		if (warm) {
			vec x(k), y(k);
			for (int i = 0; i < k; i++) x[i] = (*warm)[idx[i]];
			const double nx = norm(x);
			if (nx > 0.0) {
				for (double& e : x) e /= nx;
				for (int it = 0; it < 30; it++) {
					for (int i = 0; i < k; i++) {
						double s = 0.0;
						for (int j = 0; j < k; j++) s += B(i, j) * x[j];
						y[i] = s;
					}
					const double ny = norm(y);
					if (ny == 0.0) break;
					for (double& e : y) e /= ny;
					//Up to sign: a dominant negative eigenvalue flips y each step and must reach the fallback
					double dm = 0.0, dp = 0.0;
					for (int i = 0; i < k; i++) {
						dm += (y[i] - x[i]) * (y[i] - x[i]);
						dp += (y[i] + x[i]) * (y[i] + x[i]);
					}
					const double d = std::sqrt(std::min(dm, dp));
					x.swap(y);
					if (d < 1e-12) {
						const double lam = dotv(x, mv(B, x));
						if (lam > 0.0) { embed(x); return lam; }
						break;
					}
				}
			}
		}

		if (warm && k > 2) {
			//lambda_max from the eigenvalues alone, then sigma - B is positive definite for sigma just above it
			const double lam = sym_eigvals(B)[k - 1];
			dMatrix2 A(k, k);
			for (int i = 0; i < k; i++)
				for (int j = 0; j < k; j++) A(i, j) = -B(i, j);
			for (int i = 0; i < k; i++) A(i, i) += lam + 1e-9 * std::max(1.0, std::abs(lam));
			vec L, x(k);
			const bool pd = cholesky(A, L);
			for (int i = 0; i < k; i++) x[i] = (*warm)[idx[i]];
			if (pd && norm(x) > 0.0) {
				normalize(x);
				for (int it = 0; it < 20; it++) {
					vec y = x;
					cholesky_solve(L, k, y);
					normalize(y);
					if (dotv(y, x) < 0.0)
						for (double& e : y) e = -e;
					double d = 0.0;
					for (int i = 0; i < k; i++) d += (y[i] - x[i]) * (y[i] - x[i]);
					d = std::sqrt(d);
					x.swap(y);
					if (d < 1e-13) { embed(x); return lam; }
				}
			}
		}
		vec ew;
		dMatrix2 ev;
		sym_eig(B, ew, ev);
		embed(col(ev, k - 1));
		return ew[k - 1];
	}

	//x^T A x on the nonzero block idx
	double block_quad(const dMatrix2& A, const ivec& idx, const vec& x)
	{
		const int k = static_cast<int>(idx.size());
		double s = 0.0;
		for (int i = 0; i < k; i++) {
			double r = 0.0;
			for (int j = 0; j < k; j++) r += A(idx[i], idx[j]) * x[idx[j]];
			s += x[idx[i]] * r;
		}
		return s;
	}

	//A += s x x^T on the nonzero block idx
	void rank1_block(dMatrix2& A, const ivec& idx, const double s, const vec& x)
	{
		const int k = static_cast<int>(idx.size());
		for (int i = 0; i < k; i++) {
			const double xi = s * x[idx[i]];
			for (int j = 0; j < k; j++) A(idx[i], idx[j]) += xi * x[idx[j]];
		}
	}

	//Resonance structure: bond multiplicities off the diagonal, lone pairs on it.  Cores are excluded,
	//as in NBO's own output: they are in every structure and distinguish none
	struct Topology {
		int n = 0;
		ivec t;
		std::vector<ivec> mc;  //k-centre units (-nbo_centres): sorted atoms, the list sorted, a 3c-4e unit listed twice

		Topology() = default;
		explicit Topology(const int na) : n(na), t(static_cast<size_t>(na) * na, 0) {}
		int& at(const int a, const int b) { return t[static_cast<size_t>(a) * n + b]; }
		int at(const int a, const int b) const { return t[static_cast<size_t>(a) * n + b]; }
		void set(const int a, const int b, const int v) { at(a, b) = v; at(b, a) = v; }
		int units_on(const int a) const
		{
			int u = 0;
			for (const ivec& m : mc) u += std::binary_search(m.begin(), m.end(), a);
			return u;
		}
		//mc = s's units under the atom map old -> p[old]
		void place_units(const Topology& s, const ivec& p)
		{
			mc.clear();
			for (ivec m : s.mc) {
				for (int& a : m) a = p[a];
				std::sort(m.begin(), m.end());
				mc.push_back(std::move(m));
			}
			std::sort(mc.begin(), mc.end());
		}

		//orbitals on the atom: lone pairs plus bond multiplicities plus units.  A unit is one orbital per centre however
		//many pairs it holds (3c-4e: 3 AOs, 2 pairs), so its m copies count once; per copy put a 4C unit's new centre over cap
		int used(const int a) const
		{
			int u = at(a, a);
			for (size_t q = 0; q < mc.size(); q++)
				u += (q == 0 || mc[q] != mc[q - 1]) && std::binary_search(mc[q].begin(), mc[q].end(), a);
			for (int b = 0; b < n; b++) if (b != a) u += at(a, b);
			return u;
		}
		//Lewis electron count, both electrons of a shared bond counted.  ponytail: a k-centre unit counts 1 per centre
		//like a bond, 1 - 2/k more than its share, so the charge screen is approximate around units
		int electrons(const int a) const
		{
			int e = 2 * at(a, a) + units_on(a);
			for (int b = 0; b < n; b++) if (b != a) e += at(a, b);
			return e;
		}
		int pairs() const
		{
			int p = static_cast<int>(mc.size());
			for (int a = 0; a < n; a++)
				for (int b = a; b < n; b++) p += at(a, b);
			return p;
		}
		//upper triangle with diagonal, then each unit closed by -1: the deduplication key
		ivec key() const
		{
			ivec k;
			k.reserve(static_cast<size_t>(n) * (n + 1) / 2);
			for (int a = 0; a < n; a++)
				for (int b = a; b < n; b++) k.push_back(at(a, b));
			for (const ivec& m : mc) {
				k.insert(k.end(), m.begin(), m.end());
				k.push_back(-1);
			}
			return k;
		}
		ivec2 matrix() const
		{
			ivec2 m(n, ivec(n, 0));
			for (int a = 0; a < n; a++)
				for (int b = 0; b < n; b++) m[a][b] = at(a, b);
			return m;
		}
	};

	//Relabelling-invariant key: sorted per-atom signatures (element, lone pairs, sorted neighbour/multiplicity)
	std::string canonical_form(const Topology& s, const ivec& Z)
	{
		std::vector<std::string> sig(s.n);
		for (int a = 0; a < s.n; a++) {
			std::vector<std::string> nb;
			for (int b = 0; b < s.n; b++)
				if (b != a && s.at(a, b))
					nb.push_back(std::string(constants::atnr2letter(Z[b])) +
								 std::to_string(s.at(a, b)));
			std::sort(nb.begin(), nb.end());
			for (const ivec& m : s.mc)
				if (std::binary_search(m.begin(), m.end(), a)) {
					std::string u = "U";
					for (const int b : m) u += constants::atnr2letter(Z[b]);
					nb.push_back(u);
				}
			std::sort(nb.begin(), nb.end());
			sig[a] = std::string(constants::atnr2letter(Z[a])) + "|" +
					 std::to_string(s.at(a, a)) + "|";
			for (const std::string& x : nb) sig[a] += x + ",";
		}
		std::sort(sig.begin(), sig.end());
		std::string out;
		for (const std::string& x : sig) out += x + ";";
		return out;
	}

	//NBO's "Added(Removed)" column
	std::string change_string(const Topology& s, const Topology& p, const ivec& Z)
	{
		const auto label = [&](const int a) {
			return std::string(constants::atnr2letter(Z[a])) + std::to_string(a + 1);
		};
		std::vector<std::string> add, rem;
		for (int a = 0; a < s.n; a++)
			for (int b = a; b < s.n; b++) {
				const int d = s.at(a, b) - p.at(a, b);
				if (!d) continue;
				const std::string what = (a == b) ? ("LP " + label(a))
												  : (label(a) + "-" + label(b));
				for (int k = 0; k < std::abs(d); k++) (d > 0 ? add : rem).push_back(what);
			}
		const auto unit_label = [&](const ivec& m) {
			std::string u = std::to_string(m.size()) + "C ";
			for (size_t i = 0; i < m.size(); i++) u += (i ? "-" : "") + label(m[i]);
			return u;
		};
		std::vector<ivec> only;
		std::set_difference(s.mc.begin(), s.mc.end(), p.mc.begin(), p.mc.end(), std::back_inserter(only));
		for (const ivec& m : only) add.push_back(unit_label(m));
		only.clear();
		std::set_difference(p.mc.begin(), p.mc.end(), s.mc.begin(), s.mc.end(), std::back_inserter(only));
		for (const ivec& m : only) rem.push_back(unit_label(m));
		std::string out;
		for (size_t i = 0; i < add.size(); i++) out += (i ? ", " : "") + add[i];
		if (!rem.empty()) {
			out += "(";
			for (size_t i = 0; i < rem.size(); i++) out += (i ? ", " : "") + rem[i];
			out += ")";
		}
		return out.empty() ? std::string("parent") : out;
	}

	//Pair moves allowed only where an E2 interaction exceeds nrt_e2_kcal
	vec2 delocalisation_graph(const NboLewis& lewis, const std::vector<NboE2Entry>& e2,
							  const double kcal, const int na, const bvec2& bondable)
	{
		vec2 g(na, vec(na, 0.0));
		for (const NboE2Entry& e : e2) {
			//a split bond (NboE2Entry::split) is open at any price: a diradical's bond and antibond are degenerate
			if (e.energy_kcal < kcal && !e.split) continue;
			ivec c = lewis.orbitals[e.donor_index - 1].centers;
			const ivec& ac = lewis.orbitals[e.acceptor_index - 1].centers;
			c.insert(c.end(), ac.begin(), ac.end());
			for (size_t i = 0; i < c.size(); i++)
				for (size_t j = i + 1; j < c.size(); j++)
					if (c[i] != c[j] && bondable[c[i]][c[j]]) {
						const double p = std::max({ g[c[i]][c[j]], e.energy_kcal, e.split ? kcal : 0.0 });
						g[c[i]][c[j]] = g[c[j]][c[i]] = p;
					}
		}
		return g;
	}

	//Moves in different components are independent resonance whose weights factorise, so they are not combined
	ivec components(const vec2& g)
	{
		const int n = static_cast<int>(g.size());
		ivec comp(n, -1);
		int c = 0;
		for (int a = 0; a < n; a++) {
			if (comp[a] >= 0) continue;
			ivec stack{ a };
			comp[a] = c;
			while (!stack.empty()) {
				const int x = stack.back();
				stack.pop_back();
				for (int y = 0; y < n; y++)
					if (g[x][y] > 0.0 && comp[y] < 0) { comp[y] = c; stack.push_back(y); }
			}
			c++;
		}
		return comp;
	}

	struct Candidate {
		Topology topo;
		int depth = 0;
		bool arrow = false;       //one move that separates no new charge: a whole arrow, not half of one
		int component = -1;       //delocalisation-graph component the moves touched
		double score = 0.0;       //summed E2 price of its arrows, kcal/mol
		bool feasible = false;
		double g = 0.0;           //s Tr(V^T Gamma V)
		double rho_nl = 0.0;      //electrons outside the structure's own orbital set
		vec Mp;                   //orbitals V = M diag(wt) X, kept as M packed over each column's block, rebuilt by orbitals()
		vec wt;
		dMatrix2 X;
		std::vector<std::array<double, 3>> polarity;  //{a, b, c_a^2 - c_b^2} per two-centre orbital
		std::vector<std::array<double, 3>> unit_bo;   //{a, b, weight} per bond (a == b: lone pair) of each k-centre unit's Lewis fit
		int sweeps = 0;
		double change = 0.0;      //largest vector change of the last sweep
		bool converged = false;   //valence span stopped moving before the sweep cap
		std::array<int, 3> moved{ -1, -1, -1 };  //atoms the last pair move touched
		int root = -1;                             //the weighted structure whose walk produced it
		dMatrix2 M;                                //vectors given per slot: a start, after a build those before the orthogonalisation
		std::vector<std::pair<int, int>> owner;    //slot of each column of M, and after a build of V; {-1, -1} for a core
		bool warm = false;                         //started from a symmetry image's rotated vectors
	};

	struct Limits {
		ivec cap;            //orbitals an atom may carry
		bvec free_atom;      //subspace screen
		bvec2 bondable;      //geometry screen
		vec2 deloc;          //E2 screen and kcal/mol price of each open pair
		ivec comp;
		int max_charge = 2;  //max change of an atom's Lewis electron count
		ivec parent_electrons;
		ivec valence;        //valence electrons of the neutral atom: Z_eff minus two per core NAO
		bool ion = true;
		bool use_components = true;
		bool shift_arrows = false;  //-nrt_mirror
		//[a][b]: an E2 above the screen from a lone pair on a into an empty valence orbital (LV) on b.  LP a -> bond a-b
		//fills that LV: a dative bond (P->Ni, Ni->Li, F->B in BF3) is a whole resonance structure, not half an arrow
		bvec2 dative;
		//[a][b]: a correlated density's bond a-b whose own antibond is occupied (NboE2Entry::split).  Bond -> lone pair
		//on either end is then a whole structure: H2 at 5 A is H+ H- / H- H+ to a spin-free fit, and no second move exists
		bvec2 split;
		bool units = false;  //three-centre moves: -nbo_centres > 2 or a parent with k-centre units
		int max_centres = 3;  //-nbo_centres: units grow up to this many centres
	};

	bool acceptable(const Topology& s, const Limits& L)
	{
		//a k-centre unit holds at most k - 1 pairs (3c-4e, 4c-6e): k fills every orbital it has and bonds nothing
		for (size_t q = 0, r; q < s.mc.size(); q = r) {
			for (r = q + 1; r < s.mc.size() && s.mc[r] == s.mc[q]; r++);
			if (r - q >= s.mc[q].size()) return false;
		}
		for (int a = 0; a < s.n; a++) {
			if (s.used(a) > L.cap[a]) return false;
			if (std::abs(s.electrons(a) - L.parent_electrons[a]) > L.max_charge) return false;
		}
		return true;
	}

	//sum over atoms of |formal charge|, in electrons() units (twice the charge for a spin's topology)
	int separation(const Topology& s, const Limits& L)
	{
		int q = 0;
		for (int a = 0; a < s.n; a++) q += std::abs(L.valence[a] - s.electrons(a));
		return q;
	}

	//One arrow moves one electron pair between slots; the charge-neutral NRT arrow is two of these,
	//hence nrt_max_arrows = 2.  A single move that only carries an existing charge (allyl cation's bond shift)
	//is a whole arrow
	void expand(const Candidate& c, const Limits& L, std::vector<Candidate>& out)
	{
		const int n = c.topo.n;
		const int q0 = L.shift_arrows && c.depth == 0 ? separation(c.topo, L) : 0;
		const auto emit = [&](Topology s, const int x, const int y, const int z = -1, const bool whole = false) {
			//z is the atom a shifted bond leaves: a bond to an atom outside the -nrt_atoms subspace stays put
			if (!L.free_atom[x] || !L.free_atom[y] || (z >= 0 && !L.free_atom[z])) return;
			if (!acceptable(s, L)) return;
			//Two moves that share no atom are two separate charge separations, not one arrow
			const auto touched = [&](const int t) {
				return t >= 0 && std::find(c.moved.begin(), c.moved.end(), t) != c.moved.end();
			};
			if (c.depth > 0 && !touched(x) && !touched(y) && !touched(z)) return;
			Candidate d;
			d.arrow = c.depth == 0 && (whole || (L.shift_arrows && separation(s, L) <= q0));
			d.topo = std::move(s);
			d.root = c.root;
			d.depth = c.depth + 1;
			d.moved = { x, y, z };
			const int comp = L.comp[x];
			if (L.use_components && c.component >= 0 && comp != c.component) return;
			d.component = comp;
			d.score = c.score + L.deloc[x][y];
			out.push_back(std::move(d));
		};
		for (int a = 0; a < n; a++) {
			//a lone pair becomes a bond, or moves to another atom
			if (c.topo.at(a, a) > 0) {
				for (int b = 0; b < n; b++) {
					if (b == a || L.deloc[a][b] <= 0.0) continue;
					Topology s = c.topo;
					s.at(a, a)--;
					s.set(a, b, s.at(a, b) + 1);
					emit(std::move(s), a, b, -1, L.dative[a][b]);
					if (L.ion) {
						Topology i = c.topo;
						i.at(a, a)--;
						i.at(b, b)++;
						emit(std::move(i), a, b);
					}
				}
			}
			//a bond becomes a lone pair on either end, or shifts to a neighbouring pair
			for (int b = 0; b < n; b++) {
				if (b == a || c.topo.at(a, b) <= 0 || L.deloc[a][b] <= 0.0) continue;
				if (L.ion) {
					Topology s = c.topo;
					s.set(a, b, s.at(a, b) - 1);
					s.at(a, a)++;
					emit(std::move(s), a, b, -1, L.split[a][b]);
				}
				for (int d = 0; d < n; d++) {
					if (d == a || d == b || L.deloc[a][d] <= 0.0) continue;
					Topology s = c.topo;
					s.set(a, b, s.at(a, b) - 1);
					s.set(a, d, s.at(a, d) + 1);
					emit(std::move(s), a, d, b);
					//bond a-b opens onto d: a 3c-2e unit, and with a lone pair of d a 3c-4e one (the unit twice).
					//ponytail: units are made here as 3C and grown to 4C below; unit -> lone pair moves are not made
					if (!L.units) continue;
					ivec u{ a, b, d };
					std::sort(u.begin(), u.end());
					for (int lp = 0; lp < 2; lp++) {
						if (lp && c.topo.at(d, d) <= 0) break;
						Topology m = c.topo;
						m.set(a, b, m.at(a, b) - 1);
						if (lp) { m.at(d, d)--; m.mc.push_back(u); }
						m.mc.push_back(u);
						std::sort(m.mc.begin(), m.mc.end());
						emit(std::move(m), a, d, b, true);  //no charge moves: a whole arrow
					}
				}
			}
		}
		//a unit closes to a bond between two of its centres
		for (size_t q = 0; q < c.topo.mc.size(); q++) {
			if (q && c.topo.mc[q] == c.topo.mc[q - 1]) continue;
			const ivec& u = c.topo.mc[q];
			for (size_t i = 0; i < u.size(); i++)
				for (size_t j = i + 1; j < u.size(); j++) {
					if (!L.bondable[u[i]][u[j]]) continue;
					Topology s = c.topo;
					s.mc.erase(s.mc.begin() + q);
					s.set(u[i], u[j], s.at(u[i], u[j]) + 1);
					emit(std::move(s), u[i], u[j], -1, true);
				}
		}
		//a unit grows by a centre d it delocalises into, taking d's lone pair or a bond from d to a centre: m copies of
		//the unit become m + 1 copies of the larger one (3c-2e + LP -> 4c-4e, 3c-4e + LP -> 4c-6e, as X-TM-Z-N)
		for (size_t q = 0; q < c.topo.mc.size(); q++) {
			if (q && c.topo.mc[q] == c.topo.mc[q - 1]) continue;
			const ivec u = c.topo.mc[q];
			if (static_cast<int>(u.size()) >= L.max_centres) continue;
			const int m = static_cast<int>(std::count(c.topo.mc.begin(), c.topo.mc.end(), u));
			for (int d = 0; d < n; d++) {
				if (std::binary_search(u.begin(), u.end(), d)) continue;
				ivec w = u;
				w.push_back(d);
				std::sort(w.begin(), w.end());
				bool lp_done = false;
				for (const int a : u) {
					if (L.deloc[a][d] <= 0.0) continue;
					for (int lp = 0; lp < 2; lp++) {
						if (lp ? lp_done || c.topo.at(d, d) <= 0 : c.topo.at(a, d) <= 0) continue;
						Topology s = c.topo;
						if (lp) { s.at(d, d)--; lp_done = true; }
						else s.set(a, d, s.at(a, d) - 1);
						std::erase(s.mc, u);
						s.mc.insert(s.mc.end(), m + 1, w);
						std::sort(s.mc.begin(), s.mc.end());
						emit(std::move(s), a, d, -1, true);
					}
				}
			}
		}
	}

	//Every admissible topology, not only those an arrow walk reaches; exponential in the bondable
	//pairs, capped by nrt_max_candidates
	void enumerate(const Topology& parent, const Limits& L, const int n_pairs, const size_t cap,
				   std::vector<Candidate>& out)
	{
		struct Slot { int a, b; };
		std::vector<Slot> slots;
		for (int a = 0; a < parent.n; a++) {
			if (L.free_atom[a]) slots.push_back({ a, a });
			for (int b = a + 1; b < parent.n; b++)
				if (L.bondable[a][b] && L.free_atom[a] && L.free_atom[b]) slots.push_back({ a, b });
		}
		//immovable slots keep their parent value outside the recursion
		Topology fixed(parent.n);
		fixed.mc = parent.mc;  //ponytail: -nrt_exhaustive keeps the parent's k-centre units and enumerates around them
		int fixed_pairs = static_cast<int>(parent.mc.size());
		for (int a = 0; a < parent.n; a++)
			for (int b = a; b < parent.n; b++) {
				const bool movable = (a == b) ? L.free_atom[a]
											  : (L.bondable[a][b] && L.free_atom[a] && L.free_atom[b]);
				if (!movable) { fixed.set(a, b, parent.at(a, b)); fixed_pairs += parent.at(a, b); }
			}
		Topology s = fixed;
		std::function<void(size_t, int)> rec = [&](const size_t i, const int left) {
			if (out.size() >= cap) return;
			if (i == slots.size()) {
				if (left == 0 && acceptable(s, L)) {
					Candidate d;
					d.topo = s;
					d.depth = -1;
					out.push_back(std::move(d));
				}
				return;
			}
			const int a = slots[i].a, b = slots[i].b;
			//bond multiplicity above 3 is not a Lewis structure; lone pairs run to the atom's cap (F-, Ne: 4)
			const int mmax = (a == b) ? L.cap[a] : 3;
			for (int m = 0; m <= std::min(mmax, left); m++) {
				s.set(a, b, m);
				if (s.used(a) <= L.cap[a] && s.used(b) <= L.cap[b]) rec(i + 1, left - m);
				if (out.size() >= cap) break;
			}
			s.set(a, b, 0);
		};
		rec(0, n_pairs - fixed_pairs);
	}

	//Weisfeiler-Lehman colours of the bondable skeleton, starting from Z, three rounds
	ivec skeleton_colours(const ivec& Z, const bvec2& adj)
	{
		const int n = static_cast<int>(Z.size());
		ivec col = Z;
		for (int r = 0; r < 3; r++) {
			std::map<std::pair<int, ivec>, int> id;
			ivec next(n);
			for (int a = 0; a < n; a++) {
				ivec nb;
				for (int b = 0; b < n; b++)
					if (b != a && adj[a][b]) nb.push_back(col[b]);
				std::sort(nb.begin(), nb.end());
				next[a] = id.emplace(std::make_pair(col[a], nb), static_cast<int>(id.size())).first->second;
			}
			col = next;
		}
		return col;
	}

	//An automorphism pi of the coloured skeleton with pi[u] = v, atoms placed breadth first from u; with distances
	//(bohr) an isometry to 0.01 bohr between heavy atoms and 0.05 bohr for a pair with an H: optimised geometries hold
	//their point group only to ~0.02 bohr on the H atoms ([Ni(PH3)3Li]+ Cs mirror 0.020 bohr off on H, 0.0035 on the
	//heavy atoms; at 0.01 throughout no map, Ni-P6 0.39 against Ni-P10 1.35), while a heavy-atom skeleton 0.011 bohr
	//off is a real distortion (allyl_cation_d C-C) and Pt's false C3 sits at 0.043; the NAO image is still checked
	//against the density to 1 %
	bool skeleton_map(const int u, const int v, const ivec& Z, const ivec& col, const bvec2& adj, const vec2* dist, ivec& pi, long budget)
	{
		const int n = static_cast<int>(col.size());
		ivec order, from(n, -1);
		bvec in(n, false);
		for (int r = -1; r < n; r++) {
			const int s = r < 0 ? u : r;
			if (in[s]) continue;
			in[s] = true;
			order.push_back(s);
			for (size_t k = order.size() - 1; k < order.size(); k++)
				for (int b = 0; b < n; b++)
					if (!in[b] && adj[order[k]][b]) { in[b] = true; from[b] = order[k]; order.push_back(b); }
		}
		pi.assign(n, -1);
		bvec used(n, false);
		std::function<bool(int)> place = [&](const int k) {
			if (k == n) return true;
			if (--budget < 0) return false;
			const int a = order[k];
			for (int b = 0; b < n; b++) {
				if (used[b] || col[b] != col[a] || (k == 0 && b != v) || (from[a] >= 0 && !adj[pi[from[a]]][b])) continue;
				bool ok = true;
				for (int j = 0; j < k && ok; j++)
					ok = dist ? std::abs((*dist)[a][order[j]] - (*dist)[b][pi[order[j]]]) < (Z[a] == 1 || Z[order[j]] == 1 ? 0.05 : 0.01)
							  : adj[a][order[j]] == adj[b][pi[order[j]]];
				if (!ok) continue;
				pi[a] = b;
				used[b] = true;
				if (place(k + 1)) return true;
				pi[a] = -1;
				used[b] = false;
			}
			return false;
		};
		return place(0);
	}

	//Isometries of the coloured skeleton, one per pair of atoms the maps found so far do not already join into one orbit
	std::vector<ivec> symmetry_maps(const ivec& Z, const Limits& L, const vec2* dist)
	{
		const int n = static_cast<int>(Z.size());
		const ivec col = skeleton_colours(Z, L.bondable);
		std::vector<ivec> maps;
		ivec pi, orbit(n);
		for (int a = 0; a < n; a++) orbit[a] = a;
		const auto root = [&](int a) {
			while (orbit[a] != a) a = orbit[a] = orbit[orbit[a]];
			return a;
		};
		for (int u = 0; u < n; u++)
			for (int v = u + 1; v < n; v++)
				if (col[v] == col[u] && root(u) != root(v) && skeleton_map(u, v, Z, col, L.bondable, dist, pi, 20000)) {
					maps.push_back(pi);
					for (int a = 0; a < n; a++) orbit[root(a)] = root(pi[a]);
				}
		return maps;
	}

	//The images of s under the maps, closed under composition up to cap images, without those that overfill an atom or
	//move a fixed atom. The charge screen is the parent's and not symmetric: an image passes it for the parent's image
	std::vector<Topology> images_of(const Topology& s, const std::vector<ivec>& maps, const Limits& L, const size_t cap, bool& capped)
	{
		const int n = s.n;
		std::set<ivec> seen{ s.key() };
		std::vector<Topology> all{ s };
		capped = false;
		for (size_t i = 0; i < all.size() && !capped; i++)
			for (const ivec& p : maps) {
				Topology t(n);
				for (int a = 0; a < n; a++)
					for (int b = 0; b < n; b++) t.at(p[a], p[b]) = all[i].at(a, b);
				t.place_units(all[i], p);
				if (!seen.insert(t.key()).second) continue;
				if (all.size() > cap) { capped = true; break; }
				all.push_back(std::move(t));
			}
		std::vector<Topology> out;
		for (size_t i = 1; i < all.size(); i++) {
			bool keep = true;
			for (int a = 0; a < n && keep; a++) keep = all[i].used(a) <= L.cap[a];
			for (int a = 0; a < n && keep; a++)
				for (int b = 0; b < n && keep && !L.free_atom[a]; b++) keep = all[i].at(a, b) == s.at(a, b);
			if (keep) out.push_back(all[i]);
		}
		return out;
	}

	//Real spherical harmonics of order l at the unit vector u, in FILE47's m = 0, +1, -1, +2, -2, ... order, without
	//the Condon-Shortley phase: P_l^m by the upward recursion in l
	using vec3 = std::array<double, 3>;
	using mat3 = std::array<std::array<double, 3>, 3>;

	vec real_harmonics(const int l, const vec3& u)
	{
		const double x = std::max(-1.0, std::min(1.0, u[2])), st = std::sqrt(std::max(0.0, 1.0 - x * x));
		const double phi = std::atan2(u[1], u[0]);
		vec y(2 * l + 1);
		double ratio = 1.0;  //(l - m)! / (l + m)!
		for (int m = 0; m <= l; m++) {
			if (m) ratio /= (l - m + 1.0) * (l + m);
			double pmm = 1.0;
			for (int i = 1; i <= m; i++) pmm *= (2 * i - 1) * st;
			double p0 = pmm, p1 = l > m ? x * (2 * m + 1) * pmm : pmm;
			for (int ll = m + 2; ll <= l; ll++) {
				const double p2 = ((2 * ll - 1) * x * p1 - (ll + m - 1) * p0) / (ll - m);
				p0 = p1;
				p1 = p2;
			}
			const double norm = std::sqrt((2 * l + 1) / (4.0 * constants::PI) * ratio) * p1;
			if (m == 0) y[0] = norm;
			else {
				y[2 * m - 1] = std::sqrt(2.0) * norm * std::cos(m * phi);
				y[2 * m] = std::sqrt(2.0) * norm * std::sin(m * phi);
			}
		}
		return y;
	}

	//c' = D c carries sum_m c_m Y_m(r) to sum_m c_m Y_m(R^T r); fitted on Fibonacci directions
	dMatrix2 wigner_real(const int l, const mat3& R)
	{
		const int k = 4 * (2 * l + 1);
		dMatrix2 A(k, 2 * l + 1), Y(k, 2 * l + 1);
		for (int i = 0; i < k; i++) {
			const double z = 1.0 - (2.0 * i + 1.0) / k, r = std::sqrt(1.0 - z * z), phi = 2.399963229728653 * i;
			const vec3 u{ r * std::cos(phi), r * std::sin(phi), z };
			vec3 ru{ 0.0, 0.0, 0.0 };  //R^T u
			for (int a = 0; a < 3; a++)
				for (int b = 0; b < 3; b++) ru[a] += R[b][a] * u[b];
			const vec ya = real_harmonics(l, u), yr = real_harmonics(l, ru);
			for (int c = 0; c < 2 * l + 1; c++) {
				A(i, c) = ya[c];
				Y(i, c) = yr[c];
			}
		}
		//full column rank: the least-squares solution is unique
		return lstsq(A, Y);
	}

	//The orthogonal R (improper allowed) minimising sum_a |R p_a - q_a|^2 for H = sum_a p_a q_a^T: V U^T from
	//H = U S V^T. V from the eigenvectors of H^T H, U = H V S^-1; where singular values vanish (planar, linear
	//sets) U is completed by cross products
	mat3 kabsch_rotation(const dMatrix2& H)
	{
		vec s2;
		dMatrix2 V;
		sym_eig(mm(H, H, true), s2, V);
		std::array<vec3, 3> v{}, u{};
		for (int c = 0; c < 3; c++)
			for (int d = 0; d < 3; d++) v[c][d] = V(d, 2 - c);  //descending singular values
		const auto cross = [](const vec3& a, const vec3& b) {
			return vec3{ a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
		};
		const auto unit = [](vec3 a) {
			const double n = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
			for (double& x : a) x /= n;
			return a;
		};
		const double tol = 1e-20 * std::max(s2[2], 1e-300);
		int rank = 0;
		for (int c = 0; c < 3 && s2[2 - c] > tol; c++, rank++) {
			const double s = std::sqrt(s2[2 - c]);
			for (int d = 0; d < 3; d++) {
				for (int e = 0; e < 3; e++) u[c][d] += H(d, e) * v[c][e];
				u[c][d] /= s;
			}
		}
		mat3 R{};
		if (rank == 0) {
			for (int d = 0; d < 3; d++) R[d][d] = 1.0;
			return R;
		}
		if (rank == 1) {
			int ax = 0;
			for (int d = 1; d < 3; d++)
				if (std::abs(u[0][d]) < std::abs(u[0][ax])) ax = d;
			vec3 e{ 0.0, 0.0, 0.0 };
			e[ax] = 1.0;
			u[1] = unit(cross(u[0], e));
		}
		if (rank < 3) u[2] = cross(u[0], u[1]);
		for (int d = 0; d < 3; d++)
			for (int e = 0; e < 3; e++)
				for (int c = 0; c < 3; c++) R[d][e] += v[c][d] * u[c][e];
		return R;
	}

	//NAOs of one (atom, l, shell), idx[c] the NAO of component c
	struct NaoGroup {
		int atom = 0, l = 0, shell = 0;
		ivec idx;
	};

	//An isometry in the NAO basis: group g goes to group target[g] through D[g], which carries the group's sign;
	//miss = ||U Gamma U^T - Gamma|| / ||Gamma||
	struct SymOp {
		ivec perm, target;
		std::vector<dMatrix2> D;
		double miss = 0.0;
	};

	dMatrix2 apply_op(const SymOp& op, const std::vector<NaoGroup>& groups, const dMatrix2& V, const bool inverse)
	{
		const int nv = ncols(V);
		dMatrix2 out(V.extent(0), V.extent(1));
		for (size_t g = 0; g < groups.size(); g++) {
			const ivec& from = inverse ? groups[op.target[g]].idx : groups[g].idx;
			const ivec& to = inverse ? groups[g].idx : groups[op.target[g]].idx;
			const int w = static_cast<int>(from.size());
			dMatrix2 x(w, nv);
			for (int c = 0; c < w; c++)
				for (int j = 0; j < nv; j++) x(c, j) = V(from[c], j);
			const dMatrix2 y = mm(op.D[g], x, inverse);
			for (int c = 0; c < w; c++)
				for (int j = 0; j < nv; j++) out(to[c], j) = y(c, j);
		}
		return out;
	}

	//The NAO-basis image of the atom map pi: R from the coordinates (improper allowed), D^l(R) per group, and per group
	//the sign the NAO construction left arbitrary, taken from the density along a maximum spanning tree of the group
	//couplings. Without and with ORCA's sign on |m| = 3, 4, whichever U Gamma U^T matches better; empty when that
	//misses Gamma by 1 %
	std::optional<SymOp> nao_op(const ivec& pi, const vec2& xyz, const std::vector<NaoGroup>& groups, const dMatrix2& gamma)
	{
		const int na = static_cast<int>(pi.size()), ng = static_cast<int>(groups.size());
		vec3 c0{ 0.0, 0.0, 0.0 };
		for (int a = 0; a < na; a++)
			for (int d = 0; d < 3; d++) c0[d] += xyz[a][d] / na;
		dMatrix2 H(3, 3);
		for (int a = 0; a < na; a++)
			for (int d = 0; d < 3; d++)
				for (int e = 0; e < 3; e++) H(d, e) += (xyz[a][d] - c0[d]) * (xyz[pi[a]][e] - c0[e]);
		const mat3 R = kabsch_rotation(H);
		for (int a = 0; a < na; a++) {
			double dev = 0.0;
			for (int d = 0; d < 3; d++) {
				double x = -(xyz[pi[a]][d] - c0[d]);
				for (int e = 0; e < 3; e++) x += R[d][e] * (xyz[a][e] - c0[e]);
				dev += x * x;
			}
			if (std::sqrt(dev) > 0.01) return std::nullopt;
		}
		SymOp op;
		op.perm = pi;
		op.target.assign(ng, -1);
		for (int g = 0; g < ng; g++)
			for (int h = 0; h < ng && op.target[g] < 0; h++)
				if (groups[h].atom == pi[groups[g].atom] && groups[h].l == groups[g].l && groups[h].shell == groups[g].shell)
					op.target[g] = h;
		for (int g = 0; g < ng; g++)
			if (op.target[g] < 0 || groups[op.target[g]].idx.size() != groups[g].idx.size()) return std::nullopt;
		const auto block = [&](const int g, const int h) {
			dMatrix2 b(groups[g].idx.size(), groups[h].idx.size());
			for (int i = 0; i < nrows(b); i++)
				for (int j = 0; j < ncols(b); j++) b(i, j) = gamma(groups[g].idx[i], groups[h].idx[j]);
			return b;
		};
		//D_f b D_g^T
		const auto rotated = [&](const dMatrix2& Df, const dMatrix2& b, const dMatrix2& Dg) { return mm(mm(Df, b), Dg, false, true); };
		const auto sum_prod = [](const dMatrix2& x, const dMatrix2& y) {
			double s = 0.0;
			for (size_t i = 0; i < x.size(); i++) s += x.data()[i] * y.data()[i];
			return s;
		};
		std::map<int, dMatrix2> wig;
		std::optional<SymOp> best;
		for (int orca = 0; orca < 2; orca++) {
			op.D.assign(ng, dMatrix2(0, 0));
			for (int g = 0; g < ng; g++) {
				const int l = groups[g].l;
				if (!wig.count(l)) wig[l] = wigner_real(l, R);
				op.D[g] = wig[l];
				if (orca)
					for (int c = 1; c < 2 * l + 1; c++)
						if (orca_pure_sign_flips((c + 1) / 2))
							for (int e = 0; e < 2 * l + 1; e++) {
								op.D[g](c, e) *= -1.0;
								op.D[g](e, c) *= -1.0;
							}
			}
			vec sign(ng, 0.0), link(ng, 0.0);
			ivec from(ng, -1);
			for (int left = ng; left > 0; left--) {
				int g = -1;
				for (int h = 0; h < ng; h++)
					if (sign[h] == 0.0 && (g < 0 || link[h] > link[g])) g = h;
				sign[g] = 1.0;
				if (from[g] >= 0) {
					const int f = from[g];
					sign[g] = sign[f] * (sum_prod(block(op.target[f], op.target[g]), rotated(op.D[f], block(f, g), op.D[g])) < 0.0 ? -1.0 : 1.0);
				}
				for (int h = 0; h < ng; h++)
					if (sign[h] == 0.0) {
						const dMatrix2 b = block(g, h);
						const double c = std::sqrt(sum_prod(b, b));
						if (c > link[h]) { link[h] = c; from[h] = g; }
					}
			}
			for (int g = 0; g < ng; g++)
				for (size_t i = 0; i < op.D[g].size(); i++) op.D[g].data()[i] *= sign[g];
			double num = 0.0, den = 0.0;
			for (int g = 0; g < ng; g++)
				for (int h = 0; h < ng; h++) {
					const dMatrix2 d = add(block(op.target[g], op.target[h]), rotated(op.D[g], block(g, h), op.D[h]), -1.0);
					const dMatrix2 b = block(g, h);
					num += sum_prod(d, d);
					den += sum_prod(b, b);
				}
			op.miss = std::sqrt(num / std::max(den, 1e-300));
			if (!best || op.miss < best->miss) best = op;
		}
		if (best && best->miss < 1e-2) return best;
		return std::nullopt;
	}

	dMatrix2 sym_power(const dMatrix2& M, const double p, const double rel_floor = 1e-10)
	{
		vec w;
		dMatrix2 V;
		sym_eig(M, w, V);
		const double cut = rel_floor * std::max(w.empty() ? -1e300 : w.back(), 1e-300);
		return sym_function(w, V, [&](const double x) { return (x > cut) ? std::pow(x, p) : 0.0; });
	}

	struct Blocks {
		std::vector<ivec> atom;     //every NAO index of the atom, cores included
		ivec core;                  //core NAOs, one fixed orbital each in every candidate
		std::map<std::pair<int, int>, ivec> pair;
		vec score_atom;             //leading eigenvalue of the undepleted block: the slot order
		std::map<std::pair<int, int>, double> score_pair;
		//k-centre units, owner {-2 - id, -2 - id}; enrolled serially before any build that needs them
		std::map<ivec, int> unit_id;
		std::vector<ivec> unit, unit_atoms;
		vec score_unit;
		const ivec& idx(const std::pair<int, int>& o) const
		{
			return o.first <= -2 ? unit[-2 - o.first] : o.first == o.second ? atom[o.first] : pair.at(o);
		}
	};

	//V of a built candidate, the product build_orbitals formed
	dMatrix2 orbitals(const Candidate& c, const Blocks& B, const int n)
	{
		const int k = static_cast<int>(c.owner.size());
		dMatrix2 M(n, k);
		size_t p = 0;
		for (int j = 0; j < k; j++) {
			const std::pair<int, int>& o = c.owner[j];
			if (o.first == -1) M(B.core[j], j) = c.Mp[p++];
			else
				for (const int i : B.idx(o)) M(i, j) = c.Mp[p++];
		}
		return mm(scale_cols(std::move(M), c.wt), c.X);
	}

	//Tr(V^T A V), V = orbitals(c, B, n), A symmetric, without forming V: with P = diag(wt) X it is Tr(P^T (M^T A M) P), and the
	//block-sparse M makes A M cost n sum(b) and M^T (A M) sum(b) k, where A V took n^2 k.  w: per-thread buffers
	struct TraceWork { dMatrix2 AM, H, P, HP; };  //AM: (A M)^T, by rows
	double trace_vav(const Candidate& c, const Blocks& B, const dMatrix2& A, TraceWork& w)
	{
		const int k = static_cast<int>(c.owner.size()), n = nrows(A);
		if (k == 0) return 0.0;
		std::vector<const int*> ix(k);
		ivec len(k), off(k + 1, 0);
		for (int j = 0; j < k; j++) {
			const std::pair<int, int>& o = c.owner[j];
			if (o.first == -1) { ix[j] = &B.core[j]; len[j] = 1; }
			else { const ivec& idx = B.idx(o); ix[j] = idx.data(); len[j] = static_cast<int>(idx.size()); }
			off[j + 1] = off[j] + len[j];
		}
		set_zero(w.AM, k, n);
		set_zero(w.H, k, k);
		set_zero(w.P, k, k);
		set_zero(w.HP, k, k);
		for (int j = 0; j < k; j++)
			for (int t = 0; t < len[j]; t++) cblas_daxpy(n, c.Mp[off[j] + t], &A(ix[j][t], 0), 1, &w.AM(j, 0), 1);
		for (int i = 0; i < k; i++)
			for (int j = 0; j < k; j++) {
				double s = 0.0;
				for (int t = 0; t < len[i]; t++) s += c.Mp[off[i] + t] * w.AM(j, ix[i][t]);
				w.H(i, j) = s;
				w.P(i, j) = c.wt[i] * c.X(i, j);
			}
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, k, k, k, 1.0, w.H.data(), k, w.P.data(), k, 0.0, w.HP.data(), k);
		return cblas_ddot(k * k, w.P.data(), 1, w.HP.data(), 1);
	}

	//Rows [r0, r0 + w) of orbitals(c, B, n).  M is block-sparse, so only the few columns with an NAO in the range
	//enter: the projector route takes every candidate's V once per NAO block, and the full n x k x k product there
	//cost more than the overlaps themselves.  Returns in out, w x k by rows.  M, WX, used and out are the caller's per-thread
	//buffers: the Z fill runs this nc times per NAO block, and fresh 100 KB temporaries per call serialised the threads on
	//the heap lock
	void orbital_rows(const Candidate& c, const Blocks& B, const int r0, const int w, vec& M, vec& WX, ivec& used, vec& out)
	{
		const int k = static_cast<int>(c.owner.size());
		M.assign(static_cast<size_t>(w) * k, 0.0);
		used.clear();
		size_t p = 0;
		for (int j = 0; j < k; j++) {
			const std::pair<int, int>& o = c.owner[j];
			const int col = static_cast<int>(used.size());
			bool hit = false;
			const auto put = [&](const int i) {
				const double m = c.Mp[p++];
				if (i < r0 || i >= r0 + w) return;
				hit = true;  //M starts zeroed
				M[static_cast<size_t>(i - r0) * k + col] = m;
			};
			if (o.first == -1) put(B.core[j]);
			else
				for (const int i : B.idx(o)) put(i);
			if (hit) used.push_back(j);
		}
		const int u = static_cast<int>(used.size());
		WX.resize(static_cast<size_t>(u) * k);
		for (int t = 0; t < u; t++)
			for (int q = 0; q < k; q++) WX[static_cast<size_t>(t) * k + q] = c.wt[used[t]] * c.X(used[t], q);
		out.assign(static_cast<size_t>(w) * k, 0.0);
		if (u > 0) cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, w, k, u, 1.0, M.data(), k, WX.data(), k, 0.0, out.data(), k);
	}

	//Orbitals of a prescribed topology by the NBO search's steps: greedy fill, self-consistency sweep,
	//occupancy-weighted orthogonalisation.  The sweep is required: a greedy pass leaves each orbital
	//biased by later ones and the residual stops distinguishing topologies.  Returns V, empty if infeasible
	void project_simplex(vec& w);

	//n x n scratch of build_orbitals, kept by the caller across one thread's builds: two fresh n x n matrices per build
	//were 16 MB of page faults and clears per structure at 1000 NAOs
	struct BuildWork { dMatrix2 sum, R; };

	dMatrix2 build_orbitals(Candidate& c, const dMatrix2& G0, const Blocks& B, const int max_sweeps, const bool keep = false,
							const int stall = 0, BuildWork* work = nullptr)
	{
		struct Slot { int a, b, mult; double score; };
		std::vector<Slot> slots;
		c.polarity.clear();  //approximate() then the full build both reach the end
		c.unit_bo.clear();
		for (int a = 0; a < c.topo.n; a++)
			if (c.topo.at(a, a) > 0) slots.push_back({ a, a, c.topo.at(a, a), B.score_atom[a] });
		for (int a = 0; a < c.topo.n; a++)
			for (int b = a + 1; b < c.topo.n; b++)
				if (c.topo.at(a, b) > 0) {
					const auto it = B.score_pair.find({ a, b });
					if (it == B.score_pair.end()) return {};   //not a bondable pair: infeasible
					slots.push_back({ a, b, c.topo.at(a, b), it->second });
				}
		for (size_t q = 0; q < c.topo.mc.size(); q++) {
			if (q && c.topo.mc[q] == c.topo.mc[q - 1]) { slots.back().mult++; continue; }
			const auto it = B.unit_id.find(c.topo.mc[q]);
			if (it == B.unit_id.end()) return {};
			slots.push_back({ -2 - it->second, -2 - it->second, 1, B.score_unit[it->second] });
		}
		//Lone pairs first, as in the search: a bond slot filled earlier takes a metal d pair and keeps
		//it at every sweep, leaving the ligand pair it should hold unclaimed
		std::sort(slots.begin(), slots.end(), [](const Slot& x, const Slot& y) {
			if ((x.a == x.b && x.a >= 0) != (y.a == y.b && y.a >= 0)) return x.a == x.b && x.a >= 0;
			if (x.score != y.score) return x.score > y.score;
			return std::tie(x.a, x.b) < std::tie(y.a, y.b);
		});

		const int n = nrows(G0);
		int k = static_cast<int>(B.core.size());
		for (const Slot& sl : slots) k += sl.mult;
		if (k > n) return {};
		if (k == 0) return {};
		std::vector<vec> v(k);
		std::vector<const ivec*> blk(k, nullptr);
		std::vector<std::pair<int, int>> owner(k, { -1, -1 });
		vec occ(k, 0.0);

		//cores: one NAO each, never swept.  sum is read and written only on the slot blocks and the core diagonal, so a
		//reused one is cleared there alone
		BuildWork own;
		BuildWork& W = work ? *work : own;
		dMatrix2& sum = W.sum;
		if (nrows(sum) != n || ncols(sum) != n) sum = dMatrix2(n, n);
		else {
			for (const Slot& sl : slots) {
				const ivec& idx = B.idx({ sl.a, sl.b });
				for (const int p : idx)
					for (const int q : idx) sum(p, q) = 0.0;
			}
			for (const int i : B.core) sum(i, i) = 0.0;
		}
		int col = 0;
		for (const int i : B.core) {
			v[col].assign(n, 0.0);
			v[col][i] = 1.0;
			occ[col] = G0(i, i);
			sum(i, i) += occ[col];
			col++;
		}
		const int first_valence = col;

		//a slot keeps the vectors M gives it (a symmetry image's, rotated, or the walk root's); the others are filled
		//greedily in slot order from the density depleted by cores and every kept vector
		const int given = ncols(c.M);
		bvec taken(given, false);
		ivec open;
		for (const Slot& sl : slots) {
			const ivec& idx = B.idx({ sl.a, sl.b });
			if (static_cast<int>(idx.size()) < sl.mult) return {};
			for (int m = 0; m < sl.mult; m++) {
				int t = 0;
				while (t < given && (taken[t] || c.owner[t] != std::make_pair(sl.a, sl.b))) t++;
				blk[col] = &idx;
				owner[col] = { sl.a, sl.b };
				if (t < given) {
					taken[t] = true;
					v[col] = la::col(c.M, t);
					const double nrm = norm(v[col]);
					for (double& e : v[col]) e /= nrm;
					occ[col] = block_quad(G0, idx, v[col]);
					rank1_block(sum, idx, occ[col], v[col]);
				}
				else open.push_back(col);
				col++;
			}
		}
		c.warm = given > 0 && open.empty();
		if (!open.empty()) {
			//G0 - sum on the open slots' blocks, the only entries the fill reads
			dMatrix2& R = W.R;
			if (nrows(R) != n || ncols(R) != n) R = dMatrix2(n, n);
			for (const int j : open)
				for (const int p : *blk[j])
					for (const int q : *blk[j]) R(p, q) = G0(p, q) - sum(p, q);
			for (const int j : open) {
				vec x;
				const double lam = leading_block(R, *blk[j], x);
				rank1_block(R, *blk[j], -lam, x);
				v[j] = x;
				occ[j] = block_quad(G0, *blk[j], x);
				rank1_block(sum, *blk[j], occ[j], x);
			}
		}

		//Self consistency: each orbital against the density with all others removed, warm-started.
		//Converged on the valence span, which is all G, g and rho_nl depend on; the vectors keep wobbling
		//inside it, so a vector criterion never fires.  Anderson mixing starts only near convergence:
		//from the first sweep it can land on a different fixed point
		const int nv = k - first_valence;
		constexpr int anderson_depth = 5;
		constexpr double anderson_start = 1e-3, span_start = 1e-6, span_tol = 1e-10;
		const auto valence = [&]() {
			dMatrix2 Mv(n, nv);
			for (int j = first_valence; j < k; j++) set_col(Mv, j - first_valence, v[j]);
			return Mv;
		};
		//Has the valence span moved off Mo's?  R = Mn - Mo So^-1 Son is Mn's part outside span(Mo), and
		//||(1 - P_o) Q_n||_F <= ||R||_F / sqrt(lambda_min(Sn)), so this never stops earlier than comparing
		//orthonormal bases.  Every column lives on its block, so the cost is nv^2 b where a QR took n nv^2
		const auto span_still = [&](const dMatrix2& Mo, const dMatrix2& Mn) {
			dMatrix2 So(nv, nv), Son(nv, nv), Sn(nv, nv);
			for (int j = 0; j < nv; j++) {
				const ivec& idx = *blk[first_valence + j];
				const int b = static_cast<int>(idx.size());
				for (int i = 0; i < nv; i++) {
					double so = 0.0, son = 0.0, sn = 0.0;
					for (const int t : idx) {
						so += Mo(t, i) * Mo(t, j);
						son += Mo(t, i) * Mn(t, j);
						sn += Mn(t, i) * Mn(t, j);
					}
					So(i, j) = so;
					Son(i, j) = son;
					Sn(i, j) = sn;
				}
			}
			//the symmetric solvers read the lower triangle, as the LDLT they replace did
			for (int i = 0; i < nv; i++)
				for (int j = i + 1; j < nv; j++) {
					So(i, j) = So(j, i);
					Sn(i, j) = Sn(j, i);
				}
			vec L;
			const dMatrix2 C = cholesky(So, L) ? spd_solve(L, Son) : lstsq(So, Son);
			dMatrix2 R = Mn;
			for (int i = 0; i < nv; i++)
				for (const int t : *blk[first_valence + i])
					for (int q = 0; q < nv; q++) R(t, q) -= Mo(t, i) * C(i, q);
			const double lmin = sym_eigvals(Sn)[0];
			return lmin > 0.0 && frob2(R) < span_tol * span_tol * lmin;
		};
		ivec off(nv + 1, 0);
		for (int j = 0; j < nv; j++) off[j + 1] = off[j] + static_cast<int>(blk[first_valence + j]->size());
		const auto pack = [&]() {
			vec x(off[nv]);
			for (int j = 0; j < nv; j++) {
				const ivec& idx = *blk[first_valence + j];
				for (size_t t = 0; t < idx.size(); t++) x[off[j] + t] = v[first_valence + j][idx[t]];
			}
			return x;
		};
		dMatrix2 Mo;  //valence vectors the sweep started from, only kept near the end
		std::deque<vec> dX, dF;
		vec x_prev, f_prev;
		double least = 0.0;   //-nrt_stall: smallest change since mixing started, and its sweep
		int least_at = -1;
		c.converged = nv == 0;
		for (int s = 0; s < max_sweeps && !c.converged; s++) {
			const vec x0 = pack();
			double change = 0.0;
			for (int j = first_valence; j < k; j++) {
				rank1_block(sum, *blk[j], -occ[j], v[j]);
				vec x;
				leading_block(G0, *blk[j], x, &sum, &v[j]);
				if (dotv(x, v[j]) < 0.0)
					for (double& e : x) e = -e;
				double d = 0.0;
				for (int i = 0; i < n; i++) d += (x[i] - v[j][i]) * (x[i] - v[j][i]);
				change = std::max(change, std::sqrt(d));
				v[j] = x;
				occ[j] = block_quad(G0, *blk[j], x);
				rank1_block(sum, *blk[j], occ[j], x);
			}
			c.sweeps = s + 1;
			c.change = change;
			if (change < span_start) {
				dMatrix2 Mn = valence();
				if (Mo.size() && span_still(Mo, Mn)) {
					c.converged = true;
					break;
				}
				Mo = std::move(Mn);
			}
			else Mo = dMatrix2(0, 0);
			if (stall > 0 && (x_prev.size() || change <= anderson_start) && (least_at < 0 || change < 0.999 * least)) {
				least = change;
				least_at = s;
			}
			if (x_prev.size() == 0 && change > anderson_start) continue;
			//Anderson (type II) on the stacked block vectors
			const vec F = pack();
			const size_t nx = F.size();
			vec f(nx);
			for (size_t i = 0; i < nx; i++) f[i] = F[i] - x0[i];
			if (x_prev.size()) {
				vec ddx(nx), ddf(nx);
				for (size_t i = 0; i < nx; i++) {
					ddx[i] = x0[i] - x_prev[i];
					ddf[i] = f[i] - f_prev[i];
				}
				dX.push_back(std::move(ddx));
				dF.push_back(std::move(ddf));
				if (static_cast<int>(dX.size()) > anderson_depth) { dX.pop_front(); dF.pop_front(); }
			}
			x_prev = x0;
			f_prev = f;
			if (dX.empty()) continue;
			const int h = static_cast<int>(dX.size());
			dMatrix2 DF(nx, h), fm(nx, 1);
			for (size_t r = 0; r < nx; r++) {
				for (int i = 0; i < h; i++) DF(r, i) = dF[i][r];
				fm(r, 0) = f[r];
			}
			const dMatrix2 gam = lstsq(DF, fm);
			vec xn = F;
			for (size_t r = 0; r < nx; r++)
				for (int i = 0; i < h; i++) xn[r] -= (dX[i][r] + dF[i][r]) * gam(i, 0);
			//sum is nonzero only on the slot blocks and the core diagonal: clear those, not all n^2
			for (int o = first_valence; o < k; o++) {
				if (o > first_valence && blk[o] == blk[o - 1]) continue;
				for (const int p : *blk[o])
					for (const int q : *blk[o]) sum(p, q) = 0.0;
			}
			for (int j = 0; j < first_valence; j++) sum(B.core[j], B.core[j]) = 0.0;
			for (int j = 0; j < first_valence; j++) sum(B.core[j], B.core[j]) += occ[j];
			for (int j = 0; j < nv; j++) {
				const int o = first_valence + j;
				const ivec& idx = *blk[o];
				std::fill(v[o].begin(), v[o].end(), 0.0);
				for (size_t t = 0; t < idx.size(); t++) v[o][idx[t]] = xn[off[j] + t];
				const double nvo = norm(v[o]);
				for (double& e : v[o]) e /= nvo;
				occ[o] = block_quad(G0, idx, v[o]);
				rank1_block(sum, idx, occ[o], v[o]);
			}
			if (Mo.size()) Mo = valence();  //the next sweep starts from the mixed iterate
			if (stall > 0 && least_at >= 0 && s - least_at >= stall) break;
		}

		//Occupancy-weighted symmetric orthogonalisation: V = M W (W S W)^(-1/2)
		dMatrix2 M(n, k);
		for (int j = 0; j < k; j++) set_col(M, j, v[j]);
		vec wt(k);
		for (int j = 0; j < k; j++) wt[j] = std::max(occ[j], 1e-6);
		c.owner = owner;
		if (keep) c.M = M;
		else c.M = dMatrix2(0, 0);
		const dMatrix2 S = mm(M, M, true);
		if (sym_eigvals(S)[0] < 1e-8) return {};
		c.wt = wt;
		c.X = sym_power(scale_cols(scale_rows(S, wt), wt), -0.5);
		c.Mp.clear();
		for (int j = 0; j < k; j++)
			if (j < first_valence) c.Mp.push_back(M(B.core[j], j));
			else
				for (const int i : *blk[j]) c.Mp.push_back(M(i, j));
		dMatrix2 V = orbitals(c, B, n);

		//A k-centre unit needs every centre at >= 10 % in at least one of its orbitals (a 3c-4e nonbonding one has a
		//node on the middle atom), as the NBO search does; else it is a 2c bond with a tail and the structure books a
		//bond order the density does not carry (3C Ni-P-Li at 19 % weight on NiLiL0PhPMe3: Ni-Li 0.17, from nothing)
		std::map<int, vec> held;
		for (int j = first_valence; j < k; j++) {
			if (owner[j].first > -2) continue;
			const ivec& u = B.unit_atoms[-2 - owner[j].first];
			vec& h = held[owner[j].first];
			h.resize(u.size(), 0.0);
			for (size_t t = 0; t < u.size(); t++) {
				double w = 0.0;
				for (const int i : B.atom[u[t]]) w += V(i, j) * V(i, j);
				h[t] = std::max(h[t], w);
			}
		}
		for (const auto& [id, h] : held)
			if (*std::min_element(h.begin(), h.end()) < 0.10) return {};
		//...and one hybrid per centre across its pairs, the k AOs that used() books: two pairs on B,H,H that need two
		//B hybrids are the two B-H bonds restated (diborane's BH2 as 3c-4e took 85 % once copies stopped costing slots)
		for (const auto& [id, h] : held) {
			ivec cols;
			for (int j = first_valence; j < k; j++) if (owner[j].first == id) cols.push_back(j);
			const ivec& u = B.unit_atoms[-2 - id];
			const int m = static_cast<int>(cols.size()), ku = static_cast<int>(u.size());
			dMatrix2 C(ku, m);  //row t: centre t's amplitude on its one hybrid in each pair
			for (int t = 0; t < ku; t++) {
				dMatrix2 P(B.atom[u[t]].size(), m);
				for (size_t r = 0; r < B.atom[u[t]].size(); r++)
					for (int s = 0; s < m; s++) P(r, s) = V(B.atom[u[t]][r], cols[s]);
				vec ew;
				dMatrix2 ev;
				sym_eig(mm(P, P, true), ew, ev);
				if (m > 1 && ew[m - 2] >= 0.10) return {};
				for (int s = 0; s < m; s++) C(t, s) = std::sqrt(std::max(ew[m - 1], 0.0)) * ev(s, m - 1);
			}
			//bond order per edge: the unit as its two-centre Lewis assignments (its m pairs as lone pairs on, or bonds
			//between bondable, centres, one hybrid each), weights >= 0 summing to 1 fitted to D = C C^T in the Frobenius
			//norm as NRT fits structures.  An assigned bond counts 1 with polarity c_a^2 - c_b^2, so totals and the
			//ionic split are on the two-centre scale: F-H-F 3c-4e = F- H-F <-> F-H F-.  The Wiberg index it replaces
			//counted covalency only (Ni-P 0.13 on NiLiL0PhPMe3 4C against 0.22 two-centre, the ionic part lost).
			//ponytail: a bond's c^2 from D's diagonal, not refitted per assignment
			const dMatrix2 D = mm(C, C, false, true);
			std::vector<std::vector<std::array<int, 2>>> lew;  //per assignment: {t, t} lone pair, {t, s} bond
			std::vector<std::array<int, 2>> cur;
			std::vector<char> busy(ku, 0);
			const std::function<void(int)> walk = [&](const int t) {
				if (static_cast<int>(cur.size()) == m) { lew.push_back(cur); return; }
				if (t == ku) return;
				if (busy[t]) { walk(t + 1); return; }
				walk(t + 1);  //hybrid t empty
				busy[t] = 1;
				cur.push_back({ t, t });
				walk(t + 1);
				cur.pop_back();
				for (int s = t + 1; s < ku; s++)
					if (!busy[s] && B.score_pair.count({ std::min(u[t], u[s]), std::max(u[t], u[s]) })) {
						busy[s] = 1;
						cur.push_back({ t, s });
						walk(t + 1);
						cur.pop_back();
						busy[s] = 0;
					}
				busy[t] = 0;
			};
			walk(0);
			const int nl = static_cast<int>(lew.size());
			std::vector<dMatrix2> gam(nl, dMatrix2(ku, ku));
			for (int q = 0; q < nl; q++)
				for (const auto& [t, s] : lew[q]) {
					if (t == s) { gam[q](t, t) = 1.0; continue; }
					const double ct = D(t, t) / std::max(D(t, t) + D(s, s), 1e-30);
					gam[q](t, t) = ct;
					gam[q](s, s) = 1.0 - ct;
					gam[q](t, s) = gam[q](s, t) = std::copysign(std::sqrt(ct * (1.0 - ct)), D(t, s));
				}
			dMatrix2 gg(nl, nl);
			vec gd(nl), wl(nl, 1.0 / nl);
			const auto sum_prod = [](const dMatrix2& x, const dMatrix2& y) {
				double r = 0.0;
				for (size_t i = 0; i < x.size(); i++) r += x.data()[i] * y.data()[i];
				return r;
			};
			for (int p = 0; p < nl; p++) {
				gd[p] = sum_prod(gam[p], D);
				for (int q = 0; q < nl; q++) gg(p, q) = sum_prod(gam[p], gam[q]);
			}
			//projected gradient from the uniform start keeps equivalent assignments equal; ponytail: fixed 2000 steps
			//of 1/(2 tr G) on a few dozen weights
			for (int it = 0; it < 2000; it++) {
				const vec gw = mv(gg, wl);
				const double tg = std::max(trace(gg), 1e-30);
				for (int p = 0; p < nl; p++) wl[p] -= (gw[p] - gd[p]) / tg;
				project_simplex(wl);
			}
			for (int q = 0; q < nl; q++)
				for (const auto& [t, s] : lew[q]) {
					c.unit_bo.push_back({ static_cast<double>(u[t]), static_cast<double>(u[s]), wl[q] });
					if (t != s) c.polarity.push_back({ static_cast<double>(u[t]), static_cast<double>(u[s]),
														wl[q] * (2.0 * gam[q](t, t) - 1.0) });
				}
			if (m < 2) continue;
			//irreducible: no split of the centres into m groups each carrying one direction (rank 1), else the pairs
			//are disjoint bonds and lone pairs restated (4C B1-B2-H6-H7 = B1-H6 + B2-H7 cut diborane's D(w) 24 % on
			//freedom alone).  F-H-F 3c-4e has no such split.  ponytail: brute force over m^k labels, k <= 4
			ivec g(ku, 0);
			for (int code = 0, all = static_cast<int>(std::pow(m, ku)); code < all; code++) {
				for (int t = 0, c = code; t < ku; t++, c /= m) g[t] = c % m;
				bool split = true;
				for (int grp = 0; grp < m && split; grp++) {
					ivec rows;
					for (int t = 0; t < ku; t++) if (g[t] == grp) rows.push_back(t);
					if (rows.empty()) { split = false; break; }
					dMatrix2 R(rows.size(), m);
					for (size_t r = 0; r < rows.size(); r++)
						for (int s = 0; s < m; s++) R(r, s) = C(rows[r], s);
					const vec ev = sym_eigvals(mm(R, R, true));
					split = ev[m - 2] < 0.10;
				}
				if (split) return {};
			}
		}

		for (int j = first_valence; j < k; j++) {
			if (owner[j].first == owner[j].second) continue;
			const int a = owner[j].first, b = owner[j].second;
			double wa = 0.0, wb = 0.0;
			for (const int i : B.atom[a]) wa += V(i, j) * V(i, j);
			for (const int i : B.atom[b]) wb += V(i, j) * V(i, j);
			c.polarity.push_back({ static_cast<double>(a), static_cast<double>(b), wa - wb });
		}
		c.feasible = true;
		return V;
	}

	//Euclidean projection onto the probability simplex, Duchi et al., ICML 2008.
	void project_simplex(vec& w)
	{
		const int n = static_cast<int>(w.size());
		if (!n) return;
		vec u = w;
		std::sort(u.data(), u.data() + n, std::greater<double>());
		double css = 0.0, theta = 0.0;
		for (int i = 0; i < n; i++) {
			css += u[i];
			const double t = (css - 1.0) / (i + 1);
			if (u[i] - t > 0.0) theta = t;
		}
		for (int i = 0; i < n; i++) w[i] = std::max(0.0, w[i] - theta);
	}

	double objective(const dMatrix2& G, const vec& g, const double trg2, const vec& w)
	{
		return trg2 - 2.0 * dotv(g, w) + dotv(w, mv(G, w));
	}

	//G v over the nonzero weights only: simplex iterates are sparse
	void gather_mv(const dMatrix2& G, const vec& v, vec& out)
	{
		const int n = static_cast<int>(v.size());
		out.assign(n, 0.0);
		for (int j = 0; j < n; j++) {
			const double vj = v[j];
			if (vj == 0.0) continue;
			//G is symmetric: its column j is the contiguous row j
			const double* gj = &G(j, 0);
			for (int i = 0; i < n; i++) out[i] += vj * gj[i];
		}
	}

	//Equality-constrained KKT solve on a support, dropping the most negative weight until none is
	double solve_qp_support(const dMatrix2& G, const vec& g, const double trg2, vec& w)
	{
		const int n = nrows(G);
		ivec act(n);
		for (int i = 0; i < n; i++) act[i] = i;
		for (int sweep = 0; sweep < n && !act.empty(); sweep++) {
			const int m = static_cast<int>(act.size());
			dMatrix2 K(m + 1, m + 1), rhs(m + 1, 1);
			for (int i = 0; i < m; i++) {
				for (int j = 0; j < m; j++) K(i, j) = G(act[i], act[j]);
				K(i, m) = 1.0;
				K(m, i) = 1.0;
				rhs(i, 0) = g[act[i]];
			}
			rhs(m, 0) = 1.0;
			//minimum-norm solution, as the complete orthogonal decomposition gave it
			const dMatrix2 x = lstsq(K, rhs, std::numeric_limits<double>::epsilon() * (m + 1));
			const vec sol(x.data(), x.data() + x.size());
			if (!std::all_of(sol.begin(), sol.end(), [](const double e) { return std::isfinite(e); })) break;
			int worst = -1;
			double least = 0.0;
			for (int i = 0; i < m; i++)
				if (sol[i] < least) { least = sol[i]; worst = i; }
			if (worst < 0) {
				std::fill(w.begin(), w.end(), 0.0);
				for (int i = 0; i < m; i++) w[act[i]] = sol[i];
				return objective(G, g, trg2, w);
			}
			act.erase(act.begin() + worst);
		}
		return std::numeric_limits<double>::infinity();
	}

	//Frank-Wolfe gap grad.w - min_i grad_i, grad = 2 (G w - g): an upper bound on f(w) - min f over the
	//simplex, zero exactly at the optimum.  Gw = G w.
	double fw_gap(const vec& Gw, const vec& g, const vec& w)
	{
		const vec grad = axpby(2.0, Gw, -2.0, g);
		return std::max(0.0, dotv(grad, w) - *std::min_element(grad.begin(), grad.end()));
	}

	//FISTA step constant L = 2 lambda_max(G), 100 power steps: depends on G only, so callers that solve on one G reuse it
	double qp_lipschitz(const dMatrix2& G)
	{
		const int n = nrows(G);
		if (!n) return 1e-12;
		vec z(n, 1.0 / std::sqrt(static_cast<double>(n)));
		double lam = G(0, 0);
		for (int i = 1; i < n; i++) lam = std::max(lam, G(i, i));
		for (int it = 0; it < 100; it++) {
			const vec y = mv(G, z);
			const double nn = norm(y);
			if (nn <= 0.0) break;
			lam = nn;
			for (int i = 0; i < n; i++) z[i] = y[i] / nn;
		}
		return std::max(2.0 * lam, 1e-12);
	}

	//FISTA on the simplex with adaptive restart, step 1/L, L = 2 lambda_max(G).  status: a progress line
	//every 500 iterations.  gap_out: the Frank-Wolfe gap of the returned weights.  L_in > 0: qp_lipschitz(G) of the caller
	double solve_qp(const dMatrix2& G, const vec& g, const double trg2, vec& w,
					const int maxit, const vec* rho, const std::string& spin,
					std::vector<NboQpIteration>* trace, std::ostream* status = nullptr,
					double* gap_out = nullptr, int* it_out = nullptr, const std::function<double(double)>& nbo = {},
					const double L_in = 0.0)
	{
		const int n = nrows(G);
		if (!n) return trg2;
		const double L = L_in > 0.0 ? L_in : qp_lipschitz(G);
		vec y = w, wp = w;
		double t = 1.0, f = objective(G, g, trg2, w);
		//Windowed progress test: a single restart step can stall without convergence
		double f_window = f;
		//G y follows by linearity from G wn and G wp, one product per iteration
		vec Gy(n), Gwn(n), Gwp(n);
		gather_mv(G, y, Gy);
		Gwp = Gy;                                     //wp == y == w on entry
		int it = 1;
		vec wn(n);
		for (; it <= maxit; it++) {
			for (int i = 0; i < n; i++) wn[i] = y[i] - (2.0 / L) * (Gy[i] - g[i]);
			project_simplex(wn);
			gather_mv(G, wn, Gwn);
			const double fn = trg2 - 2.0 * dotv(g, wn) + dotv(wn, Gwn);
			if (fn > f) { y = wn; t = 1.0; Gy = Gwn; }  //restart: the momentum overshot
			else {
				const double tn = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * t * t));
				const double c = (t - 1.0) / tn;
				for (int i = 0; i < n; i++) {
					y[i] = wn[i] + c * (wn[i] - wp[i]);
					Gy[i] = Gwn[i] + c * (Gwn[i] - Gwp[i]);
				}
				t = tn;
			}
			double step = 0.0;
			for (int i = 0; i < n; i++) step = std::max(step, std::abs(wn[i] - wp[i]));
			const double df = std::abs(fn - f);
			wp = wn;
			Gwp = Gwn;
			f = fn;
			if (trace && (it <= 10 || it % 50 == 0)) {
				NboQpIteration q;
				q.iteration = it;
				q.structures = static_cast<int>(count_above(wn, 1e-6));
				q.d_w = std::sqrt(std::max(0.0, fn));
				q.spin = spin;
				if (rho)
					for (int i = 0; i < n; i++) q.rho_nl += wn[i] * (*rho)[i];
				trace->push_back(q);
			}
			if (df < 1e-14 * std::max(1.0, std::abs(f)) && step < 1e-12) break;
			if (it % 50 == 0 && fw_gap(Gwn, g, wn) <= 1e-10 * std::max(1e-6, f)) break;
			if (it % 500 == 0) {
				if (status)
					*status << "NRT" << (spin.empty() ? "" : " " + spin) << ": iteration " << it << ", D(w) "
							<< std::sqrt(std::max(0.0, f))
							<< (nbo ? " (NBO " + std::to_string(nbo(std::sqrt(std::max(0.0, f)))) + ")" : "")
							<< ", " << count_above(wn, 1e-6)
							<< " weighted, gap " << fw_gap(Gwn, g, wn) << std::endl;
				if (f_window - f < 1e-11 * std::max(1.0, std::abs(f))) break;
				f_window = f;
			}
		}
		w = wp;
		if (gap_out) gap_out[0] = fw_gap(Gwp, g, wp);
		if (it_out) it_out[0] = std::min(it, maxit);
		return f;
	}

	//-nrt_tie: lexicographic tie-break among near-optimal weights. Gamma_parent + Gamma_ab = Gamma_a + Gamma_b for
	//fixed orbitals, so the fit drains the parent along a flat direction at no cost. Minimise f(w) - lambda c.w with
	//c = 1e-3^rank (rank = pairs moved from the parent) for the largest lambda whose f stays within (1 + delta) f*:
	//exactly flat directions move at any lambda > 0, parent first, then singles, ...; the 1e-3 steps make it
	//lexicographic to ~0.1 % weight. Returns f of the new w; note gets the rank-0 (reference) share and D(w) before -> after.
	double tie_break(const dMatrix2& G, const vec& g, const double trg2, vec& w, const ivec& rank,
					 const double delta, const std::string& spin, std::string& note)
	{
		const int n = static_cast<int>(w.size());
		vec c(n), r0(n, 0.0);
		for (int i = 0; i < n; i++) {
			c[i] = std::pow(1e-3, std::min(rank[i], 8));
			if (!rank[i]) r0[i] = 1.0;
		}
		const double f0 = objective(G, g, trg2, w), budget = f0 + delta * std::max(f0, 1e-12);
		vec best = w;
		double fbest = f0;
		const double L = qp_lipschitz(G);
		//one penalised solve from the best feasible weights; true when it stays within the budget
		auto run = [&](const double lam) {
			vec x = best;
			solve_qp(G, axpby(1.0, g, 0.5 * lam, c), trg2, x, 200000, nullptr, spin, nullptr, nullptr, nullptr, nullptr, {}, L);
			const double fx = objective(G, g, trg2, x);
			if (fx > budget) return false;
			if (dotv(c, x) > dotv(c, best)) { best = x; fbest = fx; }
			return true;
		};
		//bracket: lambda in units of f*, doubled until over budget (or halved until within it), then bisected
		double lo = 0.0, hi = 1e-6 * std::max(f0, 1e-12);
		if (run(hi)) {
			for (int k = 0; k < 100 && run(2.0 * hi); k++) hi *= 2.0;
			lo = hi;
			hi *= 2.0;
		}
		else
			for (int k = 0; k < 60 && !run(0.5 * hi); k++) hi *= 0.5;
		if (lo > 0.0)
			for (int k = 0; k < 20; k++) {
				const double mid = 0.5 * (lo + hi);
				(run(mid) ? lo : hi) = mid;
			}
		std::ostringstream os;
		os << "-nrt_tie " << delta << ": reference share " << 100.0 * dotv(r0, w) << " % -> " << 100.0 * dotv(r0, best)
		   << " %, D(w) " << std::sqrt(std::max(0.0, f0)) << " -> " << std::sqrt(std::max(0.0, fbest));
		note = os.str();
		w = best;
		return fbest;
	}
}

void native_nrt(NboNrt& nrt, const NAOResult& nao, const NboLewis& lewis,
				const std::vector<NboE2Entry>& e2, const bvec2& bondable,
				const NboOptions& options, const std::string& spin, const double scale,
				std::ostream& log, const vec2* xyz)
{
	const auto clock = [] { return std::chrono::steady_clock::now(); };
	const auto secs = [](const std::chrono::steady_clock::time_point a,
						 const std::chrono::steady_clock::time_point b) {
		return std::chrono::duration<double>(b - a).count();
	};
	const auto t_start = clock();

	const int na = static_cast<int>(nao.atoms.size());
	const int nn = static_cast<int>(nao.orbitals.size());
	//NBO 7's D per spin is sqrt((||Gamma_s - sum_a w_a P_a||^2 + 0.001) / n_NAO), Gamma_s = Gamma / scale: one structure
	//leaves 2 rho_NL(s) in the norm, and n D^2 - 2 rho_NL(s) = 0.0010 in every spin of the 41 nbo_reference_v2 goldens
	const auto nbo_units = [&](const double d) { return std::sqrt((d * d / (scale * scale) + 0.001) / nn); };
	const auto nbo_d = [&](const double d) { return " (NBO " + std::to_string(nbo_units(d)) + ")"; };
	ivec Z(na, 0);
	for (int a = 0; a < na; a++) Z[a] = nao.atoms[a].Z;

	ivec ncore(na, 0);
	for (const NboFunction& f : lewis.orbitals)
		if (f.type == "CR") ncore[f.centers[0]]++;
	Topology parent(na);
	for (int a = 0; a < na; a++) {
		parent.at(a, a) = lewis.topo[a][a] - ncore[a];
		for (int b = 0; b < na; b++)
			if (b != a) parent.at(a, b) = lewis.topo[a][b];
	}
	parent.mc = lewis.multi;
	std::sort(parent.mc.begin(), parent.mc.end());
	nrt.parent_topo.push_back(NboTopo{ spin, parent.matrix(), parent.mc });
	const int n_pairs = parent.pairs();

	Limits L;
	L.bondable = bondable;  //nrt_bond_scale screen, not the search's
	L.ion = options.nrt_ion;
	L.use_components = options.nrt_components;
	L.shift_arrows = options.nrt_mirror;
	L.units = options.max_centres > 2 || !parent.mc.empty();
	L.max_centres = options.max_centres;
	for (const ivec& u : parent.mc) L.max_centres = std::max(L.max_centres, static_cast<int>(u.size()));
	L.deloc = delocalisation_graph(lewis, e2, options.nrt_e2_kcal, na, L.bondable);
	L.comp = components(L.deloc);
	L.dative.assign(na, bvec(na, false));
	for (const NboE2Entry& e : e2) {
		const NboFunction& don = lewis.orbitals[e.donor_index - 1];
		const NboFunction& acc = lewis.orbitals[e.acceptor_index - 1];
		if (e.energy_kcal < options.nrt_e2_kcal || don.type != "LP" || acc.type != "LV") continue;
		const int a = don.centers[0], b = acc.centers[0];
		if (a != b && L.bondable[a][b]) L.dative[a][b] = true;
	}
	L.split.assign(na, bvec(na, false));
	for (const NboE2Entry& e : e2) {
		const ivec& c = lewis.orbitals[e.donor_index - 1].centers;
		if (e.split && c.size() == 2) L.split[c[0]][c[1]] = L.split[c[1]][c[0]] = true;
	}
	L.cap.assign(na, 0);
	L.parent_electrons.assign(na, 0);
	L.free_atom.assign(na, options.nrt_subspace.empty());
	for (const int a : options.nrt_subspace)
		if (a >= 1 && a <= na) L.free_atom[a - 1] = true;
	for (int a = 0; a < na; a++) L.parent_electrons[a] = parent.electrons(a);
	{
		ivec nval(na, 0);
		for (const NAO& o : nao.orbitals)
			if (o.type == NAOClass::Valence) nval[o.atom]++;
		//Cap = valence NAOs, but never below the parent's count: a hypervalent parent must stay reachable
		for (int a = 0; a < na; a++) L.cap[a] = std::max(nval[a], parent.used(a));
		L.valence.assign(na, 0);
		for (int a = 0; a < na; a++) L.valence[a] = static_cast<int>(std::lround(nao.atoms[a].Z_eff));
		for (const NAO& o : nao.orbitals)
			if (o.type == NAOClass::Core) L.valence[o.atom] -= 2;
	}

	//Budget from octet slots and a Gram-matrix work guard (k^2 n_NAO per pair); -nrt_max overrides both
	int budget = options.nrt_max_candidates;
	//-nrt_target growth stops at this many candidates: the Gram matrix is nc^2
	size_t pool_cap = static_cast<size_t>(options.nrt_max_candidates);
	if (!options.nrt_max_set) {
		int slots = 0, active = 0;
		for (int a = 0; a < na; a++) {
			bool deloc = false;
			for (int b = 0; b < na && !deloc; b++) deloc = L.deloc[a][b] > 0.0;
			if (!deloc) continue;
			active++;
			slots += 1 + std::max(0, L.cap[a] - parent.used(a));
		}
		int ncore_total = 0;
		for (const int c : ncore) ncore_total += c;
		const double k = n_pairs + ncore_total;
		const int afford = static_cast<int>(std::sqrt(1.0e14 / std::max(k * k * nn, 1.0)));
		const int chem = std::max(64, NRT_PER_SLOT * slots);
		const int want = std::min(chem, std::max(64, afford));
		pool_cap = std::min(pool_cap, static_cast<size_t>(std::max(64, afford)));
		if (want < budget) {
			budget = want;
			//The budget changes the answer, so it is reported
			log << "NRT" << (spin.empty() ? "" : " " + spin) << ": candidate budget " << budget
				<< " of " << options.nrt_max_candidates << ": " << active << " delocalising atom(s), "
				<< slots << " octet slot(s) -> " << chem << ", machine guard " << afford << " at "
				<< nn << " NAOs (-nrt_max overrides both)\n";
			nrt.notes.push_back("candidate budget " + std::to_string(budget) + " of " +
								 std::to_string(options.nrt_max_candidates) + ": " +
								 std::to_string(active) + " delocalising atom(s), " +
								 std::to_string(slots) + " octet slot(s) -> " + std::to_string(chem) +
								 ", machine guard " + std::to_string(afford) + " at " +
								 std::to_string(nn) + " NAOs (-nrt_max overrides both)");
		}
	}

	std::vector<Candidate> cands;
	std::set<ivec> seen;
	std::set<ivec> walked{ parent.key() };  //roots the arrow walk has started from
	std::vector<Topology> references{ parent };  //-nrt_tie ranks by pair moves to the nearest of these
	int ref_cycles = 0;
	Topology anchor = parent;  //-nrt_ref: the structure the walk's charge screen is anchored to, the leading one
	int switches = 0;
	//-nrt_ref walks build only structures whose approximate reduced cost says they lower D(w); the rest stay
	//deferred and are priced again after every refit, so none is dropped for good
	const double ref_screen = options.nrt_screen >= 0.0 ? options.nrt_screen : 0.0;
	{
		Candidate p;
		p.topo = parent;
		cands.push_back(p);
		seen.insert(parent.key());
	}
	//Arrow walk from roots, at most `want` structures past depth one.  A resonance arrow couples two
	//pair moves, so depth-one states are intermediates: walked through, counted, not returned, unless arrow
	size_t intermediates = 0;
	//rewalk: expand through structures earlier walks reached, so a symmetry reference's neighbourhood is its own
	const auto grow = [&](std::vector<Candidate> level, const size_t want, const bool report, const bool rewalk = false) {
		//Rank intermediates by summed E2 price before applying the budget.
		const auto richer = [](const Candidate& a, const Candidate& b) { return a.score > b.score; };
		const auto shortlist = [&richer](std::vector<Candidate>& v, const size_t keep) {
			std::stable_sort(v.begin(), v.end(), richer);
			if (v.size() > keep) v.resize(keep);
		};
		std::vector<Candidate> found;
		std::set<ivec> here;
		size_t paid = 0;
		for (int depth = 1; depth <= options.nrt_max_arrows; depth++) {
			const size_t level_cap = (depth == 1) ? 4 * want : want - paid;
			std::vector<Candidate> made;
			for (const Candidate& c : level) {
				expand(c, L, made);
				//O(n^2) children per parent: prune before the level grows an order of magnitude past its cap
				if (made.size() > 8 * level_cap + 1024) shortlist(made, level_cap);
			}
			shortlist(made, level_cap);
			std::vector<Candidate> next;
			for (Candidate& c : made) {
				const bool fresh = seen.insert(c.topo.key()).second;
				if (!(fresh || (rewalk && here.insert(c.topo.key()).second))) continue;
				if (fresh) {
					here.insert(c.topo.key());
					if (c.depth > 1 || c.arrow) { paid++; found.push_back(c); }
					else intermediates++;
				}
				next.push_back(std::move(c));
			}
			if (report)
				nrt.arrows.push_back("ARROWS depth " + std::to_string(depth) + " generates " +
									 std::to_string(next.size()) + " new structures from " +
									 std::to_string(level.size()));
			level = std::move(next);
			if (level.empty() || paid >= want) break;
		}
		return found;
	};
	const auto t_search0 = clock();
	vec2 dist;
	if (xyz) {
		dist.assign(na, vec(na, 0.0));
		for (int a = 0; a < na; a++)
			for (int b = 0; b < na; b++)
				dist[a][b] = std::hypot((*xyz)[a][0] - (*xyz)[b][0], (*xyz)[a][1] - (*xyz)[b][1], (*xyz)[a][2] - (*xyz)[b][2]);
	}
	const std::vector<ivec> maps = options.nrt_symmetry ? symmetry_maps(Z, L, xyz ? &dist : nullptr) : std::vector<ivec>();
	//Caps equal over each atom orbit: the parent's hypervalent atom raised only its own, so images_of dropped every
	//image that moves it (Ni(CO)4's Ni=C8 parent: no C6 image, Ni-C6 0.62 against 1.33, main_tm 24 Oct)
	const auto even_caps = [&]() {
		for (bool moved = true; moved;) {
			moved = false;
			for (const ivec& p : maps)
				for (int a = 0; a < na; a++)
					if (L.cap[p[a]] < L.cap[a]) { L.cap[p[a]] = L.cap[a]; moved = true; }
		}
	};
	even_caps();
	//the walk's budget can cut through a symmetry orbit; the images of what it kept complete it.  New means not seen,
	//or under -nrt_mirror not a candidate: seen also holds the dropped intermediates
	const auto listed = [&]() {
		if (!options.nrt_mirror) return seen;
		std::set<ivec> keys;
		for (const Candidate& c : cands) keys.insert(c.topo.key());
		return keys;
	};
	const auto complete_orbits = [&](const size_t from) {
		bool capped = false;
		std::set<ivec> have = listed();
		for (size_t i = from, end = cands.size(); i < end; i++) {
			const Candidate c0 = cands[i];
			for (Topology& t : images_of(c0.topo, maps, L, 64, capped))
				if (have.insert(t.key()).second) {
					seen.insert(t.key());
					Candidate c;
					c.topo = std::move(t);
					c.depth = c0.depth;
					c.score = c0.score;
					c.root = c0.root;
					cands.push_back(std::move(c));
				}
		}
	};
	{
		for (Candidate& c : grow({ cands[0] }, static_cast<size_t>(budget), true))
			cands.push_back(std::move(c));
		nrt.notes.push_back("half-arrow intermediates dropped: " + std::to_string(intermediates) +
							 " of " + std::to_string(cands.size() + intermediates));
		//NBO's symmetry references: the structures the parent's own invariant matches are walked as well, so
		//a parent that breaks the molecule's symmetry (Ni(CO)4's one Ni-C bond) does not tilt the arrow walk
		//toward its own ligand
		if (options.nrt_symmetry) {
			const std::string pform = canonical_form(parent, Z);
			std::vector<Candidate> refs;
			for (size_t i = 1; i < cands.size(); i++)
				if (canonical_form(cands[i].topo, Z) == pform) {
					Candidate r;
					r.topo = cands[i].topo;
					refs.push_back(std::move(r));
				}
			//the images no arrow walk reaches, such as benzene's second Kekule structure three pair moves away
			bool capped = false;
			int images = 0;
			std::set<ivec> have = listed();
			for (Topology& t : images_of(parent, maps, L, 64, capped))
				if (have.insert(t.key()).second) {
					seen.insert(t.key());
					Candidate c;
					c.topo = t;
					cands.push_back(std::move(c));
					Candidate r;
					r.topo = std::move(t);
					refs.push_back(std::move(r));
					images++;
				}
			nrt.notes.push_back(std::to_string(images) + " symmetry image(s) of the parent added" +
								 (capped ? ", the closure stopped at 64 images" : ""));
			if (!refs.empty() && cands.size() < pool_cap) {
				const size_t before = cands.size(), n_refs = refs.size();
				for (const Candidate& r : refs) {
					walked.insert(r.topo.key());
					references.push_back(r.topo);
				}
				const size_t room = std::min(n_refs * static_cast<size_t>(budget), pool_cap - cands.size());
				for (Candidate& c : grow(std::move(refs), room, false, options.nrt_mirror)) cands.push_back(std::move(c));
				nrt.notes.push_back(std::to_string(n_refs) + " symmetry reference(s) of the parent walked, " +
									 std::to_string(cands.size() - before) + " new structures");
			}
			const size_t before = cands.size();
			complete_orbits(1);
			nrt.notes.push_back(std::to_string(cands.size() - before) + " symmetry image(s) complete the walk's orbits");
		}
	}
	//-nrt_exhaustive adds the enumeration to the walk, so it is a superset of the default and cannot fit worse.  Alone it
	//lost (benzene D(w) 0.092 vs 0.064, acetate 0.098 vs 0.076): the depth-first cap keeps the early slots only and the
	//enumeration around the search parent misses what the -nrt_ref parent switches reach
	if (options.nrt_exhaustive) {
		std::vector<Candidate> all;
		enumerate(parent, L, n_pairs, static_cast<size_t>(budget), all);
		const bool cut = all.size() >= static_cast<size_t>(budget);
		const size_t before = cands.size();
		for (Candidate& c : all)
			if (seen.insert(c.topo.key()).second)
				cands.push_back(std::move(c));
		if (cut) complete_orbits(before);
		nrt.notes.push_back("exhaustive enumeration adds " + std::to_string(cands.size() - before) + " topologies" +
							 (cut ? ", NOT exhaustive: it stopped at the " + std::to_string(budget) +
										"-candidate budget (raise -nrt_max_candidates)" : ""));
	}
	double search_seconds = secs(t_search0, clock());

	const auto t_gram0 = clock();
	const dMatrix2& gamma = lewis.gamma;
	double electrons = 0.0;
	for (int i = 0; i < nn; i++) electrons += gamma(i, i);

	Blocks B;
	B.atom.assign(na, ivec());
	for (int i = 0; i < nn; i++) {
		B.atom[nao.orbitals[i].atom].push_back(i);
		if (nao.orbitals[i].type == NAOClass::Core) B.core.push_back(i);
	}
	//Candidate-independent slot order: leading eigenvalue of the slot block with cores removed, so a
	//core is never taken for a lone pair
	dMatrix2 g_nocore = gamma;
	for (const int i : B.core) g_nocore(i, i) -= gamma(i, i);
	B.score_atom.assign(na, 0.0);
	for (int a = 0; a < na; a++) {
		if (B.atom[a].empty()) continue;
		vec v;
		B.score_atom[a] = leading_block(g_nocore, B.atom[a], v);
	}
	for (int a = 0; a < na; a++)
		for (int b = a + 1; b < na; b++) {
			if (!bondable[a][b] || B.atom[a].empty() || B.atom[b].empty()) continue;
			ivec idx = B.atom[a];
			idx.insert(idx.end(), B.atom[b].begin(), B.atom[b].end());
			vec v;
			B.score_pair[{ a, b }] = leading_block(g_nocore, idx, v);
			B.pair[{ a, b }] = std::move(idx);
		}
	//every k-centre unit of cands[from, end): serial, before the parallel builds read B
	const auto enrol = [&](const size_t from) {
		for (size_t i = from; i < cands.size(); i++)
			for (const ivec& u : cands[i].topo.mc) {
				if (B.unit_id.count(u)) continue;
				ivec idx;
				for (const int a : u) idx.insert(idx.end(), B.atom[a].begin(), B.atom[a].end());
				vec v;
				B.score_unit.push_back(leading_block(g_nocore, idx, v));
				B.unit_id[u] = static_cast<int>(B.unit.size());
				B.unit.push_back(std::move(idx));
				B.unit_atoms.push_back(u);
			}
	};

	//the isometries in the NAO basis: an image of a built structure starts its sweeps from the source's vectors, rotated
	std::vector<NaoGroup> groups;
	std::vector<SymOp> ops;
	if (options.nrt_rotate && xyz && !maps.empty()) {
		std::map<std::array<int, 3>, std::vector<std::pair<int, int>>> members;
		for (int i = 0; i < nn; i++) members[{ nao.orbitals[i].atom, nao.orbitals[i].l, nao.orbitals[i].shell }].push_back({ nao.orbitals[i].m, i });
		for (auto& [k, v] : members) {
			std::sort(v.begin(), v.end());
			NaoGroup grp{ k[0], k[1], k[2], ivec() };
			for (const auto& mi : v) grp.idx.push_back(mi.second);
			groups.push_back(std::move(grp));
		}
		for (const ivec& pi : maps)
			if (std::optional<SymOp> op = nao_op(pi, *xyz, groups, gamma)) ops.push_back(std::move(*op));
		if (ops.size() < maps.size())
			nrt.notes.push_back(std::to_string(maps.size() - ops.size()) + " of " + std::to_string(maps.size()) +
								 " isometries miss the NAO density by 1 % or more; their images start from scratch");
	}
	int rotated = 0, stalled = 0;
#ifdef _OPENMP
	const int nthreads = options.threads > 0 ? options.threads : omp_get_max_threads();
#else
	const int nthreads = 1;
#endif
	const double trg2 = frob2(gamma);
	double orbital_seconds = 0.0, pair_seconds = 0.0, gram_seconds = 0.0, minimize_seconds = 0.0;
	bool projector = false;
	int nc = 0;
	dMatrix2 G;
	vec g, w;
	vec rho;
	double f = 0.0, f0 = 0.0, fista_gap = 0.0;
	int fista_its = 0;
	//-nrt_target: walk arrows from every structure the fit weights and refit, until D(w) reaches the
	//target or no unwalked structure carries weight (NBO 7's multi-reference search)
	const size_t trace_mark = nrt.qp_iterations.size();
	size_t built = 0;
	auto t_cycle0 = t_gram0;
	//-nrt_screen: a walk's structures get orbitals from their root's untouched slots, a greedy fill and three sweeps;
	//from those, the reduced cost r_j = 2 (s Tr(V_j^T Gamma_w V_j) - g_j) - 2 (w.G.w - g.w), Gamma_w = sum_i w_i s V_i V_i^T,
	//admits the 16 most negative below the threshold with their symmetry orbits, built in full, refitted, until none is left
	std::vector<Candidate> deferred;
	int screen_rounds = 0;
	size_t screen_walked = 0, screen_built = 0;
	//a walk structure's start: its root's orbitals on every slot the arrows did not touch, the rest filled greedily
	const auto seed = [&](Candidate& c) {
		if (c.root < 0) return;
		{
			const Candidate& r = cands[c.root];
			bvec touched(na, false);
			for (int a = 0; a < na; a++)
				for (int b = 0; b < na; b++)
					if (c.topo.at(a, b) != r.topo.at(a, b)) touched[a] = touched[b] = true;
			const dMatrix2 rV = orbitals(r, B, nn);
			ivec keep;
			for (int q = 0; q < ncols(rV); q++)
				if (r.owner[q].first >= 0 && !touched[r.owner[q].first] && !touched[r.owner[q].second]) keep.push_back(q);
			c.M = dMatrix2(nn, keep.size());
			for (size_t q = 0; q < keep.size(); q++) {
				const std::pair<int, int> o = r.owner[keep[q]];
				for (const int i : o.first == o.second ? B.atom[o.first] : B.pair.at(o)) c.M(i, q) = rV(i, keep[q]);
				c.owner.push_back(o);
			}
		}
	};
	const auto approximate = [&](Candidate& c, const int sweeps = 3, BuildWork* work = nullptr) {
		seed(c);
		build_orbitals(c, gamma, B, sweeps, false, 0, work);
		if (!c.feasible) return;
		TraceWork tw;
		c.g = scale * trace_vav(c, B, gamma, tw);
	};
	//-nrt_ref parent: of the weighted structures, the one nearest the resonance hybrid sum_i w_i T_i (squared distance
	//over the upper triangle, lone pairs included), ties to the larger weight. The heaviest structure is no parent when
	//the weight is spread: Ni(CO)4's carries 4 % and is a Ni=C-O carbanion. Only the references (nrt_ref x the leading weight)
	//compete: over every weighted structure a 0.3 % one wins. lo >= 0 replaces that floor (the reported parent's tie set)
	const auto central = [&](const double lo = -1.0) {
		std::vector<double> hyb(static_cast<size_t>(na) * na, 0.0);
		for (int i = 0; i < nc; i++)
			if (w[i] > options.nrt_weight_floor)
				for (size_t q = 0; q < hyb.size(); q++) hyb[q] += w[i] * cands[i].topo.t[q];
		const double floor = lo >= 0.0 ? lo : std::max(options.nrt_weight_floor, options.nrt_ref * *std::max_element(w.begin(), w.end()));
		int best = 0;
		double bd = std::numeric_limits<double>::max();
		for (int i = 0; i < nc; i++) {
			if (w[i] < floor) continue;
			double d = 0.0;
			for (int a = 0; a < na; a++)
				for (int b = a; b < na; b++) {
					const double x = cands[i].topo.at(a, b) - hyb[static_cast<size_t>(a) * na + b];
					d += x * x;
				}
			if (d < bd - 1e-12 || (d < bd + 1e-12 && w[i] > w[best])) { bd = d; best = i; }
		}
		return best;
	};
	const auto price = [&](const std::vector<Candidate>& set) {
		const int nd = static_cast<int>(set.size());
		const int nt = nthreads;
		//Gamma_w in chunks of nt weighted structures: their V built in parallel, then added in index order over fixed
		//row panels, so the sum does not depend on the thread count
		ivec on;
		for (int i = 0; i < nc; i++)
			if (w[i] > 0.0) on.push_back(i);
		dMatrix2 gw(nn, nn);
		const int panel = 64, np = (nn + panel - 1) / panel;
		std::vector<dMatrix2> Vw(std::min<size_t>(on.size(), static_cast<size_t>(nt)));
		for (size_t c0 = 0; c0 < on.size(); c0 += Vw.size()) {
			const int m = static_cast<int>(std::min(Vw.size(), on.size() - c0));
#pragma omp parallel for schedule(dynamic) num_threads(nt)
			for (int q = 0; q < m; q++) Vw[q] = orbitals(cands[on[c0 + q]], B, nn);
#pragma omp parallel for schedule(dynamic) num_threads(nt)
			for (int p = 0; p < np; p++) {
				const int p0 = p * panel, wp = std::min(panel, nn - p0);
				for (int q = 0; q < m; q++) {
					const int k = ncols(Vw[q]);
					if (k > 0) cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, wp, nn, k, w[on[c0 + q]] * scale, &Vw[q](p0, 0), k, Vw[q].data(), k, 1.0, &gw(p0, 0), nn);
				}
			}
		}
		Vw.clear();
		vec Gw;
		gather_mv(G, w, Gw);
		const double level = dotv(w, Gw) - dotv(g, w);
		vec r(nd);
#pragma omp parallel num_threads(nt)
		{
			TraceWork tw;
#pragma omp for schedule(dynamic)
			for (int j = 0; j < nd; j++) r[j] = 2.0 * (scale * trace_vav(set[j], B, gw, tw) - set[j].g) - 2.0 * level;
		}
		return r;
	};
	const auto admit = [&](const double cut) {
		const int nd = static_cast<int>(deferred.size());
		if (!nd) return 0;
		const vec r = price(deferred);
		ivec order(nd);
		for (int j = 0; j < nd; j++) order[j] = j;
		std::stable_sort(order.begin(), order.end(), [&](const int a, const int b) { return r[a] < r[b]; });
		std::set<ivec> pick;
		bool capped = false;
		for (int j = 0, seeds = 0; j < nd && seeds < 16 && r[order[j]] < cut; j++)
			if (pick.insert(deferred[order[j]].topo.key()).second) {
				seeds++;
				for (const Topology& t : images_of(deferred[order[j]].topo, maps, L, 64, capped)) pick.insert(t.key());
			}
		int joined = 0;
		std::vector<Candidate> rest;
		for (Candidate& c : deferred)
			if (pick.count(c.topo.key())) {
				Candidate d;
				d.topo = std::move(c.topo);
				d.depth = c.depth;
				d.component = c.component;
				d.score = c.score;
				d.root = c.root;
				cands.push_back(std::move(d));
				joined++;
			}
			else rest.push_back(std::move(c));
		deferred = std::move(rest);
		screen_built += joined;
		return joined;
	};
	for (int cycle = 1;;) {
		const int nc0 = static_cast<int>(cands.size());
		enrol(built);
		//progress output only where a step takes long enough to watch; -no_date silences it
		const bool show = !constants::hide_timings && nc0 >= 500;
		std::optional<ProgressBar> pb;
		//source[i] = {j, op, inverse}: breadth first through the ops from the structures that have orbitals, then from
		//each structure no op reaches, which is built
		std::vector<std::array<int, 3>> source(nc0, { -1, -1, 0 });
		ivec order;
		if (!ops.empty()) {
			std::map<ivec, int> index;
			for (int i = 0; i < nc0; i++) index.emplace(cands[i].topo.key(), i);
			bvec reached(nc0, false);
			std::deque<int> queue;
			const auto spread = [&]() {
				while (!queue.empty()) {
					const int j = queue.front();
					queue.pop_front();
					for (int k = 0; k < static_cast<int>(ops.size()); k++)
						for (int inv = 0; inv < 2; inv++) {
							const ivec& p = ops[k].perm;
							Topology t(na);
							for (int a = 0; a < na; a++)
								for (int b = 0; b < na; b++)
									if (inv) t.at(a, b) = cands[j].topo.at(p[a], p[b]);
									else t.at(p[a], p[b]) = cands[j].topo.at(a, b);
							if (inv) {
								ivec q(na);
								for (int a = 0; a < na; a++) q[p[a]] = a;
								t.place_units(cands[j].topo, q);
							}
							else t.place_units(cands[j].topo, p);
							const auto it = index.find(t.key());
							if (it == index.end() || reached[it->second]) continue;
							reached[it->second] = true;
							source[it->second] = { j, k, inv };
							order.push_back(it->second);
							queue.push_back(it->second);
						}
				}
			};
			for (int i = 0; i < static_cast<int>(built); i++) {
				reached[i] = true;
				queue.push_back(i);
			}
			spread();
			for (int i = static_cast<int>(built); i < nc0; i++)
				if (!reached[i]) {
					reached[i] = true;
					queue.push_back(i);
					spread();
				}
		}
		//levels of the breadth-first tree: a structure starts from its source's rotated vectors once the source is built,
		//and only from a source whose sweeps converged; one that stopped at the cap leaves its images their own start
		std::vector<ivec> levels(1);
		ivec depth(nc0, 0);
		bvec keep(nc0, false);
		for (int i = static_cast<int>(built); i < nc0; i++)
			if (source[i][0] < 0) levels[0].push_back(i);
		for (const int i : order) {
			keep[source[i][0]] = true;
			depth[i] = depth[source[i][0]] + 1;
			if (static_cast<int>(levels.size()) <= depth[i]) levels.emplace_back();
			levels[depth[i]].push_back(i);
		}
		for (const ivec& list : levels) {
			for (const int i : list) {
				if (source[i][0] < 0) continue;
				const Candidate& s = cands[source[i][0]];
				if (!s.feasible || !s.converged || !ncols(s.M)) continue;
				const SymOp& op = ops[source[i][1]];
				const bool inv = source[i][2] != 0;
				ivec p = op.perm;
				if (inv)
					for (int a = 0; a < na; a++) p[op.perm[a]] = a;
				Candidate& c = cands[i];
				c.M = apply_op(op, groups, s.M, inv);
				c.owner = s.owner;
				for (std::pair<int, int>& o : c.owner)
					if (o.first >= 0) o = std::minmax(p[o.first], p[o.second]);
					else if (o.first <= -2) {
						ivec u = B.unit_atoms[-2 - o.first];
						for (int& a : u) a = p[a];
						std::sort(u.begin(), u.end());
						const auto it = B.unit_id.find(u);
						o = it == B.unit_id.end() ? std::make_pair(-1, -1) : std::make_pair(-2 - it->second, -2 - it->second);
					}
			}
			const int nb = static_cast<int>(list.size());
			if (show && nb >= 500)
				pb.emplace(static_cast<unsigned long long>(nb), 50, "=", " ", "NRT: orbitals of " + std::to_string(nb) + " structures", log);
#pragma omp parallel num_threads(nthreads)
			{
				BuildWork work;
#pragma omp for schedule(dynamic)
				for (int x = 0; x < nb; x++) {
					if (pb) pb->update();
					Candidate& c = cands[list[x]];
					const dMatrix2 V = build_orbitals(c, gamma, B, 200, keep[list[x]], options.nrt_stall, &work);
					if (!c.feasible) continue;
					const dMatrix2 GV = mm(gamma, V);
					double tr = 0.0;
					for (size_t y = 0; y < V.size(); y++) tr += V.data()[y] * GV.data()[y];
					c.g = scale * tr;
					c.rho_nl = electrons - tr;
				}
			}
			pb.reset();
			for (const int i : list)
				if (cands[i].feasible && !cands[i].converged && cands[i].sweeps < 200) stalled++;
		}
		for (int i = static_cast<int>(built); i < nc0; i++) {
			rotated += cands[i].feasible && cands[i].warm;
			cands[i].M = dMatrix2(0, 0);
		}

		if (options.debug) {
			int capped = 0, feas = 0, warm = 0;
			long total = 0, warm_sweeps = 0;
			double worst = 0.0;
			for (const Candidate& c : cands) {
				if (!c.feasible) continue;
				feas++;
				total += c.sweeps;
				if (c.warm) { warm++; warm_sweeps += c.sweeps; }
				if (!c.converged) { capped++; worst = std::max(worst, c.change); }
			}
			log << "NRT" << (spin.empty() ? "" : " " + spin) << ": orbital sweeps " << total << " over "
				<< feas << " candidates (" << warm_sweeps << " over " << warm << " rotated starts), " << capped << " stopped at the cap (worst change " << worst
				<< ", parent " << cands[0].change << " after " << cands[0].sweeps << "); last change by decade:";
			ivec dec(13, 0);
			for (const Candidate& c : cands)
				if (c.feasible)
					dec[std::min(12, std::max(0, static_cast<int>(-std::floor(std::log10(std::max(c.change, 1e-300))))))]++;
			for (int d = 0; d < 13; d++)
				if (dec[d]) log << " 1e-" << d << ":" << dec[d];
			log << "\n";
		}
		//parent stays at index 0, earlier cycles keep their indices
		size_t kept = built;
		for (size_t i = built; i < cands.size(); i++)
			if (cands[i].feasible) {
				if (i != kept) cands[kept] = std::move(cands[i]);
				kept++;
			}
		cands.resize(kept);
		err_checkf(!cands.empty() && cands[0].topo.key() == parent.key(),
				   "NRT: the parent Lewis structure is not representable in its own NAO basis", log);
		nc = static_cast<int>(cands.size());

		//structures of earlier cycles keep their indices, so their block of G stands
		const int n0 = static_cast<int>(built);
		{
			//grown with the old block kept, the new rows and columns zero
			dMatrix2 Gn(nc, nc);
			for (int i = 0; i < std::min(nrows(G), nc); i++)
				for (int j = 0; j < std::min(ncols(G), nc); j++) Gn(i, j) = G(i, j);
			G = std::move(Gn);
		}
		g.resize(nc);
		rho.assign(nc, 0.0);
		for (int i = 0; i < nc; i++) { g[i] = cands[i].g; rho[i] = cands[i].rho_nl; }
		orbital_seconds += secs(t_cycle0, clock());
		const auto t_pairs0 = clock();

		//G_ij = s^2 ||V_i^T V_j||_F^2 = s^2 <P_i, P_j>: pair loop or projector product, whichever is cheaper
		int kmax = 0;
		for (const Candidate& c : cands) kmax = std::max(kmax, ncols(c.X));
		const double dnc = static_cast<double>(nc), dnn = static_cast<double>(nn), dnew = dnc * dnc - static_cast<double>(n0) * n0;
		const double cost_pairs = 0.5 * dnew * static_cast<double>(kmax) * kmax * dnn;
		const double cost_proj = 0.25 * dnew * dnn * dnn + 0.5 * dnc * dnn * dnn * kmax;
		projector = cost_proj < cost_pairs;
		if (projector) {
			//One (R, C) NAO block per pass, sized so Z (nc columns of wr*wc rows) stays near 128 MB
			int nbs = static_cast<int>(std::sqrt(134217728.0 / (8.0 * std::max(1, nc))));
			nbs = std::max(16, std::min(nbs, nn));
			const int nblk = (nn + nbs - 1) / nbs;
			std::vector<std::pair<int, int>> blocks;
			for (int R = 0; R < nblk; R++)
				for (int C = R; C < nblk; C++) blocks.push_back({ R, C });
			vec Zbuf(static_cast<size_t>(nbs) * nbs * nc);
			dMatrix2 Goff = dMatrix2(nblk > 1 ? nc : 0, nc - n0);  //blocks with R < C over the new columns, counted twice below
			//G's new rows and columns start at zero: blocks with R == C, counted once
			//Tiles over the new structures' columns and every row up to them; a tile across the diagonal also fills
			//part of the lower half to stay a plain GEMM rather than a triangular kernel
			const int tile = 128;
			std::vector<std::pair<int, int>> tiles;
			for (int J = n0; J < nc; J += tile)
				for (int I = 0; I < std::min(nc, J + tile); I += tile) tiles.push_back({ I, J });
			const int ntiles = static_cast<int>(tiles.size());
			if (show)
				pb.emplace(static_cast<unsigned long long>(blocks.size()), 50, "=", " ",
						   "NRT: overlaps of " + std::to_string(nc) + " structures", log);
			for (const std::pair<int, int>& blk : blocks) {
				if (pb) pb->update();
				const int r0 = blk.first * nbs, c0 = blk.second * nbs;
				const int wr = std::min(nbs, nn - r0), wc = std::min(nbs, nn - c0);
				const size_t rows = static_cast<size_t>(wr) * wc;
#pragma omp parallel num_threads(nthreads)
				{
					vec Mb, WXb, Vr, Vc;
					ivec used;
#pragma omp for schedule(static)
					for (int a = 0; a < nc; a++) {
						orbital_rows(cands[a], B, r0, wr, Mb, WXb, used, Vr);
						//Y = Vr Vc^T, wr x wc, stored as column a of Z (rows x nc, column-major); its own layout is
						//irrelevant, Z^T Z only sums products of matching entries
						double* Y = Zbuf.data() + static_cast<size_t>(a) * rows;
						const int ka = static_cast<int>(cands[a].owner.size());
						if (ka == 0) { std::fill(Y, Y + rows, 0.0); continue; }
						if (c0 != r0) orbital_rows(cands[a], B, c0, wc, Mb, WXb, used, Vc);
						cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, wr, wc, ka, 1.0, Vr.data(), ka, (c0 == r0 ? Vr : Vc).data(), ka, 0.0, Y, wc);
					}
				}
				const double* Z = Zbuf.data();
				const int zr = static_cast<int>(rows);
				const bool diag = blk.first == blk.second;
				dMatrix2& acc = diag ? G : Goff;
				const int shift = diag ? 0 : n0;
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
				for (int t = 0; t < ntiles; t++) {
					const int I = tiles[t].first, J = tiles[t].second;
					const int wi = std::min(tile, nc - I), wj = std::min(tile, nc - J);
					//acc(I.., J - shift..) += Z(:, I..)^T Z(:, J..); Z column-major is Z^T row-major
					cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, wi, wj, zr, 1.0, Z + static_cast<size_t>(I) * rows, zr,
								Z + static_cast<size_t>(J) * rows, zr, 1.0, &acc(I, J - shift), ncols(acc));
				}
			}
			pb.reset();
			const double s2 = scale * scale;
			for (int i = 0; i < nc; i++)
				for (int j = std::max(i, n0); j < nc; j++) {
					G(i, j) = s2 * (nblk > 1 ? G(i, j) + 2.0 * Goff(i, j - n0) : G(i, j));
					G(j, i) = G(i, j);
				}

			//Probe the tiled product against the direct formula
			const int probes = 96;
			//nc * nc passes INT_MAX from about 46000 candidates
			const size_t ncc = static_cast<size_t>(nc) * nc;
			const size_t stride = std::max<size_t>(1, ncc / probes);
			double worst = 0.0, scale_ref = 1e-300;
			int bad_i = -1, bad_j = -1;
			const int np = static_cast<int>((ncc + stride - 1) / stride);
			vec direct_p(np, 0.0);
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
			for (int q = 0; q < np; q++) {
				const size_t p = static_cast<size_t>(q) * stride;
				const int i = static_cast<int>(p / nc), j = static_cast<int>(p % nc);
				if (j >= i) direct_p[q] = s2 * frob2(mm(orbitals(cands[i], B, nn), orbitals(cands[j], B, nn), true));
			}
			for (size_t p = 0; p < ncc; p += stride) {
				const int i = static_cast<int>(p / nc), j = static_cast<int>(p % nc);
				if (j < i) continue;
				const double direct = direct_p[p / stride];
				const double d = std::abs(direct - G(i, j));
				scale_ref = std::max(scale_ref, std::abs(direct));
				if (d > worst) { worst = d; bad_i = i; bad_j = j; }
			}
			err_checkf(worst <= 1e-8 * scale_ref,
					   "NRT: the projector route disagrees with the pair product at G(" +
						   std::to_string(bad_i) + "," + std::to_string(bad_j) + ") by " +
						   std::to_string(worst),
					   log);
		}
		else {
			if (show)
				pb.emplace(static_cast<unsigned long long>(nc), 50, "=", " ",
						   "NRT: overlaps of " + std::to_string(nc) + " structures", log);
			std::vector<dMatrix2> Vn(nc - n0);
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
			for (int j = n0; j < nc; j++) Vn[j - n0] = orbitals(cands[j], B, nn);
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
			for (int i = 0; i < nc; i++) {
				if (pb) pb->update();
				const dMatrix2 Vi = i >= n0 ? Vn[i - n0] : orbitals(cands[i], B, nn);
				for (int j = std::max(i, n0); j < nc; j++) {
					const double v = scale * scale *
									 frob2(mm(Vi, Vn[j - n0], true));
					G(i, j) = v;
					G(j, i) = v;
				}
			}
			pb.reset();
		}
		pair_seconds += secs(t_pairs0, clock());
		gram_seconds += secs(t_cycle0, clock());

		const auto t_min0 = clock();
		//warm start: the previous cycle's weights, zero on the new structures
		const vec w_prev = w;
		w = vec(nc, 0.0);
		if (built == 0) {
			w[0] = 1.0;
			f0 = objective(G, g, trg2, w);
		}
		else std::copy(w_prev.begin(), w_prev.end(), w.begin());
		//Frank-Wolfe gap of the warm start over the grown set: f(w_prev) - min f, so this cycle cannot take D(w)
		//below sqrt(f(w_prev) - gap)
		double floor_dw = -1.0;
		if (built > 0) {
			vec Gw;
			gather_mv(G, w, Gw);
			floor_dw = std::sqrt(std::max(0.0, objective(G, g, trg2, w) - fw_gap(Gw, g, w)));
		}
		built = static_cast<size_t>(nc);
		nrt.qp_iterations.resize(trace_mark);  //the trace describes the final fit
		f = solve_qp(G, g, trg2, w, 5000, &rho, spin, &nrt.qp_iterations, show ? &log : nullptr,
					 &fista_gap, &fista_its, nbo_units);
		minimize_seconds += secs(t_min0, clock());

		const double dw = std::sqrt(std::max(0.0, f));
		if (options.nrt_exhaustive || options.nrt_target < 0.0 || dw <= options.nrt_target) {
			if (options.nrt_target >= 0.0 && cycle > 1 && !ref_cycles)
				nrt.notes.push_back("D(w) target " + std::to_string(options.nrt_target) + " reached after " +
									 std::to_string(cycle) + " cycles, " + std::to_string(nc) + " structures");
			if (options.nrt_ref <= 0.0) break;
			t_cycle0 = clock();
			//screened structures of the last walk first: refit with each round of admitted ones before new references
			if (admit(ref_screen)) { screen_rounds++; continue; }
			//-nrt_ref: structures of nrt_ref x the leading weight no walk has started from become references, with their
			//symmetry images whatever weight the unsymmetrised fit left those
			const double heavy = options.nrt_ref * *std::max_element(w.begin(), w.end());
			//parent switch: the leading structure anchors the walk's charge screen from here on, so a search parent the
			//fit leaves light no longer bounds which structures the references reach
			{
				const int lead = central();
				if (cands[lead].topo.key() != anchor.key()) {
					anchor = cands[lead].topo;
					for (int a = 0; a < na; a++) {
						L.parent_electrons[a] = anchor.electrons(a);
						L.cap[a] = std::max(L.cap[a], anchor.used(a));
					}
					even_caps();
					switches++;
					nrt.notes.push_back("-nrt_ref cycle " + std::to_string(ref_cycles + 1) + ": parent switched to " +
										 change_string(anchor, parent, Z) + " of the search parent, weight " +
										 std::to_string(100.0 * w[lead]) + " %");
					log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << nrt.notes.back() << std::endl;
				}
			}
			std::map<ivec, int> index;
			for (int i = 0; i < nc; i++) index.emplace(cands[i].topo.key(), i);
			std::vector<Candidate> roots;
			bool capped = false;
			for (int i = 0; i < nc; i++) {
				if (w[i] < heavy || walked.count(cands[i].topo.key())) continue;
				std::vector<Topology> orbit{ cands[i].topo };
				for (Topology& t : images_of(cands[i].topo, maps, L, 64, capped)) orbit.push_back(std::move(t));
				for (Topology& t : orbit)
					if (walked.insert(t.key()).second) {
						references.push_back(t);
						Candidate r;
						const auto it = index.find(t.key());
						r.root = it == index.end() ? -1 : it->second;  //-nrt_screen starts a child from its root's orbitals
						r.topo = std::move(t);
						roots.push_back(std::move(r));
					}
			}
			const bool none = roots.empty();  //roots is moved into grow below
			std::string stop;
			if (none) stop = ref_cycles ? "no new structure reaches the reference weight" : "";
			else if (ref_cycles >= 8) stop = "stopped after 8 cycles with " + std::to_string(roots.size()) + " reference(s) unwalked";
			else if (cands.size() >= pool_cap) stop = "the candidate pool is full at " + std::to_string(pool_cap) + " (-nrt_max raises it)";
			else {
				const size_t room = std::min(static_cast<size_t>(budget), pool_cap - cands.size());
				const size_t before = cands.size();
				for (Candidate& c : grow(std::move(roots), room, false)) cands.push_back(std::move(c));
				complete_orbits(before);
				enrol(before);
				const size_t fresh = cands.size() - before;
				//-nrt_screen, 0 unless given: only structures whose approximate reduced cost says they lower D(w) are built
				if (fresh >= static_cast<size_t>(options.nrt_screen_min)) {
					const int nw = static_cast<int>(fresh);
					//-debug: the walk is also built in full and priced both ways, to see what the screen would miss
					std::vector<Candidate> exact;
					std::vector<Candidate> pristine;
					if (options.debug) { exact.assign(cands.begin() + before, cands.end()); pristine = exact; }
#pragma omp parallel num_threads(nthreads)
					{
						BuildWork work;
#pragma omp for schedule(dynamic)
						for (int x = 0; x < nw; x++) {
							approximate(cands[before + x], 3, &work);
							if (options.debug) {
								const dMatrix2 V = build_orbitals(exact[x], gamma, B, 200, false, options.nrt_stall);
								if (exact[x].feasible) {
									const dMatrix2 GV = mm(gamma, V);
									double tr = 0.0;
									for (size_t y = 0; y < V.size(); y++) tr += V.data()[y] * GV.data()[y];
									exact[x].g = scale * tr;
								}
							}
						}
					}
					//calibration: the walk approximated with 3, 10 and 30 sweeps; per count the misses at the cut, and the
					//cut that keeps every improving structure with how many structures it builds
					if (options.debug)
						for (const int sw : {3, 10, 30}) {
							std::vector<Candidate> trial;
							const auto t0 = std::chrono::steady_clock::now();
							if (sw == 3) trial.assign(cands.begin() + before, cands.end());
							else {
								trial = pristine;
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
								for (int x = 0; x < nw; x++) approximate(trial[x], sw);
							}
							const double t_sw = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
							std::vector<Candidate> both_a, both_e;
							for (int x = 0; x < nw; x++)
								if (trial[x].feasible && exact[x].feasible) { both_a.push_back(trial[x]); both_e.push_back(exact[x]); }
							const vec ra = price(both_a), re = price(both_e);
							int neg = 0, missed = 0, built = 0;
							double worst = 0.0, gap = 0.0, need = -1e300;
							for (size_t j = 0; j < ra.size(); j++) {
								gap = std::max(gap, ra[j] - re[j]);
								if (re[j] < 0.0) {
									neg++;
									need = std::max(need, ra[j]);
									if (ra[j] >= ref_screen) { missed++; worst = std::min(worst, re[j]); }
								}
							}
							for (size_t j = 0; j < ra.size(); j++) built += ra[j] <= need;
							log << "NRT" << (spin.empty() ? "" : " " + spin) << ": screen check " << sw << " sweeps ("
								<< t_sw << " s) over " << ra.size() << " structures: " << neg << " lower D(w) built in full, "
								<< missed << " of them priced at or above " << ref_screen << " approximately (most negative "
								<< worst << "), largest r_approx - r_full " << gap << ", lossless cut " << need << " builds "
								<< built << "\n";
						}
					for (size_t i = before; i < cands.size(); i++)
						if (cands[i].feasible) deferred.push_back(std::move(cands[i]));
					cands.resize(before);
					screen_walked += nw;
					admit(ref_screen);
				}
				nrt.notes.push_back("-nrt_ref cycle " + std::to_string(ref_cycles + 1) + ": D(w) = " + std::to_string(dw) + nbo_d(dw) +
									 " over " + std::to_string(nc) + " structures, " + std::to_string(references.size()) +
									 " reference(s), " + std::to_string(fresh) + " new" +
									 (screen_walked ? ", " + std::to_string(cands.size() - before) + " built" : std::string()));
				log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << nrt.notes.back() << std::endl;
				if (cands.size() == before) stop = fresh ? "no new structure passes the screen" : "the references generate no new structure";
			}
			search_seconds += secs(t_cycle0, clock());
			if (none && !ref_cycles) break;
			if (!stop.empty()) {
				nrt.notes.push_back("-nrt_ref " + std::to_string(options.nrt_ref) + ": " + std::to_string(references.size()) +
									 " reference(s), final D(w) = " + std::to_string(dw) + nbo_d(dw) + " over " +
									 std::to_string(nc) + " structures; " + stop);
				log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << nrt.notes.back() << std::endl;
				break;
			}
			ref_cycles++;
			t_cycle0 = clock();
			cycle++;
			continue;
		}
		t_cycle0 = clock();
		if (admit(options.nrt_screen)) {
			screen_rounds++;
			continue;
		}
		deferred.clear();
		std::vector<Candidate> roots;
		for (int i = 0; i < nc; i++)
			if (w[i] > options.nrt_weight_floor && walked.insert(cands[i].topo.key()).second) {
				Candidate r;
				r.topo = cands[i].topo;
				r.root = i;
				roots.push_back(std::move(r));
			}
		const size_t n_roots = roots.size();
		std::string stop;
		if (roots.empty()) stop = "no unwalked structure carries weight";
		else if (cands.size() >= pool_cap)
			stop = "the candidate pool is full at " + std::to_string(pool_cap) + " (-nrt_max raises it)";
		else {
			const size_t room = std::min(static_cast<size_t>(budget), pool_cap - cands.size());
			const size_t before = cands.size();
			for (Candidate& c : grow(std::move(roots), room, false)) cands.push_back(std::move(c));
			complete_orbits(before);
			enrol(before);
			if (cands.size() == before) stop = "the weighted structures generate no new structure";
			else if (options.nrt_screen >= 0.0 && cands.size() - before >= static_cast<size_t>(options.nrt_screen_min)) {
				const int nw = static_cast<int>(cands.size() - before);
#pragma omp parallel num_threads(nthreads)
				{
					BuildWork work;
#pragma omp for schedule(dynamic)
					for (int x = 0; x < nw; x++) approximate(cands[before + x], 3, &work);
				}
				for (size_t i = before; i < cands.size(); i++)
					if (cands[i].feasible) deferred.push_back(std::move(cands[i]));
				cands.resize(before);
				screen_walked += nw;
				if (!admit(options.nrt_screen)) stop ="no structure of the walk passes the -nrt_screen threshold";
			}
		}
		nrt.notes.push_back("cycle " + std::to_string(cycle) + ": D(w) = " + std::to_string(dw) + nbo_d(dw) +
							 (floor_dw >= 0.0 ? ", bound before the fit " + std::to_string(floor_dw) + nbo_d(floor_dw) : std::string()) + " over " +
							 std::to_string(nc) + " structures, " + std::to_string(n_roots) +
							 " weighted structure(s) walked, " + std::to_string(cands.size() - static_cast<size_t>(nc)) + " new");
		if (!constants::hide_timings) log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << nrt.notes.back() << std::endl;
		search_seconds += secs(t_cycle0, clock());
		if (!stop.empty()) {
			nrt.notes.push_back("D(w) target " + std::to_string(options.nrt_target) + " not reached: " + stop);
			break;
		}
		t_cycle0 = clock();
		cycle++;
	}
	if (screen_walked)
		nrt.notes.push_back("-nrt_screen " + std::to_string(options.nrt_screen) + ": " + std::to_string(screen_built) + " of " +
							 std::to_string(screen_walked) + " walked structures built, over " + std::to_string(screen_rounds) + " refit(s)");
	if (rotated)
		nrt.notes.push_back(std::to_string(rotated) + " structure(s) started from a symmetry image's orbitals, rotated");
	if (stalled)
		nrt.notes.push_back("-nrt_stall " + std::to_string(options.nrt_stall) + ": " + std::to_string(stalled) +
							 " structure(s) stopped their sweeps unconverged before the cap of 200");
	const auto t_min1 = clock();
	{
		NboNrtCycle cy;
		cy.cycle = 1;
		cy.spin = spin;
		cy.structures_found = nc;
		cy.structures_used = static_cast<int>(count_above(w, options.nrt_weight_floor));
		cy.d_w = std::sqrt(std::max(0.0, f));
		nrt.cycles.push_back(cy);
	}
	//Re-solve on the support above the reporting floor, so the reported weights solve the reported
	//problem; the argmin is not unique, only the residual is
	ivec support;
	for (int i = 0; i < nc; i++)
		if (w[i] > options.nrt_weight_floor) support.push_back(i);
	if (!support.empty() && static_cast<int>(support.size()) < nc) {
		const int ns = static_cast<int>(support.size());
		dMatrix2 Gs(ns, ns);
		vec gs(ns), ws(ns);
		vec rs(ns, 0.0);
		for (int i = 0; i < ns; i++) {
			gs[i] = g[support[i]];
			rs[i] = rho[support[i]];
			ws[i] = w[support[i]];
			for (int j = 0; j < ns; j++) Gs(i, j) = G(support[i], support[j]);
		}
		project_simplex(ws);
		vec wq = ws;
		double fs = solve_qp_support(Gs, gs, trg2, wq);
		if (fs <= f + 1e-12) ws = wq;
		else fs = solve_qp(Gs, gs, trg2, ws, 200000, &rs, spin, nullptr);   //singular: iterate instead
		if (fs <= f + 1e-12) {
			std::fill(w.begin(), w.end(), 0.0);
			for (int i = 0; i < ns; i++) w[support[i]] = ws[i];
			f = fs;
		}
		NboNrtCycle cy;
		cy.cycle = 2;
		cy.spin = spin;
		cy.structures_found = ns;
		cy.structures_used = static_cast<int>(count_above(w, options.nrt_weight_floor));
		cy.d_w = std::sqrt(std::max(0.0, f));
		nrt.cycles.push_back(cy);
	}
	//Active-set finish: FISTA stops on a stall or its cap, not on optimality.  Add the unweighted structures
	//whose gradient says they lower D(w), re-solve exactly on the grown support, until the Frank-Wolfe gap
	//over all nc structures certifies the optimum.
	{
		const double tol = 1e-10 * std::max(1e-6, f);
		double gap = fw_gap(mv(G, w), g, w);
		const double gap0 = gap;
		int added = 0, pass = 0;
		for (; pass < 100 && gap > tol; pass++) {
			const vec grad = axpby(2.0, mv(G, w), -2.0, g);
			const double level = dotv(grad, w);
			std::vector<std::pair<double, int>> viol;
			for (int i = 0; i < nc; i++)
				if (w[i] <= 0.0 && grad[i] < level) viol.push_back({ grad[i], i });
			if (viol.empty()) break;
			std::sort(viol.begin(), viol.end());
			ivec sup;
			for (int i = 0; i < nc; i++)
				if (w[i] > 0.0) sup.push_back(i);
			const int nadd = static_cast<int>(std::min<size_t>(10, viol.size()));
			for (int k = 0; k < nadd; k++) sup.push_back(viol[k].second);
			const int ns = static_cast<int>(sup.size());
			dMatrix2 Gs(ns, ns);
			vec gs(ns), ws(ns);
			for (int i = 0; i < ns; i++) {
				gs[i] = g[sup[i]];
				ws[i] = w[sup[i]];
				for (int j = 0; j < ns; j++) Gs(i, j) = G(sup[i], sup[j]);
			}
			vec wq = ws;
			double fs = solve_qp_support(Gs, gs, trg2, wq);
			if (fs < f) ws = wq;
			else fs = solve_qp(Gs, gs, trg2, ws, 200000, nullptr, spin, nullptr);   //singular: iterate
			if (!(fs < f)) break;
			std::fill(w.begin(), w.end(), 0.0);
			for (int i = 0; i < ns; i++) w[sup[i]] = ws[i];
			f = fs;
			added += nadd;
			gap = fw_gap(mv(G, w), g, w);
		}
		std::ostringstream os;
		os << "minimiser: FISTA " << fista_its << " iterations, Frank-Wolfe gap " << fista_gap
		   << "; active-set finish " << pass << " pass(es), " << added << " structure(s) added, gap "
		   << gap0 << " -> " << gap << (gap > tol ? " (not certified)" : "");
		nrt.notes.push_back(os.str());
		if (!constants::hide_timings) log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << os.str() << std::endl;
	}

	//-nrt_tie rank: electron pairs a structure moved out of the slots of the nearest reference (the parent, its symmetry
	//references, -nrt_ref's heavy structures), 0 = a reference
	auto moved = [&](const Topology& t) {
		int best = std::numeric_limits<int>::max() / 2;
		if (t.n != na) return best;
		for (const Topology& ref : references) {
			int r = 0;
			for (int a = 0; a < na && r < best; a++)
				for (int b = a; b < na; b++) r += std::max(0, ref.at(a, b) - t.at(a, b));
			best = std::min(best, r);
		}
		return best;
	};
	std::string tie_note;
	int orbits = 0, in_orbits = 0;
	if (options.nrt_symmetry) {
		//Orbits: structures one symmetry map takes into another, or without maps graph-isomorphic structures with
		//equal g; one weight per orbit, shared equally
		std::map<std::string, ivec> classes;
		std::vector<ivec> member;
		bool capped = false;
		for (int i = 0; i < nc; i++) {
			if (!cands[i].feasible) continue;
			if (maps.empty()) { classes[canonical_form(cands[i].topo, Z)].push_back(i); continue; }
			ivec least = cands[i].topo.key();
			for (const Topology& t : images_of(cands[i].topo, maps, L, 64, capped)) least = std::min(least, t.key());
			std::string k(least.begin(), least.end());
			classes[k].push_back(i);
		}
		for (auto& kv : classes) {
			ivec& m = kv.second;
			if (!maps.empty()) { member.push_back(m); continue; }
			std::sort(m.begin(), m.end(),
					  [&](const int a, const int b) { return cands[a].g < cands[b].g; });
			for (size_t k = 0; k < m.size(); k++) {
				if (k && cands[m[k]].g - cands[m[k - 1]].g <= 1e-3)
					member.back().push_back(m[k]);
				else
					member.push_back(ivec{ m[k] });
			}
		}
		const int no = static_cast<int>(member.size());
		for (const ivec& m : member)
			if (m.size() > 1) { orbits++; in_orbits += static_cast<int>(m.size()); }
		if (orbits) {
			dMatrix2 Gr(no, no);
			vec gr(no);
			for (int p = 0; p < no; p++) {
				double s = 0.0;
				for (const int i : member[p]) s += g[i];
				gr[p] = s / static_cast<double>(member[p].size());
				for (int q = 0; q < no; q++) {
					double t = 0.0;
					for (const int i : member[p])
						for (const int j : member[q]) t += G(i, j);
					Gr(p, q) = t / static_cast<double>(member[p].size() * member[q].size());
				}
			}
			vec u = vec(no, 1.0 / static_cast<double>(no));
			const double fu = solve_qp(Gr, gr, trg2, u, 200000, nullptr, spin, nullptr);
			const double rise = std::sqrt(std::max(0.0, fu)) - std::sqrt(std::max(0.0, f));
			//A rise means the orbits are no symmetry of this density; accepted within 1 % of D(w)
			if (rise <= 0.01 * std::sqrt(std::max(1e-12, f))) {
				double fu_tie = fu;
				if (options.nrt_tie > 0.0) {   //in orbit space: an orbit holding the parent's images ranks as the parent
					ivec rr(no, std::numeric_limits<int>::max());
					for (int p = 0; p < no; p++)
						for (const int i : member[p]) rr[p] = std::min(rr[p], moved(cands[i].topo));
					fu_tie = tie_break(Gr, gr, trg2, u, rr, options.nrt_tie, spin, tie_note);
				}
				std::fill(w.begin(), w.end(), 0.0);
				for (int p = 0; p < no; p++)
					for (const int i : member[p]) w[i] = u[p] / static_cast<double>(member[p].size());
				f = fu_tie;
				nrt.symmetry = std::to_string(orbits) + " graph-invariant orbit(s) covering " +
							   std::to_string(in_orbits) + " structure(s), " + std::to_string(no) +
							   " orbit weights solved for, D(w) rise " + std::to_string(rise);
			}
			else {
				nrt.symmetry = "graph-invariant orbit constraint rejected, it raised D(w) by " +
							   std::to_string(rise);
				orbits = 0;
			}
		}
	}
	if (nrt.symmetry.empty())
		nrt.symmetry = options.nrt_symmetry
			? (std::to_string(orbits) + " graph-invariant orbit(s) covering " +
			   std::to_string(in_orbits) + " structure(s), weights averaged inside each")
			: "symmetry screen off";
	if (options.nrt_tie > 0.0 && tie_note.empty()) {
		ivec rr(nc);
		for (int i = 0; i < nc; i++) rr[i] = moved(cands[i].topo);
		f = tie_break(G, g, trg2, w, rr, options.nrt_tie, spin, tie_note);
	}
	if (!tie_note.empty()) {
		nrt.notes.push_back(tie_note);
		log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << tie_note << std::endl;
	}
	minimize_seconds += secs(t_min1, clock());

	const auto t_other0 = clock();
	vec2 bo(na, vec(na, 0.0));        //bond orders, diagonal = lone pairs
	vec2 pol(na, vec(na, 0.0));       //weight-summed |c_A^2 - c_B^2| of the bonds on the pair
	//Topology units: electron pairs closed shell, single electrons per spin open shell
	const double unit = scale / 2.0;
	for (int i = 0; i < nc; i++) {
		if (w[i] <= 0.0) continue;
		for (int a = 0; a < na; a++)
			for (int b = a; b < na; b++)
				bo[a][b] += unit * w[i] * cands[i].topo.at(a, b);
		//k-centre units as their fitted two-centre Lewis assignments (build_orbitals)
		for (const std::array<double, 3>& e : cands[i].unit_bo) {
			const int a = static_cast<int>(e[0]), b = static_cast<int>(e[1]);
			if (a == b || bondable[a][b]) bo[std::min(a, b)][std::max(a, b)] += unit * w[i] * e[2];
		}
		for (const std::array<double, 3>& p : cands[i].polarity) {
			const int a = static_cast<int>(p[0]), b = static_cast<int>(p[1]);
			pol[std::min(a, b)][std::max(a, b)] += unit * w[i] * std::abs(p[2]);
		}
	}
	const auto pair_orbit = [&](const int a, const int b) {
		std::set<std::pair<int, int>> orbit{ { a, b } };
		std::vector<std::pair<int, int>> todo{ { a, b } };
		while (!todo.empty()) {
			const std::pair<int, int> q = todo.back();
			todo.pop_back();
			for (const ivec& p : maps) {
				const std::pair<int, int> r{ std::min(p[q.first], p[q.second]), std::max(p[q.first], p[q.second]) };
				if (orbit.insert(r).second) todo.push_back(r);
			}
		}
		return orbit;
	};
	//Polarity averaged over each pair orbit: every structure fits its own orbitals, so equivalent bonds got different
	//cov/ion splits (Cr(CO)6 cov 0.420-0.544 at equal totals, nrt_tm_reference 24 Oct)
	if (!maps.empty()) {
		const vec2 raw = pol;
		for (int a = 0; a < na; a++)
			for (int b = a + 1; b < na; b++) {
				const std::set<std::pair<int, int>> orbit = pair_orbit(a, b);
				double s = 0.0;
				for (const std::pair<int, int>& q : orbit) s += raw[q.first][q.second];
				pol[a][b] = s / static_cast<double>(orbit.size());
			}
	}

	//Bond orders the near-optimal fits allow: f(w') >= f + sum_j w'_j r_j with reduced costs r_j >= 0, so within
	//D(w')^2 <= 1.001^2 f only structures with r_j <= eps carry weight; on them min and max of t.w' by bisection on the
	//multiplier mu of f(w') + mu t.w'
	const double eps = 0.002001 * std::max(f, 0.0);
	ivec nearw;
	{
		vec Gw;
		gather_mv(G, w, Gw);
		const vec grad = axpby(2.0, Gw, -2.0, g);
		const double level = dotv(grad, w);
		for (int i = 0; i < nc; i++)
			if (w[i] > 0.0 || grad[i] - level <= eps) nearw.push_back(i);
	}
	const int nr = static_cast<int>(nearw.size());
	dMatrix2 Gn(nr, nr);
	vec gn(nr), wn(nr);
	for (int i = 0; i < nr; i++) {
		gn[i] = g[nearw[i]];
		wn[i] = w[nearw[i]];
		for (int j = 0; j < nr; j++) Gn(i, j) = G(nearw[i], nearw[j]);
	}
	std::map<std::pair<int, int>, std::pair<double, double>> ranges;
	const double L_n = qp_lipschitz(Gn);
	//one bisection per pair orbit of the symmetry maps, on the orbit's first bonded pair; independent, so in parallel
	const auto bond_range = [&](const int a, const int b) {
		vec t(nr);
		for (int i = 0; i < nr; i++) {
			t[i] = unit * cands[nearw[i]].topo.at(a, b);
			for (const std::array<double, 3>& e : cands[nearw[i]].unit_bo)
				if (std::minmax(static_cast<int>(e[0]), static_cast<int>(e[1])) == std::minmax(a, b)) t[i] += unit * e[2];
		}
		double ext[2];
		for (int s = 0; s < 2; s++) {
			vec x = wn, best = wn;
			const auto feasible = [&](const double mu) {
				solve_qp(Gn, axpby(1.0, gn, -(s ? -0.5 : 0.5) * mu, t), trg2, x, 3000, nullptr, spin, nullptr, nullptr, nullptr, nullptr, {}, L_n);
				return objective(Gn, gn, trg2, x) <= f + eps;
			};
			double lo = 0.0, hi = 1e-3;
			while (hi < 1e6 && feasible(hi)) { best = x; lo = hi; hi *= 4.0; }
			for (int it = 0; it < 30; it++) {
				const double mid = 0.5 * (lo + hi);
				if (feasible(mid)) { best = x; lo = mid; }
				else hi = mid;
			}
			ext[s] = dotv(t, best);
		}
		return std::pair<double, double>{ ext[0], ext[1] };
	};
	//one bisection per pair orbit of the symmetry maps, for its first bond
	std::vector<std::array<int, 2>> first;
	for (int a = 0; a < na; a++)
		for (int b = a + 1; b < na; b++)
			if (bo[a][b] > 0.0 && ranges.emplace(*pair_orbit(a, b).begin(), std::pair<double, double>{}).second) first.push_back({ a, b });
	std::vector<std::pair<double, double>> found(first.size());
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
	for (int i = 0; i < (int)first.size(); i++) found[i] = bond_range(first[i][0], first[i][1]);
	for (size_t i = 0; i < first.size(); i++) ranges[*pair_orbit(first[i][0], first[i][1]).begin()] = found[i];

	//Ionic share of a bond order is |i| b per structure, i = c_A^2 - c_B^2: linear in |i|, not i^2 (NBO 7 convention);
	//Ni(CO)4's donor and back-donor Ni-C orbitals have opposite i and must not cancel
	vec valency(na, 0.0), covalency(na, 0.0), electrovalency(na, 0.0);
	for (int a = 0; a < na; a++)
		for (int b = a + 1; b < na; b++) {
			const double t = bo[a][b];
			if (t <= 0.0) continue;
			const double ion = std::min(1.0, pol[a][b] / std::max(t, 1e-30));
			NboBondOrder o;
			o.atom1 = a + 1;
			o.atom2 = b + 1;
			o.spin = spin;
			o.total = t;
			o.ionic = ion * t;
			o.covalent = t - o.ionic;
			const std::pair<double, double> range = ranges.at(*pair_orbit(a, b).begin());
			o.range_lo = range.first;
			o.range_hi = range.second;
			nrt.bond_orders.push_back(o);
			valency[a] += t;            valency[b] += t;
			covalency[a] += o.covalent; covalency[b] += o.covalent;
			electrovalency[a] += o.ionic; electrovalency[b] += o.ionic;
		}
	for (int a = 0; a < na; a++) {
		NboBondOrder o;
		o.atom1 = o.atom2 = a + 1;
		o.diagonal = true;
		o.spin = spin;
		o.total = bo[a][a];
		nrt.bond_orders.push_back(o);
		NboValency v;
		v.atom = a + 1;
		v.element = constants::atnr2letter(Z[a]);
		v.spin = spin;
		v.valency = valency[a];
		v.covalency = covalency[a];
		v.electrovalency = electrovalency[a];
		//octet count: both electrons of a shared bond counted for each partner, cores excluded
		v.electron_count = 2.0 * (bo[a][a] + valency[a]);
		nrt.valencies.push_back(v);
	}

	ivec order;
	for (int i = 0; i < nc; i++)
		if (w[i] > options.nrt_weight_floor) order.push_back(i);
	std::stable_sort(order.begin(), order.end(), [&](const int a, const int b) {
		return w[a] > w[b];
	});
	//reported parent = the leading structure, as NBO 7 does (ozone's zwitterion, nitromethane's classic form); of a
	//degenerate lead the one nearest the hybrid. The nearest-hybrid structure anchors the walk only: reported, it picks
	//the "middle" of a degenerate set (ozone's 1,3 long bond). The search's parent stays in the notes
	const int head = order.empty() ? 0 : central(w[order[0]] - 5.0e-4);
	const Topology& shown = cands[head].topo;
	if (head != 0) {
		nrt.parent_topo.back().matrix = shown.matrix();
		nrt.parent_topo.back().multi = shown.mc;
		nrt.notes.push_back("parent = the leading structure (" + std::to_string(100.0 * w[head]) + " %), " +
							 change_string(shown, parent, Z) + " of the search parent (" + std::to_string(100.0 * w[0]) + " %)" +
							 (switches ? ", walk anchor switched " + std::to_string(switches) + " time(s)" : std::string()));
		log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << nrt.notes.back() << std::endl;
	}
	for (size_t r = 0; r < order.size(); r++) {
		const int i = order[r];
		NboResonanceWeight x;
		x.structure = static_cast<int>(r) + 1;
		x.idxres = i + 1;
		x.spin = spin;
		x.weight_percent = 100.0 * w[i];
		x.weight_fraction = w[i];
		x.changes = change_string(cands[i].topo, shown, Z);
		nrt.weights.push_back(x);
		NboNrtCandidate c;
		c.structure = x.structure;
		c.idxres = x.idxres;
		c.rho_nl = cands[i].rho_nl;
		c.spin = spin;
		c.topo = cands[i].topo.matrix();
		c.multi = cands[i].topo.mc;
		nrt.candidates.push_back(c);
	}
	//every structure tied for the leading weight
	for (size_t r = 0; r < order.size(); r++) {
		if (w[order[r]] < w[order[0]] - 5.0e-4) break;
		NboTopo t;
		t.spin = spin;
		t.matrix = cands[order[r]].topo.matrix();
		t.multi = cands[order[r]].topo.mc;
		nrt.leading_topo.push_back(t);
	}

	nrt.present = true;
	nrt.structures_used += static_cast<int>(order.size());
	nrt.structures_found += nc;
	const double d_w = std::sqrt(std::max(0.0, f)), d_0 = std::sqrt(std::max(0.0, f0));
	nrt.d_w = std::sqrt(nrt.d_w * nrt.d_w + d_w * d_w);
	nrt.d_0 = std::sqrt(nrt.d_0 * nrt.d_0 + d_0 * d_0);
	nrt.spin_d.push_back({ spin, nbo_units(d_0), nbo_units(d_w), 100.0 * w[head] });
	nrt.deloc_threshold_kcal = options.nrt_e2_kcal;
	nrt.max_search_cycles = static_cast<int>(nrt.cycles.size());
	nrt.initial_topo = nc;
	nrt.search_seconds += search_seconds;
	nrt.gram_seconds += gram_seconds;
	nrt.minimize_seconds += minimize_seconds;
	nrt.other_seconds += secs(t_other0, clock()) + secs(t_start, t_search0);
	if (options.debug)
		log << "NRT" << (spin.empty() ? "" : " " + spin) << ": " << nc << " candidates, "
			<< order.size() << " retained, D(0) = " << d_0 << ", D(w) = " << d_w
			<< " (search " << search_seconds << " s, gram " << gram_seconds << " s [orbitals "
			<< orbital_seconds << " s, pairs " << pair_seconds << " s, "
			<< (projector ? "projector" : "pair loop") << "], minimise "
			<< minimize_seconds << " s)\n";
}
