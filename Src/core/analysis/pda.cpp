#include "pch.h"
#include "pda.h"
#include "ci_rdm2.h"
#include "convenience.h"
#include "constants.h"
#include "options.h"
#include "citations.h"
#include <bit>
#include <numeric>
#include <random>
#include <nlohmann/json.hpp>

namespace
{
	constexpr int WALKERS = 64;          //fixed, so the result does not depend on the threads
	constexpr int WARM_UP = 400, BETWEEN = 20; //sweeps over all electrons
	constexpr double MAX_STEP = 0.1;     //bohr per electron and iteration: a maximisation stays in its basin
	constexpr double AT_NUCLEUS = 0.15;  //bohr
	constexpr double SAME = 0.05, SAME_PHI = 0.01; //one maximum reached twice
	constexpr double ROUNDING = 1e-3; //of a maximum, in bond lengths

	double dist(const double* a, const double* b)
	{
		return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
	}

	//Determinant of the n x n M (row major, destroyed) and its adjugate det * M^-1, which the gradient of Psi needs and
	//which stays finite where the determinant vanishes: a determinant of a CI often does so just at a maximum of Psi
	double adjugate(vec& M, double* adj, const int n)
	{
		thread_local vec G, V;
		const size_t n2 = size_t(n) * n;
		G.assign(M.begin(), M.begin() + n2);
		std::fill(adj, adj + n2, 0.0);
		for (int i = 0; i < n; i++) adj[size_t(i) * n + i] = 1.0;
		double det = 1.0, lo = 1e300, hi = 0.0;
		for (int c = 0; c < n && lo > 0.0; c++)
		{
			int p = c;
			for (int i = c + 1; i < n; i++)
				if (std::abs(M[size_t(i) * n + c]) > std::abs(M[size_t(p) * n + c])) p = i;
			if (p != c)
			{
				std::swap_ranges(&M[size_t(p) * n], &M[size_t(p) * n] + n, &M[size_t(c) * n]);
				std::swap_ranges(adj + size_t(p) * n, adj + size_t(p + 1) * n, adj + size_t(c) * n);
				det = -det;
			}
			const double piv = M[size_t(c) * n + c];
			lo = std::min(lo, std::abs(piv));
			hi = std::max(hi, std::abs(piv));
			if (piv == 0.0) break;
			det *= piv;
			const double f = 1.0 / piv;
			for (int j = 0; j < n; j++) { M[size_t(c) * n + j] *= f; adj[size_t(c) * n + j] *= f; }
			for (int i = 0; i < n; i++)
			{
				const double g = M[size_t(i) * n + c];
				if (i == c || g == 0.0) continue;
				for (int j = 0; j < n; j++) { M[size_t(i) * n + j] -= g * M[size_t(c) * n + j]; adj[size_t(i) * n + j] -= g * adj[size_t(c) * n + j]; }
			}
		}
		if (lo > 1e-5 * hi)
		{
			for (size_t i = 0; i < n2; i++) adj[i] *= det;
			return det;
		}
		//near singular: G^T = U s V^T by one-sided Jacobi, V a product of rotations, adj(G) = det(U) U diag(prod_{j != i} s_j) V^T
		V.assign(n2, 0.0);
		for (int i = 0; i < n; i++) V[size_t(i) * n + i] = 1.0;
		auto dot = [&](const double* a, const double* b) { return std::inner_product(a, a + n, b, 0.0); };
		for (int sweep = 0; sweep < 40; sweep++)
		{
			bool turned = false;
			for (int i = 0; i < n; i++)
				for (int j = i + 1; j < n; j++)
				{
					double *a = &G[size_t(i) * n], *b = &G[size_t(j) * n], *va = &V[size_t(i) * n], *vb = &V[size_t(j) * n];
					const double aa = dot(a, a), bb = dot(b, b), ab = dot(a, b);
					if (std::abs(ab) <= 1e-15 * std::sqrt(aa * bb) || ab == 0.0) continue;
					turned = true;
					const double z = (bb - aa) / (2.0 * ab), t = (z < 0.0 ? -1.0 : 1.0) / (std::abs(z) + std::sqrt(1.0 + z * z));
					const double c = 1.0 / std::sqrt(1.0 + t * t), s = c * t;
					for (int k = 0; k < n; k++)
					{
						const double x = a[k], y = va[k];
						a[k] = c * x - s * b[k];
						b[k] = s * x + c * b[k];
						va[k] = c * y - s * vb[k];
						vb[k] = s * y + c * vb[k];
					}
				}
			if (!turned) break;
		}
		vec s(n);
		int least = 0;
		for (int i = 0; i < n; i++)
		{
			s[i] = std::sqrt(dot(&G[size_t(i) * n], &G[size_t(i) * n]));
			if (s[i] < s[least]) least = i;
		}
		const double top = *std::max_element(s.begin(), s.end());
		std::fill(adj, adj + n2, 0.0);
		for (int i = 0; i < n; i++)
			if (i != least && s[i] <= 1e-14 * top) return 0.0;
		for (int i = 0; i < n; i++)
			if (i != least) for (int k = 0; k < n; k++) G[size_t(i) * n + k] /= s[i];
		//the direction of the smallest one is what the others leave over, not its own rounding
		double* u = &G[size_t(least) * n];
		vec best(n, 0.0), trial(n);
		double norm = 0.0;
		for (int x = 0; x < n; x++)
		{
			std::fill(trial.begin(), trial.end(), 0.0);
			trial[x] = 1.0;
			for (int rep = 0; rep < 2; rep++)
				for (int i = 0; i < n; i++)
				{
					if (i == least) continue;
					const double o = dot(trial.data(), &G[size_t(i) * n]);
					for (int k = 0; k < n; k++) trial[k] -= o * G[size_t(i) * n + k];
				}
			if (const double l = std::sqrt(dot(trial.data(), trial.data())); l > norm) { norm = l; best = trial; }
		}
		s[least] = 0.0;
		for (int k = 0; k < n; k++) { const double b = best[k] / norm; s[least] += b * u[k]; best[k] = b; }
		std::copy(best.begin(), best.end(), u);
		//det(U)
		M.assign(G.begin(), G.end());
		double sign = 1.0;
		for (int c = 0; c < n; c++)
		{
			int p = c;
			for (int i = c + 1; i < n; i++)
				if (std::abs(M[size_t(i) * n + c]) > std::abs(M[size_t(p) * n + c])) p = i;
			if (p != c) { std::swap_ranges(&M[size_t(p) * n], &M[size_t(p) * n] + n, &M[size_t(c) * n]); sign = -sign; }
			if (M[size_t(c) * n + c] < 0.0) sign = -sign;
			for (int i = c + 1; i < n; i++)
			{
				const double g = M[size_t(i) * n + c] / M[size_t(c) * n + c];
				for (int j = c; j < n; j++) M[size_t(i) * n + j] -= g * M[size_t(c) * n + j];
			}
		}
		for (int i = 0; i < n; i++)
		{
			double f = sign;
			for (int j = 0; j < n; j++) if (j != i) f *= s[j];
			for (int a = 0; a < n; a++)
				for (int b = 0; b < n; b++) adj[size_t(a) * n + b] += f * G[size_t(i) * n + a] * V[size_t(i) * n + b];
		}
		det = sign;
		for (const double x : s) det *= x;
		return det;
	}

	int nearest_nucleus(const WFN& w, const double* r, double& d)
	{
		int best = 0;
		d = 1e300;
		for (int a = 0; a < w.get_ncen(); a++)
		{
			const double R[3] = { w.get_atom_coordinate(a, 0), w.get_atom_coordinate(a, 1), w.get_atom_coordinate(a, 2) };
			if (const double x = dist(r, R); x < d) { d = x; best = a; }
		}
		return best;
	}

	ivec2 bonds_of(const WFN& w)
	{
		ivec2 out;
		for (int a = 0; a < w.get_ncen(); a++)
			for (int b = a + 1; b < w.get_ncen(); b++)
			{
				const double A[3] = { w.get_atom_coordinate(a, 0), w.get_atom_coordinate(a, 1), w.get_atom_coordinate(a, 2) };
				const double B[3] = { w.get_atom_coordinate(b, 0), w.get_atom_coordinate(b, 1), w.get_atom_coordinate(b, 2) };
				const double r = constants::covalent_radii[w.get_atom_charge(a)] + constants::covalent_radii[w.get_atom_charge(b)];
				//H2 is longer than twice the hydrogen radius of the table
				if (dist(A, B) <= constants::ang2bohr(std::max(1.25 * r, 0.9))) out.push_back({ a, b });
			}
		return out;
	}

	//Electrons of the noble-gas core, with a filled d or f shell once the next shell has started
	int core_electrons(const int Z)
	{
		const int from[] = { 3, 11, 19, 31, 37, 49, 55, 72, 81 }, core[] = { 2, 10, 18, 28, 36, 46, 54, 68, 78 };
		int n = 0;
		for (int i = 0; i < 9; i++)
			if (Z >= from[i]) n = core[i];
		return n;
	}

	std::string label(const WFN& w, const int a)
	{
		std::string l = w.get_atom_label(a);
		if (l.find_first_of("0123456789") == std::string::npos) l += std::to_string(a + 1);
		return l;
	}

	//One walker: single-electron moves whose width is drawn log-uniformly, small ones for the cores, large ones for the valence
	struct walker
	{
		const pda::psi& p;
		pda::psi::work w;
		vec R, row;
		std::mt19937_64 rng;
		std::normal_distribution<double> gauss;
		std::uniform_real_distribution<double> uni{ 0.0, 1.0 };
		size_t tried = 0, taken = 0;

		walker(const WFN& wf, const pda::psi& p_, const unsigned seed) : p(p_), R(size_t(3) * p_.n()), row(p_.n_orb), rng(seed)
		{
			ivec at;
			for (int a = 0; a < wf.get_ncen(); a++)
				for (int k = 0; k < wf.get_atom_charge(a) - wf.get_atom_ECP_electrons(a); k++) at.push_back(a);
			for (int a = 0; (int)at.size() < p.n(); a = (a + 1) % wf.get_ncen()) at.push_back(a);
			//every second electron of an atom to each spin
			ivec order;
			for (int s = 0; s < 2; s++)
				for (size_t i = s; i < at.size(); i += 2) order.push_back(at[i]);
			do
			{
				for (int e = 0; e < p.n(); e++)
					for (int x = 0; x < 3; x++) R[size_t(3) * e + x] = wf.get_atom_coordinate(order[e], x) + 0.7 * gauss(rng);
				p.minus_ln_p(R.data(), w, nullptr);
			} while (w.value == 0.0);
		}
		void sweep()
		{
			for (int k = 0; k < p.n(); k++)
			{
				const int e = std::min(p.n() - 1, static_cast<int>(uni(rng) * p.n()));
				const double width = 0.02 * std::pow(100.0, uni(rng));
				d3 r;
				for (int x = 0; x < 3; x++) r[x] = R[size_t(3) * e + x] + width * gauss(rng);
				p.orbitals(r.data(), row.data(), nullptr);
				//Psi is linear in the orbital row of one electron
				const double v = std::inner_product(row.begin(), row.end(), w.W.begin() + size_t(e) * p.n_orb, 0.0);
				const double q = v / w.value;
				tried++;
				if (v == 0.0 || !(q * q >= uni(rng))) continue;
				taken++;
				std::copy(r.begin(), r.end(), R.begin() + size_t(3) * e);
				std::copy(row.begin(), row.end(), w.phi.begin() + size_t(e) * p.n_orb);
				p.build(w, e < p.n_el[0] ? 0 : 1);
			}
		}
	};

	double largest(const vec& g)
	{
		double m = 0.0;
		for (size_t e = 0; e < g.size(); e += 3) m = std::max(m, std::hypot(g[e], g[e + 1], g[e + 2]));
		return m;
	}

	//Downhill in -ln p to the maximum of the basin R lies in: steepest descent first, L-BFGS once the electrons have found
	//their places; no electron moves more than MAX_STEP per iteration. False when it does not settle
	bool maximise(const pda::psi& p, pda::psi::work& w, vec& R, double& f)
	{
		constexpr int M = 12, DESCENT = 40, MAX_ITER = 2000;
		const size_t n = R.size();
		vec g(n), g1(n), d(n), R1(n), S[M], Y[M];
		double rho[M], t = 0.05, before = 1e300;
		int have = 0, next = 0;
		f = p.minus_ln_p(R.data(), w, g.data());
		for (int it = 0; it < MAX_ITER; it++)
		{
			if (largest(g) < 1e-5) return true;
			//along a nearly free rotation of the shells the forces never quite vanish, but the maximum is decided
			if (it % 50 == 0)
			{
				if (it > DESCENT && before - f < 1e-6) return true;
				before = f;
			}
			for (size_t i = 0; i < n; i++) d[i] = -g[i];
			const bool newton = it >= DESCENT && have > 0;
			if (newton)
			{
				double a[M];
				for (int k = 0; k < have; k++)
				{
					const int j = (next - 1 - k + 2 * M) % M;
					a[j] = rho[j] * std::inner_product(S[j].begin(), S[j].end(), d.begin(), 0.0);
					for (size_t i = 0; i < n; i++) d[i] -= a[j] * Y[j][i];
				}
				const int l = (next - 1 + M) % M;
				const double h = 1.0 / (rho[l] * std::inner_product(Y[l].begin(), Y[l].end(), Y[l].begin(), 0.0));
				for (double& x : d) x *= h;
				for (int k = have - 1; k >= 0; k--)
				{
					const int j = (next - 1 - k + 2 * M) % M;
					const double b = rho[j] * std::inner_product(Y[j].begin(), Y[j].end(), d.begin(), 0.0);
					for (size_t i = 0; i < n; i++) d[i] += (a[j] - b) * S[j][i];
				}
			}
			double slope = std::inner_product(g.begin(), g.end(), d.begin(), 0.0);
			if (slope >= 0.0)
			{
				have = 0;
				for (size_t i = 0; i < n; i++) d[i] = -g[i];
				slope = std::inner_product(g.begin(), g.end(), d.begin(), 0.0);
			}
			double step = std::min(newton && have > 0 ? 1.0 : t, MAX_STEP / largest(d));
			double f1 = 0.0;
			bool ok = false;
			for (int k = 0; k < 40 && !ok; k++)
			{
				for (size_t i = 0; i < n; i++) R1[i] = R[i] + step * d[i];
				f1 = p.minus_ln_p(R1.data(), w, g1.data());
				ok = f1 <= f + 1e-4 * step * slope;
				if (!ok) step *= 0.4;
			}
			//no lower point along -g within rounding: this is the minimum if the forces are small
			if (!ok)
			{
				if (have == 0) return largest(g) < 1e-3;
				have = 0;
				continue;
			}
			if (!newton) t = std::min(1.0, 1.6 * step);
			vec s(n), y(n);
			for (size_t i = 0; i < n; i++) { s[i] = R1[i] - R[i]; y[i] = g1[i] - g[i]; }
			const double sy = std::inner_product(s.begin(), s.end(), y.begin(), 0.0);
			if (sy > 1e-14)
			{
				rho[next] = 1.0 / sy;
				S[next] = std::move(s);
				Y[next] = std::move(y);
				next = (next + 1) % M;
				have = std::min(have + 1, M);
			}
			R.swap(R1);
			g.swap(g1);
			f = f1;
		}
		return false;
	}

	//Whether every electron of A has one of B within d: cheap, and false for most pairs match() would reject
	bool may_match(const double* A, const double* B, const int n, const double d)
	{
		for (int i = 0; i < n; i++)
		{
			bool any = false;
			for (int j = 0; j < n && !any; j++) any = dist(A + 3 * i, B + 3 * j) <= d;
			if (!any) return false;
		}
		return true;
	}

	bool linear(const WFN& w)
	{
		if (w.get_ncen() == 1) return true;
		d3 u, v;
		for (int x = 0; x < 3; x++) u[x] = w.get_atom_coordinate(1, x) - w.get_atom_coordinate(0, x);
		for (int a = 2; a < w.get_ncen(); a++)
		{
			for (int x = 0; x < 3; x++) v[x] = w.get_atom_coordinate(a, x) - w.get_atom_coordinate(0, x);
			const double c[3] = { u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0] };
			if (std::hypot(c[0], c[1], c[2]) > 1e-3 * std::hypot(u[0], u[1], u[2])) return false;
		}
		return true;
	}

	bool same_maximum(const vec& A, const vec& B, const int na, const int nb)
	{
		ivec q;
		auto one = [&](const double* b0, const double* b1) {
			return may_match(A.data(), b0, na, SAME) && may_match(A.data() + 3 * na, b1, nb, SAME)
				&& pda::match(A.data(), b0, na, q) <= SAME && pda::match(A.data() + 3 * na, b1, nb, q) <= SAME;
		};
		//all spins turned over is the same arrangement
		return one(B.data(), B.data() + 3 * na) || (na == nb && one(B.data() + 3 * na, B.data()));
	}
}

namespace pda
{
	psi::psi(const WFN& w, const CiDets& ci)
	{
		ivec mos;
		std::vector<std::pair<std::string, double>> dets = ci.dets;
		const int n_internal = ci.first;
		if (dets.empty())
		{
			ivec occ[2];
			for (int m = 0; m < w.get_nmo(); m++)
			{
				const double o = w.get_MO_occ(m);
				const int k = static_cast<int>(std::lround(o));
				if (k == 0 && std::abs(o) < 1e-3) continue;
				err_checkf(std::abs(o - k) < 1e-3 && k >= 1 && k <= 2 && !(w.get_MO_op(m) == 1 && k == 2),
					"-pda: orbital " + std::to_string(m + 1) + " holds " + std::to_string(o) + " electrons, so this is no single determinant", std::cout);
				const int o_nr = static_cast<int>(mos.size());
				mos.push_back(m);
				if (k == 2 || w.get_MO_op(m) == 0) occ[0].push_back(o_nr);
				if (k == 2 || w.get_MO_op(m) == 1) occ[1].push_back(o_nr);
			}
			for (int s = 0; s < 2; s++) { n_el[s] = static_cast<int>(occ[s].size()); strings[s] = { occ[s] }; }
			det_s = { { 0, 0 } };
			det_c = { 1.0 };
		}
		else
		{
			//the tail of a large CI moves no maximum and costs one determinant each
			std::stable_sort(dets.begin(), dets.end(), [](const auto& a, const auto& b) { return std::abs(a.second) > std::abs(b.second); });
			double norm = 0.0;
			size_t keep = 0;
			while (keep < dets.size() && norm < 1.0 - 1e-5) { norm += dets[keep].second * dets[keep].second; keep++; }
			dets.resize(keep);
			mos.resize(n_internal + dets.front().first.size());
			std::iota(mos.begin(), mos.end(), 0);
			std::map<ivec, int> known[2];
			for (const auto& [str, c] : dets)
			{
				ivec occ[2];
				for (int s = 0; s < 2; s++) { occ[s].resize(n_internal); std::iota(occ[s].begin(), occ[s].end(), 0); }
				//ORCA orders spin orbitals 1a 1b 2a 2b ...: to alpha-first each alpha passes the betas below it
				int swaps = 0;
				for (int t = 0; t < (int)str.size(); t++)
				{
					if (str[t] == '2' || str[t] == 'u') { swaps += static_cast<int>(occ[1].size()) - n_internal; occ[0].push_back(n_internal + t); }
					if (str[t] == '2' || str[t] == 'd') occ[1].push_back(n_internal + t);
				}
				std::array<int, 2> id;
				for (int s = 0; s < 2; s++)
				{
					const auto [it, fresh] = known[s].try_emplace(occ[s], static_cast<int>(strings[s].size()));
					if (fresh) strings[s].push_back(occ[s]);
					id[s] = it->second;
					n_el[s] = static_cast<int>(occ[s].size());
				}
				det_s.push_back(id);
				det_c.push_back(swaps & 1 ? -c : c);
			}
			for (int s = 0; s < 2; s++)
				for (const ivec& o : strings[s]) err_checkf((int)o.size() == n_el[s], "-pda: determinants with different numbers of electrons", std::cout);
		}
		//the determinants are plain products, which leave the range of a double beyond that
		err_checkf(n() > 0 && n() <= 200, "-pda: " + std::to_string(n()) + " electrons, it takes 1 to 200", std::cout);
		n_orb = static_cast<int>(mos.size());
		xyz.resize(size_t(3) * w.get_ncen());
		for (int a = 0; a < w.get_ncen(); a++)
			for (int x = 0; x < 3; x++) xyz[size_t(3) * a + x] = w.get_atom_coordinate(a, x);
		//primitives of one centre and exponent share the exponential
		ivec order(w.get_nex());
		std::iota(order.begin(), order.end(), 0);
		std::stable_sort(order.begin(), order.end(), [&](const int a, const int b) {
			return w.get_center(a) != w.get_center(b) ? w.get_center(a) < w.get_center(b) : w.get_exponent(a) > w.get_exponent(b); });
		for (int k = 0; k < w.get_nex(); k++)
		{
			const int j = order[k];
			if (shells.empty() || shells.back().center != w.get_center(j) - 1 || shells.back().exponent != w.get_exponent(j))
				shells.push_back({ w.get_center(j) - 1, w.get_exponent(j), k, k });
			shells.back().last = k + 1;
			std::array<int, 3> l;
			constants::type2vector(w.get_type(j), l.data());
			err_checkf(l[0] >= 0, "-pda: unknown primitive type " + std::to_string(w.get_type(j)), std::cout);
			lmn.push_back(l);
			const size_t row = coef.size();
			for (const int m : mos) coef.push_back(w.get_MO_coef(m, j));
			if (ci.U.empty()) continue;
			//the WFN holds the natural orbitals sum_t phi_t U(t,k), the determinants the phi_t
			const int na = n_orb - n_internal;
			const vec nat(coef.begin() + row + n_internal, coef.end());
			for (int o = 0; o < na; o++) coef[row + n_internal + o] = std::inner_product(nat.begin(), nat.end(), ci.U.begin() + size_t(o) * na, 0.0);
		}
	}

	void psi::orbitals(const double* r, double* phi, double* dphi) const
	{
		std::fill(phi, phi + n_orb, 0.0);
		if (dphi) std::fill(dphi, dphi + size_t(3) * n_orb, 0.0);
		double pw[3][12];
		int center = -1;
		double r2 = 0.0;
		for (const shell& s : shells)
		{
			if (s.center != center)
			{
				center = s.center;
				r2 = 0.0;
				for (int x = 0; x < 3; x++)
				{
					const double d = r[x] - xyz[size_t(3) * center + x];
					r2 += d * d;
					pw[x][0] = 1.0;
					for (int k = 1; k < 12; k++) pw[x][k] = pw[x][k - 1] * d;
				}
			}
			if (s.exponent * r2 > 46.0) continue;
			const double ex = std::exp(-s.exponent * r2), a2 = 2.0 * s.exponent;
			for (int j = s.first; j < s.last; j++)
			{
				const auto& l = lmn[j];
				const double px = pw[0][l[0]], py = pw[1][l[1]], pz = pw[2][l[2]];
				const double v = ex * px * py * pz;
				const double* c = &coef[size_t(j) * n_orb];
				if (!dphi)
				{
					for (int m = 0; m < n_orb; m++) phi[m] += v * c[m];
					continue;
				}
				const double gx = ex * py * pz * ((l[0] ? l[0] * pw[0][l[0] - 1] : 0.0) - a2 * pw[0][l[0] + 1]);
				const double gy = ex * px * pz * ((l[1] ? l[1] * pw[1][l[1] - 1] : 0.0) - a2 * pw[1][l[1] + 1]);
				const double gz = ex * px * py * ((l[2] ? l[2] * pw[2][l[2] - 1] : 0.0) - a2 * pw[2][l[2] + 1]);
				for (int m = 0; m < n_orb; m++)
				{
					phi[m] += v * c[m];
					dphi[3 * m] += gx * c[m];
					dphi[3 * m + 1] += gy * c[m];
					dphi[3 * m + 2] += gz * c[m];
				}
			}
		}
	}

	//shortcut: every spin string is inverted on its own, n^3 each; a CAS beyond about (10,10) wants the excited
	//strings as small minors of one reference
	void psi::build(work& w, const int spin) const
	{
		thread_local vec M;
		for (int s = 0; s < 2; s++)
		{
			if (spin >= 0 && s != spin) continue;
			const size_t ne = n_el[s], n2 = ne * ne;
			const double* phi = w.phi.data() + (s ? size_t(n_el[0]) * n_orb : 0);
			w.D[s].resize(strings[s].size());
			w.adj[s].resize(strings[s].size() * n2);
			M.resize(std::max<size_t>(M.size(), n2));
			for (size_t k = 0; k < strings[s].size(); k++)
			{
				for (size_t e = 0; e < ne; e++)
					for (size_t j = 0; j < ne; j++) M[e * ne + j] = phi[e * n_orb + strings[s][k][j]];
				w.D[s][k] = adjugate(M, w.adj[s].data() + k * n2, static_cast<int>(ne));
			}
		}
		w.value = 0.0;
		for (size_t i = 0; i < det_c.size(); i++) w.value += det_c[i] * w.D[0][det_s[i][0]] * w.D[1][det_s[i][1]];
		w.W.assign(size_t(n()) * n_orb, 0.0);
		for (int s = 0; s < 2; s++)
		{
			const size_t ne = n_el[s], n2 = ne * ne;
			w.A.assign(strings[s].size(), 0.0);
			for (size_t i = 0; i < det_c.size(); i++) w.A[det_s[i][s]] += det_c[i] * w.D[1 - s][det_s[i][1 - s]];
			double* W = w.W.data() + (s ? size_t(n_el[0]) * n_orb : 0);
			for (size_t k = 0; k < strings[s].size(); k++)
			{
				const double f = w.A[k];
				const double* adj = w.adj[s].data() + k * n2;
				for (size_t e = 0; e < ne; e++)
					for (size_t j = 0; j < ne; j++) W[e * n_orb + strings[s][k][j]] += f * adj[j * ne + e];
			}
		}
	}

	double psi::minus_ln_p(const double* R, work& w, double* grad) const
	{
		w.phi.resize(size_t(n()) * n_orb);
		if (grad) w.dphi.resize(size_t(3) * n() * n_orb);
		for (int e = 0; e < n(); e++) orbitals(R + 3 * e, &w.phi[size_t(e) * n_orb], grad ? &w.dphi[size_t(3) * e * n_orb] : nullptr);
		build(w);
		if (w.value == 0.0) return 1e300;
		if (grad)
			for (int e = 0; e < n(); e++)
				for (int x = 0; x < 3; x++)
				{
					double g = 0.0;
					for (int m = 0; m < n_orb; m++) g += w.W[size_t(e) * n_orb + m] * w.dphi[size_t(3) * (size_t(e) * n_orb + m) + x];
					grad[3 * e + x] = -2.0 * g / w.value;
				}
		return -2.0 * std::log(std::abs(w.value));
	}

	double match(const double* A, const double* B, const int n, ivec& perm)
	{
		//Hungarian algorithm on the distances; index 0 is the usual dummy row and column
		vec u(n + 1, 0.0), v(n + 1, 0.0), low;
		ivec row(n + 1, 0), way(n + 1, 0);
		for (int i = 1; i <= n; i++)
		{
			row[0] = i;
			int j0 = 0;
			low.assign(n + 1, 1e300);
			std::vector<char> used(n + 1, 0);
			do
			{
				used[j0] = 1;
				const int i0 = row[j0];
				double delta = 1e300;
				int j1 = 0;
				for (int j = 1; j <= n; j++)
				{
					if (used[j]) continue;
					const double c = dist(A + 3 * (i0 - 1), B + 3 * (j - 1)) - u[i0] - v[j];
					if (c < low[j]) { low[j] = c; way[j] = j0; }
					if (low[j] < delta) { delta = low[j]; j1 = j; }
				}
				for (int j = 0; j <= n; j++)
					if (used[j]) { u[row[j]] += delta; v[j] -= delta; }
					else low[j] -= delta;
				j0 = j1;
			} while (row[j0] != 0);
			do { const int j1 = way[j0]; row[j0] = row[j1]; j0 = j1; } while (j0);
		}
		perm.assign(n, 0);
		double worst = 0.0;
		for (int j = 1; j <= n; j++)
		{
			perm[row[j] - 1] = j - 1;
			worst = std::max(worst, dist(A + 3 * (row[j] - 1), B + 3 * (j - 1)));
		}
		return worst;
	}

	std::vector<site> sites(const WFN& w, const ivec2& bonds, const double* R, const int n)
	{
		std::vector<site> out(n);
		std::vector<std::vector<std::pair<double, int>>> of(w.get_ncen());
		for (int e = 0; e < n; e++)
		{
			double d;
			out[e].atom = nearest_nucleus(w, R + 3 * e, d);
			of[out[e].atom].emplace_back(d, e);
		}
		auto at = [&](const int a) { return d3{ w.get_atom_coordinate(a, 0), w.get_atom_coordinate(a, 1), w.get_atom_coordinate(a, 2) }; };
		for (int a = 0; a < w.get_ncen(); a++)
		{
			std::sort(of[a].begin(), of[a].end());
			const int core = core_electrons(w.get_atom_charge(a)) - w.get_atom_ECP_electrons(a);
			for (int i = 0; i < (int)of[a].size(); i++)
			{
				const int e = of[a][i].second;
				if (i < core) { out[e].kind = site::core; continue; }
				//hydrogen has no lone pair; any other electron is in the bond with the shortest detour, if it lies between
				//the planes through both nuclei: bent bonds do, a lone pair looks away
				//as close to a second bond as to the best one (the unpaired electron of planar CH3) it is in neither
				double best = 1e300, second = 1e300;
				for (int b = 0; b < (int)bonds.size(); b++)
				{
					const d3 A = at(bonds[b][0]), B = at(bonds[b][1]);
					const double l = dist(A.data(), B.data());
					if (w.get_atom_charge(a) <= 2)
					{
						if ((bonds[b][0] == a || bonds[b][1] == a) && l < best) { best = l; out[e] = { site::shared, a, b }; }
						continue;
					}
					const double ra = dist(R + 3 * e, A.data()), rb = dist(R + 3 * e, B.data());
					const double along = (ra * ra - rb * rb + l * l) / (2.0 * l * l), detour = (ra + rb) / l;
					if (along <= ROUNDING || along >= 1.0 - ROUNDING || detour >= 1.5) continue;
					second = std::min(second, std::max(best, detour));
					if (detour < best) { best = detour; out[e] = { site::shared, bonds[b][ra <= rb ? 0 : 1], b }; }
				}
				if (second < 1e300 && second - best < ROUNDING) out[e] = { site::lone, a };
			}
		}
		return out;
	}

	std::string describe(const WFN& w, const ivec2& bonds, const std::vector<site>& s)
	{
		std::vector<std::array<int, 2>> split(bonds.size(), { 0, 0 });
		std::map<int, int> lone;
		for (const site& x : s)
			if (x.kind == site::shared) split[x.bond][x.atom == bonds[x.bond][0] ? 0 : 1]++;
			else if (x.kind == site::lone) lone[x.atom]++;
		std::string out;
		auto add = [&](const std::string& t) { out += (out.empty() ? "" : ", ") + t; };
		for (size_t b = 0; b < bonds.size(); b++)
			if (split[b][0] + split[b][1] > 0) add(label(w, bonds[b][0]) + "-" + label(w, bonds[b][1]) + " " + std::to_string(split[b][0]) + ":" + std::to_string(split[b][1]));
		for (const auto& [a, k] : lone) add(label(w, a) + " " + std::to_string(k));
		return out;
	}

	result analyse(const WFN& w, const psi& p, const settings& s)
	{
		const int n = p.n(), na = p.n_el[0], nb = p.n_el[1];
		const int each = std::max(1, (s.samples + WALKERS - 1) / WALKERS), N = each * WALKERS;
		struct maximum { vec R; double phi = 0.0; int walker = 0; bool ok = false; };
		std::vector<maximum> all(N);
		result out;
		out.samples = N;
		double acc = 0.0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : acc)
		for (int i = 0; i < WALKERS; i++)
		{
			walker k(w, p, s.seed * 1000003u + i);
			for (int j = 0; j < WARM_UP; j++) k.sweep();
			psi::work scratch;
			for (int j = 0; j < each; j++)
			{
				for (int q = 0; q < BETWEEN; q++) k.sweep();
				maximum& m = all[size_t(i) * each + j];
				m.R = k.R;
				m.walker = i;
				m.ok = maximise(p, scratch, m.R, m.phi);
			}
			acc += double(k.taken) / k.tried;
		}
		out.acceptance = acc / WALKERS;
		std::erase_if(all, [](const maximum& m) { return !m.ok; });
		out.lost = N - static_cast<int>(all.size());
		std::stable_sort(all.begin(), all.end(), [](const maximum& a, const maximum& b) { return a.phi < b.phi; });
		out.bonded = bonds_of(w);
		//equal maxima once, with the walkers that reached them
		struct distinct { vec R; double phi; vec per_walker; double count; };
		std::vector<distinct> dis;
		for (const maximum& m : all)
		{
			int hit = -1;
			for (int k = static_cast<int>(dis.size()) - 1; k >= 0 && m.phi - dis[k].phi < SAME_PHI && hit < 0; k--)
				if (same_maximum(m.R, dis[k].R, na, nb)) hit = k;
			if (hit < 0) { hit = static_cast<int>(dis.size()); dis.push_back({ m.R, m.phi, vec(WALKERS, 0.0), 0.0 }); }
			dis[hit].per_walker[m.walker] += 1.0;
			dis[hit].count += 1.0;
		}
		//single linkage on the positions, whatever the spins
		const int nd = static_cast<int>(dis.size());
		ivec root(nd);
		std::iota(root.begin(), root.end(), 0);
		auto find = [&](int i) { while (root[i] != i) i = root[i] = root[root[i]]; return i; };
		//each component so far is scanned in parallel in index order up to its first match: the very pairs a serial
		//union-find over j tests, and the same components rooted at their smallest index
		ivec q, roots;
		std::vector<ivec> members(nd);
		std::vector<char> hit;
		for (int i = 0; i < nd; i++)
		{
			const int nr = static_cast<int>(roots.size());
			hit.assign(nr, 0);
#pragma omp parallel for schedule(dynamic, 4)
			for (int r = 0; r < nr; r++)
			{
				ivec perm;
				for (const int j : members[roots[r]])
					if (may_match(dis[i].R.data(), dis[j].R.data(), n, s.d_sim) && match(dis[i].R.data(), dis[j].R.data(), n, perm) <= s.d_sim)
					{
						hit[r] = 1;
						break;
					}
			}
			int to = -1, kept = 0;
			for (int r = 0; r < nr; r++)
			{
				if (!hit[r]) { roots[kept++] = roots[r]; continue; }
				if (to < 0) { to = roots[r]; roots[kept++] = to; continue; }
				ivec& m = members[to];
				const size_t mid = m.size();
				m.insert(m.end(), members[roots[r]].begin(), members[roots[r]].end());
				std::inplace_merge(m.begin(), m.begin() + mid, m.end());
				ivec().swap(members[roots[r]]);
			}
			roots.resize(kept);
			if (to < 0) { to = i; roots.push_back(i); }
			members[to].push_back(i);
		}
		for (const int r : roots)
			for (const int j : members[r]) root[j] = r;
		const ivec linked = [&] { ivec r(nd); for (int i = 0; i < nd; i++) r[i] = find(i); return r; }();
		//about the axis of a linear molecule, or an atom, an arrangement turns freely: no sample can close that ring of maxima
		if (linear(w))
		{
			std::map<std::string, ivec> alike;
			for (int i = 0; i < nd; i++)
			{
				if (linked[i] != i) continue;
				ivec& a = alike[describe(w, out.bonded, sites(w, out.bonded, dis[i].R.data(), n))];
				const auto it = std::find_if(a.begin(), a.end(), [&](const int k) { return std::abs(dis[k].phi - dis[i].phi) < 0.05; });
				if (it == a.end()) a.push_back(i);
				else root[i] = *it;
			}
		}
		std::map<int, vec> walkers;
		std::map<int, double> aligned;
		std::map<int, cluster> found;
		for (int i = 0; i < nd; i++)
		{
			const int c = find(i);
			cluster& k = found[c];
			vec& pw = walkers[c];
			if (k.maxima == 0) { k.R = dis[c].R; k.phi = dis[c].phi; k.corr.assign(size_t(n) * n, 0.0); pw.assign(WALKERS, 0.0); }
			k.maxima++;
			k.weight += dis[i].count;
			for (int x = 0; x < WALKERS; x++) pw[x] += dis[i].per_walker[x];
			if (linked[i] != c) continue;
			aligned[c] += dis[i].count;
			match(k.R.data(), dis[i].R.data(), n, q);
			//which of two electrons on one spot is the alpha one says nothing: seen from elsewhere the spot has their mean spin
			vec spin(n, 0.0);
			std::vector<ivec> spot(n);
			for (int a = 0; a < n; a++)
			{
				for (int b = 0; b < n; b++)
					if (std::hypot(k.R[3 * a] - k.R[3 * b], k.R[3 * a + 1] - k.R[3 * b + 1], k.R[3 * a + 2] - k.R[3 * b + 2]) < s.d_sim) spot[a].push_back(b);
				for (const int b : spot[a]) spin[a] += (q[b] < na ? 1.0 : -1.0) / static_cast<double>(spot[a].size());
			}
			for (int a = 0; a < n; a++)
				for (int b = 0; b < n; b++)
				{
					const bool together = std::find(spot[a].begin(), spot[a].end(), b) != spot[a].end();
					k.corr[size_t(a) * n + b] += dis[i].count * (together ? ((q[a] < na) == (q[b] < na) ? 1.0 : -1.0) : spin[a] * spin[b]);
				}
		}
		const double kept = std::max<double>(1.0, static_cast<double>(all.size()));
		for (auto& [c, k] : found)
		{
			for (double& x : k.corr) x /= aligned[c];
			double v = 0.0;
			const double mean = k.weight / WALKERS;
			for (const double x : walkers[c]) v += (x - mean) * (x - mean);
			k.err = std::sqrt(v * WALKERS / (WALKERS - 1.0)) / kept;
			k.weight /= kept;
			out.clusters.push_back(std::move(k));
		}
		std::stable_sort(out.clusters.begin(), out.clusters.end(), [](const cluster& a, const cluster& b) { return a.weight > b.weight; });
		for (const ivec& b : out.bonded) out.bonds.push_back({ b[0], b[1], {} });
		for (const distinct& m : dis)
		{
			std::vector<std::array<int, 2>> k(out.bonded.size(), { 0, 0 });
			for (const site& x : sites(w, out.bonded, m.R.data(), n))
				if (x.kind == site::shared) k[x.bond][x.atom == out.bonded[x.bond][0] ? 0 : 1]++;
			for (size_t b = 0; b < k.size(); b++) out.bonds[b].weight[k[b]] += m.count / kept;
		}
		return out;
	}

	int run(options& opt, std::ostream& file)
	{
		using namespace std;
		WFN w(opt.wfn, opt.charge, opt.mult);
		CiDets ci;
		bool fractional = false;
		bool open = false, beta = false;
		for (int m = 0; m < w.get_nmo(); m++)
		{
			fractional |= abs(w.get_MO_occ(m) - lround(w.get_MO_occ(m))) > 1e-3;
			open |= lround(w.get_MO_occ(m)) == 1;
			beta |= w.get_MO_op(m) == 1;
		}
		//singly occupied orbitals of a restricted file are all alpha, unless a CI beside it says singlet
		if (fractional || (open && !beta))
		{
			ostringstream why;
			const bool found = load_ci_dets(w, ci, why);
			if (!found) ci = CiDets();
			err_checkf(found || !fractional, "-pda: the orbitals are fractionally occupied, so |Psi|^2 needs the determinants of the CI.\n" + why.str(), cout);
			if (found) file << why.str();
		}
		const psi p(w, ci);
		settings s;
		s.samples = opt.pda_samples;
		s.d_sim = opt.pda_dsim;
		file << "Probability density analysis: maxima of |Psi|^2 for " << p.n_el[0] << " alpha and " << p.n_el[1] << " beta electrons, "
			<< p.n_det() << (p.n_det() == 1 ? " determinant" : " determinants") << endl;
		const result r = analyse(w, p, s);
		citations::cite(citations::Method::PDA, file);
		const double best = min_element(r.clusters.begin(), r.clusters.end(), [](const cluster& a, const cluster& b) { return a.phi < b.phi; })->phi;
		file << fixed << r.samples << " samples, " << setprecision(0) << 100.0 * r.acceptance << " % of the moves accepted, " << r.lost
			<< " maximisations did not settle\n" << r.clusters.size() << " arrangements of the electrons; positions closer than "
			<< setprecision(2) << s.d_sim << " bohr count as equal\n";
		if (r.lost * 20 > r.samples)
			file << "WARNING: " << 100 * r.lost / r.samples << " % of the maximisations did not settle; the weights below leave them out and may be biased\n";
		if (p.n_det() == 1)
			file << "NOTE: one determinant has no correlation between electrons of opposite spin, so the ionic arrangements weigh too much\n"
				<< "      (a bond between equal atoms comes out half ionic); a CASCI or CASSCF of the bonding orbitals corrects that.\n";
		if (r.clusters[0].weight < 0.05)
			file << "No single arrangement stands out, as in most molecules of this size: read the table of the bonds below.\n";
		file << "\nA-B n:m has n + m electrons between A and B, n of them nearer to A; an atom alone, its electrons that are not between two\n"
			<< "atoms (lone pairs, and the outer ones of a triple bond). Cores are left out.\n"
			<< "\n   No   weight/%     +-   -ln p - min   electrons\n";
		nlohmann::ordered_json j{ { "format", "nosphera2.pda" }, { "version", "1.0" }, { "wavefunction", opt.wfn.filename().string() }, { "determinants", p.n_det() }, { "alpha", p.n_el[0] }, { "beta", p.n_el[1] },
			{ "samples", r.samples }, { "lost", r.lost }, { "found", r.clusters.size() }, { "d_sim_bohr", s.d_sim }, { "atoms", nlohmann::ordered_json::array() },
			{ "arrangements", nlohmann::ordered_json::array() }, { "bonds", nlohmann::ordered_json::array() } };
		for (int a = 0; a < w.get_ncen(); a++)
			j["atoms"].push_back({ { "label", label(w, a) }, { "Z", w.get_atom_charge(a) },
				{ "bohr", { w.get_atom_coordinate(a, 0), w.get_atom_coordinate(a, 1), w.get_atom_coordinate(a, 2) } } });
		for (size_t c = 0; c < r.clusters.size(); c++)
		{
			const cluster& k = r.clusters[c];
			if (c >= 20 && k.weight < 0.005 && k.phi > best) continue;
			const vector<site> at = sites(w, r.bonded, k.R.data(), p.n());
			nlohmann::ordered_json el = nlohmann::ordered_json::array(), pairs = nlohmann::ordered_json::array();
			for (int e = 0; e < p.n(); e++)
			{
				static const char* const kinds[] = { "core", "lone", "bond" };
				el.push_back({ { "spin", e < p.n_el[0] ? 1 : -1 }, { "bohr", { k.R[size_t(3) * e], k.R[size_t(3) * e + 1], k.R[size_t(3) * e + 2] } },
					{ "kind", kinds[at[e].kind] }, { "atom", at[e].atom } });
				if (at[e].kind == site::shared) el.back()["bond"] = at[e].bond;
				for (int b = 0; b < e; b++)
					if (k.corr[size_t(e) * p.n() + b] < -0.98) pairs.push_back({ b, e });
			}
			file << setw(5) << c + 1 << setprecision(2) << setw(11) << 100.0 * k.weight << setw(7) << 100.0 * k.err << setw(14) << k.phi - best << "   " << describe(w, r.bonded, at) << "\n";
			j["arrangements"].push_back({ { "weight", k.weight }, { "error", k.err }, { "minus_ln_p", k.phi - best }, { "text", describe(w, r.bonded, at) }, { "maxima", k.maxima }, { "electrons", el }, { "coupled", pairs } });
		}
		if (!r.bonds.empty()) file << "\nElectrons between the atoms of each bond, nearer to the first : nearer to the second, and how often (%)\n";
		for (const bond_split& b : r.bonds)
		{
			vector<pair<double, array<int, 2>>> by;
			for (const auto& [k, x] : b.weight) by.emplace_back(x, k);
			sort(by.rbegin(), by.rend());
			const string name = label(w, b.a) + "-" + label(w, b.b);
			file << left << setw(10) << name << right;
			nlohmann::ordered_json sp = nlohmann::ordered_json::array();
			for (const auto& [x, k] : by)
			{
				if (x >= 0.01) file << "   " << k[0] << ":" << k[1] << " " << setprecision(1) << setw(5) << 100.0 * x;
				sp.push_back({ { "first", k[0] }, { "second", k[1] }, { "weight", x } });
			}
			file << "\n";
			j["bonds"].push_back({ { "bond", name }, { "atoms", { b.a, b.b } }, { "split", sp } });
		}
		const filesystem::path out = opt.wfn.parent_path() / (opt.wfn.stem().string() + ".pda.json");
		ofstream o(out);
		o << j.dump(1) << "\n";
		err_checkf(o.good(), "-pda: cannot write " + out.string(), cout);
		file << "\nwrote " << out.string() << endl;
		return 0;
	}
}
