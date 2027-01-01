#include "pch.h"
#include "localise.h"
#include "constants.h"
#include "dense_la.h"

using namespace la;

namespace
{
	struct localiser
	{
		int n, ncore, m;
		bool boys;
		ivec first;
		dMatrix2 L, U;
		std::vector<dMatrix2> O;
		ivec2 pairs;

		localiser(const LocalisationProblem &p, const dMatrix2 &start)
			: n(nrows(start)), ncore(p.ncore), m(static_cast<int>(p.O.empty() ? p.first.size() - 1 : p.O.size())), boys(!p.O.empty()),
			first(p.first), L(p.L), U(identity(n)), O(p.O)
		{
			for (int i = 0; i < n; i++)
				for (int j = i < ncore ? 0 : ncore; j < i; j++) pairs.push_back({ i, j });
			rotate(start);
		}

		double o(const int k, const int i, const int j) const
		{
			if (boys) return O[k](i, j);
			double q = 0.0;
			for (int mu = first[k]; mu < first[k + 1]; mu++) q += L(mu, i) * L(mu, j);
			return q;
		}
		double h(const double q) const { return boys ? q * q : q * q * q * q; }
		double h1(const double q) const { return boys ? 2.0 * q : 4.0 * q * q * q; }
		double h2(const double q) const { return boys ? 2.0 : 12.0 * q * q; }

		double f() const
		{
			double s = 0.0;
			for (int k = 0; k < m; k++)
				for (int i = 0; i < n; i++) s += h(o(k, i, i));
			return s;
		}

		void rotate(const dMatrix2 &V)
		{
			U = mm(U, V);
			if (!boys) L = mm(L, V);
			for (dMatrix2 &M : O) M = congruence(V, M);
		}

		//(i, j) <- (c i + s j, -s i + c j)
		void rotate(const int i, const int j, const double c, const double s)
		{
			const auto cols = [&](dMatrix2 &M) {
				for (size_t r = 0; r < M.extent(0); r++) {
					const double mi = M(r, i), mj = M(r, j);
					M(r, i) = c * mi + s * mj;
					M(r, j) = -s * mi + c * mj;
				}
			};
			cols(U);
			if (!boys) cols(L);
			for (dMatrix2 &M : O) {
				cols(M);
				for (int q = 0; q < n; q++) {
					const double mi = M(i, q), mj = M(j, q);
					M(i, q) = c * mi + s * mj;
					M(j, q) = -s * mi + c * mj;
				}
			}
		}

		//one rotation of every pair, by the angle of the largest f (Boys) or of its leading harmonic (IBO); the norm of the gradient
		double sweep()
		{
			double grad = 0.0;
			for (const ivec &p : pairs) {
				const int i = p[0], j = p[1];
				double A = 0.0, B = 0.0;
				for (int k = 0; k < m; k++) {
					const double qii = o(k, i, i), qjj = o(k, j, j), qij = o(k, i, j);
					if (boys) A += qij * qij - 0.25 * (qii - qjj) * (qii - qjj), B += qij * (qii - qjj);
					else {
						A += -std::pow(qii, 4) - std::pow(qjj, 4) + 6.0 * (qii * qii + qjj * qjj) * qij * qij + qii * qii * qii * qjj + qii * qjj * qjj * qjj;
						B += 4.0 * qij * (qii * qii * qii - qjj * qjj * qjj);
					}
				}
				grad += B * B;
				const double phi = 0.25 * std::atan2(B, -A);
				rotate(i, j, std::cos(phi), std::sin(phi));
			}
			return std::sqrt(grad);
		}

		//X(i, j) = x, X(j, i) = -x
		dMatrix2 matrix(const vec &x) const
		{
			dMatrix2 X(n, n);
			for (int p = 0; p < static_cast<int>(x.size()); p++) X(pairs[p][0], pairs[p][1]) = x[p], X(pairs[p][1], pairs[p][0]) = -x[p];
			return X;
		}

		//exp(X) by scaling and squaring
		dMatrix2 exponential(dMatrix2 X) const
		{
			int s = 0;
			for (double a = max_abs(X) * n; a > 0.1; a *= 0.5) s++;
			scale(X, std::ldexp(1.0, -s));
			dMatrix2 E = identity(n), T = identity(n);
			for (int k = 1; k <= 12; k++) {
				T = mm(T, X);
				scale(T, 1.0 / k);
				add_to(E, T);
			}
			for (int k = 0; k < s; k++) E = mm(E, E);
			return E;
		}

		double f_after(const vec &x) const
		{
			localiser t(*this);
			t.rotate(exponential(matrix(x)));
			return t.f();
		}

		//gradient g and diagonal d of the second derivative in the pairs
		void derivatives(vec &g, vec &d) const
		{
			const int np = static_cast<int>(pairs.size());
			g.assign(np, 0.0), d.assign(np, 0.0);
			for (int k = 0; k < m; k++) {
				vec q(n);
				for (int i = 0; i < n; i++) q[i] = o(k, i, i);
				for (int p = 0; p < np; p++) {
					const int i = pairs[p][0], j = pairs[p][1];
					const double x = o(k, i, j);
					g[p] += 2.0 * x * (h1(q[j]) - h1(q[i]));
					d[p] += 2.0 * (h1(q[i]) - h1(q[j])) * (q[j] - q[i]) + 4.0 * x * x * (h2(q[i]) + h2(q[j]));
				}
			}
		}

		//second derivative times x. With W = h'(O_ii), D = 2(OX)_ii: Z = sum 2 O X W - O W X - X O W + 2 O h'' D, antisymmetrised
		vec hessian(const vec &x) const
		{
			const dMatrix2 X = matrix(x);
			dMatrix2 Z(n, n);
			if (boys)
				for (const dMatrix2 &M : O) {
					const dMatrix2 T = mm(M, X);
					dMatrix2 MW = M, Y = T;
					for (int i = 0; i < n; i++)
						for (int j = 0; j < n; j++) MW(i, j) *= h1(M(j, j)), Y(i, j) = 2.0 * (Y(i, j) * h1(M(j, j)) + 2.0 * h2(M(j, j)) * T(j, j) * M(i, j));
					add_to(Z, Y);
					add_to(Z, mm(MW, X), -1.0);
					add_to(Z, mm(X, MW), -1.0);
				}
			else {
				const dMatrix2 T = mm(L, X);
				dMatrix2 LW = L, G = T;
				for (int k = 0; k < m; k++)
					for (int i = 0; i < n; i++) {
						double q = 0.0, D = 0.0;
						for (int mu = first[k]; mu < first[k + 1]; mu++) q += L(mu, i) * L(mu, i), D += 2.0 * L(mu, i) * T(mu, i);
						for (int mu = first[k]; mu < first[k + 1]; mu++) LW(mu, i) *= h1(q), G(mu, i) = 2.0 * (T(mu, i) * h1(q) + h2(q) * D * L(mu, i));
					}
				add_to(G, mm(LW, X), -1.0);
				Z = mm(L, G, true);
				add_to(Z, mm(T, LW, true));
			}
			vec y(x.size());
			for (int p = 0; p < static_cast<int>(y.size()); p++) y[p] = Z(pairs[p][0], pairs[p][1]) - Z(pairs[p][1], pairs[p][0]);
			return y;
		}
	};

	//whether no eigenvalue of the second derivative is above tol: tol - H has a Cholesky factor. Two pairs couple only through a common
	//orbital a, H(ab, ac) = sum_k 4 h''(O_aa) O_ab O_ac + (2 h'(O_aa) - h'(O_bb) - h'(O_cc)) O_bc
	bool nothing_leads_up(const localiser &l, const double tol)
	{
		const int np = static_cast<int>(l.pairs.size()), n = l.n;
		dMatrix2 H(np, np);
		ivec2 of(n, ivec(n, -1));
		for (int p = 0; p < np; p++) of[l.pairs[p][0]][l.pairs[p][1]] = of[l.pairs[p][1]][l.pairs[p][0]] = p, H(p, p) = tol;
		for (int k = 0; k < l.m; k++) {
			dMatrix2 O(n, n);
			for (int i = 0; i < n; i++)
				for (int j = 0; j <= i; j++) O(i, j) = O(j, i) = l.o(k, i, j);
			for (int a = 0; a < n; a++)
				for (int b = 0; b < n; b++) {
					const int x = of[a][b];
					if (x < 0) continue;
					const double u = 4.0 * l.h2(O(a, a)) * O(a, b), v = 2.0 * l.h1(O(a, a)) - l.h1(O(b, b));
					for (int c = 0; c < n; c++) {
						const int y = of[a][c];
						if (y >= 0) H(x, y) -= ((b < a) == (c < a) ? 1.0 : -1.0) * (u * O(a, c) + (v - l.h1(O(c, c))) * O(b, c));
					}
				}
		}
		vec L;
		return cholesky(H, L);
	}

	//Davidson for the largest eigenvalue of the symmetric operator A with diagonal d, from the vectors V,
	//until the residual is below tol or settles its sign; an estimate from below
	double largest_eigenvalue(const std::function<vec(const vec &)> &A, const vec &d, vec2 V, vec &x, const double tol)
	{
		const int N = static_cast<int>(d.size());
		vec2 Q, AQ;
		double w = 0.0;
		for (int it = 0; it < 200; it++) {
			for (vec v : V) {
				const double before = std::sqrt(dotv(v, v));
				for (int pass = 0; pass < 2; pass++)
					for (const vec &q : Q) {
						const double c = dotv(q, v);
						for (int i = 0; i < N; i++) v[i] -= c * q[i];
					}
				const double norm = std::sqrt(dotv(v, v));
				if (norm < 1e-10 * before || norm == 0.0) continue;
				for (double &e : v) e /= norm;
				Q.push_back(v);
				AQ.push_back(A(v));
			}
			const int k = static_cast<int>(Q.size());
			dMatrix2 T(k, k), Y;
			for (int i = 0; i < k; i++)
				for (int j = 0; j <= i; j++) T(i, j) = T(j, i) = 0.5 * (dotv(Q[i], AQ[j]) + dotv(Q[j], AQ[i]));
			vec e;
			sym_eig(T, e, Y);
			w = e[k - 1];
			x.assign(N, 0.0);
			vec r(N, 0.0);
			for (int q = 0; q < k; q++)
				for (int i = 0; i < N; i++) x[i] += Y(q, k - 1) * Q[q][i], r[i] += Y(q, k - 1) * (AQ[q][i] - w * Q[q][i]);
			if (std::sqrt(dotv(r, r)) < std::max(tol, 0.1 * std::abs(w)) || k >= N) break;
			if (k > 40) {
				vec2 keep;
				for (int s = 1; s <= 5; s++) {
					keep.emplace_back(N, 0.0);
					for (int q = 0; q < k; q++)
						for (int i = 0; i < N; i++) keep.back()[i] += Y(q, k - s) * Q[q][i];
				}
				Q.clear(), AQ.clear();
				V = keep;
				continue;
			}
			for (int i = 0; i < N; i++) {
				const double g = w - d[i];
				r[i] /= std::abs(g) < 1e-3 ? std::copysign(1e-3, g) : g;
			}
			V = { r };
		}
		return w;
	}

	//deterministic numbers in (-1/2, 1/2)
	struct sequence
	{
		unsigned s = 1;
		double operator()() { return (s = s * 1664525u + 1013904223u) / 4294967296.0 - 0.5; }
	};

	Localisation climb(localiser &l)
	{
		Localisation res;
		const int np = static_cast<int>(l.pairs.size());
		double f = l.f();
		for (int it = 0; it < 200 && np > 0; it++) {
			for (int s = 0; s < 20; s++) {
				res.sweeps++;
				if (l.sweep() < 1e-10) break;
			}
			f = l.f();
			vec g, d, x;
			l.derivatives(g, d);
			res.gradient = std::sqrt(dotv(g, g));
			//the steepest way up at a vanishing gradient, searched from a vector without symmetry
			vec v(np);
			sequence next;
			for (double &e : v) e = next();
			const auto H = [&](const vec &y) { return l.hessian(y); };
			res.curvature = largest_eigenvalue(H, d, { v }, x, 1e-6);
			double best = 0.0, gain = 1e-12 * std::max(1.0, f);
			if (res.curvature > 1e-6)
				for (int k = 0; k < 24; k++) {
					const double t = (k % 2 ? -1.0 : 1.0) * std::ldexp(0.25 * constants::PI, -k / 2);
					vec y = x;
					for (double &e : y) e *= t;
					const double df = l.f_after(y) - f;
					if (df > gain) gain = df, best = t;
				}
			if (best == 0.0 && res.gradient > 1e-9) {
				//Newton step from the largest eigenvalue of the augmented second derivative [[0, g], [g, H]]
				vec da = { 0.0 }, xa;
				da.insert(da.end(), d.begin(), d.end());
				vec unit(np + 1, 0.0), ga(np + 1, 0.0);
				unit[0] = 1.0;
				for (int i = 0; i < np; i++) ga[i + 1] = g[i];
				const auto A = [&](const vec &y) {
					const vec z(y.begin() + 1, y.end()), Hz = H(z);
					vec r(np + 1, dotv(g, z));
					for (int i = 0; i < np; i++) r[i + 1] = y[0] * g[i] + Hz[i];
					return r;
				};
				largest_eigenvalue(A, da, { unit, ga }, xa, 1e-2 * res.gradient);
				x.assign(xa.begin() + 1, xa.end());
				const double a = std::max(std::abs(xa[0]), 2.0 * std::sqrt(dotv(x, x)));
				for (double &e : x) e /= xa[0] < 0.0 ? -a : a;
				gain = -1e-14 * std::max(1.0, f);
				for (double t = 1.0; t > 1e-3 && best == 0.0; t *= 0.5) {
					vec y = x;
					for (double &e : y) e *= t;
					if (l.f_after(y) - f > gain) best = t;
				}
			}
			if (best == 0.0) {
				res.maximum = res.curvature <= 1e-6 && res.gradient <= 1e-9;
				break;
			}
			for (double &e : x) e *= best;
			l.rotate(l.exponential(l.matrix(x)));
			res.steps++;
		}
		if (np == 0) res.maximum = true;
		res.f = l.f();
		res.U = l.U;
		return res;
	}
}

double localisation_functional(const LocalisationProblem &p)
{
	return localiser(p, identity(p.O.empty() ? ncols(p.L) : ncols(p.O[0]))).f();
}

Localisation localise(const LocalisationProblem &p, const dMatrix2 &start, const int restarts)
{
	const int given = nrows(start) > 0 ? 1 : 0;
	std::vector<localiser> l;
	sequence next;
	for (int s = 0; s <= restarts; s++) {
		if (s < given) l.emplace_back(p, start);
		else if (p.O.empty()) {
			vec x(l[0].pairs.size());
			for (double &e : x) e = 4.0 * next();
			l.emplace_back(p, mm(start, l[0].exponential(l[0].matrix(x))));
		}
		else {
			dMatrix2 M(nrows(p.O[0]), nrows(p.O[0])), V;
			for (const dMatrix2 &O : p.O) add_to(M, O, next());
			vec w;
			err_checkf(sym_eig(M, w, V), "Boys: no eigenvectors of the position along a direction", std::cout);
			l.emplace_back(p, V);
		}
		if (l[0].pairs.empty()) break;
	}
	//every start on one thread: the matrices are small, and the result does not depend on how many threads there are
	const int ns = static_cast<int>(l.size());
	std::vector<Localisation> end(ns);
#pragma omp parallel for schedule(dynamic)
	for (int s = 0; s < ns; s++) end[s] = climb(l[s]);
	int top = 0, sweeps = 0, steps = 0;
	for (int s = 0; s < ns; s++) {
		if (end[s].maximum > end[top].maximum || (end[s].maximum == end[top].maximum && end[s].f > end[top].f + 1e-7 * std::max(1.0, end[top].f))) top = s;
		sweeps += end[s].sweeps, steps += end[s].steps;
	}
	Localisation best = end[top];
	best.sweeps = sweeps, best.steps = steps;
	//the estimate of the curvature comes from below; up to 100 orbitals the full matrix decides
	if (l[top].pairs.size() <= 5000) best.maximum = best.maximum && nothing_leads_up(l[top], 1e-6);
	//the orbitals are told apart by their diagonal elements (atomic populations, centroids)
	const auto diagonals = [](const localiser &x) {
		vec2 v(x.n, vec(x.m));
		for (int i = 0; i < x.n; i++)
			for (int k = 0; k < x.m; k++) v[i][k] = x.o(k, i, i);
		return v;
	};
	const vec2 found = diagonals(l[top]);
	for (int q = 0; q < ns; q++) {
		if (end[q].f < best.f - 1e-6 * std::max(1.0, best.f)) { best.lower++; continue; }
		const vec2 other = diagonals(l[q]);
		bool same = true;
		for (const vec &a : found) {
			double d = 1e300;
			for (const vec &b : other) {
				double s = 0.0;
				for (int k = 0; k < l[0].m; k++) s = std::max(s, std::abs(a[k] - b[k]));
				d = std::min(d, s);
			}
			same = same && d < 1e-2;
		}
		(same ? best.same : best.equal)++;
	}
	return best;
}
