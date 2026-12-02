#include "pch.h"
#include "eri_jk.h"
#include <bite/engine.hpp>
#include <stdexcept>

namespace {
	inline size_t tri(const size_t a, const size_t b) {
		return a >= b ? a * (a + 1) / 2 + b : b * (b + 1) / 2 + a;
	}
	std::vector<bite::ShellView> views(const bite::Basis& basis) {
		std::vector<bite::ShellView> s(basis.nshell());
		for (size_t i = 0; i < s.size(); i++) s[i] = basis.shell(i);
		return s;
	}
}

void packed_eri::screen(const bite::Basis& basis, const double threshold) {
	clear();
	n = static_cast<int>(basis.nbf());
	const std::vector<bite::ShellView> sh = views(basis);
	const int nsh = static_cast<int>(sh.size()), nsp = nsh * (nsh + 1) / 2;
	std::vector<double> q((size_t)n * (n + 1) / 2, 0.0);
	qsh_.assign(nsp, 0.0);
#pragma omp parallel
	{
		bite::Engine e(basis.angular());
#pragma omp for schedule(dynamic, 4)
		for (int pq = 0; pq < nsp; pq++) {
			const int p = static_cast<int>((std::sqrt(8.0 * pq + 1.0) - 1.0) / 2.0), qs = pq - p * (p + 1) / 2;
			const bite::ShellView &P = sh[p], &Q = sh[qs];
			const std::span<const double> blk = e.coulomb(P, Q, P, Q);
			const int dp = P.nfunc, dq = Q.nfunc;
			double m = 0.0;
			for (int i = 0; i < dp; i++)
				for (int j = 0; j < dq; j++) {
					const size_t a = P.offset + i, b = Q.offset + j;
					if (p == qs && b > a) continue;
					const double s = std::sqrt(std::abs(blk[((size_t)(i * dq + j) * dp + i) * dq + j]));
					q[tri(a, b)] = s;
					m = std::max(m, s);
				}
			qsh_[pq] = m;
		}
	}
	const double qmax = q.empty() ? 0.0 : *std::max_element(q.begin(), q.end());
	idx.assign(q.size(), -1);
	first.assign(n + 1, 0);
	for (int a = 0; a < n; a++) {
		first[a] = npairs();
		for (int b = 0; b <= a; b++) {
			const size_t ab = tri(a, b);
			if (q[ab] * qmax < threshold) continue;
			idx[ab] = npairs();
			pa.push_back(a), pb.push_back(b);
		}
	}
	first[n] = npairs();
}

void packed_eri::fill(const bite::Basis& basis, const double threshold) {
	if (qsh_.empty()) screen(basis, threshold);
	const std::vector<bite::ShellView> sh = views(basis);
	const int nsh = static_cast<int>(sh.size()), nsp = nsh * (nsh + 1) / 2;
	v.assign((size_t)npairs() * (npairs() + 1) / 2, 0.0);
	//Every slot belongs to one unordered pair of shell pairs, so the threads write disjoint slots; the work per pq
	//grows along the loop, hence dynamic
#pragma omp parallel
	{
		bite::Engine e(basis.angular());
#pragma omp for schedule(dynamic, 4)
		for (int pq = 0; pq < nsp; pq++) {
			const int p = static_cast<int>((std::sqrt(8.0 * pq + 1.0) - 1.0) / 2.0), qs = pq - p * (p + 1) / 2;
			for (int rs = 0; rs <= pq; rs++) {
				if (qsh_[pq] * qsh_[rs] < threshold) continue;
				const int r = static_cast<int>((std::sqrt(8.0 * rs + 1.0) - 1.0) / 2.0), s = rs - r * (r + 1) / 2;
				const bite::ShellView &P = sh[p], &Q = sh[qs], &R = sh[r], &S = sh[s];
				const std::span<const double> blk = e.coulomb(P, Q, R, S);
				const double* x = blk.data();
				for (int i = 0; i < P.nfunc; i++)
					for (int j = 0; j < Q.nfunc; j++) {
						const size_t a = P.offset + i, b = Q.offset + j;
						const int ab = (p == qs && b > a) ? -1 : idx[tri(a, b)];
						for (int k = 0; k < R.nfunc; k++)
							for (int l = 0; l < S.nfunc; l++, x++) {
								const size_t c = R.offset + k, d = S.offset + l;
								if (ab < 0 || (r == s && d > c)) continue;
								const int cd = idx[tri(c, d)];
								if (cd < 0) continue;
								v[ab >= cd ? (size_t)ab * (ab + 1) / 2 + cd : (size_t)cd * (cd + 1) / 2 + ab] = *x;
							}
					}
			}
		}
	}
}

//Each stored (ab|cd) stands for up to eight index orders (pq|rs); every distinct one adds v D_rs to J_pq and v D_qs
//to K_pr. Serial and plain: the host reference of the device contraction, not a fast path
void packed_eri::jk(const double* D, double* J, double* K) const {
	const size_t nn = (size_t)n * n;
	std::fill(J, J + nn, 0.0);
	if (K) std::fill(K, K + nn, 0.0);
	const int np = npairs();
	for (int kk = 0; kk < np; kk++)
		for (int ll = 0; ll <= kk; ll++) {
			const double x = v[(size_t)kk * (kk + 1) / 2 + ll];
			if (x == 0.0) continue;
			const int a = pa[kk], b = pb[kk], c = pa[ll], d = pb[ll];
			const int t[8][4] = { { a, b, c, d }, { b, a, c, d }, { a, b, d, c }, { b, a, d, c },
				{ c, d, a, b }, { d, c, a, b }, { c, d, b, a }, { d, c, b, a } };
			for (int u = 0; u < 8; u++) {
				bool seen = false;
				for (int w = 0; w < u && !seen; w++)
					seen = t[w][0] == t[u][0] && t[w][1] == t[u][1] && t[w][2] == t[u][2] && t[w][3] == t[u][3];
				if (seen) continue;
				const int p = t[u][0], q = t[u][1], r = t[u][2], s = t[u][3];
				J[(size_t)p * n + q] += x * D[(size_t)r * n + s];
				if (K) K[(size_t)p * n + r] += x * D[(size_t)q * n + s];
			}
		}
}

dusk::JKCallback jk_callback(single_jk one, const int n) {
	return [one = std::move(one), n](const dusk::Matrix* D, const int nd, dusk::Matrix* J, dusk::Matrix* K) {
		const auto square = [n](const dusk::Matrix& M) { return M.rows == (size_t)n && M.cols == (size_t)n; };
		std::vector<double> scratch;
		for (int s = 0; s < nd; s++) {
			if (!square(D[s]) || !square(J[s]) || (K && !square(K[s])))
				throw std::invalid_argument("jk_callback: dusk handed a matrix that is not " + std::to_string(n) + " x " + std::to_string(n));
			double* k = K ? K[s].data() : nullptr;
			if (!k) {
				scratch.resize((size_t)n * n);
				k = scratch.data();
			}
			one(D[s].data(), J[s].data(), k);
		}
	};
}
