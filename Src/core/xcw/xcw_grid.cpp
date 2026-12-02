#include "pch.h"
#include "structure_factors.h"
#include "AtomGrid.h"
#include "fourier_bessel.h"
#ifdef NOSPHERA2_USE_GPU
#include "xcw_grid_gpu.h"
#endif
#if defined(__SSE2__) || defined(_M_X64)
#include <xmmintrin.h>
#endif
#include <random>

//XCW structure factors and perturbation on setup_grid's grid, see structure_factors::xcw_grid
namespace {
	//B = 2 A B in place, A upper triangular na x na, B na x np, row-major: x^T D x = 2 x^T U x for
	//U the upper triangle of D with its diagonal halved, half the flops of D B by dsymm
	void block_trmm(const int na, const int np, const double* a, double* b)
	{
		cblas_dtrmm(CblasRowMajor, CblasLeft, CblasUpper, CblasNoTrans, CblasNonUnit, na, np, 2.0, a, na, b, np);
	}
	void block_trmm(const int na, const int np, const float* a, float* b)
	{
		cblas_strmm(CblasRowMajor, CblasLeft, CblasUpper, CblasNoTrans, CblasNonUnit, na, np, 2.0f, a, na, b, np);
	}
	//upper triangle of C = A B^T, both na x np row-major; MKL's gemmt skips the lower half
	void block_abt(const int na, const int np, const double* a, const double* b, double* c)
	{
#if !defined(__APPLE__) && !defined(NSA2_OPENBLAS)
		cblas_dgemmt(CblasRowMajor, CblasUpper, CblasNoTrans, CblasTrans, na, np, 1.0, a, np, b, np, 0.0, c, na);
#else
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, na, na, np, 1.0, a, np, b, np, 0.0, c, na);
#endif
	}
	void block_abt(const int na, const int np, const float* a, const float* b, float* c)
	{
#if !defined(__APPLE__) && !defined(NSA2_OPENBLAS)
		cblas_sgemmt(CblasRowMajor, CblasUpper, CblasNoTrans, CblasTrans, na, np, 1.0f, a, np, b, np, 0.0f, c, na);
#else
		cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasTrans, na, na, np, 1.0f, a, np, b, np, 0.0f, c, na);
#endif
	}

	//What a block loop sets per thread: one BLAS thread inside the region, and in single precision the
	//subnormal AO tails flushed
	struct block_thread {
		unsigned int csr = 0;
		explicit block_thread(const bool fp32)
		{
#if !defined(__APPLE__) && !defined(NSA2_OPENBLAS)
			mkl_set_num_threads_local(1);
#endif
#if defined(__SSE2__) || defined(_M_X64)
			csr = _mm_getcsr();
			if (fp32) _mm_setcsr(csr | 0x8040);
#endif
		}
		~block_thread()
		{
#if defined(__SSE2__) || defined(_M_X64)
			_mm_setcsr(csr);
#endif
		}
	};

	//NOSPHERA2_XCW_GRID_TIME: wall time of each stage, printed per call
	struct stage_clock {
		const bool on = tuning("NOSPHERA2_XCW_GRID_TIME") != nullptr;
		std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
		void lap(const char* what)
		{
			if (!on) return;
			const auto n = std::chrono::steady_clock::now();
			std::cout << "XCW grid " << what << " " << std::chrono::duration<double, std::milli>(n - t).count() << " ms\n";
			t = n;
		}
	};
}

//calc_SF_fourier_bessel's transform (fourier_bessel.h) planned once on setup_grid's grid and reused every
//lambda, atom by atom, with its exact transpose for grid_contract. f(k) = Sum_p rho_p e^{ik.d_p} by
//shells: projection C_s,lm = Sum_{p in s} rho_p Y_lm(u_p), radial T_lm(q_n) = Sum_s J_l(q_n r_s) C_s,lm,
//assembly f = Sum_m w_m(|k|) Y(k^) . T(q_{n0+m}).
struct xcw_fb {
	struct rule { int n = 0, Lr = 0, re = 0, ro = 0; ivec sh; vec Y; }; //points, largest Ls, parity widths, shells, Y [n][re | ro]
	struct proto {
		int ns = 0, L = 0, ne = 0, no = 0;
		ivec Ls, sl; //cut of each shell, first shell reaching l
		std::vector<rule> rules;
		vec J; //[l][node][shell] 4pi (+-1) j_l(q_n r_s), zero past Ls[s]
		int nl() const { return ne + no; }
		int off(const int l) const { return ((l & 1) ? ne : 0) + l * (l - 1) / 2; } //degree l in a [even | odd] row
	};
	std::vector<proto> protos;
	ivec proto_of; //[atom]
	bvec off; //[atom] no weight in F (sym_fact 0): neither transformed nor contracted, its sf column left 0
	std::vector<std::vector<std::vector<std::pair<int, int>>>> at; //[atom][rule] (point, its place i nsh + slot in W)
	int L = 0, ne = 0, no = 0, nn = 0, S = 1; //largest L and its Y(k^) widths, |k| nodes, nodes per entry
	double h = 0; //node step of the Lagrange table
	vec qn; //|k| of each node without the table
	ivec n0; //[entry] first node
	vec wt, Ye, Yo; //[entry] S Lagrange weights, Y(k^) [ne], [no]

	//the entries at the points k: their first node, Lagrange weights and Y(k^); without the table a point takes the node
	//of its own |k|, which every image of an entry shares with it
	void place(const vec& kx, const vec& ky, const vec& kz, ivec& n0_, vec& wt_, vec& Ye_, vec& Yo_) const
	{
		const int n = static_cast<int>(kx.size());
		const fb_ylm Y(L);
		std::vector<std::pair<double, int>> node(qn.size());
		for (int i = 0; i < static_cast<int>(qn.size()); i++) node[i] = { qn[i], i };
		std::sort(node.begin(), node.end());
		n0_.resize(n); wt_.resize(static_cast<size_t>(n) * S);
		Ye_.resize(static_cast<size_t>(n) * ne); Yo_.resize(static_cast<size_t>(n) * no);
		for (int c = 0; c < n; c++) {
			const double q = std::sqrt(kx[c] * kx[c] + ky[c] * ky[c] + kz[c] * kz[c]), iq = q > 0.0 ? 1.0 / q : 0.0;
			Y.eval(kx[c] * iq, ky[c] * iq, q > 0.0 ? kz[c] * iq : 1.0, Ye_.data() + static_cast<size_t>(c) * ne, Yo_.data() + static_cast<size_t>(c) * no);
			double* w = wt_.data() + static_cast<size_t>(c) * S;
			if (S == 1) {
				const double tol = 1e-9 * std::max(q, 1.0);
				const auto it = std::lower_bound(node.begin(), node.end(), std::make_pair(q - tol, -1));
				err_checkf(it != node.end() && it->first <= q + tol, "XCW grid transform: no node at |k| " + std::to_string(q), std::cout);
				n0_[c] = it->second;
				w[0] = 1.0;
				continue;
			}
			n0_[c] = std::clamp(static_cast<int>(q / h) - 1, 0, nn - 4);
			const double u = q / h - n0_[c];
			w[0] = -(u - 1) * (u - 2) * (u - 3) / 6.0; w[1] = u * (u - 2) * (u - 3) / 2.0;
			w[2] = -u * (u - 1) * (u - 3) / 2.0; w[3] = u * (u - 1) * (u - 2) / 6.0;
		}
	}

	//sf[g nc + c] = f_g(k_c) of the atoms in todo (all when null), the others left as they are
	void forward(const vec2& rho, cvec& sf, const std::vector<char>* todo = nullptr) const
	{
		sum(radial(rho, todo), n0, wt, Ye, Yo, sf, todo);
	}

	//T_g,lm(q_n) of every atom in todo
	vec2 radial(const vec2& rho, const std::vector<char>* todo = nullptr) const
	{
		const int ng = static_cast<int>(proto_of.size());
		vec2 C(ng), T(ng);
		std::vector<std::pair<int, int>> tp, tr;
		for (int g = 0; g < ng; g++) {
			if (off[g] || (todo && !(*todo)[g])) continue;
			const proto& P = protos[proto_of[g]];
			C[g].assign(static_cast<size_t>(P.ns) * P.nl(), 0.0);
			T[g].assign(static_cast<size_t>(nn) * P.nl(), 0.0);
			for (int t = 0; t < static_cast<int>(P.rules.size()); t++) tp.emplace_back(g, t);
			for (int l = P.L; l >= 0; l--) if (P.sl[l] < P.ns) tr.emplace_back(g, l);
		}
#pragma omp parallel
		{
			const block_thread bt(false);
			vec W, Ct;
#pragma omp for schedule(dynamic)
			for (int i = 0; i < static_cast<int>(tp.size()); i++) {
				const int g = tp[i].first;
				const proto& P = protos[proto_of[g]];
				const rule& R = P.rules[tp[i].second];
				const int nsh = static_cast<int>(R.sh.size()), rl = R.re + R.ro;
				W.assign(static_cast<size_t>(R.n) * nsh, 0.0);
				for (const auto& pp : at[g][tp[i].second]) W[pp.second] = rho[g][pp.first];
				Ct.resize(static_cast<size_t>(rl) * nsh);
				cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, rl, nsh, R.n, 1.0, R.Y.data(), rl, W.data(), nsh, 0.0, Ct.data(), nsh);
				for (int q = 0; q < nsh; q++) {
					double* c = C[g].data() + static_cast<size_t>(R.sh[q]) * P.nl();
					for (int j = 0; j < R.re; j++) c[j] = Ct[static_cast<size_t>(j) * nsh + q];
					for (int j = 0; j < R.ro; j++) c[P.ne + j] = Ct[static_cast<size_t>(R.re + j) * nsh + q];
				}
			}
#pragma omp for schedule(dynamic)
			for (int i = 0; i < static_cast<int>(tr.size()); i++) {
				const int g = tr[i].first, l = tr[i].second;
				const proto& P = protos[proto_of[g]];
				const int sl = P.sl[l], nl = P.nl(), o = P.off(l);
				cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nn, 2 * l + 1, P.ns - sl, 1.0,
					P.J.data() + static_cast<size_t>(l) * nn * P.ns + sl, P.ns, C[g].data() + static_cast<size_t>(sl) * nl + o, nl,
					0.0, T[g].data() + o, nl);
			}
		}
		return T;
	}

	//sf[g nc + c] = f_g(k_c) from radial's T at the entries n0_, wt_, Ye_, Yo_
	void sum(const vec2& T, const ivec& n0_, const vec& wt_, const vec& Ye_, const vec& Yo_, cvec& sf, const std::vector<char>* todo = nullptr) const
	{
		const int ng = static_cast<int>(proto_of.size()), nc = static_cast<int>(n0_.size());
#pragma omp parallel for schedule(static)
		for (int c = 0; c < nc; c++) {
			const double* ye = Ye_.data() + static_cast<size_t>(c) * ne, * yo = Yo_.data() + static_cast<size_t>(c) * no, * w = wt_.data() + static_cast<size_t>(c) * S;
			for (int g = 0; g < ng; g++) {
				if (off[g] || (todo && !(*todo)[g])) continue;
				const proto& P = protos[proto_of[g]];
				const int nl = P.nl();
				double re = 0, im = 0;
				for (int m = 0; m < S; m++) {
					const double* t = T[g].data() + static_cast<size_t>(n0_[c] + m) * nl;
					double se = 0, so = 0;
					for (int j = 0; j < P.ne; j++) se += ye[j] * t[j];
					for (int j = 0; j < P.no; j++) so += yo[j] * t[P.ne + j];
					re += w[m] * se;
					im += w[m] * so;
				}
				sf[static_cast<size_t>(g) * nc + c] = cdouble(re, im);
			}
		}
	}

	//The transpose: V_g(p) = Re Sum_c H[g nc + c] f_g's kernel e^{ik_c.d_p} of the atoms in todo
	void adjoint(const cvec& H, vec2& V, const std::vector<char>* todo = nullptr) const
	{
		const int ng = static_cast<int>(proto_of.size()), nc = static_cast<int>(n0.size());
		vec2 gT(ng), gC(ng);
		std::vector<std::pair<int, int>> tp, tr;
		for (int g = 0; g < ng; g++) {
			if (off[g] || (todo && !(*todo)[g])) continue;
			const proto& P = protos[proto_of[g]];
			gC[g].assign(static_cast<size_t>(P.ns) * P.nl(), 0.0);
			for (int t = 0; t < static_cast<int>(P.rules.size()); t++) tp.emplace_back(g, t);
			for (int l = P.L; l >= 0; l--) if (P.sl[l] < P.ns) tr.emplace_back(g, l);
		}
#pragma omp parallel
		{
			const block_thread bt(false);
			vec gCt, gW;
#pragma omp for schedule(dynamic)
			for (int g = 0; g < ng; g++) {
				if (off[g] || (todo && !(*todo)[g])) continue;
				const proto& P = protos[proto_of[g]];
				const int nl = P.nl();
				gT[g].assign(static_cast<size_t>(nn) * nl, 0.0);
				for (int c = 0; c < nc; c++) {
					const cdouble h = H[static_cast<size_t>(g) * nc + c];
					if (h == cdouble(0, 0)) continue;
					const double* ye = Ye.data() + static_cast<size_t>(c) * ne, * yo = Yo.data() + static_cast<size_t>(c) * no;
					for (int m = 0; m < S; m++) {
						double* t = gT[g].data() + static_cast<size_t>(n0[c] + m) * nl;
						const double a = wt[static_cast<size_t>(c) * S + m] * h.real(), b = -wt[static_cast<size_t>(c) * S + m] * h.imag();
						for (int j = 0; j < P.ne; j++) t[j] += a * ye[j];
						for (int j = 0; j < P.no; j++) t[P.ne + j] += b * yo[j];
					}
				}
			}
#pragma omp for schedule(dynamic)
			for (int i = 0; i < static_cast<int>(tr.size()); i++) {
				const int g = tr[i].first, l = tr[i].second;
				const proto& P = protos[proto_of[g]];
				const int sl = P.sl[l], nl = P.nl(), o = P.off(l);
				cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, P.ns - sl, 2 * l + 1, nn, 1.0,
					P.J.data() + static_cast<size_t>(l) * nn * P.ns + sl, P.ns, gT[g].data() + o, nl,
					0.0, gC[g].data() + static_cast<size_t>(sl) * nl + o, nl);
			}
#pragma omp for schedule(dynamic)
			for (int i = 0; i < static_cast<int>(tp.size()); i++) {
				const int g = tp[i].first;
				const proto& P = protos[proto_of[g]];
				const rule& R = P.rules[tp[i].second];
				const int nsh = static_cast<int>(R.sh.size()), rl = R.re + R.ro;
				gCt.resize(static_cast<size_t>(rl) * nsh);
				for (int q = 0; q < nsh; q++) {
					const double* c = gC[g].data() + static_cast<size_t>(R.sh[q]) * P.nl();
					for (int j = 0; j < R.re; j++) gCt[static_cast<size_t>(j) * nsh + q] = c[j];
					for (int j = 0; j < R.ro; j++) gCt[static_cast<size_t>(R.re + j) * nsh + q] = c[P.ne + j];
				}
				gW.resize(static_cast<size_t>(R.n) * nsh);
				cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, R.n, nsh, rl, 1.0, R.Y.data(), rl, gCt.data(), nsh, 0.0, gW.data(), nsh);
				for (const auto& pp : at[g][tp[i].second]) V[g][pp.first] = gW[pp.second];
			}
		}
	}
};

void structure_factors::plan_grid_fb(const sf_shell_layout& layout)
{
	XG.fb.reset();
	const int ng = static_cast<int>(XG.blocks.size()), nc = static_cast<int>(XG.inversion_link.size());
	const auto direct = [](const char* why) { std::cout << "XCW grid transform: direct sum, " << why << std::endl; };
	if (tuning("NOSPHERA2_XCW_GRID_DIRECT")) return direct("asked for");
	if (static_cast<int>(layout.proto.size()) < ng || static_cast<int>(layout.idx.size()) < ng) return direct("no shell layout");
	auto fb = std::make_shared<xcw_fb>();
	xcw_fb& F = *fb;
	F.proto_of.assign(ng, -1);
	F.off.assign(ng, false);
	for (int g = 0; g < ng; g++) F.off[g] = asym_atoms[g].sym_fact == 0.0;
	ivec pmap(layout.protos.size(), -1);
	for (int g = 0; g < ng; g++) {
		const int P = layout.proto[g];
		const ivec& ix = layout.idx[g];
		if (P < 0 || ix.size() != XG.w[g].size()) return direct("an atom grid has no prototype");
		const sf_shell_layout::prototype& pr = layout.protos[P];
		for (size_t p = 0; p < ix.size(); p++)
			if (std::abs(pr.x[ix[p]] - XG.d1[g][p]) > 1e-8 || std::abs(pr.y[ix[p]] - XG.d2[g][p]) > 1e-8 || std::abs(pr.z[ix[p]] - XG.d3[g][p]) > 1e-8)
				return direct("grid points are not their prototype's");
		if (pmap[P] < 0) { pmap[P] = static_cast<int>(F.protos.size()); F.protos.emplace_back(); }
		F.proto_of[g] = pmap[P];
		xcw_fb::proto& Q = F.protos[pmap[P]];
		const ivec& ss = pr.shell_start;
		if (!ix.empty())
			Q.ns = std::max(Q.ns, static_cast<int>(std::upper_bound(ss.begin(), ss.end(), *std::max_element(ix.begin(), ix.end())) - ss.begin()));
	}
	vec qk(nc);
	double qmax = 0;
	for (int c = 0; c < nc; c++) {
		const int i = XG.inversion_link[c][0];
		qmax = std::max(qmax, qk[c] = std::sqrt(k_pt[0][i] * k_pt[0][i] + k_pt[1][i] * k_pt[1][i] + k_pt[2][i] * k_pt[2][i]));
	}
	//shells, cut and Debye limits per prototype as calc_SF_fourier_bessel; NOSPHERA2_XCW_GRID_FB_H sets
	//the node step h r_max of the 4-point Lagrange table, error ~ (h r)^4
	const char* hk = tuning("NOSPHERA2_XCW_GRID_FB_H");
	const double hfac = hk ? std::atof(hk) : 0.25;
	double h = 0.025;
	int L = 0;
	std::vector<vec> rs(F.protos.size());
	for (size_t P = 0; P < layout.protos.size(); P++) {
		if (pmap[P] < 0) continue;
		xcw_fb::proto& Q = F.protos[pmap[P]];
		const sf_shell_layout::prototype& pr = layout.protos[P];
		const ivec& ss = pr.shell_start;
		vec& r = rs[pmap[P]];
		r.resize(Q.ns);
		int most = 1;
		for (int s = 0; s < Q.ns; s++) {
			const int p = ss[s];
			r[s] = std::sqrt(pr.x[p] * pr.x[p] + pr.y[p] * pr.y[p] + pr.z[p] * pr.z[p]);
			most = std::max(most, ss[s + 1] - ss[s]);
		}
		Q.L = fb_lebedev_degree(most) / 2;
		Q.ne = fb_n_even(Q.L); Q.no = fb_n_odd(Q.L);
		Q.Ls.resize(Q.ns);
		for (int s = 0; s < Q.ns; s++) {
			const double x = qmax * r[s];
			Q.Ls[s] = std::min(Q.L, static_cast<int>(std::ceil(x + 9.4 * std::cbrt(x))) + 6);
		}
		Q.sl.assign(Q.L + 1, Q.ns);
		for (int l = 0; l <= Q.L; l++)
			for (int s = 0; s < Q.ns && Q.sl[l] == Q.ns; s++)
				if (Q.Ls[s] >= l) Q.sl[l] = s;
		if (Q.ns > 0) h = std::min(h, hfac / std::max(r[Q.ns - 1], 1e-3));
		L = std::max(L, Q.L);
		//shells on the same Lebedev rule and rotation share Y_lm(u_p)
		ivec rule_of(Q.ns), slot(Q.ns);
		for (int s = 0; s < Q.ns; s++) {
			const int n = ss[s + 1] - ss[s], p1 = ss[s];
			const double i1 = r[s] > 0.0 ? 1.0 / r[s] : 0.0;
			int R = -1;
			for (int t = 0; t < static_cast<int>(Q.rules.size()) && R < 0; t++) {
				const int s0 = Q.rules[t].sh[0], p0 = ss[s0];
				if (Q.rules[t].n != n) continue;
				const double i0 = r[s0] > 0.0 ? 1.0 / r[s0] : 0.0;
				bool same = true;
				for (int i = 0; i < n && same; i++)
					same = std::abs(pr.x[p0 + i] * i0 - pr.x[p1 + i] * i1) < 1e-10 && std::abs(pr.y[p0 + i] * i0 - pr.y[p1 + i] * i1) < 1e-10
					&& std::abs(pr.z[p0 + i] * i0 - pr.z[p1 + i] * i1) < 1e-10;
				if (same) R = t;
			}
			if (R < 0) { R = static_cast<int>(Q.rules.size()); Q.rules.emplace_back(); Q.rules[R].n = n; }
			slot[s] = static_cast<int>(Q.rules[R].sh.size());
			Q.rules[R].sh.push_back(s);
			Q.rules[R].Lr = std::max(Q.rules[R].Lr, Q.Ls[s]);
			rule_of[s] = R;
		}
		const fb_ylm Y(Q.L);
		for (xcw_fb::rule& R : Q.rules) {
			R.re = fb_n_even(R.Lr); R.ro = fb_n_odd(R.Lr);
			const int rl = R.re + R.ro, p0 = ss[R.sh[0]];
			const double ir = r[R.sh[0]] > 0.0 ? 1.0 / r[R.sh[0]] : 0.0; //at r = 0 only l = 0 survives j_l(0)
			R.Y.resize(static_cast<size_t>(R.n) * rl);
			for (int i = 0; i < R.n; i++)
				Y.eval(pr.x[p0 + i] * ir, pr.y[p0 + i] * ir, pr.z[p0 + i] * ir, R.Y.data() + static_cast<size_t>(i) * rl, R.Y.data() + static_cast<size_t>(i) * rl + R.re, R.Lr);
		}
		//each member atom's points by rule, at their place in that rule's W
		for (int g = 0; g < ng; g++) {
			if (F.proto_of[g] != pmap[P]) continue;
			if (F.at.empty()) F.at.resize(ng);
			F.at[g].resize(Q.rules.size());
			const ivec& ix = layout.idx[g];
			for (size_t p = 0; p < ix.size(); p++) {
				const int s = static_cast<int>(std::upper_bound(ss.begin(), ss.end(), ix[p]) - ss.begin()) - 1, t = rule_of[s];
				F.at[g][t].emplace_back(static_cast<int>(p), (ix[p] - ss[s]) * static_cast<int>(Q.rules[t].sh.size()) + slot[s]);
			}
		}
	}
	//|k| nodes: the Lagrange table or one exact node per distinct |k|, whichever takes fewer flops
	vec qs(qk);
	std::sort(qs.begin(), qs.end());
	const std::vector<long long> run = fb_runs(qs);
	const int nq = static_cast<int>(qmax / h) + 4, nd = static_cast<int>(run.size()) - 1;
	ivec mem(F.protos.size(), 0);
	for (int g = 0; g < ng; g++) if (!F.off[g]) mem[F.proto_of[g]]++;
	double ct = 0, ce = 0;
	for (size_t P = 0; P < F.protos.size(); P++) {
		const xcw_fb::proto& Q = F.protos[P];
		double rad = 0;
		for (int s = 0; s < Q.ns; s++) rad += double(Q.Ls[s] + 1) * (Q.Ls[s] + 1);
		ct += mem[P] * (nq * rad + 4.0 * nc * Q.nl());
		ce += mem[P] * (nd * rad + double(nc) * Q.nl());
	}
	const bool table = ct < ce;
	F.nn = table ? nq : nd;
	F.S = table ? 4 : 1;
	F.L = L; F.h = h;
	F.ne = fb_n_even(L); F.no = fb_n_odd(L);
	if (!table) {
		F.qn.resize(nd);
		for (int n = 0; n < nd; n++) F.qn[n] = qs[run[n]];
	}
	vec kx(nc), ky(nc), kz(nc);
	for (int c = 0; c < nc; c++) {
		const int i = XG.inversion_link[c][0];
		kx[c] = k_pt[0][i]; ky[c] = k_pt[1][i]; kz[c] = k_pt[2][i];
	}
	F.place(kx, ky, kz, F.n0, F.wt, F.Ye, F.Yo);
	for (size_t P = 0; P < F.protos.size(); P++) {
		xcw_fb::proto& Q = F.protos[P];
		Q.J.assign(static_cast<size_t>(Q.L + 1) * F.nn * Q.ns, 0.0);
#pragma omp parallel
		{
			vec jl(Q.L + 1);
#pragma omp for schedule(static)
			for (int n = 0; n < F.nn; n++) {
				const double q = table ? n * h : F.qn[n];
				for (int s = 0; s < Q.ns; s++) {
					fb_sph_bessel(Q.Ls[s], q * rs[P][s], jl.data());
					for (int l = 0; l <= Q.Ls[s]; l++)
						Q.J[(static_cast<size_t>(l) * F.nn + n) * Q.ns + s] = constants::FOUR_PI * (((l >> 1) & 1) ? -1.0 : 1.0) * jl[l];
				}
			}
		}
	}
	std::cout << "XCW grid transform: Fourier-Bessel, L " << L << ", " << F.nn << (table ? " table" : " |k|") << " nodes, "
		<< F.protos.size() << " prototypes" << std::endl;
	XG.fb = std::move(fb);
}

void structure_factors::grid_F(const dMatrix2& D)
{
	const int ng = static_cast<int>(XG.blocks.size()), nc = static_cast<int>(XG.inversion_link.size());
	const cvec sfc = grid_sfc(D);
	stage_clock sc;
	//calc_F_calc(cvec2)'s assembly, the atom transform read at the cleaned entry and conjugated
	//at its inverse: rho is real
#pragma omp parallel for
	for (int r = 0; r < model_data.nr; r++) {
		const ivec& lk = XG.lookup[r];
		cdouble sum = scatter_data.anom_correction[r];
		for (int g = 0; g < ng; g++) {
			if (asym_atoms[g].sym_fact == 0.0) continue; //no weight in F: partition only
			cdouble t = 0;
			for (int s = 0; s < static_cast<int>(lk.size()); s++) {
				const int e = lk[s];
				cdouble v = sfc[static_cast<size_t>(g) * nc + XG.clean_of[e]];
				if (XG.is_inverse[e]) v = std::conj(v);
				t += v * phase_facts[g][e] * DW_facts[g][e] * translation_phase_facts[r][s];
			}
			sum += t * asym_atoms[g].sym_fact;
		}
		scatter_data.F_calc[r] = sum;
	}
	sc.lap("F assembly");
}

vec2& structure_factors::grid_rho(const dMatrix2& D)
{
	const int ng = static_cast<int>(XG.blocks.size()), nc = static_cast<int>(XG.inversion_link.size());
	const bool fp32 = XG.fp32;
	std::vector<std::pair<int, int>> list;
	stage_clock sc;
	for (int g = 0; g < ng; g++)
		for (int b = 0; b < static_cast<int>(XG.blocks[g].size()); b++) list.emplace_back(g, b);
	const int nb = static_cast<int>(list.size()), nmo = static_cast<int>(D.extent(0));
	//NOSPHERA2_XCW_GRID_DTOL: per atom bound on the |df_g| the blocks keeping their rho may carry in a tracked SCF, 0 (off)
	//by default; NOSPHERA2_XCW_GRID_FULL: every how many tracked calls every block is integrated. WIP, see XG in structure_factors.h
	const char* dt = tuning("NOSPHERA2_XCW_GRID_DTOL"), * fe = tuning("NOSPHERA2_XCW_GRID_FULL");
	const double dtol = dt ? std::atof(dt) : 0.0;
	const int full = fe ? std::max(1, std::atoi(fe)) : 8;
	const bool fresh = static_cast<int>(XG.absS.size()) != nb || static_cast<int>(XG.D_last.extent(0)) != nmo;
	//rho itself with the integration weights alone when the shares follow it
	const vec2& wr = XG.ws ? XG.w0 : XG.w;
	if (fresh) {
		XG.absS.assign(nb, std::vector<float>());
		XG.drift.assign(nb, 0.0);
		XG.rho_last.resize(ng);
		XG.m2.resize(ng);
		for (int g = 0; g < ng; g++) {
			XG.rho_last[g].assign(XG.w[g].size(), 0.0);
			XG.m2[g].assign(XG.w[g].size(), 0.0);
		}
#pragma omp parallel for schedule(dynamic)
		for (int i = 0; i < nb; i++) {
			const GridBlock& b = XG.blocks[list[i].first][list[i].second];
			const int na = static_cast<int>(b.active_aos.size()), np = b.point_count;
			const double* w = wr[list[i].first].data() + b.point_start;
			double* m = XG.m2[list[i].first].data() + b.point_start;
			vec A(static_cast<size_t>(na) * na, 0.0), x(na);
			for (int p = 0; p < np; p++) {
				for (int ii = 0; ii < na; ii++) {
					x[ii] = std::abs(b.ao_values[static_cast<size_t>(ii) * np + p]);
					m[p] = std::max(m[p], x[ii] * x[ii]);
				}
				for (int ii = 0; ii < na; ii++)
					for (int jj = ii; jj < na; jj++) A[static_cast<size_t>(ii) * na + jj] += w[p] * x[ii] * x[jj];
			}
			XG.absS[i].assign(A.begin(), A.end());
		}
	}
	vec2& rho = XG.rho_last;
	if (XG.track) XG.f_calls++;
	const bool inc = XG.track && !fresh && dtol > 0 && !XG.on_device && !XR.on && XG.fb && XG.f_calls % full != 0
		&& XG.sfc_last.size() == static_cast<size_t>(ng) * nc;
	XG.todo_b.assign(nb, 1);
	vec dd(nb, 0.0);
	if (inc) {
		//Sum_p |w drho| <= 2 Sum_munu |dD_munu| A_munu over the pairs the block integrates
#pragma omp parallel for schedule(dynamic)
		for (int i = 0; i < nb; i++) {
			const GridBlock& b = XG.blocks[list[i].first][list[i].second];
			const int na = static_cast<int>(b.active_aos.size());
			const int* a = b.active_aos.data();
			const float* A = XG.absS[i].data();
			double s = 0;
			for (int ii = 0; ii < na; ii++) {
				s += std::abs(D(a[ii], a[ii]) - XG.D_last(a[ii], a[ii])) * A[static_cast<size_t>(ii) * na + ii];
				for (int jj = ii + 1; jj < na; jj++)
					if (!XG.skip[a[ii]][a[jj]]) s += 2.0 * std::abs(D(a[ii], a[jj]) - XG.D_last(a[ii], a[jj])) * A[static_cast<size_t>(ii) * na + jj];
			}
			dd[i] = XG.drift[i] + 2.0 * s;
		}
		//per atom the smallest bounds kept while their sum stays within dtol
		ivec first(ng + 1, 0);
		for (int i = 0; i < nb; i++) first[list[i].first + 1] = i + 1;
		for (int g = 0; g < ng; g++) {
			if (first[g + 1] < first[g]) first[g + 1] = first[g];
			ivec ord;
			for (int i = first[g]; i < first[g + 1]; i++) ord.push_back(i);
			std::sort(ord.begin(), ord.end(), [&](const int x, const int y) { return dd[x] < dd[y]; });
			double s = 0;
			for (int k = 0; k < static_cast<int>(ord.size()) && s + dd[ord[k]] < dtol; k++) {
				s += dd[ord[k]];
				XG.todo_b[ord[k]] = 0;
			}
		}
	}
	XG.todo.assign(ng, XG.refresh ? 1 : 0);
	for (int i = 0; i < nb; i++)
		if (XG.todo_b[i]) XG.todo[list[i].first] = 1;
	const int kept = nb - static_cast<int>(std::count(XG.todo_b.begin(), XG.todo_b.end(), 1));
	if (static_cast<int>(XG.D_last.extent(0)) != nmo) XG.D_last = dMatrix2(nmo, nmo);
	for (int i = 0; i < nmo; i++)
		for (int j = 0; j < nmo; j++) XG.D_last(i, j) = D(i, j);
	sc.lap("F change test");
	bool host = true;
#ifdef NOSPHERA2_USE_GPU
	//GPU: rho of every block from D by the device's GEMMs, the same values as the loop below
	if (XG.on_device) {
		vec Dh(static_cast<size_t>(nmo) * nmo), r(XG.gpu_off[ng]);
		for (int i = 0; i < nmo; i++)
			for (int j = 0; j < nmo; j++) Dh[static_cast<size_t>(i) * nmo + j] = D(i, j);
		err_checkf(xcw_grid_gpu_density(Dh.data(), r.data()), "XCW grid density on the device failed", std::cout);
		for (int g = 0; g < ng; g++) std::copy(r.begin() + XG.gpu_off[g], r.begin() + XG.gpu_off[g + 1], rho[g].begin());
		host = false;
	}
#endif
	//w_p rho(p) = 2 w_p Sum_munu D chi_mu chi_nu with D restricted to the block's AOs and the
	//screened pairs zeroed
#pragma omp parallel
	{
		const block_thread bt(fp32);
		vec Dd, Td;
		std::vector<float> Df, Tf;
#pragma omp for schedule(dynamic)
		for (int i = 0; i < nb; i++) {
			XG.drift[i] = XG.todo_b[i] ? 0.0 : dd[i];
			if (!host || !XG.todo_b[i]) continue;
			const int g = list[i].first;
			const GridBlock& b = XG.blocks[g][list[i].second];
			const int na = static_cast<int>(b.active_aos.size()), np = b.point_count;
			const int* a = b.active_aos.data();
			double* r = rho[g].data() + b.point_start;
			std::fill(r, r + np, 0.0);
			auto run = [&](const auto* X, auto& Db, auto& T) {
				using F = std::remove_reference_t<decltype(Db[0])>;
				Db.assign(static_cast<size_t>(na) * na, F(0));
				for (int ii = 0; ii < na; ii++) {
					Db[static_cast<size_t>(ii) * na + ii] = static_cast<F>(0.5 * D(a[ii], a[ii]));
					for (int jj = ii + 1; jj < na; jj++)
						if (!XG.skip[a[ii]][a[jj]]) Db[static_cast<size_t>(ii) * na + jj] = static_cast<F>(D(a[ii], a[jj]));
				}
				T.assign(X, X + static_cast<size_t>(na) * np);
				block_trmm(na, np, Db.data(), T.data());
				for (int ii = 0; ii < na; ii++) {
					const auto* x = X + static_cast<size_t>(ii) * np;
					const auto* t = T.data() + static_cast<size_t>(ii) * np;
					for (int p = 0; p < np; p++) r[p] += static_cast<double>(x[p]) * t[p];
				}
			};
			if (fp32) run(b.ao_values_f.data(), Df, Tf); else run(b.ao_values.data(), Dd, Td);
			const double* w = wr[g].data() + b.point_start;
			for (int p = 0; p < np; p++) r[p] *= 2.0 * w[p];
		}
	}
	if (sc.on && inc) std::cout << "XCW grid F kept " << kept << " of " << nb << " blocks, " << ng - std::count(XG.todo.begin(), XG.todo.end(), 1)
		<< " of " << ng << " atoms, bound " << *std::min_element(dd.begin(), dd.end()) << " .. " << *std::max_element(dd.begin(), dd.end()) << "\n";
	sc.lap("F density");
	if (!XG.ws) return rho;
	if (XG.refresh) {
		update_grid_weights(rho, D);
		XG.refresh = false;
		sc.lap("F shares");
	}
#pragma omp parallel for schedule(dynamic)
	for (int g = 0; g < ng; g++) {
		XG.rho_s[g].resize(rho[g].size());
		for (int p = 0; p < static_cast<int>(rho[g].size()); p++) XG.rho_s[g][p] = rho[g][p] * XG.w[g][p] / XG.w0[g][p];
	}
	return XG.rho_s;
}

cvec structure_factors::grid_sfc(const dMatrix2& D)
{
	if (XR.on)
		return ri_sfc(D);
	const int ng = static_cast<int>(XG.blocks.size()), nc = static_cast<int>(XG.inversion_link.size());
	const vec2& rho = grid_rho(D);
	stage_clock sc;
	//The transform of rho: Fourier-Bessel when planned, else the direct sum over points x cleaned
	//entries (P * nc sincos), the exact reference; the atoms grid_rho kept keep their last transform
	const bool part = std::count(XG.todo.begin(), XG.todo.end(), 1) < ng;
	cvec sfc = part ? XG.sfc_last : cvec(static_cast<size_t>(ng) * nc);
	if (XG.fb) XG.fb->forward(rho, sfc, part ? &XG.todo : nullptr);
	else {
		vec2 kc(3, vec(nc));
		for (int c = 0; c < nc; c++)
			for (int x = 0; x < 3; x++) kc[x][c] = k_pt[x][XG.inversion_link[c][0]];
		sfc = grid_sf_at(kc);
	}
	XG.sfc_last = sfc;
	sc.lap("F transform");
	return sfc;
}

cvec structure_factors::grid_sf_at(const vec2& k)
{
	const int ng = model_data.ncen, n = static_cast<int>(k[0].size());
	cvec sf(static_cast<size_t>(ng) * n);
	if (XR.on) {
		for (int g = 0; g < ng; g++) {
			std::vector<cvec> F;
			ri_kernels(k[0], k[1], k[2], F, g);
			if (F[g].empty()) continue;
			const int p0 = XR.atom_start[g], np = XR.atom_start[g + 1] - p0;
#pragma omp parallel for
			for (int i = 0; i < n; i++) {
				cdouble s = 0;
				for (int j = 0; j < np; j++) s += F[g][static_cast<size_t>(j) * n + i] * XR.c[p0 + j];
				sf[static_cast<size_t>(g) * n + i] = s;
			}
		}
		return sf;
	}
	const vec2& rho = XG.ws ? XG.rho_s : XG.rho_last;
	if (XG.fb) {
		ivec n0;
		vec wt, Ye, Yo;
		XG.fb->place(k[0], k[1], k[2], n0, wt, Ye, Yo);
		XG.fb->sum(XG.fb->radial(rho), n0, wt, Ye, Yo, sf);
		return sf;
	}
#pragma omp parallel for schedule(dynamic)
	for (int i = 0; i < n; i++)
		for (int g = 0; g < ng; g++) {
			if (asym_atoms[g].sym_fact == 0.0) continue;
			const double* x = XG.d1[g].data(), * y = XG.d2[g].data(), * z = XG.d3[g].data(), * r = rho[g].data();
			double sr = 0, si = 0;
			for (size_t p = 0; p < rho[g].size(); p++) {
				if (r[p] == 0.0) continue;
				const double ang = k[0][i] * x[p] + k[1][i] * y[p] + k[2][i] * z[p];
				sr += r[p] * std::cos(ang);
				si += r[p] * std::sin(ang);
			}
			sf[static_cast<size_t>(g) * n + i] = cdouble(sr, si);
		}
	return sf;
}

void structure_factors::grid_contract(dMatrix2& out, const cvec& pre, const double tol)
{
	const int nmo = model_data.nmo, ng = static_cast<int>(XG.blocks.size()), nc = static_cast<int>(XG.inversion_link.size());
	const bool fp32 = XG.fp32;
	la::set_zero(out, nmo, nmo);
	stage_clock sc;
	//Transpose of grid_F's assembly: A(e) = Sum_{r,s -> e} pre_r t_rs, then per atom the factor
	//of e, an inverse entry's conjugate folded onto its cleaned one
	cvec A(model_data.nr_enlarged, cdouble(0, 0));
	for (int r = 0; r < model_data.nr; r++) {
		if (pre[r] == cdouble(0, 0)) continue;
		for (int s = 0; s < static_cast<int>(XG.lookup[r].size()); s++)
			A[XG.lookup[r][s]] += pre[r] * translation_phase_facts[r][s];
	}
	cvec H(static_cast<size_t>(ng) * nc, cdouble(0, 0));
#pragma omp parallel for
	for (int g = 0; g < ng; g++)
		for (int e = 0; e < model_data.nr_enlarged && asym_atoms[g].sym_fact != 0.0; e++) {
			if (A[e] == cdouble(0, 0)) continue;
			const cdouble G = A[e] * phase_facts[g][e] * DW_facts[g][e] * asym_atoms[g].sym_fact;
			H[static_cast<size_t>(g) * nc + XG.clean_of[e]] += XG.is_inverse[e] ? std::conj(G) : G;
		}
	sc.lap("P assembly");
	if (XR.on) {
		ri_contract(H, out);
		return;
	}
	//V(p) = w_p Re Sum_c H(c) exp(i k_c d_p), the transpose of the direct sum
	vec kx(nc), ky(nc), kz(nc);
	for (int c = 0; c < nc; c++) {
		const int idx = XG.inversion_link[c][0];
		kx[c] = k_pt[0][idx]; ky[c] = k_pt[1][idx]; kz[c] = k_pt[2][idx];
	}
	vec2 V(ng);
	if (XG.fb) {
		for (int g = 0; g < ng; g++) V[g].assign(XG.w[g].size(), 0.0);
		XG.fb->adjoint(H, V);
		for (int g = 0; g < ng; g++)
			for (size_t p = 0; p < V[g].size(); p++) V[g][p] *= XG.w[g][p];
	}
	else
	for (int g = 0; g < ng; g++) {
		V[g].assign(XG.w[g].size(), 0.0);
		if (asym_atoms[g].sym_fact == 0.0) continue;
		const cdouble* h = H.data() + static_cast<size_t>(g) * nc;
#pragma omp parallel for schedule(static)
		for (int p = 0; p < static_cast<int>(V[g].size()); p++) {
			const double x = XG.d1[g][p], y = XG.d2[g][p], z = XG.d3[g][p];
			double v = 0;
			for (int c = 0; c < nc; c++) {
				if (h[c] == cdouble(0, 0)) continue;
				const double ang = kx[c] * x + ky[c] * y + kz[c] * z;
				v += h[c].real() * std::cos(ang) - h[c].imag() * std::sin(ang);
			}
			V[g][p] = XG.w[g][p] * v;
		}
	}
	sc.lap("P transform");
	//tol > 0: out = P_last + the blocks' parts of V - V_app, a block whose |dout| <= Sum_p |V_p - V_app,p| m2_p can reach
	//fits in tol keeping its part; the smallest kept first
	const char* fe = tuning("NOSPHERA2_XCW_GRID_FULL");
	const int full = fe ? std::max(1, std::atoi(fe)) : 8;
	if (tol > 0) XG.p_calls++;
	const bool inc = tol > 0 && !XG.on_device && static_cast<int>(XG.P_last.extent(0)) == nmo && static_cast<int>(XG.V_app.size()) == ng
		&& static_cast<int>(XG.m2.size()) == ng && XG.p_calls % full != 0;
	if (!inc) {
		grid_apply_V(V, out);
		if (tol > 0) {
			XG.P_last = out;
			XG.V_app = V;
		}
		return;
	}
	std::vector<std::pair<int, int>> list;
	for (int g = 0; g < ng; g++)
		for (int b = 0; b < static_cast<int>(XG.blocks[g].size()); b++) list.emplace_back(g, b);
	const int nb = static_cast<int>(list.size());
	vec dd(nb);
#pragma omp parallel for schedule(dynamic)
	for (int i = 0; i < nb; i++) {
		const GridBlock& b = XG.blocks[list[i].first][list[i].second];
		const double* v = V[list[i].first].data() + b.point_start, * va = XG.V_app[list[i].first].data() + b.point_start, * m = XG.m2[list[i].first].data() + b.point_start;
		double s = 0;
		for (int p = 0; p < b.point_count; p++) s += std::abs(v[p] - va[p]) * m[p];
		dd[i] = s;
	}
	ivec ord(nb);
	for (int i = 0; i < nb; i++) ord[i] = i;
	std::sort(ord.begin(), ord.end(), [&](const int x, const int y) { return dd[x] < dd[y]; });
	std::vector<char> todo(nb, 1);
	double s = 0;
	for (int k = 0; k < nb && s + dd[ord[k]] < tol; k++) {
		s += dd[ord[k]];
		todo[ord[k]] = 0;
	}
	for (int i = 0; i < nb; i++) {
		const GridBlock& b = XG.blocks[list[i].first][list[i].second];
		double* v = V[list[i].first].data() + b.point_start, * va = XG.V_app[list[i].first].data() + b.point_start;
		for (int p = 0; p < b.point_count; p++) {
			const double d = todo[i] ? v[p] - va[p] : 0.0;
			if (todo[i]) va[p] = v[p];
			v[p] = d;
		}
	}
	if (sc.on) std::cout << "XCW grid P kept " << nb - std::count(todo.begin(), todo.end(), 1) << " of " << nb << " blocks, bound "
		<< dd[ord[0]] << " .. " << dd[ord[nb - 1]] << ", tol " << tol << "\n";
	grid_apply_V(V, out, &todo);
	la::add_to(out, XG.P_last);
	XG.P_last = out;
}

void structure_factors::check_adjoint()
{
	std::mt19937 gen(7);
	std::uniform_real_distribution<double> u(-1.0, 1.0);
	const int n = model_data.nmo;
	dMatrix2 D(n, n);
	for (int i = 0; i < n; i++)
		for (int j = i; j < n; j++) D(i, j) = D(j, i) = u(gen);
	cvec pre(model_data.nr);
	for (cdouble& p : pre) p = cdouble(u(gen), u(gen));
	const cvec F = scatter_data.F_calc;
	//fixed RI targets are F's constant part like the anomalous one, so they are left out as in a response
	XR.response = true;
	grid_F(D);
	XR.response = false;
	dMatrix2 P;
	grid_contract(P, pre);
	double l1 = 0, l2 = 0;
	for (int r = 0; r < model_data.nr; r++) l1 += std::real(pre[r] * (scatter_data.F_calc[r] - scatter_data.anom_correction[r]));
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) l2 += 2.0 * D(i, j) * P(i, j);
	scatter_data.F_calc = F;
	std::cout << "XCW adjoint check (" << (XR.on ? "ri" : "grid") << "): " << std::scientific << std::setprecision(3) << std::abs(l1 - l2) / std::abs(l1) << std::defaultfloat << std::endl;
}

void structure_factors::grid_apply_V(const vec2& V, dMatrix2& out, const std::vector<char>* todo)
{
	const int nmo = model_data.nmo, ng = static_cast<int>(XG.blocks.size());
	const bool fp32 = XG.fp32;
	stage_clock sc;
#ifdef NOSPHERA2_USE_GPU
	//GPU: the transposed chain, the potential of every block contracted into out on the device
	if (XG.on_device) {
		vec Vh(XG.gpu_off[ng]);
		for (int g = 0; g < ng; g++) std::copy(V[g].begin(), V[g].end(), Vh.begin() + XG.gpu_off[g]);
		err_checkf(xcw_grid_gpu_contract(Vh.data(), out.data()), "XCW grid contraction on the device failed", std::cout);
		//the row-major upper triangle, mirrored below
		for (int mu = 0; mu < nmo; mu++)
			for (int nu = mu + 1; nu < nmo; nu++) out(nu, mu) = out(mu, nu);
		sc.lap("P blocks");
		return;
	}
#endif
	//out(mu, nu) = Sum_p chi_mu V chi_nu over the blocks both are active on, screened pairs left out.
	//Blocks dealt round-robin in fours and the thread partials merged in thread order: the same sum under any load
	std::vector<std::pair<int, int>> list;
	for (int g = 0, nl = 0; g < ng; g++) {
		for (int b = 0; b < static_cast<int>(XG.blocks[g].size()); b++)
			if (!todo || (*todo)[nl + b]) list.emplace_back(g, b);
		nl += static_cast<int>(XG.blocks[g].size());
	}
	std::vector<dMatrix2> parts(omp_get_max_threads());
#pragma omp parallel
	{
		const block_thread bt(fp32);
		dMatrix2 local(nmo, nmo);
		vec Yd, Sd;
		std::vector<float> Yf, Sf;
#pragma omp for schedule(static, 4)
		for (int i = 0; i < static_cast<int>(list.size()); i++) {
			const int g = list[i].first;
			const GridBlock& b = XG.blocks[g][list[i].second];
			const int na = static_cast<int>(b.active_aos.size()), np = b.point_count;
			const int* a = b.active_aos.data();
			const double* v = V[g].data() + b.point_start;
			auto run = [&](const auto* X, auto& Y, auto& S) {
				using F = std::remove_reference_t<decltype(Y[0])>;
				Y.resize(static_cast<size_t>(na) * np);
				S.resize(static_cast<size_t>(na) * na);
				for (int ii = 0; ii < na; ii++)
					for (int p = 0; p < np; p++)
						Y[static_cast<size_t>(ii) * np + p] = X[static_cast<size_t>(ii) * np + p] * static_cast<F>(v[p]);
				block_abt(na, np, X, Y.data(), S.data());
				for (int ii = 0; ii < na; ii++)
					for (int jj = ii; jj < na; jj++)
						if (jj == ii || !XG.skip[a[ii]][a[jj]]) local(a[ii], a[jj]) += static_cast<double>(S[static_cast<size_t>(ii) * na + jj]);
			};
			if (fp32) run(b.ao_values_f.data(), Yf, Sf); else run(b.ao_values.data(), Yd, Sd);
		}
		parts[omp_get_thread_num()] = std::move(local);
	}
	for (const dMatrix2& m : parts)
		if (m.size() != 0) la::add_to(out, m);
	for (int mu = 0; mu < nmo; mu++)
		for (int nu = mu + 1; nu < nmo; nu++) out(nu, mu) = out(mu, nu);
	sc.lap("P blocks");
}

bool structure_factors::hold_grid_gpu()
{
	XG.on_device = false;
#ifdef NOSPHERA2_USE_GPU
	//GPU: uploads the AO values of every block; without a device the grid stays on the host
	const int nmo = model_data.nmo, ng = static_cast<int>(XG.blocks.size());
	XG.gpu_off.assign(ng + 1, 0);
	for (int g = 0; g < ng; g++) XG.gpu_off[g + 1] = XG.gpu_off[g] + static_cast<int>(XG.w[g].size());
	ivec na, np, pt, ao_off, aos;
	std::vector<long long> x_off;
	std::vector<float> X;
	vec w;
	for (int g = 0; g < ng; g++) {
		w.insert(w.end(), (XG.ws ? XG.w0 : XG.w)[g].begin(), (XG.ws ? XG.w0 : XG.w)[g].end());
		for (const GridBlock& b : XG.blocks[g]) {
			na.push_back(static_cast<int>(b.active_aos.size())); np.push_back(b.point_count);
			pt.push_back(XG.gpu_off[g] + b.point_start);
			ao_off.push_back(static_cast<int>(aos.size())); aos.insert(aos.end(), b.active_aos.begin(), b.active_aos.end());
			x_off.push_back(static_cast<long long>(X.size()));
			if (!b.ao_values_f.empty()) X.insert(X.end(), b.ao_values_f.begin(), b.ao_values_f.end());
			else X.insert(X.end(), b.ao_values.begin(), b.ao_values.end());
		}
	}
	std::vector<unsigned char> keep(static_cast<size_t>(nmo) * nmo, 0);
	for (int i = 0; i < nmo; i++)
		for (int j = i; j < nmo; j++) keep[static_cast<size_t>(i) * nmo + j] = j == i || !XG.skip[i][j];
	XG.on_device = !na.empty() && xcw_grid_gpu_hold(nmo, static_cast<int>(na.size()), na.data(), np.data(), pt.data(), ao_off.data(), aos.data(),
		x_off.data(), X.data(), static_cast<long long>(X.size()), keep.data(), w.data(), XG.gpu_off[ng]);
#endif
	return XG.on_device;
}
