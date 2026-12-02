#include "pch.h"
#include "constants.h"
#include "gto_integrals.h"
#include "tuning.h"
#include <bite/engine.hpp>
#include <bite/grid.hpp>

bite::Basis bite_basis(const Int_Params& params, const bool spherical) {
	const ivec atm = params.get_atm(), bas = params.get_bas();
	const vec env = params.get_env();
	const int nbas = static_cast<int>(params.get_nbas());
	std::vector<bite::Shell> shells(nbas);
	for (int i = 0; i < nbas; i++) {
		const int* b = &bas[i * BAS_SLOTS];
		bite::Shell& s = shells[i];
		s.l = b[ANG_OF];
		s.ncontr = b[NCTR_OF];
		s.atom = b[ATOM_OF];
		const double* xyz = env.data() + atm[ATM_SLOTS * b[ATOM_OF] + PTR_COORD];
		s.center = { xyz[0], xyz[1], xyz[2] };
		s.exponents.assign(env.data() + b[PTR_EXP], env.data() + b[PTR_EXP] + b[NPRIM_OF]);
		s.coefficients.assign(env.data() + b[PTR_COEFF], env.data() + b[PTR_COEFF] + b[NPRIM_OF] * b[NCTR_OF]);
		//libcint multiplies cartesian s and p shells by the factor its cart2sph leaves out
		if (!spherical && s.l < 2)
			for (double& c : s.coefficients) c *= s.l == 0 ? 0.282094791773878143 : 0.488602511902919921;
	}
	return bite::Basis(std::move(shells), spherical ? bite::Angular::Spherical : bite::Angular::Cartesian, bite::Normalization::Raw);
}

ivec shell_offsets(const Int_Params& params, const bool spherical) {
	const ivec bas = params.get_bas();
	const int nbas = static_cast<int>(params.get_nbas());
	ivec loc(nbas + 1, 0);
	for (int i = 0; i < nbas; i++) {
		const int l = bas[i * BAS_SLOTS + ANG_OF];
		loc[i + 1] = loc[i] + bas[i * BAS_SLOTS + NCTR_OF] * (spherical ? 2 * l + 1 : (l + 1) * (l + 2) / 2);
	}
	return loc;
}

void compute2C(const Int2C op, const Int_Params& params, vec& ret, const int split) {
	const bool sph = op != Int2C::Overlap_CRT && op != Int2C::Coulomb_CRT;
	const bite::Basis basis = bite_basis(params, sph);
	const ivec loc = shell_offsets(params, sph);
	const int nbas = static_cast<int>(basis.nshell()), i1 = split > 0 ? split : nbas, comp = op == Int2C::Dipole_SPH ? 3 : 1;
	const size_t ni = loc[i1], nj = loc[nbas] - loc[split], nn = ni * nj;
	ret.assign(comp * nn, 0.0);
	//every operator here is symmetric, so the full matrix takes the shell triangle and mirrors it
	const bool sym = split == 0;
#pragma omp parallel
	{
		bite::Engine e(sph ? bite::Angular::Spherical : bite::Angular::Cartesian);
#pragma omp for schedule(dynamic, 4)
		for (int i = 0; i < i1; i++)
			for (int j = sym ? i : split; j < nbas; j++) {
				const bite::ShellView a = basis.shell(i), b = basis.shell(j);
				const std::span<const double> blk = op == Int2C::Dipole_SPH ? e.multipole(a, b, { 0.0, 0.0, 0.0 }, 1)
					: op == Int2C::Coulomb_SPH || op == Int2C::Coulomb_CRT ? e.coulomb(a, b) : e.overlap(a, b);
				for (int x = 0; x < comp; x++)
					for (int p = 0; p < a.nfunc; p++)
						for (int q = 0; q < b.nfunc; q++) {
							const double v = blk[(static_cast<size_t>(x) * a.nfunc + p) * b.nfunc + q];
							const size_t r = loc[i] + p, s = loc[j] - loc[split] + q;
							ret[x * nn + r + ni * s] = v;
							if (sym) ret[x * nn + s + ni * r] = v;
						}
			}
	}
}

//d^t/dX^t d^u/dY^u d^v/dZ^v 1/|D| for t+u+v <= L into R[(t S + u) S + v]: McMurchie-Davidson with the Boys function of an
//infinite exponent, R^(n)_000 = (1/D d/dD)^n 1/D = (-1)^n (2n-1)!!/D^(2n+1), R^(n)_(t+1)uv = t R^(n+1)_(t-1)uv + X R^(n+1)_tuv.
//The levels n alternate between R and the scratch T, so n = 0 lands in R
static void inverse_r_derivatives(const int L, const int S, const double* D, double* R, double* T) {
	const double r2 = D[0] * D[0] + D[1] * D[1] + D[2] * D[2];
	double g[64];
	g[0] = 1.0 / std::sqrt(r2);
	for (int n = 0; n < L; n++) g[n + 1] = -(2 * n + 1) * g[n] / r2;
	const int S2 = S * S;
	for (int n = L; n >= 0; n--) {
		double* cur = (n & 1) ? T : R;
		const double* prev = (n & 1) ? R : T;
		cur[0] = g[n];
		for (int s = 1; s <= L - n; s++)
			for (int t = s; t >= 0; t--)
				for (int u = s - t; u >= 0; u--) {
					const int v = s - t - u, i = (t * S + u) * S + v;
					if (t > 0) cur[i] = D[0] * prev[i - S2] + (t > 1 ? (t - 1) * prev[i - 2 * S2] : 0.0);
					else if (u > 0) cur[i] = D[1] * prev[i - S] + (u > 1 ? (u - 1) * prev[i - 2 * S] : 0.0);
					else cur[i] = D[2] * prev[i - 1] + (v > 1 ? (v - 1) * prev[i - 2] : 0.0);
				}
	}
}

//rho_P = sum_ab w D_ab (ab|P) over orbital shell pairs a >= b (w = 2 off the diagonal), one shell triplet at a time,
//skipped when w max|D_ab| Q_ab Q_P sigma_P < thr. sigma_p = max_A |(J^-1 n_A)_p| is the population a unit error in
//rho_p moves onto atom A, so thr is in electrons; without sigma nothing is screened. The overlap metric has no Schwarz
//bound (it would need a four-centre overlap) and no far field.
void computeRho(const Int3C op, const Int_Params& orb, const Int_Params& aux, const dMatrix2& dm, vec& rho, const vec* sensitivity) {
	const bool sph = op != Int3C::Coulomb_CRT, coulomb = op != Int3C::Overlap_SPH;
	const bite::Angular ang = sph ? bite::Angular::Spherical : bite::Angular::Cartesian;
	const bite::Basis ob = bite_basis(orb, sph), xb = bite_basis(aux, sph);
	const ivec obas = orb.get_bas(), xbas = aux.get_bas(), xatm = aux.get_atm();
	const vec oenv = orb.get_env(), xenv = aux.get_env();
	const ivec oatm = orb.get_atm();
	const int nQM = static_cast<int>(ob.nshell()), nAux = static_cast<int>(xb.nshell()), nat = static_cast<int>(aux.get_natoms());
	const ivec oloc = shell_offsets(orb, sph), xloc = shell_offsets(aux, sph);
	const int naux = xloc[nAux];
	rho.assign(naux, 0.0);
	double thr = constants::ri_screen_threshold;
	if (const char* e = tuning("NOS_RI_SCREEN")) thr = std::atof(e);
	const bool bound = coulomb && thr > 0.0 && sensitivity != nullptr;
	int dmax_orb = 0;
	for (int s = 0; s < nQM; s++) dmax_orb = std::max(dmax_orb, oloc[s + 1] - oloc[s]);
	//Far field: once every orbital primitive pair (exponent p, centre P_k) overlaps an aux shell on atom C by less than
	//erfc(x) < eps, x^2 = pq/(p+q) |P_k - C|^2 with q the shell's most diffuse exponent, the shell R(r) S_lm(r) (S_lm = r^l Y_lm)
	//acts as the point multipole 4pi/(2l+1) M Y_lm/r_C^(l+1), M = sum_i c_i int r^(2l+2) e^(-q_i r^2) dr, and a Gaussian
	//e^(-p|r-P|^2) sees that harmonic potential only at its centre, times (pi/p)^(3/2). With Hobson's
	//Y_lm/r^(l+1) = (-1)^l/(2l-1)!! S_lm(grad) 1/r and the pair density in Hermite Gaussians (McMurchie-Davidson,
	//sum_k sum_tuv h^k_tuv d^tuv/dP^tuv e^(-p_k|r-P_k|^2)), (ab|P_m) = M_P U_lm with
	//U_lm = 4pi/(2l+1) (-1)^l/(2l-1)!! sum_k (pi/p_k)^(3/2) sum_tuv h^k_tuv S_lm(grad) d^tuv/dD^tuv 1/|D|, D = P_k - C,
	//one sum per orbital pair and aux atom for every l on it.
	double far_eps = constants::ri_far_erfc;
	if (const char* e = tuning("NOS_RI_FAR")) far_eps = std::atof(e);
	bool use_far = coulomb && sph && far_eps > 0.0;
	double X2 = 0.0;
	vec mom(nAux, 0.0), qmin(nAux, 0.0);
	ivec far_l(nAux, -1), lmax_at(nat, -1); //far_l: -1 = never far (general contraction)
	int maxprim = 1, lorb = 0, laux = 0;
	for (int s = 0; s < nQM; s++) {
		const int* sh = &obas[s * BAS_SLOTS];
		use_far = use_far && sh[NCTR_OF] == 1; //the Hermite expansion takes one contraction per orbital shell
		maxprim = std::max(maxprim, sh[NPRIM_OF]);
		lorb = std::max(lorb, sh[ANG_OF]);
	}
	if (use_far) {
		double lo = 0.0, hi = 30.0; //erfc(X) = eps
		for (int it = 0; it < 100; it++) {
			const double mid = 0.5 * (lo + hi);
			(std::erfc(mid) > far_eps ? lo : hi) = mid;
		}
		X2 = hi * hi;
		for (int P = 0; P < nAux; P++) {
			const int* sh = &xbas[P * BAS_SLOTS];
			if (sh[NCTR_OF] != 1) continue;
			const double *ex = xenv.data() + sh[PTR_EXP], *co = xenv.data() + sh[PTR_COEFF];
			const int l = sh[ANG_OF];
			qmin[P] = *std::min_element(ex, ex + sh[NPRIM_OF]);
			for (int i = 0; i < sh[NPRIM_OF]; i++) mom[P] += co[i] * std::tgamma(l + 1.5) / (2.0 * std::pow(ex[i], l + 1.5));
			far_l[P] = l;
			lmax_at[sh[ATOM_OF]] = std::max(lmax_at[sh[ATOM_OF]], l);
			laux = std::max(laux, l);
		}
	}
	//Hermite/Cartesian triples (t,u,v) by total degree, libcint's Cartesian order within a degree, so degree l starts at
	//nh(l - 1); hoff is a triple's offset in a dense hs^3 array, where offsets add like the triples, and hidx maps back
	const int hs = 2 * lorb + laux + 1;
	auto nh = [](const int n) { return (n + 1) * (n + 2) * (n + 3) / 6; };
	ivec hoff, htuv, hidx;
	std::vector<vec> c2s(std::max(lorb, laux) + 1); //S_lm = sum_x c2s[l][x (2l+1) + m] x^lx y^ly z^lz, s/p factors included
	vec pref(laux + 1);
	if (use_far) {
		hidx.assign(static_cast<size_t>(hs) * hs * hs, -1);
		for (int s = 0; s < hs; s++)
			for (int t = s; t >= 0; t--)
				for (int u = s - t; u >= 0; u--) {
					const int o = (t * hs + u) * hs + s - t - u;
					hidx[o] = static_cast<int>(hoff.size());
					hoff.push_back(o);
					htuv.insert(htuv.end(), { t, u, s - t - u });
				}
		for (int l = 0; l < static_cast<int>(c2s.size()); l++) {
			dMatrix2 m = cart2sph(l, false);
			const int ns = 2 * l + 1;
			c2s[l].resize(static_cast<size_t>(nh(l) - nh(l - 1)) * ns);
			for (int x = 0; x < nh(l) - nh(l - 1); x++)
				for (int j = 0; j < ns; j++) c2s[l][x * ns + j] = m(x, j);
		}
		double dfact = 1.0; //(2l-1)!!
		for (int l = 0; l <= laux; l++) {
			pref[l] = constants::FOUR_PI / (2 * l + 1) * (l % 2 ? -1.0 : 1.0) / dfact;
			dfact *= 2 * l + 1;
		}
	}
	//Q_P = sqrt(max_p (p|p)) max_p sigma_p per aux shell
	vec qaux(nAux, 1.0);
	double qaux_max = 1.0;
	if (bound) {
		bite::Engine e(ang);
		qaux_max = 0.0;
		for (int P = 0; P < nAux; P++) {
			const bite::ShellView s = xb.shell(P);
			const std::span<const double> blk = e.coulomb(s, s);
			double m = 0.0, g = 0.0;
			for (int f = 0; f < s.nfunc; f++) m = std::max(m, std::abs(blk[static_cast<size_t>(f) * s.nfunc + f]));
			for (int f = 0; f < s.nfunc; f++) g = std::max(g, std::abs((*sensitivity)[xloc[P] + f]));
			qaux[P] = std::sqrt(m) * g;
			qaux_max = std::max(qaux_max, qaux[P]);
		}
	}
	//Every shell a sums into its own vector, added to rho in a fixed order once all before it are done: the
	//ill-conditioned metric turns summation-order noise into tsc noise, so rho must not depend on the thread schedule
	std::vector<vec> part(nQM);
	int merged = 0;
	long long done = 0, nfar = 0, nsum = 0;
	const double far_lnk = use_far ? -std::log(far_eps) : 0.0;
	{ //the bar ends its line when it goes out of scope, before the summary below
		ProgressBar pb(nQM, 60, "#", " ", "Calculating Eri3c Matrix");
#pragma omp parallel reduction(+:done, nfar, nsum)
		{
			bite::Engine e(ang);
			vec dblk(static_cast<size_t>(dmax_orb) * dmax_orb);
			//far field per thread: primitive pairs {p, P_k, c_a c_b e^(-ab/p AB^2) (pi/p)^(3/2)} of the current a, b, their
			//Hermite coefficients h^k (one summed set when a and b share an atom: every P_k is that atom), the Cartesian
			//density block, E^ij_t per axis, d^tuv 1/|D| and its scratch, and G_xyz / U_lm of the last aux atom
			const int ncart = nh(lorb) - nh(lorb - 1), ne = (lorb + 1) * (lorb + 1) * (2 * lorb + 1);
			vec pp(static_cast<size_t>(5) * maxprim * maxprim), hk(static_cast<size_t>(maxprim) * maxprim * nh(2 * lorb));
			vec dc(static_cast<size_t>(ncart) * ncart), tc(static_cast<size_t>(ncart) * dmax_orb), E(3 * static_cast<size_t>(ne));
			vec Rb(static_cast<size_t>(hs) * hs * hs), Tb(Rb.size()), G(nh(laux)), U(static_cast<size_t>(laux + 1) * (laux + 1));
#pragma omp for schedule(dynamic)
			for (int a = 0; a < nQM; a++) {
				vec loc(naux, 0.0);
				const int a0 = oloc[a], da = oloc[a + 1] - a0;
				const bite::ShellView va = ob.shell(a);
				for (int b = 0; b <= a; b++) {
					const int b0 = oloc[b], db = oloc[b + 1] - b0, dab = da * db;
					const double w = a == b ? 1.0 : 2.0;
					const bite::ShellView vb = ob.shell(b);
					//i (shell a) fastest, then j (shell b), the order the far field reads; the integral blocks are j fastest
					double dm_max = 0.0;
					for (int j = 0; j < db; j++)
						for (int i = 0; i < da; i++) {
							dblk[i + da * j] = w * dm(b0 + j, a0 + i);
							dm_max = std::max(dm_max, std::abs(dblk[i + da * j]));
						}
					if (dm_max == 0.0) continue;
					double qab = 1.0;
					if (bound) {
						const std::span<const double> blk = e.coulomb(va, vb, va, vb);
						double m = 0.0;
						for (int ij = 0; ij < dab; ij++) m = std::max(m, std::abs(blk[static_cast<size_t>(ij) * dab + ij]));
						qab = std::sqrt(m);
						if (dm_max * qab * qaux_max < thr) continue;
					}
					const int *sa = &obas[a * BAS_SLOTS], *sb = &obas[b * BAS_SLOTS];
					const double *A = oenv.data() + oatm[PTR_COORD + ATM_SLOTS * sa[ATOM_OF]], *B = oenv.data() + oatm[PTR_COORD + ATM_SLOTS * sb[ATOM_OF]];
					const int la = sa[ANG_OF], lb = sb[ANG_OF], lab = la + lb, nhab = nh(lab);
					const bool same = sa[ATOM_OF] == sb[ATOM_OF];
					int npp = 0, nk = -1, atom_c = -1, atom_u = -1; //nk < 0: h^k not built yet for this pair
					double qstar = 0.0;
					const double* C = nullptr;
					if (use_far) { //primitive pairs with exp(-ab/p |AB|^2) < eps carry no density
						const double *ea = oenv.data() + sa[PTR_EXP], *eb = oenv.data() + sb[PTR_EXP];
						const double *ca = oenv.data() + sa[PTR_COEFF], *cb = oenv.data() + sb[PTR_COEFF];
						const double AB2 = (A[0] - B[0]) * (A[0] - B[0]) + (A[1] - B[1]) * (A[1] - B[1]) + (A[2] - B[2]) * (A[2] - B[2]);
						for (int i = 0; i < sa[NPRIM_OF]; i++)
							for (int j = 0; j < sb[NPRIM_OF]; j++) {
								const double p = ea[i] + eb[j], mu = ea[i] * eb[j] / p * AB2;
								if (mu > far_lnk) continue;
								double* q = &pp[5 * npp++];
								q[0] = p;
								for (int d = 0; d < 3; d++) q[d + 1] = (ea[i] * A[d] + eb[j] * B[d]) / p;
								q[4] = ca[i] * cb[j] * std::exp(-mu) * constants::PI3_2 / (p * std::sqrt(p));
							}
					}
					for (int P = 0; P < nAux; P++) {
						if (bound && dm_max * qab * qaux[P] < thr) continue;
						done++;
						const int p0 = xloc[P], dp = xloc[P + 1] - p0;
						if (far_l[P] >= 0) {
							const int c = xbas[P * BAS_SLOTS + ATOM_OF];
							if (c != atom_c) { //smallest q that is far from every primitive pair: p q R^2 / (p + q) >= X^2
								atom_c = c;
								C = xenv.data() + xatm[PTR_COORD + ATM_SLOTS * c];
								qstar = 0.0;
								for (int k = 0; k < npp; k++) {
									const double* q = &pp[5 * k];
									const double R2 = (q[1] - C[0]) * (q[1] - C[0]) + (q[2] - C[1]) * (q[2] - C[1]) + (q[3] - C[2]) * (q[3] - C[2]);
									const double d = q[0] * R2 - X2;
									if (d <= 0.0) { qstar = HUGE_VAL; break; }
									qstar = std::max(qstar, X2 * q[0] / d);
								}
							}
							if (qmin[P] >= qstar) {
								if (nk < 0) { //h^k_tuv = pre_k sum_xy Dcart_xy E^(ax bx)_t E^(ay by)_u E^(az bz)_v, Dcart = C_a dblk C_b^T
									const int na = nh(la) - nh(la - 1), nb = nh(lb) - nh(lb - 1), nt = lab + 1, nij = (lb + 1) * nt;
									for (int x = 0; x < na; x++)
										for (int j = 0; j < db; j++) {
											double s = 0.0;
											for (int i = 0; i < da; i++) s += c2s[la][x * da + i] * dblk[i + da * j];
											tc[x * db + j] = s;
										}
									for (int x = 0; x < na; x++)
										for (int y = 0; y < nb; y++) {
											double s = 0.0;
											for (int j = 0; j < db; j++) s += tc[x * db + j] * c2s[lb][y * db + j];
											dc[x * nb + y] = s;
										}
									nk = same ? 1 : npp;
									std::fill(hk.begin(), hk.begin() + static_cast<size_t>(nk) * nhab, 0.0);
									for (int k = 0; k < npp; k++) {
										const double* q = &pp[5 * k];
										for (int d = 0; d < 3; d++) { //E^(i+1)j_t = E^ij_(t-1)/2p + X_PA E^ij_t + (t+1) E^ij_(t+1), likewise j with X_PB
											double* ed = &E[d * static_cast<size_t>(ne)];
											std::fill(ed, ed + (la + 1) * nij, 0.0);
											ed[0] = 1.0;
											const double xa = q[d + 1] - A[d], xb = q[d + 1] - B[d], h2p = 0.5 / q[0];
											auto step = [&](const double* src, double* dst, const double x, const int tmax) {
												for (int t = 0; t <= tmax; t++)
													dst[t] = (t > 0 ? h2p * src[t - 1] : 0.0) + x * src[t] + (t < lab ? (t + 1) * src[t + 1] : 0.0);
											};
											for (int i = 0; i < la; i++) step(ed + i * nij, ed + (i + 1) * nij, xa, i + 1);
											for (int j = 0; j < lb; j++)
												for (int i = 0; i <= la; i++) step(ed + i * nij + j * nt, ed + i * nij + (j + 1) * nt, xb, i + j + 1);
										}
										double* h = &hk[static_cast<size_t>(same ? 0 : k) * nhab];
										for (int x = 0; x < na; x++)
											for (int y = 0; y < nb; y++) {
												const double w0 = q[4] * dc[x * nb + y];
												if (w0 == 0.0) continue;
												const int *ia = &htuv[3 * (nh(la - 1) + x)], *ib = &htuv[3 * (nh(lb - 1) + y)];
												const double *ex = &E[static_cast<size_t>(ia[0] * (lb + 1) + ib[0]) * nt], *ey = &E[ne + static_cast<size_t>(ia[1] * (lb + 1) + ib[1]) * nt],
													*ez = &E[2 * static_cast<size_t>(ne) + static_cast<size_t>(ia[2] * (lb + 1) + ib[2]) * nt];
												for (int t = 0; t <= ia[0] + ib[0]; t++)
													for (int u = 0; u <= ia[1] + ib[1]; u++) {
														const double wtu = w0 * ex[t] * ey[u];
														for (int v = 0; v <= ia[2] + ib[2]; v++) h[hidx[(t * hs + u) * hs + v]] += wtu * ez[v];
													}
											}
									}
								}
								if (c != atom_u) { //G_xyz = sum_k sum_tuv h^k_tuv d^(tuv+xyz) 1/|P_k - C|, then U_lm for every l on C
									atom_u = c;
									nsum++;
									const int lc = lmax_at[c], nhc = nh(lc);
									std::fill(G.begin(), G.begin() + nhc, 0.0);
									for (int k = 0; k < nk; k++) {
										const double* Pk = same ? A : &pp[5 * k + 1];
										const double D[3] = { Pk[0] - C[0], Pk[1] - C[1], Pk[2] - C[2] };
										inverse_r_derivatives(lab + lc, hs, D, Rb.data(), Tb.data());
										const double* h = &hk[static_cast<size_t>(k) * nhab];
										for (int g = 0; g < nhc; g++) {
											const double* r = Rb.data() + hoff[g];
											double s = 0.0;
											for (int i = 0; i < nhab; i++) s += h[i] * r[hoff[i]];
											G[g] += s;
										}
									}
									for (int l = 0; l <= lc; l++)
										for (int m = 0; m < 2 * l + 1; m++) {
											double s = 0.0;
											for (int x = 0; x < nh(l) - nh(l - 1); x++) s += c2s[l][x * (2 * l + 1) + m] * G[nh(l - 1) + x];
											U[l * l + m] = pref[l] * s;
										}
								}
								const double* u = &U[static_cast<size_t>(far_l[P]) * far_l[P]];
								for (int k = 0; k < dp; k++) loc[p0 + k] += mom[P] * u[k];
								nfar++;
								continue;
							}
						}
						const bite::ShellView vp = xb.shell(P);
						const std::span<const double> blk = coulomb ? e.coulomb(va, vb, vp) : e.overlap_3c(va, vb, vp);
						for (int k = 0; k < dp; k++) {
							double sum = 0.0;
							for (int j = 0; j < db; j++)
								for (int i = 0; i < da; i++) sum += blk[(static_cast<size_t>(i) * db + j) * dp + k] * dblk[i + da * j];
							loc[p0 + k] += sum;
						}
					}
				}
				pb.update();
#pragma omp critical
				{
					part[a] = std::move(loc);
					for (; merged < nQM && !part[merged].empty(); merged++) {
						for (int p = 0; p < naux; p++) rho[p] += part[merged][p];
						vec().swap(part[merged]);
					}
				}
			}
		}
	}
	const long long total = static_cast<long long>(nQM) * (nQM + 1) / 2 * nAux;
	if (bound) std::cout << "Charge-weighted Schwarz screening (" << thr << " e) kept " << done << " of " << total << " shell triplets" << std::endl;
	if (use_far) std::cout << "Far field (erfc < " << far_eps << ") took " << nfar << " of " << done << " triplets as point multipoles from " << nsum << " pair-atom sums" << std::endl;
}

//l >= 2: the spherical functions of a unit shell (exponent 1, coefficient 1, Raw) are polynomials of degree l times
//e^(-r^2), so the cartesian monomials at 3 n_cart points fit them exactly in least squares (Gram-Schmidt QR, twice)
dMatrix2 cart2sph(const int l, const bool normalized) {
	const int nc = (l + 1) * (l + 2) / 2, ns = 2 * l + 1;
	dMatrix2 c(nc, ns);
	if (l < 2) {
		const double f = normalized ? 1.0 : (l == 0 ? 0.282094791773878143 : 0.488602511902919921);
		if (l == 0) c(0, 0) = f;
		else c(1, 0) = c(2, 1) = c(0, 2) = f; //spherical p comes as py, pz, px
		return c;
	}
	err_checkf(l <= bite::max_angular_momentum, "cart2sph: l must be <= " + std::to_string(bite::max_angular_momentum), std::cout);
	bite::Shell s;
	s.l = l;
	s.exponents = { 1.0 };
	s.coefficients = { 1.0 };
	const bite::Basis b({ s }, bite::Angular::Spherical, bite::Normalization::Raw);
	const int np = 3 * nc;
	vec pts(3 * static_cast<size_t>(np)), sv(static_cast<size_t>(np) * ns), A(static_cast<size_t>(np) * nc);
	for (int k = 0; k < np; k++) {
		const double r = 0.5 + std::fmod(0.6180339887498949 * (k + 1), 1.0), ct = 2.0 * std::fmod(0.7548776662466927 * (k + 1), 1.0) - 1.0,
			ph = constants::TWO_PI * std::fmod(0.5698402909980532 * (k + 1), 1.0), st = std::sqrt(1.0 - ct * ct);
		const double x = r * st * std::cos(ph), y = r * st * std::sin(ph), z = r * ct;
		pts[3 * k] = x; pts[3 * k + 1] = y; pts[3 * k + 2] = z;
		int col = 0;
		for (int i = l; i >= 0; i--)
			for (int j = l - i; j >= 0; j--) A[static_cast<size_t>(k) * nc + col++] = std::pow(x, i) * std::pow(y, j) * std::pow(z, l - i - j) * std::exp(-r * r);
	}
	bite::ao_values(b, np, pts.data(), 0, sv.data());
	vec R(static_cast<size_t>(nc) * nc, 0.0);
	for (int j = 0; j < nc; j++)
		for (int pass = 0; pass < 2; pass++) {
			for (int i = 0; i < j; i++) {
				double d = 0.0;
				for (int k = 0; k < np; k++) d += A[static_cast<size_t>(k) * nc + i] * A[static_cast<size_t>(k) * nc + j];
				R[i * nc + j] += d;
				for (int k = 0; k < np; k++) A[static_cast<size_t>(k) * nc + j] -= d * A[static_cast<size_t>(k) * nc + i];
			}
			if (pass == 1) {
				double n = 0.0;
				for (int k = 0; k < np; k++) n += A[static_cast<size_t>(k) * nc + j] * A[static_cast<size_t>(k) * nc + j];
				n = std::sqrt(n);
				R[j * nc + j] = n;
				for (int k = 0; k < np; k++) A[static_cast<size_t>(k) * nc + j] /= n;
			}
		}
	for (int m = 0; m < ns; m++) {
		vec y(nc);
		for (int i = 0; i < nc; i++) {
			double d = 0.0;
			for (int k = 0; k < np; k++) d += A[static_cast<size_t>(k) * nc + i] * sv[static_cast<size_t>(k) * ns + m];
			y[i] = d;
		}
		for (int i = nc - 1; i >= 0; i--) {
			double d = y[i];
			for (int j = i + 1; j < nc; j++) d -= R[i * nc + j] * c(j, m);
			c(i, m) = d / R[i * nc + i];
		}
	}
	return c;
}

dMatrix2 get_cart2sph_matrix(const WFN& cart_wfn, const bool normalized) {
	int max_l = 0, n_cart = 0, n_sph = 0;
	for (const atom& a : cart_wfn.get_atoms()) {
		int prim = 0;
		for (int shell = 0; shell < a.get_shellcount_size(); shell++) {
			const int type = a.get_basis_set_type(prim) - 1;
			n_cart += ((type + 1) * (type + 2)) / 2;
			n_sph += 2 * type + 1;
			max_l = std::max(max_l, type);
			prim += a.get_shellcount(shell);
		}
	}
	std::vector<dMatrix2> conversion_matrices(max_l + 1);
	for (int l = 0; l <= max_l; l++) conversion_matrices[l] = cart2sph(l, normalized);
	std::cout << "Number of cartesian functions: " << n_cart << ", number of spherical functions: " << n_sph << std::endl;
	dMatrix2 c_dm(n_cart, n_sph);
	int cart_idx = 0, sph_idx = 0;
	for (const atom& a : cart_wfn.get_atoms()) {
		int prim = 0;
		for (int shell = 0; shell < a.get_shellcount_size(); shell++) {
			const int type = a.get_basis_set_type(prim) - 1;
			const dMatrix2& c_sph = conversion_matrices[type];
			const int n_cart_shell = ((type + 1) * (type + 2)) / 2, n_sph_shell = 2 * type + 1;
			for (int i = 0; i < n_cart_shell; i++)
				for (int j = 0; j < n_sph_shell; j++) c_dm(cart_idx + i, sph_idx + j) = c_sph(i, j);
			cart_idx += n_cart_shell;
			sph_idx += n_sph_shell;
			prim += a.get_shellcount(shell);
		}
	}
	return c_dm;
}
