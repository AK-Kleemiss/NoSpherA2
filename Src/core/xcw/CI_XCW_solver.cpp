#include "pch.h"
#include "CI_XCW_solver.h"
#include "dense_la.h"

static vec unit(vec c) {
	const double n = la::norm(c);
	for (int i = 0; i < static_cast<int>(c.size()); i++) c[i] /= n;
	return c;
}

CI_XCW_solver::CI_XCW_solver(dusk::CIOperator op, const dMatrix2& C_int, const dMatrix2& C_act, SCF_coupling& coupling)
	: op_(std::move(op)), C_int_(C_int), C_act_(C_act), coupling_(&coupling) {
	err_checkf(la::ncols(C_act) == op_.active_orbitals() && la::ncols(C_int) == op_.frozen_core() && la::nrows(C_int) == la::nrows(C_act), "CI_XCW_solver: the orbitals do not match the active space", std::cout);
	P_ = dMatrix2(op_.active_orbitals(), op_.active_orbitals());
}

void CI_XCW_solver::effective_dm(const dMatrix2& C_int, const dMatrix2& C_act, const dMatrix2& g, dMatrix2& dm_eff) {
	const dMatrix2 D = la::add(la::mm(C_int, C_int, false, true), la::mm(la::mm(C_act, g), C_act, false, true), 0.5);
	const int nbf = la::nrows(D);
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j < nbf; j++) dm_eff(i, j) = 0.5 * (D(i, j) + D(j, i));
}

dMatrix2 CI_XCW_solver::to_active(const dMatrix2& A) const {
	const dMatrix2 B = la::congruence(C_act_, A);
	const int n = la::nrows(B);
	dMatrix2 r(n, n);
	for (int t = 0; t < n; t++)
		for (int u = 0; u < n; u++) r(t, u) = 0.5 * (B(t, u) + B(u, t));
	return r;
}

void CI_XCW_solver::evaluate(const vec& c) {
	const int nbf = la::nrows(C_act_), n = op_.active_orbitals();
	//energy and 1-RDM only; the 2-RDM of the root is formed once a run ends
	root_.c = unit(c);
	E_ = op_.energy(root_.c);
	root_.energy = E_;
	const dusk::Matrix T = op_.transition_dm1(root_.c, root_.c);
	g_ = dMatrix2(n, n);
	for (int t = 0; t < n; t++)
		for (int u = 0; u < n; u++) g_(t, u) = 0.5 * (T(t, u) + T(u, t));
	dMatrix2 dm(nbf, nbf);
	effective_dm(C_int_, C_act_, g_, dm);
	coupling_->evaluate_cryst_crit(dm, false);
	fit_ = coupling_->cryst_crit();
	if (lambda == 0) {
		la::set_zero(P_, n, n);
		return;
	}
	//d criterion / d g_tu: P_AO is the derivative by the total density, which C_act g C_act^T is
	dMatrix2 Pao;
	coupling_->perturbation_matrix(Pao, false, lambda, false);
	P_ = to_active(Pao);
}

//The Hessian of L on the unit sphere at the last evaluated c, times v (v orthogonal to c):
//2 [(H + lambda P - theta) v + sum_tu dP_tu E_tu c], dP = lambda dP/dD at dg_tu = <c|E_tu|v> + <v|E_tu|c>
vec CI_XCW_solver::hessian_times(const vec& c, const vec& v, const dusk::Matrix& dh, const double theta) {
	const int nbf = la::nrows(C_act_), n = op_.active_orbitals();
	const dusk::Matrix T = op_.transition_dm1(c, v);
	dMatrix2 dg(n, n), dD(nbf, nbf);
	for (int t = 0; t < n; t++)
		for (int u = 0; u < n; u++) dg(t, u) = T(t, u) + T(u, t);
	effective_dm(dMatrix2(nbf, 0), C_act_, dg, dD);
	const dMatrix2 dP = to_active(coupling_->perturbation_matrix_response(dD, lambda));
	const vec s = op_.sigma(v, &dh), o = op_.one_electron(to_dusk(dP), c);
	vec Hv(v.size());
	for (int i = 0; i < static_cast<int>(v.size()); i++) Hv[i] = 2.0 * (s[i] - theta * v[i] + o[i]);
	const double ch = la::dotv(c, Hv);
	for (int i = 0; i < static_cast<int>(v.size()); i++) Hv[i] -= ch * c[i];
	return Hv;
}

bool CI_XCW_solver::run(const bool use_guess) {
	bool converged = descend(use_guess);
	int steps = iter_;
	//a symmetric start converges onto a saddle that only round-off would leave (no ungerade weight in H2): leave it along
	//the negative curvature and descend again
	for (int s = 0; s < 3 && converged && escape(); s++) {
		converged = descend(true);
		steps += iter_;
	}
	iter_ = steps;
	root_ = op_.state(root_.c);
	return converged;
}

//The lowest curvature of L on the unit sphere at the last evaluated c, by Rayleigh-Ritz on a Krylov space of the Hessian
//grown from a fixed probe that breaks any symmetry; where it is negative, steps along it halved until L drops
bool CI_XCW_solver::escape() {
	const vec c = root_.c;
	const int n = static_cast<int>(c.size()), m = std::min(cg_iter, n - 1);
	dusk::Matrix dh = to_dusk(P_);
	for (int i = 0; i < static_cast<int>(dh.size()); i++) dh.a[i] *= lambda;
	const vec sc = op_.sigma(c, &dh);
	const double theta = la::dotv(c, sc), L = target();
	vec2 Q(m), HQ(m);
	vec q(n);
	for (int i = 0; i < n; i++) q[i] = 1.0 + i;
	int k = 0;
	for (; k < m; k++) {
		for (int r = 0; r < 2; r++) {
			q = la::axpby(1.0, q, -la::dotv(c, q), c);
			for (int j = 0; j < k; j++) q = la::axpby(1.0, q, -la::dotv(Q[j], q), Q[j]);
		}
		if (la::norm(q) < 1e-8) break;
		Q[k] = unit(q);
		HQ[k] = hessian_times(c, Q[k], dh, theta);
		q = HQ[k];
	}
	if (k == 0) return false;
	dMatrix2 T(k, k), V;
	for (int i = 0; i < k; i++)
		for (int j = 0; j < k; j++) T(i, j) = 0.5 * (la::dotv(Q[i], HQ[j]) + la::dotv(Q[j], HQ[i]));
	vec w;
	err_checkf(la::sym_eig(T, w, V), "CI_XCW_solver: dsyev failed on the Krylov Hessian", std::cout);
	if (w[0] > -1e-4) return false;
	vec u(n, 0.0);
	for (int j = 0; j < k; j++) u = la::axpby(1.0, u, V(j, 0), Q[j]);
	int big = 0;
	for (int i = 1; i < n; i++)
		if (std::abs(u[i]) > std::abs(u[big])) big = i;
	if (u[big] < 0)
		for (int i = 0; i < n; i++) u[i] = -u[i];
	double t = 1.0;
	for (int h = 0; h <= max_halvings; h++, t *= 0.5) {
		evaluate(unit(la::axpby(1.0, c, t, u)));
		if (target() < L - e_tol) return true;
	}
	evaluate(c);
	return false;
}

bool CI_XCW_solver::descend(const bool use_guess) {
	vec c;
	if (use_guess && !root_.c.empty()) c = root_.c;
	else c = op_.solve(1)[0].c;
	evaluate(c);
	double L = target();
	for (iter_ = 1; iter_ <= max_iter; iter_++) {
		dusk::Matrix dh = to_dusk(P_);
		for (int i = 0; i < static_cast<int>(dh.size()); i++) dh.a[i] *= lambda;
		//the gradient of L on the unit sphere: 2 [(H + lambda P) c - theta c], theta = <c|H + lambda P|c>
		const vec sc = op_.sigma(c, &dh);
		const double theta = la::dotv(c, sc);
		const vec grad = la::axpby(2.0, sc, -2.0 * theta, c);
		double gmax = 0.0;
		for (int i = 0; i < static_cast<int>(grad.size()); i++) gmax = std::max(gmax, std::abs(grad[i]));
		if (0.5 * gmax < c_tol) return true;
		//Newton step by conjugate gradients in the tangent space, steepest descent where the curvature is not positive
		vec x(c.size(), 0.0), r = la::axpby(-2.0, sc, 2.0 * theta, c), p = r;
		double rr = la::norm2(r);
		for (int k = 0; k < cg_iter; k++) {
			const vec Hp = hessian_times(c, p, dh, theta);
			const double pHp = la::dotv(p, Hp);
			if (pHp <= 0.0) {
				if (k == 0) x = r;
				break;
			}
			const double al = rr / pHp;
			x = la::axpby(1.0, x, al, p);
			r = la::axpby(1.0, r, -al, Hp);
			const double rn = la::norm2(r);
			if (rn < 1e-4 * la::norm2(grad)) break;
			p = la::axpby(1.0, r, rn / rr, p);
			rr = rn;
		}
		double t = 1.0, Lt = L;
		vec ct;
		for (int k = 0; k <= max_halvings; k++, t *= 0.5) {
			ct = unit(la::axpby(1.0, c, t, x));
			evaluate(ct);
			Lt = target();
			if (Lt <= L) break;
		}
		if (Lt > L) {
			evaluate(c);
			//no step lowers L: stationary if the Newton step promised less than L can resolve
			return -la::dotv(grad, x) < e_tol;
		}
		const double dL = L - Lt;
		c = ct;
		L = Lt;
		double xmax = 0.0;
		for (int i = 0; i < static_cast<int>(x.size()); i++) xmax = std::max(xmax, std::abs(x[i]));
		if (dL < e_tol && t * xmax < c_tol) return true;
	}
	return false;
}
