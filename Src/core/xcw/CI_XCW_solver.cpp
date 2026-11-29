#include "pch.h"
#include "CI_XCW_solver.h"

CI_XCW_solver::CI_XCW_solver(const occ::qm::cc::ActiveSpace& as, const occ::Mat& C_int, const occ::Mat& C_act, const occ::qm::cc::CIOptions& ci, SCF_coupling& coupling)
	: as_(as), C_int_(C_int), C_act_(C_act), ci_(ci), coupling_(&coupling) {
	err_checkf(C_act.cols() == as.n_active && C_int.cols() == as.n_internal && C_int.rows() == C_act.rows(), "CI_XCW_solver: the orbitals do not match the active space", std::cout);
	P_ = occ::Mat::Zero(as.n_active, as.n_active);
}

void CI_XCW_solver::effective_dm(const occ::Mat& C_int, const occ::Mat& C_act, const occ::Mat& g, dMatrix2& dm_eff) {
	const occ::Mat D = C_int * C_int.transpose() + 0.5 * C_act * g * C_act.transpose();
	const int nbf = static_cast<int>(D.rows());
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j < nbf; j++) dm_eff(i, j) = 0.5 * (D(i, j) + D(j, i));
}

void CI_XCW_solver::evaluate(const occ::Vec& c) {
	const int n = as_.n_active, nbf = static_cast<int>(C_act_.rows());
	root_ = occ::qm::cc::ci_state(as_, ci_, c);
	E_ = root_.energy;
	g_.resize(n, n);
	for (int t = 0; t < n; t++)
		for (int u = 0; u < n; u++) g_(t, u) = 0.5 * (root_.g1a[t * n + u] + root_.g1b[t * n + u] + root_.g1a[u * n + t] + root_.g1b[u * n + t]);
	dMatrix2 dm(nbf, nbf);
	effective_dm(C_int_, C_act_, g_, dm);
	coupling_->evaluate_cryst_crit(dm, false);
	fit_ = coupling_->cryst_crit();
	if (lambda == 0) {
		P_.setZero();
		return;
	}
	//d criterion / d g_tu: P_AO is the derivative by the total density, which C_act g C_act^T is
	occ::Mat Pao;
	coupling_->perturbation_matrix(Pao, false, lambda, false);
	P_ = C_act_.transpose() * Pao.topRows(nbf) * C_act_;
	P_ = 0.5 * (P_ + P_.transpose()).eval();
}

occ::Mat CI_XCW_solver::active_g(const occ::Vec& c) const {
	const int n = as_.n_active;
	const occ::qm::cc::CIRoot r = occ::qm::cc::ci_state(as_, ci_, c);
	const double s = c.squaredNorm();
	occ::Mat g(n, n);
	for (int t = 0; t < n; t++)
		for (int u = 0; u < n; u++) g(t, u) = 0.5 * s * (r.g1a[t * n + u] + r.g1b[t * n + u] + r.g1a[u * n + t] + r.g1b[u * n + t]);
	return g;
}

//The Hessian of L on the unit sphere at the last evaluated c, times v (v orthogonal to c):
//2 [(H + lambda P - theta) v + sum_tu dP_tu E_tu c], dP = lambda dP/dD at dg_tu = <c|E_tu|v> + <v|E_tu|c>
occ::Vec CI_XCW_solver::hessian_times(const occ::Vec& c, const occ::Vec& v, const occ::qm::cc::ActiveSpace& a, const double theta) {
	const int nbf = static_cast<int>(C_act_.rows());
	const occ::Mat dg = 0.5 * (active_g(c + v) - active_g(c - v));
	dMatrix2 dD(nbf, nbf);
	effective_dm(occ::Mat(nbf, 0), C_act_, dg, dD);
	const occ::Mat dPao = coupling_->perturbation_matrix_response(dD, lambda);
	occ::qm::cc::ActiveSpace b = as_;
	b.h = C_act_.transpose() * dPao.topRows(nbf) * C_act_;
	b.h = 0.5 * (b.h + b.h.transpose()).eval();
	b.eri.setZero();
	occ::Vec Hv = 2.0 * (occ::qm::cc::ci_sigma(a, ci_, v) - theta * v + occ::qm::cc::ci_sigma(b, ci_, c));
	return Hv - c.dot(Hv) * c;
}

bool CI_XCW_solver::run(const bool use_guess) {
	occ::Vec c;
	if (use_guess && root_.c.size() > 0) c = root_.c;
	else c = occ::qm::cc::ci_solve(as_, ci_).roots[std::max(0, ci_.root)].c;
	evaluate(c);
	double L = target();
	for (iter_ = 1; iter_ <= max_iter; iter_++) {
		occ::qm::cc::ActiveSpace a = as_;
		a.h += lambda * P_;
		//the gradient of L on the unit sphere: 2 [(H + lambda P) c - theta c], theta = <c|H + lambda P|c>
		const occ::Vec sc = occ::qm::cc::ci_sigma(a, ci_, c);
		const double theta = c.dot(sc);
		const occ::Vec grad = 2.0 * (sc - theta * c);
		if (0.5 * grad.cwiseAbs().maxCoeff() < c_tol) return true;
		//Newton step by conjugate gradients in the tangent space, steepest descent where the curvature is not positive
		occ::Vec x = occ::Vec::Zero(c.size()), r = -grad, p = r;
		double rr = r.squaredNorm();
		for (int k = 0; k < cg_iter; k++) {
			const occ::Vec Hp = hessian_times(c, p, a, theta);
			const double pHp = p.dot(Hp);
			if (pHp <= 0.0) {
				if (k == 0) x = r;
				break;
			}
			const double al = rr / pHp;
			x += al * p;
			r -= al * Hp;
			const double rn = r.squaredNorm();
			if (rn < 1e-4 * grad.squaredNorm()) break;
			p = r + rn / rr * p;
			rr = rn;
		}
		double t = 1.0, Lt = L;
		occ::Vec ct;
		for (int k = 0; k <= max_halvings; k++, t *= 0.5) {
			ct = (c + t * x).normalized();
			evaluate(ct);
			Lt = target();
			if (Lt <= L) break;
		}
		if (Lt > L) {
			evaluate(c);
			return false;
		}
		const double dL = L - Lt;
		c = ct;
		L = Lt;
		if (dL < e_tol && t * x.cwiseAbs().maxCoeff() < c_tol) return true;
	}
	return false;
}
