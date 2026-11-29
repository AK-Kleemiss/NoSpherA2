#include "pch.h"
#include "CI_XCW_solver.h"

CI_XCW_solver::CI_XCW_solver(const occ::qm::cc::ActiveSpace& as, const occ::Mat& C_int, const occ::Mat& C_act, const occ::qm::cc::CIOptions& ci, SCF_coupling& coupling)
	: as_(as), C_int_(C_int), C_act_(C_act), ci_(ci), coupling_(&coupling) {
	err_checkf(C_act.cols() == as.n_active && C_int.cols() == as.n_internal && C_int.rows() == C_act.rows(), "CI_XCW_solver: the orbitals do not match the active space", std::cout);
	P_ = occ::Mat::Zero(as.n_active, as.n_active);
	op_ = std::make_shared<occ::qm::cc::CIOperator>(as, ci);
}

void CI_XCW_solver::effective_dm(const occ::Mat& C_int, const occ::Mat& C_act, const occ::Mat& g, dMatrix2& dm_eff) {
	const occ::Mat D = C_int * C_int.transpose() + 0.5 * C_act * g * C_act.transpose();
	const int nbf = static_cast<int>(D.rows());
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j < nbf; j++) dm_eff(i, j) = 0.5 * (D(i, j) + D(j, i));
}

void CI_XCW_solver::evaluate(const occ::Vec& c) {
	const int nbf = static_cast<int>(C_act_.rows());
	//energy and 1-RDM only; the 2-RDM of the root is formed once a run ends
	root_.c = c.normalized();
	E_ = root_.c.dot(op_->sigma(root_.c)) + op_->e_core();
	root_.energy = E_;
	const occ::Mat g = op_->transition_g(root_.c, root_.c);
	g_ = 0.25 * (g + g.transpose());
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

//The Hessian of L on the unit sphere at the last evaluated c, times v (v orthogonal to c):
//2 [(H + lambda P - theta) v + sum_tu dP_tu E_tu c], dP = lambda dP/dD at dg_tu = <c|E_tu|v> + <v|E_tu|c>
occ::Vec CI_XCW_solver::hessian_times(const occ::Vec& c, const occ::Vec& v, const occ::Mat& dh, const double theta) {
	const int nbf = static_cast<int>(C_act_.rows());
	occ::Mat dg = op_->transition_g(c, v);
	dg = 0.5 * (dg + dg.transpose()).eval();
	dMatrix2 dD(nbf, nbf);
	effective_dm(occ::Mat(nbf, 0), C_act_, dg, dD);
	const occ::Mat dPao = coupling_->perturbation_matrix_response(dD, lambda);
	occ::Mat dP = C_act_.transpose() * dPao.topRows(nbf) * C_act_;
	dP = 0.5 * (dP + dP.transpose()).eval();
	occ::Vec Hv = 2.0 * (op_->sigma(v, dh) - theta * v + op_->one_electron(dP, c));
	return Hv - c.dot(Hv) * c;
}

bool CI_XCW_solver::run(const bool use_guess) {
	const bool converged = descend(use_guess);
	root_ = op_->state(root_.c);
	return converged;
}

bool CI_XCW_solver::descend(const bool use_guess) {
	occ::Vec c;
	if (use_guess && root_.c.size() > 0) c = root_.c;
	else c = occ::qm::cc::ci_solve(as_, ci_).roots[std::max(0, ci_.root)].c;
	evaluate(c);
	double L = target();
	for (iter_ = 1; iter_ <= max_iter; iter_++) {
		const occ::Mat dh = lambda * P_;
		//the gradient of L on the unit sphere: 2 [(H + lambda P) c - theta c], theta = <c|H + lambda P|c>
		const occ::Vec sc = op_->sigma(c, dh);
		const double theta = c.dot(sc);
		const occ::Vec grad = 2.0 * (sc - theta * c);
		if (0.5 * grad.cwiseAbs().maxCoeff() < c_tol) return true;
		//Newton step by conjugate gradients in the tangent space, steepest descent where the curvature is not positive
		occ::Vec x = occ::Vec::Zero(c.size()), r = -grad, p = r;
		double rr = r.squaredNorm();
		for (int k = 0; k < cg_iter; k++) {
			const occ::Vec Hp = hessian_times(c, p, dh, theta);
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
			//no step lowers L: stationary if the Newton step promised less than L can resolve
			return -grad.dot(x) < e_tol;
		}
		const double dL = L - Lt;
		c = ct;
		L = Lt;
		if (dL < e_tol && t * x.cwiseAbs().maxCoeff() < c_tol) return true;
	}
	return false;
}
