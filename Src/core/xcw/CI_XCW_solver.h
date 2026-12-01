#pragma once
#include "XCW_solver.h"
#include <occ/qm/cc/ci.h>

// The CI weights of a fixed-orbital active space fitted to the data: stationary points of
// L(c) = E(c) + lambda criterion(D(c)) solve the CI of h'_tu + lambda P_tu, P_tu = (C_act^T P_AO C_act)_tu with P_AO the
// coupling's perturbation matrix at D(c). L is minimised over the unit sphere by Newton steps (conjugate gradients
// on the Hessian, whose criterion part comes from the coupling's perturbation_matrix_response), each halved until L
// decreases: the plain fixed point in P oscillates once lambda P is larger than the CI gaps. The orbitals, the active-space integrals and the coupling come in; the CI vector, its RDMs and the fit go out.
class CI_XCW_solver {

public:

	CI_XCW_solver(const occ::qm::cc::ActiveSpace& as, const occ::Mat& C_int, const occ::Mat& C_act, const occ::qm::cc::CIOptions& ci, SCF_coupling& coupling);

	// The weight of the criterion, set before every run
	double lambda = 0.0;
	// Converged when the gradient of L on the unit sphere is below c_tol (max element, Eh), or a step moves c by less
	// than c_tol and L by less than e_tol
	double c_tol = 1e-6, e_tol = 1e-9;
	int max_iter = 100, max_halvings = 10, cg_iter = 20;

	// One fit at lambda; use_guess: from the CI vector of the last run, else from the lowest root of the plain CI
	bool run(const bool use_guess);
	fit_quality cryst_crit() const { return fit_; }
	const occ::qm::cc::CIRoot& root() const { return root_; }
	// The spin-summed active 1-RDM of the root, over the canonical active orbitals
	const occ::Mat& g() const { return g_; }
	// <c|H|c> without the perturbation, and L = E + lambda criterion
	double energy() const { return E_; }
	double target() const { return E_ + lambda * fit_.criterion; }
	const occ::Mat& P_act() const { return P_; }
	int iterations() const { return iter_; }

	// The density the coupling takes, normalised as occ's restricted mo.D (half the total density):
	// C_int C_int^T + 1/2 C_act g C_act^T, g = g1a + g1b
	static void effective_dm(const occ::Mat& C_int, const occ::Mat& C_act, const occ::Mat& g, dMatrix2& dm_eff);

private:

	occ::qm::cc::ActiveSpace as_;
	occ::Mat C_int_, C_act_, P_, g_;
	occ::qm::cc::CIOptions ci_;
	SCF_coupling* coupling_ = nullptr;
	occ::qm::cc::CIRoot root_;
	fit_quality fit_{};
	double E_ = 0.0;
	int iter_ = 0;
	// E, g, F_calc, the fit and P at the CI vector c
	void evaluate(const occ::Vec& c);
	std::shared_ptr<occ::qm::cc::CIOperator> op_;
	// the Newton descent of run
	bool descend(const bool use_guess);
	// a step off a saddle of L along negative curvature; false at a minimum
	bool escape();
	occ::Vec hessian_times(const occ::Vec& c, const occ::Vec& v, const occ::Mat& dh, const double theta);
};
