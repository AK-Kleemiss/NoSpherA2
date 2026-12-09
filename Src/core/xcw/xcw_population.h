#pragma once
#include "XCW_solver.h"
#include <functional>

// The excited-state population of a photocrystallographic model D(p) = (1 - p) D0 + p D_exc with fixed densities (half
// densities, as the coupling takes them): the p in [0, 1] that minimises the criterion, the scale refitted at every p.
// d criterion / dp = 2 sum_mn P_mn (D_exc - D0)_mn (P the derivative by the total density); a safeguarded secant on it
struct population_fit {
	double p = 0.0, criterion = 0.0, derivative = 0.0;
	int iterations = 0;
};
// The regula falsi on [0, 1] of a criterion and its derivative
population_fit search_population(const std::function<double(double, double&)>& crit, const double tol, const int max_iter);
population_fit fit_population(SCF_coupling& coupling, const dMatrix2& D0, const dMatrix2& D_exc, const double tol = 1e-10, const int max_iter = 100);
// The criterion at p and its derivative, F_calc of D(p) left in the coupling
double population_criterion(SCF_coupling& coupling, const dMatrix2& D0, const dMatrix2& D_exc, const double p, double& derivative);
