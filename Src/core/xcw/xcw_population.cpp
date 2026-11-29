#include "pch.h"
#include "xcw_population.h"

double population_criterion(SCF_coupling& coupling, const dMatrix2& D0, const dMatrix2& D_exc, const double p, double& derivative) {
	const int n = static_cast<int>(D0.extent(0));
	dMatrix2 D(n, n);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) D(i, j) = (1.0 - p) * D0(i, j) + p * D_exc(i, j);
	coupling.evaluate_cryst_crit(D, false);
	occ::Mat P;
	coupling.perturbation_matrix(P, false, 1.0, false);
	derivative = 0.0;
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) derivative += 2.0 * P(i, j) * (D_exc(i, j) - D0(i, j));
	return coupling.cryst_crit().criterion;
}

population_fit fit_population(SCF_coupling& coupling, const dMatrix2& D0, const dMatrix2& D_exc, const double tol, const int max_iter) {
	population_fit r;
	double a = 0.0, b = 1.0, ga, gb;
	const double ca = population_criterion(coupling, D0, D_exc, a, ga), cb = population_criterion(coupling, D0, D_exc, b, gb);
	r.iterations = 2;
	//a minimum at an end of [0, 1] when the derivative does not change sign
	if (ga >= 0.0 || gb <= 0.0) {
		const bool left = ga >= 0.0 && (gb > 0.0 || ca <= cb);
		r.p = left ? a : b;
		r.criterion = population_criterion(coupling, D0, D_exc, r.p, r.derivative);
		r.iterations++;
		return r;
	}
	//Illinois regula falsi on the derivative, bisection when it stalls
	int side = 0;
	for (; r.iterations < max_iter && b - a > tol; r.iterations++) {
		double x = (a * gb - b * ga) / (gb - ga);
		if (!(x > a && x < b)) x = 0.5 * (a + b);
		double gx;
		r.criterion = population_criterion(coupling, D0, D_exc, x, gx);
		r.p = x;
		r.derivative = gx;
		if (gx == 0.0) break;
		if (gx < 0.0) {
			a = x;
			ga = gx;
			if (side == -1) gb *= 0.5;
			side = -1;
		}
		else {
			b = x;
			gb = gx;
			if (side == 1) ga *= 0.5;
			side = 1;
		}
	}
	return r;
}
