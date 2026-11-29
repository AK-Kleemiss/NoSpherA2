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
	//F_calc is linear in D: F(p) = (1 - p) F0 + p F_exc from two grid passes, the search on the reflections alone, the
	//derivative a central difference; one full evaluation at the end leaves the coupling at D(p) with P's derivative
	cvec F0, F1;
	std::function<double(double, double&)> crit = [&](const double p, double& g) { return population_criterion(coupling, D0, D_exc, p, g); };
	const bool linear = coupling.F_calc_of(D0, F0) && coupling.F_calc_of(D_exc, F1);
	if (linear)
		crit = [&](const double p, double& g) {
			auto at = [&](const double q) {
				cvec F(F0.size());
				for (size_t i = 0; i < F.size(); i++) F[i] = (1.0 - q) * F0[i] + q * F1[i];
				coupling.evaluate_cryst_crit_from(F);
				return coupling.cryst_crit().criterion;
			};
			const double h = 1e-6;
			g = (at(p + h) - at(p - h)) / (2.0 * h);
			return at(p);
		};
	r = search_population(crit, tol, max_iter);
	if (linear) r.criterion = population_criterion(coupling, D0, D_exc, r.p, r.derivative);
	return r;
}

population_fit search_population(const std::function<double(double, double&)>& crit, const double tol, const int max_iter) {
	population_fit r;
	double a = 0.0, b = 1.0, ga, gb;
	const double ca = crit(a, ga), cb = crit(b, gb);
	r.iterations = 2;
	//a minimum at an end of [0, 1] when the derivative does not change sign
	if (ga >= 0.0 || gb <= 0.0) {
		const bool left = ga >= 0.0 && (gb > 0.0 || ca <= cb);
		r.p = left ? a : b;
		r.criterion = crit(r.p, r.derivative);
		r.iterations++;
		return r;
	}
	//Illinois regula falsi on the derivative, bisection when it stalls
	int side = 0;
	for (; r.iterations < max_iter && b - a > tol; r.iterations++) {
		double x = (a * gb - b * ga) / (gb - ga);
		if (!(x > a && x < b)) x = 0.5 * (a + b);
		double gx;
		r.criterion = crit(x, gx);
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
