#include "pch.h"
#include "CI_XCW_solver.h"

void CI_XCW_solver::effective_dm(const occ::Mat& C_int, const occ::Mat& C_act, const occ::Mat& g, dMatrix2& dm_eff) {
	const occ::Mat D = C_int * C_int.transpose() + 0.5 * C_act * g * C_act.transpose();
	const int nbf = static_cast<int>(D.rows());
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j < nbf; j++) dm_eff(i, j) = 0.5 * (D(i, j) + D(j, i));
}
