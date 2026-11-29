#pragma once
#include "XCW_solver.h"

// The CI weights of a fixed-orbital active space fitted to the data (see docs/CI-XCW-design.md)
class CI_XCW_solver {

public:

	// The density the coupling takes, normalised as occ's restricted mo.D (half the total density):
	// C_int C_int^T + 1/2 C_act g C_act^T, g = g1a + g1b
	static void effective_dm(const occ::Mat& C_int, const occ::Mat& C_act, const occ::Mat& g, dMatrix2& dm_eff);
};
