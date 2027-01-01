#pragma once
#include "nos_types.h"

enum class CobiBasis { IAO, NAO, Loewdin };

struct CobiOptions {
	CobiBasis basis = CobiBasis::IAO;
	ivec2 centres;            //-cobi_atoms: 0-based atoms of each multi-centre index asked for
	double sigma = 0.3;       //-cobi_sigma: Gaussian width of COBI(E) in eV
};
