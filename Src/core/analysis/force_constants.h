#pragma once
//Relaxed force constants k = 1 / (u^T H^+ u) of bonds, the inverse of the compliance constant: the force along the stretch u
//that holds the bond displaced while every other coordinate relaxes. Free of the choice of internal coordinates.
#include "convenience.h"
#include <iosfwd>

struct bond_force
{
	int a, b;
	double d;         //bohr
	double k;         //mdyn/Angstrom
	bool hydrogen;    //X-H...Y
};

//Bonds are pairs within 1.3 (r_cov + r_cov) and contacts H...N, O, F below 2.5 Angstrom with H on N, O or F.
//xyz: 3N, bohr; H: 3N x 3N, hartree/bohr^2. Translations and rotations are projected out of H.
std::vector<bond_force> relaxed_force_constants(const ivec &Z, const vec &xyz, const dMatrix2 &H);
//max_gradient in hartree/bohr: away from a stationary point the numbers mean little, and the table says so
void print_force_constants(const ivec &Z, const vec &xyz, const dMatrix2 &H, double max_gradient, std::ostream &out);
