#pragma once
#include "convenience.h"

//Localisation of n orthonormal orbitals: the rotation that maximises f = sum_k sum_i h(O_k(i, i)), O_k the matrices of the functional
//among the orbitals. IBO (Knizia): O_A = L_A^T L_A, L_A the rows of atom A in the IAO coefficients L, h(q) = q^4.
//Boys: O_c = <i|r_c|j>, h(q) = q^2.
//Jacobi sweeps see one pair of orbitals at a time and stop at, or creep along, a saddle point whose way up mixes several pairs. So the
//whole second derivative is used as well: with the orbitals rotated by exp(X), X antisymmetric,
//f = f0 + sum h' 2(OX)_ii + sum h' [(X^T O X)_ii + (O X X)_ii] + 1/2 sum h'' [2(OX)_ii]^2
struct LocalisationProblem {
	ivec first;                     //IBO: rows first[A] ... first[A + 1] - 1 of L belong to atom A
	dMatrix2 L;                     //IBO: (IAO, orbital)
	std::vector<dMatrix2> O;        //Boys: the matrices themselves, L empty
	int ncore = 0;                  //the first ncore orbitals are localised apart from the others
};

//f of the orbitals as they are
double localisation_functional(const LocalisationProblem &p);

struct Localisation {
	dMatrix2 U;                     //localised orbital k = sum_i U(i, k) orbital i
	double f = 0.0;
	double gradient = 0.0;          //norm of df/dX
	double curvature = 0.0;         //estimate from below of the largest eigenvalue of the second derivative; above zero the point is no maximum
	int sweeps = 0, steps = 0;      //Jacobi sweeps and second-order steps
	bool maximum = false;           //the gradient vanishes and no direction leads up (up to 100 orbitals by a Cholesky factorisation)
	int same = 0, equal = 0, lower = 0; //starts that end on these orbitals, on others with the same f, on a lower f
};

//The highest maximum of f reached from the rotation start of the orbitals and from a fixed series of others. Where f has several
//maxima (aromatic rings, the ligands of a sandwich) one start alone would depend on the order of the atoms.
//Boys with an empty start: every start is the eigenvectors of the position along a fixed direction. They do not change with the
//rotation the orbitals come in, which differs from platform to platform in a degenerate shell
Localisation localise(const LocalisationProblem &p, const dMatrix2 &start, int restarts = 10);
