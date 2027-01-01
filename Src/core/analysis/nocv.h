#pragma once
//ETS-NOCV of Mitoraj, Michalak and Ziegler: the deformation density from the orthogonalised fragment orbitals to the
//molecule in the pairs of natural orbitals for chemical valence, each with its share of the orbital energy
#include "convenience.h"
#include "dense_la.h"

namespace nocv
{
	//Delta P = v (phi+ phi+^T - phi- phi-^T) + ..., E = v (<phi+|F|phi+> - <phi-|F|phi->) in hartree, for one spin
	struct pair
	{
		double v = 0.0, E = 0.0;
		vec plus, minus;  //AO coefficients
		vec flow;         //electrons each fragment gains, Loewdin populations
	};

	//The occupied orbitals C (AO x n) of the fragments side by side, orthogonalised symmetrically, give the density C (C^T S C)^-1 C^T
	dMatrix2 orthogonalised_density(const dMatrix2 &C, const dMatrix2 &S);

	//dP and the transition state Fock matrix of one spin; fragment[i] of every AO. Pairs by falling |E|, those with v < 1e-4 left out
	std::vector<pair> pairs(const dMatrix2 &dP, const dMatrix2 &F, const dMatrix2 &S, const ivec &fragment);

	//+1 or -1 per fragment so that the unpaired electrons excess[i] add up to total; the first stays as it is. Empty: impossible
	ivec couple_spins(const ivec &excess, int total);

	struct result
	{
		double electrostatic = 0.0, pauli = 0.0, orbital = 0.0;  //hartree
		std::vector<std::vector<pair>> spins;                    //one restricted (v and E of one spin), two unrestricted
	};

	void print(const result &r, std::ostream &out);
}
