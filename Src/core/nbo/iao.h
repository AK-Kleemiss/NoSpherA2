#pragma once
#include "convenience.h"

class WFN;

//Intrinsic atomic orbitals after Knizia, J. Chem. Theory Comput. 9 (2013) 4834: the MINAO free-atom functions
//polarised so that they span one spin's occupied orbitals exactly. AO rows are in Int_Params order and carry the
//phases of the wavefunction's own coefficients.

struct IAOBasis {
	ivec mos;                //the occupied MOs spanned, in WFN MO order
	ivec ao_atom, iao_atom;  //atom of every AO and IAO
	ivec iao_l;
	dMatrix2 S;              //(AO, AO) overlap
	dMatrix2 C;              //(AO, MO) every orbital of this spin, in WFN MO order
	dMatrix2 Cocc;           //(AO, k) the columns of C named by mos
	dMatrix2 A;              //(AO, IAO), A^T S A = 1
	dMatrix2 B;              //(IAO, k) = A^T S Cocc, orthonormal columns
	dMatrix2 Bw;             //(IAO, k) the same over occupancy-weighted IAOs, for the charges only
	bvec flip;               //AOs whose sign is opposite to BITE's
};

//Coefficients (AO in Int_Params order, MO) of the orbitals of one spin, mos their WFN indices; empty if the reader kept none
//over the contracted basis
dMatrix2 pure_mo_coefficients(const WFN &wavy, int spin, ivec &mos);
//Why this wavefunction has no IAOs, "" if it has: fractional occupations, no pure coefficients, or an element MINAO lacks
std::string iao_refusal(const WFN &wavy);
IAOBasis intrinsic_atomic_orbitals(const WFN &wavy, int spin = 0);
