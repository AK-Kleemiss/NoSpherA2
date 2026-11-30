#pragma once
#include "convenience.h"
#include "integration_params.h"
#include <bite/basis.hpp>

//The integrals of an Int_Params basis on bite. Its coefficients are taken as they stand (bite's Raw mode), so every
//normalisation Int_Params applies per file format carries over; spherical p is (y, z, x), m = -l..l
enum class Int2C { Overlap_SPH, Overlap_CRT, Coulomb_SPH, Coulomb_CRT, Dipole_SPH };
enum class Int3C { Coulomb_SPH, Coulomb_CRT, Overlap_SPH };

bite::Basis bite_basis(const Int_Params& params, const bool spherical);
//Shell offsets in spherical or cartesian functions, nbas + 1 entries
ivec shell_offsets(const Int_Params& params, const bool spherical);
//The full matrix, element (i, j) at i + j * n; Dipole_SPH gives x, y, z blocks one after the other (origin 0).
//split > 0: only the block shells [0, split) x [split, nbas), element (i, j) at i + j * rows
void compute2C(const Int2C op, const Int_Params& params, vec& ret, const int split = 0);
//rho_P = sum_ab D_ab (ab|P) for every aux function P, with the charge-weighted Schwarz screening when sensitivity is given
void computeRho(const Int3C op, const Int_Params& orb, const Int_Params& aux, const dMatrix2& dm, vec& rho, const vec* sensitivity = nullptr);
