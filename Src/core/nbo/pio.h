#pragma once
#include "convenience.h"
#include "cobi.h"
#include <filesystem>
#include <iosfwd>

class WFN;
struct properties_options;

//Principal interacting orbitals after Zhang, Sheong and Lin, Chem. Eur. J. 24 (2018) 9639: the singular vectors of the block of the
//density matrix between two fragments, in natural atomic orbitals. They pair one orbital of A with one of B, and the squares of the
//singular values add up to the bond index between the fragments.

struct PioPair {
	double index = 0.0;                 //its part of the bond index
	std::array<double, 2> n{};          //electrons in the orbital of A and of B
	std::array<vec, 2> u;               //(function) the two orbitals in the basis of the CobiResult
};

//Checks the 0-based atoms of one or two fragments and makes a missing second one of all other atoms
void complete_fragments(const std::string &flag, ivec2 &fragments, int ncen);
//Pairs of spin s by falling index; r in the NAO basis
std::vector<PioPair> principal_interacting_orbitals(const CobiResult &r, int s, const ivec &A, const ivec &B);
//fragments: one or two lists of 0-based atoms, a missing B being all other atoms. cubes: pairs to write as <stem>_PIO_<k>_A.cube and _B.cube
void pio_report(const WFN &wavy, ivec2 fragments, int cubes, const properties_options &grid, const std::filesystem::path &stem, std::ostream &out);
