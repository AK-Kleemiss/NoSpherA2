#pragma once
//Aromaticity of every ring: PDI (six-membered rings), FLU, HOMA and the multi-centre bond index ICOBI(n).
#include "convenience.h"
#include "b2c.h"
#include <iosfwd>

class WFN;

//All shortest cycles through each bond, atoms in ring order, each ring once; none longer than longest
ivec2 smallest_rings(const ivec2 &neighbours, int longest = 10);
//The same, and after them the rings of the graph without its metals: in a sandwich M-C-C is shorter than the ring of the ligand.
//Si and the heavier non-metals are taken out where they bind four or more atoms of a ring (eta^4 and up), as in CpSi+
ivec2 rings_and_ligand_rings(const ivec2 &neighbours, const ivec &Z);

//delta of the bond a-b in benzene, pyridine or borazine, 0 for other atomic numbers
double ring_reference_di(int Za, int Zb);

struct ring_indices
{
	double PDI, FLU, HOMA, ICOBI;  //NaN where the index is not defined for the ring
};
//di(A,B) between atoms, valence[A] = sum_B di(A,B) over every other basin. PDI, FLU and HOMA only
ring_indices ring_aromaticity(const WFN &wavy, const ivec &ring, const dMatrix2 &di, const vec &valence);

//Rings of the bond paths (atom pairs) with delta >= 0.25, and their indices. basin_atom: -1 for a basin without a nucleus
void report_rings(const WFN &wavy, const delocalization_result &r, const ivec &basin_atom, const std::vector<std::array<int, 2>> &paths, std::ostream &out);
