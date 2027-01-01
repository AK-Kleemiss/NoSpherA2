#pragma once
#include "convenience.h"
#include "dense_la.h"

class WFN;

//V = sum_A Z_A / |r - R_A| - int rho(r') / |r - r'| in atomic units, without the nucleus the point sits on
struct point_field
{
	double V = 0.0;
	d3 E{};          //-grad V
	dMatrix2 q;      //d2V / dx_i dx_j without its trace, the contact term 4 pi rho
	d3 principal{};  //eigenvalues of q, |xx| <= |yy| <= |zz|
	double eta = 0.0;//(xx - yy) / zz
};

//from the density matrix on bite; empty without one (.wfn, .wfx). An ECP counts as its reduced nuclear charge
std::vector<point_field> electrostatics_at(const WFN &wavy, const std::vector<d3> &points);

//Table of the nuclei and of the bond critical points (position and the two atoms of the path)
void report_electrostatics(const WFN &wavy, const std::vector<std::pair<d3, std::array<int, 2>>> &bonds, std::ostream &out);
