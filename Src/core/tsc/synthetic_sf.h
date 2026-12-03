#pragma once
#include <ostream>

struct options;
//-synthetic_sf <wfn> <cif>: |F| of the CIF's crystal model (ADPs, anomalous dispersion, symmetry) with the wavefunction's
//Hirshfeld form factors, on every reflection of the -hkl_min_max box, written as <wfn stem>_synthetic.hkl
int run_synthetic_sf(options& opt, const char*, std::ostream& log);
