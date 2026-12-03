#pragma once
#include "convenience.h"
#include <filesystem>

struct options;
class structure_factors;
//-synthetic_sf <wfn> <cif>: |F| of the CIF's crystal model (ADPs, anomalous dispersion, symmetry) with the wavefunction's
//Hirshfeld form factors, on every reflection of the -hkl_min_max box, written as <wfn stem>_synthetic.hkl
int run_synthetic_sf(options& opt, const char*, std::ostream& log);
//the form factors of the CIF's asymmetric unit atoms on hkl_enlarged from a cube of the whole cell: each cube atom's Hirshfeld
//share (periodic Thakkar promolecule), transformed about the atom and averaged over its copies; sf needs its phases
cvec2 periodic_form_factors(structure_factors& sf, const std::filesystem::path& cube, const int threads, std::ostream& log);
