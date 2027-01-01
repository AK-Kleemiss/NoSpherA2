#pragma once
#include "convenience.h"
#include <dusk/scf.hpp>

//embedding_* keys of an -occ input. kind: salted = the neighbours' density from the model's coefficients of the central atoms, charges = point
//charges from a file (one per central atom), self = the density of the SCF itself, fitted in the df-basis at every iteration.
//radius (Angstrom): neighbour atoms closer than this to a central atom enter with their density, those up to cutoff (by centroids) with
//charge, dipole and quadrupole. repulsion: K in K Int rho_A rho_B (Hartree bohr^3), 0 = electrostatics alone, with which
//diffuse functions collapse onto the neighbours. Provisional: three crystals, PBE0/def2-TZVP
//cycle: the neighbours have the density that the previous cycle of a refinement wrote to density (<toml stem>.owf.tshb), without that file the one of
//kind; nothing iterates inside an SCF. partners: xyz files of the other molecules of the asymmetric unit when each has an SCF of its own; their densities
//are the <xyz stem>.owf.tshb beside them, else predicted
//response: share of the induced atomic dipoles (D4 polarisabilities) that is added to a prediction, which holds some of them already; 0 = the prediction as it is
struct embedding_task {
	std::string kind;
	std::filesystem::path cif, source, density;
	pathvec partners;
	bool cycle = false;
	double radius = 5.0, cutoff = 20.0, repulsion = 3.0, response = 0.7;
};
//Adds the field of the crystal to scf, whose molecule (with the partners) has to hold the whole asymmetric unit in the CIF's cartesian frame. Every other
//molecule is an image of it: one set of coefficients, rotated. The lattice sum runs over whole images in a sphere (faded over its outer half), and
//the field 4 pi P / 3 takes it to the tin-foil limit (no macroscopic field), which only polar space groups need
void add_crystal_embedding(const embedding_task& task, dusk::SCF& scf, std::ostream& log);
//The density D of scf fitted in basis as a .tshb, the input of the next cycle
void write_cycle_density(const embedding_task& task, const dusk::SCF& scf, const dusk::Matrix& D, const std::string& basis, std::ostream& log);
