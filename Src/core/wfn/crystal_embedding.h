#pragma once
#include "convenience.h"
#include <dusk/scf.hpp>

//embedding_* keys of an -occ input. kind: salted = the neighbours' density from the model's coefficients of the central atoms, charges = point
//charges from a file (one per central atom), self = the density of the SCF itself, fitted in the df-basis at every iteration.
//radius (Angstrom): neighbour atoms closer than this to a central atom enter with their density, those up to cutoff (by centroids) with
//charge, dipole and quadrupole. repulsion: K in K Int rho_A rho_B (Hartree bohr^3), 0 = electrostatics alone, with which
//diffuse functions collapse onto the neighbours
struct embedding_task {
	std::string kind;
	std::filesystem::path cif, source;
	double radius = 5.0, cutoff = 20.0, repulsion = 3.0;
};
//Adds the field of the crystal to scf, whose molecule has to hold the whole asymmetric unit in the CIF's cartesian frame. Every other
//molecule is an image of it: one set of coefficients, rotated. The lattice sum runs over whole images in a sphere (faded over its outer half), and
//the field
//4 pi P / 3 takes it to the tin-foil limit (no macroscopic field), which only polar space groups need
void add_crystal_embedding(const embedding_task& task, dusk::SCF& scf, std::ostream& log);
