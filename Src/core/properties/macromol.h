#pragma once
#include "convenience.h"
#include "gaussian_atom.h"
#include "cube.h"

//Cell-listed properties of a fitted macromolecular density. The plain cube and surface-ESP paths visit
//every atom at every point, which is quadratic in system size; these visit per point only the atoms whose
//cutoff sphere can reach it, and give the surface ESP a point-charge far field.
namespace macromol
{
	//Atoms binned into cubic cells of edge cell_h (bohr): a cell lists, ascending, every atom whose density
	//cutoff sphere (radius sqrt(r2_max), at least pad) touches it, so a point in the cell sums exactly the
	//atoms the plain loop would keep and sees every atom within pad for the visibility test
	struct AtomCells
	{
		AtomCells(const aux_density_table& t, double pad, double h = 12.0);
		const ivec& at(const d3& p) const
		{
			int c[3];
			for (int i = 0; i < 3; i++) {
				c[i] = static_cast<int>((p[i] - lo[i]) / cell_h);
				if (p[i] < lo[i] || c[i] >= n[i]) return none;
			}
			return cells[(c[0] * n[1] + c[1]) * n[2] + c[2]];
		}
		double cell_h;
		d3 lo{};
		std::array<int, 3> n{};
		std::vector<ivec> cells;
		ivec none;
	};
	//Above this atom count properties_calculation takes the cell-listed rho in place of the plain one
	constexpr int CELL_THRESHOLD = 10000;
	//Calc_Rho of the fitted density through AtomCells: per point the same atoms in the same order as the
	//plain loop, so the cube matches it to the last bit; radius is the visibility radius in Angstrom
	void Calc_Rho_cells(cube& CubeRho, const Gaussian_Molecule& m, double radius, std::ostream& file);
	//ESP whose far field is each atom's net point charge (Z less its fitted electrons): exact shells within
	//r_far (bohr), q/r beyond; the leading error is the dipole tail of the first excluded atoms ~ p/r_far^2
	struct FarFieldESP
	{
		FarFieldESP(const Gaussian_Molecule& m, double r_far);
		double operator()(const d3& p) const;
		const Gaussian_Molecule& mol;
		vec q;
		double r2_far;
	};
}
