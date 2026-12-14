#include "pch.h"
#include "macromol.h"
#include "aux_density.h"
#include "properties.h"

namespace macromol
{
	AtomCells::AtomCells(const aux_density_table& t, double pad, double h) : cell_h(h)
	{
		err_checkf(t.n_at > 0, "No atoms to bin into cells", std::cout);
		d3 hi{};
		for (int i = 0; i < 3; i++) lo[i] = DBL_MAX, hi[i] = -DBL_MAX;
		vec reach(t.n_at);
		for (int a = 0; a < t.n_at; a++) {
			reach[a] = std::max(sqrt(t.r2_max[a]), pad);
			const double c[3] = { t.cx[a], t.cy[a], t.cz[a] };
			for (int i = 0; i < 3; i++) {
				lo[i] = std::min(lo[i], c[i] - reach[a]);
				hi[i] = std::max(hi[i], c[i] + reach[a]);
			}
		}
		size_t n_cells = 1;
		for (int i = 0; i < 3; i++) {
			n[i] = std::max(1, static_cast<int>((hi[i] - lo[i]) / cell_h) + 1);
			n_cells *= n[i];
		}
		cells.resize(n_cells);
		for (int a = 0; a < t.n_at; a++) {
			const double c[3] = { t.cx[a], t.cy[a], t.cz[a] };
			int c0[3], c1[3];
			for (int i = 0; i < 3; i++) {
				c0[i] = std::max(0, static_cast<int>((c[i] - reach[a] - lo[i]) / cell_h));
				c1[i] = std::min(n[i] - 1, static_cast<int>((c[i] + reach[a] - lo[i]) / cell_h));
			}
			for (int x = c0[0]; x <= c1[0]; x++)
				for (int y = c0[1]; y <= c1[1]; y++)
					for (int z = c0[2]; z <= c1[2]; z++)
						cells[(x * (size_t)n[1] + y) * n[2] + z].push_back(a);
		}
	}

	void Calc_Rho_cells(cube& CubeRho, const Gaussian_Molecule& m, double radius, std::ostream& file)
	{
		_time_point start = get_time();
		const double r = constants::ang2bohr(radius);
		const aux_density_table& t = m.table();
		const AtomCells cells(t, r);
		const double r2_vis = r * r;
		const double* coefs = m.coefficients().data();
		CubeRho.evaluate_on_grid([&](const d3& p) {
			const ivec& ids = cells.at(p);
			bool visible = false;  //near/far are windef.h macros
			for (size_t k = 0; k < ids.size() && !visible; k++) {
				const int a = ids[k];
				const double dx = p[0] - t.cx[a], dy = p[1] - t.cy[a], dz = p[2] - t.cz[a];
				visible = dx * dx + dy * dy + dz * dz < r2_vis;
			}
			if (!visible) return 0.0;
			return aux_density::at(p[0], p[1], p[2], t.n_at, t.cx.data(), t.cy.data(), t.cz.data(), t.r2_max.data(),
				t.sh_start.data(), t.sh_l.data(), t.pr_start.data(), t.coef_off.data(), t.pr_exp.data(), t.pr_norm.data(),
				coefs, t.sh_r2.data(), ids.data(), static_cast<int>(ids.size()));
		}, false);
		_time_point end = get_time();
		print_time(start, end, file);
	}

	FarFieldESP::FarFieldESP(const Gaussian_Molecule& m, double r_far) : mol(m), r2_far(r_far * r_far)
	{
		const vec pops = m.populations();
		const std::vector<atom>& ats = *m.basis().get_atoms_ptr();
		q.resize(pops.size());
		//populations() adds the ECP electrons back, the table Z leaves them out: both out for the net charge
		for (size_t a = 0; a < q.size(); a++) q[a] = m.table().Z[a] - (pops[a] - ats[a].get_ECP_electrons());
	}

	double FarFieldESP::operator()(const d3& p) const
	{
		const aux_density_table& t = mol.table();
		static thread_local ivec near_ids;
		near_ids.clear();
		double esp = 0.0;
		for (int a = 0; a < t.n_at; a++) {
			const double dx = p[0] - t.cx[a], dy = p[1] - t.cy[a], dz = p[2] - t.cz[a], r2 = dx * dx + dy * dy + dz * dz;
			if (r2 < r2_far) near_ids.push_back(a);
			else esp += q[a] / sqrt(r2);
		}
		return esp + aux_density::esp_at(p[0], p[1], p[2], t.n_at, t.cx.data(), t.cy.data(), t.cz.data(), t.Z.data(),
			t.sh_start.data(), t.sh_l.data(), t.pr_start.data(), t.coef_off.data(), t.pr_exp.data(), t.pr_norm.data(),
			mol.coefficients().data(), near_ids.data(), static_cast<int>(near_ids.size()));
	}
}
