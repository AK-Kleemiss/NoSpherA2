#include "pch.h"
#include "electrostatics.h"
#include "wfn_class.h"
#include "gto_integrals.h"
#include "citations.h"
#include <bite/point_potential.hpp>

//Nuclear quadrupole moments in barn of the isotope NMR or NQR measures, H to Kr, signs as tabulated by Stone, At. Data Nucl. Data
//Tables 111-112 (2016) 1; Fe is the 14.4 keV state of the Moessbauer nucleus
static const std::map<int, std::pair<int, double>> quadrupole_moments = {
	{1, {2, 0.00286}}, {3, {7, -0.0400}}, {4, {9, 0.0529}}, {5, {11, 0.0406}}, {7, {14, 0.02044}}, {8, {17, -0.0256}}, {10, {21, 0.102}},
	{11, {23, 0.104}}, {12, {25, 0.199}}, {13, {27, 0.1466}}, {16, {33, -0.0678}}, {17, {35, -0.0817}}, {19, {39, 0.0585}}, {20, {43, -0.0408}},
	{21, {45, -0.220}}, {22, {47, 0.302}}, {23, {51, -0.052}}, {24, {53, -0.150}}, {25, {55, 0.330}}, {26, {57, 0.160}}, {27, {59, 0.420}},
	{28, {61, 0.162}}, {29, {63, -0.220}}, {30, {67, 0.150}}, {31, {71, 0.107}}, {32, {73, -0.196}}, {33, {75, 0.311}}, {35, {79, 0.313}}, {36, {83, 0.259}} };

std::vector<point_field> electrostatics_at(const WFN &wavy, const std::vector<d3> &points)
{
	dMatrix2 D = wavy.get_dm();
	const int np = static_cast<int>(points.size());
	if (D.extent(0) == 0 || np == 0) return {};
	const Int_Params params(wavy);
	const bite::Basis basis = bite_basis(params, true);
	const int n = static_cast<int>(D.extent(0)), ncen = wavy.get_ncen();
	err_checkf(static_cast<int>(basis.nbf()) == n, "Electrostatics: the density matrix does not fit the basis", std::cout);
	if (origin_has_orca_pure_phases(wavy.get_origin())) {
		const ivec bas = params.get_bas();
		bvec flip;
		for (int s = 0; s < static_cast<int>(params.get_nbas()); s++)
			for (int m = -bas[8 * s + 1]; m <= bas[8 * s + 1]; m++) flip.push_back(orca_pure_sign_flips(m));
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++)
				if (flip[i] != flip[j]) D(i, j) = -D(i, j);
	}
	//D = sum_k w_k v_k v_k^T: V and E are quadratic forms in the v_k, the same for every point
	vec w;
	dMatrix2 v;
	la::sym_eig(D, w, v);
	ivec occ;
	for (int k = 0; k < n; k++)
		if (std::abs(w[k]) > 1e-12) occ.push_back(k);
	const int no = static_cast<int>(occ.size()), step = 64;
	vec xyz(3 * np), h(6 * np);
	for (int p = 0; p < np; p++)
		for (int x = 0; x < 3; x++) xyz[3 * p + x] = points[p][x];
	bite::contract_point_potential_hessian(basis, np, xyz.data(), D.data(), h.data());
	std::vector<point_field> res(np);
	for (int p0 = 0; p0 < np; p0 += step) {
		const int m = std::min(step, np - p0);
		vec F(static_cast<size_t>(no) * m * n), G(F.size()), centre(3 * ncen * no), point(3 * m * no);
		for (int k = 0; k < no; k++)
			for (int p = 0; p < m; p++)
				for (int i = 0; i < n; i++) F[(static_cast<size_t>(k) * m + p) * n + i] = v(i, occ[k]);
		bite::contract_point_potential(basis, m, xyz.data() + 3 * p0, no, F.data(), G.data());
		bite::contract_point_potential_gradient(basis, std::span<const double>(xyz.data() + 3 * p0, 3 * m), no, F, F, centre, point);
		for (int k = 0; k < no; k++)
			for (int p = 0; p < m; p++) {
				const size_t o = (static_cast<size_t>(k) * m + p) * n;
				res[p0 + p].V -= w[occ[k]] * std::inner_product(F.begin() + o, F.begin() + o + n, G.begin() + o, 0.0);
				for (int x = 0; x < 3; x++) res[p0 + p].E[x] += w[occ[k]] * point[3 * (k * m + p) + x];
			}
	}
	for (int p = 0; p < np; p++) {
		point_field &f = res[p];
		f.q = dMatrix2(3, 3);
		const double *e = h.data() + 6 * p, tr = (e[0] + e[3] + e[5]) / 3.0;
		const int at[3][3] = { {0, 1, 2}, {1, 3, 4}, {2, 4, 5} };
		for (int x = 0; x < 3; x++)
			for (int y = 0; y < 3; y++) f.q(x, y) = (x == y ? tr : 0.0) - e[at[x][y]];
		for (int a = 0; a < ncen; a++) {
			const d3 c = wavy.get_atom_pos(a), r{ points[p][0] - c[0], points[p][1] - c[1], points[p][2] - c[2] };
			const double d2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2], d = std::sqrt(d2), Z = wavy.get_atom_charge(a) - wavy.get_atom_ECP_electrons(a);
			if (d < 1e-6) continue;
			f.V += Z / d;
			for (int x = 0; x < 3; x++) {
				f.E[x] += Z * r[x] / (d2 * d);
				for (int y = 0; y < 3; y++) f.q(x, y) += Z * (3.0 * r[x] * r[y] - (x == y ? d2 : 0.0)) / (d2 * d2 * d);
			}
		}
		vec ev;
		dMatrix2 axes;
		la::sym_eig(f.q, ev, axes);
		std::sort(ev.begin(), ev.end(), [](const double a, const double b) { return std::abs(a) < std::abs(b); });
		for (int x = 0; x < 3; x++) f.principal[x] = ev[x];
		f.eta = std::abs(ev[2]) > 1e-4 ? (ev[0] - ev[1]) / ev[2] : 0.0;
	}
	return res;
}

void report_electrostatics(const WFN &wavy, const std::vector<std::pair<d3, std::array<int, 2>>> &bonds, std::ostream &out)
{
	const int ncen = wavy.get_ncen();
	std::vector<d3> points;
	for (int a = 0; a < ncen; a++) points.push_back(wavy.get_atom_pos(a));
	for (const auto &b : bonds) points.push_back(b.first);
	const std::vector<point_field> f = electrostatics_at(wavy, points);
	if (f.empty()) return;
	const std::ios_base::fmtflags flags = out.flags();
	const std::streamsize digits = out.precision();
	const auto name = [&](const int a) { return wavy.get_atom_label(a) + std::to_string(a); };
	const auto line = [&](const std::string &label, const point_field &p) {
		out << "  " << std::left << std::setw(14) << label << std::right << std::setprecision(5) << std::setw(13) << p.V << std::setw(12) << std::hypot(p.E[0], p.E[1], p.E[2]);
	};
	out << "\nElectrostatic potential V, field |E| and, at the nuclei, the largest principal value Vzz of the field gradient (e/bohr^3):\n";
	citations::cite(citations::Method::ESP, out);
	citations::cite(citations::Method::EFG, out);
	out << "  nucleus (without its own charge)\n                            V         |E|         Vzz     eta   C_Q / MHz\n" << std::fixed;
	for (int a = 0; a < ncen; a++) {
		const int Z = wavy.get_atom_charge(a);
		const bool all_electron = wavy.get_atom_ECP_electrons(a) == 0;
		line(name(a), f[a]);
		if (all_electron) out << std::setw(12) << f[a].principal[2] << std::setprecision(3) << std::setw(8) << f[a].eta;
		else out << std::setw(12) << "-" << std::setw(8) << "-";
		if (const auto q = quadrupole_moments.find(Z); q != quadrupole_moments.end() && all_electron) {
			//e^2 a0^-3 barn / h = 234.9648 MHz; for Fe the splitting e Q Vzz / 2 sqrt(1 + eta^2 / 3) as a Doppler velocity
			if (Z == 26) out << std::setw(12) << "-" << "  57Fe splitting " << 1.617 * std::abs(f[a].principal[2]) * std::sqrt(1.0 + f[a].eta * f[a].eta / 3.0) << " mm/s";
			else out << std::setw(12) << 234.9648 * q->second.second * f[a].principal[2] << "  " << q->second.first << constants::atnr2letter(Z);
		}
		out << "\n";
	}
	if (!bonds.empty()) out << "  bond critical point\n";
	for (int b = 0; b < static_cast<int>(bonds.size()); b++) {
		line(name(bonds[b].second[0]) + "-" + name(bonds[b].second[1]), f[ncen + b]);
		out << "\n";
	}
	out << std::endl;
	out.flags(flags);
	out.precision(digits);
}
