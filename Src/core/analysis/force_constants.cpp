#include "pch.h"
#include "force_constants.h"
#include "constants.h"
#include "citations.h"
#include "dense_la.h"
#include "topology.h"

using namespace la;

std::vector<bond_force> relaxed_force_constants(const ivec &Z, const vec &xyz, const dMatrix2 &H)
{
	const int na = static_cast<int>(Z.size()), n = 3 * na;
	vec2 rigid;
	for (int t = 0; t < 6; t++) {
		vec q(n, 0.0);
		for (int a = 0; a < na; a++) {
			if (t < 3) q[3 * a + t] = 1.0;
			else {
				const int i = (t + 1) % 3, j = (t + 2) % 3;
				q[3 * a + i] = -(xyz[3 * a + j] - xyz[j]), q[3 * a + j] = xyz[3 * a + i] - xyz[i];
			}
		}
		const double before = norm(q);
		for (const vec &p : rigid) q = axpby(1.0, q, -dotv(p, q), p);
		//a rotation about the axis of a linear molecule is none
		if (norm(q) > 1e-4 * before && before > 0.0) rigid.push_back(axpby(1.0 / norm(q), q, 0.0, q));
	}
	dMatrix2 P = identity(n), R(n, n), V;
	for (const vec &q : rigid)
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) P(i, j) -= q[i] * q[j], R(i, j) += q[i] * q[j];
	vec w;
	err_checkf(sym_eig(add(congruence(P, H), R), w, V), "The Hessian could not be diagonalised", std::cout);
	std::vector<topology::nucleus> atoms;
	for (int a = 0; a < na; a++) atoms.push_back({ { xyz[3 * a], xyz[3 * a + 1], xyz[3 * a + 2] }, Z[a] });
	topology::options radii;
	const auto bonded = [&](const int a, const int b) { return topology::covalently_bonded(atoms[a], atoms[b], radii); };
	const auto polar = [&](const int a) { return Z[a] > 6 && Z[a] < 10; };
	std::vector<bond_force> res;
	for (int a = 0; a < na; a++)
		for (int b = a + 1; b < na; b++) {
			const double d = array_length(atoms[a].pos, atoms[b].pos);
			bool hb = false;
			if (!bonded(a, b)) {
				const int h = Z[a] == 1 ? a : b, y = h == a ? b : a;
				if (Z[h] != 1 || !polar(y) || constants::bohr2ang(d) > 2.5) continue;
				bool geminal = false;
				for (int c = 0; c < na; c++)
					if (c != h && bonded(h, c)) hb = hb || polar(c), geminal = geminal || (c != y && bonded(c, y));
				if (!hb || geminal) continue;
			}
			double compliance = 0.0;
			for (int k = 0; k < n; k++) {
				double p = 0.0;
				for (int x = 0; x < 3; x++) p += (V(3 * b + x, k) - V(3 * a + x, k)) * (atoms[b].pos[x] - atoms[a].pos[x]) / d;
				compliance += p * p / w[k];
			}
			//hartree/bohr^2 to mdyn/Angstrom
			res.push_back({ a, b, d, 15.56893 / compliance, hb });
		}
	return res;
}

void print_force_constants(const ivec &Z, const vec &xyz, const dMatrix2 &H, const double max_gradient, std::ostream &out)
{
	const std::ios_base::fmtflags flags = out.flags();
	const std::streamsize digits = out.precision();
	out << "\nRelaxed force constants of the bonds (inverse compliance constants), mdyn/A = 100 N/m:\n";
	citations::cite(citations::Method::Compliance, out);
	if (max_gradient > 1e-3)
		out << "  WARNING: the largest gradient is " << std::scientific << std::setprecision(1) << max_gradient << std::defaultfloat
			<< " hartree/bohr, not a stationary point of this method: use task = \"opt+freq\"\n";
	out << "  bond                 d / A         k\n" << std::fixed;
	for (const bond_force &f : relaxed_force_constants(Z, xyz, H)) {
		const auto label = [&](const int a) { return std::string(constants::atnr2letter(Z[a])) + std::to_string(a + 1); };
		out << "  " << std::left << std::setw(16) << label(f.a) + (f.hydrogen ? "..." : "-") + label(f.b) << std::right << std::setw(10) << std::setprecision(4) << constants::bohr2ang(f.d)
			<< std::setw(10) << std::setprecision(3) << f.k << "\n";
	}
	out.flags(flags);
	out.precision(digits);
}
