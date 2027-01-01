#include "pch.h"
#include "nocv.h"
#include "citations.h"

namespace nocv
{
	dMatrix2 orthogonalised_density(const dMatrix2 &C, const dMatrix2 &S)
	{
		vec w;
		dMatrix2 U;
		la::sym_eig(la::congruence(C, S), w, U);
		err_checkf(w.empty() || w[0] > 1e-8, "NOCV: the occupied orbitals of the fragments are linearly dependent", std::cout);
		const dMatrix2 CU = la::mm(C, U);
		for (double &x : w) x = 1.0 / x;
		return la::mm(la::scale_cols(CU, w), CU, false, true);
	}

	std::vector<pair> pairs(const dMatrix2 &dP, const dMatrix2 &F, const dMatrix2 &S, const ivec &fragment)
	{
		const int n = la::nrows(S), nf = *std::max_element(fragment.begin(), fragment.end()) + 1;
		vec s, w;
		dMatrix2 U, V;
		la::sym_eig(S, s, U);
		const dMatrix2 half = la::sym_function(s, U, [](const double x) { return std::sqrt(x); }), inv = la::sym_function(s, U, [](const double x) { return 1.0 / std::sqrt(x); });
		la::sym_eig(la::congruence(half, dP), w, V);
		const dMatrix2 C = la::mm(inv, V);
		std::vector<pair> res;
		for (int k = 0; k < n / 2 && w[n - 1 - k] > 1e-4; k++) {
			pair p;
			p.v = w[n - 1 - k];
			p.plus = la::col(C, n - 1 - k);
			p.minus = la::col(C, k);
			p.E = p.v * (la::dotv(p.plus, la::mv(F, p.plus)) - la::dotv(p.minus, la::mv(F, p.minus)));
			p.flow.assign(nf, 0.0);
			for (int i = 0; i < n; i++) p.flow[fragment[i]] += p.v * (V(i, n - 1 - k) * V(i, n - 1 - k) - V(i, k) * V(i, k));
			res.push_back(p);
		}
		std::stable_sort(res.begin(), res.end(), [](const pair &a, const pair &b) { return std::abs(a.E) > std::abs(b.E) + 1e-9; });
		return res;
	}

	ivec couple_spins(const ivec &excess, const int total)
	{
		const int n = static_cast<int>(excess.size());
		for (int m = 0; m < (1 << (n - 1)); m++) {
			ivec sign(n, 1);
			int sum = excess[0];
			for (int i = 1; i < n; i++) sign[i] = (m >> (i - 1)) & 1 ? -1 : 1, sum += sign[i] * excess[i];
			if (sum == total) return sign;
		}
		return {};
	}

	void print(const result &r, std::ostream &out)
	{
		constexpr double eV = 27.21138505, kcal = 627.5094740631;
		const auto line = [&](const char *name, const double E) { out << "  " << std::left << std::setw(26) << name << std::right << std::setprecision(4) << std::setw(12) << E * eV << std::setprecision(2) << std::setw(12) << E * kcal << "\n"; };
		out << "\nETS-NOCV: fragments -> parent through the orthogonalised fragment orbitals\n";
		citations::cite(citations::Method::NOCV, out);
		out << std::fixed << "                                      eV    kcal/mol\n";
		line("Delta E(electrostatic)", r.electrostatic);
		line("Delta E(Pauli)", r.pauli);
		line("Delta E(orbital)", r.orbital);
		line("Delta E", r.electrostatic + r.pauli + r.orbital);
		const int ns = static_cast<int>(r.spins.size());
		double sum = 0.0;
		for (int s = 0; s < ns; s++) {
			const std::vector<pair> &p = r.spins[s];
			for (const pair &x : p) sum += (ns == 1 ? 2.0 : 1.0) * x.E;
			out << "\n" << (ns == 1 ? "" : s == 0 ? "alpha\n" : "beta\n") << " NOCV         v          eV    kcal/mol   electrons gained by the fragments\n";
			for (int k = 0; k < static_cast<int>(p.size()) && std::abs(p[k].E) * kcal >= 0.5; k++) {
				const double f = ns == 1 ? 2.0 : 1.0;
				out << std::setw(5) << k + 1 << std::setprecision(4) << std::setw(10) << f * p[k].v << std::setw(12) << f * p[k].E * eV << std::setprecision(2) << std::setw(12) << f * p[k].E * kcal << "  " << std::setprecision(4);
				for (const double q : p[k].flow) out << std::setw(10) << (std::abs(f * q) < 5e-5 ? 0.0 : f * q);
				out << "\n";
			}
		}
		out << "\n";
		line("sum of all NOCV", sum);
		out << "  The sum and Delta E(orbital) differ by the third order of a functional's XC energy, for HF they agree.\n";
	}
}
