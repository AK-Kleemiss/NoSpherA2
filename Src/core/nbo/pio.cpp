#include "pch.h"
#include "pio.h"
#include "wfn_class.h"
#include "constants.h"
#include "citations.h"
#include "dense_la.h"
#include "properties.h"
#include "cube.h"

using namespace la;

std::vector<PioPair> principal_interacting_orbitals(const CobiResult &r, const int s, const ivec &A, const ivec &B)
{
	const int nf = static_cast<int>(r.atom.size());
	const dMatrix2 &P = r.P[s];
	std::array<ivec, 2> f;
	for (int m = 0; m < nf; m++)
		if (std::find(A.begin(), A.end(), r.atom[m]) != A.end()) f[0].push_back(m);
		else if (std::find(B.begin(), B.end(), r.atom[m]) != B.end()) f[1].push_back(m);
	const int fewer = f[0].size() > f[1].size(), nr = static_cast<int>(f[fewer].size()), nc = static_cast<int>(f[1 - fewer].size());
	dMatrix2 M(nr, nc), V;
	for (int i = 0; i < nr; i++)
		for (int j = 0; j < nc; j++) M(i, j) = P(f[fewer][i], f[1 - fewer][j]);
	vec w;
	err_checkf(sym_eig(mm(M, M, false, true), w, V), "PIO: the density block could not be diagonalised", std::cout);
	const dMatrix2 U = mm(M, V, true);
	std::vector<PioPair> res;
	for (int k = nr - 1; k >= 0 && w[k] > 1e-10; k--) {
		PioPair p;
		p.index = 2.0 * r.weight * w[k];
		p.u[0].assign(nf, 0.0), p.u[1].assign(nf, 0.0);
		for (int i = 0; i < nr; i++) p.u[fewer][f[fewer][i]] = V(i, k);
		for (int j = 0; j < nc; j++) p.u[1 - fewer][f[1 - fewer][j]] = U(j, k) / std::sqrt(w[k]);
		for (int x = 0; x < 2; x++) p.n[x] = r.weight * dotv(p.u[x], mv(P, p.u[x]));
		res.push_back(p);
	}
	return res;
}

void complete_fragments(const std::string &flag, ivec2 &fragments, const int ncen)
{
	ivec seen(ncen, 0);
	for (const ivec &f : fragments)
		for (const int a : f) {
			err_checkf(a >= 0 && a < ncen, flag + ": atom " + std::to_string(a + 1) + " does not exist, there are " + std::to_string(ncen), std::cout);
			err_checkf(seen[a]++ == 0, flag + ": atom " + std::to_string(a + 1) + " is named twice", std::cout);
		}
	if (fragments.size() == 1) {
		fragments.emplace_back();
		for (int a = 0; a < ncen; a++)
			if (!seen[a]) fragments[1].push_back(a);
	}
	err_checkf(!fragments[1].empty(), flag + ": fragment A is the whole molecule", std::cout);
}

void pio_report(const WFN &wavy, ivec2 fragments, const int cubes, const properties_options &grid, const std::filesystem::path &stem, std::ostream &out)
{
	using namespace std;
	err_checkf(!fragments.empty(), "-pio_cube needs -pio with the fragments", cout);
	const int ncen = wavy.get_ncen();
	complete_fragments("-pio", fragments, ncen);
	const CobiResult r = cobi_matrices(wavy, CobiBasis::NAO);
	const auto label = [&](const int a) { return string(constants::atnr2letter(wavy.get_atom_charge(a))) + to_string(a + 1); };
	const ios_base::fmtflags flags = out.flags();
	const streamsize digits = out.precision();
	out << "\nPrincipal interacting orbitals (PIO)\n";
	citations::cite(citations::Method::PIO, out);
	for (int x = 0; x < 2; x++) {
		double q = 0.0;
		out << "  Fragment " << "AB"[x] << ":";
		for (const int a : fragments[x]) out << " " << label(a), q += r.charge[a];
		out << "   NPA charge " << fixed << setprecision(4) << (std::abs(q) < 5e-5 ? 0.0 : q) << "\n";
	}
	const int ns = static_cast<int>(r.P.size());
	static const char *ls = "spdfghik";
	double total = 0.0;
	vector<vector<PioPair>> pairs;
	for (int s = 0; s < ns; s++) {
		pairs.push_back(principal_interacting_orbitals(r, s, fragments[0], fragments[1]));
		for (const PioPair &p : pairs[s]) total += p.index;
	}
	out << "  Bond index between the fragments: " << total << "\n";
	for (int s = 0; s < ns; s++) {
		out << "\n" << (ns == 1 ? "" : s == 0 ? "alpha\n" : "beta\n") << "  PIO     index       %      n(A)      n(B)   composition: A | B (the largest shares, >= 5 %)\n";
		for (int k = 0; k < static_cast<int>(pairs[s].size()) && pairs[s][k].index >= 0.005; k++) {
			const PioPair &p = pairs[s][k];
			out << setw(5) << k + 1 << setw(10) << setprecision(4) << p.index << setw(8) << setprecision(2) << 100.0 * p.index / total << setprecision(4);
			for (const double v : p.n) out << setw(10) << v;
			out << setprecision(0);
			for (int x = 0; x < 2; x++) {
				map<pair<int, int>, double> share;
				for (int m = 0; m < static_cast<int>(r.atom.size()); m++) share[{r.atom[m], r.l[m]}] += p.u[x][m] * p.u[x][m];
				vector<pair<double, string>> c;
				for (const auto &v : share)
					if (v.second >= 0.05) c.push_back({v.second, label(v.first.first) + " " + ls[v.first.second]});
				stable_sort(c.begin(), c.end(), [](const auto &a, const auto &b) { return a.first > b.first + 1e-6; });
				out << (x ? " |" : "  ");
				for (int i = 0; i < static_cast<int>(c.size()) && i < 4; i++) out << " " << c[i].second << " " << 100.0 * c[i].first << "%";
				if (c.size() > 4) out << " ...";
			}
			out << "\n";
		}
	}
	if (cubes > 0) {
		err_checkf(!r.C.empty(), "-pio_cube needs all orbitals of the SCF, which this file does not hold", cout);
		properties_options g = grid;
		readxyzMinMax_fromWFN(wavy, g, false);
		WFN w(wavy);
		for (int s = 0; s < ns; s++) {
			ivec mos;
			for (int i = 0; i < wavy.get_nmo(); i++)
				if (ns == 1 || wavy.get_MO_op(i) == s) mos.push_back(i);
			for (int k = 0; k < std::min(cubes, static_cast<int>(pairs[s].size())); k++)
				for (int x = 0; x < 2; x++) {
					const vec c = mv(r.C[s], pairs[s][k].u[x], true);
					for (int p = 0; p < wavy.get_nex(); p++) {
						double v = 0.0;
						for (int i = 0; i < static_cast<int>(mos.size()); i++) v += c[i] * wavy.get_MO_coef(mos[i], p);
						w.set_MO_coef(0, p, v);
					}
					cube q(g.NbSteps, ncen, true);
					q.give_parent_wfn(w);
					for (int i = 0; i < 3; i++) {
						q.set_origin(i, g.MinMax[i]);
						q.set_vector(i, i, constants::ang2bohr(g.resolution));
					}
					q.set_path((stem.parent_path() / stem.stem()).string() + "_PIO_" + to_string(k + 1) + (ns == 1 ? "_" : s == 0 ? "_alpha_" : "_beta_") + "AB"[x] + ".cube");
					Calc_MO(q, 0, w, g.radius, out, false);
					q.write_file(true);
					out << "  wrote " << q.get_path().filename().string() << "\n";
				}
		}
	}
	out << endl;
	out.flags(flags);
	out.precision(digits);
}
