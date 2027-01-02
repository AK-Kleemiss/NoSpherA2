#include "pch.h"
#include "cobi.h"
#include "iao.h"
#include "nao.h"
#include "wfn_class.h"
#include "constants.h"
#include "citations.h"
#include "dense_la.h"
#include "eli_family.h"

using namespace la;

namespace
{
	constexpr double eV = 1000.0 * constants::keV_per_hartree;

	ivec functions_of(const CobiResult &r, const int a)
	{
		ivec f;
		for (int m = 0; m < static_cast<int>(r.atom.size()); m++)
			if (r.atom[m] == a) f.push_back(m);
		return f;
	}

	dMatrix2 pair_block(const dMatrix2 &M, const ivec &row, const ivec &col)
	{
		dMatrix2 b(static_cast<int>(row.size()), static_cast<int>(col.size()));
		for (int i = 0; i < nrows(b); i++)
			for (int j = 0; j < ncols(b); j++) b(i, j) = M(row[i], col[j]);
		return b;
	}

	//f(order) for every cyclic order of z centres; the z rotations of one give the same trace
	template <typename F>
	void cyclic_orders(const int z, F f)
	{
		ivec o(z);
		std::iota(o.begin(), o.end(), 0);
		do f(o);
		while (std::next_permutation(o.begin() + 1, o.end()));
	}

	std::string label(const WFN &wavy, const int a)
	{
		return std::string(constants::atnr2letter(wavy.get_atom_charge(a))) + std::to_string(a + 1);
	}

	std::string label(const WFN &wavy, const ivec &atoms)
	{
		std::string s;
		for (int i = 0; i < static_cast<int>(atoms.size()); i++) s += (i ? "-" : "") + label(wavy, atoms[i]);
		return s;
	}

	double distance(const WFN &wavy, const int a, const int b)
	{
		double d = 0.0;
		for (int x = 0; x < 3; x++) d += std::pow(wavy.get_atom_coordinate(a, x) - wavy.get_atom_coordinate(b, x), 2);
		return constants::bohr2ang(std::sqrt(d));
	}
}

void check_cobi_centres(const ivec &atoms, const int nat)
{
	const int z = static_cast<int>(atoms.size());
	ivec s(atoms);
	std::sort(s.begin(), s.end());
	err_checkf(z >= 2 && z <= 9 && std::adjacent_find(s.begin(), s.end()) == s.end() && s[0] >= 0 && s[z - 1] < nat,
		"COBI: a bond index needs 2 to 9 different atoms of the " + std::to_string(nat) + " there are", std::cout);
}

CobiResult cobi_matrices(const WFN &wavy, const CobiBasis basis)
{
	CobiResult r;
	r.basis = basis;
	const int ncen = wavy.get_ncen(), ns = wavy.get_is_unrestricted() ? 2 : 1;
	r.weight = ns == 2 ? 1.0 : 2.0;
	if (basis == CobiBasis::IAO) {
		r.note = iao_refusal(wavy);
		if (!r.note.empty()) r.basis = CobiBasis::NAO;
	}
	err_checkf(wavy.get_nr_basis_set_loaded() == ncen && !wavy.get_d_f_switch(), "COBI needs the contracted spherical basis: give a .gbw, .fchk or "
		".molden of the calculation or run -dusk, not a .wfn/.wfx", std::cout);
	dMatrix2 S, T;  //T: (AO, orthonormal function)
	if (r.basis != CobiBasis::IAO) {
		S = ao_overlap(wavy);
		if (r.basis == CobiBasis::NAO) {
			const NAOResult nao = natural_population_analysis(wavy).total;
			T = nao.C;
			for (const NAO &o : nao.orbitals) {
				r.atom.push_back(o.atom);
				r.l.push_back(o.l);
			}
		}
		else {
			vec w;
			dMatrix2 V;
			sym_eig(S, w, V);
			T = sym_function(w, V, [](const double x) { return 1.0 / std::sqrt(x); });
			for (const NAOBasisFunction &f : spherical_ao_map(wavy)) {
				r.atom.push_back(f.atom);
				r.l.push_back(f.l);
			}
		}
	}
	r.charge.assign(ncen, 0.0);
	for (int a = 0; a < ncen; a++) r.charge[a] = wavy.get_atom_charge(a) - wavy.get_atom_ECP_electrons(a);
	if (r.basis == CobiBasis::IAO) r.charge_w = r.charge;
	const bool energies = eli_family::noon_summary(wavy).idempotent;
	for (int s = 0; s < ns; s++) {
		ivec mos;
		dMatrix2 Cao;
		if (r.basis == CobiBasis::IAO) {
			const IAOBasis iao = intrinsic_atomic_orbitals(wavy, s);
			S = iao.S, T = iao.A, Cao = iao.C;
			r.atom = iao.iao_atom, r.l = iao.iao_l;
			for (int m = 0; m < nrows(iao.Bw); m++)
				for (int k = 0; k < ncols(iao.Bw); k++) r.charge_w[r.atom[m]] -= r.weight * iao.Bw(m, k) * iao.Bw(m, k);
			for (int i = 0; i < wavy.get_nmo(); i++)
				if (wavy.get_MO_op(i) == s) mos.push_back(i);
		}
		else
			Cao = pure_mo_coefficients(wavy, s, mos);
		const int nf = ncols(T), nmo = ncols(Cao);
		const dMatrix2 TS = mm(T, S, true);
		if (nmo == 0) {
			//the reader kept the density matrix only
			dMatrix2 D = wavy.get_dm();
			const dMatrix2 Db = wavy.get_dm_beta();
			err_checkf(nrows(D) == nrows(S) && (ns == 1 || nrows(Db) == nrows(S)), "COBI: this reader kept neither the orbitals nor the "
				"density matrix of each spin over the contracted basis; use the .gbw or .molden", std::cout);
			if (ns == 1) scale(D, 0.5);
			else if (s == 0) add_to(D, Db, -1.0);
			else D = Db;
			r.P.push_back(mm(TS, mm(D, TS, false, true)));
			continue;
		}
		const dMatrix2 C = mm(TS, Cao);
		vec occ(nmo), e(nmo);
		dMatrix2 Cn(nf, nmo), Ce(nf, nmo);
		for (int k = 0; k < nmo; k++) {
			occ[k] = wavy.get_MO_occ(mos[k]) / r.weight;
			e[k] = wavy.get_MO_energy(mos[k]);
			for (int m = 0; m < nf; m++) Cn(m, k) = C(m, k) * occ[k], Ce(m, k) = C(m, k) * e[k];
		}
		r.P.push_back(mm(Cn, C, false, true));
		if (!energies) continue;
		//-fchk fills a file up to its Cartesian functions with orbitals of zeros
		const auto filler = [&](const int k) {
			for (int m = 0; m < nf; m++)
				if (C(m, k) != 0.0) return false;
			return occ[k] == 0.0;
		};
		while (!e.empty() && filler(static_cast<int>(e.size()) - 1)) e.pop_back(), occ.pop_back();
		r.C.push_back(C);
		r.energy.push_back(e);
		r.occ.push_back(occ);
		if (max_abs(add(mm(C, C, false, true), identity(nf), -1.0)) < 1e-6) r.H.push_back(mm(Ce, C, false, true));
	}
	if (static_cast<int>(r.H.size()) < ns) r.H.clear();
	for (int s = 0; s < ns; s++)
		for (int m = 0; m < static_cast<int>(r.atom.size()); m++) r.charge[r.atom[m]] -= r.weight * r.P[s](m, m);
	return r;
}

double icobi(const CobiResult &r, const ivec &atoms)
{
	check_cobi_centres(atoms, static_cast<int>(r.charge.size()));
	const int z = static_cast<int>(atoms.size());
	ivec2 f;
	for (int i = 0; i < z; i++) f.push_back(functions_of(r, atoms[i]));
	double sum = 0.0;
	for (const dMatrix2 &P : r.P)
		cyclic_orders(z, [&](const ivec &o) {
			dMatrix2 M = pair_block(P, f[o[0]], f[o[1]]);
			for (int i = 1; i < z - 1; i++) M = mm(M, pair_block(P, f[o[i]], f[o[i + 1]]));
			for (int i = 0; i < nrows(M); i++)
				for (int j = 0; j < ncols(M); j++) sum += M(i, j) * P(f[o[z - 1]][j], f[o[0]][i]);
		});
	return r.weight * z * sum;
}

vec2 cobi_orbitals(const CobiResult &r, const ivec &atoms)
{
	check_cobi_centres(atoms, static_cast<int>(r.charge.size()));
	const int z = static_cast<int>(atoms.size());
	ivec2 f;
	for (int i = 0; i < z; i++) f.push_back(functions_of(r, atoms[i]));
	vec2 res;
	for (int s = 0; s < static_cast<int>(r.C.size()); s++) {
		const dMatrix2 &P = r.P[s], &C = r.C[s];
		vec w(ncols(C), 0.0);
		cyclic_orders(z, [&](const ivec &o) {
			//each of the z bonds of the cycle in turn carries the orbital instead of P
			for (int b = 0; b < z; b++) {
				const ivec &first = f[o[b]], &last = f[o[(b + 1) % z]];
				dMatrix2 M = identity(static_cast<int>(last.size()));
				for (int i = 1; i < z; i++) M = mm(M, pair_block(P, f[o[(b + i) % z]], f[o[(b + i + 1) % z]]));
				for (int j = 0; j < ncols(C); j++)
					for (int x = 0; x < static_cast<int>(last.size()); x++)
						for (int y = 0; y < static_cast<int>(first.size()); y++) w[j] += r.weight * C(last[x], j) * M(x, y) * C(first[y], j);
			}
		});
		res.push_back(w);
	}
	return res;
}

double icohp(const CobiResult &r, const int a, const int b, const int spin)
{
	const ivec fa = functions_of(r, a), fb = functions_of(r, b);
	double sum = 0.0;
	for (int s = std::max(spin, 0); s < (spin < 0 ? static_cast<int>(r.H.size()) : spin + 1); s++)
		for (const int m : fa)
			for (const int n : fb) sum += r.P[s](m, n) * r.H[s](m, n);
	return r.weight * sum * eV;
}

void cobi_report(const WFN &wavy, const CobiOptions &opt, const std::filesystem::path &stem, std::ostream &out)
{
	using namespace std;
	for (const ivec &c : opt.centres) check_cobi_centres(c, wavy.get_ncen());
	const CobiResult r = cobi_matrices(wavy, opt.basis);
	const ios_base::fmtflags flags = out.flags();
	const streamsize digits = out.precision();
	const int ncen = wavy.get_ncen(), ns = static_cast<int>(r.P.size());
	static const char *name[] = {"intrinsic atomic orbitals (IAO)", "natural atomic orbitals (NAO)", "Loewdin-orthogonalised AOs"};
	out << "\nCrystal orbital bond index (COBI), basis: " << name[static_cast<int>(r.basis)] << "\n";
	citations::cite(citations::Method::COBI, out);
	if (!r.H.empty()) citations::cite(citations::Method::COHP, out);
	if (r.basis != CobiBasis::Loewdin) citations::cite(r.basis == CobiBasis::IAO ? citations::Method::IBO : citations::Method::NAONPA, out);
	if (!r.note.empty()) out << "  No IAOs: " << r.note << "\n";
	if (r.C.empty()) out << "  No orbital energies (natural orbitals, or a reader without coefficients): integrated indices only\n";
	//Cauchy-Schwarz over the pair blocks bounds every three-centre index
	dMatrix2 pair(ncen, ncen), norm(ncen * ns, ncen);
	for (int a = 0; a < ncen; a++)
		for (int b = 0; b < ncen; b++) {
			if (a == b) continue;
			for (int s = 0; s < ns; s++) norm(s * ncen + a, b) = std::sqrt(frob2(pair_block(r.P[s], functions_of(r, a), functions_of(r, b))));
			for (int s = 0; s < ns; s++) pair(a, b) += 2.0 * r.weight * std::pow(norm(s * ncen + a, b), 2);
		}
	if (!r.charge_w.empty()) out << "  weighted charge: d and f shells count by their occupation, for d0 metals and lanthanides\n";
	out << "\nAtom        charge   sum of ICOBI" << (r.charge_w.empty() ? "" : "   weighted charge") << "\n" << fixed << setprecision(4);
	for (int a = 0; a < ncen; a++) {
		double v = 0.0;
		for (int b = 0; b < ncen; b++) v += pair(a, b);
		out << "  " << left << setw(6) << label(wavy, a) << right << setw(10) << r.charge[a] << setw(15) << v;
		if (!r.charge_w.empty()) out << setw(18) << r.charge_w[a];
		out << "\n";
	}
	ivec2 shown;
	out << "\nTwo-centre indices >= 0.05: ICOBI (bond order)" << (r.H.empty() ? "" : ", ICOHP (eV, negative = bonding; every pair once and both spins added, as LOBSTER lists a run without spin)") << ", and the ICOBI between shells of angular momentum l-l' (>= 0.02)\n"
		<< "  Bond           d / A     ICOBI" << (r.H.empty() ? "" : ns == 1 ? "       ICOHP" : "       ICOHP       alpha        beta") << "\n";
	static const char *ls = "spdfghik";
	for (int a = 0; a < ncen; a++)
		for (int b = a + 1; b < ncen; b++) {
			if (pair(a, b) < 0.05) continue;
			shown.push_back({a, b});
			out << "  " << left << setw(12) << label(wavy, {a, b}) << right << setw(8) << distance(wavy, a, b) << setw(10) << pair(a, b);
			if (!r.H.empty()) out << setw(12) << icohp(r, a, b);
			if (!r.H.empty() && ns == 2) out << setw(12) << icohp(r, a, b, 0) << setw(12) << icohp(r, a, b, 1);
			std::map<std::pair<int, int>, double> channel;
			for (const dMatrix2 &P : r.P)
				for (const int m : functions_of(r, a))
					for (const int n : functions_of(r, b)) channel[{r.l[m], r.l[n]}] += 2.0 * r.weight * P(m, n) * P(m, n);
			for (const auto &c : channel)
				if (c.second >= 0.02) out << "   " << ls[c.first.first] << "-" << ls[c.first.second] << setw(8) << c.second;
			out << "\n";
		}
	std::vector<std::pair<double, ivec>> triples;
	for (int a = 0; a < ncen; a++)
		for (int b = a + 1; b < ncen; b++)
			for (int c = b + 1; c < ncen; c++) {
				double bound = 0.0;
				for (int s = 0; s < ns; s++) bound += 6.0 * r.weight * norm(s * ncen + a, b) * norm(s * ncen + b, c) * norm(s * ncen + a, c);
				if (bound < 0.01) continue;
				const double v = icobi(r, {a, b, c});
				if (std::abs(v) < 0.01) continue;
				//the centre is the atom opposite the longest side
				ivec t = {a, b, c};
				double side = distance(wavy, a, c) + 1e-3;
				if (distance(wavy, a, b) > side) t = {a, c, b}, side = distance(wavy, a, b) + 1e-3;
				if (distance(wavy, b, c) > side) t = {b, a, c};
				triples.push_back({v, t});
			}
	std::sort(triples.begin(), triples.end(), [](const auto &x, const auto &y) { return std::abs(x.first) > std::abs(y.first); });
	out << "\nThree-centre indices |ICOBI(3)| >= 0.01 (typically positive when electron-deficient, 3c-2e, and negative when electron-rich, 3c-4e)\n";
	for (const auto &t : triples) {
		out << "  " << left << setw(18) << label(wavy, t.second) << right << setw(10) << t.first << "\n";
		shown.push_back(t.second);
	}
	if (triples.empty()) out << "  none\n";
	if (!opt.centres.empty()) out << "\nIndices of the atoms named with -cobi_atoms\n";
	for (const ivec &c : opt.centres) {
		out << "  ICOBI(" << c.size() << ") " << label(wavy, c) << setw(12) << setprecision(6) << icobi(r, c) << setprecision(4) << "\n";
		if (std::find(shown.begin(), shown.end(), c) == shown.end()) shown.push_back(c);
	}
	if (!r.C.empty() && !shown.empty()) {
		vec3 w;
		for (const ivec &c : shown) w.push_back(cobi_orbitals(r, c));
		double homo = -1e9, lumo = 1e9;
		for (int s = 0; s < ns; s++)
			for (int j = 0; j < static_cast<int>(r.energy[s].size()); j++)
				if (r.occ[s][j] > 0.5) homo = std::max(homo, r.energy[s][j]);
				else lumo = std::min(lumo, r.energy[s][j]);
		const filesystem::path base = stem.parent_path() / stem.stem(), mo_file = base.string() + ".cobi_mo", curve_file = base.string() + ".cobi_curve";
		ofstream mo(mo_file), curve(curve_file);
		mo << "# COBI of every MO as if occupied; the occupied ones add up to the ICOBI. Columns: spin, MO, E / eV, occupation";
		curve << "# COBI(E) in 1/eV and ICOBI(E), Gaussian width " << opt.sigma << " eV, HOMO " << homo * eV << " eV. Columns: E / eV";
		for (const ivec &c : shown) {
			mo << ", " << label(wavy, c);
			curve << ", COBI " << label(wavy, c) << ", ICOBI " << label(wavy, c);
		}
		mo << "\n" << fixed << setprecision(6);
		for (int s = 0; s < ns; s++)
			for (int j = 0; j < static_cast<int>(r.energy[s].size()); j++) {
				mo << (ns == 1 ? "r" : s == 0 ? "a" : "b") << setw(6) << j + 1 << setw(16) << r.energy[s][j] * eV << setw(10) << setprecision(3) << r.occ[s][j] << setprecision(6);
				for (int i = 0; i < static_cast<int>(shown.size()); i++) mo << setw(13) << w[i][s][j];
				mo << "\n";
			}
		curve << "\n" << fixed;
		const double lo = (homo * eV) - 40.0, hi = (lumo < 1e8 ? lumo : homo) * eV + 10.0;
		for (double E = lo; E <= hi; E += 0.05) {
			curve << setw(10) << setprecision(3) << E << setprecision(6);
			for (int i = 0; i < static_cast<int>(shown.size()); i++) {
				double g = 0.0, integral = 0.0;
				for (int s = 0; s < ns; s++)
					for (int j = 0; j < static_cast<int>(r.energy[s].size()); j++) {
						const double x = (E - r.energy[s][j] * eV) / opt.sigma;
						if (x > 8.0) integral += w[i][s][j];
						if (std::abs(x) > 8.0) continue;
						g += w[i][s][j] * std::exp(-0.5 * x * x) / (opt.sigma * std::sqrt(constants::TWO_PI));
						integral += w[i][s][j] * 0.5 * std::erfc(-x / std::sqrt(2.0));
					}
				curve << setw(13) << g << setw(13) << integral;
			}
			curve << "\n";
		}
		err_checkf(mo.good() && curve.good(), "COBI: could not write " + mo_file.string(), out);
		out << "\n  Orbital-resolved COBI in " << mo_file.filename().string() << ", COBI(E) and ICOBI(E) in " << curve_file.filename().string() << "\n";
	}
	out << endl;
	out.flags(flags);
	out.precision(digits);
}
