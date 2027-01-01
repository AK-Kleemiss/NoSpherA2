#include "pch.h"
#include "ibo.h"
#include "iao.h"
#include "wfn_class.h"
#include "integration_params.h"
#include "gto_integrals.h"
#include "constants.h"
#include "citations.h"
#include "dense_la.h"

using namespace la;

namespace
{
	//Givens rotation of columns i and j: (i, j) <- (c i + s j, -s i + c j)
	void rotate_cols(dMatrix2 &M, const int i, const int j, const double c, const double s)
	{
		for (size_t r = 0; r < M.extent(0); r++) {
			const double mi = M(r, i), mj = M(r, j);
			M(r, i) = c * mi + s * mj;
			M(r, j) = -s * mi + c * mj;
		}
	}

	//Electrons in the closed shells under the valence of element Z: the noble-gas core plus filled d/f shells
	int core_electrons(const int Z)
	{
		static const int lim[] = {2, 10, 18, 30, 36, 48, 54, 71, 80, 86}, core[] = {0, 2, 10, 18, 28, 36, 46, 54, 68, 78};
		for (int i = 0; i < 10; i++)
			if (Z <= lim[i]) return core[i];
		return 86;
	}

	int core_orbitals(const WFN &wavy, const int a)
	{
		return std::max(0, core_electrons(wavy.get_atom_charge(a)) - wavy.get_atom_ECP_electrons(a)) / 2;
	}

	//Orthogonal rotation of the occupied MOs whose first ncore columns span the atoms' cores: the eigenvectors of B^T Q B with
	//the largest eigenvalues, Q the projector on each atom's core IAOs, the filled ones of lowest mean orbital energy
	dMatrix2 core_first(const WFN &wavy, const IAOBasis &b, int &ncore)
	{
		const int nocc = ncols(b.B), n2 = nrows(b.B);
		vec e(n2, 0.0);
		for (int mu = 0; mu < n2; mu++) {
			double q = 1e-12;
			for (int k = 0; k < nocc; k++) {
				e[mu] += b.B(mu, k) * b.B(mu, k) * wavy.get_MO_energy(b.mos[k]);
				q += b.B(mu, k) * b.B(mu, k);
			}
			e[mu] = q > 0.5 ? e[mu] / q : 1e9;
		}
		ivec core;
		for (int a = 0; a < wavy.get_ncen(); a++) {
			ivec own;
			for (int mu = 0; mu < n2; mu++)
				if (b.iao_atom[mu] == a) own.push_back(mu);
			std::sort(own.begin(), own.end(), [&](int x, int y) { return e[x] < e[y]; });
			for (int c = 0; c < std::min(core_orbitals(wavy, a), static_cast<int>(own.size())); c++) core.push_back(own[c]);
		}
		ncore = std::min(static_cast<int>(core.size()), nocc);
		if (ncore == 0 || ncore == nocc) return identity(nocc);
		dMatrix2 Q(static_cast<int>(core.size()), nocc), V;
		for (int c = 0; c < nrows(Q); c++)
			for (int k = 0; k < nocc; k++) Q(c, k) = b.B(core[c], k);
		vec w;
		sym_eig(mm(Q, Q, true), w, V);
		ivec order(nocc);
		std::iota(order.begin(), order.end(), 0);
		std::sort(order.begin(), order.end(), [&](int x, int y) { return w[x] > w[y]; });
		dMatrix2 U(nocc, nocc);
		for (int k = 0; k < nocc; k++) set_col(U, k, col(V, order[k]));
		return U;
	}

	std::string atom_label(const WFN &wavy, const int a)
	{
		return std::string(constants::atnr2letter(wavy.get_atom_charge(a))) + std::to_string(a + 1);
	}

	int parse_atom(const std::string &s)
	{
		size_t p = 0;
		while (p < s.size() && isalpha(static_cast<unsigned char>(s[p]))) p++;
		err_checkf(p < s.size(), "-ibo_cube: no atom number in '" + s + "'", std::cout);
		return std::stoi(s.substr(p)) - 1;
	}
}

IBOResult intrinsic_bond_orbitals(const WFN &wavy, const bool boys)
{
	err_checkf(!wavy.get_is_unrestricted(), "IBO: only closed-shell (RHF/RKS) wavefunctions are supported; this one is unrestricted. "
				"Localise alpha and beta separately in the program that wrote it.", std::cout);
	const std::string refusal = iao_refusal(wavy);
	err_checkf(refusal.empty(), "IBO: " + refusal, std::cout);
	const IAOBasis iao_basis = intrinsic_atomic_orbitals(wavy);
	IBOResult r;
	r.mos = iao_basis.mos;
	const dMatrix2 &S1 = iao_basis.S, &C = iao_basis.Cocc;
	const ivec &ao_atom = iao_basis.ao_atom, &iao_atom = iao_basis.iao_atom;
	dMatrix2 B = iao_basis.B;
	const int nocc = static_cast<int>(r.mos.size()), ncen = wavy.get_ncen(), n1 = nrows(C), n2 = nrows(B);
	r.charge.assign(ncen, 0.0);
	for (int a = 0; a < ncen; a++)
		r.charge[a] = wavy.get_atom_charge(a) - wavy.get_atom_ECP_electrons(a);
	for (int mu = 0; mu < n2; mu++)
		for (int k = 0; k < nocc; k++) r.charge[iao_atom[mu]] -= 2.0 * B(mu, k) * B(mu, k);
	//Jacobi sweeps, exponent 4 (Knizia's ibo-ref)
	ivec first(ncen + 1, n2);
	for (int mu = n2 - 1; mu >= 0; mu--) first[iao_atom[mu]] = mu;
	for (int a = ncen - 1; a >= 0; a--) first[a] = std::min(first[a], first[a + 1]);
	auto pop = [&](const int a, const int i, const int j) {
		double q = 0.0;
		for (int mu = first[a]; mu < first[a + 1]; mu++) q += B(mu, i) * B(mu, j);
		return q;
	};
	//Boys: <i|r_c|j> over the occupied MOs; libcint r is about the origin, the functional is origin-invariant
	r.boys = boys;
	std::array<dMatrix2, 3> R;
	if (boys) {
		vec dflat;
		compute2C(Int2C::Dipole_SPH, Int_Params(wavy), dflat);
		err_checkf(dflat.size() == 3 * static_cast<size_t>(n1) * n1, "Boys: dipole integrals have the wrong size", std::cout);
		for (int c = 0; c < 3; c++) {
			dMatrix2 D(n1, n1);
			for (int j = 0; j < n1; j++)
				for (int i = 0; i < n1; i++) {
					const double v = dflat[i + static_cast<size_t>(j) * n1 + static_cast<size_t>(c) * n1 * n1];
					D(i, j) = iao_basis.flip[i] != iao_basis.flip[j] ? -v : v;
				}
			R[c] = congruence(C, D);
		}
	}
	auto functional = [&]() {
		double f = 0.0;
		for (int k = 0; k < nocc; k++)
			if (boys)
				for (int c = 0; c < 3; c++) f += R[c](k, k) * R[c](k, k);
			else
				for (int a = 0; a < ncen; a++) f += std::pow(pop(a, k, k), 4);
		return f;
	};
	r.functional_start = functional();
	//Two orbitals wholly on one atom leave the IBO functional unchanged under any mutual rotation, so a 1s would mix freely
	//with a lone pair: core and valence are localised apart
	int ncore = 0;
	dMatrix2 U = boys ? identity(nocc) : core_first(wavy, iao_basis, ncore);
	B = mm(B, U);
	for (r.sweeps = 1; r.sweeps <= 1000; r.sweeps++) {
		double grad = 0.0;
		for (int i = 0; i < nocc; i++)
			for (int j = i < ncore ? 0 : ncore; j < i; j++) {
				double Aij = 0.0, Bij = 0.0;
				if (boys)
					for (int c = 0; c < 3; c++) {
						const double d = R[c](i, i) - R[c](j, j), x = R[c](i, j);
						Aij += x * x - 0.25 * d * d;
						Bij += x * d;
					}
				else
					for (int a = 0; a < ncen; a++) {
						const double qii = pop(a, i, i), qjj = pop(a, j, j), qij = pop(a, i, j);
						Aij += -std::pow(qii, 4) - std::pow(qjj, 4) + 6.0 * (qii * qii + qjj * qjj) * qij * qij + qii * qii * qii * qjj + qii * qjj * qjj * qjj;
						Bij += 4.0 * qij * (qii * qii * qii - qjj * qjj * qjj);
					}
				grad += Bij * Bij;
				const double phi = 0.25 * std::atan2(Bij, -Aij), c = std::cos(phi), s = std::sin(phi);
				rotate_cols(B, i, j, c, s);
				rotate_cols(U, i, j, c, s);
				if (boys)
					for (dMatrix2 &M : R) {
						rotate_cols(M, i, j, c, s);
						for (int q = 0; q < nocc; q++) {
							const double mi = M(i, q), mj = M(j, q);
							M(i, q) = c * mi + s * mj;
							M(j, q) = -s * mi + c * mj;
						}
					}
			}
		if (std::sqrt(grad) < 1e-10) break;
	}
	//the same freedom inside one space: orbitals wholly on one atom are fixed by diagonalising the Fock matrix among them
	for (int g = 0; g < 2 * ncen && !boys; g++) {
		ivec own;
		for (int k = g < ncen ? 0 : ncore; k < (g < ncen ? ncore : nocc); k++)
			if (pop(g % ncen, k, k) > 0.9999) own.push_back(k);
		const int n = static_cast<int>(own.size());
		if (n < 2) continue;
		dMatrix2 F(n, n), V, Bg(n2, n), Ug(nocc, n);
		for (int x = 0; x < n; x++) {
			set_col(Bg, x, col(B, own[x]));
			set_col(Ug, x, col(U, own[x]));
			for (int y = 0; y < n; y++)
				for (int i = 0; i < nocc; i++) F(x, y) += U(i, own[x]) * U(i, own[y]) * wavy.get_MO_energy(r.mos[i]);
		}
		vec w;
		sym_eig(F, w, V);
		Bg = mm(Bg, V), Ug = mm(Ug, V);
		for (int x = 0; x < n; x++) {
			set_col(B, own[x], col(Bg, x));
			set_col(U, own[x], col(Ug, x));
		}
	}
	r.functional = functional();
	//populations, energies, classification
	const dMatrix2 L = mm(C, U), SL = mm(S1, L);
	dMatrix2 iao(ncen, nocc), mul(ncen, nocc);
	for (int k = 0; k < nocc; k++) {
		for (int a = 0; a < ncen; a++) iao(a, k) = pop(a, k, k);
		for (int mu = 0; mu < n1; mu++) mul(ao_atom[mu], k) += L(mu, k) * SL(mu, k);
	}
	vec e(nocc, 0.0);
	std::vector<IBOKind> kind(nocc, IBOKind::Delocalised);
	ivec2 cen(nocc);
	for (int k = 0; k < nocc; k++) {
		for (int i = 0; i < nocc; i++) e[k] += U(i, k) * U(i, k) * wavy.get_MO_energy(r.mos[i]);
		ivec order(ncen);
		std::iota(order.begin(), order.end(), 0);
		std::sort(order.begin(), order.end(), [&](int x, int y) { return iao(x, k) > iao(y, k); });
		const double top = iao(order[0], k), two = ncen > 1 ? top + iao(order[1], k) : top;
		if (top >= 0.95) {
			kind[k] = IBOKind::LonePair;
			cen[k] = {order[0]};
		}
		else if (two >= 0.85) {
			kind[k] = IBOKind::Bond;
			cen[k] = {std::min(order[0], order[1]), std::max(order[0], order[1])};
		}
		else
			cen[k] = {order[0], order[1]};
	}
	for (int a = 0; a < ncen; a++) {
		ivec one;
		for (int k = 0; k < nocc; k++)
			if (kind[k] == IBOKind::LonePair && cen[k][0] == a) one.push_back(k);
		std::sort(one.begin(), one.end(), [&](int x, int y) { return e[x] < e[y]; });
		for (int c = 0; c < std::min(core_orbitals(wavy, a), static_cast<int>(one.size())); c++) kind[one[c]] = IBOKind::Core;
	}
	ivec order(nocc);
	std::iota(order.begin(), order.end(), 0);
	std::sort(order.begin(), order.end(), [&](int x, int y) {
		if (kind[x] != kind[y]) return kind[x] < kind[y];
		if (cen[x] != cen[y]) return cen[x] < cen[y];
		return e[x] < e[y];
	});
	r.U = dMatrix2(nocc, nocc);
	r.iao_pop = dMatrix2(ncen, nocc);
	r.mulliken = dMatrix2(ncen, nocc);
	for (int k = 0; k < nocc; k++) {
		const int o = order[k];
		//sign convention: the largest AO coefficient is positive
		int big = 0;
		for (int mu = 0; mu < n1; mu++)
			if (std::abs(L(mu, o)) > std::abs(L(big, o))) big = mu;
		const double sg = L(big, o) < 0 ? -1.0 : 1.0;
		for (int i = 0; i < nocc; i++) r.U(i, k) = sg * U(i, o);
		for (int a = 0; a < ncen; a++) r.iao_pop(a, k) = iao(a, o), r.mulliken(a, k) = mul(a, o);
		r.kind.push_back(kind[o]);
		r.centres.push_back(cen[o]);
		r.energy.push_back(e[o]);
	}
	return r;
}

std::string ibo_label(const IBOResult &r, const WFN &wavy, const int k)
{
	static const char *tag[] = {"CR ", "LP ", "BD ", "DL "};
	std::string s = tag[static_cast<int>(r.kind[k])] + atom_label(wavy, r.centres[k][0]);
	for (size_t c = 1; c < r.centres[k].size(); c++) s += "-" + atom_label(wavy, r.centres[k][c]);
	return s;
}

void print_ibo(const IBOResult &r, const WFN &wavy, std::ostream &file)
{
	using namespace std;
	const int ncen = wavy.get_ncen(), nocc = static_cast<int>(r.mos.size());
	if (r.boys)
		file << "\nIntrinsic atomic orbitals (MINAO reference) and Boys-localised orbitals\n";
	else
		file << "\nIntrinsic atomic orbitals and intrinsic bond orbitals (IAO/IBO, MINAO reference, exponent 4)\n";
	citations::cite(citations::Method::IBO, file);
	file << "\nIAO partial charges\n" << fixed << setprecision(5);
	double total = 0.0;
	for (int a = 0; a < ncen; a++) {
		file << "  " << left << setw(6) << atom_label(wavy, a) << right << setw(11) << r.charge[a] << "\n";
		total += r.charge[a];
	}
	file << "  " << left << setw(6) << "Total" << right << setw(11) << total << "\n";
	file << (r.boys ? "\nLocalisation sum_k |<k|r|k>|^2 (bohr^2): " : "\nLocalisation sum_k sum_A (q_A^k)^4: ") << setprecision(10) << r.functional_start << " (canonical) -> " << r.functional
		 << " after " << r.sweeps << " sweeps, " << nocc << " doubly occupied orbitals\n" << setprecision(5);
	file << "IBO, orbital energy (Eh, Fock diagonal), then each atom with IAO population >= 0.01 and its Mulliken population [ ]\n";
	const char *title[] = {"Core", "Lone pairs", "Bond-like (two-centre, top two >= 0.85)", "Delocalised"};
	for (int t = 0; t < 4; t++) {
		bool head = false;
		for (int k = 0; k < nocc; k++) {
			if (static_cast<int>(r.kind[k]) != t) continue;
			if (!head) file << "\n" << title[t] << "\n", head = true;
			ivec at(ncen);
			iota(at.begin(), at.end(), 0);
			sort(at.begin(), at.end(), [&](int x, int y) { return r.iao_pop(x, k) > r.iao_pop(y, k); });
			file << setw(5) << k + 1 << setw(12) << r.energy[k];
			for (int a : at) {
				if (r.iao_pop(a, k) < 0.01) break;
				file << "   " << left << setw(5) << atom_label(wavy, a) << right << setw(8) << r.iao_pop(a, k) << " [" << r.mulliken(a, k) << "]";
			}
			file << "\n";
		}
	}
	file << endl;
}

ivec ibo_selection(const IBOResult &r, const std::string &spec)
{
	ivec sel;
	const int nibo = static_cast<int>(r.kind.size());
	std::stringstream ss(spec);
	std::string tok;
	while (std::getline(ss, tok, ',')) {
		if (tok.empty()) continue;
		if (tok == "all") {
			for (int k = 0; k < nibo; k++) sel.push_back(k);
			continue;
		}
		const size_t colon = tok.find(':');
		if (colon == std::string::npos) {
			const int k = std::stoi(tok) - 1;
			err_checkf(k >= 0 && k < nibo, "-ibo_cube: IBO " + tok + " does not exist, there are " + std::to_string(nibo), std::cout);
			sel.push_back(k);
			continue;
		}
		const int a = parse_atom(tok.substr(0, colon)), b = parse_atom(tok.substr(colon + 1));
		const ivec pair = {std::min(a, b), std::max(a, b)};
		const size_t before = sel.size();
		for (int k = 0; k < nibo; k++)
			if (r.kind[k] == IBOKind::Bond && r.centres[k] == pair) sel.push_back(k);
		err_checkf(sel.size() > before, "-ibo_cube: no bond-like IBO between atoms " + tok, std::cout);
	}
	return sel;
}

WFN ibo_wfn(const WFN &wavy, const IBOResult &r)
{
	WFN w(wavy);
	const int nocc = static_cast<int>(r.mos.size());
	for (int p = 0; p < wavy.get_nex(); p++)
		for (int k = 0; k < nocc; k++) {
			double v = 0.0;
			for (int i = 0; i < nocc; i++) v += r.U(i, k) * wavy.get_MO_coef(r.mos[i], p);
			w.set_MO_coef(r.mos[k], p, v);
		}
	return w;
}
