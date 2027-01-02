#include "pch.h"
#include "iao.h"
#include "wfn_class.h"
#include "integration_params.h"
#include "gto_integrals.h"
#include "basis_set.h"
#include "constants.h"
#include "dense_la.h"

using namespace la;

namespace
{
	dMatrix2 inverse_sqrt(const dMatrix2 &M)
	{
		vec w;
		dMatrix2 V;
		sym_eig(M, w, V);
		return sym_function(w, V, [](const double x) { return 1.0 / std::sqrt(x); });
	}

	//atom and l of every spherical function of an Int_Params basis
	void function_centres(const Int_Params &p, ivec &at, ivec &l)
	{
		const ivec bas = p.get_bas();
		for (int s = 0; s < static_cast<int>(p.get_nbas()); s++) {
			const size_t n = static_cast<size_t>(2 * bas[8 * s + 1] + 1) * bas[8 * s + 3];
			at.insert(at.end(), n, bas[8 * s]);
			l.insert(l.end(), n, bas[8 * s + 1]);
		}
	}

	WFN minao_functions(const WFN &wavy)
	{
		WFN minao(e_origin::NOT_YET_DEFINED);
		minao.set_atoms(wavy.get_atoms());
		minao.set_ncen(wavy.get_ncen());
		minao.delete_basis_set();
		load_basis_into_WFN(minao, BasisSetLibrary::get_basis_set("minao"));
		return minao;
	}
}

dMatrix2 pure_mo_coefficients(const WFN &wavy, const int spin, ivec &mos)
{
	mos.clear();
	for (int i = 0; i < wavy.get_nmo(); i++)
		if (wavy.get_MO_op(i) == spin) mos.push_back(i);
	const dMatrix2 &sph = wavy.get_MO_sph();
	const int n1 = static_cast<int>(Int_Params(wavy).get_nao()), nmo = static_cast<int>(mos.size());
	//a gbw and DUSK keep a block of rows per spin, a molden a column per orbital of either spin
	const bool blocks = nrows(sph) == n1 * (wavy.get_is_unrestricted() ? 2 : 1);
	if (nmo == 0 || (!blocks && nrows(sph) != n1) || ncols(sph) < (blocks ? nmo : mos.back() + 1)) return dMatrix2();
	//MO_sph rows are in file shell order (libcint m order); Int_Params groups an atom's shells by l
	ivec row;
	const std::vector<atom> atoms = wavy.get_atoms();
	for (int a = 0, file = 0; a < wavy.get_ncen(); a++) {
		const atom &at = atoms[a];
		ivec shell_l, shell_off;
		for (int s = 0, p = 0; s < static_cast<int>(at.get_shellcount_size()); p += at.get_shellcount(s), s++) {
			shell_l.push_back(at.get_basis_set_entry(p).get_type() - 1);
			shell_off.push_back(file);
			file += 2 * shell_l.back() + 1;
		}
		for (int l = 0; l <= 20; l++)
			for (int s = 0; s < static_cast<int>(shell_l.size()); s++)
				if (shell_l[s] == l)
					for (int m = 0; m <= 2 * l; m++)
						row.push_back(shell_off[s] + m);
	}
	err_checkf(static_cast<int>(row.size()) == n1, "The atoms' shells do not add up to the AO count", std::cout);
	dMatrix2 C(n1, nmo);
	for (int i = 0; i < n1; i++)
		for (int k = 0; k < nmo; k++)
			C(i, k) = blocks ? sph(spin * n1 + row[i], k) : sph(row[i], mos[k]);
	return C;
}

std::string iao_refusal(const WFN &wavy)
{
	if (!origin_has_orca_pure_phases(wavy.get_origin()) && wavy.get_origin() != e_origin::XCW_fit && nrows(wavy.get_MO_sph()) == 0)
		return "the contracted spherical basis and its MO coefficients are needed: read a .gbw, a spherical .molden or .fchk, or run -dusk, not a .wfn/.wfx";
	const double full = wavy.get_is_unrestricted() ? 1.0 : 2.0;
	double electrons = 0.0;
	for (int i = 0; i < wavy.get_nmo(); i++) {
		const double occ = wavy.get_MO_occ(i);
		if (occ >= 1e-6 && std::abs(occ - full) >= 1e-6)
			return "MO " + std::to_string(i + 1) + " has occupation " + std::to_string(occ) + "; only single determinants with occupations 0 or " +
				std::to_string(static_cast<int>(full)) + " are supported";
		electrons += occ;
	}
	if (electrons < 0.5) return "no occupied orbitals";
	const std::shared_ptr<BasisSet> mb = BasisSetLibrary::get_basis_set("minao");
	for (int a = 0; a < wavy.get_ncen(); a++)
		if (!mb->has_element(wavy.get_atom_charge(a)))
			return std::string("the MINAO reference basis has no ") + constants::atnr2letter(wavy.get_atom_charge(a)) + " (it ends at Rn)";
	//MINAO's Ce to Lu have the 4s4p4d4f5s5p5d6s shells outside a 28-electron core
	for (int a = 0; a < wavy.get_ncen(); a++)
		if (wavy.get_atom_charge(a) >= 58 && wavy.get_atom_charge(a) <= 71 && wavy.get_atom_ECP_electrons(a) > 28)
			return "the core potential of " + std::string(constants::atnr2letter(wavy.get_atom_charge(a))) + " holds " + std::to_string(wavy.get_atom_ECP_electrons(a)) +
				" electrons, the 4f among them; MINAO has the valence outside 28 (def2)";
	ivec at, l;
	function_centres(Int_Params(minao_functions(wavy)), at, l);
	for (int a = 0; a < wavy.get_ncen(); a++)
		if (2 * std::count(at.begin(), at.end(), a) < wavy.get_atom_charge(a) - wavy.get_atom_ECP_electrons(a))
			return std::string("MINAO holds only the valence of ") + constants::atnr2letter(wavy.get_atom_charge(a)) +
				", so it needs an ECP calculation there (all-electron works up to Z = 36)";
	return "";
}

IAOBasis intrinsic_atomic_orbitals(const WFN &wavy, const int spin)
{
	IAOBasis r;
	ivec all;
	r.C = pure_mo_coefficients(wavy, spin, all);
	ivec cols;
	for (int k = 0; k < static_cast<int>(all.size()); k++)
		if (wavy.get_MO_occ(all[k]) >= 1e-6) {
			cols.push_back(k);
			r.mos.push_back(all[k]);
		}
	const int nocc = static_cast<int>(cols.size());
	//molecular basis + MINAO, one combined overlap: S1, S12 and S2 are its blocks
	const WFN minao = minao_functions(wavy);
	Int_Params pw(wavy), pm(minao);
	Int_Params pc(pw, pm);
	vec flat;
	compute2C(Int2C::Overlap_SPH, pc, flat);
	const int n1 = static_cast<int>(pw.get_nao()), n2 = static_cast<int>(pm.get_nao()), n = n1 + n2;
	err_checkf(flat.size() == static_cast<size_t>(n) * n, "IAO: combined overlap has the wrong size", std::cout);
	err_checkf(nrows(r.C) == n1, "IAO: this reader kept no spherical MO coefficients matching the basis (" + std::to_string(wavy.get_MO_sph().extent(0)) +
				" rows, " + std::to_string(n1) + " AOs); use a .gbw or a spherical .molden", std::cout);
	ivec ao_l;
	function_centres(pw, r.ao_atom, ao_l);
	function_centres(pm, r.iao_atom, r.iao_l);
	//ORCA phases on the molecular rows only, as ao_overlap does it
	bvec flip(n, false);
	if (origin_has_orca_pure_phases(wavy.get_origin())) {
		const ivec bas = pw.get_bas();
		for (int s = 0, k = 0; s < static_cast<int>(pw.get_nbas()); s++)
			for (int m = -bas[8 * s + 1]; m <= bas[8 * s + 1]; m++, k++)
				flip[k] = orca_pure_sign_flips(m);
	}
	r.flip.assign(flip.begin(), flip.begin() + n1);
	dMatrix2 S(n, n);
	for (int i = 0; i < n; i++)
	{
		const double *row = flat.data() + static_cast<size_t>(i) * n;
		for (int j = 0; j < n; j++)
			S(i, j) = flip[i] != flip[j] ? -row[j] : row[j];
	}
	r.S = block(S, 0, 0, n1, n1);
	const dMatrix2 S12 = block(S, 0, n1, n1, n2), S2 = block(S, n1, n1, n2, n2);
	r.Cocc = dMatrix2(n1, nocc);
	for (int i = 0; i < n1; i++)
		for (int k = 0; k < nocc; k++)
			r.Cocc(i, k) = r.C(i, cols[k]);
	const dMatrix2 &C = r.Cocc;
	err_checkf(nocc == 0 || max_abs(add(congruence(C, r.S), identity(nocc), -1.0)) < 1e-5,
				"IAO: the occupied MOs are not orthonormal over the AO overlap - basis and coefficients do not match", std::cout);
	const dMatrix2 P = wavy.get_dm();
	if (!wavy.get_is_unrestricted() && nrows(P) == n1) {
		const dMatrix2 D = mm(C, C, false, true);
		double dev = 0.0;
		for (int i = 0; i < n1; i++)
			for (int j = 0; j < n1; j++)
				dev = std::max(dev, std::abs(2.0 * D(i, j) - P(i, j)));
		err_checkf(dev < 1e-5, "IAO: the MO coefficients do not reproduce the density matrix (max dev " + std::to_string(dev) + ")", std::cout);
	}
	//Knizia eq. 1 in the form of PySCF lo/iao.py
	vec l1, l2;
	err_checkf(cholesky(r.S, l1) && cholesky(S2, l2), "IAO: the AO or MINAO overlap is not positive definite", std::cout);
	const dMatrix2 P12 = spd_solve(l1, S12);
	dMatrix2 A = P12;
	if (nocc > 0) {
		dMatrix2 Ct = spd_solve(l1, mm(S12, spd_solve(l2, mm(S12, C, true))));
		Ct = mm(Ct, inverse_sqrt(congruence(Ct, r.S)));
		const dMatrix2 CCS = mm(C, mm(C, r.S, true)), CtS = mm(Ct, mm(Ct, r.S, true));
		const dMatrix2 CCSP = mm(CCS, P12), CtSP = mm(CtS, P12);
		A = add(add(add(P12, mm(CCS, CtSP), 2.0), CCSP, -1.0), CtSP, -1.0);
	}
	r.A = mm(A, inverse_sqrt(congruence(A, r.S)));
	r.B = mm(r.A, mm(r.S, C), true);
	//the same IAOs in the occupancy-weighted symmetric orthogonalisation of the NPA, W (W O W)^-1/2: a d or f shell weighs its mean
	//occupation, s and p weigh 1
	const dMatrix2 O = congruence(A, r.S);
	dMatrix2 X = mm(A, mm(r.S, C), true);
	vec weight(n2, 1.0);
	for (int s = 0; s < n2; s += 2 * r.iao_l[s] + 1) {
		if (r.iao_l[s] < 2) continue;
		double occ = 0.0;
		for (int i = s; i <= s + 2 * r.iao_l[s]; i++)
			for (int k = 0; k < nocc; k++) occ += X(i, k) * X(i, k) / O(i, i) / (2 * r.iao_l[s] + 1);
		std::fill_n(weight.begin() + s, 2 * r.iao_l[s] + 1, std::clamp(occ, 1e-6, 1.0));
	}
	dMatrix2 WOW(n2, n2);
	for (int i = 0; i < n2; i++) {
		for (int j = 0; j < n2; j++) WOW(i, j) = weight[i] * weight[j] * O(i, j);
		for (int k = 0; k < nocc; k++) X(i, k) *= weight[i];
	}
	r.Bw = mm(inverse_sqrt(WOW), X);
	const double span = nocc > 0 ? max_abs(add(mm(r.A, r.B), C, -1.0)) : 0.0;
	err_checkf(n2 >= nocc && span < 1e-5, "IAO: the IAOs do not span the occupied space (max dev " + std::to_string(span) +
				"); MINAO and the wavefunction disagree on the electrons per atom - an ECP calculation needs the PP MINAO "
				"(Z > 38), an all-electron one Z <= 36", std::cout);
	return r;
}
