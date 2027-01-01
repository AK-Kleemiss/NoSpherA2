#include "pch.h"
#include "tuning.h"
#include "nao.h"
#include "dense_la.h"
#include "wfn_class.h"
#include "integration_params.h"
#include "gto_integrals.h"
#include "constants.h"
#include "nos_math.h"
#include "citations.h"
#include "convenience.h"

using namespace la;

namespace
{
	//M^p for a symmetric PSD M. For p < 0 eigenvalues below rel_floor * max are dropped (pseudo-inverse),
	//so a near-linear dependence cannot blow the transform up.
	dMatrix2 sym_power(const dMatrix2 &M, const double p, const double rel_floor = 1e-10)
	{
		vec w;
		dMatrix2 V;
		sym_eig(M, w, V);
		const double cut = rel_floor * std::max(w.empty() ? -1e300 : w.back(), 1e-300);
		return sym_function(w, V, [&](const double x) {
			return (x > cut) ? std::pow(x, p) : (p < 0.0 ? 0.0 : std::pow(std::max(x, 0.0), p));
		});
	}

	//Diagnostic switches, -tune NAME; off by default and for "0".
	bool nao_knob(const char *name)
	{
		const char *v = tuning(name);
		return v && *v && *v != '0';
	}

	//T = W (W S W)^-1/2 (Reed/Weinhold): S^-1/2 for equal weights; strongly occupied orbitals keep their
	//shape while the diffuse ones absorb the orthogonalisation tails.
	dMatrix2 owso(const dMatrix2 &S, const vec &weights)
	{
		vec w = weights;
		//ponytail: relative floor on the weights; Rydberg occupancies span decades and make W S W singular.
		//Drop it only if a case shows the clamping matters.
		const double wmax = std::max(*std::max_element(w.begin(), w.end()), 1e-300);
		for (size_t i = 0; i < w.size(); i++)
			w[i] = std::max(w[i], 1e-6 * wmax);
		const dMatrix2 WSW = scale_cols(scale_rows(S, w), w);
		//W S W carries the weights squared, so its spectrum spans (wmin/wmax)^2 even for a well-conditioned S;
		//a fixed relative floor would delete the smallest-weight columns, so the floor scales with the weights.
		const double s = *std::min_element(w.begin(), w.end()) / wmax;
		return scale_rows(sym_power(WSW, -0.5, 1e-10 * s * s), w);
	}

	int period_of(const int Z)
	{
		if (Z <= 2) return 1;
		if (Z <= 10) return 2;
		if (Z <= 18) return 3;
		if (Z <= 36) return 4;
		if (Z <= 54) return 5;
		if (Z <= 86) return 6;
		return 7;
	}

	//0 = s, 1 = p, 2 = d, 3 = f
	int block_of(const int Z)
	{
		if (Z == 1 || Z == 2 || Z == 3 || Z == 4 || Z == 11 || Z == 12 || Z == 19 || Z == 20 ||
			Z == 37 || Z == 38 || Z == 55 || Z == 56 || Z == 87 || Z == 88)
			return 0;
		if ((Z >= 57 && Z <= 70) || (Z >= 89 && Z <= 102)) return 3;
		if ((Z >= 21 && Z <= 30) || (Z >= 39 && Z <= 48) || (Z >= 71 && Z <= 80) || (Z >= 103 && Z <= 112))
			return 2;
		return 1;
	}

	//NAO labels use ORCA's m = 0, +1, -1, +2, -2 order.
	std::string shell_label(const int l, const int m)
	{
		static const char *lc = "spdfghik";
		const char letter = (l < 8) ? lc[l] : '?';
		if (l == 0) return std::string(1, letter);
		if (l == 1) {
			static const char *p[3] = { "z", "x", "y" };
			return std::string(1, letter) + p[m];
		}
		if (l == 2) {
			static const char *d[5] = { "z2", "xz", "yz", "x2y2", "xy" };
			return std::string(1, letter) + d[m];
		}
		const int mv = (m == 0) ? 0 : ((m + 1) / 2) * ((m % 2) ? 1 : -1);
		return std::string(1, letter) + "(" + (mv >= 0 ? "+" : "") + std::to_string(mv) + ")";
	}

	//One writer for both dumps, so the comparison script sees a single line format.
	void dump_c_matrix(const char *tag, const dMatrix2 &C, const std::vector<NAO> &orbitals,
					   const vec &occ)
	{
		const int nao = nrows(C);
		std::cout << tag << " index atom l m shell class occ coefficients[" << nao << "]"
				  << std::endl;
		for (int i = 0; i < nao; i++) {
			const NAO &o = orbitals[i];
			std::cout << tag << " " << i << " " << o.atom << " " << o.l << " " << o.m << " "
					  << o.shell << " " << static_cast<int>(o.type) << " " << std::setprecision(10)
					  << std::fixed << occ[i];
			for (int k = 0; k < nao; k++) std::cout << " " << C(k, i);
			std::cout << std::endl;
		}
	}

	const char *class_label(const NAOClass c)
	{
		switch (c) {
		case NAOClass::Core: return "core";
		case NAOClass::Valence: return "valence";
		default: return "Rydberg";
		}
	}
}

void natural_minimal_shells(const int Z, int (&n_shell)[4], int (&n_core)[4])
{
	const int p = period_of(Z), b = block_of(Z);
	n_shell[0] = p;
	n_shell[1] = std::max(0, (b == 1) ? p - 1 : p - 2);
	n_shell[2] = (p < 4) ? 0 : std::max(0, (b == 0) ? p - 4 : p - 3);
	n_shell[3] = (p < 6) ? 0 : std::max(0, (b == 0) ? p - 6 : p - 5);
	for (int l = 0; l < 4; l++) n_core[l] = n_shell[l];
	//the valence shell of a block is one s plus the shell the block is named after
	n_core[0] = std::max(0, n_core[0] - 1);
	if (b == 1) n_core[1] = std::max(0, n_core[1] - 1);
	if (b == 2 || b == 3) n_core[2] = std::max(0, n_core[2] - 1);
	if (b == 3) n_core[3] = std::max(0, n_core[3] - 1);
}

//Shells per l an ECP removes: complete shells in (n, then l) order until its electrons are used up,
//passing over one they cannot fill (4f under a 54-electron [Xe] core), as ecp_core_orbital_count in
//bondwise_analysis.cpp. A lanthanide ECP between 46 and 60 electrons is 4f-in-core: [Kr]4d10 and 4f.
static constexpr int ecp_removed_shells(const int Z, const int ecp_electrons, const int l)
{
	if (Z >= 57 && Z <= 71 && ecp_electrons > 46 && ecp_electrons < 60)
		return l == 3 ? 1 : ecp_removed_shells(Z, 46, l);
	int electrons = ecp_electrons, removed = 0;
	for (int n = 1; n <= 7 && electrons > 0; n++)
		for (int k = 0; k < n && electrons > 0; k++) {
			if (electrons < 2 * (2 * k + 1)) continue;
			electrons -= 2 * (2 * k + 1);
			if (k == l) removed++;
		}
	return removed;
}
static_assert(ecp_removed_shells(53, 28, 0) == 3 && ecp_removed_shells(53, 28, 1) == 2 && ecp_removed_shells(53, 28, 2) == 1,
	"a 28-electron ECP covers 1s..3d");
static_assert(ecp_removed_shells(79, 60, 0) == 4 && ecp_removed_shells(79, 60, 2) == 2 && ecp_removed_shells(79, 60, 3) == 1,
	"a 60-electron ECP covers 1s..4f");
static_assert(ecp_removed_shells(55, 54, 0) == 5 && ecp_removed_shells(55, 54, 1) == 4 && ecp_removed_shells(55, 54, 3) == 0,
	"a 54-electron ECP on Cs is [Xe]: 1s..5p without 4f");
static_assert(ecp_removed_shells(65, 54, 0) == 4 && ecp_removed_shells(65, 54, 1) == 3 && ecp_removed_shells(65, 54, 3) == 1,
	"a 54-electron ECP on Tb is 4f-in-core: [Kr]4d10 and 4f, 5s and 5p kept");

std::vector<NAOBasisFunction> spherical_ao_map(const WFN &wavy)
{
	err_checkf(wavy.get_nr_basis_set_loaded() == wavy.get_ncen(),
			   "NAO/NPA needs the contracted basis set; a primitive-only source (.wfn/.wfx) does not carry one. "
			   "Use the .gbw, .fchk or .molden of the same calculation.",
			   std::cout);
	err_checkf(!wavy.get_d_f_switch(),
			   "NAO/NPA needs a spherical basis; this wavefunction carries Cartesian d/f shells. "
			   "Convert through a spherical .gbw/.molden of the same calculation.",
			   std::cout);
	Int_Params params(wavy);
	const ivec bas = params.get_bas();
	const size_t nbas = params.get_nbas();
	std::vector<NAOBasisFunction> map;
	map.reserve(params.get_nao());
	std::map<std::pair<int, int>, int> shell_counter;
	for (size_t s = 0; s < nbas; s++) {
		const int a = bas[8 * s + 0], l = bas[8 * s + 1];
		const int idx = shell_counter[{ a, l }]++;
		ivec component(2 * l + 1);
		for (int m = 0; m <= 2 * l; m++)
			component[constants::orca_2_pySCF(l, m).value()] = m;
		for (int m = 0; m <= 2 * l; m++)
			map.push_back(NAOBasisFunction{ a, l, idx, component[m] });
	}
	return map;
}

NAOResult build_naos(const dMatrix2 &P_in, const dMatrix2 &S_in, const std::vector<NAOBasisFunction> &ao,
					 const std::vector<atom> &atoms, const ivec &ecp_electrons)
{
	const int nao = static_cast<int>(ao.size());
	err_checkf(static_cast<int>(P_in.extent(0)) == nao && static_cast<int>(S_in.extent(0)) == nao,
			   "NAO: density and overlap do not match the basis map (" +
				   std::to_string(P_in.extent(0)) + "/" + std::to_string(S_in.extent(0)) + " vs " +
				   std::to_string(nao) + ")",
			   std::cout);
	const dMatrix2 &P = P_in, &S = S_in;
	const dMatrix2 SPS = mm(S, mm(P, S));

	//index lists per (atom, l) group, split by shell and by m
	struct Group {
		int atom = 0, l = 0, nshell = 0;
		std::vector<ivec> idx;  //[shell][m]
	};
	std::map<std::pair<int, int>, Group> groups;
	for (int i = 0; i < nao; i++) {
		Group &g = groups[{ ao[i].atom, ao[i].l }];
		g.atom = ao[i].atom;
		g.l = ao[i].l;
		if (static_cast<int>(g.idx.size()) <= ao[i].shell) g.idx.resize(ao[i].shell + 1);
		g.idx[ao[i].shell].push_back(i);
	}

	//1. pre-NAOs: within each (atom, l), solve the m-averaged (S P S)c = w S c.
	//NAO_PRENAO_NET selects the net-density diagnostic.
	const bool prenao_net = nao_knob("NAO_PRENAO_NET");
	dMatrix2 C(nao, nao);
	vec pre_occ(nao, 0.0);
	std::vector<NAO> orbitals(static_cast<size_t>(nao));
	int col = 0;
	std::map<std::pair<int, int>, ivec> group_columns;  //(atom, l) -> column indices, shell-major
	for (auto &kv : groups) {
		Group &g = kv.second;
		g.nshell = static_cast<int>(g.idx.size());
		const int nm = 2 * g.l + 1, ns = g.nshell;
		dMatrix2 Sb(ns, ns), Pb(ns, ns);

		for (int s1 = 0; s1 < ns; ++s1)
		{
			auto& shell1 = g.idx.at(static_cast<size_t>(s1));
			for (int s2 = 0; s2 < ns; ++s2)
			{
				auto& shell2 = g.idx.at(static_cast<size_t>(s2));
				for (int m = 0; m < nm; ++m)
				{
					const int i = shell1.at(static_cast<size_t>(m));
					const int j = shell2.at(static_cast<size_t>(m));

					Sb(s1, s2) += S(i, j) / static_cast<double>(nm);
					Pb(s1, s2) += (prenao_net ? P(i, j) : SPS(i, j)) / static_cast<double>(nm);
				}
			}
		}
		//(S P S)^A c = w S^A c becomes the ordinary eigenproblem X (S P S)^A X y = w y with
		//X = (S^A)^-1/2 and c = X y, which keeps c^T S c = 1
		const dMatrix2 X = sym_power(Sb, -0.5);
		vec ew;
		dMatrix2 ev;
		sym_eig(mm(X, mm(Pb, X)), ew, ev);
		const dMatrix2 Xev = mm(X, ev);
		//descending occupancy: the natural order of the shells of a given l
		for (int k = ns - 1; k >= 0; k--) {
			const double w = ew[k];
			const int shell = ns - 1 - k;
			for (int m = 0; m < nm; m++) {
				for (int s = 0; s < ns; s++)
					C(g.idx[s][m], col) = Xev(s, k);
				pre_occ[col] = w;

				NAO& orbital = orbitals.at(static_cast<size_t>(col));
				orbital.atom = g.atom;
				orbital.l = g.l;
				orbital.m = ao.at(g.idx[0][m]).m; //ORCA-order component, which shell_label and lang_label read
				orbital.shell = shell;
				orbital.n = g.l + 1 + shell;
				group_columns[{g.atom, g.l}].push_back(col);
				++col;
			}
		}
	}
	err_checkf(col == nao, "NAO: lost basis functions while building pre-NAOs", std::cout);

	//2. NMB / NRB partition
	for (auto &kv : groups) {
		const Group &g = kv.second;
		int shells[4] = { 0, 0, 0, 0 }, cores[4] = { 0, 0, 0, 0 };
		const int Z = atoms[g.atom].get_charge();
		natural_minimal_shells(Z, shells, cores);
		int n_nmb = (g.l < 4) ? shells[g.l] : 0;
		int n_core = (g.l < 4) ? cores[g.l] : 0;
		//an ECP removes the lowest shells of an l from the basis: the first pre-NAO of this l is the
		//first shell above the ECP core
		const int removed = (g.l < 4) ? ecp_removed_shells(Z, ecp_electrons.at(static_cast<size_t>(g.atom)), g.l) : 0;
		n_nmb = std::max(0, n_nmb - removed);
		n_core = std::max(0, n_core - removed);
		if (n_nmb > g.nshell) {
			n_core = std::max(0, n_core - (n_nmb - g.nshell));
			n_nmb = g.nshell;
		}

		const auto gc_it = group_columns.find({ g.atom, g.l });

		for (const int c : gc_it->second) {
			NAO& orbital = orbitals.at(static_cast<size_t>(c));

			const int sh = orbital.shell;

			orbital.type =
				(sh < n_core) ? NAOClass::Core :
				(sh < n_nmb) ?  NAOClass::Valence :
								NAOClass::Rydberg;

			orbital.n += removed;
		}
	}

	//Dump the AO -> pre-NAO transform for comparison with NBO 7 unit 32.
	if (nao_knob("NAO_DUMP_CPRE")) dump_c_matrix("NAOCPRE", C, orbitals, pre_occ);

	//3. Schmidt-project core, valence, then Rydberg, and OWSO within each class.
	//NAO_LEGACY_CASCADE omits the Rydberg re-naturalisation (step 5) for comparison.
	const bool legacy_cascade = nao_knob("NAO_LEGACY_CASCADE");
	ivec cols_by_class[3];
	for (int i = 0; i < nao; i++)
		cols_by_class[static_cast<int>(orbitals[i].type)].push_back(i);
	//(atom, l) -> columns, shell-major, for the m-averaging in step 4 and in the weight update
	std::map<std::pair<int, int>, ivec> l_blocks;
    
	for (int i = 0; i < nao; ++i)
	{
		const NAO& o = orbitals.at(static_cast<size_t>(i));
		l_blocks[{o.atom, o.l}].push_back(i);
	}
    
	//Use pre-NAO occupancies for core and valence OWSO; Rydberg weights come from step 5.
	dMatrix2 done(nao, 0);  //everything orthonormalised so far, in S
	for (int cls = 0; cls < 3; cls++) {
		const ivec &cols = cols_by_class[cls];
		if (cols.empty()) continue;

		const int nb = static_cast<int>(cols.size());
		dMatrix2 B(nao, nb);
		vec w(nb);

		for (int j = 0; j < nb; j++) {
			const int c = cols.at(static_cast<size_t>(j));

			for (int i = 0; i < nao; i++) B(i, j) = C(i, c);
			w[j] = std::max(pre_occ[c], 0.0);
		}
		if (ncols(done) > 0) {
			B = add(B, mm(done, mm(done, mm(S, B), true)), -1.0);
			const dMatrix2 SB = mm(S, B);
			//one S pass per column: the columns are independent
#pragma omp parallel for schedule(dynamic)
			for (int j = 0; j < nb; ++j)
			{
				double norm2 = 0.0;
				for (int i = 0; i < nao; i++) norm2 += B(i, j) * SB(i, j);
				const double f = std::sqrt(std::max(norm2, 1e-300));
				for (int i = 0; i < nao; i++) B(i, j) /= f;
			}
		}
		//5. intracenter naturalisation of the NRBs: re-naturalise the Schmidt-projected Rydberg block before its OWSO
		if (cls == 2 && !legacy_cascade) {
			const dMatrix2 Sloc = congruence(B, S), Ploc = congruence(B, SPS);
std::map<std::pair<int, int>, ivec> ryd_blocks;  //(atom, l) -> LOCAL columns of B
			for (size_t j = 0; j < cols.size(); j++)
				ryd_blocks[{ orbitals[cols[j]].atom, orbitals[cols[j]].l }].push_back(static_cast<int>(j));
			const dMatrix2 Bold = B;  //the combination reads the old vectors while B is overwritten
			for (const auto &kv : ryd_blocks) {
				const int nm_r = 2 * kv.first.second + 1;
				const ivec &grp = kv.second;  //shell-major, m contiguous, descending pre-NAO occupancy
				const int ns_r = static_cast<int>(grp.size()) / nm_r;
				dMatrix2 Sb(ns_r, ns_r), Pb(ns_r, ns_r);
				for (int s1 = 0; s1 < ns_r; s1++)
					for (int s2 = 0; s2 < ns_r; s2++)
						for (int m = 0; m < nm_r; m++) {
							Sb(s1, s2) += Sloc(grp[s1 * nm_r + m], grp[s2 * nm_r + m]) / nm_r;
							Pb(s1, s2) += Ploc(grp[s1 * nm_r + m], grp[s2 * nm_r + m]) / nm_r;
						}
				const dMatrix2 X = sym_power(Sb, -0.5);
				vec ew;
				dMatrix2 ev;
				sym_eig(mm(X, mm(Pb, X)), ew, ev);
				const dMatrix2 Xev = mm(X, ev);
				for (int sh = 0; sh < ns_r; sh++) {
					const int k = ns_r - 1 - sh;  //descending occupancy, as step 1
					for (int m = 0; m < nm_r; m++) {
						const int dst = grp[sh * nm_r + m];
						for (int i = 0; i < nao; i++) {
							double v = 0.0;
							for (int s = 0; s < ns_r; s++) v += Xev(s, k) * Bold(i, grp[s * nm_r + m]);
							B(i, dst) = v;
						}
						w[dst] = std::max(ew[k], 0.0);
					}
				}
			}
		}
		if (!nao_knob("NAO_OWSO_OFF"))
			B = mm(B, owso(congruence(B, S), w));
		//the weighted inverse square root leaves near-zero-weight directions orthonormal only to ~1e-5; one
		//unweighted Loewdin on I + O(1e-5) cleans that up without moving the occupied orbitals
		B = mm(B, sym_power(congruence(B, S), -0.5));


		for (int j = 0; j < nb; ++j)
			for (int i = 0; i < nao; i++) C(i, cols.at(static_cast<size_t>(j))) = B(i, j);

		const int old_cols = ncols(done);

		dMatrix2 new_done(nao, old_cols + nb);

		for (int i = 0; i < nao; i++) {
			for (int j = 0; j < old_cols; j++) new_done(i, j) = done(i, j);
			for (int j = 0; j < nb; j++) new_done(i, old_cols + j) = B(i, j);
		}

		done = std::move(new_done);
	}

	//4. natural character: re-diagonalise the m-averaged density within each (atom, l) block.
	//Intra-atomic rotations preserve atomic charges but can change Val/Ryd populations.
	const dMatrix2 Porb = congruence(C, SPS);
	//NAO_DUMP_STEP3: the occupancies step 4 inherits
	if (nao_knob("NAO_DUMP_STEP3")) {
		std::cout << "STEP3 atom l shell class occ_per_component pre_occ_per_component" << std::endl;
		for (const auto &kv : l_blocks) {
			const int nm = 2 * kv.first.second + 1;
			const ivec &cols = kv.second;
			for (size_t sh = 0; sh * nm < cols.size(); sh++) {
				double occ = 0.0, pre = 0.0;
				for (int m = 0; m < nm; m++) {
					occ += Porb(cols[sh * nm + m], cols[sh * nm + m]) / nm;
					pre += pre_occ[cols[sh * nm + m]] / nm;
				}
				std::cout << "STEP3 " << kv.first.first << " " << kv.first.second << " " << sh
						  << " " << static_cast<int>(orbitals[cols[sh * nm]].type)
						  << " " << std::setprecision(8) << std::fixed << occ
						  << " " << pre << std::endl;
			}
		}
	}
	//Core remains separate; valence and Rydberg share a block unless NAO_CLASS_SPLIT is set.
	const bool class_split = nao_knob("NAO_CLASS_SPLIT");
	const bool core_pooled = nao_knob("NAO_CORE_POOLED");
	std::vector<ivec> blocks;
	for (auto &kv : l_blocks) {
		const int nm_of_block = 2 * kv.first.second + 1;
		const ivec &all = kv.second;
		if (!class_split && core_pooled) { blocks.push_back(all); continue; }
		ivec per_class[3];
		for (size_t j = 0; j * nm_of_block < all.size(); j++) {
			const int cls = static_cast<int>(orbitals[all[j * nm_of_block]].type);
			//bucket 0 is the core either way; without the full split, valence and Rydberg share 1
			const int bucket = class_split ? cls : (cls == 0 ? 0 : 1);
			for (int m = 0; m < nm_of_block; m++)
				per_class[bucket].push_back(all[j * nm_of_block + m]);
		}
		for (int b = 0; b < 3; b++)
			if (!per_class[b].empty()) blocks.push_back(per_class[b]);
	}
	for (const ivec &block_cols : blocks) {
		const ivec &cols = block_cols;
		const int l = orbitals[cols[0]].l, nm = 2 * l + 1;
		const int ns = static_cast<int>(cols.size()) / nm;
		if (ns <= 1) continue;
		//cols is shell-major with the m components contiguous
		dMatrix2 B(ns, ns);
		for (int s1 = 0; s1 < ns; s1++)
			for (int s2 = 0; s2 < ns; s2++)
				for (int m = 0; m < nm; m++)
					B(s1, s2) += Porb(cols[s1 * nm + m], cols[s2 * nm + m]) / nm;
		vec ew;
		dMatrix2 ev;
		sym_eig(B, ew, ev);
		dMatrix2 rot(nao, ns * nm);
		for (int k = ns - 1; k >= 0; k--) {
			const int shell = ns - 1 - k;
			for (int m = 0; m < nm; m++)
				for (int i = 0; i < nao; i++) {
					double v = 0.0;
					for (int s = 0; s < ns; s++) v += ev(s, k) * C(i, cols[s * nm + m]);
					rot(i, shell * nm + m) = v;
				}
		}
		for (int j = 0; j < ns * nm; j++)
			for (int i = 0; i < nao; i++) C(i, cols[j]) = rot(i, j);
	}

	const dMatrix2 Pfin = congruence(C, SPS);
	for (int i = 0; i < nao; i++) orbitals[i].occupation = Pfin(i, i);

	//Dump the AO -> NAO transform for comparison with NBO 7 unit 33.
	if (nao_knob("NAO_DUMP_C")) dump_c_matrix("NAOC", C, orbitals, diagonal(Pfin));
	NAOResult res;

	res.C = C;
res.orbitals = orbitals;
	res.atoms.resize(atoms.size());
	for (size_t a = 0; a < atoms.size(); a++) {
		res.atoms[a].index = static_cast<int>(a);
		res.atoms[a].Z = atoms[a].get_charge();
		res.atoms[a].label = atoms[a].get_label();
		res.atoms[a].Z_eff = atoms[a].get_charge() - ecp_electrons[a];
	}
	for (const NAO &o : orbitals) {
		NAOAtom &at = res.atoms[o.atom];
		at.population += o.occupation;
		if (o.type == NAOClass::Core) at.core += o.occupation;
		else if (o.type == NAOClass::Valence) at.valence += o.occupation;
		else at.rydberg += o.occupation;
	}
	for (NAOAtom &at : res.atoms) {
		at.charge = at.Z_eff - at.population;
		res.population += at.population;
		res.core += at.core;
		res.valence += at.valence;
		res.rydberg += at.rydberg;
	}
	return res;
}

namespace
{
	NAOResult analyse(const dMatrix2 &P, const dMatrix2 &S, const std::vector<NAOBasisFunction> &ao,
					  const WFN &wavy)
	{
		const std::vector<atom> ats = wavy.get_atoms();
		ivec ecp(ats.size(), 0);
		if (wavy.get_has_ECPs())
			for (size_t a = 0; a < ats.size(); a++)
				ecp[a] = wavy.get_atom_ECP_electrons(static_cast<int>(a));
		return build_naos(P, S, ao, ats, ecp);
	}

	NAOResult project_spin(const NAOResult &total, const dMatrix2 &P, const dMatrix2 &S)
	{
		NAOResult res = total;
		const dMatrix2 D = congruence(total.C, mm(S, mm(P, S)));
		res.population = res.core = res.valence = res.rydberg = 0.0;
		for (NAOAtom &a : res.atoms)
			a.population = a.core = a.valence = a.rydberg = 0.0;
		for (size_t i = 0; i < res.orbitals.size(); i++) {
			NAO &o = res.orbitals[i];
			o.occupation = D(i, i);
			NAOAtom &a = res.atoms[o.atom];
			a.population += o.occupation;
			if (o.type == NAOClass::Core) a.core += o.occupation;
			else if (o.type == NAOClass::Valence) a.valence += o.occupation;
			else a.rydberg += o.occupation;
		}
		for (NAOAtom &a : res.atoms) {
			a.charge = a.Z_eff - a.population;
			res.population += a.population;
			res.core += a.core;
			res.valence += a.valence;
			res.rydberg += a.rydberg;
		}
		return res;
	}
}

dMatrix2 ao_overlap(const WFN &wavy)
{
	Int_Params params(wavy);
	vec S_flat;
	compute2C(Int2C::Overlap_SPH, params, S_flat);
	const size_t n = static_cast<size_t>(std::llround(std::sqrt(static_cast<double>(S_flat.size()))));
	dMatrix2 S = reshape<dMatrix2>(S_flat, Shape2D(n, n));
	//An ORCA-convention density (gbw, or a molden written from one) flips the sign of the |m| = 3, 4, 7, 8
	//components, so the overlap has to as well (origin_has_orca_pure_phases, as in the FILE47 writer);
	//otherwise Tr(P S) misses electrons and every NAO population inherits it.
	if (origin_has_orca_pure_phases(wavy.get_origin())) {
		const ivec bas = params.get_bas();
		bvec flip(n, false);
		size_t k = 0;
		for (size_t s = 0; s < params.get_nbas() && k < n; s++) {
			const int l = bas[8 * s + 1];
			for (int m = -l; m <= l && k < n; m++, k++)
				flip[k] = orca_pure_sign_flips(m);
		}
		for (size_t i = 0; i < n; i++)
			for (size_t j = 0; j < n; j++)
				if (flip[i] != flip[j]) S(i, j) = -S(i, j);
	}
	return S;
}

void check_natural_charge(const NAOResult &nao, const WFN &wavy, std::ostream &log)
{
	double charge = 0.0, nuclei = 0.0;
	for (const NAOAtom &a : nao.atoms) charge += a.charge, nuclei += a.charge + a.population;
	const double expected = nuclei - wavy.count_nr_electrons();
	err_checkf(std::abs(charge - expected) < 1e-3, "NAO/NPA: the natural charges add up to " + std::to_string(charge) + ", the molecule has " + std::to_string(expected) +
			   ": the basis set and the density of " + wavy.get_path().string() + " do not belong together", log);
}

NPAResult natural_population_analysis(const WFN &wavy)
{
	const std::vector<NAOBasisFunction> ao = spherical_ao_map(wavy);
	const dMatrix2 S = ao_overlap(wavy);
	const dMatrix2 P = wavy.get_dm();
	err_checkf(P.extent(0) == ao.size(),
			   "NAO/NPA: this wavefunction carries no density matrix over the contracted basis "
			   "- use the .gbw, .fchk or .molden of the same run.",
			   std::cout);

	NPAResult res;
	const dMatrix2 Pb = wavy.get_dm_beta();
	if (wavy.get_is_unrestricted() && Pb.extent(0) == ao.size()) {
		dMatrix2 Pa(ao.size(), ao.size());
		for (size_t i = 0; i < ao.size(); i++)
			for (size_t j = 0; j < ao.size(); j++)
				Pa(i, j) = P(i, j) - Pb(i, j);
		res.total = analyse(P, S, ao, wavy);
		res.alpha = project_spin(res.total, Pa, S);
		res.beta = project_spin(res.total, Pb, S);
		res.spin_resolved = true;
		res.spin_population.resize(res.total.atoms.size(), 0.0);
		for (size_t a = 0; a < res.total.atoms.size(); a++)
			res.spin_population[a] = res.alpha.atoms[a].population - res.beta.atoms[a].population;
	}
	else {
		err_checkf(!wavy.get_is_unrestricted(),
				   "NAO/NPA: this reader did not keep a beta density, so the open-shell case "
				   "cannot be resolved by spin. Read the calculation from a .gbw or .molden.",
				   std::cout);
		res.total = analyse(P, S, ao, wavy);
	}
	check_natural_charge(res.total, wavy, std::cout);
	return res;
}

namespace
{
	//Clamp |occ| < 1e-9 to 0 so a near-empty Rydberg NAO does not print as -0.00000; a genuinely
	//negative occupancy keeps its sign.
	double printable_occupation(const double occ)
	{
		return std::abs(occ) < 1e-9 ? 0.0 : occ;
	}

	//"O1", the label every other NoSpherA2 table uses for an atom
	std::string atom_name(const NAOResult &r, const int a)
	{
		return r.atoms[a].label + std::to_string(a + 1);
	}

	//with_charge = false for one spin alone: Z_eff minus that spin's population is not a charge
	void print_one(const NAOResult &r, const std::string &what, std::ostream &out,
				   const bool with_charge = true)
	{
		using namespace std;
		if (!r.orbitals.empty()) {
			out << "\nNatural atomic orbital occupancies (" << what << "):\n"
				<< "    nao  atom  function  class    shell   occupancy\n";
			int last_atom = -1;
			for (size_t i = 0; i < r.orbitals.size(); i++) {
				const NAO &o = r.orbitals[i];
				if (o.atom != last_atom && last_atom >= 0) out << "\n";
				last_atom = o.atom;
				out << setw(7) << i + 1 << "  " << left << setw(6) << atom_name(r, o.atom) << setw(10)
					<< shell_label(o.l, o.m) << setw(9) << class_label(o.type) << o.n
					<< setw(4) << string(1, "spdfghik"[std::min(o.l, 7)]) << right << setw(12) << fixed
					<< setprecision(5) << printable_occupation(o.occupation) << "\n";
			}
		}
		//one spin on its own has no charge, so that column is left out rather than filled with dashes
		out << "\nNatural population analysis (" << what << "):\n"
			<< "  atom   " << (with_charge ? "    charge" : "") << "      core   valence   Rydberg     total\n";
		out << fixed << setprecision(5);
		for (const NAOAtom &a : r.atoms) {
			out << "  " << left << setw(7) << atom_name(r, a.index) << right;
			if (with_charge) out << setw(10) << a.charge;
			out << setw(10) << a.core << setw(10) << a.valence << setw(10) << a.rydberg << setw(10)
				<< a.population << "\n";
		}
		out << "  " << left << setw(7) << "total" << right;
		if (with_charge) {
			//the molecular charge: rounding noise below the last digit would print as "-0.00000"
			const double charge = std::accumulate(r.atoms.begin(), r.atoms.end(), 0.0,
												  [](double s, const NAOAtom &a) { return s + a.charge; });
			out << setw(10) << (std::abs(charge) < 5e-6 ? 0.0 : charge);
		}
		out << setw(10) << r.core << setw(10) << r.valence << setw(10) << r.rydberg << setw(10)
			<< r.population << "\n";

		if (r.orbitals.empty()) return;
		out << "\nNatural electron configurations (" << what << ", shells above 0.005 e):\n";
		for (const NAOAtom &a : r.atoms) {
			std::map<std::pair<int, int>, double> shells;  //(n, l) -> occupancy
			bool has_core = false;
			for (const NAO &o : r.orbitals) {
				if (o.atom != a.index) continue;
				if (o.type == NAOClass::Core) { has_core = true; continue; }
				shells[{ o.n, o.l }] += o.occupation;
			}
			out << "  " << left << setw(7) << atom_name(r, a.index) << right << (has_core ? "[core] " : "");
			bool first = true;
			for (const auto &kv : shells) {
				if (kv.second < 0.005) continue;
				out << (first ? "" : "  ") << kv.first.first << "spdfghik"[std::min(kv.first.second, 7)] << " "
					<< setprecision(2) << kv.second;
				first = false;
			}
			out << "\n";
		}
	}
}

void print_npa(const NPAResult &result, std::ostream &out)
{
	const ostream_format_guard restore_format(out);
	citations::cite(citations::Method::NAONPA, out);
	print_one(result.total, "total density", out);
	if (result.spin_resolved) {
		print_one(result.alpha, "alpha spin", out, false);
		print_one(result.beta, "beta spin", out, false);
		out << "\nNatural charges and spin populations:\n"
			<< "  atom       charge  spin (alpha - beta)\n"
			<< std::fixed << std::setprecision(5);
		for (size_t a = 0; a < result.total.atoms.size(); a++)
			out << "  " << std::left << std::setw(7) << atom_name(result.total, static_cast<int>(a))
				<< std::right << std::setw(10) << result.total.atoms[a].charge << std::setw(12)
				<< result.spin_population[a] << "\n";
	}
	out << std::endl;
}
