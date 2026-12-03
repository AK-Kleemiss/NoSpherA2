#include "pch.h"
#include "structure_factors.h"
#include "basis_set.h"
#include "integrator.h"
#include "tuning.h"
#include <bite/drivers.hpp>
#include <bite/density_fitting.hpp>
#include <bite/grid.hpp>

//XCW's per-atom form factors from an RI fit of rho(D) instead of the grid weights, see structure_factors::xcw_ri
namespace {
	//real spherical harmonics as bite's spherical functions carry them, the convention of its integrals: a raw
	//one-primitive shell e^(-r^2) at the origin on the unit sphere, times e; dirs x, y, z per direction, rows the
	//directions, columns m (row-major, as bite writes the values)
	dMatrix2 bite_ylm(const int l, const vec& dirs)
	{
		const bite::Basis b({ bite::Shell{ l, { 0.0, 0.0, 0.0 }, { 1.0 }, { 1.0 } } }, bite::Angular::Spherical, bite::Normalization::Raw);
		const size_t nd = dirs.size() / 3;
		dMatrix2 Y(nd, 2 * l + 1);
		bite::ao_values(b, nd, dirs.data(), 0, Y.data());
		la::scale(Y, std::exp(1.0));
		return Y;
	}

	//the unit vectors of the points, x, y, z per point; r their lengths
	vec unit(const vec& x, const vec& y, const vec& z, vec& r)
	{
		const int n = static_cast<int>(x.size());
		vec d(3 * static_cast<size_t>(n));
		r.resize(n);
		for (int p = 0; p < n; p++) {
			double* dp = d.data() + 3 * static_cast<size_t>(p);
			r[p] = std::sqrt(x[p] * x[p] + y[p] * y[p] + z[p] * z[p]);
			if (r[p] > 0.0) { dp[0] = x[p] / r[p]; dp[1] = y[p] / r[p]; dp[2] = z[p] / r[p]; }
			else { dp[0] = 0.0; dp[1] = 0.0; dp[2] = 1.0; }
		}
		return d;
	}
}

void structure_factors::setup_ri(const bite::Basis& ao)
{
	const int ng = model_data.ncen;
	WFN atoms_wfn(e_origin::NOT_YET_DEFINED);
	for (int g = 0; g < ng; g++)
		atoms_wfn.push_back_atom(constants::atnr2letter(asym_atoms[g].type), asym_atoms[g].pos[0], asym_atoms[g].pos[1], asym_atoms[g].pos[2], asym_atoms[g].type);
	//gen_auto_aux reads the WFN-file convention, types from 1; the library stores l
	for (int a = 0; a < atoms_wfn.get_ncen(); a++)
		for (const SimplePrimitive& p : (*orbital_basis)[atoms_wfn.get_atom_charge(a) - 1])
			atoms_wfn.push_back_atom_basis_set(a, p.exp, p.coefficient, p.type + 1, p.shell);
	std::vector<std::shared_ptr<BasisSet>> aux;
	for (const auto& b : opt->aux_basis) aux.push_back(std::make_shared<BasisSet>(*b));
	if (aux.empty())
		aux.push_back(std::make_shared<BasisSet>());
	//an empty set is auto_aux, filled for these atoms as generate_aux_wfn fills it
	for (const auto& b : aux)
		if (b->get_primitive_count() == 0) b->gen_auto_aux(atoms_wfn);
	for (size_t i = 1; i < aux.size(); i++) *aux[0] += *aux[i];
	XR.aux_set = aux[0];
	//the shells atom by atom as BasisSet::to_AOBasis listed them, unit-normalised
	std::vector<bite::Shell> sh;
	for (int g = 0; g < ng; g++) {
		const std::span<const SimplePrimitive> p = (*aux[0])[asym_atoms[g].type - 1];
		for (int i = 0; i < static_cast<int>(p.size()); i++) {
			if (i == 0 || p[i].shell != p[i - 1].shell) sh.push_back({ p[i].type, { asym_atoms[g].pos[0], asym_atoms[g].pos[1], asym_atoms[g].pos[2] }, {}, {}, 1, g });
			sh.back().exponents.push_back(p[i].exp);
			sh.back().coefficients.push_back(p[i].coefficient);
		}
	}
	setup_ri(ao, bite::Basis(std::move(sh), bite::Angular::Spherical), opt->multipole_lmax, opt->multipole_strength, opt->multipole_scheme);
}

void structure_factors::setup_ri(const bite::Basis& ao, const bite::Basis& aux, const int lmax, const double strength, const MultipoleScheme scheme)
{
	err_checkf(aux.angular() == bite::Angular::Spherical, "-xcw_partition ri: the auxiliary basis has to be spherical", std::cout);
	XR.aux = aux;
	const int ng = model_data.ncen, nc = static_cast<int>(XG.inversion_link.size()), n = static_cast<int>(ao.nbf()), na = static_cast<int>(aux.nbf());
	XR.nbf = n;
	XR.naux = na;
	XR.lmax = lmax;
	XR.n_mom = (lmax + 1) * (lmax + 1);
	//(mu nu|P) = (nu mu|P): bite's store keeps mu >= nu only, (P, mu (mu + 1) / 2 + nu) read column-major, half the
	//square; NOSPHERA2_XCW_RI_FULL keeps the square, (P, mu n + nu)
	XR.packed = tuning("NOSPHERA2_XCW_RI_FULL") == nullptr;
	const size_t npair = XR.packed ? static_cast<size_t>(n) * (n + 1) / 2 : static_cast<size_t>(n) * n;
	//(mu nu|P) over what -mem leaves (or NOSPHERA2_XCW_RI_DIRECT): contracted on the fly by the J-engine, no store
	const size_t bytes = npair * na * sizeof(double);
	XR.direct = tuning("NOSPHERA2_XCW_RI_DIRECT") || (free_memory() != 0 && bytes >= free_memory());
	XR.ao = ao;
	if (!XR.direct) {
		XR.B = dMatrix2(npair, na);
		if (XR.packed) bite::coulomb_3c_packed(ao, aux, XR.B.data());
		else bite::coulomb_3c(ao, aux, XR.B.data());
	}
	//NOSPHERA2_XCW_RI_PACK_CHECK: 2 B D of the square and of the packed store at a random symmetric D
	if (XR.packed && !XR.direct && tuning("NOSPHERA2_XCW_RI_PACK_CHECK")) {
		vec Q(static_cast<size_t>(na) * n * n);
		bite::coulomb_3c(ao, aux, Q.data());
		std::mt19937 gen(11);
		std::uniform_real_distribution<double> u(-1.0, 1.0);
		dMatrix2 D(n, n);
		for (int i = 0; i < n; i++)
			for (int j = i; j < n; j++) D(i, j) = D(j, i) = u(gen);
		vec Df(static_cast<size_t>(n) * n), Dp(npair);
		for (int i = 0, k = 0; i < n; i++)
			for (int j = 0; j < n; j++) {
				Df[static_cast<size_t>(i) * n + j] = D(i, j);
				if (j <= i) Dp[k++] = j == i ? D(i, j) : D(i, j) + D(j, i);
			}
		vec a(na), b(na);
		cblas_dgemv(CblasColMajor, CblasNoTrans, na, n * n, 2.0, Q.data(), na, Df.data(), 1, 0.0, a.data(), 1);
		cblas_dgemv(CblasColMajor, CblasNoTrans, na, (int)npair, 2.0, XR.B.data(), na, Dp.data(), 1, 0.0, b.data(), 1);
		double d_max = 0.0, a_max = 0.0;
		for (int P = 0; P < na; P++) {
			d_max = std::max(d_max, std::abs(a[P] - b[P]));
			a_max = std::max(a_max, std::abs(a[P]));
		}
		std::cout << "XCW RI packed store check: max |dg| / max |g| " << std::scientific << std::setprecision(3)
			<< d_max / a_max << std::defaultfloat << std::endl;
	}
	vec H(static_cast<size_t>(na) * na);
	bite::coulomb_2c(aux, H.data());
	//the aux functions by atom: a basis lists its shells atom by atom
	ivec bf_atom(na);
	for (int s = 0; s < static_cast<int>(aux.nshell()); s++) {
		const bite::ShellView sh = aux.shell(s);
		err_checkf(sh.atom >= 0 && sh.atom < ng, "-xcw_partition ri: aux shell " + std::to_string(s) + " is on no atom of the model", std::cout);
		for (int f = 0; f < sh.nfunc; f++) bf_atom[sh.offset + f] = sh.atom;
	}
	XR.atom_start.assign(ng + 1, 0);
	for (int P = 0; P < na; P++) {
		err_checkf(P == 0 || bf_atom[P] >= bf_atom[P - 1], "The auxiliary basis does not list its shells atom by atom", std::cout);
		XR.atom_start[bf_atom[P] + 1] = P + 1;
	}
	for (int g = 0; g < ng; g++) XR.atom_start[g + 1] = std::max(XR.atom_start[g + 1], XR.atom_start[g]);
	//k at every cleaned entry
	vec kx(nc), ky(nc), kz(nc);
	for (int c = 0; c < nc; c++) {
		const int idx = XG.inversion_link[c][0];
		kx[c] = k_pt[0][idx]; ky[c] = k_pt[1][idx]; kz[c] = k_pt[2][idx];
	}
	ri_kernels(kx, ky, kz, XR.F, -1);
	if (lmax >= 0) XR.R = dMatrix2(static_cast<size_t>(ng) * XR.n_mom, na);
	XR.s2.assign(static_cast<size_t>(ng) * XR.n_mom, 0.0);
	for (int g = 0; g < ng; g++) {
		const double r_cov = constants::ang2bohr(constants::covalent_radii[asym_atoms[g].type]);
		for (int l = 0; l <= lmax; l++)
			for (int m = 0; m <= 2 * l; m++)
				XR.s2[static_cast<size_t>(g) * XR.n_mom + static_cast<size_t>(l) * l + m] = std::pow(strength * (l == 0 ? std::sqrt(constants::FOUR_PI) : std::pow(r_cov, -l)), 2);
	}
	for (int s = 0; s < static_cast<int>(aux.nshell()); s++) {
		const bite::ShellView sh = aux.shell(s);
		const int l = sh.l, P0 = static_cast<int>(sh.offset), g = sh.atom;
		double moment = 0.0;
		for (int p = 0; p < sh.nprim; p++)
			moment += sh.coefs[p] * std::tgamma(l + 1.5) / (2.0 * std::pow(sh.exps[p], l + 1.5));
		if (l <= lmax)
			for (int m = 0; m <= 2 * l; m++)
				XR.R(static_cast<size_t>(g) * XR.n_mom + static_cast<size_t>(l) * l + m, P0 + m) = moment;
	}
	//the grid partition's moments about each nucleus, r^l Y_lm at the points of the atom's grid, and per l the map from
	//constants::spherical_harmonic's real harmonics to bite's, fitted on 64 directions
	if (lmax >= 0) {
		std::mt19937 gen(3);
		std::normal_distribution<double> nd;
		vec x(64), y(64), z(64), r;
		for (int i = 0; i < 64; i++) { x[i] = nd(gen); y[i] = nd(gen); z[i] = nd(gen); }
		const vec dirs = unit(x, y, z, r);
		XR.A.assign(lmax + 1, dMatrix2());
		for (int l = 0; l <= lmax; l++) {
			//A^T = the least-squares solution of Yn^T A^T = Y_bite^T over the 64 directions; rows the directions
			dMatrix2 YnT(64, 2 * l + 1);
			for (int i = 0; i < 64; i++) {
				const double* d = dirs.data() + 3 * static_cast<size_t>(i);
				for (int m = -l; m <= l; m++) YnT(i, l + m) = constants::spherical_harmonic(l, m, d);
			}
			XR.A[l] = la::transposed(la::lstsq(YnT, bite_ylm(l, dirs)));
		}
		XR.M.assign(ng, vec());
		for (int g = 0; g < ng; g++) {
			vec r;
			const vec d = unit(XG.d1[g], XG.d2[g], XG.d3[g], r);
			const int np = static_cast<int>(r.size());
			XR.M[g].assign(static_cast<size_t>(XR.n_mom) * np, 0.0);
			for (int l = 0; l <= lmax; l++) {
				const dMatrix2 Y = bite_ylm(l, d);
				for (int m = 0; m <= 2 * l; m++)
					for (int p = 0; p < np; p++)
						XR.M[g][static_cast<size_t>(l * l + m) * np + p] = std::pow(r[p], l) * Y(p, m);
			}
		}
		//H += R^T diag(s2) R
		const dMatrix2 RtSR = la::mm(la::scale_rows(XR.R, XR.s2), XR.R, true);
		for (size_t i = 0; i < H.size(); i++) H[i] += RtSR.data()[i];
	}
	err_checkf(cholesky_factor(H, na) == 0, "-xcw_partition ri: the fit metric is not positive definite", std::cout);
	XR.H = std::move(H);
	XR.on = true;
	XR.mulliken = lmax == 0 && scheme == MultipoleScheme::MULLIKEN;
	if (XR.mulliken) {
		XR.S = dMatrix2(n, n);
		bite::overlap(ao, XR.S.data());
		XR.bf_atom.assign(n, 0);
		for (int s = 0; s < static_cast<int>(ao.nshell()); s++) {
			const bite::ShellView sh = ao.shell(s);
			err_checkf(sh.atom >= 0 && sh.atom < ng, "-xcw_partition ri: orbital shell " + std::to_string(s) + " is on no atom of the model", std::cout);
			for (int f = 0; f < sh.nfunc; f++) XR.bf_atom[sh.offset + f] = sh.atom;
		}
	}
	else if (lmax == 0 && (scheme == MultipoleScheme::NUCLEAR || scheme == MultipoleScheme::SANDERSON)) {
		WFN atoms(e_origin::NOT_YET_DEFINED);
		for (int g = 0; g < ng; g++) atoms.push_back_atom(asym_atoms[g].label, asym_atoms[g].pos[0], asym_atoms[g].pos[1], asym_atoms[g].pos[2], asym_atoms[g].type);
		const vec pop = DensityFitting::population_targets(atoms, scheme == MultipoleScheme::NUCLEAR ? DensityFitting::CHARGE_SCHEME::NUCLEAR : DensityFitting::CHARGE_SCHEME::SANDERSON_ESTIMATE);
		vec2 m(ng, vec(1));
		for (int g = 0; g < ng; g++) m[g][0] = pop[g] / std::sqrt(constants::FOUR_PI);
		set_ri_targets(m);
	}
	const char* names[] = { "TFVC", "Hirshfeld", "MBIS", "EMBIS", "Nuclear", "Mulliken", "Sanderson" };
	std::cout << "XCW partition: RI fit, " << na << " auxiliary functions, (mu nu|P) " << (XR.direct ? "contracted directly (" + std::to_string(bytes >> 20) + " MB not stored)" : std::to_string((XR.B.size() * sizeof(double)) >> 20) + " MB")
		<< (lmax >= 0 ? ", moments restrained to " + std::string(names[static_cast<int>(scheme)]) + "'s through l = " + std::to_string(lmax) : std::string()) << std::endl;
}

//F_P(k) = i^l Y_lm(k^) Sum_p c_p pi^(3/2) (k/2)^l e^(-k^2/4a) / a^(l+3/2), the transform of c_p r^l e^(-a r^2) Y_lm
void structure_factors::ri_kernels(const vec& kx, const vec& ky, const vec& kz, std::vector<cvec>& F, const int only) const
{
	const bite::Basis& aux = *XR.aux;
	const int ng = model_data.ncen, nk = static_cast<int>(kx.size()), lmax_aux = aux.max_l();
	vec k;
	const vec kd = unit(kx, ky, kz, k);
	std::vector<dMatrix2> Yk(lmax_aux + 1);
	for (int l = 0; l <= lmax_aux; l++) Yk[l] = bite_ylm(l, kd);
	F.assign(ng, cvec());
	//an atom with sym_fact 0 has no weight in F and no table
	for (int g = 0; g < ng; g++)
		if ((only < 0 || g == only) && asym_atoms[g].sym_fact != 0.0) F[g].assign(static_cast<size_t>(nk) * (XR.atom_start[g + 1] - XR.atom_start[g]), cdouble(0, 0));
	const cdouble il[4] = { { 1, 0 }, { 0, 1 }, { -1, 0 }, { 0, -1 } };
	for (int s = 0; s < static_cast<int>(aux.nshell()); s++) {
		const bite::ShellView sh = aux.shell(s);
		const int l = sh.l, P0 = static_cast<int>(sh.offset), g = sh.atom, j0 = P0 - XR.atom_start[g];
		if (F[g].empty()) continue;
#pragma omp parallel for
		for (int c = 0; c < nk; c++) {
			double rad = 0.0;
			for (int p = 0; p < sh.nprim; p++) {
				const double a = sh.exps[p];
				rad += sh.coefs[p] * constants::PI3_2 * std::pow(0.5 * k[c], l) * std::exp(-k[c] * k[c] / (4.0 * a)) / std::pow(a, l + 1.5);
			}
			for (int m = 0; m <= 2 * l; m++)
				F[g][static_cast<size_t>(j0 + m) * nk + c] = il[l % 4] * (rad * Yk[l](c, m));
		}
	}
}

cvec structure_factors::ri_sfc(const dMatrix2& D)
{
	const int ng = model_data.ncen, nc = static_cast<int>(XG.inversion_link.size()), n = XR.nbf;
	vec g(XR.naux);
	if (XR.direct) {
		bite::contract_3c_density(*XR.ao, *XR.aux, bite::FitMetric::Coulomb, 1, D.data(), g.data());
		for (int P = 0; P < XR.naux; P++) g[P] *= 2.0;
	}
	else {
		const int npair = static_cast<int>(XR.B.extent(0));
		vec Dv(npair);
		for (int i = 0, k = 0; i < n; i++)
			for (int j = 0; j < (XR.packed ? i + 1 : n); j++) Dv[XR.packed ? k++ : static_cast<size_t>(i) * n + j] = XR.packed && j != i ? D(i, j) + D(j, i) : D(i, j);
		cblas_dgemv(CblasColMajor, CblasNoTrans, XR.naux, npair, 2.0, XR.B.data(), XR.naux, Dv.data(), 1, 0.0, g.data(), 1);
	}
	//g += R^T T
	const int nrow = static_cast<int>(XR.R.extent(0));
	auto add_Rt = [&](const vec& T) {
		cblas_dgemv(CblasRowMajor, CblasTrans, nrow, XR.naux, 1.0, XR.R.data(), XR.naux, T.data(), 1, 1.0, g.data(), 1);
	};
	//the fixed targets are F's constant part, left out of a response to dD as the anomalous part is
	if (XR.lmax >= 0 && XR.frozen) {
		if (!XR.response) add_Rt(XR.t0);
	}
	else if (XR.lmax >= 0 && XR.mulliken) {
		//2 Sum_{mu on a} (D S)_mumu with Y_00 in bite's convention
		const double y = XR.A[0](0, 0) / std::sqrt(constants::FOUR_PI);
		vec T(nrow, 0.0);
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) T[XR.bf_atom[i]] += 2.0 * y * D(i, j) * XR.S(j, i);
		for (int a = 0; a < ng; a++) T[a] *= XR.s2[a];
		add_Rt(T);
	}
	else if (XR.lmax >= 0) {
		const vec2& rho = grid_rho(D);
		vec T(nrow, 0.0);
		for (int a = 0; a < ng; a++) {
			const int np = static_cast<int>(rho[a].size());
			for (int k = 0; k < XR.n_mom; k++) {
				const double* m = XR.M[a].data() + static_cast<size_t>(k) * np;
				double t = 0;
				for (int p = 0; p < np; p++) t += m[p] * rho[a][p];
				T[static_cast<size_t>(a) * XR.n_mom + k] = XR.s2[static_cast<size_t>(a) * XR.n_mom + k] * t;
			}
		}
		add_Rt(T);
	}
	cholesky_solve(XR.H, XR.naux, g);
	XR.c = std::move(g);
	const vec& c = XR.c;
	cvec sfc(static_cast<size_t>(ng) * nc);
#pragma omp parallel for schedule(dynamic)
	for (int a = 0; a < ng; a++) {
		const int p0 = XR.atom_start[a], np = XR.atom_start[a + 1] - p0;
		if (XR.F[a].empty()) continue;
		for (int e = 0; e < nc; e++) {
			cdouble s = 0;
			for (int j = 0; j < np; j++) s += XR.F[a][static_cast<size_t>(j) * nc + e] * c[p0 + j];
			sfc[static_cast<size_t>(a) * nc + e] = s;
		}
	}
	return sfc;
}

void structure_factors::ri_contract(const cvec& H, dMatrix2& out)
{
	const int ng = model_data.ncen, nc = static_cast<int>(XG.inversion_link.size()), n = XR.nbf;
	//u_P = Re Sum_c H(g, c) F_P(c), the transpose of ri_sfc's last step, then back through H^-1 and B
	vec u(XR.naux);
#pragma omp parallel for schedule(dynamic)
	for (int a = 0; a < ng; a++) {
		const int p0 = XR.atom_start[a], np = XR.atom_start[a + 1] - p0;
		for (int j = 0; j < np; j++) {
			double s = 0;
			for (int e = 0; e < (XR.F[a].empty() ? 0 : nc); e++) s += std::real(H[static_cast<size_t>(a) * nc + e] * XR.F[a][static_cast<size_t>(j) * nc + e]);
			u[p0 + j] = s;
		}
	}
	cholesky_solve(XR.H, XR.naux, u);
	const vec& w = u;
	la::set_zero(out, n, n);
	if (XR.direct)
		bite::contract_3c_coefficients(*XR.ao, *XR.aux, bite::FitMetric::Coulomb, 1, w.data(), out.data());
	else {
		const int npair = static_cast<int>(XR.B.extent(0));
		vec o(npair);
		cblas_dgemv(CblasColMajor, CblasTrans, XR.naux, npair, 1.0, XR.B.data(), XR.naux, w.data(), 1, 0.0, o.data(), 1);
		for (int i = 0, k = 0; i < n; i++)
			for (int j = 0; j < (XR.packed ? i + 1 : n); j++) {
				out(i, j) = o[XR.packed ? k++ : static_cast<size_t>(i) * n + j];
				if (XR.packed) out(j, i) = out(i, j);
			}
	}
	if (XR.lmax < 0 || XR.frozen)
		return;
	const vec z = la::mv(XR.R, w);
	if (XR.mulliken) {
		//T's transpose, y s2_a z_a S over the rows of atom a, made symmetric
		const double y = XR.A[0](0, 0) / std::sqrt(constants::FOUR_PI);
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++)
				out(i, j) += 0.5 * y * (XR.s2[XR.bf_atom[i]] * z[XR.bf_atom[i]] + XR.s2[XR.bf_atom[j]] * z[XR.bf_atom[j]]) * XR.S(i, j);
		return;
	}
	//the restraint targets' share: V_p = w_p Sum_k z_k r^l Y_k, z = S^2 R w, through the grid blocks
	vec2 V(ng);
	for (int a = 0; a < ng; a++) {
		const int np = static_cast<int>(XG.w[a].size());
		V[a].assign(np, 0.0);
		for (int k = 0; k < XR.n_mom; k++) {
			const double zk = XR.s2[static_cast<size_t>(a) * XR.n_mom + k] * z[static_cast<size_t>(a) * XR.n_mom + k];
			if (zk == 0.0) continue;
			const double* m = XR.M[a].data() + static_cast<size_t>(k) * np;
			for (int p = 0; p < np; p++) V[a][p] += zk * m[p];
		}
		for (int p = 0; p < np; p++) V[a][p] *= XG.w[a][p];
	}
	dMatrix2 t(n, n);
	grid_apply_V(V, t);
	la::add_to(out, t);
}

void structure_factors::set_ri_targets(const vec2& moments)
{
	const int ng = model_data.ncen;
	XR.t0.assign(static_cast<size_t>(ng) * XR.n_mom, 0.0);
	for (int a = 0; a < ng; a++)
		for (int l = 0; l <= XR.lmax; l++)
			for (int m = 0; m <= 2 * l; m++) {
				double t = 0;
				for (int k = 0; k <= 2 * l; k++) t += XR.A[l](m, k) * moments[a][l * l + k];
				const size_t row = static_cast<size_t>(a) * XR.n_mom + static_cast<size_t>(l) * l + m;
				XR.t0[row] = XR.s2[row] * t;
			}
	XR.frozen = true;
}
