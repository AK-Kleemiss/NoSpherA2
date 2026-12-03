#include "pch.h"
#include "constants.h"
#include "gto_integrals.h"
#include <bite/engine.hpp>
#include <bite/grid.hpp>
#include <bite/density_fitting.hpp>

bite::Basis bite_basis(const Int_Params& params, const bool spherical) {
	const ivec atm = params.get_atm(), bas = params.get_bas();
	const vec env = params.get_env();
	const int nbas = static_cast<int>(params.get_nbas());
	std::vector<bite::Shell> shells(nbas);
	for (int i = 0; i < nbas; i++) {
		const int* b = &bas[i * BAS_SLOTS];
		bite::Shell& s = shells[i];
		s.l = b[ANG_OF];
		s.ncontr = b[NCTR_OF];
		s.atom = b[ATOM_OF];
		const double* xyz = env.data() + atm[ATM_SLOTS * b[ATOM_OF] + PTR_COORD];
		s.center = { xyz[0], xyz[1], xyz[2] };
		s.exponents.assign(env.data() + b[PTR_EXP], env.data() + b[PTR_EXP] + b[NPRIM_OF]);
		s.coefficients.assign(env.data() + b[PTR_COEFF], env.data() + b[PTR_COEFF] + b[NPRIM_OF] * b[NCTR_OF]);
		//libcint multiplies cartesian s and p shells by the factor its cart2sph leaves out
		if (!spherical && s.l < 2)
			for (double& c : s.coefficients) c *= s.l == 0 ? 0.282094791773878143 : 0.488602511902919921;
	}
	return bite::Basis(std::move(shells), spherical ? bite::Angular::Spherical : bite::Angular::Cartesian, bite::Normalization::Raw);
}

ivec shell_offsets(const Int_Params& params, const bool spherical) {
	const ivec bas = params.get_bas();
	const int nbas = static_cast<int>(params.get_nbas());
	ivec loc(nbas + 1, 0);
	for (int i = 0; i < nbas; i++) {
		const int l = bas[i * BAS_SLOTS + ANG_OF];
		loc[i + 1] = loc[i] + bas[i * BAS_SLOTS + NCTR_OF] * (spherical ? 2 * l + 1 : (l + 1) * (l + 2) / 2);
	}
	return loc;
}

void compute2C(const Int2C op, const Int_Params& params, vec& ret, const int split) {
	const bool sph = op != Int2C::Overlap_CRT && op != Int2C::Coulomb_CRT;
	const bite::Basis basis = bite_basis(params, sph);
	const ivec loc = shell_offsets(params, sph);
	const int nbas = static_cast<int>(basis.nshell()), i1 = split > 0 ? split : nbas, comp = op == Int2C::Dipole_SPH ? 3 : 1;
	const size_t ni = loc[i1], nj = loc[nbas] - loc[split], nn = ni * nj;
	ret.assign(comp * nn, 0.0);
	//every operator here is symmetric, so the full matrix takes the shell triangle and mirrors it
	const bool sym = split == 0;
#pragma omp parallel
	{
		bite::Engine e(sph ? bite::Angular::Spherical : bite::Angular::Cartesian);
#pragma omp for schedule(dynamic, 4)
		for (int i = 0; i < i1; i++)
			for (int j = sym ? i : split; j < nbas; j++) {
				const bite::ShellView a = basis.shell(i), b = basis.shell(j);
				const std::span<const double> blk = op == Int2C::Dipole_SPH ? e.multipole(a, b, { 0.0, 0.0, 0.0 }, 1)
					: op == Int2C::Coulomb_SPH || op == Int2C::Coulomb_CRT ? e.coulomb(a, b) : e.overlap(a, b);
				for (int x = 0; x < comp; x++)
					for (int p = 0; p < a.nfunc; p++)
						for (int q = 0; q < b.nfunc; q++) {
							const double v = blk[(static_cast<size_t>(x) * a.nfunc + p) * b.nfunc + q];
							const size_t r = loc[i] + p, s = loc[j] - loc[split] + q;
							ret[x * nn + r + ni * s] = v;
							if (sym) ret[x * nn + s + ni * r] = v;
						}
			}
	}
}

//rho_P = sum_ab D_ab (ab|P), or <ab P> for the overlap metric: BITE's J-engine (batched <abP> blocks) over the symmetric
//part of D, the same bits for every thread count
void computeRho(const Int3C op, const Int_Params& orb, const Int_Params& aux, const dMatrix2& dm, vec& rho) {
	const bool sph = op != Int3C::Coulomb_CRT;
	const bite::Basis ob = bite_basis(orb, sph), xb = bite_basis(aux, sph);
	rho.assign(xb.nbf(), 0.0);
	bite::contract_3c_density(ob, xb, op == Int3C::Overlap_SPH ? bite::FitMetric::Overlap : bite::FitMetric::Coulomb, 1, dm.data(), rho.data());
}

//l >= 2: the spherical functions of a unit shell (exponent 1, coefficient 1, Raw) are polynomials of degree l times
//e^(-r^2), so the cartesian monomials at 3 n_cart points fit them exactly in least squares (Gram-Schmidt QR, twice)
dMatrix2 cart2sph(const int l, const bool normalized) {
	const int nc = (l + 1) * (l + 2) / 2, ns = 2 * l + 1;
	dMatrix2 c(nc, ns);
	if (l < 2) {
		const double f = normalized ? 1.0 : (l == 0 ? 0.282094791773878143 : 0.488602511902919921);
		if (l == 0) c(0, 0) = f;
		else c(1, 0) = c(2, 1) = c(0, 2) = f; //spherical p comes as py, pz, px
		return c;
	}
	err_checkf(l <= bite::max_angular_momentum, "cart2sph: l must be <= " + std::to_string(bite::max_angular_momentum), std::cout);
	bite::Shell s;
	s.l = l;
	s.exponents = { 1.0 };
	s.coefficients = { 1.0 };
	const bite::Basis b({ s }, bite::Angular::Spherical, bite::Normalization::Raw);
	const int np = 3 * nc;
	vec pts(3 * static_cast<size_t>(np)), sv(static_cast<size_t>(np) * ns), A(static_cast<size_t>(np) * nc);
	for (int k = 0; k < np; k++) {
		const double r = 0.5 + std::fmod(0.6180339887498949 * (k + 1), 1.0), ct = 2.0 * std::fmod(0.7548776662466927 * (k + 1), 1.0) - 1.0,
			ph = constants::TWO_PI * std::fmod(0.5698402909980532 * (k + 1), 1.0), st = std::sqrt(1.0 - ct * ct);
		const double x = r * st * std::cos(ph), y = r * st * std::sin(ph), z = r * ct;
		pts[3 * k] = x; pts[3 * k + 1] = y; pts[3 * k + 2] = z;
		int col = 0;
		for (int i = l; i >= 0; i--)
			for (int j = l - i; j >= 0; j--) A[static_cast<size_t>(k) * nc + col++] = std::pow(x, i) * std::pow(y, j) * std::pow(z, l - i - j) * std::exp(-r * r);
	}
	bite::ao_values(b, np, pts.data(), 0, sv.data());
	vec R(static_cast<size_t>(nc) * nc, 0.0);
	for (int j = 0; j < nc; j++)
		for (int pass = 0; pass < 2; pass++) {
			for (int i = 0; i < j; i++) {
				double d = 0.0;
				for (int k = 0; k < np; k++) d += A[static_cast<size_t>(k) * nc + i] * A[static_cast<size_t>(k) * nc + j];
				R[i * nc + j] += d;
				for (int k = 0; k < np; k++) A[static_cast<size_t>(k) * nc + j] -= d * A[static_cast<size_t>(k) * nc + i];
			}
			if (pass == 1) {
				double n = 0.0;
				for (int k = 0; k < np; k++) n += A[static_cast<size_t>(k) * nc + j] * A[static_cast<size_t>(k) * nc + j];
				n = std::sqrt(n);
				R[j * nc + j] = n;
				for (int k = 0; k < np; k++) A[static_cast<size_t>(k) * nc + j] /= n;
			}
		}
	for (int m = 0; m < ns; m++) {
		vec y(nc);
		for (int i = 0; i < nc; i++) {
			double d = 0.0;
			for (int k = 0; k < np; k++) d += A[static_cast<size_t>(k) * nc + i] * sv[static_cast<size_t>(k) * ns + m];
			y[i] = d;
		}
		for (int i = nc - 1; i >= 0; i--) {
			double d = y[i];
			for (int j = i + 1; j < nc; j++) d -= R[i * nc + j] * c(j, m);
			c(i, m) = d / R[i * nc + i];
		}
	}
	return c;
}

dMatrix2 get_cart2sph_matrix(const WFN& cart_wfn, const bool normalized) {
	int max_l = 0, n_cart = 0, n_sph = 0;
	for (const atom& a : cart_wfn.get_atoms()) {
		int prim = 0;
		for (int shell = 0; shell < a.get_shellcount_size(); shell++) {
			const int type = a.get_basis_set_type(prim) - 1;
			n_cart += ((type + 1) * (type + 2)) / 2;
			n_sph += 2 * type + 1;
			max_l = std::max(max_l, type);
			prim += a.get_shellcount(shell);
		}
	}
	std::vector<dMatrix2> conversion_matrices(max_l + 1);
	for (int l = 0; l <= max_l; l++) conversion_matrices[l] = cart2sph(l, normalized);
	std::cout << "Number of cartesian functions: " << n_cart << ", number of spherical functions: " << n_sph << std::endl;
	dMatrix2 c_dm(n_cart, n_sph);
	int cart_idx = 0, sph_idx = 0;
	for (const atom& a : cart_wfn.get_atoms()) {
		int prim = 0;
		for (int shell = 0; shell < a.get_shellcount_size(); shell++) {
			const int type = a.get_basis_set_type(prim) - 1;
			const dMatrix2& c_sph = conversion_matrices[type];
			const int n_cart_shell = ((type + 1) * (type + 2)) / 2, n_sph_shell = 2 * type + 1;
			for (int i = 0; i < n_cart_shell; i++)
				for (int j = 0; j < n_sph_shell; j++) c_dm(cart_idx + i, sph_idx + j) = c_sph(i, j);
			cart_idx += n_cart_shell;
			sph_idx += n_sph_shell;
			prim += a.get_shellcount(shell);
		}
	}
	return c_dm;
}
