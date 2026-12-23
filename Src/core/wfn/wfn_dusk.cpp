#include "pch.h"
#include "wfn_dusk.h"
#include "basis_set.h"
#include "wfn_class.h"
#include "fchk.h"

dusk::BasisInput dusk_basis(const BasisSet& set, const ivec& Z) {
	dusk::BasisInput b;
	for (int a = 0; a < static_cast<int>(Z.size()); a++) {
		if (b.elements.count(Z[a])) continue;
		std::vector<dusk::BasisShell>& shells = b.elements[Z[a]];
		const std::span<const SimplePrimitive> p = set[Z[a] - 1];
		for (int i = 0; i < static_cast<int>(p.size()); i++) {
			if (i == 0 || p[i].shell != p[i - 1].shell)
				shells.push_back({ p[i].type, {}, {}, 1 });
			shells.back().exponents.push_back(p[i].exp);
			shells.back().coefficients.push_back(p[i].coefficient);
		}
	}
	return b;
}

//dusk/src/core/molecule.cpp, declared as dusk/src/io/occ_input.cpp does
namespace dusk::detail { std::filesystem::path basis_file(const std::string& name_or_file); }

dusk::BasisInput dusk_orbital_basis(const std::string& name, const ivec& Z, std::ostream& log) {
	if (BasisSetLibrary::check_basis_set_exists(name, true)) return dusk_basis(*BasisSetLibrary::get_basis_set(name), Z);
	const std::filesystem::path f = dusk::detail::basis_file(name);
	err_checkf(std::filesystem::is_regular_file(f), "-occ: there is no orbital basis set called \"" + name + "\", neither in NoSpherA2 nor as " + f.string(), log);
	const bite::BasisSet set = bite::load_gaussian94(f);
	dusk::BasisInput b;
	for (int a = 0; a < static_cast<int>(Z.size()); a++) {
		if (b.elements.count(Z[a])) continue;
		err_checkf(set.has_element(Z[a]), "-occ: basis \"" + name + "\" has no functions for " + constants::atnr2letter(Z[a]), log);
		std::vector<dusk::BasisShell>& shells = b.elements[Z[a]];
		const std::span<const bite::ElementShell> s = set.shells(Z[a]);
		for (int i = 0; i < static_cast<int>(s.size()); i++)
			for (int k = 0; k < s[i].ncontr; k++)
				shells.push_back({ s[i].l, s[i].exponents, vec(s[i].coefficients.begin() + k * s[i].exponents.size(), s[i].coefficients.begin() + (k + 1) * s[i].exponents.size()), 1 });
	}
	log << "Basis set " << name << " read from " << f.string() << std::endl;
	return b;
}

dusk::Input dusk_input(const ivec& Z, const std::vector<d3>& pos, const int charge, const int mult, const BasisSet& orbital) {
	dusk::Input in;
	in.atomic_numbers = Z;
	in.positions = pos;
	in.charge = charge;
	in.multiplicity = mult;
	in.basis = dusk_basis(orbital, Z);
	return in;
}

bite::Basis dusk_bite_basis(const dusk::Input& in) {
	return dusk::basis(in, in.basis);
}

//position in Gaussian's order (p: x y z, else m = 0, +1, -1, +2, -2, ...) of component i of a bite shell (m = i - l, p: y z x)
static int gaussian_index(const int l, const int i) {
	if (l == 1) return (i + 1) % 3;
	const int m = i - l;
	return m > 0 ? 2 * m - 1 : -2 * m;
}

WFN wfn_from_dusk(const dusk::Result& r, const dusk::Input& in, const std::array<vec, 2>* occupations) {
	const dusk::Wavefunction& w = r.wfn;
	const bite::Basis basis = dusk_bite_basis(in);
	const int nbf = static_cast<int>(w.nbf), nmo = static_cast<int>(w.nmo), ns = w.unrestricted ? 2 : 1, ncen = static_cast<int>(in.atomic_numbers.size()), nsh = static_cast<int>(basis.nshell());
	WFN wavy(e_origin::XCW_fit);
	wavy.set_charge(in.charge);
	wavy.set_multi(in.multiplicity);
	wavy.set_total_energy(r.energy - (r.components.count("perturbation") ? r.components.at("perturbation") : 0.0));
	wavy.set_is_unrestricted(w.unrestricted);
	for (int a = 0; a < ncen; a++) {
		wavy.push_back_atom(constants::atnr2letter(in.atomic_numbers[a]), in.positions[a][0], in.positions[a][1], in.positions[a][2], in.atomic_numbers[a]);
		if (in.ecp.count(in.atomic_numbers[a])) wavy.set_atom_ECP_electrons(a, in.ecp.at(in.atomic_numbers[a]).ncore);
	}
	//DUSK's ECPs are the def2 ones of its basis files
	if (!in.ecp.empty()) wavy.set_has_ECPs(true, false, 1);
	//dusk::basis lays the shells out atom by atom, a per-atom list replacing the element's
	ivec shell_atom;
	for (int a = 0; a < ncen; a++) {
		const bool own = a < static_cast<int>(in.basis.atoms.size()) && !in.basis.atoms[a].empty();
		shell_atom.insert(shell_atom.end(), own ? in.basis.atoms[a].size() : in.basis.elements.at(in.atomic_numbers[a]).size(), a);
	}
	err_checkf(static_cast<int>(shell_atom.size()) == nsh && static_cast<int>(basis.nbf()) == nbf, "DUSK wavefunction: the orbitals are not on the basis of the input", std::cout);
	vec exps;
	ivec centers, types;
	for (int i = 0, k = 0; i < nsh; i++) {
		const bite::ShellView sh = basis.shell(i);
		k = (i == 0 || shell_atom[i] != shell_atom[i - 1]) ? 0 : k + 1;
		//sh.coefs carry the radial norm of the primitive and of the contraction
		for (int p = 0; p < sh.nprim; p++)
			wavy.push_back_atom_basis_set(shell_atom[i], sh.exps[p], sh.coefs[p], sh.l + 1, k);
		const int first = 1 + sh.l * (sh.l + 1) * (sh.l + 2) / 6;
		for (int c = 0; c < constants::n_cart(sh.l); c++)
			for (int p = 0; p < sh.nprim; p++) {
				exps.push_back(sh.exps[p]);
				centers.push_back(shell_atom[i] + 1);
				types.push_back(first + c);
			}
	}
	wavy.set_exponents(exps);
	wavy.set_center(centers);
	wavy.set_types(types);
	const int nex = static_cast<int>(exps.size());
	dMatrix2 DM(nbf, nbf), MO_sph(ns * nbf, nmo);
	for (int s = 0; s < ns; s++) {
		const int nocc = s == 0 ? w.nalpha : w.nbeta;
		const double o = w.unrestricted ? 1.0 : 2.0;
		for (int n = 0; n < nmo; n++) {
			for (int i = 0; i < nbf; i++) MO_sph(s * nbf + i, n) = w.C[s](i, n);
			const double on = occupations ? (*occupations)[s][n] : n < nocc ? o : 0.0;
			if (on != 0.0)
				for (int i = 0; i < nbf; i++)
					for (int j = 0; j < nbf; j++) DM(i, j) += on * w.C[s](i, n) * w.C[s](j, n);
			//per shell the primitive coefficients of the cartesian components: c_p A g with g the spherical coefficients in
			//Gaussian order and the sph2cart tables' (ORCA's) phases, c_p the coefficient of the bare primitive x^lx y^ly z^lz
			//exp(-a r^2) in the tables' normalisation, 2^(l/2) pi^(-3/4) (2a)^((2l+3)/4) / sqrt(norm2_l) times coef / N_rad(l, a),
			//where (2a)^((2l+3)/4) / N_rad = sqrt(Gamma(l + 3/2) / 2)
			vec coef(nex);
			for (int i = 0, cursor = 0; i < nsh; i++) {
				const bite::ShellView sh = basis.shell(i);
				const int l = sh.l, nsph = constants::n_spher(l), ncart = constants::n_cart(l);
				vec g(nsph);
				for (int m = 0; m < nsph; m++)
					g[gaussian_index(l, m)] = (orca_pure_sign_flips(m - l) ? -1.0 : 1.0) * w.C[s](sh.offset + m, n);
				const double scalar = std::pow(2.0, 0.5 * l) / std::pow(constants::PI3, 0.25) / std::sqrt(constants::sph2cart_norm2[l]) * std::sqrt(std::tgamma(l + 1.5) / 2);
				const double* A = constants::sph2cart(l);
				for (int c = 0; c < ncart; c++) {
					double v = 0;
					for (int m = 0; m < nsph; m++) v += (l == 1 ? (c == m ? 1.0 : 0.0) : A[c * nsph + m]) * g[m];
					for (int p = 0; p < sh.nprim; p++) coef[cursor + c * sh.nprim + p] = scalar * sh.coefs[p] * v;
				}
				cursor += ncart * sh.nprim;
			}
			MO mo(s * nmo + n + 1, on, w.eps[s][n], s);
			mo.set_coefficients(coef);
			wavy.push_back_MO(mo);
		}
	}
	wavy.set_exp_cutoff();
	wavy.set_dm(DM);
	wavy.set_MO_sph(MO_sph);
	return wavy;
}

dusk::Wavefunction dusk_guess_from_fchk(const std::filesystem::path& fchk, const bite::Basis& basis) {
	std::ifstream f(fchk);
	err_checkf(f.is_open(), "Could not open " + fchk.string() + " for the start guess", std::cout);
	const int nbf = static_cast<int>(basis.nbf()), nsh = static_cast<int>(basis.nshell());
	ivec shell_types;
	err_checkf(read_fchk_integer(f, "Number of basis functions") == nbf && read_fchk_integer_block(f, "Shell types", shell_types)
		&& static_cast<int>(shell_types.size()) == nsh, fchk.string() + ": not the basis of this run", std::cout);
	for (int i = 0; i < nsh; i++)
		err_checkf(shell_types[i] == (basis.shell(i).l < 2 ? basis.shell(i).l : -basis.shell(i).l), fchk.string() + ": shell " + std::to_string(i + 1)
			+ " is not the pure shell of l = " + std::to_string(basis.shell(i).l) + " this run has", std::cout);
	dusk::Wavefunction w;
	w.nbf = nbf;
	w.nmo = read_fchk_integer(f, "Number of independent functions");
	w.nalpha = read_fchk_integer(f, "Number of alpha electrons");
	w.nbeta = read_fchk_integer(f, "Number of beta electrons");
	w.unrestricted = go_get_string(f, "Beta MO coefficients") != "";
	for (int s = 0; s < (w.unrestricted ? 2 : 1); s++) {
		vec C, eps;
		err_checkf(read_fchk_double_block(f, s == 0 ? "Alpha MO coefficients" : "Beta MO coefficients", C)
			&& read_fchk_double_block(f, s == 0 ? "Alpha Orbital Energies" : "Beta Orbital Energies", eps)
			&& C.size() == w.nbf * w.nmo && eps.size() == w.nmo, fchk.string() + ": incomplete orbitals", std::cout);
		w.C[s] = dusk::Matrix(w.nbf, w.nmo);
		for (int i = 0; i < nsh; i++) {
			const bite::ShellView sh = basis.shell(i);
			for (int m = 0; m < 2 * sh.l + 1; m++)
				for (int n = 0; n < static_cast<int>(w.nmo); n++) w.C[s](sh.offset + m, n) = C[n * nbf + sh.offset + gaussian_index(sh.l, m)];
		}
		w.eps[s] = eps;
	}
	return w;
}

bool fchk_fits_guess(const std::filesystem::path& fchk, const bite::Basis& basis, const int nalpha, const int nbeta, const ivec& atomic_numbers) {
	std::error_code ec;
	if (!std::filesystem::is_regular_file(fchk, ec)) return false;
	std::ifstream f(fchk);
	if (!f.is_open()) return false;
	//the fchk readers stop the run on a missing heading
	for (const char* h : { "Number of basis functions", "Shell types", "Number of alpha electrons", "Number of beta electrons", "Number of independent functions", "Atomic numbers", "Alpha MO coefficients", "Alpha Orbital Energies" })
		if (go_get_string(f, h).length() <= 49) return false;
	if (nalpha != nbeta && (go_get_string(f, "Beta MO coefficients").length() <= 49 || go_get_string(f, "Beta Orbital Energies").length() <= 49)) return false;
	const int nbf = static_cast<int>(basis.nbf()), nsh = static_cast<int>(basis.nshell());
	ivec shell_types;
	if (read_fchk_integer(f, "Number of basis functions") != nbf || !read_fchk_integer_block(f, "Shell types", shell_types)
		|| static_cast<int>(shell_types.size()) != nsh) return false;
	for (int i = 0; i < nsh; i++)
		if (shell_types[i] != (basis.shell(i).l < 2 ? basis.shell(i).l : -basis.shell(i).l)) return false;
	//same molecule (atomic numbers in order) and complete orbital blocks: dusk_guess_from_fchk stops the run on anything it cannot read
	ivec Z;
	if (read_fchk_integer(f, "Number of alpha electrons") != nalpha || read_fchk_integer(f, "Number of beta electrons") != nbeta
		|| read_fchk_integer(f, "Number of independent functions") != nbf || !read_fchk_integer_block(f, "Atomic numbers", Z) || Z != atomic_numbers) return false;
	vec C, eps;
	for (int s = 0; s < (nalpha != nbeta ? 2 : 1); s++)
		if (!read_fchk_double_block(f, s == 0 ? "Alpha MO coefficients" : "Beta MO coefficients", C) || !read_fchk_double_block(f, s == 0 ? "Alpha Orbital Energies" : "Beta Orbital Energies", eps)
			|| C.size() != size_t(nbf) * nbf || eps.size() != size_t(nbf)) return false;
	return true;
}

//contraction coefficients as the basis input gives them, of normalised primitives
void write_pure_fchk(const std::filesystem::path& file, const dusk::Input& in, const dusk::Wavefunction& w, const dusk::Matrix& D, const double E) {
	std::ofstream f(file);
	err_checkf(f.is_open(), "Cannot write " + file.string(), std::cout);
	const int ncen = static_cast<int>(in.atomic_numbers.size()), nbf = static_cast<int>(w.nbf), nmo = static_cast<int>(w.nmo);
	auto I = [&](const char* h, const int v) { f << std::left << std::setw(43) << h << "I" << std::right << std::setw(17) << v << "\n"; };
	auto Is = [&](const char* h, const ivec& v) {
		f << std::left << std::setw(43) << h << "I   N=" << std::right << std::setw(12) << v.size();
		for (int i = 0; i < static_cast<int>(v.size()); i++) f << (i % 6 ? "" : "\n") << std::setw(12) << v[i];
		f << "\n";
	};
	auto Rs = [&](const char* h, const vec& v) {
		f << std::left << std::setw(43) << h << "R   N=" << std::right << std::setw(12) << v.size() << std::uppercase << std::scientific << std::setprecision(8);
		for (int i = 0; i < static_cast<int>(v.size()); i++) f << (i % 5 ? "" : "\n") << std::setw(16) << v[i];
		f << "\n" << std::nouppercase << std::defaultfloat;
	};
	f << "DUSK wavefunction\nSP        " << (w.unrestricted ? "UHF" : "RHF") << "                                                         Gen\n";
	I("Number of atoms", ncen);
	I("Charge", in.charge);
	I("Multiplicity", in.multiplicity);
	I("Number of electrons", w.nalpha + w.nbeta);
	I("Number of alpha electrons", w.nalpha);
	I("Number of beta electrons", w.nbeta);
	I("Number of basis functions", nbf);
	I("Number of independent functions", nmo);
	ivec Z(in.atomic_numbers.begin(), in.atomic_numbers.end()), types, nprims, owner;
	vec Zs, xyz, exps, coefs, shell_xyz;
	int maxl = 0, maxprim = 0;
	for (int a = 0; a < ncen; a++) {
		Zs.push_back(Z[a]);
		for (int d = 0; d < 3; d++) xyz.push_back(in.positions[a][d]);
		const bool own = a < static_cast<int>(in.basis.atoms.size()) && !in.basis.atoms[a].empty();
		const std::vector<dusk::BasisShell>& shells = own ? in.basis.atoms[a] : in.basis.elements.at(Z[a]);
		for (int i = 0; i < static_cast<int>(shells.size()); i++) {
			const dusk::BasisShell& s = shells[i];
			const int np = static_cast<int>(s.exponents.size());
			types.push_back(s.l < 2 ? s.l : -s.l);
			nprims.push_back(np);
			owner.push_back(a + 1);
			maxl = std::max(maxl, s.l);
			maxprim = std::max(maxprim, np);
			exps.insert(exps.end(), s.exponents.begin(), s.exponents.end());
			coefs.insert(coefs.end(), s.coefficients.begin(), s.coefficients.begin() + np);
			for (int d = 0; d < 3; d++) shell_xyz.push_back(in.positions[a][d]);
		}
	}
	I("Number of contracted shells", static_cast<int>(types.size()));
	I("Number of primitive shells", static_cast<int>(exps.size()));
	I("Pure/Cartesian d shells", 0);
	I("Pure/Cartesian f shells", 0);
	I("Highest angular momentum", maxl);
	I("Largest degree of contraction", maxprim);
	Is("Atomic numbers", Z);
	Rs("Nuclear charges", Zs);
	Rs("Current cartesian coordinates", xyz);
	Is("Shell types", types);
	Is("Number of primitives per shell", nprims);
	Is("Shell to atom map", owner);
	Rs("Primitive exponents", exps);
	Rs("Contraction coefficients", coefs);
	Rs("Coordinates of each shell", shell_xyz);
	f << std::left << std::setw(43) << "Total Energy" << "R" << std::right << std::setw(27) << std::uppercase << std::scientific << std::setprecision(15) << E << std::nouppercase << std::defaultfloat << "\n";
	//g[Gaussian's index] = bite's index of the same function
	ivec g(nbf);
	for (int i = 0, k = 0; i < static_cast<int>(types.size()); k += 2 * std::abs(types[i]) + 1, i++)
		for (int m = 0, l = std::abs(types[i]); m < 2 * l + 1; m++) g[k + gaussian_index(l, m)] = k + m;
	for (int s = 0; s < (w.unrestricted ? 2 : 1); s++) {
		vec C(static_cast<size_t>(nbf) * nmo);
		for (int n = 0; n < nmo; n++)
			for (int k = 0; k < nbf; k++) C[static_cast<size_t>(n) * nbf + k] = w.C[s](g[k], n);
		Rs(s == 0 ? "Alpha Orbital Energies" : "Beta Orbital Energies", w.eps[s]);
		Rs(s == 0 ? "Alpha MO coefficients" : "Beta MO coefficients", C);
	}
	vec tri;
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j <= i; j++) tri.push_back(D(g[i], g[j]));
	Rs("Total SCF Density", tri);
}
