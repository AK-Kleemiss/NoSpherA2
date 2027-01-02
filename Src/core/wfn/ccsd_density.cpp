#include "pch.h"
#include "ccsd_density.h"
#include "convenience.h"
#include "basis_set.h"
#include "wfn_class.h"
#include "wfn_dusk.h"
#include "nos_math.h"
#include "dense_la.h"
#include "fchk.h"
#include "ci_rdm2.h"
#include "td_density.h"
#include "reaction_path.h"
#include "force_constants.h"
#include "crystal_embedding.h"
#include <dusk/ci.hpp>
#include <dusk/tddft.hpp>
#include <dusk/ecp.hpp>
#include <dusk/io.hpp>
#include <dusk/mp2.hpp>
#include <optional>
#include <dusk/cc.hpp>
#include <dusk/mpn.hpp>
#include <dusk/local.hpp>
#include <dusk/df_corr.hpp>
#include <dusk/autoaux.hpp>
#include <dusk/opt.hpp>
#include <dusk/uff.hpp>
#include <dusk/hessian.hpp>
#include <dusk/d3.hpp>
#include <dusk/d4.hpp>
#include <dusk/solvent.hpp>
#include <dusk/symmetry.hpp>

//"key = value" lines, [table] headers, # comments and double-quoted strings: the part of TOML the -occ inputs use
static std::map<std::string, std::string> read_toml(const std::filesystem::path& file, std::ostream& log) {
	std::ifstream f(file);
	err_checkf(f.good(), "-occ: cannot open " + file.string(), log);
	std::map<std::string, std::string> keys;
	std::string line, table;
	while (std::getline(f, line)) {
		bool quoted = false;
		for (int i = 0; i < static_cast<int>(line.size()); i++) {
			if (line[i] == '"') quoted = !quoted;
			else if (line[i] == '#' && !quoted) { line.resize(i); break; }
		}
		line = trim(line);
		if (line.empty()) continue;
		if (line[0] == '[') {
			table = trim(line.substr(1, line.find(']') - 1)) + ".";
			continue;
		}
		const size_t eq = line.find('=');
		err_checkf(eq != std::string::npos, "-occ: " + file.string() + ": no 'key = value' in the line '" + line + "'", log);
		std::string value = trim(line.substr(eq + 1));
		//a one-element array is its element: Olex2 writes output = ["fchk"], the only form occ reads
		if (value.size() > 1 && value.front() == '[' && value.back() == ']') value = trim(value.substr(1, value.size() - 2));
		if (value.size() > 1 && value.front() == '"' && value.back() == '"') value = value.substr(1, value.size() - 2);
		keys[table + trim(line.substr(0, eq))] = value;
	}
	return keys;
}

//Natural orbitals of the AO spin densities D in the orbitals of hf, per spin if hf is unrestricted, else of D[0] + D[1];
//descending occupations, which also stand in the orbital energies (Gaussian's convention for natural orbitals)
//DUSK's analytic DFT Hessian keeps the grid fixed: its error sits in the blocks H_AA, where the tight functions of A move against A's grid points.
//A molecule can be shifted freely, so H_AA = -sum_{B != A} H_AB. Returns the largest |sum_B H_AB| before that
static double translation_sum_rule(dusk::Matrix& H) {
	const int n = static_cast<int>(H.rows);
	double worst = 0.0;
	for (int a = 0; a < n; a += 3) {
		double s[3][3]{};
		for (int x = 0; x < 3; x++)
			for (int y = 0; y < 3; y++)
				for (int b = y; b < n; b += 3) s[x][y] += H(a + x, b);
		for (int x = 0; x < 3; x++)
			for (int y = 0; y < 3; y++) H(a + x, a + y) -= 0.5 * (s[x][y] + s[y][x]), worst = std::max(worst, std::abs(s[x][y]));
	}
	return worst;
}

static dusk::Wavefunction natural_orbitals(const dusk::Wavefunction& hf, const std::array<dusk::Matrix, 2>& D, const dusk::Matrix& S, std::array<vec, 2>& occupations, std::ostream& log) {
	err_checkf(hf.nmo == hf.nbf, "-occ: the basis is linearly dependent (" + std::to_string(hf.nmo) + " of " + std::to_string(hf.nbf) + " orbitals kept), its natural orbitals are not written", log);
	dusk::Wavefunction w = hf;
	const int n = static_cast<int>(w.nbf);
	const dMatrix2 Sm = reshape<dMatrix2>(S.a, Shape2D(n, n));
	for (int s = 0; s < (w.unrestricted ? 2 : 1); s++) {
		dMatrix2 P = reshape<dMatrix2>(D[w.unrestricted ? s : 0].a, Shape2D(n, n));
		if (!w.unrestricted)
			for (size_t i = 0; i < P.size(); i++) P.data()[i] += D[1].a[i];
		//S P S c = occ S c, eigenvectors as columns of the row-major SPS, ascending
		vec SPS = dot<dMatrix2>(Sm, dot<dMatrix2>(P, Sm)).container(), Sc = S.a, occ(n);
		err_checkf(try_make_generalized_Eigenvalues(SPS, Sc, occ), "-occ: the natural orbital eigenproblem could not be solved", log);
		w.C[s] = dusk::Matrix(n, n);
		occupations[s].resize(n);
		for (int k = 0; k < n; k++) {
			occupations[s][k] = occ[n - 1 - k];
			for (int i = 0; i < n; i++) w.C[s](i, k) = SPS[size_t(i) * n + n - 1 - k];
		}
		w.eps[s] = occupations[s];
		w.D[s] = D[s];
	}
	if (!w.unrestricted) w.D[1] = D[1];
	return w;
}

//Valence virtual orbitals (Schmidt, Hull, Windus, J. Phys. Chem. A 119 (2015) 10408): the virtual space turned so that the part of
//MINAO the occupied orbitals leave over comes first, the antibonding partners of the bonds. Canonical virtuals are diffuse and make
//a poor active space. Both parts diagonalise the Fock matrix again. Returns how many there are.
static int valence_virtuals(dusk::Wavefunction& w, const dusk::Input& in, const ivec& Z, const std::vector<d3>& pos, const int charge, std::ostream& log) {
	const std::shared_ptr<BasisSet> set = BasisSetLibrary::get_basis_set("minao");
	for (const int z : Z) err_checkf(set->has_element(z), std::string("-occ: ci_virtuals = \"valence\" needs the MINAO basis, which has no ") + constants::atnr2letter(z), log);
	const bite::Basis basis = dusk_bite_basis(in), minao = dusk_bite_basis(dusk_input(Z, pos, charge, 1, *set));
	const int n = static_cast<int>(w.nbf), no = w.nalpha, nv = static_cast<int>(w.nmo) - no, m = static_cast<int>(minao.nbf()), k = std::min(m - no, nv);
	err_checkf(k > 0, "-occ: ci_virtuals = \"valence\": the minimal basis has no orbital beyond the " + std::to_string(no) + " occupied ones", log);
	const dMatrix2 S12 = reshape<dMatrix2>(bite::overlap(basis, minao), Shape2D(n, m));
	dMatrix2 Cv(n, nv);
	for (int i = 0; i < n; i++)
		for (int a = 0; a < nv; a++) Cv(i, a) = w.C[0](i, no + a);
	vec l;
	err_checkf(la::cholesky(reshape<dMatrix2>(bite::overlap(minao), Shape2D(m, m)), l), "-occ: the MINAO overlap is not positive definite", log);
	const dMatrix2 M = la::mm(Cv, S12, true), A = la::mm(M, la::spd_solve(l, la::mm(S12, Cv, true)));
	vec share;
	dMatrix2 U, turned(n, nv);
	err_checkf(la::sym_eig(A, share, U), "-occ: the valence virtual orbitals could not be found", log);
	for (const bool valence : { true, false }) {
		const int first = valence ? nv - k : 0, size = valence ? k : nv - k, to = valence ? 0 : k;
		if (size == 0) continue;
		const dMatrix2 u = la::block(U, 0, first, nv, size);
		dMatrix2 eu(nv, size), R;
		for (int a = 0; a < nv; a++)
			for (int b = 0; b < size; b++) eu(a, b) = w.eps[0][no + a] * u(a, b);
		vec e;
		err_checkf(la::sym_eig(la::mm(u, eu, true), e, R), "-occ: the valence virtual orbitals could not be ordered", log);
		const dMatrix2 C = la::mm(Cv, la::mm(u, R));
		for (int b = 0; b < size; b++) {
			w.eps[0][no + to + b] = e[b];
			for (int i = 0; i < n; i++) turned(i, to + b) = C(i, b);
		}
	}
	for (int i = 0; i < n; i++)
		for (int a = 0; a < nv; a++) w.C[0](i, no + a) = turned(i, a);
	log << "  " << k << " valence virtual orbitals, " << std::fixed << std::setprecision(3) << share[nv - k] << " to " << share[nv - 1] << " of them in the minimal basis" << std::defaultfloat << "\n";
	return k;
}

static std::string xyz_block(const dusk::Molecule& g, const std::string& title) {
	std::ostringstream s;
	s << g.atoms.size() << "\n" << title << "\n" << std::fixed << std::setprecision(8);
	for (int a = 0; a < static_cast<int>(g.atoms.size()); a++)
		s << std::setw(3) << constants::atnr2letter(g.atoms[a].Z) << std::setw(16) << constants::bohr2ang(g.atoms[a].position[0]) << std::setw(16) << constants::bohr2ang(g.atoms[a].position[1]) << std::setw(16) << constants::bohr2ang(g.atoms[a].position[2]) << "\n";
	return s.str();
}

//task = "opt": what run gives with oo, every step in out and <stem>.opt_traj.xyz, the end in <stem>.opt.xyz
static dusk::OptResult logged_optimisation(dusk::OptOptions oo, const std::function<dusk::OptResult(const dusk::OptOptions&)>& run, const std::string& model, const std::string& criteria, const std::filesystem::path& toml, std::ostream& out, std::ostream& log) {
	std::filesystem::path stem = toml;
	stem.replace_extension("");
	std::ofstream traj(stem.string() + ".opt_traj.xyz");
	oo.on_step = [&](const dusk::OptStep& s) {
		out << "opt step " << std::setw(3) << s.step << ": E = " << std::fixed << std::setprecision(10) << s.energy << std::scientific << std::setprecision(3) << "  dE = " << s.energy_change
			<< "  grms = " << s.grms << "  gmax = " << s.gmax << "  drms = " << s.drms << "  dmax = " << s.dmax << (s.rejected ? "  rejected" : "") << std::defaultfloat << std::endl;
		traj << xyz_block(s.molecule, "step " + std::to_string(s.step) + " E = " + std::to_string(s.energy)) << std::flush;
	};
	const dusk::OptResult o = run(oo);
	const std::filesystem::path opt_xyz = stem.string() + ".opt.xyz";
	std::ofstream(opt_xyz) << xyz_block(o.molecule, "NoSpherA2 -occ task=opt, " + model + ", E = " + std::to_string(o.energy) + (o.converged ? "" : " (not converged)"));
	log << "\nGeometry optimisation (" << criteria << (o.cartesian && oo.coordinates != dusk::OptCoordinates::Cartesian ? ", partly in Cartesian coordinates" : "") << "): " << o.message << " after " << o.evaluations
		<< " energy and gradient evaluations, E = " << std::fixed << std::setprecision(10) << o.energy << std::defaultfloat << "\n  final geometry in " << opt_xyz.filename().string() << ", every step in "
		<< stem.filename().string() << ".opt_traj.xyz" << std::endl;
	err_checkf(o.converged, "-occ: the geometry optimisation of " + toml.string() + " did not converge (" + o.message + "); the last geometry is in " + opt_xyz.string(), log);
	return o;
}

bool uff_from_toml(const std::filesystem::path& toml, const std::filesystem::path& scf_log, std::ostream& log) {
	std::map<std::string, std::string> keys = read_toml(toml, log);
	const auto take = [&](const std::string& key, const std::string& fallback) {
		const std::string v = keys.count(key) ? keys[key] : fallback;
		keys.erase(key);
		return v;
	};
	if (to_lower(take("scf.method", "hf")) != "uff") return false;
	const std::string task = to_lower(take("scf.task", "energy")), conv = to_lower(take("scf.opt_convergence", "")), steps = take("scf.opt_max_steps", "2000"), threads = take("scf.threads", take("threads", "0")), bonds = take("scf.bonds", "");
	std::filesystem::path xyz = take("scf.input", "");
	for (const char* k : { "scf.basis", "scf.df-basis", "scf.charge", "scf.multiplicity", "scf.output" }) take(k, "");
	err_checkf(task == "opt", "-occ: method = \"uff\" is a force field without a wavefunction; it needs task = \"opt\", not \"" + task + "\"", log);
	err_checkf(keys.empty(), "-occ: key '" + (keys.empty() ? std::string() : keys.begin()->first) + "' of " + toml.string() + " is not for method = \"uff\", a force field without a wavefunction", log);
	err_checkf(!xyz.empty(), "-occ: " + toml.string() + " names no input geometry", log);
	err_checkf(conv.empty() || conv == "normal" || conv == "tight" || conv == "loose", "-occ: opt_convergence must be normal, tight or loose", log);
	if (xyz.is_relative() && !std::filesystem::exists(xyz)) xyz = toml.parent_path() / xyz;
	const int max_threads = omp_get_max_threads();
	try {
		dusk::OptOptions oo = dusk::uff_options();
		if (!conv.empty()) oo.convergence = conv == "tight" ? dusk::OptConvergence::tight() : conv == "loose" ? dusk::OptConvergence::loose() : dusk::OptConvergence::normal();
		oo.max_steps = std::atoi(steps.c_str());
		err_checkf(oo.max_steps > 0, "-occ: opt_max_steps must be positive", log);
		if (std::atoi(threads.c_str()) > 0) omp_set_num_threads(std::atoi(threads.c_str()));
		const dusk::Molecule mol = dusk::read_xyz(xyz);
		const std::vector<dusk::Bond> list = bonds.empty() ? dusk::guess_bonds(mol) : dusk::parse_bonds(bonds);
		std::ofstream out(scf_log);
		out << "DUSK UFF optimisation of " << toml.string() << ", " << list.size() << " bonds " << (bonds.empty() ? "from the distances" : "from scf.bonds") << "\n";
		logged_optimisation(oo, [&](const dusk::OptOptions& o) { return dusk::optimize_uff(mol, list, o); }, "UFF", "UFF force field, " + (conv.empty() ? "its default" : conv) + " criteria", toml, out, log);
		log << "  a force field has no wavefunction: nothing else is written" << std::endl;
	}
	catch (const std::exception& e) {
		err_checkf(false, std::string("-occ: ") + e.what(), log);
	}
	omp_set_num_threads(max_threads);
	return true;
}

WFN wavefunction_from_toml(const std::filesystem::path& toml, const double memory_mb, const std::filesystem::path& scf_log, std::ostream& log) {
	std::map<std::string, std::string> keys = read_toml(toml, log);
	const auto take = [&](const std::string& key, const std::string& fallback) {
		const auto it = keys.find(key);
		if (it == keys.end()) return fallback;
		const std::string v = it->second;
		keys.erase(it);
		return v;
	};
	const auto integer = [&](const std::string& key, const std::string& fallback) {
		const std::string v = take(key, fallback);
		try { return std::stoi(v); }
		catch (const std::exception&) { err_checkf(false, "-occ: " + key + " = " + v + " in " + toml.string() + " is not an integer", log); }
		return 0;
	};
	const std::string method = to_lower(take("scf.method", "hf")), name = take("scf.basis", ""), df = take("scf.df-basis", ""), output = to_lower(take("scf.output", ""));
	err_checkf(method != "uff", "-occ: method = \"uff\" is a force field without a wavefunction; " + toml.string() + " cannot be a part of a calculation that needs one", log);
	std::string m = method;
	const bool fitted = m.starts_with("df-") || m.starts_with("ri-");
	if (fitted) m = m.substr(3);
	//MP2 is the relaxed density, CCSD and CCSD(T) the unrelaxed (or relaxed) ones from the Lambda equations, MPn ORCA AutoCI's
	//unrelaxed one, all on an RHF/UHF reference with exact integrals
	//A double hybrid (the names dusk::is_double_hybrid knows: b2plyp, b2gp-plyp, dsd-pbep86, pwpb95, ...) is the SCF of its SCF part
	//plus DUSK's relaxed density of its MP2 term (dusk::double_hybrid: MP2 Lagrangian and Kohn-Sham Z-vector), exact integrals or RI-MP2
	const auto double_hybrid = [](const std::string& name) { try { return dusk::is_double_hybrid(name); } catch (const std::exception&) { return false; } };
	const bool dh = double_hybrid(m);
	//with df-basis (or a ri-/df- name) the MP2 part of a double hybrid is RI-MP2 (DoubleHybridOptions::aux_basis); the SCF part stays exact
	const bool ri_dh = dh && (fitted || !df.empty());
	err_checkf(!ri_dh || !df.empty(), "-occ: method = \"" + method + "\" is a double hybrid with an RI-MP2 part and needs the auxiliary basis of the MP2 integrals as df-basis (e.g. def2-svp-rifit)", log);
	const bool mpn = m == "mp3" || m == "mp4(sdq)" || m == "mp4", corr = m == "mp2" || m == "ccsd" || m == "ccsd(t)" || mpn || dh;
	err_checkf(corr || !(m.starts_with("mp") || m.starts_with("ccsd") || m.starts_with("scs-") || m.starts_with("sos-") || m.starts_with("lccsd")),
		"-occ: method = \"" + method + "\" needs DUSK correlated densities, not available yet; mp2, mp3, mp4(sdq), mp4, ccsd and ccsd(t) have them", log);
	//determinant CI on the RHF orbitals, linear response on the closed-shell SCF of td_functional (cis and tdhf: HF)
	const bool ci = m == "casci" || m == "fci", td = m == "cis" || m == "tda" || m == "tdhf" || m == "tddft";
	//ri-mp2 / df-mp2: DUSK's RI-MP2 (energy and relaxed density from fitted integrals, MP2Options::aux_basis) on the exact-integral SCF
	const bool ri_mp2 = fitted && m == "mp2";
	err_checkf(!ri_mp2 || !df.empty(), "-occ: method = \"" + method + "\" needs the auxiliary basis of the MP2 integrals as df-basis (e.g. def2-svp-rifit)", log);
	const int frozen = integer("scf.ccsd_frozen_core", "-1");
	const std::string backend = to_lower(take("scf.ccsd_backend", "exact")), tol = take("scf.ccsd_tol", "");
	take("scf.ccsd_max_memory_gb", "");
	//DF-CCSD (method df-ccsd/ri-ccsd or ccsd_backend = "df"): DUSK's df_correlation, every correlation integral fitted (df-basis, else
	//DUSK's AutoAux), on the exact-integral RHF/UHF; its unrelaxed density from the Lambda equations
	const bool df_cc = m == "ccsd" && (fitted || backend == "df");
	err_checkf(!(corr || ci) || !fitted || ri_mp2 || ri_dh || df_cc, "-occ: method = \"" + method + "\" needs density-fitted correlation in DUSK, not available yet (only for mp2 and ccsd); " + m + " runs on exact integrals", log);
	err_checkf(backend == "exact" || backend == "df", "-occ: ccsd_backend = \"" + backend + "\" is not known; exact or df", log);
	err_checkf(backend == "exact" || df_cc, "-occ: ccsd_backend = \"df\" is DF-CCSD; method = \"" + method + "\" needs exact integrals (ccsd_backend = \"exact\")", log);
	const bool local = to_lower(take("scf.ccsd_local", "false")) != "false", relaxed = to_lower(take("scf.ccsd_density", "unrelaxed")) == "relaxed";
	err_checkf(!df_cc || (!local && !relaxed), "-occ: DF-CCSD has the unrelaxed canonical density only (ccsd_local = false, ccsd_density = \"unrelaxed\")", log);
	const std::string lno = take("scf.lno_threshold", "");
	err_checkf(!local || m == "ccsd", "-occ: ccsd_local is local CCSD; method = \"" + method + "\" has none", log);
	err_checkf(!relaxed || ((m == "ccsd" || m == "ccsd(t)") && !local), "-occ: ccsd_density = \"relaxed\" is for canonical ccsd and ccsd(t)", log);
	err_checkf(m != "rohf" && m != "roks", "-occ: method = \"" + method + "\" needs ROHF from DUSK, not available yet", log);
	err_checkf(to_lower(take("scf.spherical", "true")) == "true", "-occ: spherical = false needs cartesian basis functions from DUSK, not available yet", log);
	err_checkf(!name.empty(), "-occ: " + toml.string() + " names no basis", log);
	std::filesystem::path xyz = take("scf.input", "");
	err_checkf(!xyz.empty(), "-occ: " + toml.string() + " names no input geometry", log);
	if (xyz.is_relative() && !std::filesystem::exists(xyz)) xyz = toml.parent_path() / xyz;
	const int charge = integer("scf.charge", "0"), mult = integer("scf.multiplicity", "1");
	err_checkf(!local || mult == 1, "-occ: ccsd_local needs a closed-shell RHF reference", log);
	const int threads = std::max(0, integer("scf.threads", take("threads", "0"))), max_angular = integer("scf.dft_grid_max_angular", "302");
	const auto real = [&](const std::string& key, const std::string& v) {
		try { return std::stod(v); }
		catch (const std::exception&) { err_checkf(false, "-occ: " + key + " = " + v + " in " + toml.string() + " is not a number", log); }
		return 0.0;
	};
	const double conv = tol.empty() ? 0.0 : real("ccsd_tol", tol);
	const int ci_orbitals = integer("scf.ci_active_orbitals", "0"), ci_electrons = integer("scf.ci_active_electrons", "-1"), ci_internal = integer("scf.ci_internal", "-1"),
		ci_roots = integer("scf.ci_roots", "1"), ci_root = integer("scf.ci_root", "0"), ci_mult = integer("scf.ci_multiplicity", "1"), ci_memory = integer("scf.ci_max_memory_mb", "0");
	const double ci_tol = real("ci_tol", take("scf.ci_tol", "1e-10"));
	const std::string ci_virtuals = to_lower(take("scf.ci_virtuals", "canonical"));
	const int td_roots = integer("scf.td_roots", "5"), td_root = integer("scf.td_root", "0");
	const bool td_triplet = to_lower(take("scf.td_triplet", "false")) != "false", td_relaxed = to_lower(take("scf.td_relaxed", "false")) != "false";
	const std::string td_solver = to_lower(take("scf.td_solver", "auto")), td_xc = to_lower(take("scf.td_functional", "hf")), td_func = (m == "cis" || m == "tdhf") ? "hf" : td_xc;
	err_checkf(!ci || m == "fci" || (ci_orbitals > 0 && ci_electrons >= 0), "-occ: method = \"casci\" needs ci_active_orbitals and ci_active_electrons in [scf]", log);
	err_checkf(ci_virtuals == "canonical" || ci_virtuals == "valence", "-occ: ci_virtuals must be canonical or valence", log);
	err_checkf(!ci || mult == 1, "-occ: CASCI/FCI needs a closed-shell RHF reference (multiplicity = 1); ci_multiplicity sets the states'", log);
	err_checkf(!ci || (ci_root >= 0 && ci_root < ci_roots), "-occ: ci_root must be below ci_roots", log);
	//multiplicity != 1 runs the response on a UHF/UKS reference (spin-conserving excitations of both spins); a triplet (spin-flip)
	//response is not defined there
	err_checkf(!td || mult == 1 || !td_triplet, "-occ: td_triplet needs a closed-shell reference (multiplicity = 1); an open-shell reference has no spin-flip response", log);
	err_checkf(!td || (td_root >= 0 && td_root < td_roots), "-occ: td_root must be below td_roots", log);
	err_checkf(td_solver == "auto" || td_solver == "dense" || td_solver == "davidson", "-occ: td_solver must be auto, dense or davidson", log);
	err_checkf(!td_relaxed || !td_triplet, "-occ: td_relaxed needs a singlet root (td_triplet = false)", log);
	//task = "opt" first minimises the SCF energy over the nuclear positions (dusk::optimize: RFO steps in redundant internals), "freq" adds the
	//harmonic frequencies and RRHO thermochemistry of the final geometry (dusk/hessian.hpp, as pyscf.hessian.thermo); the density is the one there
	//"path", "saddle", "ts", "explore" and "scan": reaction_path.h
	const std::string task = to_lower(take("scf.task", "energy")), opt_conv = to_lower(take("scf.opt_convergence", "normal")), freq_method = to_lower(take("scf.freq_method", "auto"));
	const bool optimise = task == "opt" || task == "opt+freq", freq = task == "freq" || task == "opt+freq", reaction = is_reaction_task(task), steps_given = keys.count("scf.opt_max_steps");
	const int opt_steps = integer("scf.opt_max_steps", "100");
	const double freq_T = real("freq_temperature", take("scf.freq_temperature", "298.15"));
	err_checkf(task == "energy" || optimise || freq || reaction, "-occ: task must be energy, opt, freq, opt+freq, path, saddle, ts, explore or scan", log);
	err_checkf(task == "energy" || (!corr && !ci && !td), "-occ: task = \"" + task + "\" needs the gradient of an SCF energy; " + m + " has none in DUSK", log);
	err_checkf(opt_conv == "normal" || opt_conv == "tight" || opt_conv == "loose", "-occ: opt_convergence must be normal, tight or loose", log);
	err_checkf(freq_method == "auto" || freq_method == "analytic" || freq_method == "fd", "-occ: freq_method must be auto, analytic or fd", log);
	err_checkf(opt_steps > 0 && freq_T > 0, "-occ: opt_max_steps and freq_temperature must be positive", log);
	err_checkf(!reaction || task == "scan" || (!steps_given && freq_method == "auto"), "-occ: task = \"" + task + "\" does not use opt_max_steps and freq_method: path_max_evaluations ends the search, the Hessian is analytic where DUSK has one", log);
	const dusk::OptConvergence criteria = opt_conv == "tight" ? dusk::OptConvergence::tight() : opt_conv == "loose" ? dusk::OptConvergence::loose() : dusk::OptConvergence::normal();
	reaction_task search;
	if (reaction) {
		search = read_reaction_task(keys, task, toml, log);
		search.path.convergence = search.scan.optimization.convergence = criteria;
		search.path.thermo.temperature = freq_T;
		search.scan.optimization.max_steps = opt_steps;
	}
	const std::string disp = to_lower(take("scf.dispersion", "none")), solvent = take("scf.solvent", ""), solvent_model = to_lower(take("scf.solvent_model", solvent.empty() ? "" : "cpcm")),
		rel = to_lower(take("scf.relativistic", "none")), jk = to_lower(take("scf.jk", "auto"));
	//COSX unless asked otherwise: the energy run of an SCF with a df-basis (its J by RI-J); without one the integrals stay exact
	const bool use_d3 = disp == "d3bj" || disp == "d3zero", cosx = jk == "cosx" || (jk == "auto" && task == "energy" && !df.empty() && !corr && !ci && !td), cosx_grid_given = keys.count("scf.cosx_grid");
	const int cosx_grid = integer("scf.cosx_grid", task == "energy" ? "1" : "2");
	err_checkf(use_d3 || disp == "none" || disp == "d4", "-occ: dispersion must be none, d3bj, d3zero or d4", log);
	err_checkf(disp == "none" || !((corr && !dh) || ci || td), "-occ: dispersion is a correction to an SCF energy (HF, a functional or a double hybrid); method = \"" + method + "\" takes none", log);
	std::string bare = m;
	bare.erase(std::remove_if(bare.begin(), bare.end(), [](const char c) { return c == '-' || c == '_'; }), bare.end());
	//as dusk_cli: revDSD-PBEP86-D4 carries its D4 in the method, and dftd4's dsdpbep86 set may be another parametrisation
	err_checkf(disp == "none" || bare != "revdsdpbep86d4", "-occ: method = \"" + method + "\" includes its D4 dispersion already; dispersion must be none", log);
	err_checkf(disp != "d4" || bare != "dsdpbep86", "-occ: dftd4's dsdpbep86 parameters may belong to another DSD-PBEP86 parametrisation; use method = \"revdsdpbep86d4\" or dispersion = \"d3bj\"", log);
	err_checkf(solvent_model.empty() || !solvent.empty(), "-occ: solvent_model needs a solvent (a name or a dielectric constant)", log);
	err_checkf(solvent.empty() || solvent_model == "cpcm" || solvent_model == "iefpcm" || solvent_model == "cosmo", "-occ: solvent_model must be cpcm, iefpcm or cosmo", log);
	err_checkf(solvent.empty() || !(corr || ci), "-occ: solvent: DUSK's correlated and CI densities do not carry the reaction field; method = \"" + method + "\" runs without it", log);
	err_checkf(rel == "none" || rel == "x2c", "-occ: relativistic must be none or x2c", log);
	err_checkf(rel == "none" || !freq || freq_method != "analytic", "-occ: relativistic = \"x2c\" has no analytic Hessian in DUSK; freq_method = \"fd\" or \"auto\"", log);
	err_checkf(jk == "auto" || jk == "cosx" || jk == "ri" || jk == "exact", "-occ: jk must be auto, cosx, ri or exact", log);
	err_checkf(jk != "ri" || !df.empty(), "-occ: jk = \"ri\" needs a df-basis (e.g. def2-universal-jkfit)", log);
	err_checkf(jk != "ri" || !(corr || ci), "-occ: jk = \"ri\" fits the integrals of an SCF; method = \"" + method + "\" needs exact ones", log);
	err_checkf(!cosx || !(corr || ci || td), "-occ: jk = \"cosx\" is semi-numerical exchange for the SCF of HF and hybrid functionals; method = \"" + method + "\" needs exact exchange", log);
	err_checkf(!cosx_grid_given || cosx, "-occ: cosx_grid needs jk = \"cosx\"", log);
	err_checkf(cosx_grid >= 1 && cosx_grid <= 5, "-occ: cosx_grid must be 1..5", log);
	//grid 1 gives gradient errors of 1e-3 hartree/bohr, which move structures and frequencies (DUSK docs/cosx.md)
	err_checkf(!cosx || task == "energy" || cosx_grid >= 2, "-occ: task = \"" + task + "\" with jk = \"cosx\" needs cosx_grid >= 2", log);
	err_checkf(!cosx || !freq || freq_method != "analytic", "-occ: jk = \"cosx\" has no analytic Hessian; freq_method = \"fd\" or \"auto\"", log);
	err_checkf(solvent.empty() || !freq || freq_method != "analytic", "-occ: the solvent's reaction field has no analytic second derivative in DUSK; freq_method = \"fd\" or \"auto\"", log);
	//`guess = "sad"` switches the start from a previous cycle's .owf.fchk off
	const std::string guess = to_lower(take("scf.guess", "auto"));
	err_checkf(guess == "auto" || guess == "sad", "-occ: guess must be auto or sad", log);
	const std::string nosym = to_lower(take("scf.nosym", "false"));
	err_checkf(nosym == "true" || nosym == "false", "-occ: nosym must be true or false", log);
	embedding_task emb;
	emb.kind = to_lower(take("scf.embedding", "none"));
	const bool embedded = emb.kind != "none";
	if (embedded) {
		const auto file = [&](const std::string& key) {
			std::filesystem::path p = take("scf." + key, "");
			err_checkf(!p.empty(), "-occ: embedding = \"" + emb.kind + "\" needs " + key, log);
			return p.is_relative() && !std::filesystem::exists(p) ? toml.parent_path() / p : p;
		};
		emb.cif = file("embedding_cif");
		emb.source = emb.kind == "self" ? std::filesystem::path(df.empty() ? "def2-universal-jkfit" : df) : file(emb.kind == "charges" ? "embedding_charges" : "embedding_model");
		const auto flag = [&](const std::string& key) {
			const std::string v = to_lower(take("scf." + key, "false"));
			err_checkf(v == "true" || v == "false", "-occ: " + key + " must be true or false", log);
			return v == "true";
		};
		emb.cycle = flag("embedding_cycle"), emb.response = flag("embedding_response");
		emb.density = std::filesystem::path(toml).replace_extension("").string() + ".owf.tshb";
		std::istringstream others(take("scf.embedding_partners", ""));
		for (std::string p; std::getline(others, p, ',');) {
			emb.partners.push_back(trim(p));
			if (emb.partners.back().is_relative() && !std::filesystem::exists(emb.partners.back())) emb.partners.back() = toml.parent_path() / emb.partners.back();
		}
		emb.radius = real("embedding_radius", take("scf.embedding_radius", "5"));
		emb.cutoff = real("embedding_cutoff", take("scf.embedding_cutoff", "20"));
		emb.repulsion = real("embedding_repulsion", take("scf.embedding_repulsion", "3"));
	}
	err_checkf(!embedded || emb.kind == "salted" || emb.kind == "self" || emb.kind == "charges", "-occ: embedding must be none, salted, self or charges", log);
	err_checkf(!embedded || (task == "energy" && !corr && !ci && !td && solvent.empty()), "-occ: embedding is for the energy and density of an SCF without a solvent", log);
	//the level follows the largest Lebedev rule; radial precision and smallest angular rule are read and ignored
	take("scf.dft_grid_min_angular", "");
	take("scf.dft_grid_radial_precision", "");
	err_checkf(keys.empty(), "-occ: key '" + (keys.empty() ? std::string() : keys.begin()->first) + "' of " + toml.string() + " is not read by the DUSK driver for task = \"" + task + "\"", log);
	err_checkf(output.empty() || output == "fchk" || output == "molden" || output == "json", "-occ: output = \"" + output + "\" is not written; fchk, molden or json are", log);
	try {
		dusk::Molecule mol = dusk::read_xyz(xyz, charge, mult);
		ivec Z;
		std::vector<d3> pos;
		for (int a = 0; a < static_cast<int>(mol.atoms.size()); a++) {
			Z.push_back(mol.atoms[a].Z);
			pos.push_back(mol.atoms[a].position);
		}
		dusk::Input in;
		in.atomic_numbers = Z;
		in.positions = pos;
		in.charge = charge;
		in.multiplicity = mult;
		in.basis = dusk_orbital_basis(name, Z, log);
		//the ECP of the basis is the one of DUSK's file of the same name (def2 on Rb-Rn); for a name DUSK has no file for it is
		//unknown, and beyond Kr the library's sets may be valence only
		std::vector<bite::EcpCenter> ecp;
		try { ecp = dusk::load_ecp(mol, name); }
		catch (const std::exception&) {
			err_checkf(std::none_of(Z.begin(), Z.end(), [](const int z) { return z > 36; }), "-occ: DUSK has no file for basis " + name + ", so the ECP of its atoms beyond Kr is not known", log);
		}
		const auto terms = [](const std::vector<bite::EcpTerm>& t) {
			std::vector<dusk::EcpTerm> d(t.size());
			for (int i = 0; i < static_cast<int>(t.size()); i++) d[i] = { t[i].power, t[i].exponent, t[i].coefficient };
			return d;
		};
		if (!ecp.empty()) mol.ncore.assign(Z.size(), 0); //write_molden states the cores in [Pseudo]
		for (int c = 0; c < static_cast<int>(ecp.size()); c++) {
			dusk::ElementEcp& e = in.ecp[Z[ecp[c].atom]];
			e.ncore = mol.ncore[ecp[c].atom] = ecp[c].potential.ncore;
			e.local = terms(ecp[c].potential.local);
			e.semilocal.clear();
			for (int l = 0; l < static_cast<int>(ecp[c].potential.semilocal.size()); l++) e.semilocal.push_back(terms(ecp[c].potential.semilocal[l]));
		}
		in.options.method = (m == "rhf" || m == "uhf" || (corr && !dh) || ci) ? "hf" : td ? td_func : m;
		in.options.reference = (m == "uhf" || mult != 1) ? dusk::Reference::Unrestricted : dusk::Reference::Restricted;
		in.options.grid_level = max_angular <= 110 ? 1 : max_angular <= 194 ? 2 : max_angular <= 302 ? 3 : max_angular <= 434 ? 4 : 5;
		in.options.threads = threads;
		if (memory_mb > 0) in.options.memory_mb = memory_mb;
		if (ci && ci_memory > 0) in.options.memory_mb = ci_memory;
		in.options.verbosity = 0;
		if (!df.empty() && !corr && !ci && jk != "exact") {
			in.aux_basis = dusk_basis(*BasisSetLibrary::get_basis_set(df), Z);
			in.options.jk = dusk::JKMethod::RI;
		}
		std::string extra = disp == "none" ? "" : ", dispersion " + disp;
		if (!solvent.empty()) {
			size_t n = 0;
			try { in.options.solvent.eps = std::stod(solvent, &n); }
			catch (const std::exception&) {}
			if (n != solvent.size()) in.options.solvent.eps = 0, in.options.solvent.name = solvent;
			in.options.solvent.model = solvent_model == "iefpcm" ? dusk::SolventModel::IEFPCM : solvent_model == "cosmo" ? dusk::SolventModel::COSMO : dusk::SolventModel::CPCM;
			extra += ", solvent " + solvent + " (" + (solvent_model == "iefpcm" ? "IEF-PCM" : solvent_model == "cosmo" ? "COSMO" : "C-PCM") + ", eps = " + std::to_string(dusk::solvent_eps(in.options.solvent)) + ")";
		}
		if (rel == "x2c") {
			err_checkf(in.ecp.empty(), "-occ: relativistic = \"x2c\" needs an all-electron basis; " + name + " has an ECP (def2 sets are all-electron up to Kr)", log);
			in.options.relativity = dusk::Relativity::X2C;
			extra += ", x2c";
		}
		//the overlap-fitted COSX exchange has no gradient
		if (cosx) {
			in.options.cosx_overlap_fit = task == "energy";
			in.options.cosx_grid_level = cosx_grid;
			extra += ", cosx grid " + std::to_string(cosx_grid) + (in.options.cosx_overlap_fit ? "" : " without overlap fit") + (in.options.jk == dusk::JKMethod::RI ? ", RI-J with " + df : "");
			in.options.jk = dusk::JKMethod::COSX;
		}
		//early iterations with K in single precision and Vxc on the coarsest grid; the last ones, and so the density, are those of the full settings
		if (task == "energy" && !corr && !ci && !td) {
			in.options.ri_mixed_precision = true;
			in.options.ri_occ_k_from = 1000;
			in.options.xc_coarse_level = 1;
			in.options.xc_grid_final = 1e-5;
		}
		//parameters of the functional (DUSK knows the D3 and D4 sets of HF too); an unknown one stops here, before the SCF
		dusk::D3Parameters d3p;
		dusk::D4Parameters d4p;
		if (use_d3) d3p = dusk::d3_parameters(in.options.method, disp == "d3bj" ? dusk::D3Damping::bj : dusk::D3Damping::zero);
		if (disp == "d4") d4p = dusk::d4_parameters(in.options.method);
		std::ofstream out(scf_log);
		out << "DUSK SCF of " << toml.string() << ": " << in.options.method << ", " << name << (in.options.jk == dusk::JKMethod::RI ? ", RI with " + df : "") << ", grid level " << in.options.grid_level << "\n";
		if (!extra.empty()) out << "DUSK options: " << extra.substr(2) << "\n";
		if (!cosx && BasisSetLibrary::check_basis_set_exists(name, true)) integral_cost_table(in, in.options.jk == dusk::JKMethod::RI ? df : "", *BasisSetLibrary::get_basis_set(name), false, log);
		std::filesystem::path stem = toml;
		stem.replace_extension("");
		//finite differences of gradients need the SCF converged far below the default, the analytic Hessian tight
		const auto fd_convergence = [](dusk::Convergence& c) { c.commutator = 1e-9, c.gradient = 1e-8, c.density_rms = 1e-10, c.density_max = 1e-9; };
		const bool fd_known = freq_method == "fd" || cosx || !solvent.empty() || rel == "x2c";
		if (freq || reaction) {
			in.options.convergence = dusk::Convergence::tight();
			if (fd_known && task != "scan" && (freq || search.path.frequencies)) fd_convergence(in.options.convergence);
		}
		//the dispersion is added to the energy and gradient the optimiser and the Hessian see
		dusk::EnergyGradientFunction add;
		if (use_d3) add = [&](const dusk::Molecule& g) {
			const dusk::D3Result d = dusk::d3_dispersion(g, d3p, true);
			return dusk::EnergyGradient{ d.energy, d.gradient };
		};
		else if (disp == "d4") add = [&](const dusk::Molecule& g) {
			const dusk::D4Result d = dusk::d4_dispersion(g, d4p, charge, true);
			return dusk::EnergyGradient{ d.energy, d.gradient };
		};
		const auto scf_at = [](dusk::Input g) {
			return dusk::SCFFactory([g](const dusk::Molecule& m) mutable {
				for (int a = 0; a < static_cast<int>(m.atoms.size()); a++) g.positions[a] = m.atoms[a].position;
				dusk::SCF s = dusk::make_scf(g);
				g.start.reset();
				return s;
			});
		};
		if (optimise) {
			dusk::OptOptions oo;
			oo.convergence = criteria;
			oo.max_steps = opt_steps;
			const dusk::OptResult o = logged_optimisation(oo, [&](const dusk::OptOptions& q) { return dusk::optimize_scf(dusk::molecule(in), scf_at(in), q, add); }, in.options.method + "/" + name, opt_conv + " criteria", toml, out, log);
			for (int a = 0; a < static_cast<int>(mol.atoms.size()); a++) mol.atoms[a].position = in.positions[a] = o.molecule.atoms[a].position;
			if (o.scf) in.start = o.scf->wfn;
		}
		if (reaction) {
			const dusk::Molecule at = run_reaction_task(search, in, add, name, stem, out, log);
			for (int a = 0; a < static_cast<int>(mol.atoms.size()); a++) mol.atoms[a].position = in.positions[a] = at.atoms[a].position;
		}
		//the point group of a closed shell without transition metals (the others may have a lower state without it, and the check for that costs more
		//than the symmetry saves); its atoms are moved onto it, at most 1e-4 bohr
		std::vector<dusk::SymmetryOperation> group;
		double moved = 0.0;
		if (task == "energy" && !corr && !ci && !td && !embedded && nosym == "false" && in.options.reference == dusk::Reference::Restricted) {
			dusk::Molecule m = dusk::molecule(in);
			try { group = dusk::find_symmetry(m, 1e-5, &moved); }
			catch (const std::invalid_argument&) { group.clear(); }
			bool metal = false;
			for (int a = 0; a < static_cast<int>(m.atoms.size()); a++) metal = metal || (m.atoms[a].Z > 20 && m.atoms[a].Z < 31) || (m.atoms[a].Z > 38 && m.atoms[a].Z < 49) || (m.atoms[a].Z > 56 && m.atoms[a].Z < 81) || m.atoms[a].Z > 88;
			if (group.size() > 3 && moved <= 1e-4 && !metal)  //with 2 the early iterations on the coarse grid, which symmetry has not, are worth more
				for (int a = 0; a < static_cast<int>(m.atoms.size()); a++) in.positions[a] = m.atoms[a].position;
			else group.clear();
		}
		//the energy of a self-consistent crystal is a functional of this density only without grown atoms, so nothing may follow its gradient
		if (emb.kind == "self") in.options.second_order = dusk::SecondOrder::Off;
		dusk::SCF scf = dusk::make_scf(in);
		if (!group.empty()) scf.set_symmetry(group);
		if (in.start) scf.set_guess(*in.start);
		if (embedded) add_crystal_embedding(emb, scf, log);
		scf.set_iteration_callback([&](const dusk::IterationInfo& i) {
			out << std::setw(4) << i.iteration << std::fixed << std::setprecision(10) << std::setw(20) << i.energy << std::scientific << std::setprecision(3)
				<< std::setw(12) << i.energy_change << std::setw(12) << i.commutator << (i.second_order ? " TRAH" : "") << std::defaultfloat << std::endl;
		});
		//HAR: the SCF orbitals a previous cycle wrote for this input (same basis and electrons; the geometry may have moved)
		//start the SCF instead of the SAD guess. Correlated, CI and TD outputs hold natural orbitals: not used.
		//DIIS alone converges from orbitals this close; DUSK's default, TRAH at once, costs a DFT response per step
		dusk::Result r;
		//next to the toml, else in the cwd, where Olex2 keeps it once it has moved Wfn_job to a backup
		std::filesystem::path previous = stem.string() + ".owf.fchk";
		if (!std::filesystem::exists(previous)) previous = toml.stem().string() + ".owf.fchk";
		const int nel = scf.molecule().nelectrons(), nalpha = (nel + mult - 1) / 2, nbeta = nel - nalpha;  //ECP cores taken out
		if (!corr && !ci && !td && !optimise && !reaction && guess != "sad" && fchk_fits_guess(previous, dusk_bite_basis(in), nalpha, nbeta, ivec(in.atomic_numbers.begin(), in.atomic_numbers.end()))) {
			const dusk::Wavefunction w = dusk_guess_from_fchk(previous, dusk_bite_basis(in));
			scf.set_guess(w);
			out << "start guess: the orbitals of " << previous.string() << "\n";
			const dusk::Options safe = scf.options();
			scf.options().second_order = dusk::SecondOrder::Off;
			scf.options().max_iterations = std::min(30, safe.max_iterations);
			r = scf.run();
			scf.options() = safe;
			if (!r.converged) {
				out << "DIIS alone did not converge, again with second-order steps\n";
				scf.set_guess(w);
			}
		}
		//CI and correlation start from the solution DIIS finds: quasi-Newton steps may leave it for a lower one of broken symmetry (stretched N2)
		if (ci || (corr && !dh)) {
			const dusk::Options safe = scf.options();
			scf.options().second_order = dusk::SecondOrder::Off;
			r = scf.run();
			scf.options() = safe;
		}
		if (!r.converged) r = scf.run();
		if (!group.empty()) {
			out << "symmetry: " << r.symmetry_order << " operations, atoms moved by at most " << moved << " bohr (nosym = true switches it off)\n";
			if (r.lowest_hessian_eigenvalue < -1e-4) {
				out << "the symmetric solution is a saddle point: once more without symmetry\n";
				scf.set_symmetry({ group.front() });
				scf.set_guess(r.wfn);
				scf.options().stability_check = true;
				r = scf.run();
			}
		}
		out << (r.converged ? "converged" : "NOT converged") << " in " << r.iterations << " iterations, E = " << std::fixed << std::setprecision(10) << r.energy << std::endl;
		err_checkf(r.converged, "-occ: the DUSK SCF of " + toml.string() + " did not converge in " + std::to_string(r.iterations) + " iterations", log);
		//the reaction-field energy is part of the SCF energy, the dispersion is not
		std::ostringstream es;
		es << std::fixed << std::setprecision(10);
		if (r.components.count("solvent")) es << "\n  E(solvation) = " << r.components.at("solvent");
		if (disp != "none") {
			std::string D = disp;
			for (int i = 0; i < static_cast<int>(D.size()); i++) D[i] = static_cast<char>(std::toupper(D[i]));
			es << "\n  E(dispersion " << D << ") = " << (use_d3 ? dusk::d3_dispersion(scf.molecule(), d3p).energy : dusk::d4_dispersion(scf.molecule(), d4p, charge).energy);
		}
		if (!es.str().empty()) log << es.str() << std::endl;
		const std::filesystem::path owf = stem.string() + ".owf." + output;
		if (freq) {
			//analytic Hessian from this SCF where DUSK has one (RHF/UHF, LDA/GGA/hybrid RKS/UKS), central differences of gradients otherwise
			dusk::HessianResult h;
			bool analytic = !fd_known;
			double grid_error = 0.0;
			if (analytic) {
				//the response kernel from a coarser grid: a fifth of the time, frequencies within 0.1 cm^-1
				dusk::HessianAnalyticOptions ho;
				ho.cphf_grid_level = 1, ho.cphf_tolerance = 1e-6;
				try { h = dusk::hessian_analytic(scf, r, ho), grid_error = translation_sum_rule(h.hessian); }
				catch (const std::invalid_argument& e) {
					err_checkf(freq_method == "auto", std::string("-occ: freq_method = \"analytic\": ") + e.what(), log);
					analytic = false;
				}
			}
			if (!analytic) {
				dusk::Input at = in;
				at.start = r.wfn;
				fd_convergence(at.options.convergence);
				h = dusk::hessian_fd_scf(dusk::molecule(at), scf_at(at), {}, add);
			}
			else if (add) {
				const dusk::HessianResult d = dusk::hessian_fd(h.molecule, add);
				h.energy += d.energy;
				for (int i = 0; i < static_cast<int>(h.hessian.a.size()); i++) h.hessian.a[i] += d.hessian.a[i];
			}
			const dusk::Frequencies f = dusk::frequencies(h.molecule, h.hessian);
			dusk::ThermoOptions th;
			th.temperature = freq_T;
			const dusk::Thermo t = dusk::thermo(h.molecule, f, h.energy, th);
			const int nv = static_cast<int>(f.frequencies.size()), na = static_cast<int>(h.molecule.atoms.size());
			log << "\nHarmonic frequencies (" << (analytic ? "analytic Hessian" : "central differences of " + std::to_string(h.evaluations) + " gradients") << ", " << nv << " modes"
				<< (f.linear ? ", linear" : "") << "), cm^-1 and reduced mass (amu):\n" << std::fixed;
			for (int k = 0; k < nv; k++) log << "  mode " << std::setw(3) << k + 1 << std::setw(12) << std::setprecision(2) << f.frequencies[k] << std::setw(10) << std::setprecision(4) << f.reduced_masses[k] << (f.frequencies[k] < 0 ? "  imaginary" : "") << "\n";
			if (grid_error > 1e-5) log << "  the fixed DFT grid held the atoms by up to " << std::setprecision(5) << grid_error << " hartree/bohr^2: taken out, so that a shift of the molecule costs nothing\n";
			if (f.imaginary > 0) log << "  " << f.imaginary << " imaginary frequenc" << (f.imaginary == 1 ? "y" : "ies") << ": not a minimum; left out of the thermochemistry\n";
			log << std::setprecision(10) << "Thermochemistry (RRHO, ideal gas, " << std::setprecision(2) << t.temperature << " K, " << t.pressure / 1000 << " kPa, symmetry number " << t.symmetry_number << "), hartree:\n" << std::setprecision(10)
				<< "  zero-point energy " << t.zpe << "\n  E0 + ZPE " << t.energy + t.zpe << "\n  U " << t.u << "\n  H " << t.h << "\n  T*S " << t.temperature * t.s << "\n  G " << t.g << std::defaultfloat << "\n";
			vec xyz;
			double max_gradient = 0.0;
			for (int a = 0; a < na; a++)
				for (int x = 0; x < 3; x++) xyz.push_back(h.molecule.atoms[a].position[x]), max_gradient = std::max(max_gradient, std::abs(h.gradient(a, x)));
			dMatrix2 H(3 * na, 3 * na);
			std::copy(h.hessian.a.begin(), h.hessian.a.end(), H.data());
			print_force_constants(Z, xyz, H, max_gradient, log);
			//modes as Molden's [FREQ] / [FR-COORD] / [FR-NORM-COORD], which viewers animate
			const std::filesystem::path fm = stem.string() + ".freq.molden";
			std::ofstream mf(fm);
			mf << "[Molden Format]\n[FREQ]\n" << std::fixed << std::setprecision(4);
			for (int k = 0; k < nv; k++) mf << std::setw(12) << f.frequencies[k] << "\n";
			mf << "[FR-COORD]\n" << std::setprecision(8);
			for (int a = 0; a < na; a++) mf << constants::atnr2letter(h.molecule.atoms[a].Z) << std::setw(16) << h.molecule.atoms[a].position[0] << std::setw(16) << h.molecule.atoms[a].position[1] << std::setw(16) << h.molecule.atoms[a].position[2] << "\n";
			mf << "[FR-NORM-COORD]\n";
			for (int k = 0; k < nv; k++) {
				mf << "vibration " << k + 1 << "\n";
				for (int a = 0; a < na; a++) mf << std::setw(14) << f.modes(3 * a, k) << std::setw(14) << f.modes(3 * a + 1, k) << std::setw(14) << f.modes(3 * a + 2, k) << "\n";
			}
			err_checkf(mf.good(), "-occ: could not write " + fm.string(), log);
			log << "  normal modes in " << fm.filename().string() << std::endl;
		}
		if (!corr && !ci && !td) {
			WFN wavy = wfn_from_dusk(r, in);
			wavy.set_method(in.options.method);
			wavy.set_basis_set_name(name);
			if (emb.cycle) write_cycle_density(emb, scf, r.wfn.total_density(), df.empty() ? "def2-universal-jkfit" : df, log);
			if (output == "fchk") {
				err_checkf(r.wfn.nmo == r.wfn.nbf, "-occ: " + owf.string() + " would need all orbitals, the basis is linearly dependent", log);
				write_pure_fchk(owf, in, r.wfn, r.wfn.total_density(), r.energy);
			}
			else if (output == "molden") dusk::write_molden(owf, mol, dusk_bite_basis(in), r.wfn);
			else if (output == "json") dusk::write_json(owf, r);
			return wavy;
		}
		err_checkf(output.empty() || output == "fchk", "-occ: output = \"" + output + "\" of a correlated density is not written; fchk is", log);
		//the natural orbitals (molden with their occupations) and the root's RDMs or response densities beside the toml
		std::filesystem::path base = toml;
		base.replace_extension("");
		const std::filesystem::path molden = base.string() + ".molden";
		err_checkf(r.wfn.nmo == r.wfn.nbf, "-occ: " + owf.string() + " would need all orbitals, the basis is linearly dependent", log);
		if (ci) {
			const bool full = m == "fci";
			dusk::CIOptions co;
			co.frozen_core = full ? 0 : ci_internal >= 0 ? ci_internal : (r.wfn.nalpha + r.wfn.nbeta - ci_electrons) / 2;
			co.active_orbitals = full ? -1 : ci_orbitals;
			co.active_electrons = full ? -1 : ci_electrons;
			co.nroots = ci_roots;
			co.multiplicity = ci_mult;
			co.conv_residual = ci_tol;
			dusk::Result ref = r;
			if (!full && ci_virtuals == "valence") {
				const int k = valence_virtuals(ref.wfn, in, Z, pos, charge, log);
				if (co.frozen_core + ci_orbitals > r.wfn.nalpha + k)
					log << "  WARNING: the active space is larger than the valence space (" << r.wfn.nalpha - co.frozen_core + k << " orbitals): the rest are not valence orbitals\n";
			}
			const dusk::CIResult c = dusk::ci(scf, ref, co);
			log << "\n" << (full ? "FCI" : "CASCI") << "(" << c.nalpha + c.nbeta << "," << c.active_orbitals << ") above " << c.frozen_core
				<< " internal orbitals, " << c.determinants << " determinants, " << c.iterations << " Davidson iterations\n";
			for (int k = 0; k < static_cast<int>(c.roots.size()); k++)
				log << "  root " << k << ": E = " << std::fixed << std::setprecision(10) << c.roots[k].energy << " Eh, <S^2> = " << std::setprecision(6) << c.roots[k].s_squared
					<< (k == ci_root ? "  (density)" : "") << "\n";
			const dusk::CIRoot sel = dusk::rotate_rdms(c.roots[ci_root], c.roots[ci_root].U);
			log << "  active natural occupations:";
			for (int k = 0; k < c.active_orbitals; k++) log << " " << std::setprecision(6) << sel.occupations[c.frozen_core + k];
			log << std::defaultfloat << "\n";
			dusk::Result nat = r;
			nat.wfn.C[0] = sel.natural_orbitals;
			nat.wfn.eps[0] = sel.occupations;
			nat.wfn.D = sel.D;
			nat.energy = sel.energy;
			nat.components.erase("perturbation");
			const std::array<vec, 2> occupations{ sel.occupations, vec() };
			dusk::write_molden(molden, mol, dusk_bite_basis(in), nat.wfn, &occupations);
			CiRdm2 rdm;
			rdm.first = c.frozen_core;
			rdm.n = c.active_orbitals;
			rdm.g1[0] = sel.dm1[0].a;
			rdm.g1[1] = sel.dm1[1].a;
			rdm.G = sel.dm2_total.a;
			rdm.Gab = sel.dm2[1].a;
			const std::filesystem::path side = base.string() + ".ci_rdm2";
			err_checkf(write_ci_rdm2(side, rdm), "-occ: could not write " + side.string(), log);
			CiDets ds;
			ds.first = c.frozen_core;
			ds.U = c.roots[ci_root].U.a;
			for (size_t a = 0; a < c.alpha_strings.size(); a++)
				for (size_t b = 0; b < c.beta_strings.size(); b++) {
					const double x = c.roots[ci_root].c[a * c.beta_strings.size() + b];
					if (std::abs(x) < 1e-6) continue;
					//dusk creates all alphas before the betas, ORCA orbital by orbital: each alpha passes the betas below it
					std::string s(c.active_orbitals, '0');
					int swaps = 0, below = 0;
					for (int t = 0; t < c.active_orbitals; t++) {
						const bool up = c.alpha_strings[a] >> t & 1, down = c.beta_strings[b] >> t & 1;
						s[t] = up && down ? '2' : up ? 'u' : down ? 'd' : '0';
						if (up) swaps += below;
						below += down;
					}
					ds.dets.emplace_back(s, swaps & 1 ? -x : x);
				}
			const std::filesystem::path det_file = base.string() + ".ci_dets";
			err_checkf(write_ci_dets(det_file, ds), "-occ: could not write " + det_file.string(), log);
			log << "  natural orbitals in " << molden.filename().string() << ", the 2-RDM in " << side.filename().string() << ", the determinants in "
				<< det_file.filename().string() << std::endl;
			out << "E(" << m << ") = " << std::fixed << std::setprecision(10) << sel.energy << std::defaultfloat << std::endl;
			if (output == "fchk") write_pure_fchk(owf, in, nat.wfn, nat.wfn.total_density(), sel.energy);
			return wfn_from_dusk(nat, in, &occupations);
		}
		if (td) {
			dusk::TDOptions to;
			to.nroots = td_roots;
			to.kind = (m == "cis" || m == "tda") ? dusk::TDKind::TDA : dusk::TDKind::RPA;
			to.triplet = td_triplet;
			to.relaxed = td_relaxed;
			to.solver = td_solver == "dense" ? dusk::TDSolver::Dense : td_solver == "davidson" ? dusk::TDSolver::Davidson : dusk::TDSolver::Auto;
			const dusk::TDResult res = dusk::tddft(scf, r, to);
			err_checkf(td_root < static_cast<int>(res.states.size()), "-occ: td_root = " + std::to_string(td_root) + ", but the response has only " + std::to_string(res.states.size()) + " real roots", log);
			const dusk::ExcitedState& st = res.states[td_root];
			const std::array<dusk::Matrix, 2>& dd = td_relaxed ? st.relaxed_difference_density : st.difference_density;
			//a restricted reference holds the alpha density only (D[1] empty)
			std::array<dusk::Matrix, 2> D{ r.wfn.D[0], r.wfn.unrestricted ? r.wfn.D[1] : r.wfn.D[0] };
			for (int s = 0; s < 2; s++)
				for (int i = 0; i < static_cast<int>(D[s].a.size()); i++) D[s].a[i] += dd[s].a[i];
			std::array<vec, 2> occupations;
			dusk::Result nat = r;
			nat.wfn = natural_orbitals(r.wfn, D, scf.overlap(), occupations, log);
			nat.energy = r.energy + st.energy;
			nat.components.erase("perturbation");
			const int no = r.wfn.nalpha;
			log << "\n" << (to.kind == dusk::TDKind::TDA ? "TDA" : "RPA") << " " << (mult != 1 ? "spin-conserving open-shell (UHF/UKS reference)" : td_triplet ? "triplet" : "singlet") << " excitations of " << td_func << " (" << no << " x "
				<< r.wfn.nmo - no << " pairs, " << (res.dense ? "dense" : "davidson");
			if (!res.dense) log << ": " << res.iterations << " iterations, " << res.products << " products";
			if (res.skipped) log << "; " << res.skipped << " imaginary roots skipped";
			log << "):\n";
			for (int k = 0; k < static_cast<int>(res.states.size()); k++)
				log << "  root " << k << ": " << std::fixed << std::setprecision(8) << res.states[k].energy << " Eh = " << std::setprecision(4) << res.states[k].energy * 27.211386245988
					<< " eV, f = " << std::setprecision(6) << res.states[k].oscillator_strength << (k == td_root ? "  (density)" : "") << "\n";
			log << "  " << (td_relaxed ? "relaxed (Z-vector, " + std::to_string(res.products) + " response products in all)" : std::string("unrelaxed")) << " density of root " << td_root
				<< ", natural occupations either side of the ground state's gap: " << std::setprecision(6) << occupations[0][no - 1] << " " << occupations[0][no] << std::defaultfloat << "\n";
			//an unrestricted reference has natural orbitals and occupations per spin
			const std::array<vec, 2> mo_occ{ occupations[0], r.wfn.unrestricted ? occupations[1] : vec() };
			dusk::write_molden(molden, mol, dusk_bite_basis(in), nat.wfn, &mo_occ);
			const int n = static_cast<int>(r.wfn.nbf);
			TdDensity t;
			t.root = td_root;
			t.omega = st.energy;
			t.mu = { st.transition_dipole[0], st.transition_dipole[1], st.transition_dipole[2] };
			t.C = reshape<dMatrix2>(nat.wfn.C[0].a, Shape2D(n, n));
			if (r.wfn.unrestricted) t.Cb = reshape<dMatrix2>(nat.wfn.C[1].a, Shape2D(n, n));
			t.occ = occupations[0];
			if (r.wfn.unrestricted) t.occ.insert(t.occ.end(), occupations[1].begin(), occupations[1].end());
			t.T = t.dD = dMatrix2(n, n);
			t.D0 = reshape<dMatrix2>(r.wfn.total_density().a, Shape2D(n, n));
			//T is the alpha + beta sum: the total transition density of a singlet or an open-shell reference; a closed-shell triplet's parts cancel
			for (int i = 0; i < n * n; i++) {
				t.T.data()[i] = st.transition_density[0].a[i] + st.transition_density[1].a[i];
				t.dD.data()[i] = dd[0].a[i] + dd[1].a[i];
			}
			const std::filesystem::path side = base.string() + ".td_dens";
			err_checkf(write_td_density(side, t), "-occ: could not write " + side.string(), log);
			log << "  natural orbitals in " << molden.filename().string() << ", the transition and difference densities in " << side.filename().string() << std::endl;
			out << "E(" << m << ", root " << td_root << ") = " << std::fixed << std::setprecision(10) << nat.energy << std::defaultfloat << std::endl;
			dusk::Matrix Dt = D[0];
			for (int i = 0; i < static_cast<int>(Dt.a.size()); i++) Dt.a[i] += D[1].a[i];
			if (output == "fchk") write_pure_fchk(owf, in, nat.wfn, Dt, nat.energy);
			return wfn_from_dusk(nat, in, &occupations);
		}
		//chemical core (1s for Li-Ne, [Ne] for Na-Ar, [Ar]3d beyond) less the orbitals an ECP replaces, at least one occupied
		//orbital correlated; double hybrids take DUSK's (pyscf's) chemical core, as dusk_cli does
		int core = frozen;
		if (core < 0 && dh) core = dusk::chemical_core(scf.molecule());
		else if (core < 0) {
			core = 0;
			for (int a = 0; a < static_cast<int>(Z.size()); a++)
				core += std::max(0, (Z[a] >= 21 ? 9 : Z[a] >= 11 ? 5 : Z[a] >= 3 ? 1 : 0) - (in.ecp.count(Z[a]) ? in.ecp.at(Z[a]).ncore / 2 : 0));
		}
		core = std::max(0, std::min(core, std::min(r.wfn.nalpha, r.wfn.nbeta) - 1));
		std::string M = m;
		for (int i = 0; i < static_cast<int>(M.size()); i++) M[i] = static_cast<char>(std::toupper(M[i]));
		std::array<dusk::Matrix, 2> D;
		double E = 0.0;
		const std::string space = "  correlated: " + std::to_string(r.wfn.nalpha - core) + " occupied, " + std::to_string(r.wfn.nmo - r.wfn.nalpha) + " virtual; frozen core: " + std::to_string(core) + " orbitals\n";
		if (mpn) {
			dusk::MPnOptions po;
			po.method = m == "mp3" ? dusk::MPnMethod::MP3 : m == "mp4" ? dusk::MPnMethod::MP4 : dusk::MPnMethod::MP4SDQ;
			po.frozen_core = core;
			const dusk::MPnResult c = dusk::mpn(scf, r, po);
			D = c.D;
			E = c.e_total;
			log << "\n" << M << " density (unrelaxed, ORCA AutoCI), exact integrals\n" << space << std::fixed << std::setprecision(10) << "  E(" << M << " correlation) = " << c.e_corr << "\n";
		}
		else if (local) {
			dusk::LocalCorrelationOptions lo;
			lo.frozen_core = core;
			lo.ccsd = lo.density = true;
			if (!lno.empty()) lo.lno_threshold = real("lno_threshold", lno);
			if (conv > 0) lo.conv_residual = conv;
			const dusk::LocalCorrelationResult c = dusk::local_correlation(scf, r, lo);
			D = c.D_ccsd;
			E = c.e_hf + c.e_ccsd_corrected;
			log << "\nLocal CCSD density (unrelaxed, LNO threshold " << lo.lno_threshold << "), exact integrals\n" << space << std::fixed << std::setprecision(10)
				<< "  E(CCSD correlation, MP2-corrected) = " << c.e_ccsd_corrected << "\n";
		}
		else if (df_cc) {
			const bite::Basis aux = df.empty() ? dusk::auto_aux(scf.molecule(), scf.basis()) : dusk::basis(in, dusk_basis(*BasisSetLibrary::get_basis_set(df), Z));
			dusk::DFCorrelationOptions fo;
			fo.aux_basis = &aux;
			fo.frozen_core = core;
			fo.ccsd = fo.density = true;
			fo.open_shell = r.wfn.unrestricted;
			if (conv > 0) fo.conv_residual = conv;
			const dusk::DFCorrelationResult c = dusk::df_correlation(scf, r, fo);
			D = c.D;
			E = c.e_hf + c.e_ccsd;
			log << "\nCCSD density (unrelaxed, Lambda equations), density-fitted with " << (df.empty() ? std::string("AutoAux") : df) << " (" << c.naux << " functions)\n"
				<< space << std::fixed << std::setprecision(10) << "  E(CCSD correlation) = " << c.e_ccsd << "  (" << c.iterations << " iterations)\n"
				<< "  Lambda equations converged in " << c.iterations_lambda << " iterations\n";
		}
		else if (dh) {
			dusk::DoubleHybridOptions ho;
			ho.frozen_core = core;
			ho.relaxed_density = true;
			std::optional<bite::Basis> ri;
			if (ri_dh) ri.emplace(dusk::basis(in, dusk_basis(*BasisSetLibrary::get_basis_set(df), Z))), ho.aux_basis = &*ri;
			const dusk::DoubleHybridResult c = dusk::double_hybrid(scf, r, ho);
			D = c.D_relaxed;
			E = c.e_total;
			log << "\nDouble-hybrid density (" << m << ", relaxed: MP2 Lagrangian and Kohn-Sham Z-vector), " << (ri_dh ? "RI-MP2 part with " + df : std::string("exact integrals")) << "\n"
				<< "  MP2 part: " << (ri_dh ? "RI, fitting basis " + df : std::string("canonical")) << "\n" << space
				<< std::fixed << std::setprecision(10) << "  E(SCF part) = " << c.e_scf << "\n  E(PT2) = " << c.e_pt2 << " (c_os " << c.c_os << ", c_ss " << c.c_ss << ")\n";
		}
		else if (m == "mp2") {
			dusk::MP2Options mo;
			mo.frozen_core = core;
			//the SCF stays exact (no aux_basis for corr above); only the MP2 integrals are fitted, the Z-vector uses exact J/K
			std::optional<bite::Basis> ri;
			if (ri_mp2) ri.emplace(dusk::basis(in, dusk_basis(*BasisSetLibrary::get_basis_set(df), Z))), mo.aux_basis = &*ri;
			const dusk::MP2Result c = dusk::mp2(scf, r, mo);
			D = c.D_relaxed;
			E = c.e_total;
			log << "\nMP2 density (relaxed, Z-vector), " << (ri_mp2 ? "RI-MP2 with " + df + " (exact-integral SCF and Z-vector)" : std::string("exact integrals")) << "\n"
				<< "  MP2 part: " << (ri_mp2 ? "RI, fitting basis " + df : std::string("canonical")) << "\n" << space << std::fixed << std::setprecision(10) << "  E(MP2 correlation) = " << c.e_corr << "\n";
		}
		else {
			dusk::CCOptions co;
			co.frozen_core = core;
			co.triples = co.triples_density = m == "ccsd(t)";
			co.relaxed_density = relaxed;
			if (conv > 0) co.conv_residual = conv;
			const dusk::CCResult c = dusk::cc(scf, r, co);
			D = relaxed ? c.D_relaxed : c.D;
			E = c.e_total;
			log << "\n" << M << " density (" << (relaxed ? "orbital-relaxed" : "unrelaxed") << ", Lambda equations), exact integrals\n" << space << std::fixed << std::setprecision(10)
				<< "  E(CCSD correlation) = " << c.e_ccsd_corr << "  (" << c.iterations << " iterations)\n";
			if (co.triples) log << "  E((T)) = " << c.e_triples << "\n";
			log << "  Lambda equations converged in " << c.iterations_lambda << " iterations\n";
		}
		std::array<vec, 2> occupations;
		dusk::Result nat = r;
		nat.wfn = natural_orbitals(r.wfn, D, scf.overlap(), occupations, log);
		nat.energy = E;
		nat.components.erase("perturbation");
		const int nn = static_cast<int>(occupations[0].size());
		double sum = 0.0;
		for (int k = 0; k < nn; k++) sum += occupations[0][k];
		log << "  natural occupations:";
		for (int k = 0; k < std::min(8, nn); k++) log << " " << std::setprecision(6) << occupations[0][k];
		log << (nn > 8 ? " ..." : "") << "\n  sum of occupations: " << std::setprecision(8) << sum
			<< ", smallest " << std::scientific << std::setprecision(3) << occupations[0][nn - 1] << std::defaultfloat << std::endl;
		out << "E(" << m << ") = " << std::fixed << std::setprecision(10) << E << std::defaultfloat << std::endl;
		dusk::Matrix Dt = D[0];
		for (int i = 0; i < static_cast<int>(Dt.a.size()); i++) Dt.a[i] += D[1].a[i];
		if (output == "fchk") write_pure_fchk(owf, in, nat.wfn, Dt, E);
		return wfn_from_dusk(nat, in, &occupations);
	}
	catch (const std::exception& e) {
		err_checkf(false, std::string("-occ: ") + e.what(), log);
	}
	return WFN();
}
