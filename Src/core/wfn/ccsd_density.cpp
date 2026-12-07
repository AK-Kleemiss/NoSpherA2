#include "pch.h"
#include "ccsd_density.h"
#include "convenience.h"
#include "basis_set.h"
#include "wfn_class.h"
#include "wfn_dusk.h"
#include "nos_math.h"
#include "fchk.h"
#include <dusk/ecp.hpp>
#include <dusk/io.hpp>
#include <dusk/mp2.hpp>
#include <dusk/cc.hpp>
#include <dusk/mpn.hpp>
#include <dusk/local.hpp>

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
		if (value.size() > 1 && value.front() == '"' && value.back() == '"') value = value.substr(1, value.size() - 2);
		keys[table + trim(line.substr(0, eq))] = value;
	}
	return keys;
}

//Natural orbitals of the AO spin densities D in the orbitals of hf, per spin if hf is unrestricted, else of D[0] + D[1];
//descending occupations, which also stand in the orbital energies (Gaussian's convention for natural orbitals)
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
	std::string m = method;
	const bool fitted = m.starts_with("df-") || m.starts_with("ri-");
	if (fitted) m = m.substr(3);
	//MP2 is the relaxed density, CCSD and CCSD(T) the unrelaxed (or relaxed) ones from the Lambda equations, MPn ORCA AutoCI's
	//unrelaxed one, all on an RHF/UHF reference with exact integrals
	const bool mpn = m == "mp3" || m == "mp4(sdq)" || m == "mp4", corr = m == "mp2" || m == "ccsd" || m == "ccsd(t)" || mpn;
	//DUSK's SCF of a double hybrid converges its SCF part only; it has no density with the MP2 term
	const auto double_hybrid = [](const std::string& name) { try { return dusk::is_double_hybrid(name); } catch (const std::exception&) { return false; } };
	err_checkf(!double_hybrid(m), "-occ: method = \"" + method + "\" is a double hybrid; DUSK has no density with its MP2 part", log);
	err_checkf(corr || !(m.starts_with("mp") || m.starts_with("ccsd") || m.starts_with("scs-") || m.starts_with("sos-") || m.starts_with("lccsd")),
		"-occ: method = \"" + method + "\" needs DUSK correlated densities, not available yet; mp2, mp3, mp4(sdq), mp4, ccsd and ccsd(t) have them", log);
	err_checkf(!corr || !fitted, "-occ: method = \"" + method + "\" needs density-fitted correlation in DUSK, not available yet; " + m + " runs on exact integrals", log);
	const int frozen = integer("scf.ccsd_frozen_core", "-1");
	const std::string backend = to_lower(take("scf.ccsd_backend", "exact")), tol = take("scf.ccsd_tol", "");
	take("scf.ccsd_max_memory_gb", "");
	err_checkf(backend == "exact", "-occ: ccsd_backend = \"" + backend + "\" needs density-fitted correlation in DUSK, not available yet", log);
	const bool local = to_lower(take("scf.ccsd_local", "false")) != "false", relaxed = to_lower(take("scf.ccsd_density", "unrelaxed")) == "relaxed";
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
	//the level follows the largest Lebedev rule; radial precision and smallest angular rule are read and ignored
	take("scf.dft_grid_min_angular", "");
	take("scf.dft_grid_radial_precision", "");
	err_checkf(keys.empty(), "-occ: key '" + (keys.empty() ? std::string() : keys.begin()->first) + "' of " + toml.string() + " is not read by the DUSK driver", log);
	err_checkf(output.empty() || output == "fchk" || output == "molden" || output == "json", "-occ: output = \"" + output + "\" is not written; fchk, molden or json are", log);
	try {
		const dusk::Molecule mol = dusk::read_xyz(xyz, charge, mult);
		ivec Z;
		std::vector<d3> pos;
		for (int a = 0; a < static_cast<int>(mol.atoms.size()); a++) {
			Z.push_back(mol.atoms[a].Z);
			pos.push_back(mol.atoms[a].position);
		}
		dusk::Input in = dusk_input(Z, pos, charge, mult, *BasisSetLibrary::get_basis_set(name));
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
		for (int c = 0; c < static_cast<int>(ecp.size()); c++) {
			dusk::ElementEcp& e = in.ecp[Z[ecp[c].atom]];
			e.ncore = ecp[c].potential.ncore;
			e.local = terms(ecp[c].potential.local);
			e.semilocal.clear();
			for (int l = 0; l < static_cast<int>(ecp[c].potential.semilocal.size()); l++) e.semilocal.push_back(terms(ecp[c].potential.semilocal[l]));
		}
		in.options.method = (m == "rhf" || m == "uhf" || corr) ? "hf" : m;
		in.options.reference = (m == "uhf" || mult != 1) ? dusk::Reference::Unrestricted : dusk::Reference::Restricted;
		in.options.grid_level = max_angular <= 110 ? 1 : max_angular <= 194 ? 2 : max_angular <= 302 ? 3 : max_angular <= 434 ? 4 : 5;
		in.options.threads = threads;
		if (memory_mb > 0) in.options.memory_mb = memory_mb;
		in.options.verbosity = 0;
		if (!df.empty() && !corr) {
			in.aux_basis = dusk_basis(*BasisSetLibrary::get_basis_set(df), Z);
			in.options.jk = dusk::JKMethod::RI;
		}
		std::ofstream out(scf_log);
		out << "DUSK SCF of " << toml.string() << ": " << in.options.method << ", " << name << (df.empty() ? "" : ", RI with " + df) << ", grid level " << in.options.grid_level << "\n";
		dusk::SCF scf = dusk::make_scf(in);
		scf.set_iteration_callback([&](const dusk::IterationInfo& i) {
			out << std::setw(4) << i.iteration << std::fixed << std::setprecision(10) << std::setw(20) << i.energy << std::scientific << std::setprecision(3)
				<< std::setw(12) << i.energy_change << std::setw(12) << i.commutator << (i.second_order ? " TRAH" : "") << std::defaultfloat << "\n";
		});
		const dusk::Result r = scf.run();
		out << (r.converged ? "converged" : "NOT converged") << " in " << r.iterations << " iterations, E = " << std::fixed << std::setprecision(10) << r.energy << std::endl;
		err_checkf(r.converged, "-occ: the DUSK SCF of " + toml.string() + " did not converge in " + std::to_string(r.iterations) + " iterations", log);
		const std::filesystem::path owf = toml.stem().string() + ".owf." + output;
		if (!corr) {
			WFN wavy = wfn_from_dusk(r, in);
			if (output == "fchk") {
				err_checkf(r.wfn.nmo == r.wfn.nbf, "-occ: " + owf.string() + " would need all orbitals, the basis is linearly dependent", log);
				write_pure_fchk(owf, in, r.wfn, r.wfn.total_density(), r.energy);
			}
			else if (output == "molden") dusk::write_molden(owf, mol, dusk_bite_basis(in), r.wfn);
			else if (output == "json") dusk::write_json(owf, r);
			return wavy;
		}
		err_checkf(output.empty() || output == "fchk", "-occ: output = \"" + output + "\" of a correlated density is not written; fchk is", log);
		//chemical core (1s for Li-Ne, [Ne] for Na-Ar, [Ar]3d beyond) less the orbitals an ECP replaces, at least one occupied
		//orbital correlated
		int core = frozen;
		if (core < 0) {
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
		else if (m == "mp2") {
			dusk::MP2Options mo;
			mo.frozen_core = core;
			const dusk::MP2Result c = dusk::mp2(scf, r, mo);
			D = c.D_relaxed;
			E = c.e_total;
			log << "\nMP2 density (relaxed, Z-vector), exact integrals\n" << space << std::fixed << std::setprecision(10) << "  E(MP2 correlation) = " << c.e_corr << "\n";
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
