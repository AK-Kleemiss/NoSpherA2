#include "pch.h"
#include "reaction_path.h"
#include "convenience.h"
#include "constants.h"
#include <bite/bite.hpp>
#include <dusk/external.hpp>
#include <dusk/io.hpp>
#include <optional>

bool is_reaction_task(const std::string& task) { return task == "path" || task == "saddle" || task == "ts" || task == "explore" || task == "scan"; }

//"1,7": 2 to 4 atoms from 1; empty for anything else
static ivec atom_list(std::string text)
{
	std::replace(text.begin(), text.end(), ',', ' ');
	std::istringstream s(text);
	ivec atoms;
	for (int a; s >> a;) atoms.push_back(a - 1);
	if (!s.eof() || atoms.size() < 2 || atoms.size() > 4 || *std::min_element(atoms.begin(), atoms.end()) < 0) atoms.clear();
	return atoms;
}

reaction_task read_reaction_task(std::map<std::string, std::string>& keys, const std::string& task, const std::filesystem::path& toml, std::ostream& log)
{
	const auto text = [&](const std::string& key) {
		const auto it = keys.find("scf." + key);
		if (it == keys.end()) return std::string();
		const std::string v = it->second;
		keys.erase(it);
		return v;
	};
	const auto real = [&](const std::string& key, const double fallback) {
		const std::string v = text(key);
		if (v.empty()) return fallback;
		size_t n = 0;
		double x = 0.0;
		try { x = std::stod(v, &n); }
		catch (const std::exception&) {}
		err_checkf(n == v.size() && std::isfinite(x), "-occ: " + key + " must be a number, not \"" + v + "\"", log);
		return x;
	};
	const auto integer = [&](const std::string& key, const int fallback) {
		const double x = real(key, fallback);
		err_checkf(x == std::floor(x) && std::abs(x) < 2e9, "-occ: " + key + " must be a whole number", log);
		return static_cast<int>(x);
	};
	const auto yes = [&](const std::string& key, const bool fallback) {
		const std::string v = to_lower(text(key));
		err_checkf(v.empty() || v == "true" || v == "false", "-occ: " + key + " must be true or false", log);
		return v.empty() ? fallback : v == "true";
	};
	reaction_task t;
	t.task = task;
	if (task == "scan") {
		dusk::RelaxedScanOptions& so = t.scan;
		so.atoms = atom_list(text("scan_atoms"));
		err_checkf(!so.atoms.empty(), "-occ: scan_atoms must be 2, 3 or 4 atom numbers from 1 (a bond, an angle or a dihedral), as \"1,2,3,4\"", log);
		err_checkf(keys.count("scf.scan_from") && keys.count("scf.scan_to"), "-occ: task = \"scan\" needs scan_from and scan_to (angstrom or degrees)", log);
		const double unit = so.atoms.size() == 2 ? constants::ang2bohr(1.0) : constants::PI / 180.0;
		so.from = real("scan_from", 0.0) * unit;
		so.to = real("scan_to", 0.0) * unit;
		so.points = integer("scan_points", so.points);
		so.back = yes("scan_back", so.back);
		so.relax = yes("scan_relax", so.relax);
		err_checkf(so.relax || !so.back, "-occ: scan_relax must be true for scan_back = true: without relaxation the way back is the same", log);
		return t;
	}
	dusk::PathOptions& po = t.path;
	dusk::SaddleStart& ways = t.explore.ways;
	const bool uphill = task == "ts" || task == "explore";
	if (task == "path" || task == "explore") {
		const std::string end = text("xyz_end");
		err_checkf(!end.empty() || task == "explore", "-occ: xyz_end must be given for task = \"path\": the structure at the other end, the atoms in the order of input", log);
		if (!end.empty()) t.end = toml.parent_path() / end;
		err_checkf(end.empty() || std::filesystem::exists(t.end), "-occ: xyz_end must be an xyz file; there is no " + t.end.string(), log);
		po.images = integer("path_images", po.images);
		po.path_error = real("path_error", po.path_error);
		po.optimize_ends = yes("path_optimize_ends", po.optimize_ends);
		po.detour = real("path_detour", po.detour);
		po.seed = static_cast<unsigned>(integer("path_seed", static_cast<int>(po.seed)));
	}
	if (task == "path") {
		const std::string start = text("path_start");
		if (!start.empty()) t.start = toml.parent_path() / start;
		po.relax_images = yes("path_relax", po.relax_images);
	}
	else {
		std::istringstream groups(text("saddle_along"));
		for (std::string g; std::getline(groups, g, '/');) {
			ways.along.push_back(atom_list(g));
			err_checkf(!ways.along.back().empty(), "-occ: saddle_along must be atom numbers from 1, 2 to 4 for each coordinate, as \"1,7\" or \"1,7/3,7\"", log);
		}
	}
	if (task == "saddle") {
		const std::string from = to_lower(text("saddle_from"));
		err_checkf(from.empty() || from == "guess" || from == "minimum", "-occ: saddle_from must be guess or minimum", log);
		ways.minimum = from == "minimum";
	}
	if (uphill) {
		const double barrier = real("ts_max_barrier", 60.0);
		ways.minimum = true;
		ways.directions = integer("ts_directions", 16);
		ways.trivial = yes("ts_trivial", false);
		err_checkf(barrier > 0 && ways.directions > 0, "-occ: ts_max_barrier must be positive (kcal/mol above the start), and so must ts_directions", log);
		po.max_barrier = barrier / constants::kcal_mol_per_hartree;
	}
	if (task == "explore") t.explore.depth = integer("explore_depth", t.explore.depth);
	po.workers = integer("path_workers", po.workers);
	po.explore = integer("path_explore", uphill ? 2 : po.explore);
	po.max_evaluations = integer("path_max_evaluations", task == "explore" ? 20000 : uphill ? 4000 : po.max_evaluations);
	po.max_minima = integer("path_max_minima", task == "explore" ? 200 : uphill ? 40 : po.max_minima);
	po.frequencies = yes("path_frequencies", true);
	t.rough = yes("path_rough", true);
	const bool external = keys.count("scf.path_external") > 0;
	t.external = text("path_external");
	err_checkf(!external || !trim(t.external).empty(), "-occ: path_external must be the command line of a program that gives energies and forces (dusk/external.hpp)", log);
	return t;
}

//The frames of an xyz file, each with the atoms of mol
static std::vector<dusk::Molecule> read_frames(const std::filesystem::path& file, const dusk::Molecule& mol, std::ostream& log)
{
	std::ifstream f(file);
	std::vector<dusk::Molecule> frames;
	std::string line;
	bool good = f.good();
	while (good && std::getline(f, line)) {
		if (trim(line).empty()) continue;
		good = std::atoi(line.c_str()) == static_cast<int>(mol.atoms.size());
		std::getline(f, line);
		frames.push_back(mol);
		for (int a = 0; good && a < static_cast<int>(mol.atoms.size()); a++) {
			std::string element;
			d3& p = frames.back().atoms[a].position;
			good = std::getline(f, line) && (std::istringstream(line) >> element >> p[0] >> p[1] >> p[2]) && to_lower(element) == to_lower(constants::atnr2letter(mol.atoms[a].Z));
			for (int x = 0; x < 3; x++) p[x] = constants::ang2bohr(p[x]);
		}
	}
	err_checkf(good && frames.size() > 2, "-occ: path_start must be an xyz file of at least 3 structures with the atoms of input in the same order; " + file.string() + " is not", log);
	return frames;
}

//"C1-H3, C1-H4"
static std::string bond_list(const std::vector<std::pair<int, int>>& bonds, const dusk::Molecule& mol)
{
	std::string s;
	for (int i = 0; i < static_cast<int>(bonds.size()); i++)
		s += (i ? ", " : "") + std::string(constants::atnr2letter(mol.atoms[bonds[i].first].Z)) + std::to_string(bonds[i].first + 1) + "-" + constants::atnr2letter(mol.atoms[bonds[i].second].Z) + std::to_string(bonds[i].second + 1);
	return s;
}

static dusk::Molecule run_scan(dusk::RelaxedScanOptions so, const dusk::Molecule& mol, const dusk::SCFFactory& make, const dusk::EnergyGradientFunction& add, const std::filesystem::path& stem, std::ostream& progress, std::ostream& log)
{
	int point = 0;
	std::vector<dusk::EnergyGradient> seen;
	so.optimization.on_step = [&](const dusk::OptStep& s) {
		if (s.step == 0) point++;
		seen.push_back({ s.energy, s.gradient });
		progress << "scan: point " << point << " of " << (so.back ? 2 * so.points - 1 : so.points) << ", step " << s.step << ", E = " << std::fixed << std::setprecision(8) << s.energy << std::defaultfloat << std::endl;
	};
	dusk::RelaxedScan r;
	std::string failure;
	try { r = dusk::relaxed_scan_scf(mol, make, so, add); }
	catch (const std::exception& e) {
		//the same scan over the energies and gradients it had, without the points that need more; shortcut: of scan_back only the way out
		if (point == 0) throw;
		failure = e.what();
		dusk::RelaxedScanOptions again = so;
		again.points = std::max(2, std::min(point, so.points));
		again.to = so.from + (so.to - so.from) * (again.points - 1) / (so.points - 1);
		again.back = false;
		again.optimization.on_step = {};
		int n = 0;
		r = dusk::relaxed_scan(mol, [&](const dusk::Molecule& m) {
			return n < static_cast<int>(seen.size()) ? seen[n++] : dusk::EnergyGradient{ seen.back().energy, dusk::Matrix(m.atoms.size(), 3) };
		}, again);
		for (; !r.points.empty() && r.evaluations > static_cast<int>(seen.size()); r.points.pop_back()) r.evaluations -= r.points.back().evaluations;
		if (r.points.empty()) throw;
	}
	dusk::write_scan_files(stem.string(), r, so.atoms);
	const bool bond = so.atoms.size() == 2;
	double low = r.points[0].energy;
	for (int i = 1; i < static_cast<int>(r.points.size()); i++) low = std::min(low, r.points[i].energy);
	log << "\nRelaxed scan of the " << (bond ? "bond" : so.atoms.size() == 3 ? "angle" : "dihedral");
	for (int i = 0; i < static_cast<int>(so.atoms.size()); i++) log << (i ? "-" : " ") << constants::atnr2letter(mol.atoms[so.atoms[i]].Z) << so.atoms[i] + 1;
	log << ", " << r.evaluations << " energies and gradients:\n" << std::setw(12) << (bond ? "angstrom" : "degree") << std::setw(18) << "E/hartree" << std::setw(12) << "kcal/mol" << "\n" << std::fixed;
	for (int i = 0; i < static_cast<int>(r.points.size()); i++) {
		const dusk::RelaxedPoint& p = r.points[i];
		log << std::setprecision(4) << std::setw(12) << (bond ? constants::bohr2ang(p.value) : p.value * 180.0 / constants::PI) << std::setprecision(8) << std::setw(18) << p.energy
			<< std::setprecision(2) << std::setw(12) << constants::kcal_mol_per_hartree * (p.energy - low) << (p.converged ? "" : "  not converged") << "\n";
	}
	log << std::defaultfloat << "  every structure in " << stem.filename().string() << ".scan.json and .scan.xyz" << (failure.empty() ? "; the wavefunction is the one of the last point" : "") << std::endl;
	err_checkf(failure.empty(), "-occ: task = \"scan\" ended early: " + failure + "; what was computed before, " + std::to_string(r.points.size()) + " of " + std::to_string(so.points) + " points, is in " + stem.string() + ".scan.json", log);
	return r.points.back().molecule;
}

dusk::Molecule run_reaction_task(const reaction_task& t, const dusk::Input& in, const dusk::EnergyGradientFunction& add, const std::string& basis, const std::filesystem::path& stem, std::ostream& progress, std::ostream& log)
{
	const dusk::Molecule mol = dusk::molecule(in);
	dusk::PathOptions po = t.path;
	dusk::Input one = in;
	//called by path_workers threads at a time: each needs an input of its own
	const dusk::SCFFactory make = [&one](const dusk::Molecule& m) {
		dusk::Input g = one;
		for (int a = 0; a < static_cast<int>(m.atoms.size()); a++) g.positions[a] = m.atoms[a].position;
		return dusk::make_scf(g);
	};
	if (t.task == "scan") return run_scan(t.scan, mol, make, add, stem, progress, log);
	std::optional<dusk::Molecule> end;
	if (!t.end.empty()) {
		end = dusk::read_xyz(t.end, in.charge, in.multiplicity);
		bool same = end->atoms.size() == mol.atoms.size();
		for (int a = 0; same && a < static_cast<int>(mol.atoms.size()); a++) same = end->atoms[a].Z == mol.atoms[a].Z;
		err_checkf(same, "-occ: xyz_end must be a structure with the atoms of input in the same order; " + t.end.string() + " is not", log);
	}
	if (!t.start.empty()) po.start = read_frames(t.start, mol, log);
	if (!t.external.empty()) {
		log << "\n  the search runs on the forces of: " << t.external << "\n  its result is computed with " << in.options.method << "/" << basis << std::endl;
		po.search = dusk::external_forces(t.external);
	}
	else if (t.rough && in.options.method != "hf" && in.options.grid_level > 1)
		po.rough = [&make](const dusk::Molecule& m) {
			dusk::SCF s = make(m);
			s.options() = dusk::rough_options(s.options());
			return s;
		};
	po.log = [&](const std::string& line) { progress << line << std::flush; };
	//the threads and the memory are shared among the workers; the search's own work takes all threads
	const int threads = omp_get_max_threads();
	if (in.options.threads > 0) omp_set_num_threads(in.options.threads);
	if (po.workers > 1) one.options.threads = 0, one.options.memory_mb /= po.workers;
	const double begin = omp_get_wtime();
	dusk::PathResult r = t.task == "path" ? dusk::find_path_scf(mol, *end, make, po, add)
		: t.task == "explore" ? dusk::explore_scf(mol, end, make, t.explore, po, add)
		: dusk::find_saddles_scf(mol, make, t.explore.ways, po, add);
	const double seconds = omp_get_wtime() - begin;
	omp_set_num_threads(threads);
	//DUSK decides on connected before its refinement, which may leave nothing of the selection
	if (t.task == "ts" && r.connected && r.selection.empty()) {
		const std::string found = "transition state found";
		r.connected = false;
		r.message = "every transition state found is trivial or above ts_max_barrier after the refinement" + (r.message.starts_with(found) ? r.message.substr(found.size()) : "; " + r.message);
	}
	err_checkf(!r.minima.empty() || !r.saddles.empty(), "-occ: task = \"" + t.task + "\": " + r.message, log);
	dusk::write_path_files(stem.string(), r, { t.task, in.options.method, basis, seconds });
	constexpr double kcal = constants::kcal_mol_per_hartree;
	ivec shown = r.selection;
	if (t.task == "path" || (t.task == "saddle" && shown.empty())) {
		shown.resize(r.saddles.size());
		for (int k = 0; k < static_cast<int>(shown.size()); k++) shown[k] = k;
	}
	log << "\nSearch for " << (t.task == "path" ? "a reaction path" : "transition states") << ": " << r.message << " (" << r.evaluations << " energies and gradients, " << std::fixed << std::setprecision(1) << seconds << " s)\n";
	if (!shown.empty()) log << "Transition states and minima numbered as in the files; kcal/mol from minimum 'from', G at " << std::setprecision(2) << po.thermo.temperature << " K\n"
		<< "   ts from   to   barrier  reaction  G barrier  G reaction  imaginary/cm^-1  what happens\n";
	const auto minimum = [&](const int k) { return k < 0 ? nullptr : &r.minima[k]; };
	const auto column = [&](const int width, const bool known, const double value) {
		if (known) log << std::setw(width) << std::setprecision(1) << kcal * value;
		else log << std::setw(width) << "-";
	};
	for (int i = 0; i < static_cast<int>(shown.size()); i++) {
		const dusk::PathSaddle& s = r.saddles[shown[i]];
		const dusk::PathMinimum *a = minimum(s.from), *b = minimum(s.to);
		log << std::setw(5) << shown[i] << std::setw(5) << s.from << std::setw(5) << s.to;
		column(10, a, a ? s.energy - a->energy : 0.0);
		column(10, a && b, a && b ? b->energy - a->energy : 0.0);
		const bool ga = a && a->vibrations, gb = b && b->vibrations;
		column(11, ga && s.vibrations, ga && s.vibrations ? s.vibrations->thermo.g - a->vibrations->thermo.g : 0.0);
		column(12, ga && gb, ga && gb ? b->vibrations->thermo.g - a->vibrations->thermo.g : 0.0);
		std::ostringstream modes;
		if (s.vibrations)
			for (int k = 0; k < static_cast<int>(s.vibrations->frequencies.frequencies.size()); k++)
				if (s.vibrations->frequencies.frequencies[k] < 0) modes << (modes.str().empty() ? "" : ", ") << std::lround(s.vibrations->frequencies.frequencies[k]);
		log << std::setw(17) << (!s.vibrations ? "-" : modes.str().empty() ? "none" : modes.str()) << "  ";
		if (s.formed.empty() && s.broken.empty()) log << "no bond changes";
		if (!s.formed.empty()) log << "forms " << bond_list(s.formed, mol);
		if (!s.broken.empty()) log << (s.formed.empty() ? "" : "; ") << "breaks " << bond_list(s.broken, mol);
		if (s.vibrations && s.vibrations->frequencies.imaginary != 1) log << " (not one imaginary frequency: no transition state)";
		log << "\n";
	}
	for (int k = 0; k < static_cast<int>(r.routes.size()); k++) {
		log << "Route " << k + 1 << ", barrier " << std::setprecision(1) << kcal * r.routes[k].barrier << ": minimum 0";
		for (const dusk::PathStep& s : r.routes[k].steps) log << (s.saddle < 0 ? " -> " : " -(ts " + std::to_string(s.saddle) + ")-> ") << s.to;
		log << "\n";
	}
	if (r.trivial > 0) log << r.trivial << " trivial transition states left out (equivalent atoms change places, below 10 kcal/mol); ts_trivial = true shows them\n";
	if (!r.unconnected.empty()) {
		log << "Reached uphill, but no transition state found on the way (minimum, kcal/mol above minimum 0):";
		for (int k = 0; k < static_cast<int>(r.unconnected.size()); k++) log << (k ? "; " : " ") << r.unconnected[k] << ", " << std::setprecision(1) << kcal * (r.minima[r.unconnected[k]].energy - r.minima[0].energy);
		log << "\n";
	}
	log << std::defaultfloat << "  every structure in " << stem.filename().string() << ".path.json" << (po.frequencies ? ", normal modes in " + stem.filename().string() + ".min<k>.freq.molden and .ts<k>.freq.molden" : "") << std::endl;
	err_checkf(r.connected, "-occ: task = \"" + t.task + "\": " + r.message + "; what was found is in " + stem.string() + ".path.json", log);
	int best = -1;
	if (!r.routes.empty()) {
		for (const dusk::PathStep& s : r.routes[0].steps)
			if (s.saddle >= 0 && (best < 0 || r.saddles[s.saddle].energy > r.saddles[best].energy)) best = s.saddle;
	}
	else {
		for (int i = 0; i < static_cast<int>(shown.size()); i++)
			if (best < 0 || r.saddles[shown[i]].energy < r.saddles[best].energy) best = shown[i];
	}
	log << "  the wavefunction is the one of " << (best < 0 ? "minimum 0: the search sees no barrier" : "transition state " + std::to_string(best)) << std::endl;
	return best < 0 ? r.minima[0].molecule : r.saddles[best].molecule;
}
