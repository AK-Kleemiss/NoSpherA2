#include "pch.h"
#include "GridManager.h"
#include "spherical_density.h"
#include "cube.h"
#include "grid_gpu.h"

template<typename AtomType>
double make_sphericals(
	vec2 &dens,
	vec2 &dist,
	vec2 &second_deriv,
	const ivec &atom_type_list,
	std::ostream &file,
	const std::vector<std::pair<vec, vec>> &pop_sig,
	bool debug,
	double incr_start,
	double min_dist,
	int accuracy)
{
	using namespace std;
	const double incr = pow(incr_start, max(1, accuracy - 1));
	const double lincr = log(incr);
	const int atlsize = atom_type_list.size();
	vector<AtomType> sphericals; // sphericals is a vector that will store objects of type AtomType.
	dens.clear();
	dist.clear();
	dens.resize(atlsize);
	dist.resize(atlsize);
	for (int i = 0; i < atlsize; i++) {
		dens[i].reserve(10000);
		dist[i].reserve(10000);
	}
	for (int i = 0; i < atlsize; i++) {
		//If we are AtomType == Thakkar, we jsut give the atomic number, if we are AtomType == MBIS_Atom, we give the atomic number and the pop and sig vectors for that atom
		if constexpr (std::is_same_v<AtomType, Thakkar>) {
			sphericals.emplace_back(atom_type_list[i]);
		}
		else if constexpr (std::is_same_v<AtomType, MBIS_Atom>) {
			sphericals.emplace_back(atom_type_list[i], pop_sig[i].first, pop_sig[i].second);
		}
		else {
			err_not_impl_f("Unsupported AtomType in make_sphericals!", file);
		}
	}
	// Make radial grids
	if (debug)
	{
		file << "\nSize of atom_type_list:" << setw(5) << atlsize << endl;
		for (int i = 0; i < atlsize; i++)
		{
			file << "\nCalculating for atomic number " << atom_type_list[i] << endl;
			double current = 1;
			double _dist = min_dist;
			if (accuracy > 3)
				while (current > 1E-10)
				{
					dist[i].push_back(_dist);
					current = sphericals[i].get_radial_density(_dist);
					if (current == -20)
						return -1000;
					dens[i].push_back(current);
					_dist *= incr;
				}
			else
				while (current > 1E-12)
				{
					dist[i].push_back(_dist);
					current = sphericals[i].get_radial_density(_dist);
					if (current == -20)
						return -10000;
					dens[i].push_back(current);
					_dist *= incr;
				}
			file << "Number of radial density points for atomic number " << atom_type_list[i] << ": " << dens[i].size() << "\n";
		}
	}
	else
	{
#pragma omp parallel for
		for (int i = 0; i < atlsize; i++)
		{
			double current = 1;
			double _dist = min_dist;
			if (accuracy > 3)
				while (current > 1E-10)
				{
					dist[i].push_back(_dist);
					current = sphericals[i].get_radial_density(_dist);
					dens[i].push_back(current);
					_dist *= incr;
				}
			else
				while (current > 1E-12)
				{
					dist[i].push_back(_dist);
					current = sphericals[i].get_radial_density(_dist);
					dens[i].push_back(current);
					_dist *= incr;
				}
		}
	}
	sphericals.clear();
	if (debug)
	{
		file << "Cleared the sphericals!" << endl;
	}

	second_deriv.clear();
	second_deriv.resize(atlsize);
#pragma omp parallel for
	for (int i = 0; i < atlsize; i++)
		second_deriv[i] = natural_cubic_spline_second_derivatives(dist[i], dens[i]);

	return lincr;
}
//template double make_sphericals<Thakkar>(vec2& dens, vec2& dist, const ivec& atom_type_list, std::ostream& file, std::vector<std::pair<vec, vec>>& pop_sig, bool debug, double incr_start, double min_dist, int accuracy);
//template double make_sphericals<MBIS_Atom>(vec2& dens, vec2& dist, const ivec& atom_type_list, std::ostream& file, std::vector<std::pair<vec, vec>>& pop_sig, bool debug, double incr_start, double min_dist, int accuracy);


// Add this constexpr function before the GridManager class methods
constexpr LebedevGridParams getLebedevGridParams(int accuracy, int atom_type, int max_l_temp) {
	const bool is_hydrogen = (atom_type == 1);
	const bool low_angular_momentum = (max_l_temp < 3);

	switch (accuracy) {
	case 0:
		if (is_hydrogen) {
			return {
				low_angular_momentum ? constants::lebedev_table[0] : constants::lebedev_table[1],
				low_angular_momentum ? constants::lebedev_table[0] : constants::lebedev_table[1],
				1e-3
			};
		}
		else {
			return {
				low_angular_momentum ? constants::lebedev_table[0] : constants::lebedev_table[1],
				low_angular_momentum ? constants::lebedev_table[0] : constants::lebedev_table[1],
				1e-4
			};
		}

	case 1:
		if (is_hydrogen) {
			return {
				low_angular_momentum ? constants::lebedev_table[2] : constants::lebedev_table[3],
				low_angular_momentum ? constants::lebedev_table[6] : constants::lebedev_table[7],
				1e-3
			};
		}
		else {
			return {
				low_angular_momentum ? constants::lebedev_table[3] : constants::lebedev_table[4],
				low_angular_momentum ? constants::lebedev_table[7] : constants::lebedev_table[8],
				1e-4
			};
		}

	case 2:
		if (is_hydrogen) {
			return {
				low_angular_momentum ? constants::lebedev_table[6] : constants::lebedev_table[7],
				low_angular_momentum ? constants::lebedev_table[10] : constants::lebedev_table[11],
				1e-4
			};
		}
		else {
			return {
				low_angular_momentum ? constants::lebedev_table[7] : constants::lebedev_table[8],
				low_angular_momentum ? constants::lebedev_table[11] : constants::lebedev_table[12],
				1e-5
			};
		}

	case 3:
		if (is_hydrogen) {
			return {
				low_angular_momentum ? constants::lebedev_table[11] : constants::lebedev_table[13],
				low_angular_momentum ? constants::lebedev_table[13] : constants::lebedev_table[15],
				1e-9
			};
		}
		else {
			return {
				low_angular_momentum ? constants::lebedev_table[12] : constants::lebedev_table[14],
				low_angular_momentum ? constants::lebedev_table[14] : constants::lebedev_table[16],
				1e-10
			};
		}

	case 4:
		if (is_hydrogen) {
			return {
				low_angular_momentum ? constants::lebedev_table[13] : constants::lebedev_table[16],
				low_angular_momentum ? constants::lebedev_table[18] : constants::lebedev_table[20],
				1e-19
			};
		}
		else {
			return {
				low_angular_momentum ? constants::lebedev_table[14] : constants::lebedev_table[17],
				low_angular_momentum ? constants::lebedev_table[19] : constants::lebedev_table[21],
				1e-20
			};
		}

	default: // accuracy >= 5
		if (is_hydrogen) {
			return {
				low_angular_momentum ? constants::lebedev_table[28] : constants::lebedev_table[30],
				low_angular_momentum ? constants::lebedev_table[30] : constants::lebedev_table[31],
				1e-19
			};
		}
		else {
			return {
				low_angular_momentum ? constants::lebedev_table[29] : constants::lebedev_table[31],
				constants::lebedev_table[31],
				1e-20
			};
		}
	}
}

GridManager::GridManager(const GridConfiguration &config)
	: config_(config) {
}

void GridManager::setup3DGridsForMolecule(const WFN &wave, const ivec &atom_list,
	const bvec &needs_grid, const cell &unit_cell, const bool get_g, std::ostream& file) {
	//chi covers the home-cell pairs only, and the MBIS and EMBIS fits know no images
	err_checkf(config_.pbc == 0 || (config_.partition_type != PartitionType::TFVC && config_.partition_type != PartitionType::MBIS && config_.partition_type != PartitionType::EMBIS),
		"-pbc is not implemented for " + config_.getPartitionName() + " partitioning, only for Hirshfeld and Becke!", file);
	if (config_.debug) {
		std::cout << "GridManager: Setting up grids for " << atom_list.size()
			<< " atoms with " << config_.getPartitionName() << " partitioning" << std::endl;
	}

	bvec ng_local;
	if (needs_grid.empty())
		ng_local = GridManager::determineAtomsNeedingGrids(wave, atom_list);
	else
		ng_local = needs_grid;

	timing_points_.clear();
	//Same atoms, coordinates, basis and settings as the last call on this manager: only the
	//density changes, so the grid and its weights are kept. XCW writes a table per lambda.
	const vec key = gridKey(wave, atom_list, ng_local);
	if (!key.empty() && key == grid_key_) {
		non_spherical_densities_calculated_ = false;
		if (!config_.no_density_eval) {
			calculateNonSphericalDensities(wave, unit_cell);
			addTimingPoint("WFN evaluation on grid");
		}
		if (get_g) {
			calculateNonSphericalg(wave, unit_cell);
			addTimingPoint("g(r) calculation");
		}
		return;
	}
	grid_key_ = key;

	// Clear previous data; a reused manager would otherwise skip the density on the new grid
	grid_data_.clear();
	non_spherical_densities_calculated_ = false;
	prototype_grids_.clear();
	atom_type_list_.clear();

	// Identify unique atom types
	atom_type_list_ = identifyAtomTypes(wave);

	// "Every scheme" comparison output (debug / all_charges) requires real WFN
	// density (MBIS/EMBIS are density-based, unlike the purely geometric
	// Hirshfeld scheme). When the caller opted out of density evaluation
	// (no_density_eval, e.g. XCW's dummy grid setup), that comparison output
	// would be meaningless and calculating it would force an invalid density
	// evaluation, so treat debug/all_charges as inactive in that case.
	const bool want_every_scheme = (config_.debug || config_.all_charges) && !config_.no_density_eval;
	const bool want_density_schemes = want_every_scheme && config_.pbc == 0;
	if (want_every_scheme && config_.pbc != 0)
		file << "GridManager: TFVC, MBIS and EMBIS are left out of the comparison, they are not implemented with -pbc." << std::endl;

	if (config_.partition_type == PartitionType::EMBIS || config_.partition_type == PartitionType::MBIS || want_every_scheme)
		needs_helper_grids_ = true;

	// Setup prototype grids for each atom type
	setupPrototypeGrids(wave, atom_type_list_, file);
	addTimingPoint("Prototype Grid setup");

	// Generate integration grids for each atom
	generateIntegrationGrids(wave, unit_cell, atom_list, file);
	addTimingPoint("Atomic Grid setup");

	// Calculate Hirshfeld weights if needed
	if (config_.partition_type == PartitionType::Hirshfeld || want_every_scheme) {
		calculateHirshfeldWeights(wave, unit_cell, atom_list);
		addTimingPoint("Hirshfeld Weights");
	}

	std::vector<std::pair<vec, vec>> sig_pop; // Dummy vector for now, will be used for MBIS if needed

	if (config_.partition_type == PartitionType::MBIS || want_density_schemes) {
		sig_pop = calculateMBISWeights(wave, unit_cell, atom_list, ng_local, file);
		addTimingPoint("MBIS Weights");
	}

	if (config_.partition_type == PartitionType::EMBIS || want_density_schemes) {
		if (sig_pop.empty()) {
			sig_pop = calculateMBISWeights(wave, unit_cell, atom_list, ng_local, file, false);
			addTimingPoint("MBIS start");
		}
		calculateEMBISWeights(wave, unit_cell, atom_list, sig_pop, ng_local, file);
		addTimingPoint("EMBIS Weights");
	}

	// Prune grid based on cutoff criteria
	pruneGrid();
	if (config_.spatial_order) sortGridSpatially();
	addTimingPoint("Grid Pruning");

	// Calculate non-spherical densities
	if (config_.debug) {
		std::cout << std::endl
			<< "Using " << wave.get_nmo() << " MOs in temporary wavefunction" << std::endl;
		//wave.write_wfn("temp_wavefunction.wfn", false, true);
	}

	if (!non_spherical_densities_calculated_ && !config_.no_density_eval) {
		calculateNonSphericalDensities(wave, unit_cell);
		addTimingPoint("WFN evaluation on grid");
	}

	if (get_g) {
		calculateNonSphericalg(wave, unit_cell);
		addTimingPoint("g(r) calculation");
	}

	if (config_.debug) {
		std::cout << "GridManager: Setup complete. Total grid points: "
			<< grid_data_.total_points << std::endl;
	}
}

vec GridManager::gridKey(const WFN &wave, const ivec &atom_list, const bvec &needs_grid) const {
	vec key;
	if (config_.partition_type == PartitionType::MBIS || config_.partition_type == PartitionType::EMBIS)
		return key;
	if ((config_.debug || config_.all_charges) && !config_.no_density_eval)
		return key;
	const int ncen = wave.get_ncen(), nex = wave.get_nex();
	key.reserve(8 + atom_list.size() + needs_grid.size() + 4 * ncen + 3 * nex);
	key.push_back(config_.accuracy);
	key.push_back(config_.pbc);
	key.push_back((double)config_.partition_type);
	key.push_back(config_.debug);
	key.push_back(config_.all_charges);
	key.push_back(config_.no_density_eval);
	key.push_back(ncen);
	key.push_back(nex);
	for (int i = 0; i < atom_list.size(); i++) key.push_back(atom_list[i]);
	for (int i = 0; i < needs_grid.size(); i++) key.push_back(needs_grid[i]);
	for (int i = 0; i < ncen; i++) {
		key.push_back(wave.get_atom_charge(i));
		key.push_back(wave.get_atom_coordinate(i, 0));
		key.push_back(wave.get_atom_coordinate(i, 1));
		key.push_back(wave.get_atom_coordinate(i, 2));
	}
	for (int b = 0; b < nex; b++) {
		key.push_back(wave.get_center(b));
		key.push_back(wave.get_type(b));
		key.push_back(wave.get_exponent(b));
	}
	return key;
}

void GridManager::setup1DGridsForMolecule(const WFN &wave, const int atom_1, const int atom_2, const int gridpoints, const double padding) {
	// Clear previous data
	grid_data_.clear();
	prototype_grids_.clear();
	atom_type_list_.clear();

	WFN temp = wave;
	temp.delete_unoccupied_MOs();
	grid_data_.resizeForAtoms(2);  //Atom1, Atom2
	for (int i = 0; i < 2; i++) {
		grid_data_.num_points_per_atom[i] = gridpoints;
		// Resize grid arrays for this atom
		for (int coord = 0; coord < 8; coord++) {
			grid_data_.atomic_grids[i][coord].resize(gridpoints);
		}

	}
	getIntegrationGrid1D(temp, atom_1, atom_2, gridpoints, padding);

	calculateHirshfeldWeights(temp, cell(), ivec{ atom_1, atom_2 });

	calculateNonSphericalDensities(temp, cell());
}

void GridManager::getIntegrationGrid1D(const WFN &wave, const int atom_1, const int atom_2, const int num_points, const double padding) {
	std::cout << "GridManager: Setting up 1D grid between atoms " << atom_1 << " and " << atom_2 << "..." << std::endl;

	//First calculate the vector along which the grid will be placed
	vec pos1(3), pos2(3), bond(3);
	for (int i = 0; i < 3; i++) {
		pos1[i] = wave.get_atom_coordinate(atom_1, i);
		pos2[i] = wave.get_atom_coordinate(atom_2, i);
		bond[i] = pos2[i] - pos1[i];
	}
	double distance = sqrt(pow(pos2[0] - pos1[0], 2) + pow(pos2[1] - pos1[1], 2) + pow(pos2[2] - pos1[2], 2));
	err_checkf(distance > 1e-8, "Error: Atoms are at the same position!", std::cout);
	for (int i = 0; i < 3; i++) {
		pos1[i] -= padding * (bond[i] / distance);
		pos2[i] += padding * (bond[i] / distance);
	}
	for (int p = 0; p < num_points; p++) {
		double t = static_cast<double>(p) / (num_points - 1);
		double x = pos1[0] + t * (pos2[0] - pos1[0]);
		double y = pos1[1] + t * (pos2[1] - pos1[1]);
		double z = pos1[2] + t * (pos2[2] - pos1[2]);
		grid_data_.atomic_grids[0][GridData::X][p] = x;
		grid_data_.atomic_grids[0][GridData::Y][p] = y;
		grid_data_.atomic_grids[0][GridData::Z][p] = z;
	}
	grid_data_.atomic_grids[0][GridData::WEIGHT] = vec(num_points, 1.0);

	// Copy the grid points to the second atom's grid so i can reuse all the existing code
	for (int g = 1; g < grid_data_.atomic_grids.size(); g++) {
		std::copy(grid_data_.atomic_grids[0][GridData::X].begin(), grid_data_.atomic_grids[0][GridData::X].end(),
			grid_data_.atomic_grids[g][GridData::X].begin());
		std::copy(grid_data_.atomic_grids[0][GridData::Y].begin(), grid_data_.atomic_grids[0][GridData::Y].end(),
			grid_data_.atomic_grids[g][GridData::Y].begin());
		std::copy(grid_data_.atomic_grids[0][GridData::Z].begin(), grid_data_.atomic_grids[0][GridData::Z].end(),
			grid_data_.atomic_grids[g][GridData::Z].begin());
		grid_data_.atomic_grids[g][GridData::WEIGHT] = vec(num_points, 1.0);
	}

	//Set up some temporary arrays needed for the weight calculations
	ivec atom_indices = { atom_1, atom_2 };
	ivec proton_charges(wave.get_ncen());
	vec x_coords(wave.get_ncen()), y_coords(wave.get_ncen()), z_coords(wave.get_ncen());
	for (int atom_idx = 0; atom_idx < wave.get_ncen(); atom_idx++) {
		proton_charges[atom_idx] = wave.get_atom_charge(atom_idx);
		x_coords[atom_idx] = wave.get_atom_coordinate(atom_idx, 0);
		y_coords[atom_idx] = wave.get_atom_coordinate(atom_idx, 1);
		z_coords[atom_idx] = wave.get_atom_coordinate(atom_idx, 2);
	}
	//Calculate Becke and TFVC weights
	vec pa_b(wave.get_ncen());
	vec pa_tv(wave.get_ncen());
	vec chi = make_chi(wave, 40, true, config_.debug, density_);
	for (int g = 0; g < grid_data_.atomic_grids.size(); g++) {
		for (int p = 0; p < num_points; p++) {
			std::array<double, 2> result_weights = get_integration_weights(
				wave.get_ncen(),
				proton_charges.data(),
				x_coords.data(),
				y_coords.data(),
				z_coords.data(),
				atom_indices[g],
				grid_data_.atomic_grids[0][GridData::X][p],
				grid_data_.atomic_grids[0][GridData::Y][p],
				grid_data_.atomic_grids[0][GridData::Z][p],
				pa_b,
				pa_tv,
				chi);
			grid_data_.atomic_grids[g][GridData::BECKE_WEIGHT][p] = result_weights[0];
			grid_data_.atomic_grids[g][GridData::TFVC_WEIGHT][p] = result_weights[1];
		}
	}
}


void GridManager::setupPrototypeGrids(const WFN &wave, const ivec &atom_types, std::ostream& file) {
	file << "GridManager: Setting up prototype grids for atom types..." << std::endl;
	prototype_grids_.clear();
	prototype_grids_.reserve(atom_types.size());

	if (config_.debug) file << "Prototype Grid Properties:\n" << "Atom Type | N_Gridpoints | N_rad | max_l |  alpha_max  | Accuracy | alpha_min (s, p, d, f) \n"
		<< "-------------------------------------------------------------------------------------------\n";

	for (const int atom_type : atom_types) {
		// Calculate basis set parameters for this atom type
		double alpha_max = 0.0;
		unsigned int max_l = 0;
		vec alpha_min(12, 1e8);  //l here is the true l + 1 and the AtomGrid constructor reads alpha_min up to max_l inclusive, so l = 10 reads [11]

		int core = 0;
		for (int i = 0; i < wave.get_ncen(); i++) {
			if (wave.get_atom_charge(i) != atom_type) continue;
			core = std::max(core, wave.get_atom_ECP_electrons(i));
			for (int b = 0; b < wave.get_nex(); b++) {
				if (wave.get_center(b) != i + 1) continue;

				alpha_max = std::max(alpha_max, wave.get_exponent(b));

				unsigned int l = wave.get_type(b);
				if (l == 1) l = 1;
				else if (l >= 2 && l <= 4) l = 2;
				else if (l >= 5 && l <= 10) l = 3;
				else if (l >= 11 && l <= 20) l = 4;
				else if (l >= 21 && l <= 35) l = 5;
				else if (l >= 36 && l <= 56) l = 6;
				else if (l >= 57 && l <= 84) l = 7;
				else if (l >= 85 && l <= 120) l = 8;
				else if (l >= 121 && l <= 165) l = 9;
				else if (l >= 166 && l <= 220) l = 10;
				else if (l >= 221 && l <= 286) l = 11;

				max_l = std::max(max_l, l);
				alpha_min[l - 1] = std::min(alpha_min[l - 1], wave.get_exponent(b));
			}
		}
	//    for (int i = 0; i < wave.get_ncen(); i++) {
	//        if (wave.get_atom_charge(i) != atom_type) continue;
	//        const atom& atm = wave.get_atom(i);
	//        for (const basis_set_entry& bs_entry : atm.get_basis_set()) {
	//            alpha_max = std::max(alpha_max, bs_entry.get_exponent());
				//unsigned int l = (wave.get_origin() == e_origin::gbw) ? bs_entry.get_type() - 1 : bs_entry.get_type();
				//max_l = std::max(max_l, l);
				//alpha_min[l] = std::min(alpha_min[l], bs_entry.get_exponent());
	//        }
	//    }

		int max_l_temp = max_l;

		err_checkf(config_.accuracy >= 0, "Negative accuracy is not defined!", std::cout);
		// Get Lebedev grid parameters using the constexpr function
		const auto grid_params = getLebedevGridParams(config_.accuracy, atom_type, max_l_temp);
		//-tune NOS_GRID_ANG=k steps both Lebedev orders up k entries, NOS_GRID_ANG_Z=z only from Z = z on and NOS_GRID_ANG_LO=j below; the table holds 32 orders, [32] is 0
		const char* tg = tuning("NOS_GRID_ANG"), * tgz = tuning("NOS_GRID_ANG_Z"), * tgl = tuning("NOS_GRID_ANG_LO");
		const bool heavy = !tgz || atom_type >= std::atoi(tgz);
		//balanced tsc grids: accuracy 2 steps Z > 10 up 3 orders, accuracy 3 steps the third row 1 and Z > 18 2; NOS_GRID_ANG replaces the step
		const int scheme = config_.balanced && (config_.accuracy == 2 || config_.accuracy == 3) && !tuning("NOS_GRID_OLD") ? config_.accuracy : 0;
		const int row_step = atom_type <= 10 ? 0 : scheme == 2 ? 3 : scheme == 3 ? (atom_type > 18 ? 2 : 1) : 0;
		const int ang_boost = config_.angular_boost + (tg ? (heavy ? std::atoi(tg) : 0) : row_step) + (tgl && !heavy ? std::atoi(tgl) : 0);
		auto boosted = [&](const int n) {
			int k = 0;
			while (k + 1 < 32 && constants::lebedev_table[k] < n) k++;
			return constants::lebedev_table[std::clamp(k + ang_boost, 0, 31)];
		};

		// Create the prototype grid with the determined parameters
		prototype_grids_.emplace_back(
			grid_params.radial_accuracy,
			boosted(grid_params.lebedev_low),
			boosted(grid_params.lebedev_high),
			atom_type,
			alpha_max * config_.alpha_max_scale,
			max_l_temp,
			alpha_min.data(),
			std::cout,
			config_.radial_step_scale,
			config_.rotate_angular,
			scheme,
			core
		);
		if (config_.debug) {
			file << std::setw(9) << atom_type << " | "
				<< std::setw(12) << prototype_grids_.back().get_num_grid_points() << " | "
				<< std::setw(5) << prototype_grids_.back().get_num_radial_grid_points() << " | "
				<< std::setw(5) << max_l_temp << " | "
				<< std::setw(11) << alpha_max << " | "
				<< std::setw(8) << config_.accuracy << " | ";
			file << std::left;
			for (int l = 0; l <= max_l_temp; l++) {
				file << std::setw(14) << alpha_min[l];
			}
			file << std::right << "\n";
		}
	}
}

void GridManager::generateIntegrationGrids(const WFN &wave, const cell &unit_cell,
	const ivec &atom_list, std::ostream& file) {
	file << "GridManager: Generating integration grids for atoms..." << std::endl;
	const int ncen = wave.get_ncen();
	const int num_atoms_with_grids = needs_helper_grids_ ? ncen : atom_list.size();
	grid_data_.resizeForAtoms(num_atoms_with_grids, needs_helper_grids_);

	// Setup coordinate arrays for all atoms (including PBC images)
	const int pbc = config_.pbc;
	const int total_atoms = ncen * static_cast<int>(std::pow(pbc * 2 + 1, 3));
	vec x_coords(total_atoms), y_coords(total_atoms), z_coords(total_atoms);
	ivec charges(total_atoms);

	// Fill coordinate arrays
#pragma omp parallel for
	for (int i = 0; i < ncen; i++) {
		charges[i] = wave.get_atom_charge(i);
		x_coords[i] = wave.get_atom_coordinate(i, 0);
		y_coords[i] = wave.get_atom_coordinate(i, 1);
		z_coords[i] = wave.get_atom_coordinate(i, 2);
		if (pbc != 0) [[unlikely]] {
			int j = 0;
			for (int pbc_x = -pbc; pbc_x < pbc + 1; pbc_x++)
				for (int pbc_y = -pbc; pbc_y < pbc + 1; pbc_y++)
					for (int pbc_z = -pbc; pbc_z < pbc + 1; pbc_z++)
					{
						if (pbc_x == 0 && pbc_y == 0 && pbc_z == 0)continue;
						j++;
						charges[i + j * wave.get_ncen()] = wave.get_atom_charge(i);
						x_coords[i + j * wave.get_ncen()] = wave.get_atom_coordinate(i, 0) +
							pbc_x * unit_cell.get_cm(0, 0) +
							pbc_y * unit_cell.get_cm(1, 0) +
							pbc_z * unit_cell.get_cm(2, 0);
						y_coords[i + j * wave.get_ncen()] = wave.get_atom_coordinate(i, 1) +
							pbc_x * unit_cell.get_cm(0, 1) +
							pbc_y * unit_cell.get_cm(1, 1) +
							pbc_z * unit_cell.get_cm(2, 1);
						z_coords[i + j * wave.get_ncen()] = wave.get_atom_coordinate(i, 2) +
							pbc_x * unit_cell.get_cm(0, 2) +
							pbc_y * unit_cell.get_cm(1, 2) +
							pbc_z * unit_cell.get_cm(2, 2);
					}

		}
	}

	// Generate grids for each atom
	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids;
	ivec *num_points = needs_helper_grids_ ? &grid_data_.helper_num_points_per_atom : &grid_data_.num_points_per_atom;
	ivec atom_of(num_atoms_with_grids), proto_of(num_atoms_with_grids);
	for (int i = 0; i < num_atoms_with_grids; i++) {
		atom_of[i] = needs_helper_grids_ ? i : atom_list[i];
		const int atom_type = wave.get_atom_charge(atom_of[i]);
		for (int j = 0; j < atom_type_list_.size(); j++)
			if (atom_type_list_[j] == atom_type) { proto_of[i] = j; break; }
		(*num_points)[i] = prototype_grids_[proto_of[i]].get_num_grid_points();
		for (int coord = 0; coord < 10; coord++)
			(*grid)[i][coord].resize((*num_points)[i], 0.0);
	}
	grid_atom_ = atom_of;
	grid_proto_ = proto_of;
	grid_pidx_.assign(num_atoms_with_grids, ivec());
	for (int i = 0; i < num_atoms_with_grids; i++) {
		grid_pidx_[i].resize((*num_points)[i]);
		std::iota(grid_pidx_[i].begin(), grid_pidx_[i].end(), 0);
	}
	//The TFVC weights are only read for that partitioning and for the every-scheme
	//output, and chi is a line-density extremum search over every atom pair
	vec chi_matrix;
	if (total_atoms > 1 && pbc == 0 && (config_.partition_type == PartitionType::TFVC || config_.debug || config_.all_charges))
		chi_matrix = make_chi(wave, 40, true, config_.debug, density_);
	//The Becke and TFVC weights are read by those partitions, by RI (partitionWeightIndex's default) and by the
	//every-scheme output; Hirshfeld integrates with WEIGHT * single / combined alone. There the CPU skips the pair loop:
	//get_grid with one centre fills the coordinates and puts the plain atom weight in both columns, which nothing reads.
	//The device is skipped there too: its launch and copies cost 130 ms on sucrose against 23 ms for the one-centre loop
	//MBIS and EMBIS fit on each atom's own grid with the atom weights, unless NOS_MBIS_BECKE (make_MBIS_vectors)
	const bool mbis = config_.partition_type == PartitionType::MBIS || config_.partition_type == PartitionType::EMBIS;
	const bool becke = (config_.partition_type != PartitionType::Hirshfeld && !(mbis && tuning("NOS_MBIS_BECKE") == nullptr)) || config_.debug || config_.all_charges;
	const int weight_centers = becke ? total_atoms : 1;
	const bool tfvc_only = config_.partition_type == PartitionType::TFVC && !config_.debug && !config_.all_charges;
	//One line per atom on either path, so the debug file does not depend on where the weights ran
	const auto log_grid = [&](const int i) {
		if (config_.debug) file << "Generated grid for atom " << i + 1 << "/" << num_atoms_with_grids
			<< " (Type " << wave.get_atom_charge(atom_of[i]) << ") with " << (*num_points)[i] << " points." << std::endl;
	};
	int first = 0;
#ifdef NOSPHERA2_USE_GPU
	//The whole molecule in one launch, in chunks of a few million points so the flat
	//copies stay bounded. make_chi lays chi out with a stride of ncen, so with periodic
	//images it does not fit the kernel and the weights stay on the CPU.
	const bool chi_fits = chi_matrix.empty() || chi_matrix.size() == (size_t)total_atoms * total_atoms;
	if (grid_gpu_enabled() && becke && total_atoms > 1 && chi_fits) {
		const int chunk = 1 << 21;
		vec R_v(total_atoms);
		for (int a = 0; a < total_atoms; a++) R_v[a] = constants::bragg_angstrom[charges[a]];
		ivec pcen;
		vec flat[10];
		while (first < num_atoms_with_grids) {
			int last = first, np = 0;
			while (last < num_atoms_with_grids && (np == 0 || np + (*num_points)[last] <= chunk)) np += (*num_points)[last++];
			pcen.resize(np);
			for (int k = 0; k < 10; k++) flat[k].resize(np);
			for (int i = first, off = 0; i < last; off += (*num_points)[i++]) {
				AtomGrid &proto = prototype_grids_[proto_of[i]];
				const int n = (*num_points)[i];
				std::fill_n(pcen.data() + off, n, atom_of[i]);
				std::copy_n(proto.get_gridx_ptr(), n, flat[0].data() + off);
				std::copy_n(proto.get_gridy_ptr(), n, flat[1].data() + off);
				std::copy_n(proto.get_gridz_ptr(), n, flat[2].data() + off);
				std::copy_n(proto.get_gridw_ptr(), n, flat[3].data() + off);
			}
			if (!grid_gpu_becke_weights(np, total_atoms, pcen.data(),
					flat[0].data(), flat[1].data(), flat[2].data(), flat[3].data(),
					x_coords.data(), y_coords.data(), z_coords.data(), R_v.data(),
					chi_matrix.empty() ? nullptr : chi_matrix.data(),
					constants::far_away, constants::cutoff,
					flat[4].data(), flat[5].data(), flat[6].data(), flat[7].data(), flat[8].data(), flat[9].data()))
				break;
			static const GridData::GridIndex out_idx[6] = { GridData::X, GridData::Y, GridData::Z, GridData::WEIGHT, GridData::BECKE_WEIGHT, GridData::TFVC_WEIGHT };
			for (int i = first, off = 0; i < last; off += (*num_points)[i++]) {
				for (int k = 0; k < 6; k++)
					std::copy_n(flat[4 + k].data() + off, (*num_points)[i], (*grid)[i][out_idx[k]].data());
				log_grid(i);
			}
			first = last;
		}
		//Once per run. Every other GPU path announces itself; this one did not, which
		//is how it fell back to the CPU for a session with its test still passing.
		static std::atomic<unsigned> announced{0};
		if (first == num_atoms_with_grids && constants::first_this_run(announced) && !constants::hide_gpu_notes)
			std::cout << "GPU in use: atomic grid weights (Becke and TFVC) on " << grid_gpu_backend() << std::endl;
	}
	else if (grid_gpu_enabled() && becke && total_atoms > 1) {
		static std::atomic<unsigned> warned{0};
		if (constants::first_this_run(warned) && !constants::hide_gpu_notes)
			std::cout << "-gpu_grid asked for but not used: chi is " << chi_matrix.size()
					  << " entries, the kernel needs " << (size_t)total_atoms * total_atoms
					  << ". Weights stay on the CPU." << std::endl;
	}
#endif
	//On the CPU an atom at a time; a device failure part way lands here with first at the
	//first grid still to do
	for (int i = first; i < num_atoms_with_grids; i++) {
		prototype_grids_[proto_of[i]].get_grid(
			weight_centers,
			atom_of[i],
			x_coords.data(),
			y_coords.data(),
			z_coords.data(),
			charges.data(),
			(*grid)[i][GridData::GridIndex::X].data(),
			(*grid)[i][GridData::GridIndex::Y].data(),
			(*grid)[i][GridData::GridIndex::Z].data(),
			(*grid)[i][GridData::GridIndex::WEIGHT].data(),
			(*grid)[i][GridData::GridIndex::BECKE_WEIGHT].data(),
			(*grid)[i][GridData::GridIndex::TFVC_WEIGHT].data(),
			chi_matrix,
			tfvc_only
		);
		log_grid(i);
	}
	if (needs_helper_grids_)
		grid_data_.total_points = std::accumulate(grid_data_.helper_num_points_per_atom.begin(), grid_data_.helper_num_points_per_atom.end(), 0);
	else
		grid_data_.total_points = std::accumulate(grid_data_.num_points_per_atom.begin(), grid_data_.num_points_per_atom.end(), 0);
	file << "GridManager: Generated total of " << grid_data_.total_points << " grid points." << std::endl;
}

GridData::GridIndex GridManager::partitionWeightIndex() const {
	switch (config_.partition_type) {
	case PartitionType::TFVC:      return GridData::GridIndex::TFVC_WEIGHT;
	case PartitionType::Hirshfeld: return GridData::GridIndex::HIRSH_WEIGHT;
	case PartitionType::MBIS:      return GridData::GridIndex::MBIS_WEIGHT;
	case PartitionType::EMBIS:     return GridData::GridIndex::EMBIS_WEIGHT;
	default:                       return GridData::GridIndex::BECKE_WEIGHT;
	}
}

vec2 GridManager::calculatePartitionedMultipoles(const WFN &wave, const int lmax) {
	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids;
	const int num_atoms = (int)grid->size();
	const GridData::GridIndex weight_index = partitionWeightIndex();
	vec2 moments(num_atoms, vec((size_t)(lmax + 1) * (lmax + 1), 0.0));
#pragma omp parallel for schedule(dynamic)
	for (int atom = 0; atom < num_atoms; atom++) {
		const vec2 &atomic_grid = (*grid)[atom];
		const int n_points = needs_helper_grids_ ? grid_data_.helper_num_points_per_atom[atom] : grid_data_.num_points_per_atom[atom];
		const double *x = atomic_grid[GridData::GridIndex::X].data();
		const double *y = atomic_grid[GridData::GridIndex::Y].data();
		const double *z = atomic_grid[GridData::GridIndex::Z].data();
		const double *rho = atomic_grid[GridData::GridIndex::WFN_DENSITY].data();
		const double *w = atomic_grid[weight_index].data();
		const double cx = wave.get_atom_coordinate(atom, 0), cy = wave.get_atom_coordinate(atom, 1), cz = wave.get_atom_coordinate(atom, 2);
		vec &Q = moments[atom];
		for (int p = 0; p < n_points; p++) {
			const double f = rho[p] * w[p];
			if (f == 0.0) continue;
			double d[3] = { x[p] - cx, y[p] - cy, z[p] - cz };
			const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
			if (r > 0.0)
				for (int i = 0; i < 3; i++) d[i] /= r;
			double rl = 1.0;
			for (int l = 0; l <= lmax; l++) {
				for (int m = -l; m <= l; m++)
					Q[l * l + l + m] += f * rl * constants::spherical_harmonic(l, m, d);
				rl *= r;
			}
		}
	}
	if (config_.debug)
		for (int atom = 0; atom < num_atoms; atom++)
			std::cout << "GridManager: atom " << atom + 1 << " population from Q_00: " << std::sqrt(constants::FOUR_PI) * moments[atom][0] << std::endl;
	return moments;
}

PartitionResults GridManager::calculatePartitionedCharges(const WFN &wave, const cell &unit_cell) {
	if (config_.debug) {
		std::string scheme_name = (config_.debug || config_.all_charges) ? "every" : config_.getPartitionName();
		std::cout << "GridManager: Calculating partitioned charges using "
			<< scheme_name << " scheme..." << std::endl;
	}

	PartitionResults results;

	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids; // Use helper grids if needed

	// Initialize charge arrays
	const int num_atoms = grid->size();
	results.atom_charges.resize(5);  // Becke, Hirshfeld, TFVC, MBIS, EMBIS
	for (int i = 0; i < 5; i++) {
		results.atom_charges[i].resize(num_atoms, 0.0);
	}

	//Choose grids to consider for charge calculation
	const GridData::GridIndex weight_index = partitionWeightIndex();

	const double cutoff = config_.getCutoff();
#pragma omp parallel for schedule(static)
	for (int atom = 0; atom < num_atoms; atom++) {
		vec2 &atomic_grid = (*grid)[atom];
		const int n_points = needs_helper_grids_ ? grid_data_.helper_num_points_per_atom[atom] : grid_data_.num_points_per_atom[atom];

		const double *rho = atomic_grid[GridData::GridIndex::WFN_DENSITY].data();
		const double *wB = atomic_grid[GridData::GridIndex::BECKE_WEIGHT].data();
		const double *wH = atomic_grid[GridData::GridIndex::HIRSH_WEIGHT].data();
		const double *wT = atomic_grid[GridData::GridIndex::TFVC_WEIGHT].data();
		const double *wM = atomic_grid[GridData::GridIndex::MBIS_WEIGHT].data();
		const double *wE = atomic_grid[GridData::GridIndex::EMBIS_WEIGHT].data();

		if (config_.debug || config_.all_charges) {
			double accB = 0.0, accH = 0.0, accT = 0.0, accM = 0.0, accE = 0.0;
			// Vectorizable inner loop; no shared writes.
#pragma omp simd reduction(+:accB, accH, accT, accM, accE)
			for (int p = 0; p < n_points; p++) {
				const double r = rho[p];
				accB += r * wB[p];
				accH += r * wH[p];
				accT += r * wT[p];
				accM += r * wM[p];
				accE += r * wE[p];
			}

			results.atom_charges[PartitionResults::CHARGE_ORDER::S_BECKE][atom] = accB;
			results.atom_charges[PartitionResults::CHARGE_ORDER::S_HIRSH][atom] = accH;
			results.atom_charges[PartitionResults::CHARGE_ORDER::S_TFVC][atom] = accT;
			results.atom_charges[PartitionResults::CHARGE_ORDER::S_MBIS][atom] = accM;
			results.atom_charges[PartitionResults::CHARGE_ORDER::S_EMBIS][atom] = accE;
		}
		else {
			const double *w = atomic_grid[weight_index].data();
			double acc = 0.0;

#pragma omp simd reduction(+:acc)
			for (int p = 0; p < n_points; p++) {
				acc += rho[p] * w[p];
			}

			// Store only into the active scheme
			switch (config_.partition_type) {
			case PartitionType::Becke:     results.atom_charges[PartitionResults::CHARGE_ORDER::S_BECKE][atom] = acc;  break;
			case PartitionType::TFVC:      results.atom_charges[PartitionResults::CHARGE_ORDER::S_TFVC][atom] = acc;   break;
			case PartitionType::Hirshfeld: results.atom_charges[PartitionResults::CHARGE_ORDER::S_HIRSH][atom] = acc;  break;
			case PartitionType::MBIS:      results.atom_charges[PartitionResults::CHARGE_ORDER::S_MBIS][atom] = acc;   break;
			case PartitionType::EMBIS:     results.atom_charges[PartitionResults::CHARGE_ORDER::S_EMBIS][atom] = acc;  break;
			default:                       results.atom_charges[PartitionResults::CHARGE_ORDER::S_HIRSH][atom] = acc;  break;
			}
		}

		// Add ECP electrons (only to computed schemes)
		if (wave.get_has_ECPs()) {
			//In a grown structure the grid index is not the wfn atom; the ECP core belongs to grid_atom_
			const int ecp_e = wave.get_atom_ECP_electrons(grid_atom_.size() == num_atoms ? grid_atom_[atom] : atom);
			if (config_.debug || config_.all_charges) {
				results.atom_charges[PartitionResults::CHARGE_ORDER::S_BECKE][atom] += ecp_e;
				results.atom_charges[PartitionResults::CHARGE_ORDER::S_HIRSH][atom] += ecp_e;
				results.atom_charges[PartitionResults::CHARGE_ORDER::S_TFVC][atom] += ecp_e;
				results.atom_charges[PartitionResults::CHARGE_ORDER::S_MBIS][atom] += ecp_e;
				results.atom_charges[PartitionResults::CHARGE_ORDER::S_EMBIS][atom] += ecp_e;
			}
			else {
				switch (config_.partition_type) {
				case PartitionType::Becke:     results.atom_charges[PartitionResults::CHARGE_ORDER::S_BECKE][atom] += ecp_e; break;
				case PartitionType::TFVC:      results.atom_charges[PartitionResults::CHARGE_ORDER::S_TFVC][atom] += ecp_e; break;
				case PartitionType::MBIS:      results.atom_charges[PartitionResults::CHARGE_ORDER::S_MBIS][atom] += ecp_e; break;
				case PartitionType::EMBIS:     results.atom_charges[PartitionResults::CHARGE_ORDER::S_EMBIS][atom] += ecp_e; break;
				case PartitionType::Hirshfeld: results.atom_charges[PartitionResults::CHARGE_ORDER::S_HIRSH][atom] += ecp_e; break;
				default:                       results.atom_charges[PartitionResults::CHARGE_ORDER::S_HIRSH][atom] += ecp_e; break;
				}
			}
		}
	}

	// Calculate total charges
	results.overall_charges.resize(5, 0.0);
	for (int scheme = 0; scheme < 5; scheme++) {
		results.overall_charges[scheme] = std::accumulate(
			results.atom_charges[scheme].begin(),
			results.atom_charges[scheme].end(), 0.0);
	}

	return results;
}

void GridManager::getDensityVectors(const WFN &wave, const ivec &atom_list, vec2 &d1, vec2 &d2, vec2 &d3, vec2 &dens, const bool get_g,
	sf_shell_layout *layout) {
	if (config_.debug) {
		std::cout << "GridManager: Generating density vectors..." << std::endl;
	}

	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids; // Use helper grids if needed
	ivec *num_points_per_atom = needs_helper_grids_ ? &grid_data_.helper_num_points_per_atom : &grid_data_.num_points_per_atom;

	//Without a density rho*w is the weight pruneGrid already cut per element; a second cut would leave fewer points than the grid
	const double cutoff = config_.no_density_eval ? 0.0 : config_.getCutoff();
	//Choose grids to consider for charge calculation
	GridData::GridIndex idx_single; // default
	switch (config_.partition_type) {
	case PartitionType::Becke:     idx_single = GridData::GridIndex::BECKE_WEIGHT;  break;
	case PartitionType::TFVC:      idx_single = GridData::GridIndex::TFVC_WEIGHT;   break;
	case PartitionType::Hirshfeld: idx_single = GridData::GridIndex::HIRSH_WEIGHT;  break;
	case PartitionType::MBIS:      idx_single = GridData::GridIndex::MBIS_WEIGHT;   break;
	case PartitionType::EMBIS:     idx_single = GridData::GridIndex::EMBIS_WEIGHT;  break;
	default:                        std::cout << "GridManager: Unknown partition type for density vectors!" << std::endl; exit(1); return;
	}

	const int atoms_needing_grids = atom_list.size();
	d1.resize(atoms_needing_grids); d2.resize(atoms_needing_grids); d3.resize(atoms_needing_grids); dens.resize(atoms_needing_grids);
	if (layout) {
		layout->protos.clear();
		for (const AtomGrid &p : prototype_grids_)
			layout->protos.push_back({ p.get_gridx(), p.get_gridy(), p.get_gridz(), p.get_shell_start() });
		layout->proto.assign(atoms_needing_grids, -1);
		layout->idx.assign(atoms_needing_grids, ivec());
	}
	//#pragma omp parallel for schedule(dynamic, 1)
	for (int g = 0; g < grid->size(); g++) {
		vec2 &atomic_grid = (*grid)[g];
		const int n_points = (*num_points_per_atom)[g];

		int final_atoms = -1;
		if (needs_helper_grids_) {
			for (int i = 0; i < atom_list.size(); i++) {
				if (atom_list[i] == g) {
					final_atoms = i;
					break;
				}
			}
			if (final_atoms == -1) {
				continue; // Skip this grid if no matching atom is found, we do not need this one
			}
		}
		else {
			final_atoms = g;
		}
		dens[final_atoms].resize(n_points); d1[final_atoms].resize(n_points); d2[final_atoms].resize(n_points); d3[final_atoms].resize(n_points);

		double *rho = NULL;
		get_g ? rho = atomic_grid[GridData::GridIndex::g_DENSITY].data(): rho = atomic_grid[GridData::GridIndex::WFN_DENSITY].data();
		const double *w = atomic_grid[idx_single].data();
		double *res = dens[final_atoms].data();

		double *d1_ptr = d1[final_atoms].data();
		double *d2_ptr = d2[final_atoms].data();
		double *d3_ptr = d3[final_atoms].data();
		const double *x = atomic_grid[GridData::GridIndex::X].data();
		const double *y = atomic_grid[GridData::GridIndex::Y].data();
		const double *z = atomic_grid[GridData::GridIndex::Z].data();
		const double x0 = wave.get_atom_coordinate(atom_list[final_atoms], 0);
		const double y0 = wave.get_atom_coordinate(atom_list[final_atoms], 1);
		const double z0 = wave.get_atom_coordinate(atom_list[final_atoms], 2);

		size_t accepted_points = 0;
		const bool track = layout && g < (int)grid_pidx_.size() && (int)grid_pidx_[g].size() == n_points;
		int *pi = nullptr;
		if (track) {
			layout->proto[final_atoms] = grid_proto_[g];
			layout->idx[final_atoms].resize(n_points);
			pi = layout->idx[final_atoms].data();
		}
		for (int p = 0; p < n_points; p++) {
			const double t = rho[p] * w[p];
			const int keep = std::fabs(t) >= cutoff;  // 0/1
			res[accepted_points] = t;
			d1_ptr[accepted_points] = x[p] - x0; d2_ptr[accepted_points] = y[p] - y0; d3_ptr[accepted_points] = z[p] - z0;
			if (pi) pi[accepted_points] = grid_pidx_[g][p];
			accepted_points += keep;
		}
		if (track) layout->idx[final_atoms].resize(accepted_points);

		//I really like this one... but it seems to be slightly slower than the above version
		//#pragma omp simd
		//        for (int p = 0; p < n_points; p++) {
		//            res[p] = rho[p] * w[p];
		//        }
		//        for (int p = 0; p < n_points; p++) {
		//            const int keep = std::fabs(res[p]) > cutoff;
		//            const int idx = accepted_points;
		//
		//            res[idx] = res[p];
		//            d1_ptr[idx] = x[p] - x0;
		//            d2_ptr[idx] = y[p] - y0;
		//            d3_ptr[idx] = z[p] - z0;
		//            accepted_points += keep;
		//        }

		//(*num_points_per_atom)[g] = accepted_points;  //If anything breaks... i thought this was not neccecary and a bug );
		d1[final_atoms].resize(accepted_points);
		d2[final_atoms].resize(accepted_points);
		d3[final_atoms].resize(accepted_points);
		dens[final_atoms].resize(accepted_points);
	}
	//Calculate final point count
	grid_data_.total_points = std::accumulate(num_points_per_atom->begin(), num_points_per_atom->end(), 0);
}

void GridManager::getDensityVectorsFromCube(const WFN &wave, const ivec &atom_list, const cube &density_cube, vec2 &d1, vec2 &d2, vec2 &d3, vec2 &dens, vec &atom_electrons) {
	if (config_.debug) {
		std::cout << "GridManager: Generating density vectors from cube..." << std::endl;
	}

	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids;
	ivec *num_points_per_atom = needs_helper_grids_ ? &grid_data_.helper_num_points_per_atom : &grid_data_.num_points_per_atom;

	const double cutoff = config_.getCutoff();
	GridData::GridIndex idx_single;
	switch (config_.partition_type) {
	case PartitionType::Becke:     idx_single = GridData::GridIndex::BECKE_WEIGHT;  break;
	case PartitionType::TFVC:      idx_single = GridData::GridIndex::TFVC_WEIGHT;   break;
	case PartitionType::Hirshfeld: idx_single = GridData::GridIndex::HIRSH_WEIGHT;  break;
	case PartitionType::MBIS:      idx_single = GridData::GridIndex::MBIS_WEIGHT;   break;
	case PartitionType::EMBIS:     idx_single = GridData::GridIndex::EMBIS_WEIGHT;  break;
	default:
		std::cout << "GridManager: Unknown partition type for density vectors!" << std::endl;
		exit(1);
		return;
	}

	const int atoms_needing_grids = atom_list.size();
	d1.resize(atoms_needing_grids);
	d2.resize(atoms_needing_grids);
	d3.resize(atoms_needing_grids);
	dens.resize(atoms_needing_grids);
	atom_electrons.assign(atoms_needing_grids, 0.0);

	int accepted_total_points = 0;
	for (int g = 0; g < grid->size(); g++) {
		vec2 &atomic_grid = (*grid)[g];
		const int n_points = (*num_points_per_atom)[g];

		int final_atoms = -1;
		if (needs_helper_grids_) {
			for (int i = 0; i < atom_list.size(); i++) {
				if (atom_list[i] == g) {
					final_atoms = i;
					break;
				}
			}
			if (final_atoms == -1) {
				continue;
			}
		}
		else {
			final_atoms = g;
		}

		dens[final_atoms].resize(n_points);
		d1[final_atoms].resize(n_points);
		d2[final_atoms].resize(n_points);
		d3[final_atoms].resize(n_points);

		const double *w = atomic_grid[idx_single].data();
		double *res = dens[final_atoms].data();

		double *d1_ptr = d1[final_atoms].data();
		double *d2_ptr = d2[final_atoms].data();
		double *d3_ptr = d3[final_atoms].data();
		const double *x = atomic_grid[GridData::GridIndex::X].data();
		const double *y = atomic_grid[GridData::GridIndex::Y].data();
		const double *z = atomic_grid[GridData::GridIndex::Z].data();
		const double x0 = wave.get_atom_coordinate(atom_list[final_atoms], 0);
		const double y0 = wave.get_atom_coordinate(atom_list[final_atoms], 1);
		const double z0 = wave.get_atom_coordinate(atom_list[final_atoms], 2);

		size_t accepted_points = 0;
		double atom_sum = 0.0;
		for (int p = 0; p < n_points; p++) {
			const double rho = density_cube.get_interpolated_value(x[p], y[p], z[p]);
			const double t = rho * w[p];
			const int keep = std::fabs(t) >= cutoff;

			res[accepted_points] = t;
			d1_ptr[accepted_points] = x[p] - x0;
			d2_ptr[accepted_points] = y[p] - y0;
			d3_ptr[accepted_points] = z[p] - z0;
			accepted_points += keep;
			atom_sum += t;
		}

		d1[final_atoms].resize(accepted_points);
		d2[final_atoms].resize(accepted_points);
		d3[final_atoms].resize(accepted_points);
		dens[final_atoms].resize(accepted_points);
		atom_electrons[final_atoms] = atom_sum;
		accepted_total_points += static_cast<int>(accepted_points);
	}

	grid_data_.total_points = accepted_total_points;
}

// Implementation of other methods...

double GridConfiguration::getCutoff() const {
	if (accuracy < 3) return 1e-10;
	else if (accuracy == 3) return 1e-14;
	else return 1e-30;
}

std::string GridConfiguration::getPartitionName() const {
	switch (partition_type) {
	case PartitionType::Hirshfeld: return "Hirshfeld";
	case PartitionType::Becke: return "Becke";
	case PartitionType::TFVC: return "TFVC";
	case PartitionType::MBIS: return "MBIS";
	case PartitionType::EMBIS: return "EMBIS";
	case PartitionType::RI: return "RI";
	default: return "Unknown";
	}
}

void GridData::clear() {
	atomic_grids.clear();
	num_points_per_atom.clear();
	total_points = 0;
}

void GridData::resizeForAtoms(int num_atoms, bool helpers) {
	if (helpers) {
		helper_grids.clear();
		helper_num_points_per_atom.clear();
		helper_grids.resize(num_atoms);
		helper_num_points_per_atom.resize(num_atoms);
		for (int i = 0; i < num_atoms; i++) {
			helper_grids[i].resize(grid_data_size);  // x, y, z, weight, hirsh_w, becke_w, tfvc_w, wfn_density, MBIS_w, EMBIS_w
		}
	}
	else {
		atomic_grids.clear();
		atomic_grids.resize(num_atoms);
		num_points_per_atom.clear();
		num_points_per_atom.resize(num_atoms);
		for (int i = 0; i < num_atoms; i++) {
			atomic_grids[i].resize(grid_data_size);  // x, y, z, weight, hirsh_w, becke_w, tfvc_w, wfn_density, MBIS_w, EMBIS_w
		}
	}
}

ivec GridManager::identifyAtomTypes(const WFN &wave) {
	std::set<int> unique_types;

	for (int i = 0; i < wave.get_ncen(); i++) {
		const int charge = wave.get_atom_charge(i);
		if (charge != 119) {  // Skip dummy atoms
			unique_types.insert(charge);
		}
	}

	return ivec(unique_types.begin(), unique_types.end());
}

void GridManager::printChargeTable(const svec &labels, const WFN &wave, const ivec atom_list, std::ostream &file, const PartitionResults &results) const {
	file << "Table of Charges in electrons\n"
		<< std::setw(10) << "Atom";
	const bool density_schemes = (config_.all_charges || config_.debug) && config_.pbc == 0;
	if (config_.partition_type == PartitionType::Becke || config_.all_charges || config_.debug) file << std::setw(10) << "Becke";
	if (config_.partition_type == PartitionType::Hirshfeld || config_.all_charges || config_.debug) file << std::setw(10) << "Hirshfeld";
	if (config_.partition_type == PartitionType::TFVC || density_schemes) file << std::setw(10) << "TFVC";
	if (config_.partition_type == PartitionType::MBIS || density_schemes) file << std::setw(10) << "MBIS";
	if (config_.partition_type == PartitionType::EMBIS || density_schemes) file << std::setw(10) << "EMBIS";
	file << "\n";

	for (int i = 0; i < atom_list.size(); i++) {
		//Helper grids run over every wfn atom, the others over atom_list
		const int atom_idx = atom_list[i];
		const int r = needs_helper_grids_ ? atom_idx : i;
		file << std::setw(10) << labels[i];

		if (config_.partition_type == PartitionType::Becke || config_.all_charges || config_.debug)
			file << std::fixed << std::setw(10) << std::setprecision(3) << wave.get_atom_charge(atom_idx) - results.atom_charges[0][r];  // Becke
		if (config_.partition_type == PartitionType::Hirshfeld || config_.all_charges || config_.debug)
			file << std::fixed << std::setw(10) << std::setprecision(3) << wave.get_atom_charge(atom_idx) - results.atom_charges[2][r];  // Hirshfeld
		if (config_.partition_type == PartitionType::TFVC || density_schemes)
			file << std::fixed << std::setw(10) << std::setprecision(3) << wave.get_atom_charge(atom_idx) - results.atom_charges[1][r];  // TFVC
		if (config_.partition_type == PartitionType::MBIS || density_schemes)
			file << std::fixed << std::setw(10) << std::setprecision(3) << wave.get_atom_charge(atom_idx) - results.atom_charges[3][r];  // MBIS
		if (config_.partition_type == PartitionType::EMBIS || density_schemes)
			file << std::fixed << std::setw(10) << std::setprecision(3) << wave.get_atom_charge(atom_idx) - results.atom_charges[4][r];  // EMBIS
		file << "\n";
	}

	file << "Total number of electrons:\n";
	if (config_.partition_type == PartitionType::Becke || config_.all_charges || config_.debug)
		file << " Becke:     " << std::fixed << std::setw(10) << std::setprecision(6) << results.overall_charges[0] << "\n";
	if (config_.partition_type == PartitionType::Hirshfeld || config_.all_charges || config_.debug)
		file << " Hirshfeld: " << std::fixed << std::setw(10) << std::setprecision(6) << results.overall_charges[2] << "\n";
	if (config_.partition_type == PartitionType::TFVC || density_schemes)
		file << " TVFC:      " << std::fixed << std::setw(10) << std::setprecision(6) << results.overall_charges[1] << "\n";
	if (config_.partition_type == PartitionType::MBIS || density_schemes)
		file << " MBIS:      " << std::fixed << std::setw(10) << std::setprecision(6) << results.overall_charges[3] << "\n";
	if (config_.partition_type == PartitionType::EMBIS || density_schemes)
		file << " EMBIS:     " << std::fixed << std::setw(10) << std::setprecision(6) << results.overall_charges[4] << std::endl;
}

void GridManager::calculateSphericalDensities(
	const WFN &wave,
	const cell &unit_cell,
	const ivec &atom_list,
	vec2 &single_spherical_density,
	vec2 &combined_spherical_density,
	const std::vector<std::pair<vec, vec>> sig_pop)
{
	ivec complete_type_list;
	const int ncen = wave.get_ncen();

	if (config_.debug) {
		std::cout << "GridManager: Calculating spherical densities..." << std::endl;
	}

	// Calculate radial densities using Thakkar spherical atoms
	if (sig_pop.size() == 0) {
		complete_type_list = identifyAtomTypes(wave);
		lincr_ = make_sphericals<Thakkar>(radial_density_, radial_distances_, radial_second_deriv_, complete_type_list,
			std::cout, sig_pop, config_.debug, 1.005, 1.0E-7, config_.accuracy);
		start_dist_ = 1.0E-7;
	}
	else {
		for (int i = 0; i < ncen; i++)
			complete_type_list.emplace_back(wave.get_atom_charge(i));
		lincr_ = make_sphericals<MBIS_Atom>(radial_density_, radial_distances_, radial_second_deriv_, complete_type_list,
			std::cout, sig_pop, config_.debug, 1.0025, 1.0E-8, config_.accuracy);
		start_dist_ = 1.0E-8;  // MBIS_Atom can have very steep densities near the nucleus, so we need to start closer to zero
	}
	err_checkf(lincr_ != -1000, "error during creations of sphericals", std::cout);

	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids; // Use helper grids if needed

	for (int g = 0; g < grid->size(); g++) {
		const int num_points = needs_helper_grids_ ? grid_data_.helper_num_points_per_atom[g] : grid_data_.num_points_per_atom[g];
		single_spherical_density[g].resize(num_points, 0.0);
		combined_spherical_density[g].resize(num_points, 0.0);
	}

	// Type index and position per atom; -1 = type not found, the atom is skipped
	ivec atom_type(ncen, -1);
	std::vector<d3> atom_pos(ncen);
	for (int atom_idx = 0; atom_idx < ncen; atom_idx++) {
		if (sig_pop.size() == 0) {
			for (int j = 0; j < complete_type_list.size(); j++) {
				if (wave.get_atom_charge(atom_idx) == complete_type_list[j]) {
					atom_type[atom_idx] = j;
					break;
				}
			}
		}
		else {
			atom_type[atom_idx] = atom_idx;
		}
		atom_pos[atom_idx] = wave.get_atom_pos(atom_idx);
	}

	// Point outer, atoms inner in index order: each sum gets the same additions in the same order as with
	// the atoms outer, so the densities are bit-identical, from one parallel region instead of one per atom
	// and grid (2025 for 45 atoms). The per-grid worksharing keeps all threads busy for a few atoms too.
	// Past the last table radius the spline gives 0 and adding 0 changes no sum, so a pair whose squared
	// distance is clearly beyond it skips hypot (three divisions and a root in libstdc++) and the spline.
	// The 1e-12 margin is far above the few ulps between the plain squared sum and hypot on any library
	vec reach2(radial_distances_.size());
	for (size_t t = 0; t < reach2.size(); t++)
		reach2[t] = radial_distances_[t].back() * radial_distances_[t].back() * (1.0 + 1e-12);
	const int ngrids = static_cast<int>(grid->size());
#pragma omp parallel
	for (int g = 0; g < ngrids; g++) {
		const int num_points = needs_helper_grids_ ? grid_data_.helper_num_points_per_atom[g] : grid_data_.num_points_per_atom[g];
		const int comparator = needs_helper_grids_ ? g : atom_list[g];
		const vec &gx = (*grid)[g][GridData::GridIndex::X], &gy = (*grid)[g][GridData::GridIndex::Y], &gz = (*grid)[g][GridData::GridIndex::Z];
		double *single = single_spherical_density[g].data(), *combined = combined_spherical_density[g].data();

#pragma omp for schedule(static) nowait
		for (int p = 0; p < num_points; p++) {
			double s = single[p], c = combined[p];
			for (int atom_idx = 0; atom_idx < ncen; atom_idx++) {
				const int type_idx = atom_type[atom_idx];
				if (type_idx == -1)
					continue;
				const double dx = gx[p] - atom_pos[atom_idx][0], dy = gy[p] - atom_pos[atom_idx][1], dz = gz[p] - atom_pos[atom_idx][2];
				if (dx * dx + dy * dy + dz * dz > reach2[type_idx])
					continue;
				const double density = cubic_spline_interpolate_spherical_density(
					radial_density_[type_idx],
					radial_distances_[type_idx],
					radial_second_deriv_[type_idx],
					std::hypot(dx, dy, dz),
					lincr_,
					start_dist_);

				if (atom_idx == comparator)
					s += density;
				c += density;
			}
			single[p] = s;
			combined[p] = c;
		}
	}

	// Add PBC contributions if enabled
	if (config_.pbc != 0) [[unlikely]] {
		if (config_.debug) {
			std::cout << "GridManager: Adding PBC contributions (pbc=" << config_.pbc << ")" << std::endl;
		}

		for (int pbc_x = -config_.pbc; pbc_x <= config_.pbc; pbc_x++) {
			for (int pbc_y = -config_.pbc; pbc_y <= config_.pbc; pbc_y++) {
				for (int pbc_z = -config_.pbc; pbc_z <= config_.pbc; pbc_z++) {
					// Skip the original unit cell (already processed above)
					if (pbc_x == 0 && pbc_y == 0 && pbc_z == 0) continue;

					// For each atom in the original unit cell
					for (int atom_idx = 0; atom_idx < wave.get_ncen(); atom_idx++) {
						const int type_idx = atom_type[atom_idx];
						if (type_idx == -1) continue;

						// Calculate PBC image coordinates
						const d3 a = { wave.get_atom_coordinate(atom_idx, 0) +
							pbc_x * unit_cell.get_cm(0, 0) +
							pbc_y * unit_cell.get_cm(1, 0) +
							pbc_z * unit_cell.get_cm(2, 0),
						  wave.get_atom_coordinate(atom_idx, 1) +
							pbc_x * unit_cell.get_cm(0, 1) +
							pbc_y * unit_cell.get_cm(1, 1) +
							pbc_z * unit_cell.get_cm(2, 1),
						  wave.get_atom_coordinate(atom_idx, 2) +
							pbc_x * unit_cell.get_cm(0, 2) +
							pbc_y * unit_cell.get_cm(1, 2) +
							pbc_z * unit_cell.get_cm(2, 2) };

						// Add contributions to all grids
						for (int g = 0; g < ngrids; g++) {
							const int num_points = needs_helper_grids_ ? grid_data_.helper_num_points_per_atom[g] : grid_data_.num_points_per_atom[g];

#pragma omp parallel for
							for (int p = 0; p < num_points; p++) {
								const d3 g_pos = { (*grid)[g][0][p],
								 (*grid)[g][1][p],
								 (*grid)[g][2][p] };

								const double dist = array_length(g_pos, a);

								// Use the SAME interpolation function
								const double density = cubic_spline_interpolate_spherical_density(
									radial_density_[type_idx],
									radial_distances_[type_idx],
									radial_second_deriv_[type_idx],
									dist,
									lincr_,
									start_dist_);

								// Only add to total density for PBC (not to atom-specific density)
								combined_spherical_density[g][p] += density;
							}
						}
					}
				}
			}
		}
	}
}

void GridManager::calculateHirshfeldWeights(const WFN &wave, const cell &unit_cell, const ivec &atom_list) {
	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids; // Use helper grids if needed
	ivec *num_points = needs_helper_grids_ ? &grid_data_.helper_num_points_per_atom : &grid_data_.num_points_per_atom; // Use helper grids if needed
	const int s = grid->size();
	vec2 single_spherical_density(s), combined_spherical_density(s);
	calculateSphericalDensities(wave, unit_cell, atom_list, single_spherical_density, combined_spherical_density);

	if (config_.debug) {
		std::cout << "GridManager: Spherical densities calculated, calculating Hirshfeld weights..." << std::endl;
	}
	//Calculate hirshfeld weights
	for (int g = 0; g < s; g++) {
		const double *combined_ptr = combined_spherical_density[g].data();
		const double *single_ptr = single_spherical_density[g].data();
		vec2 &atom_grid = (*grid)[g];
		for (int p = 0; p < (*num_points)[g]; p++) {
			atom_grid[GridData::GridIndex::HIRSH_WEIGHT][p] =
				(combined_ptr[p] != 0.0) ? (atom_grid[GridData::GridIndex::WEIGHT][p] * (single_ptr[p] / combined_ptr[p])) : 0.0;
		}
	}
}

//the MBIS/EMBIS iteration lines; NoSpherA2.log keeps the summary, -v puts them back there
static void open_mbis_trace(std::ofstream &t)
{
	static std::atomic<unsigned> started{0};
	t.open("NoSpherA2_MBIS.log", constants::first_this_run(started) ? std::ios::trunc : std::ios::app);
}

std::vector<std::pair<vec, vec>> GridManager::calculateMBISWeights(const WFN &wave, const cell &unit_cell, const ivec &atom_list, const bvec &needs_grid, std::ostream &file, const bool weights) {
	if (!non_spherical_densities_calculated_ && !config_.no_density_eval) {
		calculateNonSphericalDensities(wave, unit_cell);
		addTimingPoint("WFN evaluation on grid");
	}
	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids; // Use helper grids if needed
	ivec *num_points = needs_helper_grids_ ? &grid_data_.helper_num_points_per_atom : &grid_data_.num_points_per_atom; // Use helper grids if needed
	std::ofstream trace;
	if (!config_.debug) open_mbis_trace(trace);
	std::vector<std::pair<vec, vec>> sig_pop = make_MBIS_vectors(wave, *grid, *num_points, config_.debug, file, {}, 1e-5, nullptr, 1, &trace);
	if (!weights) return sig_pop;
	const int s = grid->size();
	vec2 single_spherical_density(s), combined_spherical_density(s);
	calculateSphericalDensities(wave, unit_cell, atom_list, single_spherical_density, combined_spherical_density, sig_pop);

	if (config_.debug) {
		std::cout << "GridManager: Spherical densities calculated, calculating MBIS weights..." << std::endl;
	}
	//Calculate MBIS weights
#pragma omp parallel for
	for (int g = 0; g < s; g++) {
		const double *combined_ptr = combined_spherical_density[g].data();
		const double *single_ptr = single_spherical_density[g].data();
		vec2 &atom_grid = (*grid)[g];
		for (int p = 0; p < (*num_points)[g]; p++) {
			atom_grid[GridData::GridIndex::MBIS_WEIGHT][p] =
				(combined_ptr[p] != 0.0) ? (atom_grid[GridData::GridIndex::WEIGHT][p] * (single_ptr[p] / combined_ptr[p])) : 0.0;
		}
	}
	return sig_pop;
}

void GridManager::calculateEMBISWeights(const WFN &wave, const cell &unit_cell, const ivec &atom_list, const std::vector<std::pair<vec, vec>> &MBIS_weights, const bvec &needs_grid, std::ostream &file) {
	if (!non_spherical_densities_calculated_ && !config_.no_density_eval) {
		calculateNonSphericalDensities(wave, unit_cell);
		addTimingPoint("WFN evaluation on grid");
	}
	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids : &grid_data_.atomic_grids; // Use helper grids if needed
	ivec *num_points = needs_helper_grids_ ? &grid_data_.helper_num_points_per_atom : &grid_data_.num_points_per_atom; // Use helper grids if needed
	const int s = grid->size(), ncen = wave.get_ncen();
	std::ofstream trace;
	if (!config_.debug) open_mbis_trace(trace);
	const std::vector<std::pair<vec2, vec>> sig_pop = make_EMBIS_tensors(wave, *grid, *num_points, config_.debug, MBIS_weights, file, {}, 1e-5, nullptr, 1, &trace);
	//rho_0 of the fit: a shell is zero past g^2 = 42^2, so an atom drops out of a block lying beyond 42 / sqrt(lambda_min) of all its shells
	ivec soff(ncen + 1, 0), blk;
	vec spf, reach2(ncen, 0.0), xyz(3 * ncen);
	for (int a = 0; a < ncen; a++) {
		const d3 pos = wave.get_atom_pos(a);
		xyz[3 * a] = pos[0], xyz[3 * a + 1] = pos[1], xyz[3 * a + 2] = pos[2];
		soff[a + 1] = soff[a] + constants::MBIS_function[wave.get_atom_charge(a)];
		for (int m = 0; m < soff[a + 1] - soff[a]; m++) {
			const double *A = sig_pop[a].first[m].data();
			spf.push_back(sig_pop[a].second[m] * constants::INV_EIGHT_PI * sqrt(A[0] * A[3] * A[5] - A[0] * A[4] * A[4] - A[3] * A[2] * A[2] - A[5] * A[1] * A[1] + 2 * A[1] * A[2] * A[4]));
			if (std::abs(spf.back()) < constants::cutoff)
				continue;
			Eigen::Matrix3d M;
			M << A[0], A[1], A[2], A[1], A[3], A[4], A[2], A[4], A[5];
			const double l = Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d>(M, Eigen::EigenvaluesOnly).eigenvalues()(0);
			reach2[a] = std::max(reach2[a], l > 0.0 ? 1764.0 / l : DBL_MAX);
		}
	}
	for (int g = 0; g < s; g++)
		for (int p0 = 0; p0 < (*num_points)[g]; p0 += 256)
			blk.push_back(g), blk.push_back(p0);
	//each point sums its atoms in index order inside one block, so the weights do not depend on the thread count
#pragma omp parallel
	{
		vec c7(1536), g2(256), ex(256), sg(256), c(256);
#pragma omp for schedule(dynamic)
		for (int b = 0; b < (int)blk.size() / 2; b++) {
			const int g = blk[2 * b], p0 = blk[2 * b + 1], np = std::min(p0 + 256, (*num_points)[g]) - p0, comparator = needs_helper_grids_ ? g : atom_list[g];
			vec2 &ag = (*grid)[g];
			const double *gx = ag[GridData::GridIndex::X].data() + p0, *gy = ag[GridData::GridIndex::Y].data() + p0, *gz = ag[GridData::GridIndex::Z].data() + p0, *w = ag[GridData::GridIndex::WEIGHT].data() + p0;
			double *e = ag[GridData::GridIndex::EMBIS_WEIGHT].data() + p0;
			std::fill(sg.begin(), sg.end(), 0.0);
			std::fill(c.begin(), c.end(), 0.0);
			for (int a = 0; a < ncen; a++) {
				const double ax = xyz[3 * a], ay = xyz[3 * a + 1], az = xyz[3 * a + 2];
				double dmin = DBL_MAX;
#pragma omp simd reduction(min : dmin)
				for (int p = 0; p < np; p++)
					dmin = std::min(dmin, (gx[p] - ax) * (gx[p] - ax) + (gy[p] - ay) * (gy[p] - ay) + (gz[p] - az) * (gz[p] - az));
				if (dmin > reach2[a])
					continue;
#pragma omp simd
				for (int p = 0; p < np; p++) {
					const double x = gx[p] - ax, y = gy[p] - ay, z = gz[p] - az;
					c7[p] = x * x, c7[256 + p] = x * y, c7[512 + p] = x * z;
					c7[768 + p] = y * y, c7[1024 + p] = y * z, c7[1280 + p] = z * z;
				}
				for (int m = soff[a]; m < soff[a + 1]; m++) {
					const double dp = spf[m], *A = sig_pop[a].first[m - soff[a]].data();
					if (std::abs(dp) < constants::cutoff)
						continue;
#pragma omp simd
					for (int p = 0; p < np; p++) {
						g2[p] = A[0] * c7[p] + A[3] * c7[768 + p] + A[5] * c7[1280 + p] + 2 * (A[1] * c7[256 + p] + A[2] * c7[512 + p] + A[4] * c7[1024 + p]);
						ex[p] = exp_kernel(-sqrt(std::min(g2[p], 1849.0)));
					}
#pragma omp simd
					for (int p = 0; p < np; p++) {
						ex[p] = g2[p] > 1764.0 ? 0.0 : dp * ex[p];
						c[p] += ex[p];
					}
					if (a == comparator) {
#pragma omp simd
						for (int p = 0; p < np; p++)
							sg[p] += ex[p];
					}
				}
			}
			for (int p = 0; p < np; p++)
				e[p] = c[p] != 0.0 ? w[p] * (sg[p] / c[p]) : 0.0;
		}
	}
}

void GridManager::calculateNonSphericalDensities(const WFN &wave, const cell &unit_cell) {
	using namespace std;

	if (config_.debug) {
		std::cout << "GridManager: Calculating non-spherical densities..." << std::endl;
	}
	const bool helper = needs_helper_grids_;

	const int *points = helper ? grid_data_.helper_num_points_per_atom.data() : grid_data_.num_points_per_atom.data();
	vec2 *grids = helper ? grid_data_.helper_grids.data() : grid_data_.atomic_grids.data();
	const int n_grids = helper ? grid_data_.helper_grids.size() : grid_data_.atomic_grids.size();
	const DensityBatch density = density_ ? density_ : density_batch(wave);
	vec X, Y, Z, R;
	for (int g = 0; g < n_grids; g++) {
		X.insert(X.end(), grids[g][GridData::GridIndex::X].begin(), grids[g][GridData::GridIndex::X].begin() + points[g]);
		Y.insert(Y.end(), grids[g][GridData::GridIndex::Y].begin(), grids[g][GridData::GridIndex::Y].begin() + points[g]);
		Z.insert(Z.end(), grids[g][GridData::GridIndex::Z].begin(), grids[g][GridData::GridIndex::Z].begin() + points[g]);
	}
	R.resize(X.size());
	density((int)X.size(), X.data(), Y.data(), Z.data(), R.data());
	size_t o = 0;
	for (int g = 0; g < n_grids; g++) {
		std::copy_n(R.data() + o, points[g], grids[g][GridData::GridIndex::WFN_DENSITY].data());
		o += points[g];
	}
	non_spherical_densities_calculated_ = true;
}

void GridManager::sortGridSpatially() {
	vec3 &grids = needs_helper_grids_ ? grid_data_.helper_grids : grid_data_.atomic_grids;
	const ivec &n = needs_helper_grids_ ? grid_data_.helper_num_points_per_atom : grid_data_.num_points_per_atom;
#pragma omp parallel for schedule(dynamic)
	for (int g = 0; g < (int)grids.size(); g++) {
		vec2 &grid = grids[g];
		const ivec perm = morton_order(n[g], grid[GridData::X].data(), grid[GridData::Y].data(), grid[GridData::Z].data());
		vec t(n[g]);
		for (int c = 0; c < grid_data_.grid_data_size; c++) {
			if ((int)grid[c].size() < n[g]) continue;
			for (int p = 0; p < n[g]; p++) t[p] = grid[c][perm[p]];
			std::copy(t.begin(), t.end(), grid[c].begin());
		}
		if (g < (int)grid_pidx_.size() && (int)grid_pidx_[g].size() == n[g]) {
			ivec q(n[g]);
			for (int p = 0; p < n[g]; p++) q[p] = grid_pidx_[g][perm[p]];
			grid_pidx_[g].swap(q);
		}
	}
}

void GridManager::calculateNonSphericalg(const WFN &wave, const cell &unit_cell) {
	using namespace std;

	if (config_.debug) {
		std::cout << "GridManager: Calculating non-spherical g values..." << std::endl;
	}
	const bool helper = needs_helper_grids_;

	const int *points = helper ? grid_data_.helper_num_points_per_atom.data() : grid_data_.num_points_per_atom.data();
	vec2 *grids = helper ? grid_data_.helper_grids.data() : grid_data_.atomic_grids.data();
	const int n_grids = helper ? grid_data_.helper_grids.size() : grid_data_.atomic_grids.size();

#pragma omp parallel
	{
		vec2 d_temp(wave.get_ncen());
		for (int i = 0; i < wave.get_ncen(); i++)
		{
			d_temp[i].resize(16, 0.0);
		}
		vec phi_temp(wave.get_nmo(true), 0.0);

		for (int g = 0; g < n_grids; g++) {
			const int num_points = points[g];
			vec2 &atom_grid = grids[g];
			const double *x_ptr = atom_grid[GridData::GridIndex::X].data();
			const double *y_ptr = atom_grid[GridData::GridIndex::Y].data();
			const double *z_ptr = atom_grid[GridData::GridIndex::Z].data();
			double *densy_ptr = atom_grid[GridData::GridIndex::g_DENSITY].data();
#pragma omp for schedule(dynamic, 4)
			for (int p = 0; p < num_points; p++) {
				// Calculate WFN density at this point
				densy_ptr[p] = wave.compute_g_cartesian({ x_ptr[p], y_ptr[p], z_ptr[p] }, d_temp, phi_temp);
			}
		}
	}
	non_spherical_densities_calculated_ = true;
}


vec GridManager::evaluateFunctionOnGrid(const vec2 &grid_points, std::function<double(double, double, double)> func) const {
	const long long int num_points = grid_points[0].size();
	vec results(num_points);
#pragma omp parallel for
	for (long long int p = 0; p < num_points; p++) {
		results[p] = func(grid_points[GridData::GridIndex::X][p], grid_points[GridData::GridIndex::Y][p], grid_points[GridData::GridIndex::Z][p]) * grid_points[GridData::GridIndex::WEIGHT][p];
	}

	return results;
}

void GridManager::pruneGrid() {
	if (config_.debug) {
		std::cout << "GridManager: Pruning grid..." << std::endl;
	}

	const double cut0 = config_.getCutoff();
	const int original_size = grid_data_.total_points;

	//Choose grids to consider for pruning
	GridData::GridIndex weight_index;
	switch (config_.partition_type) {
	case PartitionType::Becke:      weight_index = GridData::GridIndex::BECKE_WEIGHT;  break;
	case PartitionType::TFVC:       weight_index = GridData::GridIndex::TFVC_WEIGHT;   break;
	case PartitionType::Hirshfeld:  weight_index = GridData::GridIndex::HIRSH_WEIGHT;  break;
	case PartitionType::MBIS:       weight_index = GridData::GridIndex::MBIS_WEIGHT;   break;
	case PartitionType::EMBIS:      weight_index = GridData::GridIndex::EMBIS_WEIGHT;  break;
	default:                        weight_index = GridData::GridIndex::BECKE_WEIGHT;  break;
	}

	vec3 *grid = needs_helper_grids_ ? &grid_data_.helper_grids
		: &grid_data_.atomic_grids; // Use helper grids if needed

	ivec *num_points = needs_helper_grids_ ? &grid_data_.helper_num_points_per_atom
		: &grid_data_.num_points_per_atom; // Use helper grids if needed

	const int s = grid->size();

	bvec2 point_is_kept(s);
	ivec pruned_num_points(s);

	// Parallelize safely: each g writes a distinct element.
#pragma omp parallel for
	for (int g = 0; g < s; g++) {
		point_is_kept[g].resize((*num_points)[g], false);
		bvec &kept_local = point_is_kept[g]; // For easier access in lambda;

		const int n = (*num_points)[g];
		int p;
		const auto &_grid = (*grid)[g];
		//The weight alone is no bound on rho*w: next to a nucleus rho reaches ~Z^3
		const double z = atom_type_list_[grid_proto_[g]];
		const double cutoff = cut0 / std::max(1.0, z * z * z);
		if (config_.debug || config_.all_charges) {
			const double *w_Becke = _grid[GridData::GridIndex::BECKE_WEIGHT].data();
			const double *w_TFVC = _grid[GridData::GridIndex::TFVC_WEIGHT].data();
			const double *w_Hirsh = _grid[GridData::GridIndex::HIRSH_WEIGHT].data();
			const double *w_MBIS = _grid[GridData::GridIndex::MBIS_WEIGHT].data();
			const double *w_EMBIS = _grid[GridData::GridIndex::EMBIS_WEIGHT].data();
			for (p = 0; p < n; p++) {
				// OR-reduce comparisons; branchless.
				bool keep = fabs(w_Becke[p]) > cutoff;
				keep |= fabs(w_TFVC[p]) > cutoff;
				keep |= fabs(w_Hirsh[p]) > cutoff;
				keep |= fabs(w_MBIS[p]) > cutoff;
				keep |= fabs(w_EMBIS[p]) > cutoff;

				kept_local[p] = keep;
			}
		}
		else {
			const double *weights = _grid[weight_index].data();
			for (p = 0; p < n; p++) {
				kept_local[p] = (fabs(weights[p]) > cutoff);//keep;
			}
		}
		pruned_num_points[g] = std::count(kept_local.begin(), kept_local.end(), true);
	}

	// Create pruned grids
	vec3 pruned_atomic_grids(s);
#pragma omp parallel for
	for (int g = 0; g < s; g++) {
		pruned_atomic_grids[g].resize(grid_data_.grid_data_size);
		for (int coord = 0; coord < grid_data_.grid_data_size; coord++) {
			pruned_atomic_grids[g][coord].resize(pruned_num_points[g]);
		}
		const bvec &kept_local = point_is_kept[g];

		const vec2 &source = (*grid)[g];
		vec2 &dest = pruned_atomic_grids[g];

		int reduced_point = 0;
		ivec *pidx = g < (int)grid_pidx_.size() && (int)grid_pidx_[g].size() == (*num_points)[g] ? &grid_pidx_[g] : nullptr;
		for (int p = 0; p < (*num_points)[g]; p++) {
			if (!kept_local[p]) continue;
			if (pidx) (*pidx)[reduced_point] = (*pidx)[p];

			dest[GridData::GridIndex::X][reduced_point] = source[GridData::GridIndex::X][p];
			dest[GridData::GridIndex::Y][reduced_point] = source[GridData::GridIndex::Y][p];
			dest[GridData::GridIndex::Z][reduced_point] = source[GridData::GridIndex::Z][p];
			dest[GridData::GridIndex::WEIGHT][reduced_point] = source[GridData::GridIndex::WEIGHT][p];
			dest[GridData::GridIndex::WFN_DENSITY][reduced_point] = source[GridData::GridIndex::WFN_DENSITY][p];
			dest[GridData::GridIndex::HIRSH_WEIGHT][reduced_point] = source[GridData::GridIndex::HIRSH_WEIGHT][p];
			dest[GridData::GridIndex::BECKE_WEIGHT][reduced_point] = source[GridData::GridIndex::BECKE_WEIGHT][p];
			dest[GridData::GridIndex::TFVC_WEIGHT][reduced_point] = source[GridData::GridIndex::TFVC_WEIGHT][p];
			dest[GridData::GridIndex::MBIS_WEIGHT][reduced_point] = source[GridData::GridIndex::MBIS_WEIGHT][p];
			dest[GridData::GridIndex::EMBIS_WEIGHT][reduced_point] = source[GridData::GridIndex::EMBIS_WEIGHT][p];

			reduced_point++;
		}
		if (pidx) pidx->resize(reduced_point);
	}

	// Update grid data
	if (needs_helper_grids_) {
		grid_data_.helper_grids = std::move(pruned_atomic_grids);
		grid_data_.helper_num_points_per_atom = std::move(pruned_num_points);
		grid_data_.total_points = std::accumulate(grid_data_.helper_num_points_per_atom.begin(),
			grid_data_.helper_num_points_per_atom.end(), 0);
	}
	else {
		grid_data_.atomic_grids = std::move(pruned_atomic_grids);
		grid_data_.num_points_per_atom = std::move(pruned_num_points);
		grid_data_.total_points = std::accumulate(grid_data_.num_points_per_atom.begin(),
			grid_data_.num_points_per_atom.end(), 0);
	}

	std::cout << "GridManager: Grid pruned from " << original_size << " to " << grid_data_.total_points << " points ("
		<< std::defaultfloat << (100.0 * grid_data_.total_points / original_size) << "%)" << std::endl;
}

bvec GridManager::determineAtomsNeedingGrids(const WFN &wave, const ivec &asym_atom_list) {
	bvec needs_grid(wave.get_ncen(), false);

	// Mark atoms in the asymmetric unit list as needing grids
	for (int atom_idx : asym_atom_list) {
		if (atom_idx >= 0 && atom_idx < wave.get_ncen()) {
			// Skip dummy atoms (charge 119)
			if (wave.get_atom_charge(atom_idx) != 119) {
				needs_grid[atom_idx] = true;
			}
		}
	}

	return needs_grid;
}

void  GridManager::writeSimpleGrid(const std::filesystem::path &filename, const vec2 &grid_points, std::vector<std::pair<std::string, vec>> data) const {
	for (auto &[label, vals] : data) {
		err_checkf(grid_points[0].size() == vals.size(), "Size mismatch between given data and expected lengh", std::cout);
	}

	std::ofstream file(filename);
	if (grid_points.size() == 3) file << "# X\tY\tZ\t";
	else if (grid_points.size() == 2) file << "# X\tY\t";
	else if (grid_points.size() == 1) file << "# X\t";
	for (auto &[label, vals] : data) {
		file << label << "\t";
	}
	file << "\n";

	for (int p = 0; p < grid_points[0].size(); p++) {
		for (int i = 0; i < grid_points.size(); i++) {
			file << std::fixed << std::setprecision(3) << grid_points[i][p] << "\t";
		}
		for (auto &[label, vals] : data) {
			file << std::scientific << std::setprecision(10) << vals[p] << "\t";
		}
		file << "\n";
	}
}
