#include "pch.h"
#include "integrator.h"
#include "libCintMain.h"
#undef I // I had to include complex.h, so I have to undefine I for it to work in Linux.
#include "nos_math.h"
#include "GridManager.h"
#include "basis_set.h"
#include "SALTED_utilities.h"
#include "aux_density.h"
#include "nao.h"
#include "citations.h"
#include "tuning.h"
#include <occ/disp/d4.h>
#include <occ/interaction/polarization.h>


vec einsum_ijk_ij_p(const dMatrix3& v1, const dMatrix2& v2)
{
	const int I = (int)v1.extent(0);
	const int J = (int)v1.extent(1);
	const int P = (int)v1.extent(2);
	// Initialize the result vector
	vec rho(P, 0.0);

	// Perform the summation
	for (int p = 0; p < P; p++)
	{
		for (int i = 0; i < I; i++)
		{
			for (int j = 0; j < J; j++)
			{
				rho[p] += v1(i, j, p) * v2(i, j);
			}
		}
	}
	return rho;
}

// Reorder p-Orbitals to the SALTED convention of:
//  L = 1 components following the - 1, 0, +1 convention
// Meaning for every p-Orbital we swap the first and last component
vec reorder_p(vec coefs_in, WFN aux_basis)
{
	vec coefs_out = coefs_in;
	int coef_idx = 0;
	for (int atm_idx = 0; atm_idx < aux_basis.get_ncen(); atm_idx++)
	{
		for (int shell = 0; shell < aux_basis.get_atom_shell_count(atm_idx); shell++)
		{
			int type = aux_basis.get_shell_type(atm_idx, shell); // Guessing only NoSpherA2 basis sets are used! l starts at 0!!!!!
			if (type != 1)
			{
				coef_idx += 2 * type + 1;
				continue;
			}
			coefs_out[coef_idx] = coefs_in[coef_idx + 1];
			coefs_out[coef_idx + 1] = coefs_in[coef_idx + 2];
			coefs_out[coef_idx + 2] = coefs_in[coef_idx];
			coef_idx += 3;
		}
	}

	return coefs_out;
}


static inline int lm_index(const int l, const int m)
{
	return l * l + l + m;
}

static const char* charge_scheme_name(const DensityFitting::CHARGE_SCHEME scheme)
{
	switch (scheme) {
	case DensityFitting::CHARGE_SCHEME::NUCLEAR:             return "Nuclear";
	case DensityFitting::CHARGE_SCHEME::MULLIKEN:            return "Mulliken";
	case DensityFitting::CHARGE_SCHEME::SANDERSON_ESTIMATE: return "Sanderson";
	case DensityFitting::CHARGE_SCHEME::TFVC:                return "TFVC";
	case DensityFitting::CHARGE_SCHEME::HIRSHFELD:           return "Hirshfeld";
	case DensityFitting::CHARGE_SCHEME::MBIS:                return "MBIS";
	case DensityFitting::CHARGE_SCHEME::EMBIS:               return "EMBIS";
	}
	return "Unknown";
}

static bool is_grid_partition_scheme(const DensityFitting::CHARGE_SCHEME scheme)
{
	return scheme == DensityFitting::CHARGE_SCHEME::TFVC
		|| scheme == DensityFitting::CHARGE_SCHEME::HIRSHFELD
		|| scheme == DensityFitting::CHARGE_SCHEME::MBIS
		|| scheme == DensityFitting::CHARGE_SCHEME::EMBIS;
}

static bool is_population_only_scheme(const DensityFitting::CHARGE_SCHEME scheme)
{
	return scheme == DensityFitting::CHARGE_SCHEME::NUCLEAR
		|| scheme == DensityFitting::CHARGE_SCHEME::MULLIKEN
		|| scheme == DensityFitting::CHARGE_SCHEME::SANDERSON_ESTIMATE;
}

static PartitionType scheme_partition(const DensityFitting::CHARGE_SCHEME scheme)
{
	switch (scheme) {
	case DensityFitting::CHARGE_SCHEME::TFVC:      return PartitionType::TFVC;
	case DensityFitting::CHARGE_SCHEME::HIRSHFELD: return PartitionType::Hirshfeld;
	case DensityFitting::CHARGE_SCHEME::MBIS:      return PartitionType::MBIS;
	case DensityFitting::CHARGE_SCHEME::EMBIS:     return PartitionType::EMBIS;
	default:
		err_not_impl_f(
			"Only TFVC, Hirshfeld, MBIS and EMBIS partition the density on a grid",
			std::cout);
	}
	return PartitionType::Hirshfeld;
}

//Appends the atoms of aux to w with their basis functions as primitives, which is what the grid generator reads
static void append_as_primitives(WFN& w, const WFN& aux)
{
	const int wfn_type[6] = { 1, 2, 5, 11, 21, 36 };
	for (int a = 0; a < aux.get_ncen(); a++) {
		const atom& A = aux.get_atom(a);
		w.push_back_atom(A);
		for (int b = 0; b < (int)A.get_basis_set_size(); b++)
			w.add_exp(w.get_ncen(), wfn_type[std::min(A.get_basis_set_type(b), 5)], A.get_basis_set_exponent(b));
	}
}

//An aux WFN carries its basis on the atoms and no primitives or orbitals: the grid is sized from the basis and the
//density comes from the source set on grid_manager (the fitted density itself); without one no density is evaluated,
//which serves Becke and Hirshfeld weights only
static WFN setup_partition_grid(
	const WFN& wavy,
	const DensityFitting::CHARGE_SCHEME scheme,
	GridManager& grid_manager)
{
	GridConfiguration config;
	//-tune NOS_RI_GRID_ACC=n: accuracy of the partition grid behind the RI restraints
	if (tuning("NOS_RI_GRID_ACC"))
		config.accuracy = std::atoi(tuning("NOS_RI_GRID_ACC"));
	config.partition_type = scheme_partition(scheme);
	config.pbc = 0;
	config.debug = false;
	config.no_density_eval = wavy.get_nex() == 0 && !grid_manager.hasDensitySource();
	grid_manager.setConfiguration(config);

	ivec atom_list(wavy.get_ncen());
	for (int a = 0; a < wavy.get_ncen(); ++a)
		atom_list[a] = a;

	WFN temp = wavy;
	if (wavy.get_nex() == 0) {
		err_checkf(!config.no_density_eval || config.partition_type == PartitionType::Becke || config.partition_type == PartitionType::Hirshfeld,
			"Partitioning a fitted density by " + config.getPartitionName() + " needs the density itself or the orbital wavefunction", std::cout);
		temp = WFN(e_origin::NOT_YET_DEFINED);
		append_as_primitives(temp, wavy);
	}
	temp.delete_unoccupied_MOs();
	grid_manager.setup3DGridsForMolecule(temp, atom_list);
	return temp;
}

//with a cache the GridManager is the cached one, which keeps its grid and weights while the atoms stay the same
static GridManager& partition_grid(DensityFitting::PartitionCache* cache, GridManager& local)
{
	if (!cache)
		return local;
	if (!cache->grid)
		cache->grid = std::make_shared<GridManager>();
	return *cache->grid;
}

vec2 DensityFitting::calculate_expected_multipoles(
	const WFN& wavy,
	const CHARGE_SCHEME& scheme,
	const int lmax,
	PartitionCache* cache)
{
	GridManager local;
	GridManager& grid_manager = partition_grid(cache, local);
	const WFN temp = setup_partition_grid(wavy, scheme, grid_manager);
	return grid_manager.calculatePartitionedMultipoles(temp, lmax);
}

// row[a] * c is the population of the auxiliary functions on atom a; also builds the exact total-electron constraint.
static vec2 atomic_population_rows(
	const aux_density_table& t)
{
	vec2 rows(
		t.n_at,
		vec(t.n_coef, 0.0)
	);

	for (int a = 0; a < t.n_at; ++a)
	{
		for (int s = t.sh_start[a];
			s < t.sh_start[a + 1];
			++s)
		{
			if (t.sh_l[s] != 0)
				continue;

			// s shell has exactly one angular coefficient
			rows[a][t.coef_off[s]] =
				t.shell_population_integral(s);
		}
	}

	return rows;
}

// [atom][l,m] rows for analytic multipoles; l=0 is the atomic population divided by sqrt(4 pi).
static vec2 analytic_multipole_rows(
	const aux_density_table& t,
	const int lmax)
{
	const int n_mom = (lmax + 1) * (lmax + 1);

	vec2 rows(static_cast<vec::size_type>(t.n_at) * static_cast<vec::size_type>(n_mom), vec(t.n_coef, 0.0));

	for (int a = 0; a < t.n_at; ++a)
	{
		for (int s = t.sh_start[a];s < t.sh_start[a + 1]; ++s)
		{
			const int l = t.sh_l[s];

			if (l > lmax)
				continue;

			const double I_l =
				t.shell_radial_moment(s);

			for (int m = -l; m <= l; ++m)
			{
				const int k =
					lm_index(l, m);

				const int coef =
					t.coef_off[s] + l + m;

				rows[a * n_mom + k][coef] += I_l;
			}
		}
	}

	return rows;
}

void DensityFitting::partition_rows_on_grid(const aux_density_table& t, const int np, const double* x, const double* y, const double* z, const double* w, const double* centre, const int lmax, vec2& rows, const int row0, const int lmin)
{
	const int n_mom = (lmax + 1) * (lmax + 1);
	vec Y(n_mom), val(t.n_coef);
	ivec idx(t.n_coef);
	//NOSPHERA2_RI_ROWS_NOCUT evaluates every shell, the reference the equivalence test compares against
	const bool cut = static_cast<int>(t.sh_r2.size()) == t.n_sh && tuning("NOSPHERA2_RI_ROWS_NOCUT") == nullptr;
	for (int p = 0; p < np; p++) {
		if (w[p] == 0.0) continue;
		double d[3] = { x[p] - centre[0], y[p] - centre[1], z[p] - centre[2] };
		const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
		if (r > 0.0)
			for (int i = 0; i < 3; i++) d[i] /= r;
		double rl = w[p] * std::pow(r, lmin);
		for (int l = lmin; l <= lmax; l++) {
			for (int m = -l; m <= l; m++) Y[l * l + l + m] = rl * constants::spherical_harmonic(l, m, d);
			rl *= r;
		}
		int n = 0;
		for (int b = 0; b < t.n_at; b++) {
			const double dx = x[p] - t.cx[b], dy = y[p] - t.cy[b], dz = z[p] - t.cz[b], r2 = dx * dx + dy * dy + dz * dz;
			if (r2 > t.r2_max[b]) continue;
			const double rb = std::sqrt(r2);
			const double u[3] = { rb > 0.0 ? dx / rb : 0.0, rb > 0.0 ? dy / rb : 0.0, rb > 0.0 ? dz / rb : 0.0 };
			for (int s = t.sh_start[b]; s < t.sh_start[b + 1]; s++) {
				//sh_r2: beyond it |r^l R| < 5e-11 for certain, so the 1e-10 test below would skip the shell as well
				if (cut && r2 > t.sh_r2[s]) continue;
				const int l = t.sh_l[s];
				double radial = 0.0, rbl = 1.0;
				for (int q = t.pr_start[s]; q < t.pr_start[s + 1]; q++) radial += std::exp(-t.pr_exp[q] * r2) * t.pr_norm[q];
				for (int i = 0; i < l; i++) rbl *= rb;
				radial *= rbl;
				if (std::abs(radial) < 1E-10) continue;
				for (int m = -l; m <= l; m++) {
					idx[n] = t.coef_off[s] + l + m;
					val[n++] = radial * constants::spherical_harmonic(l, m, u);
				}
			}
		}
		for (int k = lmin * lmin; k < n_mom; k++) {
			double* row = rows[row0 + k].data();
			const double yk = Y[k];
			for (int i = 0; i < n; i++) row[idx[i]] += yk * val[i];
		}
	}
}

struct partition_multipole_data
{
	vec2 targets;
	vec2 rows;
};

//partition_multipole_rows on a grid already set up on grid_manager
static vec2 partition_rows(
	const WFN& wavy,
	const aux_density_table& table,
	GridManager& grid_manager,
	const int lmax,
	const int lmin = 0)
{
	err_checkf(
		lmax >= 0 && lmax <= 8,
		"Partition restraints are implemented for 0 <= l <= 8",
		std::cout);

	const int n_atoms = wavy.get_ncen();
	const int n_mom = (lmax + 1) * (lmax + 1);
	const std::size_t total_rows =
		static_cast<std::size_t>(n_atoms) * static_cast<std::size_t>(n_mom);

	vec2 rows(
		total_rows,
		vec(table.n_coef, 0.0));

	const GridData& grid_data = grid_manager.getGridData();
	const bool helper = grid_manager.getNeedsHelper();
	const vec3& grid = helper
		? grid_data.helper_grids
		: grid_data.atomic_grids;
	const GridData::GridIndex weight_index =
		grid_manager.partitionWeightIndex();

#pragma omp parallel for schedule(dynamic)
	for (int a = 0; a < n_atoms; ++a) {
		const vec2& atom_grid = grid[a];
		const int n_points = helper
			? grid_data.helper_num_points_per_atom[a]
			: grid_data.num_points_per_atom[a];

		const double centre[3] = {
			wavy.get_atom_coordinate(a, 0),
			wavy.get_atom_coordinate(a, 1),
			wavy.get_atom_coordinate(a, 2)
		};

		DensityFitting::partition_rows_on_grid(
			table,
			n_points,
			atom_grid[GridData::X].data(),
			atom_grid[GridData::Y].data(),
			atom_grid[GridData::Z].data(),
			atom_grid[weight_index].data(),
			centre,
			lmax,
			rows,
			a * n_mom,
			lmin);
	}

	return rows;
}

vec2 DensityFitting::partition_multipole_rows(const WFN& wavy, const aux_density_table& table, const CHARGE_SCHEME scheme, const int lmax, DensityBatch density)
{
	GridManager grid_manager;
	if (density) grid_manager.setDensitySource(std::move(density));
	setup_partition_grid(wavy, scheme, grid_manager);
	return partition_rows(wavy, table, grid_manager, lmax);
}

static partition_multipole_data calculate_partition_multipoles(
	const WFN& wavy,
	const aux_density_table& table,
	const DensityFitting::CHARGE_SCHEME scheme,
	const int lmax,
	DensityFitting::PartitionCache* cache)
{
	GridManager local;
	GridManager& grid_manager = partition_grid(cache, local);
	const WFN temp = setup_partition_grid(wavy, scheme, grid_manager);

	partition_multipole_data result;
	result.targets = grid_manager.calculatePartitionedMultipoles(temp, lmax);
	//MBIS and EMBIS weights follow the density, so their rows are rebuilt every time
	const bool keep = cache && scheme != DensityFitting::CHARGE_SCHEME::MBIS && scheme != DensityFitting::CHARGE_SCHEME::EMBIS;
	if (keep && cache->rows_lmax == lmax && cache->rows_scheme == (int)scheme)
		result.rows = cache->rows;
	else
		result.rows = partition_rows(wavy, table, grid_manager, lmax, 2);
	if (keep && (cache->rows_lmax != lmax || cache->rows_scheme != (int)scheme)) {
		cache->rows = result.rows;
		cache->rows_lmax = lmax;
		cache->rows_scheme = (int)scheme;
	}
	return result;
}

struct restraint_data
{
	bool grid_higher_moments = false;
	int lmax = 0;

	vec2 multipole_targets;
	vec2 population_rows;
	vec2 multipole_rows;
};

vec DensityFitting::population_targets(const WFN& wavy, const CHARGE_SCHEME scheme)
{
	vec populations(wavy.get_ncen(), 0.0);
	if (scheme == DensityFitting::CHARGE_SCHEME::NUCLEAR) {
		for (int a = 0; a < wavy.get_ncen(); ++a)
			populations[a] = wavy.get_atom_charge(a) - wavy.get_atom_ECP_electrons(a);
	}
	else if (scheme == DensityFitting::CHARGE_SCHEME::SANDERSON_ESTIMATE) {
		//atoms without an electronegativity stay neutral and stay out of the compound mean
		const int nchi = static_cast<int>(sizeof(constants::allen_electronegativities) / sizeof(double));
		vec chi(wavy.get_ncen(), 0.0);
		double compound = 1.0;
		int n = 0;
		for (int a = 0; a < wavy.get_ncen(); ++a) {
			const int Z = wavy.get_atom_charge(a);
			if (Z >= 1 && Z <= nchi) chi[a] = constants::allen_electronegativities[Z - 1];
			if (chi[a] > 0) {
				compound *= chi[a];
				n++;
			}
		}
		if (n > 0) compound = std::pow(compound, 1.0 / n);
		for (int a = 0; a < wavy.get_ncen(); ++a) {
			//d is Sanderson's partial charge, negative on the more electronegative atoms, which therefore gain electrons
			const double d = chi[a] > 0 ? (compound - chi[a]) / (1.57 * std::sqrt(chi[a])) : 0.0;
			populations[a] = wavy.get_atom_charge(a) - d - wavy.get_atom_ECP_electrons(a);
		}
	}
	else if (scheme == DensityFitting::CHARGE_SCHEME::MULLIKEN) {
		const dMatrix2 dm = wavy.get_dm();
		const dMatrix2 S = ao_overlap(wavy);
		const size_t nao = dm.extent(1);
		size_t mu_begin = 0;
		for (int a = 0; a < wavy.get_ncen(); ++a) {
			const atom A = wavy.get_atom(a);
			size_t n_ao = 0;
			int prim = 0;
			for (size_t s = 0; s < A.get_shellcount().size(); ++s) {
				const int l = A.get_basis_set_entry(prim).get_type() - 1;
				n_ao += 2 * l + 1;
				prim += A.get_shellcount()[s];
			}
			for (size_t m = mu_begin; m < mu_begin + n_ao; ++m)
				for (size_t n = 0; n < nao; ++n)
					populations[a] += dm(m, n) * S(n, m);
			mu_begin += n_ao;
		}
	}
	return populations;
}

static restraint_data build_restraint_data(
	const WFN& wavy,
	const aux_density_table& aux_table,
	const DensityFitting::CONFIG& config)
{
	restraint_data data;
	data.grid_higher_moments = config.grid_higher_moments && config.multipole_lmax >= 2;
	data.lmax = config.multipole_lmax;
	if (config.multipole_lmax >= 0) {
		err_checkf(
			config.multipole_lmax <= 8,
			"Multipole restraints require 0 <= multipole_lmax <= 8",
			std::cout);
		err_checkf(
			is_grid_partition_scheme(config.charge_scheme) || (is_population_only_scheme(config.charge_scheme) && config.multipole_lmax == 0 && !data.grid_higher_moments),
			"Nuclear, Mulliken and Sanderson support atom-centred l=0 restraints only",
			std::cout);
	}
	if (config.constrain_total_electrons)
		data.population_rows = atomic_population_rows(aux_table);
	if (config.multipole_lmax < 0)
		return data;
	if (is_population_only_scheme(config.charge_scheme)) {
		const vec populations = DensityFitting::population_targets(wavy, config.charge_scheme);
		data.multipole_targets.resize(wavy.get_ncen(), vec(1));
		for (int a = 0; a < wavy.get_ncen(); ++a)
			data.multipole_targets[a][0] = populations[a] / std::sqrt(constants::FOUR_PI);
		data.multipole_rows = analytic_multipole_rows(aux_table, 0);
	}
	else if (data.grid_higher_moments) {
		auto result = calculate_partition_multipoles(
			wavy,
			aux_table,
			config.charge_scheme,
			data.lmax,
			config.partition_cache);

		data.multipole_targets = std::move(result.targets);
		data.multipole_rows = std::move(result.rows);
		const vec2 centre_rows = analytic_multipole_rows(aux_table, 1);
		const int n_mom = (data.lmax + 1) * (data.lmax + 1);
		for (int a = 0; a < wavy.get_ncen(); ++a)
			for (int k = 0; k < 4; ++k)
				data.multipole_rows[a * n_mom + k] = centre_rows[a * 4 + k];
	}
	else {
		data.multipole_targets = DensityFitting::calculate_expected_multipoles(
			wavy, config.charge_scheme, config.multipole_lmax, config.partition_cache);
		data.multipole_rows = analytic_multipole_rows(
			aux_table, config.multipole_lmax);
	}

	return data;
}

// Adds 1/2 ||s (r c - t)||^2 to the objective: config strengths are row scales s, their squares the penalty coefficients.
static void add_penalty_row(
	vec& H,
	vec& g,
	const vec& row,
	const double target,
	const double row_scale,
	const size_t n_aux)
{
	if (row_scale == 0.0)
		return;

	err_checkf(
		row.size() == n_aux,
		"Restraint row does not match the auxiliary basis",
		std::cout);

	const double alpha = row_scale * row_scale;

	for (size_t i = 0; i < n_aux; ++i) {
		if (row[i] == 0.0)
			continue;

		g[i] += alpha * row[i] * target;

		for (size_t j = 0; j < n_aux; ++j) {
			if (row[j] == 0.0)
				continue;
			H[i * n_aux + j] += alpha * row[i] * row[j];
		}
	}
}

static void apply_tikhonov_regularization(
	vec& H,
	const size_t n_aux,
	const double lambda)
{
	err_checkf(
		lambda >= 0.0,
		"Tikhonov regularization parameter must be non-negative",
		std::cout);

	err_checkf(
		H.size() == n_aux * n_aux,
		"Tikhonov regularization expects a square auxiliary matrix",
		std::cout);

	for (size_t i = 0; i < n_aux; ++i)
		H[i * n_aux + i] += lambda;
}

static void apply_multipole_restraints(
	vec& H,
	vec& g,
	const WFN& wavy_aux,
	const DensityFitting::CONFIG& config,
	const restraint_data& restraints,
	const size_t n_aux,
	const bool g_only = false)
{
	if (config.multipole_lmax < 0)
		return;

	const int n_atoms = wavy_aux.get_ncen();
	const int n_mom = (config.multipole_lmax + 1)
		* (config.multipole_lmax + 1);

	ivec skipped(config.multipole_lmax + 1, 0);
	//the rows are collected and added to H by threads over its rows, each element in row order as add_penalty_row adds them,
	//so H is the same to the last bit (a GEMM reorders the sums, and the ill-conditioned fit moves the coefficients by 3e-7
	//relative); NOSPHERA2_RI_PENALTY_LOOP keeps add_penalty_row
	const bool loop = tuning("NOSPHERA2_RI_PENALTY_LOOP") != nullptr;
	std::vector<const vec*> rows;
	std::vector<ivec> nonzero;
	vec alphas, targets;

	for (int a = 0; a < n_atoms; ++a) {
		const double r_cov = constants::ang2bohr(
			constants::covalent_radii[wavy_aux.get_atom_charge(a)]);

		for (int l = 0; l <= config.multipole_lmax; ++l) {
			const double row_scale = config.multipole_strength
				* (l == 0 ? std::sqrt(constants::FOUR_PI) : std::pow(r_cov, -l));

			bool has_l = false;
			for (int m = -l; m <= l; ++m) {
				const int k = lm_index(l, m);
				const vec& row = restraints.multipole_rows[a * n_mom + k];

				if (!has_l) {
					for (double value : row) {
						if (value != 0.0) {
							has_l = true;
							break;
						}
					}
				}

				if (loop && !g_only) {
					add_penalty_row(H, g, row, restraints.multipole_targets[a][k], row_scale, n_aux);
					continue;
				}
				err_checkf(row.size() == n_aux, "Restraint row does not match the auxiliary basis", std::cout);
				if (row_scale == 0.0) continue;
				rows.push_back(&row);
				nonzero.emplace_back();
				for (int i = 0; i < (int)n_aux; ++i)
					if (row[i] != 0.0) nonzero.back().push_back(i);
				alphas.push_back(row_scale * row_scale);
				targets.push_back(restraints.multipole_targets[a][k]);
			}

			if (!has_l)
				skipped[l]++;
		}
	}

	if (!loop || g_only) {
#pragma omp parallel for schedule(dynamic, 16)
		for (int i = 0; i < (int)n_aux; ++i)
			for (size_t r = 0; r < rows.size(); ++r) {
				const vec& row = *rows[r];
				if (row[i] == 0.0) continue;
				g[i] += alphas[r] * row[i] * targets[r];
				if (g_only) continue;
				const double a = alphas[r] * row[i];
				double* Hi = H.data() + static_cast<size_t>(i) * n_aux;
				const ivec& nz = nonzero[r];
				for (int q = 0; q < (int)nz.size(); ++q)
					Hi[nz[q]] += a * row[nz[q]];
			}
	}

	for (int l = 1; l <= (restraints.grid_higher_moments ? 1 : config.multipole_lmax); ++l) {
		if (skipped[l] > 0) {
			std::cout
				<< skipped[l]
				<< " atoms carry no l=" << l
				<< " auxiliary functions; their order " << l
				<< " moments are not restrained."
				<< "\n";
		}
	}

	std::cout
		<< "Added multipole restraints up to l="
		<< config.multipole_lmax
		<< " for " << n_atoms << " atoms."
		<< std::endl;
}

static vec total_population_row(
	const vec2& population_rows,
	const size_t n_aux)
{
	vec total(n_aux, 0.0);

	for (const vec& row : population_rows)
		for (size_t i = 0; i < n_aux; ++i)
			total[i] += row[i];

	return total;
}

// Electrons the fitted density holds explicitly: ECP core electrons excluded, molecular charge included.
static double explicit_electron_count(const WFN& wavy)
{
	// Orbitals give the electron count directly; .gbw and similar files leave the stored charge at 0, wrong for any ion.
	if (wavy.get_nmo() > 0) {
		double occupied = 0.0;
		for (int mo = 0; mo < wavy.get_nmo(); ++mo)
			occupied += wavy.get_MO_occ(mo);
		return occupied;
	}

	double electrons = -wavy.get_charge();

	for (int a = 0; a < wavy.get_ncen(); ++a) {
		electrons += wavy.get_atom_charge(a)
			- wavy.get_atom_ECP_electrons(a);
	}

	return electrons;
}

// Minimise 1/2 c^T H c - g^T c; a total_row (off by default) imposes total_row^T c = total_target exactly
// through two solves with the same H.
static vec solve_quadratic_fit(
	const vec& H,
	const vec& g,
	const size_t n_aux,
	const vec* total_row = nullptr,
	const double total_target = 0.0)
{
	vec Hc = H;
	vec coefficients = g;
	solve_spd_system(Hc, n_aux, coefficients);

	if (total_row == nullptr)
		return coefficients;

	err_checkf(
		total_row->size() == n_aux,
		"Total-electron constraint row does not match the auxiliary basis",
		std::cout);

	vec Hz = H;
	vec response = *total_row;
	solve_spd_system(Hz, n_aux, response);

	double current_total = 0.0;
	double denominator = 0.0;
	for (size_t i = 0; i < n_aux; ++i) {
		current_total += (*total_row)[i] * coefficients[i];
		denominator += (*total_row)[i] * response[i];
	}

	err_checkf(
		std::abs(denominator) > 1e-14,
		"Total-electron constraint is singular in the regularized metric",
		std::cout);

	const double correction =
		(total_target - current_total) / denominator;

	for (size_t i = 0; i < n_aux; ++i)
		coefficients[i] += correction * response[i];

	double constrained_total = 0.0;
	for (size_t i = 0; i < n_aux; ++i)
		constrained_total += (*total_row)[i] * coefficients[i];

	std::cout
		<< "Exact total-electron constraint: target = "
		<< std::fixed << std::setprecision(10) << total_target
		<< ", fitted = " << constrained_total
		<< std::endl;

	return coefficients;
}

static vec2 evaluate_multipole_rows(
	const vec2& rows,
	const vec& coefficients,
	const int lmax)
{
	const int n_mom = (lmax + 1) * (lmax + 1);
	const int n_atoms = (int)rows.size() / n_mom;
	vec2 moments(n_atoms, vec(n_mom, 0.0));

	for (int a = 0; a < n_atoms; ++a) {
		for (int k = 0; k < n_mom; ++k) {
			const vec& row = rows[a * n_mom + k];
			double value = 0.0;
			for (size_t i = 0; i < row.size(); ++i)
				value += row[i] * coefficients[i];
			moments[a][k] = value;
		}
	}

	return moments;
}

static void print_multipole_report(
	const vec& coefficients,
	const WFN& wavy_aux,
	const restraint_data& restraints)
{
	if (restraints.multipole_rows.empty())
		return;

	const vec2 fitted = evaluate_multipole_rows(
		restraints.multipole_rows,
		coefficients,
		restraints.lmax);

	const double stone = std::sqrt(constants::FOUR_PI);

	std::cout
		<< "\nAtomic multipoles of the fitted density"
		<< (restraints.grid_higher_moments ? " (l<=1 atom centred, l>=2 partitioned on the grid)" : "")
		<< ", Racah normalisation, e bohr^l\n"
		<< "  Atom  l  m"
		<< "       target"
		<< "       fitted"
		<< "    deviation"
		<< std::endl;

	for (int a = 0; a < wavy_aux.get_ncen(); ++a) {
		for (int l = 0; l <= restraints.lmax; ++l) {
			const double normalization =
				stone / std::sqrt(2.0 * l + 1.0);

			for (int m = -l; m <= l; ++m) {
				const int k = lm_index(l, m);
				const double target =
					restraints.multipole_targets[a][k] * normalization;
				const double value =
					fitted[a][k] * normalization;

				std::cout
					<< std::setw(6) << wavy_aux.get_atom_label(a)
					<< std::setw(3) << l
					<< std::setw(3) << m
					<< std::fixed << std::setprecision(6)
					<< std::setw(13) << target
					<< std::setw(13) << value
					<< std::setw(13) << value - target
					<< "\n";
			}
		}
	}
}

static void print_fit_configuration(
	const DensityFitting::CONFIG& config)
{
	std::cout << "Fit controls:" << std::endl;
	std::cout << "  Tikhonov: "
		<< (config.use_tikhonov ? "on" : "off");
	if (config.use_tikhonov)
		std::cout << " (lambda=" << config.tikhonov_lambda << ")";
	std::cout << std::endl;

	std::cout << "  Multipole restraints: "
		<< (config.multipole_lmax >= 0 ? "on" : "off");
	if (config.multipole_lmax >= 0)
		std::cout << " (lmax=" << config.multipole_lmax
		<< ", " << charge_scheme_name(config.charge_scheme) << ")";
	std::cout << std::endl;

	if (config.multipole_lmax >= 0) {
		std::cout << "  Restraint definition: "
			<< (config.grid_higher_moments && config.multipole_lmax >= 2
				? "atom centred through l=1, grid partitioned from l=2"
				: "atom centred")
			<< std::endl;
	}

	std::cout << "  Exact total-electron constraint: "
		<< (config.constrain_total_electrons ? "on" : "off")
		<< std::endl;
}

//The fit holds the wavefunction's electrons to tol N, ECP cores aside; restraints pull on the count, Tikhonov drains it and is not checked
static vec checked_fit(const WFN& wavy, const WFN& wavy_aux, const double tol, vec&& coefs)
{
	const std::vector<atom>& atoms = *wavy_aux.get_atoms_ptr();
	const vec pop = calc_atomic_density(atoms, coefs);
	double fitted = 0.0;
	for (int a = 0; a < pop.size(); a++) fitted += pop[a] - atoms[a].get_ECP_electrons();
	const double expected = explicit_electron_count(wavy);
	err_checkf(std::abs(fitted - expected) <= tol * expected, "The density fit holds " + std::to_string(fitted) + " of the " + std::to_string(expected)
		+ " electrons of " + wavy.get_path().string() + ": the auxiliary basis does not describe this density", std::cout);
	return std::move(coefs);
}

vec DensityFitting::density_fit(
	const WFN& wavy,
	const WFN& wavy_aux,
	const CONFIG& config)
{
	vec eri2c;
	vec rho;

	Int_Params normal_basis(wavy);
	err_checkf(normal_basis.get_nao() > 0, "-ri_fit needs the basis set of the wavefunction, and " + wavy.get_path().string()
		+ " carries none (.wfx and .wfn hold primitives only): give a .gbw, .fchk or .molden", std::cout);
	Int_Params aux_basis(wavy_aux);
	dMatrix2 dm = wavy.get_dm();
	//An ORCA-convention density (gbw, molden) has the opposite sign on |m| = 3, 4, 7, 8 to libcint's (ab|P), as in ao_overlap
	if (origin_has_orca_pure_phases(wavy.get_origin())) {
		const ivec bas = normal_basis.get_bas();
		bvec flip;
		for (int s = 0; s < static_cast<int>(normal_basis.get_nbas()); s++)
			for (int m = -bas[8 * s + 1]; m <= bas[8 * s + 1]; m++)
				flip.push_back(orca_pure_sign_flips(m));
		err_checkf(flip.size() == dm.extent(0), "Density fit: the shell layout does not match the density matrix", std::cout);
		for (size_t i = 0; i < flip.size(); i++)
			for (size_t j = 0; j < flip.size(); j++)
				if (flip[i] != flip[j]) dm(i, j) = -dm(i, j);
	}

	std::cout << "\n=== Density Fitting ===" << std::endl;
	citations::cite(citations::Method::RIFit, std::cout);
	//The restraint targets are somebody's partitioning, so a restrained fit cites it too; this path skips the citing grid routine in scattering_factors.cpp.
	if (config.multipole_lmax >= 0) {
		switch (config.charge_scheme) {
		case CHARGE_SCHEME::TFVC:  citations::cite(citations::Method::TFVC, std::cout); break;
		case CHARGE_SCHEME::MBIS:
		case CHARGE_SCHEME::EMBIS:
			citations::cite(citations::Method::MBIS, std::cout);
			if (config.charge_scheme == CHARGE_SCHEME::EMBIS)
				citations::cite(citations::Method::EMBIS, std::cout);
			break;
		case CHARGE_SCHEME::HIRSHFELD: citations::cite(citations::Method::Hirshfeld, std::cout); break;
		default: break;
		}
	}
	std::cout << "Normal basis functions: "
		<< normal_basis.get_nao() << std::endl;
	std::cout << "Auxiliary basis functions: "
		<< aux_basis.get_nao() << std::endl;
	std::cout << "Metric: "
		<< (config.metric == METRIC_TYPE::COULOMB ? "Coulomb" : "Overlap")
		<< std::endl;

	const size_t n_aux = aux_basis.get_nao();
	const aux_density_table aux_table(
		wavy_aux.get_atoms()
	);
	//what J and every cached factor depend on: every aux coordinate, exponent, coefficient and type, so another aux
	//wavefunction rebuilds them
	vec aux_key{ (double)n_aux };
	if (config.partition_cache)
		for (int a = 0; a < wavy_aux.get_ncen(); a++) {
			const atom& A = wavy_aux.get_atom(a);
			for (int x = 0; x < 3; x++) aux_key.push_back(A.get_coordinate(x));
			for (int b = 0; b < (int)A.get_basis_set_size(); b++) {
				aux_key.push_back(A.get_basis_set_exponent(b));
				aux_key.push_back(A.get_basis_set_coefficient(b));
				aux_key.push_back(A.get_basis_set_type(b));
			}
		}
	//eri2c keeps J's Cholesky factor for the unrestrained solve; diag gives J back for the modified fits
	bool factored = false;
	vec diag(n_aux);
	switch (config.metric) {
	case METRIC_TYPE::COULOMB: {
		DensityFitting::PartitionCache* jc = config.partition_cache;
		const vec& key = aux_key;
		vec sens;
		if (jc && jc->j_key == key) {
			eri2c = jc->j_factor;
			diag = jc->j_diag;
			sens = jc->j_sens;
			factored = jc->j_factored;
		}
		else {
			compute2C<Coulomb2C_SPH>(aux_basis, eri2c);
			for (size_t i = 0; i < n_aux; i++) diag[i] = eri2c[i * (n_aux + 1)];
			factored = cholesky_factor(eri2c, n_aux) == 0;
			//row A of X = J^-1 n_A: the change in atom A's population per unit error in rho
			if (factored) {
				const vec2 rows = atomic_population_rows(aux_table);
				vec X(rows.size() * n_aux);
				for (size_t a = 0; a < rows.size(); a++)
					for (size_t p = 0; p < n_aux; p++) X[a * n_aux + p] = rows[a][p];
				cholesky_solve(eri2c, n_aux, X, rows.size());
				sens.assign(n_aux, 0.0);
				for (size_t a = 0; a < rows.size(); a++)
					for (size_t p = 0; p < n_aux; p++) sens[p] = std::max(sens[p], std::abs(X[a * n_aux + p]));
			}
			if (jc) {
				jc->j_factor = eri2c;
				jc->j_diag = diag;
				jc->j_sens = sens;
				jc->j_factored = factored;
				jc->j_key = key;
			}
		}
		if (!factored) std::cout << "Coulomb metric not positive definite, the fit runs unscreened" << std::endl;
		computeRho<Coulomb3C_SPH>(
			normal_basis,
			aux_basis,
			dm,
			rho,
			config.asym_atm_list,
			factored ? &sens : nullptr);
		break;
	}

	case METRIC_TYPE::OVERLAP:
		compute2C<Overlap2C_SPH>(aux_basis, eri2c);
		computeRho<Overlap3C_SPH>(
			normal_basis,
			aux_basis,
			dm,
			rho,
			config.asym_atm_list);
		break;
	}

	err_checkf(
		eri2c.size() == n_aux * n_aux && rho.size() == n_aux,
		"Density-fitting metric dimensions do not match the auxiliary basis",
		std::cout);

	const bool modified_fit =
		config.use_tikhonov
		|| config.multipole_lmax >= 0
		|| config.constrain_total_electrons;

	// Completely unrestrained path: J c = rho with the factor from above.
	if (!modified_fit) {
		std::cout << "Solving unrestrained linear system..." << std::endl;
		if (factored) cholesky_solve(eri2c, n_aux, rho);
		else solve_spd_system(eri2c, n_aux, rho);

		if (config.analyze_quality)
			analyze_density_fit_quality(
				rho,
				wavy_aux,
				aux_table,
				{});

		std::cout << "==============================================\n"
			<< std::endl;
		return checked_fit(wavy, wavy_aux, 1e-3, std::move(rho));
	}

	print_fit_configuration(config);

	DensityFitting::PartitionCache* cache = config.constrain_total_electrons ? nullptr : config.partition_cache;
	vec h_key{ (double)config.metric, (double)config.use_tikhonov, config.tikhonov_lambda, (double)config.multipole_lmax,
		(double)config.charge_scheme, config.multipole_strength, (double)config.grid_higher_moments };
	h_key.insert(h_key.end(), aux_key.begin(), aux_key.end());
	const bool reuse = cache && cache->h_key == h_key && !cache->h_factor.empty();
	if (factored) cholesky_unfactor(eri2c, n_aux, diag);
	vec H = reuse ? vec() : eri2c;
	vec g = rho;

	if (config.use_tikhonov && !reuse)
		apply_tikhonov_regularization(
			H,
			n_aux,
			config.tikhonov_lambda);

	//rows of another aux basis are rebuilt
	if (config.partition_cache && config.partition_cache->rows_aux != aux_key) {
		config.partition_cache->rows_lmax = -1;
		config.partition_cache->rows_aux = aux_key;
	}
	const restraint_data restraints = build_restraint_data(
		wavy,
		aux_table,
		config);

	apply_multipole_restraints(
		H,
		g,
		wavy_aux,
		config,
		restraints,
		n_aux,
		reuse);

	vec total_row;
	const vec* total_row_ptr = nullptr;
	double total_target = 0.0;

	if (config.constrain_total_electrons) {
		err_checkf(
			!restraints.population_rows.empty(),
			"Total-electron constraint requires population rows",
			std::cout);

		total_row = total_population_row(
			restraints.population_rows,
			n_aux);
		total_target = explicit_electron_count(wavy);
		total_row_ptr = &total_row;
	}

	std::cout << "Solving density-fitting system..." << std::endl;
	if (reuse) {
		rho = g;
		cholesky_solve(cache->h_factor, n_aux, rho);
	}
	else if (cache) {
		//what solve_quadratic_fit does without the total row, keeping the factor; an H that is not positive definite is not kept
		vec Hc = H;
		rho = g;
		if (cholesky_factor(Hc, n_aux) == 0) {
			cholesky_solve(Hc, n_aux, rho);
			cache->h_factor = std::move(Hc);
			cache->h_key = h_key;
		}
		else
			rho = solve_quadratic_fit(H, g, n_aux);
	}
	else
		rho = solve_quadratic_fit(
			H,
			g,
			n_aux,
			total_row_ptr,
			total_target);

	if (config.multipole_lmax >= 0)
		print_multipole_report(
			rho,
			wavy_aux,
			restraints);

	vec expected_populations;
	if (config.multipole_lmax >= 0) {
		expected_populations.resize(wavy.get_ncen());
		for (int a = 0; a < wavy.get_ncen(); ++a)
			expected_populations[a] = std::sqrt(constants::FOUR_PI) * restraints.multipole_targets[a][0];
	}
	if (config.analyze_quality)
		analyze_density_fit_quality(
			rho,
			wavy_aux,
			aux_table,
			expected_populations);

	std::cout << "==============================================\n"
		<< std::endl;
	if (config.use_tikhonov)
		return rho;
	return checked_fit(wavy, wavy_aux, 1e-2, std::move(rho));
}

DensityFitting::CONFIG DensityFitting::config_from_options(const options& opt)
{
	CONFIG config;
	config.analyze_quality = opt.debug;
	if (opt.ri_metric_overlap) config.metric = METRIC_TYPE::OVERLAP;

	if (opt.multipole_lmax >= 0) {
		config.multipole_lmax = opt.multipole_lmax;
		config.multipole_strength = opt.multipole_strength;
		config.grid_higher_moments = opt.multipole_lmax >= 2;

		switch (opt.multipole_scheme) {
		case MultipoleScheme::TFVC:
			config.charge_scheme = CHARGE_SCHEME::TFVC;
			break;
		case MultipoleScheme::MBIS:
			config.charge_scheme = CHARGE_SCHEME::MBIS;
			break;
		case MultipoleScheme::EMBIS:
			config.charge_scheme = CHARGE_SCHEME::EMBIS;
			break;
		case MultipoleScheme::NUCLEAR:
			config.charge_scheme = CHARGE_SCHEME::NUCLEAR;
			break;
		case MultipoleScheme::MULLIKEN:
			config.charge_scheme = CHARGE_SCHEME::MULLIKEN;
			break;
		case MultipoleScheme::SANDERSON:
			config.charge_scheme = CHARGE_SCHEME::SANDERSON_ESTIMATE;
			break;
		case MultipoleScheme::HIRSHFELD:
			config.charge_scheme = CHARGE_SCHEME::HIRSHFELD;
			break;
		}
		if (is_population_only_scheme(config.charge_scheme)) {
			config.multipole_lmax = 0;
			config.grid_higher_moments = false;
		}
	}

	return config;
}

// V(R) = 4pi/(2l+1) N c [R^-l-1 gamma(l+3/2, aR^2)/(2a^(l+3/2)) + R^l exp(-aR^2)/(2a)] Y_lm(R^)
double DensityFitting::aux_potential(const double exponent, const double normalized_coef, const int l, const int m, const double* R)
{
	const double r2 = R[0] * R[0] + R[1] * R[1] + R[2] * R[2], r = std::sqrt(r2);
	if (r < 1e-10) return l == 0 ? constants::FOUR_PI * normalized_coef * constants::c_1_4p / (2.0 * exponent) : 0.0;
	const double d[3] = { R[0] / r, R[1] / r, R[2] / r };
	double rl = 1.0;
	for (int i = 0; i < l; i++) rl *= r;
	return constants::FOUR_PI / (2 * l + 1) * normalized_coef * aux_density::primitive_potential(l, exponent, rl, r2) * constants::spherical_harmonic(l, m, d);
}

namespace {
	static double shell_potential(
		const aux_density_table& t,
		const int shell,
		const int m,
		const double* R)
	{
		const int l = t.sh_l[shell];

		double value = 0.0;

		for (int p = t.pr_start[shell]; p < t.pr_start[shell + 1]; ++p)
		{
			value +=
				DensityFitting::aux_potential(
					t.pr_exp[p],
					t.pr_norm[p],
					l,
					m,
					R
				);
		}

		return value;
	}
	// Potential of aux function i at R, electrons counted positive
	static double function_potential(
		const aux_density_table& t,
		const int coef_idx,
		const double* R)
	{
		const int shell =
			t.coef_shell[coef_idx];

		const int atom =
			t.sh_atom[shell];

		const int m =
			t.coef_m[coef_idx];

		const double d[3] = {
			R[0] - t.cx[atom],
			R[1] - t.cy[atom],
			R[2] - t.cz[atom]
		};

		return shell_potential(
			t,
			shell,
			m,
			d
		);
	}
	// Field -grad phi at R of the nuclei and fitted density of one molecule, the density part by central differences of the potential
	void molecule_field(
		const WFN& aux,
		const aux_density_table& table,
		const vec& coef,
		const double* R,
		double* F)
	{
		const double h = 1e-4;
		F[0] = F[1] = F[2] = 0.0;
		// Nuclear contribution
		for (int a = 0; a < aux.get_ncen(); ++a)
		{
			double d[3], r2 = 0.0;
			for (int x = 0; x < 3; ++x)
			{
				d[x] = R[x] - aux.get_atom_coordinate(a, x);
				r2 += d[x] * d[x];
			}

			const double f = (aux.get_atom_charge(a) - aux.get_atom_ECP_electrons(a)) / (r2 * std::sqrt(r2));
			for (int x = 0; x < 3; ++x)
				F[x] += f * d[x];
		}

		// Fitted-density contribution
		for (int i = 0; i < static_cast<int>(coef.size()); ++i)
		{
			for (int x = 0; x < 3; ++x)
			{
				double Rp[3] = { R[0], R[1], R[2] };
				double Rm[3] = { R[0], R[1], R[2] };
				Rp[x] += h;
				Rm[x] -= h;
				F[x] += coef[i]* (function_potential(table, i, Rp)- function_potential(table, i, Rm)) / (2.0 * h);
			}
		}
	}
	// -1/2 sum alpha_a |F_a|^2 over the atoms of aux in the field of partner, Thakkar polarizabilities as in CrystalExplorer
	double polarization(
		const WFN& aux,
		const WFN& partner,
		const aux_density_table& partner_table,
		const vec& coef_P)
	{
		occ::IVec Z(aux.get_ncen());
		occ::Mat3N F(3, aux.get_ncen());

		for (int a = 0; a < aux.get_ncen(); ++a)
		{
			const double R[3] = {aux.get_atom_coordinate(a, 0), aux.get_atom_coordinate(a, 1), aux.get_atom_coordinate(a, 2)};
			double f[3];
			molecule_field(partner, partner_table, coef_P, R, f);

			Z(a) = aux.get_atom_charge(a);

			for (int x = 0; x < 3; ++x)
				F(x, a) = f[x];
		}

		return occ::interaction::ce_model_polarization_energy(Z, F, aux.get_charge() != 0);
	}
	std::vector<occ::core::Atom> occ_atoms(const WFN& aux)
	{
		std::vector<occ::core::Atom> atoms(aux.get_ncen());
		for (int a = 0; a < aux.get_ncen(); a++)
			atoms[a] = { aux.get_atom_charge(a), aux.get_atom_coordinate(a, 0), aux.get_atom_coordinate(a, 1), aux.get_atom_coordinate(a, 2) };
		return atoms;
	}
	//PBE-D4 with EEQ charges, as the cpp-d4 library did; occ carries the D4 reference data compiled in, so no OCC_DATA_PATH is needed
	double d4_energy(const std::vector<occ::core::Atom>& atoms, const int charge)
	{
		occ::disp::D4Dispersion d4(atoms, occ::disp::RefqMode::DFT);
		d4.set_functional("pbe");
		d4.set_charges_eeq(charge);
		return d4.energy();
	}
	// Gordon-Kim exchange-repulsion of the fitted densities on a Becke grid over the dimer: gk[0] the Thomas-Fermi kinetic
	// energy, gk[1] 1/9 of the von Weizsaecker gradient correction and gk[2] the Dirac exchange of rhoA + rhoB minus the
	// monomers, gk[3], gk[4] the electron counts of A and B on the grid. Gradients are analytic (aux_density::at_grad) and
	// asked for only by the GGA functionals, so gk[1] is 0 with Dirac. The densities come from calc_aux_density on the
	// flattened aux basis, which is where the OpenMP loop or the GPU kernel sits
	void gordon_kim(const vec& coef_A, const WFN& aux_A, const vec& coef_B, const WFN& aux_B, const int x_fun, double* gk)
	{
		WFN dimer(e_origin::NOT_YET_DEFINED);
		append_as_primitives(dimer, aux_A);
		append_as_primitives(dimer, aux_B);
		GridConfiguration config;
		config.partition_type = PartitionType::Becke;
		config.no_density_eval = true;
		GridManager gm(config);
		//grids only for atoms within reach of the partner, the integrand vanishes where one density does
		const int nA_at = aux_A.get_ncen(), n_at = dimer.get_ncen();
		const double reach = constants::ang2bohr(8.0);
		ivec close;
		for (int a = 0; a < n_at; a++) {
			const int lo = a < nA_at ? nA_at : 0, hi = a < nA_at ? n_at : nA_at;
			for (int b = lo; b < hi; b++) {
				double d2 = 0.0;
				for (int c = 0; c < 3; c++) d2 += std::pow(dimer.get_atom_coordinate(a, c) - dimer.get_atom_coordinate(b, c), 2);
				if (d2 < reach * reach) { close.push_back(a); break; }
			}
		}
		std::ostringstream quiet;
		gm.setup3DGridsForMolecule(dimer, close, bvec(close.size(), true), cell(), false, quiet);
		const GridData& GD = gm.getGridData();
		int np = 0;
		for (int a = 0; a < (int)close.size(); a++) np += GD.num_points_per_atom[a];
		const double C_TF = 0.3 * std::pow(3 * constants::PI * constants::PI, 2.0 / 3.0), eps = 1e-10;
		const int ng = x_fun != 0 ? np : 0, nl = x_fun == 3 ? np : 0;
		vec X(np), Y(np), Z(np), W(np), rhoA(np), rhoB(np), gA[3] = { vec(ng), vec(ng), vec(ng) }, gB[3] = { vec(ng), vec(ng), vec(ng) }, lA(nl), lB(nl);
		for (int a = 0, p0 = 0; a < (int)close.size(); p0 += GD.num_points_per_atom[a], a++) {
			const vec2& g = GD.atomic_grids[a];
			for (int p = 0; p < GD.num_points_per_atom[a]; p++)
				X[p0 + p] = g[0][p], Y[p0 + p] = g[1][p], Z[p0 + p] = g[2][p], W[p0 + p] = g[GridData::GridIndex::BECKE_WEIGHT][p];
		}
		double* pA[3] = { nullptr, nullptr, nullptr }, * pB[3] = { nullptr, nullptr, nullptr };
		if (x_fun != 0) for (int c = 0; c < 3; c++) pA[c] = gA[c].data(), pB[c] = gB[c].data();
		calc_aux_density(aux_density_table(aux_A.get_atoms()), coef_A, np, X.data(), Y.data(), Z.data(), rhoA.data(), pA[0], pA[1], pA[2], nl ? lA.data() : nullptr);
		calc_aux_density(aux_density_table(aux_B.get_atoms()), coef_B, np, X.data(), Y.data(), Z.data(), rhoB.data(), pB[0], pB[1], pB[2], nl ? lB.data() : nullptr);
		double tf = 0.0, vw = 0.0, x = 0.0, nA = 0.0, nB = 0.0;
#pragma omp parallel for reduction(+:tf, vw, x, nA, nB)
		for (int p = 0; p < np; p++) {
			const double w = W[p], rho[3] = { rhoA[p], rhoB[p], rhoA[p] + rhoB[p] };
			double g2[3] = { 0.0, 0.0, 0.0 }, lap[3] = { 0.0, 0.0, 0.0 };
			nA += w * rho[0], nB += w * rho[1];
			if (rho[0] < eps || rho[1] < eps) continue;
			//Dirac needs no gradients, the vW term is only reported for the GGA runs
			if (x_fun != 0) for (int c = 0; c < 3; c++) {
				const double dA = gA[c][p], dB = gB[c][p];
				g2[0] += dA * dA, g2[1] += dB * dB, g2[2] += (dA + dB) * (dA + dB);
			}
			if (nl) lap[0] = lA[p], lap[1] = lB[p], lap[2] = lA[p] + lB[p];
			for (int m = 0; m < 3; m++) {
				if (rho[m] < 1e-12) continue;
				const double s = m == 2 ? 1.0 : -1.0;
				tf += s * w * C_TF * std::pow(rho[m], 5.0 / 3.0);
				vw += s * w * g2[m] / (72.0 * rho[m]);
				x += s * w * DensityFitting::exchange_density(rho[m], g2[m], x_fun, lap[m]);
			}
		}
		gk[0] = tf, gk[1] = vw, gk[2] = x, gk[3] = nA, gk[4] = nB;
	}
}

double DensityFitting::exchange_density(const double rho, const double g2, const int x_fun, const double lap)
{
	const double C_X = -0.75 * std::pow(3 * constants::INV_PI, 1.0 / 3.0), r43 = std::pow(rho, 4.0 / 3.0);
	if (x_fun == 1) {
		const double kappa = 0.804, mu = 0.2195149727645171;
		const double s2 = g2 / (4 * std::pow(3 * constants::PI * constants::PI, 2.0 / 3.0) * r43 * r43);
		return C_X * r43 * (1 + kappa - kappa / (1 + mu * s2 / kappa));
	}
	if (x_fun == 2) {
		const double beta = 0.0042, x = std::cbrt(2.0) * std::sqrt(g2) / r43;
		return C_X * r43 - 2 * beta * std::pow(0.5 * rho, 4.0 / 3.0) * x * x / (1 + 6 * beta * x * std::asinh(x));
	}
	if (x_fun == 3) {
		//r2SCAN, Furness et al. J. Phys. Chem. Lett. 11, 8208 (2020), as the deorbitalised r2SCAN-L of Mejia-Rodriguez
		//and Trickey, Phys. Rev. B 102, 121109 (2020): the iso-orbital indicator alpha comes from the PC07 kinetic energy
		//density with their reoptimised a, b instead of the orbital tau. p = s^2 and q are the reduced gradient and
		//Laplacian, z = GE4M - F_W the part of PC07 beyond von Weizsaecker, alpha = z f_ab(z) / (1 + eta 5p/3)
		const double kf2 = std::pow(3 * constants::PI * constants::PI * rho, 2.0 / 3.0), p = g2 / (4 * kf2 * rho * rho), q = lap / (4 * kf2 * rho);
		const double c2 = 0.8, d = 1.24, k1 = 0.065, eta = 0.001, dp2 = 0.361, mu = 10.0 / 81.0, h0 = 1.174, a1 = 4.9479;
		const double alpha = aux_density::pc07_alpha(p, q) / (1 + eta * 5 * p / 3);
		//f(alpha) is the rSCAN polynomial up to 2.5 and the SCAN tail beyond; its slope at alpha = 1 sets C2 of the gradient expansion
		const double c[8] = { 1.0, -0.667, -0.4445555, -0.663086601049, 1.451297044490, -0.887998041597, 0.234528941479, -0.023185843322 };
		double f = 0.0, df1 = 0.0;
		for (int i = 7; i > 0; i--) df1 += i * c[i];
		if (alpha <= 2.5) for (int i = 7; i >= 0; i--) f = f * alpha + c[i];
		else f = -d * std::exp(c2 / (1 - alpha));
		const double x = ((20.0 / 27 + 5 * eta / 3) * df1 * (h0 - 1) * std::exp(-p * p / (dp2 * dp2 * dp2 * dp2)) + mu) * p;
		const double h1 = 1 + k1 * x / (k1 + x), g = 1 - std::exp(-a1 / std::pow(p, 0.25));
		return C_X * r43 * (h1 + f * (h0 - h1)) * g;
	}
	return C_X * r43;
}

DensityFitting::Interaction_Energy DensityFitting::interaction_energy(const vec& coef_A, const WFN& aux_A, const vec& coef_B, const WFN& aux_B, const double repulsion_K, const int x_fun)
{
	const aux_density_table table_A(aux_A.get_atoms());
	const aux_density_table table_B(aux_B.get_atoms());

	err_checkf(
		static_cast<int>(coef_A.size()) == table_A.n_coef &&
		static_cast<int>(coef_B.size()) == table_B.n_coef,
		"Coefficient count does not match the auxiliary basis",
		std::cout);

	const int nA = table_A.n_at;
	const int nB = table_B.n_at;

	const int LA = table_A.sh_l.empty()
		? 0
		: *std::max_element(
			table_A.sh_l.begin(),
			table_A.sh_l.end());

	const int LB = table_B.sh_l.empty()
		? 0
		: *std::max_element(
			table_B.sh_l.begin(),
			table_B.sh_l.end());

	Interaction_Energy E;
	E.pair.assign(nA, vec(nB, 0.0));
	E.rank.assign(LA + 2, vec(LB + 2, 0.0));
	ivec ZA(nA), ZB(nB);
	for (int a = 0; a < nA; a++) ZA[a] = aux_A.get_atom_charge(a) - aux_A.get_atom_ECP_electrons(a);
	for (int b = 0; b < nB; b++) ZB[b] = aux_B.get_atom_charge(b) - aux_B.get_atom_ECP_electrons(b);
	for (int a = 0; a < nA; a++)
		for (int b = 0; b < nB; b++) {
			double d2 = 0.0;
			for (int x = 0; x < 3; x++) d2 += std::pow(aux_A.get_atom_coordinate(a, x) - aux_B.get_atom_coordinate(b, x), 2);
			const double e = ZA[a] * ZB[b] / std::sqrt(d2);
			E.nuc_nuc += e;
			E.pair[a][b] += e;
		}
	E.rank[0][0] = E.nuc_nuc;
	for (int a = 0; a < nA; a++) {
		const double R[3] = { aux_A.get_atom_coordinate(a, 0), aux_A.get_atom_coordinate(a, 1), aux_A.get_atom_coordinate(a, 2) };
		for (int i = 0; i < (int)coef_B.size(); i++) {
			const double e = -ZA[a] * coef_B[i] * function_potential(table_B, i, R);
			E.nucA_rhoB += e;
			const int shell = table_B.coef_shell[i];
			E.pair[a][table_B.sh_atom[shell]] += e;
			E.rank[0][table_B.sh_l[shell] + 1] += e;
		}
	}
	for (int b = 0; b < nB; b++) {
		const double R[3] = { aux_B.get_atom_coordinate(b, 0), aux_B.get_atom_coordinate(b, 1), aux_B.get_atom_coordinate(b, 2) };
		for (int i = 0; i < (int)coef_A.size(); i++) {
			const double e = -ZB[b] * coef_A[i] * function_potential(table_A, i, R);
			E.nucB_rhoA += e;
			const int shell = table_A.coef_shell[i];
			E.pair[table_A.sh_atom[shell]][b] += e;
			E.rank[table_A.sh_l[shell] + 1][0] += e;
		}
	}
	Int_Params pA(aux_A), pB(aux_B);
	Int_Params pAB(pA, pB);
	const int na = pA.get_nao(), nao = pAB.get_nao();
	err_checkf(na == (int)coef_A.size() && nao - na == (int)coef_B.size(), "Two-centre integral dimension does not match the coefficients", std::cout);
	//only the A x B block of J and S
	vec J;
	compute2C<Coulomb2C_SPH>(pAB, J, 1, pA.get_nbas());
	for (int i = 0; i < na; i++)
		for (int j = 0; j < nao - na; j++) {
			const double e = coef_A[i] * J[i + j * na] * coef_B[j];
			E.rho_rho += e;
			const int shell_A = table_A.coef_shell[i], shell_B = table_B.coef_shell[j];

			E.pair[table_A.sh_atom[shell_A]][table_B.sh_atom[shell_B]] += e;
			E.rank[table_A.sh_l[shell_A] + 1][table_B.sh_l[shell_B] + 1] += e;
		}
	vec S;
	compute2C<Overlap2C_SPH>(pAB, S, 1, pA.get_nbas());
	for (int i = 0; i < na; i++)
		for (int j = 0; j < nao - na; j++) E.overlap += coef_A[i] * S[i + j * na] * coef_B[j];
	if (repulsion_K > 0.0) E.rep = repulsion_K * E.overlap;
	else {
		double gk[5];
		gordon_kim(coef_A, aux_A, coef_B, aux_B, x_fun, gk);
		E.rep_kin = gk[0], E.rep_vw = gk[1], E.rep_x = gk[2], E.n_A = gk[3], E.n_B = gk[4], E.x_fun = x_fun;
		E.rep = E.rep_kin + E.rep_x;
	}
	E.pol_A = polarization(aux_A, aux_B, table_B, coef_B);
	E.pol_B = polarization(aux_B, aux_A, table_A, coef_A);
	std::vector<occ::core::Atom> atoms = occ_atoms(aux_A), atoms_B = occ_atoms(aux_B);
	E.disp = -d4_energy(atoms, aux_A.get_charge()) - d4_energy(atoms_B, aux_B.get_charge());
	atoms.insert(atoms.end(), atoms_B.begin(), atoms_B.end());
	E.disp += d4_energy(atoms, aux_A.get_charge() + aux_B.get_charge());
	return E;
}

void DensityFitting::print_interaction_energy(const Interaction_Energy& E, const WFN& aux_A, const WFN& aux_B, std::ostream& file)
{
	const bool KS = E.n_A == 0.0 && E.n_B == 0.0;
	const char* x_names[4] = { "rep. exch. Dirac ", "rep. exch. PBE   ", "rep. exch. B88   ", "rep. exch. r2SCAN" };
	const char* names[13] = { "nucleus-nucleus  ", "nuclei A - rho B ", "nuclei B - rho A ", "rho A - rho B    ", "electrostatic    ",
							  "pol. A in field B", "pol. B in field A", "dispersion D4    ", "rep. kin. TF     ", x_names[E.x_fun], KS ? "repulsion K*S    " : "repulsion GK     ", "total            ", "vW/9 not in total" };
	const double parts[13] = { E.nuc_nuc, E.nucA_rhoB, E.nucB_rhoA, E.rho_rho, E.electrostatic(), E.pol_A, E.pol_B, E.disp, E.rep_kin, E.rep_x, E.rep, E.total(), E.rep_vw };
	file << "\nElectrostatic interaction energy of the fitted densities\n";
	for (int i = 0; i < (KS ? 12 : 13); i++) {
		if (i == 5) {
			file << "\nBeyond electrostatics: Thakkar polarizabilities in the partner's field, D4 with PBE damping, density overlap S = Int rhoA rhoB\n";
			citations::cite(citations::Method::D4, file);
			if (!KS) citations::cite(citations::Method::GordonKim, file);
			file << "  S                " << std::scientific << std::setprecision(6) << std::setw(14) << E.overlap << " e^2/bohr^3" << std::fixed;
			if (KS) file << "  (repulsion K*S)\n";
			else file << "  (repulsion Gordon-Kim on a Becke grid holding " << std::setprecision(4) << E.n_A << " / " << E.n_B << " e)\n";
		}
		if (KS && (i == 8 || i == 9)) continue;
		file << "  " << names[i] << std::fixed << std::setprecision(6) << std::setw(14) << parts[i] << " Eh" << std::setprecision(4) << std::setw(12) << parts[i] * constants::kcal_mol_per_hartree << " kcal/mol\n";
	}
	file << "\nBy atom pair, kcal/mol, rows A columns B\n      ";
	for (int b = 0; b < aux_B.get_ncen(); b++) file << std::setw(9) << aux_B.get_atom_label(b);
	file << "      sum\n" << std::setprecision(3);
	for (int a = 0; a < aux_A.get_ncen(); a++) {
		double s = 0.0;
		file << std::setw(6) << aux_A.get_atom_label(a);
		for (int b = 0; b < aux_B.get_ncen(); b++) {
			file << std::setw(9) << E.pair[a][b] * constants::kcal_mol_per_hartree;
			s += E.pair[a][b];
		}
		file << std::setw(9) << s * constants::kcal_mol_per_hartree << "\n";
	}
	file << "\nBy rank, kcal/mol, rows A columns B, n = nuclei\n      ";
	for (int j = 0; j < (int)E.rank[0].size(); j++) file << std::setw(11) << (j == 0 ? std::string("n") : "l=" + std::to_string(j - 1));
	file << "      sum\n";
	for (int i = 0; i < (int)E.rank.size(); i++) {
		double s = 0.0;
		file << std::setw(6) << (i == 0 ? std::string("n") : "l=" + std::to_string(i - 1));
		for (int j = 0; j < (int)E.rank[i].size(); j++) {
			file << std::setw(11) << E.rank[i][j] * constants::kcal_mol_per_hartree;
			s += E.rank[i][j];
		}
		file << std::setw(11) << s * constants::kcal_mol_per_hartree << "\n";
	}
	file << std::endl;
}

void DensityFitting::analyze_density_fit_quality(
	const vec& coefficients,
	const WFN& wavy_aux,
	const aux_density_table& aux_density,
	const vec& expected_populations)
{
	std::cout << "\n=== Density Fitting Quality Analysis ===" << std::endl;
	std::cout
		<< "Population: the auxiliary functions on that centre only."
		<< std::endl;

	const bool has_expected =
		expected_populations.size() == (size_t)wavy_aux.get_ncen();

	double real_total_electrons = 0.0;
	double expected_total_electrons = -wavy_aux.get_charge();

	for (int a = 0; a < wavy_aux.get_ncen(); ++a) {
		const atom A = wavy_aux.get_atom(a);

		//The s shells on atom a directly: atomic_population_rows() is natoms x n_aux dense,
		//which made this loop quadratic (14 s of a 25 s run at 12032 atoms)
		double explicit_population = 0.0;
		for (int s = aux_density.sh_start[a]; s < aux_density.sh_start[a + 1]; ++s)
			if (aux_density.sh_l[s] == 0)
				explicit_population += aux_density.shell_population_integral(s) * coefficients[aux_density.coef_off[s]];

		// Report conventional all-electron populations/charges by adding ECP
		// core electrons back after integrating the fitted explicit density.
		const double population =
			explicit_population + A.get_ECP_electrons();
		const double computed_charge =
			A.get_charge() - population;

		real_total_electrons += population;
		expected_total_electrons += A.get_charge();

		std::cout
			<< "Atom " << a + 1
			<< std::fixed << std::setprecision(3)
			<< " (Z=" << A.get_charge() << "): "
			<< "Population = " << population
			<< ", Charge = " << computed_charge;

		if (has_expected) {
			const double expected_population =
				expected_populations[a] + A.get_ECP_electrons();
			const double expected_charge =
				A.get_charge() - expected_population;
			const double deviation =
				std::abs(computed_charge - expected_charge);

			std::cout
				<< ", Expected = " << expected_charge
				<< ", Deviation = " << deviation;

			if (deviation > 1.0) {
				std::cout << "  WARNING: significant deviation";
			}
		}

		std::cout << "\n";
	}

	std::cout
		<< "Expected / Real total electrons: "
		<< expected_total_electrons
		<< " / "
		<< std::fixed << std::setprecision(3)
		<< real_total_electrons
		<< std::endl;
}

//#include "test_functions.h"
// Example usage function demonstrating the enhanced density fitting approaches
void DensityFitting::demonstrate_enhanced_density_fitting(WFN& wavy, const WFN& wavy_aux)
{
	//#include "test_functions.h"
	std::cout << "\n=== Enhanced Density Fitting Demonstration ===" << std::endl;
	CONFIG ri_config;
	ri_config.analyze_quality = true;
	ri_config.charge_scheme = CHARGE_SCHEME::HIRSHFELD;
	ri_config.metric = METRIC_TYPE::COULOMB;
	ri_config.multipole_strength = 2e-4;
	ri_config.tikhonov_lambda = 1e-6;

	_time_point start_time = get_time();
	// Method 0: Unrestrained (original approach)
	std::cout << "\n--- Method 0: Unrestrained (Baseline) ---" << std::endl;
	ri_config.use_tikhonov = false;
	ri_config.multipole_lmax = -1;
	ri_config.constrain_total_electrons = false;
	vec coeff_unrestrained = density_fit(wavy, wavy_aux, ri_config);
	std::cout << "Time for unrestrained fit: "
		<< std::chrono::duration<double>(get_time() - start_time).count() << " seconds." << std::endl;

	start_time = get_time();
	// Method 1: Monopole restraints
	std::cout << "\n--- Method 1: Monopole Restraints ---" << std::endl;
	ri_config.use_tikhonov = false;
	ri_config.multipole_lmax = 0;
	vec coeff_enhanced = density_fit(wavy, wavy_aux, ri_config);     // analyze quality
	std::cout << "Time for enhanced restraint fit: "
		<< std::chrono::duration<double>(get_time() - start_time).count() << " seconds." << std::endl;

	start_time = get_time();
	// Method 2: Hybrid approach
	std::cout << "\n--- Method 2: Hybrid Regularization ---" << std::endl;
	ri_config.use_tikhonov = true;
	ri_config.multipole_lmax = 0;
	vec coeff_hybrid = density_fit(wavy, wavy_aux, ri_config); // charge scheme
	std::cout << "Time for hybrid fit: "
		<< std::chrono::duration<double>(get_time() - start_time).count() << " seconds." << std::endl;

	GridConfiguration config;
	config.accuracy = 2;
	config.partition_type = PartitionType::Hirshfeld;
	config.pbc = 0;
	config.debug = false;
	config.all_charges = true;
	const int weight_index = GridData::HIRSH_WEIGHT;

	ivec asym_atom_list(wavy.get_ncen());
	for (int atom_nr = 0; atom_nr < wavy.get_ncen(); atom_nr++) {
		asym_atom_list[atom_nr] = atom_nr;
	}

	GridManager grid_manager(config);
	WFN temp = wavy;

	temp.delete_unoccupied_MOs();
	// Setup grids for the molecule
	grid_manager.setup3DGridsForMolecule(temp, asym_atom_list);
	const GridData& grid_data = grid_manager.getGridData();
	//all_charges puts the grids into the helper set, indexed by atom
	const bool helper = grid_manager.getNeedsHelper();
	const vec3& atomic_grids = helper ? grid_data.helper_grids : grid_data.atomic_grids;
	const ivec& num_points_per_atom = helper ? grid_data.helper_num_points_per_atom : grid_data.num_points_per_atom;

	enum DiffDensityIndex { DIFF_UNRESTRAINED = 0, DIFF_ENHANCED = 1, DIFF_HYBRID = 2 };
	enum SumIndex { SUM_NO_DIFF = 0, RRS = 1, ABS_SUM = 2, SUM = 3 };
	vec3 diff_densities(wavy.get_ncen(), vec2(3, vec(4)));
	std::vector<atom> atoms = wavy_aux.get_atoms();
	vec partitioned_densities(wavy.get_ncen(), 0.0);

	int coef_idx = 0;
	for (int i = 0; i < wavy.get_ncen(); i++) {
		const aux_density_table t({ wavy_aux.get_atoms()[i] });
		const int natom_points = num_points_per_atom[i];

		auto calc_density = [&](vec& coeff) {
			vec ri_density(natom_points);
			vec atom_coefs(t.n_coef);
			std::copy(coeff.data() + coef_idx, coeff.data() + coef_idx + t.n_coef, atom_coefs.begin());
			calc_aux_density(t, atom_coefs, natom_points,
				atomic_grids[i][GridData::GridIndex::X].data(), atomic_grids[i][GridData::GridIndex::Y].data(), atomic_grids[i][GridData::GridIndex::Z].data(),
				ri_density.data());
			return ri_density;
			};

		double diff_pos = 0, diff_neg = 0;
		vec riDensity = calc_density(coeff_unrestrained);
		for (int p = 0; p < natom_points; p++) {
			diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::SUM_NO_DIFF] += riDensity[p];

			double val = riDensity[p] - (atomic_grids[i][weight_index][p] * atomic_grids[i][GridData::WFN_DENSITY][p]);
			diff_pos += std::abs(riDensity[p] + (atomic_grids[i][weight_index][p] * atomic_grids[i][GridData::WFN_DENSITY][p]));
			diff_neg += std::abs(val);

			diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::SUM] += val;
			diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::ABS_SUM] += std::abs(val) / 2;
			partitioned_densities[i] += atomic_grids[i][weight_index][p] * atomic_grids[i][GridData::WFN_DENSITY][p];

		}
		diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::RRS] = diff_neg / diff_pos;

		riDensity = calc_density(coeff_enhanced);
		diff_pos = 0, diff_neg = 0;
		for (int p = 0; p < natom_points; p++) {
			diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::SUM_NO_DIFF] += riDensity[p];

			double val = riDensity[p] - (atomic_grids[i][weight_index][p] * atomic_grids[i][GridData::WFN_DENSITY][p]);
			diff_pos += std::abs(riDensity[p] + (atomic_grids[i][weight_index][p] * atomic_grids[i][GridData::WFN_DENSITY][p]));
			diff_neg += std::abs(val);

			diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::SUM] += val;
			diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::ABS_SUM] += std::abs(val) / 2;

		}
		diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::RRS] = diff_neg / diff_pos;

		riDensity = calc_density(coeff_hybrid);
		diff_pos = 0, diff_neg = 0;
		for (int p = 0; p < natom_points; p++) {
			diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::SUM_NO_DIFF] += riDensity[p];

			double val = riDensity[p] - (atomic_grids[i][weight_index][p] * atomic_grids[i][GridData::WFN_DENSITY][p]);
			diff_pos += std::abs(riDensity[p] + (atomic_grids[i][weight_index][p] * atomic_grids[i][GridData::WFN_DENSITY][p]));
			diff_neg += std::abs(val);

			diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::SUM] += val;
			diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::ABS_SUM] += std::abs(val) / 2;

		}
		diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::RRS] = diff_neg / diff_pos;

		coef_idx += t.n_coef;
	}
	std::cout << "\n=======================Unrestrained==========================" << std::endl;
	for (int i = 0; i < wavy.get_ncen(); i++) {
		std::string label = wavy.get_atoms()[i].get_label();
		//std::string out = std::format("Atom {:<3}({:<3}) | Unrestrained: RRS = {:>10.6f}, DiffSum = {:>10.6f}, |DiffSum/2| = {:>10.6f}, Sum = {:>10.6f}, Partitioned Sum = {:>10.6f}",
		//    label,
		//    i,
		//    diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::RRS],
		//    diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::SUM],
		//    diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::ABS_SUM],
		//    diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::SUM_NO_DIFF],
		//    partitioned_densities[i]
		//);
		std::string out = "Atom " + label + "(" + std::to_string(i) + ") | Unrestrained: RRS = "
			+ std::to_string(diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::RRS])
			+ ", DiffSum = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::SUM])
			+ ", |DiffSum/2| = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::ABS_SUM])
			+ ", Sum = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_UNRESTRAINED][SumIndex::SUM_NO_DIFF])
			+ ", Partitioned Sum = " + std::to_string(partitioned_densities[i]);
		std::cout << out << "\n";
	}
	std::cout << "\n=======================Enhanced==========================" << std::endl;
	for (int i = 0; i < wavy.get_ncen(); i++) {
		std::string label = wavy.get_atoms()[i].get_label();
		//std::string out = std::format("Atom {:<3}({:<3}) | Enhanced: RRS = {:>10.6f}, DiffSum = {:>10.6f}, |DiffSum/2| = {:>10.6f}, Sum = {:>10.6f}",
		//    label,
		//    i,
		//    diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::RRS],
		//    diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::SUM],
		//    diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::ABS_SUM],
		//    diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::SUM_NO_DIFF]
		//);
		std::string out = "Atom " + label + "(" + std::to_string(i) + ") | Enhanced: RRS = "
			+ std::to_string(diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::RRS])
			+ ", DiffSum = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::SUM])
			+ ", |DiffSum/2| = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::ABS_SUM])
			+ ", Sum = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_ENHANCED][SumIndex::SUM_NO_DIFF]);
		std::cout << out << "\n";
	}
	std::cout << "\n=======================Hybrid==========================" << std::endl;
	for (int i = 0; i < wavy.get_ncen(); i++) {
		std::string label = wavy.get_atoms()[i].get_label();
		//std::string out = std::format("Atom {:<3}({:<3}) | Hybrid: RRS = {:>10.6f}, DiffSum = {:>10.6f}, |DiffSum/2| = {:>10.6f}, Sum = {:>10.6f}",
		//    label,
		//    i,
		//    diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::RRS],
		//    diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::SUM],
		//    diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::ABS_SUM],
		//    diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::SUM_NO_DIFF]
		//);
		std::string out = "Atom " + label + "(" + std::to_string(i) + ") | Hybrid: RRS = "
			+ std::to_string(diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::RRS])
			+ ", DiffSum = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::SUM])
			+ ", |DiffSum/2| = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::ABS_SUM])
			+ ", Sum = " + std::to_string(diff_densities[i][DiffDensityIndex::DIFF_HYBRID][SumIndex::SUM_NO_DIFF]);
		std::cout << out << "\n";
	}

	// Compare results
	std::cout << "\n=== Method Comparison ===" << std::endl;
	std::cout << "Unrestrained        - Max coeff: " << std::fixed << std::setprecision(6)
		<< *std::max_element(coeff_unrestrained.begin(), coeff_unrestrained.end())
		<< ", Min coeff: " << *std::min_element(coeff_unrestrained.begin(), coeff_unrestrained.end()) << std::endl;
	std::cout << "Enhanced restraints - Max coeff: " << std::fixed << std::setprecision(6)
		<< *std::max_element(coeff_enhanced.begin(), coeff_enhanced.end())
		<< ", Min coeff: " << *std::min_element(coeff_enhanced.begin(), coeff_enhanced.end()) << std::endl;
	std::cout << "Hybrid approach     - Max coeff: " << std::fixed << std::setprecision(6)
		<< *std::max_element(coeff_hybrid.begin(), coeff_hybrid.end())
		<< ", Min coeff: " << *std::min_element(coeff_hybrid.begin(), coeff_hybrid.end()) << std::endl;

	// Calculate RMS differences from unrestrained baseline
	double rms_unrestrained_vs_enhanced = 0.0;
	double rms_unrestrained_vs_hybrid = 0.0;
	double rms_enhanced_vs_hybrid = 0.0;

	size_t n_coeff = std::min({ coeff_unrestrained.size(), coeff_enhanced.size(), coeff_hybrid.size() });

	for (size_t i = 0; i < n_coeff; i++) {
		double diff1 = coeff_unrestrained[i] - coeff_enhanced[i];
		double diff2 = coeff_unrestrained[i] - coeff_hybrid[i];
		double diff3 = coeff_enhanced[i] - coeff_hybrid[i];

		rms_unrestrained_vs_enhanced += diff1 * diff1;
		rms_unrestrained_vs_hybrid += diff2 * diff2;
		rms_enhanced_vs_hybrid += diff3 * diff3;
	}

	rms_unrestrained_vs_enhanced = std::sqrt(rms_unrestrained_vs_enhanced / n_coeff);
	rms_unrestrained_vs_hybrid = std::sqrt(rms_unrestrained_vs_hybrid / n_coeff);
	rms_enhanced_vs_hybrid = std::sqrt(rms_enhanced_vs_hybrid / n_coeff);

	std::cout << "\n=== RMS Coefficient Differences ===" << std::endl;
	std::cout << "Unrestrained vs Enhanced: " << std::fixed << std::setprecision(6) << rms_unrestrained_vs_enhanced << std::endl;
	std::cout << "Unrestrained vs Hybrid:   " << std::fixed << std::setprecision(6) << rms_unrestrained_vs_hybrid << std::endl;
	std::cout << "Enhanced vs Hybrid:       " << std::fixed << std::setprecision(6) << rms_enhanced_vs_hybrid << std::endl;

	// Calculate coefficient magnitude statistics
	double avg_unrestrained = 0.0, avg_enhanced = 0.0, avg_hybrid = 0.0;
	for (size_t i = 0; i < n_coeff; i++) {
		avg_unrestrained += std::abs(coeff_unrestrained[i]);
		avg_enhanced += std::abs(coeff_enhanced[i]);
		avg_hybrid += std::abs(coeff_hybrid[i]);
	}
	avg_unrestrained /= n_coeff;
	avg_enhanced /= n_coeff;
	avg_hybrid /= n_coeff;

	std::cout << "\n=== Average Coefficient Magnitudes ===" << std::endl;
	std::cout << "Unrestrained: " << std::fixed << std::setprecision(6) << avg_unrestrained << std::endl;
	std::cout << "Enhanced:     " << std::fixed << std::setprecision(6) << avg_enhanced << std::endl;
	std::cout << "Hybrid:       " << std::fixed << std::setprecision(6) << avg_hybrid << std::endl;

	std::cout << "=================================================\n" << std::endl;
}


void DensityFitting::QM_RI_difference_cube(WFN& wavy, const WFN& wavy_aux) {
	//#include "test_functions.h"
	std::cout << "\n=== Enhanced Density Fitting Demonstration ===" << std::endl;
	CONFIG ri_config;
	ri_config.analyze_quality = true;
	ri_config.charge_scheme = CHARGE_SCHEME::HIRSHFELD;
	ri_config.metric = METRIC_TYPE::COULOMB;
	ri_config.multipole_strength = 2e-4;
	ri_config.tikhonov_lambda = 1e-6;

	_time_point start_time = get_time();
	// Method 0: Unrestrained (original approach)
	std::cout << "\n--- Method 0: Unrestrained (Baseline) ---" << std::endl;
	ri_config.use_tikhonov = false;
	ri_config.multipole_lmax = -1;
	ri_config.constrain_total_electrons = false;
	vec coeffs = density_fit(wavy, wavy_aux, ri_config);
	std::cout << "Time for unrestrained fit: "
		<< std::chrono::duration<double>(get_time() - start_time).count() << " seconds." << std::endl;
	std::cout << "Time for RI-Fitting: "
		<< std::chrono::duration<double>(get_time() - start_time).count() << " seconds." << std::endl;

	WFN dummy = wavy;
	WFN dummy_aux = wavy_aux;

	properties_options props;
	props.radius = 3.0;
	props.resolution = 0.1;

	readxyzMinMax_fromWFN(dummy, props);
	dummy.delete_unoccupied_MOs();
	//Cubes: 0=WFN, 1=RI
	cube WFN_cube({ props.NbSteps[0], props.NbSteps[1], props.NbSteps[2] }, dummy.get_ncen(), true);
	cube RI_cube({ props.NbSteps[0], props.NbSteps[1], props.NbSteps[2] }, dummy.get_ncen(), true);
	WFN_cube.give_parent_wfn(dummy);
	RI_cube.give_parent_wfn(dummy_aux);

	for (int i = 0; i < 3; i++) {
		WFN_cube.set_origin(i, props.MinMax[i]);
		WFN_cube.set_vector(i, i, (props.MinMax[i + 3] - props.MinMax[i]) / props.NbSteps[i]);
		RI_cube.set_origin(i, props.MinMax[i]);
		RI_cube.set_vector(i, i, (props.MinMax[i + 3] - props.MinMax[i]) / props.NbSteps[i]);
	}
	WFN_cube.calc_dv();
	RI_cube.calc_dv();


	std::cout << "Starting work..." << std::endl;
	WFN_cube.set_comment1("Calculated density using NoSpherA2 for WFN");
	RI_cube.set_comment1("Calculated density using SALTED RI");
	WFN_cube.set_path((dummy.get_path().parent_path() / dummy.get_path().stem()).string() + "_rho_WFN.cube");
	RI_cube.set_path((dummy.get_path().parent_path() / dummy.get_path().stem()).string() + "_rho_RI.cube");

	std::cout << "Calculating WFN density cube..." << std::endl;
	wavy.calc_rho_cube(WFN_cube);
	WFN_cube.write_file(false, false);
	std::cout << "Calculating RI density cube..." << std::endl;
	calc_cube_ML(coeffs, dummy_aux, RI_cube);
	RI_cube.write_file(false, false);


	//Calculate difference cube
	cube diff = WFN_cube - RI_cube;
	diff.calc_dv();
	double rrs = WFN_cube.rrs(RI_cube);
	vec sums = diff.double_sum();
	std::cout << "RRS = " << std::scientific << std::setprecision(6) << rrs
		<< ", Sum = " << std::fixed << std::setprecision(6) << sums[0]
		<< ", |Sum| = " << std::fixed << std::setprecision(6) << sums[1] << std::endl;
	diff.set_comment1("Difference cube: WFN - RI");
	diff.give_parent_wfn(dummy);
	diff.set_path((dummy.get_path().parent_path() / dummy.get_path().stem()).string() + "_rho_diff_RI.cube");
	diff.write_file(true, false);
}
