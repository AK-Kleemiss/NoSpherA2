#include "pch.h"
#include "tuning.h"
#include "convenience.h"
#include "AtomGrid.h"
#ifdef NOSPHERA2_USE_GPU
#endif
#include "sphere_lebedev_rule.h"
#include "constants.h"
#include "wfn_class.h"
#include "spherical_density.h"
#include "nos_math.h"

// Helper to describe extrema along a line between two atoms
struct DensityExtremum
{
	enum class Type { Minimum, Maximum } type;
	d3 pos{ 0, 0, 0 };     // Cartesian position (Bohr)
	double density{ 0 };           // Electron density at extremum
	double distA{ 0 };             // Distance to atom A (Bohr)
	double distB{ 0 };             // Distance to atom B (Bohr)
	double t{ 0 };                 // Parameter along AB in [0,1]
};

// Find all local minima and maxima of the electron density along the straight
// line segment between atomA and atomB. The function samples uniformly and
// detects zero-crossings of the first derivative, with optional quadratic
// interpolation refinement around the detected extremum.
static std::vector<DensityExtremum> find_line_density_extrema(
	const WFN &wfn,
	int atomA,
	int atomB,
	const DensityBatch &rho,
	int samples = 400,
	bool refine = true)
{
	std::vector<DensityExtremum> result;
	if (atomA < 0 || atomB < 0 || atomA == atomB) return result;

	// Clamp minimum samples
	samples = std::max(samples, 5);

	// Atom positions (Bohr)
	const d3 pos_a = wfn.get_atom_pos((unsigned)atomA);
	const d3 pos_b = wfn.get_atom_pos((unsigned)atomB);

	const d3 dx = { pos_b[0] - pos_a[0],
	   pos_b[1] - pos_a[1],
	   pos_b[2] - pos_a[2] };

	const double ab_len = array_length(dx);
	if (ab_len <= 0) return result;

	// Sampling t in (0,1); avoid endpoints to reduce numerical issues near nuclei
	const double eps = 1e-6;
	const double t0 = eps, t1 = 1.0 - eps;
	const double dt = (t1 - t0) / (samples - 1);

	vec dens(samples);
	vec ts(samples), xs(samples), ys(samples), zs(samples);
	for (int i = 0; i < samples; i++) {
		ts[i] = t0 + i * dt;
		xs[i] = pos_a[0] + dx[0] * ts[i];
		ys[i] = pos_a[1] + dx[1] * ts[i];
		zs[i] = pos_a[2] + dx[2] * ts[i];
	}
	rho(samples, xs.data(), ys.data(), zs.data(), dens.data());
	Thakkar *spherical_temp1 = NULL;
	Thakkar *spherical_temp2 = NULL;
	Spherical_Gaussian_Density *a1 = NULL;
	Spherical_Gaussian_Density *a2 = NULL;
	if (wfn.get_ECP_mode() != 0) {
		spherical_temp1 = new Thakkar(wfn.get_atom_charge(atomA), wfn.get_ECP_mode());
		spherical_temp2 = new Thakkar(wfn.get_atom_charge(atomB), wfn.get_ECP_mode());
		a1 = new Spherical_Gaussian_Density(wfn.get_atom_charge(atomA), wfn.get_ECP_mode());
		a2 = new Spherical_Gaussian_Density(wfn.get_atom_charge(atomB), wfn.get_ECP_mode());
	}
	if (wfn.get_ECP_mode() != 0)
		for (int i = 0; i < samples; i++) {
			const double t = ts[i];
			dens[i] += spherical_temp1->get_core_density(ab_len * t, wfn.get_atom_ECP_electrons(atomA));
			dens[i] += spherical_temp2->get_core_density(ab_len * (1.0 - t), wfn.get_atom_ECP_electrons(atomB));
			dens[i] += a1->get_radial_density(ab_len * t);
			dens[i] += a2->get_radial_density(ab_len * (1.0 - t));
		}

	if (wfn.get_ECP_mode() != 0) {
		delete spherical_temp1;
		delete spherical_temp2;
		delete a1;
		delete a2;
	}

	// Detect extrema via sign changes of the discrete derivative
	for (int i = 1; i < samples - 1; i++) {
		const double d1 = dens[i] - dens[i - 1];
		const double d2 = dens[i + 1] - dens[i];
		if (d1 == 0 && d2 == 0) continue; // flat region

		bool isMax = (d1 > 0 && d2 < 0);
		bool isMin = (d1 < 0 && d2 > 0);
		if (!isMax && !isMin) continue;

		double t_ext = ts[i];
		double f_ext = dens[i];

		// Optional parabolic interpolation using points (i-1, i, i+1)
		if (refine) {
			const double y0 = dens[i - 1];
			const double y1 = dens[i];
			const double y2 = dens[i + 1];
			// Vertex of parabola fitted to equally spaced samples
			const double denom = (y0 - 2.0 * y1 + y2);
			if (std::abs(denom) > 1e-20) {
				const double delta = 0.5 * (y0 - y2) / denom; // in units of dt around center
				// Clamp delta to [-1,1] to remain within the bracket
				const double clamped = std::max(-1.0, std::min(1.0, delta));
				t_ext = ts[i] + clamped * dt;
				const d3 Pos = { pos_a[0] + dx[0] * t_ext,
				  pos_a[1] + dx[1] * t_ext,
				  pos_a[2] + dx[2] * t_ext };
				rho(1, &Pos[0], &Pos[1], &Pos[2], &f_ext);
			}
		}

		DensityExtremum e;
		e.type = isMax ? DensityExtremum::Type::Maximum : DensityExtremum::Type::Minimum;
		e.t = t_ext;
		e.pos = { pos_a[0] + dx[0] * t_ext,
		  pos_a[1] + dx[1] * t_ext,
		  pos_a[2] + dx[2] * t_ext };
		e.density = f_ext;
		e.distA = t_ext * ab_len;
		e.distB = (1.0 - t_ext) * ab_len;
		result.push_back(e);
	}

	return result;
}

AtomGrid::AtomGrid(const double radial_precision,
	const int min_num_angular_points,
	const int max_num_angular_points,
	const int proton_charge,
	const double alpha_max,
	const int max_l_quantum_number,
	const double alpha_min[],
	std::ostream &file,
	const double radial_step_scale,
	const bool generic_rotation,
	const int scheme,
	const int core_electrons)
{
	using namespace std;
	//scheme 2/3: the balanced tsc grids of accuracy 2/3, the defaults below unless the knob is set
	auto knob = [&](const char* k, const char* d) { const char* v = tuning(k); return v ? v : scheme ? d : nullptr; };
	//The floor only acts inside the angular ramp. Up to Ar only the spherical 1s/2s2p core lives there: 6 points moved f by
	//< 2e-10 against lebedev_low and saved 1.2-2.2x points (grid lab 05). From K on the valence d (or an ECP's
	//pseudo-valence) reaches inside: EMBIS on Rh with an ECP diverged with 6 and not with 14, the floor of the balanced
	//grids there (NOS_GRID_FLOOR_N=n), lebedev_low otherwise.
	//-tune NOS_GRID_OLD_FLOOR restores lebedev_low everywhere, NOS_GRID_FLOOR_Z=z from Z > z on.
	const char* tfz = tuning("NOS_GRID_FLOOR_Z"), * tfn = tuning("NOS_GRID_OLD_FLOOR") ? nullptr : knob("NOS_GRID_FLOOR_N", "14");
	const int min_num_angular_points_closest = proton_charge > (tfz ? std::atoi(tfz) : 18) || tuning("NOS_GRID_OLD_FLOOR")
		? constants::get_closest_num_angular(tfn ? std::atoi(tfn) : min_num_angular_points) : constants::lebedev_table[0];
	const int max_num_angular_points_closest =
		constants::get_closest_num_angular(max_num_angular_points);
	err_checkf(min_num_angular_points_closest != -1 && max_num_angular_points_closest != -1, "No valid value for angular number found!", file);

	vec angular_x(constants::max_LT * constants::MAG, 0.0);
	vec angular_y(constants::max_LT * constants::MAG, 0.0);
	vec angular_z(constants::max_LT * constants::MAG, 0.0);
	vec angular_w(constants::max_LT * constants::MAG, 0.0);
	int angular_off;
	lebedev_sphere ls;

	for (int i = constants::get_angular_order(min_num_angular_points_closest); i < constants::get_angular_order(max_num_angular_points_closest) + 1; i++) {
		angular_off = i * constants::MAG;
		ls.ld_by_order(constants::lebedev_table[i],
			angular_x.data() + angular_off,
			angular_y.data() + angular_off,
			angular_z.data() + angular_off,
			angular_w.data() + angular_off);
	}
	//Lebedev grids are O_h symmetric: a molecular mirror on x=0, y=0 or z=0 puts whole grid rings on a
	//separatrix. A generic rotation (quaternion with no special angles) keeps the quadrature exact and moves them off.
	if (generic_rotation) {
		const double w = 0.9, x = 0.2, y = 0.3, z = 0.25, n = w * w + x * x + y * y + z * z;
		const double R[3][3] = {
			{ 1 - 2 * (y * y + z * z) / n, 2 * (x * y - w * z) / n, 2 * (x * z + w * y) / n },
			{ 2 * (x * y + w * z) / n, 1 - 2 * (x * x + z * z) / n, 2 * (y * z - w * x) / n },
			{ 2 * (x * z - w * y) / n, 2 * (y * z + w * x) / n, 1 - 2 * (x * x + y * y) / n } };
		for (size_t k = 0; k < angular_x.size(); k++) {
			const double a = angular_x[k], b = angular_y[k], c = angular_z[k];
			angular_x[k] = R[0][0] * a + R[0][1] * b + R[0][2] * c;
			angular_y[k] = R[1][0] * a + R[1][1] * b + R[1][2] * c;
			angular_z[k] = R[2][0] * a + R[2][1] * b + R[2][2] * c;
		}
	}

	// radial parameters
	const double r_inner = get_r_inner(radial_precision, alpha_max * 2.0); // factor 2.0 to match DIRAC
	double h = (std::numeric_limits<double>::max)();
	double r_outer = 0.0;

	for (int l = 0; l <= max_l_quantum_number; l++) {
		if (alpha_min[l] > 0.0) {
			//if (debug)
			//    file << "ATOM GRID: "
			//       << "l= " << l
			//       << " r_inner: " << r_inner
			//       << " alpha_min: " << alpha_min[l] << endl;
			r_outer = (((r_outer) > (get_r_outer(radial_precision, alpha_min[l], l, 4.0 * constants::bragg_angstrom[proton_charge]))) ? (r_outer) : (get_r_outer(radial_precision, alpha_min[l], l, 4.0 * constants::bragg_angstrom[proton_charge])));
			h = (((h) < (get_h(radial_precision, l, 0.1 * (r_outer - r_inner)))) ? (h) : (get_h(radial_precision, l, 0.1 * (r_outer - r_inner))));
		}
	}
	h /= radial_step_scale;

	//if (debug)
	//  file << "ATOM GRID: "
	//  << "r_inner: " << r_inner
	//  << " h: " << h
	//  << " r_outer: " << r_outer << endl;

	num_radial_grid_points_ = 0;

	//-tune NOS_GRID_PRUNE_C=c: the angular ramp reaches c R_Bragg/5
	const char* tc = knob("NOS_GRID_PRUNE_C", "5"), * ta = knob("NOS_GRID_TA", "0.01");
	const double prune_c = tc && std::atof(tc) > 0.0 ? std::atof(tc) : 1.0;
	const double rb = prune_c * constants::bragg_angstrom[proton_charge] / (5.0E10 * constants::a0);
	//NOS_GRID_OUTER=k: shells beyond k R_Bragg drop NOS_GRID_OUTER_S (2) Lebedev orders, skipping 74/230/266 downwards
	const char* to = tuning("NOS_GRID_OUTER"), * tos = tuning("NOS_GRID_OUTER_S");
	const double r_out = to ? std::atof(to) * constants::bragg_angstrom[proton_charge] / (1.0E10 * constants::a0) : (std::numeric_limits<double>::max)();
	int outer_order = max(0, constants::get_angular_order(max_num_angular_points_closest) - (tos ? std::atoi(tos) : 2));
	while (outer_order > 0 && (constants::lebedev_table[outer_order] == 74 || constants::lebedev_table[outer_order] == 230 || constants::lebedev_table[outer_order] == 266))
		outer_order--;
	const int outer_angular = max(constants::lebedev_table[outer_order], min_num_angular_points_closest);
	const double c = r_inner / (exp(h) - 1.0);
	int num_radial = int(log(1.0 + (r_outer / c)) / h);
	//-tune NOS_GRID_TA=s: Treutler-Ahlrichs M4 radial grid (JCP 102, 346 (1995)) with s times the LMG shell count,
	//r = xi/ln2 (1+x)^0.6 ln(2/(1-x)) on Chebyshev nodes of the 2nd kind
	static const double ta_xi[36] = { 0.8, 0.9, 1.8, 1.4, 1.3, 1.1, 0.9, 0.9, 0.9, 0.9, 1.4, 1.3, 1.3, 1.2, 1.1, 1.0, 1.0, 1.0,
		1.5, 1.4, 1.3, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2, 1.1, 1.1, 1.1, 1.1, 1.0, 0.9, 0.9, 0.9, 0.9 };
	//NOS_GRID_TA_XI=f scales xi, NOS_GRID_TA_ZMIN=z keeps the log grid below Z = z
	const char* tx = tuning("NOS_GRID_TA_XI"), * tz = tuning("NOS_GRID_TA_ZMIN");
	const bool use_ta = ta && (!tz || proton_charge >= std::atoi(tz));
	const double ta_s = ta && std::atof(ta) > 0.0 ? std::atof(ta) : 1.0,
		xi = (tx && std::atof(tx) > 0.0 ? std::atof(tx) : 1.0) * (proton_charge >= 1 && proton_charge <= 36 ? ta_xi[proton_charge - 1] : 1.0);
	//NOS_GRID_TA_N=a: at least a + 5 row shells whatever the basis, the per-row count of ORCA's DefGrids; NOS_GRID_TA_R=b makes it a + b row, NOS_GRID_TA_H=d adds d per row past the third
	const char* tn = knob("NOS_GRID_TA_N", scheme == 3 ? "30" : "20"), * tr = tuning("NOS_GRID_TA_R"), * th = knob("NOS_GRID_TA_H", scheme == 3 ? "3" : nullptr);
	//NOS_GRID_ECP=r: an ECP atom takes the row of its Z - n_core electrons, at least row r (3)
	const char* te = scheme ? tuning("NOS_GRID_ECP") : nullptr;
	const int ze = te && core_electrons > 0 ? proton_charge - core_electrons : proton_charge;
	const int row = max(te && core_electrons > 0 ? (std::atoi(te) > 1 ? std::atoi(te) : 3) : 1, ze <= 2 ? 1 : ze <= 10 ? 2 : ze <= 18 ? 3 : ze <= 36 ? 4 : ze <= 54 ? 5 : ze <= 86 ? 6 : 7);
	if (use_ta)
		num_radial = max(max(8, int(num_radial * ta_s)), tn ? std::atoi(tn) + (tr ? std::atoi(tr) : 5) * row + (th ? std::atoi(th) : 0) * max(0, row - 3) : 0);
	radial_atom_grid_r_bohr_.reserve(num_radial);
	radial_atom_grid_w_.reserve(num_radial);

	//if (debug)
	//  file << "ATOM GRID: "
	//  << "rb: " << rb
	//  << " c: " << c
	//  << " num_radial: " << num_radial << endl;

	for (int irad = 0; irad < num_radial; irad++) {
		double radial_r = c * (exp(static_cast<double>(irad + 1.0) * h) - 1.0);
		double radial_w = (radial_r + c) * radial_r * radial_r * h;
		if (use_ta) {
			const double t = (num_radial - irad) * constants::PI / (num_radial + 1), x = cos(t), s = xi / log(2.0), p = pow(1.0 + x, 0.6), lg = log(2.0 / (1.0 - x));
			radial_r = s * p * lg;
			radial_w = constants::PI / (num_radial + 1) * sin(t) * s * p * (0.6 / (1.0 + x) * lg + 1.0 / (1.0 - x)) * radial_r * radial_r;
		}

		radial_atom_grid_r_bohr_.emplace_back(radial_r);
		radial_atom_grid_w_.emplace_back(radial_w);
		num_radial_grid_points_++;

		int num_angular = radial_r > r_out ? outer_angular : max_num_angular_points_closest;
		if (radial_r < rb) {
			num_angular = static_cast<int>(max_num_angular_points_closest *
				(radial_r / rb));
			num_angular = constants::get_closest_num_angular(num_angular);
			err_checkf(num_angular != -1, "No valid value for angular number found!", file);
			if (num_angular < min_num_angular_points_closest)
				num_angular = min_num_angular_points_closest;
			//74, 230 and 266 carry negative weights; never step past max, its sphere is the last one filled
			while (tc && num_angular < max_num_angular_points_closest && (num_angular == 74 || num_angular == 230 || num_angular == 266))
				num_angular = constants::lebedev_table[constants::get_angular_order(num_angular) + 1];
		}

		angular_off = constants::get_angular_order(num_angular) * constants::MAG;
		err_checkf(angular_off != -constants::MAG, "Invalid angular order!", file);
		const int start = (int)atom_grid_x_bohr_.size();
		shell_start_.push_back(start);
		angular_off -= start;
		const int size = start + num_angular;
		atom_grid_x_bohr_.resize(size);
		atom_grid_y_bohr_.resize(size);
		atom_grid_z_bohr_.resize(size);
		atom_grid_w_.resize(size);
		//serial: a few thousand multiplies per shell; a parallel region per shell stalls at its barrier on busy threads
		for (int iang = start; iang < size; iang++) {
			const int p = angular_off + iang;
			atom_grid_x_bohr_[iang] = angular_x[p] * radial_r;
			atom_grid_y_bohr_[iang] = angular_y[p] * radial_r;
			atom_grid_z_bohr_[iang] = angular_z[p] * radial_r;

			atom_grid_w_[iang] = constants::FOUR_PI * angular_w[p] * radial_w;
		}
	}
	shell_start_.push_back((int)atom_grid_x_bohr_.size());
}

AtomGrid::~AtomGrid() {}

int AtomGrid::get_num_grid_points() const { return (int)atom_grid_x_bohr_.size(); }

int AtomGrid::get_num_radial_grid_points() const { return num_radial_grid_points_; }

vec make_chi(const WFN& wfn, int samples, bool refine, bool debug, const DensityBatch& density) {
	const int ncen = wfn.get_ncen();
	if (!density && wfn.get_nmo() == 0) {
		if (debug)
			std::cout << "make_chi: No molecular orbitals found, skipping chi calculation." << std::endl;
		return vec(0); // Default to all pairs being "far apart" if no MOs
	}
	const DensityBatch rho = density ? density : density_batch(wfn);
	vec chi(static_cast<size_t>(ncen) * ncen, 0.0);
	std::vector<std::vector<bool>> neighbours(ncen, bvec(ncen, true));
	double rijx2, rijy2, rijz2, xdist, disth;
	for (int a = 0; a < wfn.get_ncen(); a++) {
		for (int b = a + 1; b < wfn.get_ncen(); b++) {
			// Evaluating midpoint between a pair of atoms
			rijx2 = (wfn.get_atom_coordinate(b, 0) + wfn.get_atom_coordinate(a, 0)) / 2.0;
			rijy2 = (wfn.get_atom_coordinate(b, 1) + wfn.get_atom_coordinate(a, 1)) / 2.0;
			rijz2 = (wfn.get_atom_coordinate(b, 2) + wfn.get_atom_coordinate(a, 2)) / 2.0;
			disth = vec_length({ wfn.get_atom_coordinate(b, 0) - wfn.get_atom_coordinate(a, 0),
								 wfn.get_atom_coordinate(b, 1) - wfn.get_atom_coordinate(a, 1),
								 wfn.get_atom_coordinate(b, 2) - wfn.get_atom_coordinate(a, 2) }) / 2.0; // Half inter-atomic distance
			//std::cout << a << " " << b << " disth: " << disth << std::endl;
			// Check if any other atom is considered "neighbour"
			for (int ii = 0; ii < wfn.get_ncen(); ii++) {
				if (ii != a && ii != b) {
					// Calculate distance between ii and the midpoint of atom pair AB
					xdist = vec_length({ rijx2 - wfn.get_atom_coordinate(ii, 0),
										 rijy2 - wfn.get_atom_coordinate(ii, 1),
										 rijz2 - wfn.get_atom_coordinate(ii, 2) });
					//std::cout << "ii: " << ii << " xdist: " << xdist;
					// Condition to satisfy for neightbouring: xdist lower than disth
					if (xdist < disth) {
						// Set chi to 1.0 temporarily
						//std::cout << " Entering" << std::endl;
						neighbours[a][b] = false;
						neighbours[b][a] = false;
						break;
					}
					//std::cout << std::endl;
				}
			}
		}
	}
	for (int a = 0; a < wfn.get_ncen(); a++) {
		rijx2 = wfn.get_atom_coordinate(a, 0); //abuse old variable
		rijy2 = wfn.get_atom_coordinate(a, 1);
		rijz2 = wfn.get_atom_coordinate(a, 2);
#pragma omp parallel for
		for (int b = a + 1; b < wfn.get_ncen(); b++) {
			if (neighbours[a][b]) {
				if (vec_length({ wfn.get_atom_coordinate(b, 0) - rijx2,
								 wfn.get_atom_coordinate(b, 1) - rijy2,
								 wfn.get_atom_coordinate(b, 2) - rijz2 }) > constants::far_away) {
					// If they are neighbours but far apart we will consider them equal radius
					chi[a * ncen + b] = 1.0;
					chi[b * ncen + a] = 1.0;
				}
				else {
					// If they are neighbours and close enough we do the line search for topology evaluation!
					auto extrema = find_line_density_extrema(wfn, a, b, rho, samples, refine);
					size_t use_extr = 0;
					if (wfn.get_atom_ECP_electrons(a) != 0 || wfn.get_atom_ECP_electrons(b) != 0) {
						//No sign change on the sampled line (minimum in the last interval of a polar bond) leaves extrema empty
						if (extrema.empty()) {
							std::cout << "WARNING: No density extremum found between atoms " << a << " and " << b << ". Setting chi to 1.0.\n";
							chi[a * ncen + b] = 1.0;
							chi[b * ncen + a] = 1.0;
							continue;
						}
						double closeness = 1.0;
						for (int i = 0; i < extrema.size(); i++) {
							if (abs(extrema[i].t - 0.5) < closeness && extrema[i].type == DensityExtremum::Type::Minimum) {
								use_extr = i;
								closeness = abs(extrema[i].t - 0.5);
							}
						}
					}
					else {
						if (extrema.size() == 1 && extrema[0].type == DensityExtremum::Type::Minimum) {
							use_extr = 0;
						}
						else if (extrema.size() % 2 != 0) {
							int maxmin = 0;
							for (auto ex : extrema) {
								if (ex.type == DensityExtremum::Type::Maximum)
									maxmin++;
								else
									maxmin--;
							}
							if (maxmin > 0) {
								double closeness = 1.0;
								for (int i = 0; i < extrema.size(); i++) {
									if (abs(extrema[i].t - 0.5) < closeness && extrema[i].type == DensityExtremum::Type::Minimum) {
										use_extr = i;
										closeness = extrema[i].t - 0.5;
									}
								}
							}
							else {
								if (extrema[1].type == DensityExtremum::Type::Minimum)
									use_extr = 1;
								else if (extrema[1].type == DensityExtremum::Type::Maximum) {
									if (debug)
										std::cout << "Strange case with 3 extrema but middle is not a minimum. Using Maximum.\n";
									use_extr = 1;
								}
							}
						}
						else if (extrema.size() == 2) {
							//"Hydrogen case"
							if (extrema[0].type == DensityExtremum::Type::Minimum && extrema[1].type == DensityExtremum::Type::Maximum) {
								use_extr = 0;
							}
							else if (extrema[0].type == DensityExtremum::Type::Maximum && extrema[1].type == DensityExtremum::Type::Minimum) {
								use_extr = 1;
							}
							else {
								std::cout << "WARNING: Unexpected types of extrema found between atoms " << a << " and " << b << ". Setting chi to 1.0.\n";
								chi[a * ncen + b] = 1.0;
								chi[b * ncen + a] = 1.0;
								continue;
							}
						}
						else {
							std::cout << "WARNING: Unexpected number of extrema (" << extrema.size() << ") found between atoms " << a << " and " << b << ". Setting chi to 1.0.\n";
							chi[a * ncen + b] = 1.0;
							chi[b * ncen + a] = 1.0;
							continue;
						}
					}
					// And save the "chi" in the same matrix
					if (extrema[use_extr].distB == 0.0) {
						std::cout << "WARNING: Division by zero detected for chi between atoms " << a << " and " << b << ". Setting chi to 1.0.\n";
						chi[a * ncen + b] = 1.0;
						chi[b * ncen + a] = 1.0;
					}
					else {
						chi[a * ncen + b] = extrema[use_extr].distA / extrema[use_extr].distB;
						chi[b * ncen + a] = 1.0 / chi[a * ncen + b];
					}
					// For if one have a very polarized bond (bcp super displaced towards one of the atoms
					double ri = extrema[use_extr].distA / (extrema[use_extr].distA + extrema[use_extr].distB);
					if (ri >= 0.90 || ri <= 0.10) {
						std::cout << "WARNING: Large bond polarization detected between atoms " << a << " and " << b
							<< " (ri = " << ri << ", ri >= 0.90 or ri <= 0.10). Please verify TFVC results.\n";
					}
					// Some printing on the ratio between pair of atoms, for if strange results (or against chemical intuition) are obtained one can see if it is TFVC problem
					// This is helpful to see if the "bcp" evaluation is broken, or one face a nasty scenario that is not yet included in the code...
					if (debug)
#pragma omp critical
					{
						std::cout << "TFVC -- Atom pair: " << a << ", " << b << ", Ratio: " << chi[a * ncen + b] << "\n";
					}

				}
			}
			else {
				chi[a * ncen + b] = 1.0;
				chi[b * ncen + a] = 1.0;
			}
		}
	}

	if (tuning("NOSPHERA2_CHI_DEBUG")) {
		double s = 0.0;
		for (int i = 0; i < chi.size(); i++) s += chi[i] * chi[i];
		std::fprintf(stderr, "chi checksum %.17g size %zu\n", s, chi.size());
	}
	return chi;
}

void AtomGrid::get_grid(const int num_centers,
	const int center_index,
	const double *x_coordinates_bohr,
	const double *y_coordinates_bohr,
	const double *z_coordinates_bohr,
	const int *proton_charges,
	double grid_x_bohr[],
	double grid_y_bohr[],
	double grid_z_bohr[],
	double grid_aw[],
	double grid_becke_w[],
	double grid_TFVC_w[],
	const vec &chi,
	const bool tfvc_only) const
{

	if (num_centers > 1) {
		const int np = get_num_grid_points();
		//The pair distances do not depend on the point; the weight loop used to take
		//a square root per pair per point for them
		vec dist_ab((size_t)num_centers * num_centers);
		for (int a = 0; a < num_centers; a++)
			for (int b = 0; b < num_centers; b++) {
				const double vx = x_coordinates_bohr[b] - x_coordinates_bohr[a];
				const double vy = y_coordinates_bohr[b] - y_coordinates_bohr[a];
				const double vz = z_coordinates_bohr[b] - z_coordinates_bohr[a];
				dist_ab[(size_t)a * num_centers + b] = std::sqrt(vx * vx + vy * vy + vz * vz);
			}
#pragma omp parallel
		{
			vec pa_b(num_centers);
			vec pa_tv(num_centers);
			std::array<double, 2> result_weights;
			double temp;
			//The pair loop skips far-away centres, so the outer shells are cheaper than
			//the inner ones and static chunks end in a long barrier
#pragma omp for schedule(dynamic, 256)
			for (int ipoint = 0; ipoint < np; ipoint++) {
				grid_x_bohr[ipoint] = atom_grid_x_bohr_[ipoint] + x_coordinates_bohr[center_index];
				grid_y_bohr[ipoint] = atom_grid_y_bohr_[ipoint] + y_coordinates_bohr[center_index];
				grid_z_bohr[ipoint] = atom_grid_z_bohr_[ipoint] + z_coordinates_bohr[center_index];
				temp = atom_grid_w_[ipoint];
				if (tfvc_only) {
					//A TFVC partition never reads the Becke column, which costs as much again
					grid_becke_w[ipoint] = 0.0;
					grid_TFVC_w[ipoint] = temp * get_tfvc_weight(num_centers, x_coordinates_bohr, y_coordinates_bohr, z_coordinates_bohr, center_index,
						grid_x_bohr[ipoint], grid_y_bohr[ipoint], grid_z_bohr[ipoint], pa_tv, pa_b, chi, dist_ab.data());
					grid_aw[ipoint] = temp;
					continue;
				}
				result_weights = get_integration_weights(
					num_centers,
					proton_charges,
					x_coordinates_bohr,
					y_coordinates_bohr,
					z_coordinates_bohr,
					center_index,
					grid_x_bohr[ipoint],
					grid_y_bohr[ipoint],
					grid_z_bohr[ipoint],
					pa_b,
					pa_tv,
					chi,
					dist_ab.data()
				);
				grid_becke_w[ipoint] = temp * result_weights[0];
				grid_TFVC_w[ipoint] = temp * result_weights[1];
				grid_aw[ipoint] = temp;
			}
		}
	}
	else
#pragma omp parallel for schedule(dynamic)
		for (int ipoint = 0; ipoint < get_num_grid_points(); ipoint++) {
			grid_x_bohr[ipoint] = atom_grid_x_bohr_[ipoint] + x_coordinates_bohr[center_index];
			grid_y_bohr[ipoint] = atom_grid_y_bohr_[ipoint] + y_coordinates_bohr[center_index];
			grid_z_bohr[ipoint] = atom_grid_z_bohr_[ipoint] + z_coordinates_bohr[center_index];
			grid_becke_w[ipoint] = atom_grid_w_[ipoint];
			grid_TFVC_w[ipoint] = atom_grid_w_[ipoint];
			grid_aw[ipoint] = atom_grid_w_[ipoint];
		}
}

void AtomGrid::get_radial_grid(double grid_r_bohr[], double grid_w[]) const
{
	for (size_t ipoint = 0; ipoint < num_radial_grid_points_; ipoint++) {
		grid_r_bohr[ipoint] = radial_atom_grid_r_bohr_[ipoint];
		grid_w[ipoint] = radial_atom_grid_w_[ipoint];
	}
}

void AtomGrid::get_radial_distances(double grid_r_bohr[]) const
{
	for (size_t ipoint = 0; ipoint < num_radial_grid_points_; ipoint++)
		grid_r_bohr[ipoint] = radial_atom_grid_r_bohr_[ipoint];
}

void AtomGrid::get_radial_grid_omp(double grid_r_bohr[], double grid_w[]) const
{
#pragma omp parallel for
	for (int ipoint = 0; ipoint < num_radial_grid_points_; ipoint++) {
		grid_r_bohr[ipoint] = radial_atom_grid_r_bohr_[ipoint];
		grid_w[ipoint] = radial_atom_grid_w_[ipoint];
	}
}

void AtomGrid::get_radial_distances_omp(double grid_r_bohr[]) const
{
#pragma omp parallel for
	for (int ipoint = 0; ipoint < num_radial_grid_points_; ipoint++)
		grid_r_bohr[ipoint] = radial_atom_grid_r_bohr_[ipoint];
}

// JCP 88, 2547 (1988), eq. 20
inline constexpr double f3(const double &x)
{
	double f = x;
	f *= (1.5 - 0.5 * f * f); // First iteration
	f *= (1.5 - 0.5 * f * f); // Second iteration
	f *= (1.5 - 0.5 * f * f); // Third iteration
	return f;
}

// JCP 88, 2547 (1988), eq. 20
inline constexpr double f4(const double &x)
{
	double f = x;
	f *= (1.5 - 0.5 * f * f); // First iteration
	f *= (1.5 - 0.5 * f * f); // Second iteration
	f *= (1.5 - 0.5 * f * f); // Third iteration
	f *= (1.5 - 0.5 * f * f); // Fourth iteration
	return f;
}

constexpr double f(const double &x)
{
	double f = x;
	for (int i = 0; i < constants::hardness; i++)
		f *= (1.5 - 0.5 * f * f);
	return f;
}

#if defined(__aarch64__) && !defined(__APPLE__) && \
	((defined(__clang__) && __clang_major__ >= 14) || (defined(__GNUC__) && !defined(__clang__) && !defined(__STRICT_ANSI__)))
#define NSA2_BECKE_NEON
//Becke pairs (a, b), b = a+1, a+2, ... two per NEON op; returns the first b left to the scalar loop (at most one).
//The scalar loop is one dependent chain of ~70 cycles per pair (division, size adjustment, f3, pa update) and the
//Cortex-A72 keeps about one pair in flight: 58 cycles/pair. Three vectors side by side: 41 cycles/pair (1.4x).
//Bit-identical to the scalar loop as the compiler contracts it by default, which the gate pins:
//1 - mu^2 and mu + u (1 - mu^2) fused, each f3 step h = 0.5 f, t = 1.5 - h f fused, f = t f. GCC in gnu++ modes
//(-ffp-contract=fast; checked in the disassembly) also fuses the last f = t f into 1 - f3; clang 14+ (-ffp-contract=on,
//per expression) does not, as f3 is a separate function. Clang's scalar loop is slower, 66 cycles/pair: 1.63x there.
//An explicit -ffp-contract would break the identity. MSVC contracts differently again; Apple is not measured yet.
//pa_a only ever gets multiplied or set to 0, and 0 stays 0: its zero tests are collected and applied once at the end,
//which leaves a bare multiply chain in the loop.
static int becke_pairs_neon(const int a, const int n, const double* dist, const double* R_v, const double* dist_ab_row,
	const double* u_row, const int* Z, double* pa_b)
{
	const float64x2_t da = vdupq_n_f64(dist[a]), Ra = vdupq_n_f64(R_v[a]), one = vdupq_n_f64(1.0), half = vdupq_n_f64(0.5),
		c15 = vdupq_n_f64(1.5), two = vdupq_n_f64(2.0), cut = vdupq_n_f64(constants::cutoff), tiny = vdupq_n_f64(1E-250),
		zero = vdupq_n_f64(0.0);
	double pa_a = pa_b[a];
	uint64x2_t dead = vdupq_n_u64(0);
	bool small = false;
	const auto f_of = [&](const int b) {
		const float64x2_t mu = vdivq_f64(vsubq_f64(da, vld1q_f64(dist + b)), vld1q_f64(dist_ab_row + b));
		const float64x2_t u = vsetq_lane_f64(u_row[Z[b + 1]], vdupq_n_f64(u_row[Z[b]]), 1);
		float64x2_t f = vbslq_f64(vcagtq_f64(vsubq_f64(Ra, vld1q_f64(R_v + b)), cut), vfmaq_f64(mu, vfmsq_f64(one, mu, mu), u), mu);
		f = vmulq_f64(vfmsq_f64(c15, vmulq_f64(f, half), f), f);
		f = vmulq_f64(f, vfmsq_f64(c15, f, vmulq_f64(f, half)));
#ifdef __clang__
		return vsubq_f64(one, vmulq_f64(f, vfmsq_f64(c15, f, vmulq_f64(f, half))));
#else
		return vfmsq_f64(one, f, vfmsq_f64(c15, f, vmulq_f64(f, half)));
#endif
	};
	const auto apply = [&](const int b, const float64x2_t f) {
		const float64x2_t pb = vld1q_f64(pa_b + b);
		const uint64x2_t lt = vcaltq_f64(f, cut);
		vst1q_f64(pa_b + b, vbslq_f64(lt, pb, vbslq_f64(vcagtq_f64(pb, tiny), vmulq_f64(vmulq_f64(vsubq_f64(two, f), half), pb), zero)));
		dead = vorrq_u64(dead, lt);
		const float64x2_t h = vmulq_f64(f, half);
		small |= !(std::abs(pa_a) > 1E-250);
		pa_a = vgetq_lane_f64(h, 0) * pa_a;
		small |= !(std::abs(pa_a) > 1E-250);
		pa_a = vgetq_lane_f64(h, 1) * pa_a;
	};
	int b = a + 1;
	for (; b + 6 <= n; b += 6) {
		const float64x2_t f0 = f_of(b), f1 = f_of(b + 2), f2 = f_of(b + 4);
		apply(b, f0);
		apply(b + 2, f1);
		apply(b + 4, f2);
	}
	for (; b + 2 <= n; b += 2)
		apply(b, f_of(b));
	pa_b[a] = small || (vgetq_lane_u64(dead, 0) | vgetq_lane_u64(dead, 1)) ? 0.0 : pa_a;
	return b;
}
#endif

// JCP 139, 071103 (2013) for TFVC
// JCP 88, 2547 (1988) for Becke
std::array<double, 2> get_integration_weights(const int& num_centers,
	const int* proton_charges,
	const double* x_coordinates_bohr,
	const double* y_coordinates_bohr,
	const double* z_coordinates_bohr,
	const int& center_index,
	const double& x,
	const double& y,
	const double& z,
	vec& pa_b,
	vec& pa_tv,
	const vec& chi,
	const double *dist_ab_table)
{
	double mu_ab, nu_ab, f, dist_ab;
	double dist_a, dist_b;
	double vx, vy, vz;
	double R_a, R_b, u_ab, chi_mod;
#if !(defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64))
	double chi_becke;
#endif
	const double* chi_off, * bragg = constants::bragg_angstrom;
	const double& cut = constants::cutoff;
	//Called once per grid point: no allocation, and the distances to every centre
	//once instead of once per pair
	thread_local vec R_v, dist, pair_dist;
	if (R_v.size() < (size_t)num_centers) { R_v.resize(num_centers); dist.resize(num_centers); }
	for (int a = 0; a < num_centers; a++) {
		pa_b[a] = 1.0;
		pa_tv[a] = 1.0;
		R_v[a] = bragg[proton_charges[a]];
		vx = x_coordinates_bohr[a] - x;
		vy = y_coordinates_bohr[a] - y;
		vz = z_coordinates_bohr[a] - z;
		dist[a] = std::sqrt(vx * vx + vy * vy + vz * vz);
	}
	if (dist_ab_table == nullptr) {
		pair_dist.resize((size_t)num_centers * num_centers);
		for (int a = 0; a < num_centers; a++)
			for (int b = 0; b < num_centers; b++) {
				vx = x_coordinates_bohr[b] - x_coordinates_bohr[a];
				vy = y_coordinates_bohr[b] - y_coordinates_bohr[a];
				vz = z_coordinates_bohr[b] - z_coordinates_bohr[a];
				pair_dist[(size_t)a * num_centers + b] = std::sqrt(vx * vx + vy * vy + vz * vz);
			}
		dist_ab_table = pair_dist.data();
	}
#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64)
	//The Becke size adjustment u_ab depends only on the two elements: a table instead of three divisions per pair,
	//which were 16 % of the grid on a Cortex-A72; the armv7 Cortex-A53 divider is unpipelined too (grid setup 1.36x).
	//Same formula, same values. x64 keeps the divisions, faster there.
	static const std::vector<double> u_elem = [] {
		constexpr int nz = std::size(constants::bragg_angstrom);
		std::vector<double> u((size_t)nz * nz);
		for (int za = 0; za < nz; za++)
			for (int zb = 0; zb < nz; zb++) {
				const double cb = constants::bragg_angstrom[za] / constants::bragg_angstrom[zb];
				double v = (cb - 1.0) / (cb + 1.0);
				v = v / (v * v - 1.0);
				u[(size_t)za * nz + zb] = v > 0.5 ? 0.5 : v < -0.5 ? -0.5 : v;
			}
		return u;
	}();
	const double* u_row;
#endif

	if (chi.size() == 0) [[unlikely]] {
		for (int a = 0; a < num_centers; a++) {
			dist_a = dist[a];

			double &pa_b_a = pa_b[a];
			double &pa_tv_a = pa_tv[a];

			if (dist_a > constants::far_away) {
				pa_b_a = 0.0;
				pa_tv_a = 0.0;
				continue;
			}

			R_a = R_v[a];
			const double *dist_ab_row = dist_ab_table + (size_t)a * num_centers;
#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64)
			u_row = u_elem.data() + (size_t)proton_charges[a] * std::size(constants::bragg_angstrom);
#endif

#ifdef NSA2_BECKE_NEON
			for (int b = becke_pairs_neon(a, num_centers, dist.data(), R_v.data(), dist_ab_row, u_row, proton_charges, pa_b.data()); b < num_centers; b++) {
#else
			for (int b = a + 1; b < num_centers; b++) {
#endif
				double &pa_b_b = pa_b[b];
				double &pa_tv_b = pa_tv[b];

				dist_ab = dist_ab_row[b];
				dist_b = dist[b];
				R_b = R_v[b];

				mu_ab = (dist_a - dist_b) / dist_ab;

				if (std::abs(R_a - R_b) > cut) {
#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64)
					u_ab = u_row[proton_charges[b]];
#else
					chi_becke = R_a / R_b;
					u_ab = (chi_becke - 1.0) / (chi_becke + 1.0);
					u_ab = u_ab / (u_ab * u_ab - 1.0);

					// JCP 88, 2547 (1988), eq. A3
					if (u_ab > 0.5)
						u_ab = 0.5;
					else if (u_ab < -0.5)
						u_ab = -0.5;
#endif

					nu_ab = mu_ab + u_ab * (1.0 - mu_ab * mu_ab);
				}
				else
					nu_ab = mu_ab;

				f = 1.0 - f3(nu_ab);

				if (std::abs(f) < cut)
					pa_b_a = 0.0;
				else {
					if (pa_b_a > 1E-250 || pa_b_a < -1E-250)
						pa_b_a *= 0.5 * f;
					else
						pa_b_a = 0.0;
					if (pa_b_b > 1E-250 || pa_b_b < -1E-250)
						pa_b_b *= 0.5 * (2.0 - f);
					else
						pa_b_b = 0.0;
				}
			}
		}
	}
	else {
		for (int a = 0; a < num_centers; a++) {
			dist_a = dist[a];

			double &pa_b_a = pa_b[a];
			double &pa_tv_a = pa_tv[a];

			if (dist_a > constants::far_away) {
				pa_b_a = 0.0;
				pa_tv_a = 0.0;
				continue;
			}

			R_a = R_v[a];
			chi_off = chi.data() + a * num_centers;
			const double *dist_ab_row = dist_ab_table + (size_t)a * num_centers;
#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64)
			u_row = u_elem.data() + (size_t)proton_charges[a] * std::size(constants::bragg_angstrom);
#endif

			for (int b = a + 1; b < num_centers; b++) {
				double &pa_b_b = pa_b[b];
				double &pa_tv_b = pa_tv[b];

				dist_ab = dist_ab_row[b];
				dist_b = dist[b];
				R_b = R_v[b];

				// JCP 139, 071103 (2013), eq. 7
				// JCP 88, 2547 (1988), eq. 11
				mu_ab = (dist_a - dist_b) / dist_ab;

				chi_mod = *(chi_off + b) * (1.0 - mu_ab);

				nu_ab = 1.0 + mu_ab;

				nu_ab = (nu_ab - chi_mod) / (nu_ab + chi_mod);

				f = 1.0 - f4(nu_ab);

				if (std::abs(f) < cut)
					pa_tv_a = 0.0;
				else {
					//Reduce numerical jittering
					if (pa_tv_a > 1E-250 || pa_tv_a < -1E-250)
						pa_tv_a *= 0.5 * f;
					else
						pa_tv_a = 0.0;
					if (pa_tv_b > 1E-250 || pa_tv_b < -1E-250)
						pa_tv_b *= 0.5 * (2.0 - f);
					else
						pa_tv_b = 0.0;
				}


				if (std::abs(R_a - R_b) > cut) {
#if defined(__aarch64__) || defined(__arm__) || defined(_M_ARM64)
					u_ab = u_row[proton_charges[b]];
#else
					chi_becke = R_a / R_b;
					u_ab = (chi_becke - 1.0) / (chi_becke + 1.0);
					u_ab = u_ab / (u_ab * u_ab - 1.0);

					// JCP 88, 2547 (1988), eq. A3
					if (u_ab > 0.5)
						u_ab = 0.5;
					else if (u_ab < -0.5)
						u_ab = -0.5;
#endif

					nu_ab = mu_ab + u_ab * (1.0 - mu_ab * mu_ab);
				}
				else
					nu_ab = mu_ab;

				f = 1.0 - f3(nu_ab);

				if (std::abs(f) < cut)
					pa_b_a = 0.0;
				else {
					if (pa_b_a > 1E-250 || pa_b_a < -1E-250)
						pa_b_a *= 0.5 * f;
					else
						pa_b_a = 0.0;
					if (pa_b_b > 1E-250 || pa_b_b < -1E-250)
						pa_b_b *= 0.5 * (2.0 - f);
					else
						pa_b_b = 0.0;
				}
			}
		}
	}

	double w_becke = 0.0, w_tfvc = 0.0;
	for (int a = 0; a < num_centers; a++) {
		w_becke += pa_b[a];
		w_tfvc += pa_tv[a];
	}

	return { std::abs(w_becke) > cut ? pa_b[center_index] / w_becke : 1.0, std::abs(w_tfvc) > cut ? pa_tv[center_index] / w_tfvc : 1.0 };
}

double get_tfvc_weight(const int num_centers, const double* x_c, const double* y_c, const double* z_c, const int center_index,
	const double x, const double y, const double z, vec& pa, vec& dist, const vec& chi, const double* dist_ab)
{
	const double cut = constants::cutoff;
	for (int a = 0; a < num_centers; a++) {
		pa[a] = 1.0;
		const double vx = x_c[a] - x, vy = y_c[a] - y, vz = z_c[a] - z;
		dist[a] = std::sqrt(vx * vx + vy * vy + vz * vz);
	}
	for (int a = 0; a < num_centers; a++) {
		double& pa_a = pa[a];
		if (dist[a] > constants::far_away) {
			pa_a = 0.0;
			continue;
		}
		const double* chi_off = chi.data() + a * num_centers, * dist_ab_row = dist_ab + (size_t)a * num_centers;
		for (int b = a + 1; b < num_centers; b++) {
			double& pa_b = pa[b];
			const double mu_ab = (dist[a] - dist[b]) / dist_ab_row[b];
			const double chi_mod = *(chi_off + b) * (1.0 - mu_ab);
			double nu_ab = 1.0 + mu_ab;
			nu_ab = (nu_ab - chi_mod) / (nu_ab + chi_mod);
			const double f = 1.0 - f4(nu_ab);
			if (std::abs(f) < cut)
				pa_a = 0.0;
			else {
				if (pa_a > 1E-250 || pa_a < -1E-250)
					pa_a *= 0.5 * f;
				else
					pa_a = 0.0;
				if (pa_b > 1E-250 || pa_b < -1E-250)
					pa_b *= 0.5 * (2.0 - f);
				else
					pa_b = 0.0;
			}
		}
	}
	double w = 0.0;
	for (int a = 0; a < num_centers; a++) w += pa[a];
	return std::abs(w) > cut ? pa[center_index] / w : 1.0;
}

// TCA 106, 178 (2001), eq. 25
// we evaluate r_inner for s functions
const double get_r_inner(const double &max_error, const double &alpha_inner)
{
	double d = 1.9;

	double r = (d - log(1.0 / max_error)) * 2. / 3.;
	r = exp(r) / (alpha_inner);
	r = std::sqrt(r);

	return r;
}

std::pair<vec, vec> get_shsig_shpop(const int &atom_type) {
	vec shsig(constants::MBIS_function[atom_type], 0.0);
	vec shpop(constants::MBIS_function[atom_type], 0.0);

	switch (constants::MBIS_function[atom_type]) {
	case 0:
		err_not_impl_f("MBIS does not work with ghost atoms. Please dont do that to me!", std::cout);
		break;
	case 1:
		shsig[0] = 1.0 / (2 * atom_type);
		shpop[0] = atom_type;
		break;
	case 2:
		shsig[0] = 1.0 / (2 * atom_type);
		shpop[0] = 2;
		shsig[1] = 0.5;
		shpop[1] = atom_type - 2;
		break;
	case 3:
		shsig[0] = 1.0 / (2 * atom_type);
		shpop[0] = 2;
		shsig[1] = 1.0 / (2 * pow(atom_type, 0.5));
		shpop[1] = 8;
		shsig[2] = 0.5;
		shpop[2] = atom_type - 10;
		break;
	case 4:
		shsig[0] = 1.0 / (2 * atom_type);
		shpop[0] = 2;
		shsig[1] = 1.0 / (2 * pow(atom_type, constants::c_23));
		shpop[1] = 8;
		shsig[2] = 1.0 / (2 * pow(atom_type, constants::c_13));
		shpop[2] = 8;
		shsig[3] = 0.5;
		shpop[3] = atom_type - 18;
		break;
	case 5:
		shsig[0] = 1.0 / (2 * atom_type);
		shpop[0] = 2;
		shsig[1] = 1.0 / (2 * pow(atom_type, 0.25));
		shpop[1] = 8;
		shsig[2] = 1.0 / (2 * pow(atom_type, 0.5));
		shpop[2] = 8;
		shsig[3] = 1.0 / (2 * pow(atom_type, 0.75));
		shpop[3] = 18;
		shsig[4] = 0.5;
		shpop[4] = atom_type - 36;
		break;
	case 6:
		shsig[0] = 1.0 / (2 * atom_type);
		shpop[0] = 2;
		shsig[1] = 1.0 / (2 * pow(atom_type, 0.2));
		shpop[1] = 8;
		shsig[2] = 1.0 / (2 * pow(atom_type, 0.4));
		shpop[2] = 8;
		shsig[3] = 1.0 / (2 * pow(atom_type, 0.6));
		shpop[3] = 18;
		shsig[4] = 1.0 / (2 * pow(atom_type, 0.8));
		shpop[4] = 18;
		shsig[5] = 0.5;
		shpop[5] = atom_type - 54;
		break;
	case 7:
		shsig[0] = 1.0 / (2 * atom_type);
		shpop[0] = 2;
		for (int s = 1; s < 6; s++)
			shsig[s] = 1.0 / (2 * pow(atom_type, s / 6.0));
		shpop[1] = 8;
		shpop[2] = 8;
		shpop[3] = 18;
		shpop[4] = 18;
		shpop[5] = 32;
		shsig[6] = 0.5;
		shpop[6] = atom_type - 86;
		break;
	default:
		err_not_impl_f("MBIS does not work with more than 7 shells. Please dont do that to me!", std::cout);
		break;
	}
	//shells in ascending sigma hold the electrons of n = 1, 2, ... in Madelung order, (n-1)d and (n-2)f inside; NOS_MBIS_NOAUFBAU keeps the table above
	if (tuning("NOS_MBIS_NOAUFBAU") == nullptr) {
		const int n_of[] = { 1, 2, 2, 3, 3, 4, 3, 4, 5, 4, 5, 6, 4, 5, 6, 7, 5, 6, 7 }, cap[] = { 2, 2, 6, 2, 6, 2, 10, 6, 2, 10, 6, 2, 14, 10, 6, 2, 14, 10, 6 };
		std::sort(shsig.begin(), shsig.end());
		std::fill(shpop.begin(), shpop.end(), 0.0);
		for (int o = 0, left = atom_type; o < 19 && left > 0; o++) {
			const int e = std::min(left, cap[o]);
			shpop[std::min(n_of[o], static_cast<int>(shpop.size())) - 1] += e, left -= e;
		}
		//groups 3-12: all but NOS_MBIS_DVAL0 (default 0) of the ns electrons start in the (n-1) shell; an empty shell never refills
		const bool dblock = (atom_type >= 21 && atom_type <= 30) || (atom_type >= 39 && atom_type <= 48) || (atom_type >= 71 && atom_type <= 80) || (atom_type >= 103 && atom_type <= 112);
		const char *dval0 = tuning("NOS_MBIS_DVAL0");
		if (dblock) {
			const double seed = dval0 == nullptr ? 0.0 : std::min(atof(dval0), shpop.back());
			shpop[shpop.size() - 2] += shpop.back() - seed, shpop.back() = seed;
		}
	}
	return std::make_pair(shsig, shpop);
}

vec2 sigma_to_alpha(const std::pair<vec, vec> &sigma) {
	// Order here is 11, 12, 13, 21, 22, 23, 31, 32, 33
	vec2 shalpha(sigma.first.size(), vec(6, 0.0));

	for (int i = 0; i < sigma.first.size(); i++) {
		shalpha[i][0] = pow(sigma.first[i], -2);
		shalpha[i][3] = pow(sigma.first[i], -2);
		shalpha[i][5] = pow(sigma.first[i], -2);
	}

	return shalpha;
}
//SQUAREM (Varadhan, Roland, Scand. J. Stat. 35, 335 (2008)) on a fixed point x = F(x) that raises L: x1 = F(x0), x2 = F(x1), r = x1 - x0,
//v = x2 - 2 x1 + x0, x' = x0 - 2 a r + a^2 v with a = -|W r| / |W v| in [-amax, -1]. x' starts the next cycle (F(x') its x1) only if
//L(x') >= L(x1) - ltol or its residual is below that of x1, else x2 does: L summed on the atom grids is not exactly what EM raises and
//falls along the slow modes of a large system, the residual is the fixed-point merit. kind: 0 free, 1 kept positive, 2 taken from x2.
//e = |W r| / |W v| ~ 1 / (1 - rate) scales |x2 - x1| to |x2 - x*|. amax grows fourfold after an accepted step at the cap and shrinks
//fourfold after a rejected one (R SQUAREM); rej marks a pass whose x' was rejected, off the path the fit follows
struct squarem {
	int phase = 0;
	double amax = 1.0, L1 = 0.0, R1 = 0.0, e = 1.0;
	bool rej = false, capped = false;
	vec x0, x2;
	//x the input of a pass, f = F(x), L = L(x), res its residual; out the next input; true when x was an x1, the passes a convergence test may read
	bool step(const vec& x, const vec& f, const vec& w, const double L, const double res, const ivec& kind, vec& out, const double ltol = 0.0)
	{
		const int n = static_cast<int>(x.size());
		if (phase == 2) {
			rej = L < L1 - ltol && res >= R1;
			if (rej) out = x2, phase = 0;
			else x0 = x, out = f, phase = 1;
			if (capped) amax = rej ? std::max(1.0, amax / 4.0) : 4.0 * amax;
			return false;
		}
		rej = false;
		if (phase == 0) {
			x0 = x, out = f, phase = 1;
			return false;
		}
		x2 = f, L1 = L, R1 = res;
		vec r(n), v(n);
		double nr = 0.0, nv = 0.0;
		for (int i = 0; i < n; i++) {
			r[i] = x[i] - x0[i];
			v[i] = f[i] - 2.0 * x[i] + x0[i];
			nr += w[i] * w[i] * r[i] * r[i];
			nv += w[i] * w[i] * v[i] * v[i];
		}
		e = nv > 0.0 ? std::max(1.0, sqrt(nr / nv)) : amax;
		double a = -std::min(e, amax);
		out.resize(n);
		for (int k = 0; k < 30; k++, a = (a - 1.0) / 2.0) {
			bool ok = true;
			for (int i = 0; ok && i < n; i++) {
				out[i] = kind[i] == 2 ? f[i] : x0[i] - 2.0 * a * r[i] + a * a * v[i];
				ok = std::isfinite(out[i]) && (kind[i] != 1 || out[i] > 0.0);
			}
			if (ok) {
				capped = a == -amax, phase = 2;
				return true;
			}
		}
		out = f, phase = 0;
		return true;
	}
};
//eigenvectors V (columns, row-major) and ascending eigenvalues l of a packed symmetric 3x3 (11 12 13 22 23 33); NaN where dsyev fails
static void sym3_eig(const double *a, vec &V, vec &l)
{
	V = {a[0], a[1], a[2], a[1], a[3], a[4], a[2], a[4], a[5]};
	l.assign(3, 0.0);
	if (!try_make_Eigenvalues(V, l)) l.assign(3, std::numeric_limits<double>::quiet_NaN()), V = {1, 0, 0, 0, 1, 0, 0, 0, 1};
}
//packed V diag(l) V^T
static void sym3_pack(const vec &V, const vec &l, double *o)
{
	const int r[6] = {0, 0, 0, 1, 1, 2}, c[6] = {0, 1, 2, 1, 2, 2};
	for (int p = 0; p < 6; p++)
		o[p] = V[r[p] * 3] * l[0] * V[c[p] * 3] + V[r[p] * 3 + 1] * l[1] * V[c[p] * 3 + 1] + V[r[p] * 3 + 2] * l[2] * V[c[p] * 3 + 2];
}
//log (or exp) of a packed symmetric 3x3 (11 12 13 22 23 33) through its eigenvalues
static void sym3_map(const double *a, double *o, const bool to_log)
{
	vec V, l;
	sym3_eig(a, V, l);
	for (int i = 0; i < 3; i++) l[i] = to_log ? std::log(l[i]) : std::exp(l[i]);
	sym3_pack(V, l, o);
}
//clips the eigenvalues of a packed symmetric 3x3 to within e^lr of the middle one; false if that one is not positive
static bool sym3_clip(double *a, const double lr)
{
	vec V, l;
	sym3_eig(a, V, l);
	if (!(l[1] > 0)) return false;
	const double lo = l[1] * exp(-lr), hi = l[1] * exp(lr);
	if (l[0] >= lo && l[2] <= hi) return true;
	for (int i = 0; i < 3; i++) l[i] = std::min(hi, std::max(lo, l[i]));
	sym3_pack(V, l, a);
	return true;
}
static double vdot(const vec &a, const vec &b)
{
	double s = 0.0;
	for (int i = 0; i < static_cast<int>(a.size()); i++) s += a[i] * b[i];
	return s;
}
//A x for a row-major n x n A, n = x.size()
static vec symv(const vec &A, const vec &x)
{
	const int n = static_cast<int>(x.size());
	vec y(n, 0.0);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) y[i] += A[static_cast<size_t>(i) * n + j] * x[j];
	return y;
}
//|a / d| or |a d|, elementwise
static double scaled_norm(const vec &a, const vec &d, const bool divide)
{
	double s = 0.0;
	for (int i = 0; i < static_cast<int>(a.size()); i++) {
		const double v = divide ? a[i] / d[i] : a[i] * d[i];
		s += v * v;
	}
	return std::sqrt(s);
}

//-tune NOS_GRID_ECP_CORE (or NOS_GRID_ECP): MBIS/EMBIS take the spherical ECP core of an atom off the molecular grid and hand it
//to that atom's own shells on r = e^x, x uniform from ln 1e-5 to ln 40 bohr, weights 4 pi r^3 h rho_core(r)
static bool ECP_core_grid(const WFN &wavy, vec2 &core_r, vec2 &core_w, const bool debug, std::ostream &file)
{
	if (!tuning("NOS_GRID_ECP_CORE") && !tuning("NOS_GRID_ECP"))
		return false;
	const int ncen = wavy.get_ncen(), n = 400;
	const double x0 = log(1E-5), h = (log(40.0) - x0) / (n - 1);
	core_r.assign(ncen, vec());
	core_w.assign(ncen, vec());
	for (int j = 0; j < ncen; j++) {
		const int ecp = wavy.get_atom_ECP_electrons(j), c = wavy.get_atom_charge(j);
		if (ecp == 0)
			continue;
		Thakkar core(c, wavy.get_ECP_mode());
		Spherical_Gaussian_Density corr(c, wavy.get_ECP_mode());
		double sum = 0.0;
		for (int k = 0; k < n; k++) {
			const double r = exp(x0 + k * h), w = constants::FOUR_PI * r * r * r * h * (core.get_core_density(r, ecp) + corr.get_radial_density(r));
			if (abs(w) < 1E-16)
				continue;
			core_r[j].push_back(r);
			core_w[j].push_back(w);
			sum += w;
		}
		if (debug)
			file << "ECP core of atom " << j << ": " << core_r[j].size() << " radial points, " << sum << " electrons\n";
	}
	return true;
}

static double tuning_or(const char *v, const double d) { return v && *v ? atof(v) : d; }
//log radial grid of the per-atom residual Int |rho_A(out) - rho_A(in)|: r = e^x from 1e-5 to 100 bohr, weights r^3 h
static void residual_grid(vec &r, vec &w)
{
	const int n = 150;
	const double x0 = log(1E-5), h = (log(100.0) - x0) / (n - 1);
	r.resize(n), w.resize(n);
	for (int k = 0; k < n; k++)
		r[k] = exp(x0 + k * h), w[k] = r[k] * r[k] * r[k] * h;
}
//per 256-point chunk of ck: centre and radius of a sphere around its points, and its farthest point from the own atom
static vec chunk_bounds(const vec3 &grid, const ivec &num_grid_points, const ivec &ck, const vec &xyz)
{
	const int nck = static_cast<int>(ck.size()) / 2;
	vec cb(5 * static_cast<size_t>(nck), 0.0);
#pragma omp parallel for
	for (int c = 0; c < nck; c++) {
		const int i = ck[2 * c], p0 = ck[2 * c + 1], end = std::min(p0 + 256, num_grid_points[i]);
		const double *gx = grid[i][0].data(), *gy = grid[i][1].data(), *gz = grid[i][2].data();
		double *b = cb.data() + 5 * static_cast<size_t>(c), r2 = 0.0, h2 = 0.0;
		for (int p = p0; p < end; p++)
			b[0] += gx[p], b[1] += gy[p], b[2] += gz[p];
		for (int k = 0; k < 3; k++) b[k] /= end - p0;
		for (int p = p0; p < end; p++) {
			const double x = gx[p] - b[0], y = gy[p] - b[1], z = gz[p] - b[2], u = gx[p] - xyz[3 * i], v = gy[p] - xyz[3 * i + 1], w = gz[p] - xyz[3 * i + 2];
			r2 = std::max(r2, x * x + y * y + z * z), h2 = std::max(h2, u * u + v * v + w * w);
		}
		b[3] = std::sqrt(r2), b[4] = std::sqrt(h2);
	}
	return cb;
}
//the shells a chunk evaluates, atom by atom as the full loop does: shell s of atom j stays when |pf_s| e^(-kmin_s d), d the closest the chunk
//comes to j, reaches eps times the own atom's smallest pro-density there, sum max(pf, 0) e^(-kmax rhi). That is below rho0, so a dropped
//shell moves no share by more than eps. pf e^(-k r) bounds the shell for kmin <= k <= kmax: 1/sigma for MBIS, the root eigenvalues of alpha for EMBIS
static void screen_chunks(const ivec &ck, const vec &cb, const vec &xyz, const ivec &soff, const vec &pf, const vec &kmin, const vec &kmax, const double eps, ivec2 &lst)
{
	const int nck = static_cast<int>(ck.size()) / 2, ncen = static_cast<int>(soff.size()) - 1;
	lst.resize(nck);
#pragma omp parallel for schedule(dynamic, 16)
	for (int c = 0; c < nck; c++) {
		const int i = ck[2 * c];
		const double *b = cb.data() + 5 * static_cast<size_t>(c);
		double own = 0.0;
		for (int s = soff[i]; s < soff[i + 1]; s++)
			own += std::max(pf[s], 0.0) * exp(-kmax[s] * b[4]);
		lst[c].clear();
		for (int j = 0; j < ncen; j++) {
			const double x = b[0] - xyz[3 * j], y = b[1] - xyz[3 * j + 1], z = b[2] - xyz[3 * j + 2], d = std::max(0.0, std::sqrt(x * x + y * y + z * z) - b[3]);
			for (int s = soff[j]; s < soff[j + 1]; s++)
				if (j == i || std::abs(pf[s]) * exp(-kmin[s] * d) >= eps * own)
					lst[c].push_back(s);
		}
	}
}

// grids here are the total_grid in the SF calculator functions, just as a not to myself and future me
//Implemented according to the modified Multiwfn version by FJR and Anker
std::vector<std::pair<vec, vec>> make_MBIS_vectors(
	const WFN &wavy,
	const vec3 &grid,
	const ivec &num_grid_points,
	const bool debug,
	std::ostream &file,
	const std::vector<std::pair<vec, vec>> &start,
	const double crit0,
	int *sweeps,
	const int mix0,
	std::ostream *trace)
{
	using sp_vec = std::vector<std::pair<vec, vec>>;
	const double crit = tuning_or(tuning("NOS_MBIS_CRIT"), crit0), f0 = tuning_or(tuning("NOS_MBIS_START"), 1.0);
	const int mix = static_cast<int>(tuning_or(tuning("NOS_MBIS_MIX"), mix0)), maxit = static_cast<int>(tuning_or(tuning("NOS_MBIS_MAXIT"), 500));
	const double lstall = tuning_or(tuning("NOS_MBIS_LSTALL"), 1E-7), ltol = tuning_or(tuning("NOS_MBIS_LTOL"), 1E-4);
	const int max_reseed = static_cast<int>(tuning_or(tuning("NOS_MBIS_RESEED"), 0));
	const double merge = tuning_or(tuning("NOS_MBIS_MERGE"), 0.3), qtol = tuning_or(tuning("NOS_MBIS_QTOL"), std::min(5E-4, 50 * crit));
	const double twin = tuning_or(tuning("NOS_MBIS_TWIN"), 0.02), bfgs = tuning_or(tuning("NOS_MBIS_BFGS"), 3.0), kn = tuning_or(tuning("NOS_MBIS_KILLN"), 0.5);
	const int qwin = static_cast<int>(tuning_or(tuning("NOS_MBIS_QWIN"), 10));
	const bool or_test = tuning("NOS_MBIS_OR") != nullptr, qstop = mix > 0 && tuning("NOS_MBIS_NOQSTOP") == nullptr;
	const int newton = static_cast<int>(tuning_or(tuning("NOS_MBIS_NEWTON"), 1)), ngate = static_cast<int>(tuning_or(tuning("NOS_MBIS_NGATE"), 30)), nmax = static_cast<int>(tuning_or(tuning("NOS_MBIS_NMAX"), 3000));
	squarem sq;
	bool nw_active = false, nw_dead = false, nw_stop = false;
	int nrej = 0;
	double delta = 1.0, L_k = 0.0, gn_k = 0.0, mu = 0.0, pred = 0.0, sn = 0.0, ratio = 0.0;
	vec x_k;
	ivec act, aat, cmp;
	vec g_k, lam, cc, dsc, s_nw, H, V;
	std::ostream *tr = debug ? &file : trace;
	const auto atoms = wavy.get_atoms();
	vec charges(atoms.size(), 0.0);
	vec last_charges(atoms.size(), 0.0);
	vec zeros_6(6, 0.0);
	sp_vec sig_pop_vector = start;
	if (start.empty())
		for (const auto &atom : atoms) {
			sig_pop_vector.emplace_back(get_shsig_shpop(atom.get_charge()));
			for (int s = 0; s < static_cast<int>(sig_pop_vector.back().first.size()); s++)
				sig_pop_vector.back().first[s] *= f0;
		}
	sp_vec copy_of_input = sig_pop_vector;
	sp_vec best;
	double varmax = 0, varsig = 0, res = 0, dq = 0, Lq = 0.0, best_L = 0.0, L_ref = std::numeric_limits<double>::lowest();
	int ra = 0, reseeds = 0, it_ref = 0, qok = 0, nq = 0, qhold = 0;
	vec rr, rw, l1(atoms.size()), qh((qwin + 1) * (atoms.size() + 1));
	residual_grid(rr, rw);
	// Cache atom coordinates and charges to avoid repeated function calls
	const int ncen = wavy.get_ncen();
	vec atom_coords(ncen * 3);
	ivec nshell_cache(ncen);
	ivec ECP_els(ncen);
	std::vector<Thakkar> ECP_electron_helper;
	std::vector<Spherical_Gaussian_Density> ECP_correction_helper;
	for (int j = 0; j < ncen; j++) {
		atom_coords[j * 3 + 0] = atoms[j].get_coordinate(0);
		atom_coords[j * 3 + 1] = atoms[j].get_coordinate(1);
		atom_coords[j * 3 + 2] = atoms[j].get_coordinate(2);
		const int c = atoms[j].get_charge();
		nshell_cache[j] = constants::MBIS_function[c];
		ECP_electron_helper.emplace_back(c, wavy.get_ECP_mode());
		ECP_correction_helper.emplace_back(c, wavy.get_ECP_mode());
		ECP_els[j] = atoms[j].get_ECP_electrons();
	}
	ivec soff(ncen + 1, 0);
	for (int j = 0; j < ncen; j++)
		soff[j + 1] = soff[j] + nshell_cache[j];
	//per-atom stride of the lanes and of own: the most shells any atom here has, 7 from Fr on
	const int ms = *std::max_element(nshell_cache.begin(), nshell_cache.end());
	//Atom A's moments integrate w_A rho over A's own grid with the plain atom weights (HORTON's local WPart),
	//so no Becke cells are needed. NOS_MBIS_BECKE sums every grid with the Becke weights instead.
	const bool becke = tuning("NOS_MBIS_BECKE") != nullptr;
	//NOS_EXP_CRT: the CRT exp instead of exp_kernel, to measure the two against each other
	const bool crt_exp = tuning("NOS_EXP_CRT") != nullptr;
	vec2 core_r, core_w;
	const bool core1d = ECP_core_grid(wavy, core_r, core_w, debug, file);
	if (core1d)
		for (int j = 0; j < ncen; j++)
			ECP_els[j] = 0;
	//the density plus the ECP cores does not change between the passes, as corrected_dens in make_EMBIS_tensors
	vec2 rtot(ncen);
#pragma omp parallel for schedule(dynamic, 1)
	for (int i = 0; i < ncen; i++) {
		rtot[i] = grid[i][7];
		const double *gx = grid[i][0].data(), *gy = grid[i][1].data(), *gz = grid[i][2].data();
		for (int p = 0; p < num_grid_points[i]; p++)
			for (int j = 0; j < ncen; j++) {
				if (ECP_els[j] <= 0) continue;
				const double dx = gx[p] - atom_coords[3 * j], dy = gy[p] - atom_coords[3 * j + 1], dz = gz[p] - atom_coords[3 * j + 2], d2 = dx * dx + dy * dy + dz * dz;
				if (d2 > constants::far_away_sq) continue;
				const double r = std::sqrt(d2);
				rtot[i][p] += ECP_electron_helper[j].get_core_density(r, ECP_els[j]) + ECP_correction_helper[j].get_radial_density(r);
			}
	}
	//fixed 256-point chunks, chunk k summed in lane k % nl and the lanes in order: the sums do not depend on the thread count
	ivec ck;
	for (int i = 0; i < ncen; i++)
		for (int p = 0; p < num_grid_points[i]; p += 256)
			ck.push_back(i), ck.push_back(p);
	const int nck = static_cast<int>(ck.size()) / 2, nl = std::max(1, std::min(128, nck)), lw = ncen * 2 * ms + 1;
	vec lanes(static_cast<size_t>(nl) * lw);
	//NOS_MBIS_SCREEN: the share a shell must reach in a chunk to be evaluated there, see screen_chunks; 0 evaluates them all
	const double screen = tuning_or(tuning("NOS_MBIS_SCREEN"), 1E-6);
	const vec cb = chunk_bounds(grid, num_grid_points, ck, atom_coords);
	ivec sat(soff[ncen]);
	ivec2 lst;
	for (int j = 0; j < ncen; j++)
		for (int s = soff[j]; s < soff[j + 1]; s++) sat[s] = j;
	//trust-region Newton on b = ln sigma and N of the shells holding electrons. The EM moments give the gradient,
	//dL/db = S/sigma - 3P, dL/dN = P/N - 1; the Hessian is Int rho (d2rho0/rho0 - drho0 drho0/rho0^2), row A on A's grid
	auto nw_g = [&](const vec &x, const vec &f) {
		vec g(2 * act.size());
		for (int k = 0; k < static_cast<int>(act.size()); k++) {
			const int t = act[k];
			g[2 * k] = 3 * f[t + 1] * (exp(f[t] - x[t]) - 1);
			g[2 * k + 1] = x[t + 1] > 0 ? f[t + 1] / x[t + 1] - 1 : 0.0;
		}
		return g;
	};
	auto nw_eig = [&]() {
		const int n = static_cast<int>(dsc.size());
		V.resize(static_cast<size_t>(n) * n), lam.resize(n), cc.assign(n, 0.0);
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) V[static_cast<size_t>(i) * n + j] = H[static_cast<size_t>(i) * n + j] / (dsc[i] * dsc[j]);
		make_Eigenvalues(V, lam);
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) cc[j] += V[static_cast<size_t>(i) * n + j] * g_k[i] / dsc[i];
		gn_k = std::sqrt(vdot(cc, cc));
	};
	auto nw_at = [&](const vec &x, const vec &f) {
		act.clear(), aat.clear(), cmp.assign(soff[ncen], -1);
		for (int j = 0; j < ncen; j++)
			for (int g = soff[j]; g < soff[j + 1]; g++)
				if (x[2 * g + 1] > 1E-8) cmp[g] = static_cast<int>(act.size()), act.push_back(2 * g), aat.push_back(j);
		const int n = 2 * static_cast<int>(act.size());
		if (n > nmax || n == 0) return false;
		x_k = x, g_k = nw_g(x, f);
		//rc: beyond it a shell is below the 1E-20 every sum drops anyway (ln 1E20 = 46.05)
		vec sg(soff[ncen]), pr(soff[ncen]), rc(soff[ncen]);
		for (int g = 0; g < soff[ncen]; g++)
			sg[g] = exp(x[2 * g]), pr[g] = x[2 * g + 1] * constants::INV_EIGHT_PI / (sg[g] * sg[g] * sg[g]), rc[g] = sg[g] * (log(std::abs(pr[g])) + 46.06);
		H.assign(static_cast<size_t>(n) * n, 0.0);
#pragma omp parallel for schedule(dynamic, 1)
		for (int i = 0; i < ncen; i++) {
			int k0 = -1, nr = 0;
			for (int s = 0; s < nshell_cache[i]; s++)
				if (cmp[soff[i] + s] >= 0) nr++, k0 = k0 < 0 ? cmp[soff[i] + s] : k0;
			if (nr == 0) continue;
			vec B(static_cast<size_t>(2 * nr) * n, 0.0), fk(soff[ncen]), uk(soff[ncen]), ev(2 * soff[ncen]), ag(soff[ncen]), ex(soff[ncen]);
			ivec kk(soff[ncen]), ei(2 * soff[ncen]), sl(soff[ncen]);
			int m = 0;
			auto add = [&](const double W, const double rho0) {
				int ne = 0;
				for (int q = 0; q < m; q++) {
					const double a = fk[q] / rho0;
					if (a < 1E-10) continue;
					const int k = kk[q], l = k - k0;
					ei[ne] = 2 * k, ev[ne++] = a * (uk[q] - 3);
					ei[ne] = 2 * k + 1, ev[ne++] = a / x[act[k] + 1];
					if (l < 0 || l >= nr) continue;
					double *rb = B.data() + static_cast<size_t>(2 * l) * n;
					rb[2 * k] += W * a * ((uk[q] - 3) * (uk[q] - 3) - uk[q]);
					rb[2 * k + 1] += W * a * (uk[q] - 3) / x[act[k] + 1];
					rb[n + 2 * k] += W * a * (uk[q] - 3) / x[act[k] + 1];
				}
				for (int q = 0; q < ne; q++) {
					const int r = ei[q] - 2 * k0;
					if (r < 0 || r >= 2 * nr) continue;
					double *rb = B.data() + static_cast<size_t>(r) * n;
					const double we = W * ev[q];
					for (int c = 0; c < ne; c++)
						rb[ei[c]] -= we * ev[c];
				}
			};
			const double *w = grid[i][3].data(), *dn = rtot[i].data(), *gx = grid[i][0].data(), *gy = grid[i][1].data(), *gz = grid[i][2].data();
			for (int p = 0; p < num_grid_points[i]; p++) {
				int ns = 0;
				for (int j = 0; j < ncen; j++) {
					const double dx = gx[p] - atom_coords[3 * j], dy = gy[p] - atom_coords[3 * j + 1], dz = gz[p] - atom_coords[3 * j + 2], d2 = dx * dx + dy * dy + dz * dz;
					if (d2 > constants::far_away_sq) continue;
					const double r = std::sqrt(d2);
					for (int s = soff[j]; s < soff[j + 1]; s++) {
						if (r > rc[s]) continue;
						sl[ns] = s, ag[ns++] = -r / sg[s];
					}
				}
				//the exponentials of the point in one vector loop, as in the EM pass
				if (crt_exp)
					for (int k = 0; k < ns; k++)
						ex[k] = exp(ag[k]);
				else {
#pragma omp simd
					for (int k = 0; k < ns; k++)
						ex[k] = exp_kernel(ag[k]);
				}
				double rho0 = 0.0;
				m = 0;
				for (int k = 0; k < ns; k++) {
					const int s = sl[k];
					const double v = pr[s] * ex[k];
					if (abs(v) < 1e-20) continue;
					rho0 += v;
					if (cmp[s] >= 0) kk[m] = cmp[s], fk[m] = v, uk[m++] = -ag[k];
				}
				if (rho0 > 0.0) add(w[p] * dn[p], rho0);
			}
			for (int q = 0; core1d && q < static_cast<int>(core_r[i].size()); q++) {
				double rho0 = 0.0;
				m = 0;
				for (int s = soff[i]; s < soff[i + 1]; s++) {
					const double v = pr[s] * exp(-core_r[i][q] / sg[s]);
					rho0 += v;
					if (cmp[s] >= 0) kk[m] = cmp[s], fk[m] = v, uk[m++] = core_r[i][q] / sg[s];
				}
				if (rho0 > 0.0) add(core_w[i][q], rho0);
			}
			std::copy(B.begin(), B.end(), H.begin() + static_cast<size_t>(2 * k0) * n);
		}
		for (int i = 0; i < n; i++)
			for (int j = i + 1; j < n; j++) H[static_cast<size_t>(i) * n + j] = H[static_cast<size_t>(j) * n + i] = 0.5 * (H[static_cast<size_t>(i) * n + j] + H[static_cast<size_t>(j) * n + i]);
		dsc.resize(n);
		for (int k = 0; k < n; k++)
			dsc[k] = std::sqrt(std::max(std::abs(H[static_cast<size_t>(k) * n + k]), k % 2 ? 1E-3 : 1.0));
		nw_eig();
		return true;
	};
	//BFGS update of H along the accepted step while the active set holds, H+ s = g(x) - g_k: the Hessian is built once per active set
	auto nw_up = [&](const vec &x, const vec &gv) {
		for (int g = 0; g < soff[ncen]; g++)
			if ((x[2 * g + 1] > 1E-8) != (cmp[g] >= 0)) return false;
		const int n = static_cast<int>(gv.size());
		vec y(n), b = symv(H, s_nw);
		for (int i = 0; i < n; i++) y[i] = g_k[i] - gv[i], b[i] = -b[i];
		const double ys = vdot(y, s_nw), sb = vdot(s_nw, b);
		if (!(ys > 0 && sb > 0) || (bfgs > 0 && ys > bfgs * sb)) return false;
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) H[static_cast<size_t>(i) * n + j] += b[i] * b[j] / sb - y[i] * y[j] / ys;
		x_k = x, g_k = gv;
		nw_eig();
		return true;
	};
	//the step maximises g s + s H s / 2 within |D s| <= delta, D the root of the Hessian diagonal: (mu - H~) y = g~ in the eigenbasis
	vec xn;
	auto nw_solve = [&]() {
		const int n = static_cast<int>(lam.size()), na = n / 2;
		auto yn = [&](const double m) {
			double t = 0.0;
			for (int k = 0; k < n; k++)
				if (m - lam[k] > 0) t += cc[k] * cc[k] / ((m - lam[k]) * (m - lam[k]));
			return std::sqrt(t);
		};
		mu = 0.0;
		if (!(lam[n - 1] < 0 && yn(0.0) <= delta)) {
			double lo = std::max(lam[n - 1], 0.0), hi = lo + std::sqrt(vdot(cc, cc)) / delta;
			for (int b = 0; b < 100; b++) {
				const double m = 0.5 * (lo + hi);
				if (yn(m) > delta) lo = m;
				else hi = m;
			}
			mu = hi;
		}
		vec c(n);
		for (int k = 0; k < n; k++)
			c[k] = mu - lam[k] > 0 ? cc[k] / (mu - lam[k]) : 0.0;
		s_nw = symv(V, c);
		for (int k = 0; k < n; k++)
			s_nw[k] /= dsc[k];
		//a small shell the full step empties while EM shrinks it as well sits on its bound N = 0: it is emptied outright.
		//One factor for the rest of the step: |d ln sigma| <= 1 and every other N above half
		ivec kill(na, 0);
		int nk = 0;
		double t = 1.0;
		for (int k = 0; k < na; k++) {
			const double N = x_k[act[k] + 1];
			if (N < (N + s_nw[2 * k + 1] < -N ? kn : 0.1) && N + s_nw[2 * k + 1] < 0 && g_k[2 * k + 1] < 0) {
				kill[k] = 1, nk++, s_nw[2 * k] = 0.0;
				continue;
			}
			if (std::abs(s_nw[2 * k]) > 1.0) t = std::min(t, 1.0 / std::abs(s_nw[2 * k]));
			if (s_nw[2 * k + 1] < 0) t = std::min(t, -0.5 * N / s_nw[2 * k + 1]);
		}
		for (int k = 0; k < n; k++)
			s_nw[k] *= t;
		for (int k = 0; k < na; k++)
			if (kill[k]) s_nw[2 * k + 1] = -x_k[act[k] + 1];
		pred = vdot(g_k, s_nw) + 0.5 * vdot(s_nw, symv(H, s_nw));
		sn = scaled_norm(s_nw, dsc, false);
		xn = x_k;
		vec dqa(ncen, 0.0);
		double dw = 0.0;
		for (int k = 0; k < na; k++) {
			xn[act[k]] += s_nw[2 * k], xn[act[k] + 1] += s_nw[2 * k + 1];
			dqa[aat[k]] += s_nw[2 * k + 1];
			dw = std::max(dw, x_k[act[k] + 1] * std::abs(s_nw[2 * k]));
		}
		double dqm = 0.0;
		for (int j = 0; j < ncen; j++)
			dqm = std::max(dqm, std::abs(dqa[j]));
		nw_stop = mu == 0.0 && t == 1.0 && dqm < crit && dw < crit;
		if (tr) *tr << "MBIS newton: ratio " << ratio << " pred " << pred << " delta " << delta << " mu " << mu << " lmax " << lam[n - 1] << " gnorm " << gn_k << " dq " << dqm << " t " << t << " n " << n << " emptied " << nk << "\n";
	};
	for (int it = 0; it < maxit; it++) {
		if (sweeps) *sweeps = it + 1;
		for (int j = 0; j < ncen; j++) {
			std::fill(sig_pop_vector[j].first.begin(), sig_pop_vector[j].first.end(), 0.0);
			std::fill(sig_pop_vector[j].second.begin(), sig_pop_vector[j].second.end(), 0.0);
		}
		if (it == 0) file << "Starting MBIS iterations..." << std::endl;
		else if (tr) *tr << "MBIS iteration: " << it << " max charge change: " << varmax << " residual: " << res << " at atom " << ra << " dq: " << dq << " e: " << sq.e << " L: " << std::setprecision(10) << Lq << std::setprecision(6) << std::endl;
		varmax = 0.0, varsig = 0.0, res = 0.0, dq = 0.0;
		std::fill(lanes.begin(), lanes.end(), 0.0);
		vec isg(soff[ncen]), pf(soff[ncen]), rc(soff[ncen]);
		for (int j = 0; j < ncen; j++)
			for (int shell = 0; shell < nshell_cache[j]; shell++) {
				const int s = soff[j] + shell;
				const double sigval = 1.0 / copy_of_input[j].first[shell];
				isg[s] = sigval, pf[s] = copy_of_input[j].second[shell] * constants::INV_EIGHT_PI * sigval * sigval * sigval;
				rc[s] = copy_of_input[j].first[shell] * (log(std::abs(pf[s])) + 46.06);
			}
		screen_chunks(ck, cb, atom_coords, soff, pf, isg, isg, screen, lst);
#pragma omp parallel
		{
			const int no = becke ? ncen : 1;
			vec rho(256), d(256), ex(256), scr(256), own(no * ms * 256), od(no * 256);
			double density, rho0, r0s, temp_res, *pop, *si;
#pragma omp for schedule(dynamic, 1)
			for (int l = 0; l < nl; l++) for (int c = l; c < nck; c += nl) {
				const int i = ck[2 * c], p0 = ck[2 * c + 1], np = std::min(p0 + 256, num_grid_points[i]) - p0;
				double *acc = lanes.data() + static_cast<size_t>(l) * lw;
				//5 is the becke weight, 3 the atom weight, rtot the density with the ECP cores, GridIndex X = 0, Y = 1, Z = 2
				const double *b_weight = grid[i][becke ? 5 : 3].data() + p0, *dens = rtot[i].data() + p0, *gx = grid[i][0].data() + p0, *gy = grid[i][1].data() + p0, *gz = grid[i][2].data() + p0, *dc = d.data();
				const int j0 = becke ? 0 : i, j1 = becke ? ncen : i + 1, *ls = lst[c].data(), nls = static_cast<int>(lst[c].size());
				std::fill(rho.begin(), rho.end(), 0.0);
				std::fill(own.begin(), own.end(), 0.0);
				//the chunk's shells in atom order, each over all points at once, so every point still sums its shells in list order
				for (int k = 0, jl = -1; k < nls; k++) {
					const int s = ls[k], j = sat[s];
					const bool mine = j >= j0 && j < j1;
					if (j != jl) {
						jl = j;
						const double ax = atom_coords[j * 3], ay = atom_coords[j * 3 + 1], az = atom_coords[j * 3 + 2];
						double *dj = mine ? od.data() + (j - j0) * 256 : d.data();
#pragma omp simd
						for (int p = 0; p < np; p++) {
							const double x = gx[p] - ax, y = gy[p] - ay, z = gz[p] - az, dsq = x * x + y * y + z * z;
							dj[p] = dsq > constants::far_away_sq ? 1e10 : std::sqrt(dsq);
						}
						dc = dj;
					}
					const double ps = pf[s], is = isg[s], r = rc[s];
					double *o = mine ? own.data() + ((j - j0) * ms + s - soff[j]) * 256 : scr.data();
					//points beyond rc drop out below, the clamp only keeps their exponential out of the subnormals
#pragma omp simd
					for (int p = 0; p < np; p++)
						ex[p] = std::max(-dc[p] * is, -700.0);
					if (crt_exp)
						for (int p = 0; p < np; p++)
							ex[p] = exp(ex[p]);
					else
#pragma omp simd
						for (int p = 0; p < np; p++)
							ex[p] = exp_kernel(ex[p]);
#pragma omp simd
					for (int p = 0; p < np; p++) {
						const double t = ps * ex[p];
						o[p] = dc[p] > r || abs(t) < 1e-20 ? 0.0 : t;
						rho[p] += o[p];
					}
				}
				for (int p = 0; p < np; p++) {
					rho0 = rho[p];
					if (rho0 == 0.0)
						continue; // Avoid division by zero, if rho0 is zero, the point does not contribute to the integral
					density = b_weight[p] * dens[p];
					r0s = 0.0;
					for (int q = 0; q < (j1 - j0) * ms; q++)
						r0s += own[q * 256 + p];
					acc[lw - 1] += density * r0s / rho0 * log(rho0);
					for (int j = j0; j < j1; j++) {
						si = acc + j * 2 * ms;
						pop = si + ms;
						for (int shell = 0; shell < nshell_cache[j]; shell++) {
							r0s = own[((j - j0) * ms + shell) * 256 + p];
							if (r0s == 0)
								continue;
							temp_res = density * r0s / rho0;
							si[shell] += temp_res * od[(j - j0) * 256 + p];
							pop[shell] += temp_res;
						}
					}
				}
			}
		}
		//L = Int rho ln rho0 - N0 at the input, the objective each EM step raises, summed as each atom's share rho0_A / rho0 on that
		//atom's grid: the quadrature of the moments, so the SQUAREM safeguard and the L-stall test see the step EM takes
		Lq = 0.0;
		for (int l = 0; l < nl; l++) {
			const double *acc = lanes.data() + static_cast<size_t>(l) * lw;
			Lq += acc[lw - 1];
			for (int j = 0; j < ncen; j++)
				for (int shell = 0; shell < nshell_cache[j]; shell++) {
					sig_pop_vector[j].first[shell] += acc[j * 2 * ms + shell];
					sig_pop_vector[j].second[shell] += acc[j * 2 * ms + ms + shell];
				}
		}
		//the 1D core splits over the atom's own shells only: the other atoms' promolecular density is negligible inside the core
		for (int j = 0; core1d && j < ncen; j++)
			for (int k = 0; k < static_cast<int>(core_r[j].size()); k++) {
				const double r = core_r[j][k], *si = copy_of_input[j].first.data(), *pop = copy_of_input[j].second.data();
				double r0[7], rho0 = 0.0;
				for (int shell = 0; shell < nshell_cache[j]; shell++) {
					r0[shell] = pop[shell] * constants::INV_EIGHT_PI / (si[shell] * si[shell] * si[shell]) * exp(-r / si[shell]);
					rho0 += r0[shell];
				}
				if (rho0 == 0.0)
					continue;
				Lq += core_w[j][k] * log(rho0);
				for (int shell = 0; shell < nshell_cache[j]; shell++) {
					const double t = core_w[j][k] * r0[shell] / rho0;
					sig_pop_vector[j].first[shell] += t * r;
					sig_pop_vector[j].second[shell] += t;
				}
			}
		//back to the cycle main loop, we updated sig and pop based on information loss :)
		for (int j = 0; j < ncen; j++)
			Lq -= vec_sum(copy_of_input[j].second);

		for (int i = 0; i < ncen; i++) {
			for (int shell = 0; shell < nshell_cache[i]; shell++) {
				double &s = sig_pop_vector[i].first[shell];
				const double p = sig_pop_vector[i].second[shell], s_in = copy_of_input[i].first[shell];
				s = p > 0 ? s / (3.0 * p) : s_in;
				varsig = std::max(varsig, std::abs(s - s_in));
			}
			//the populations hold the ECP core, so Z - N is the charge
			charges[i] = wavy.get_atom_charge(i) - vec_sum(sig_pop_vector[i].second);
			varmax = std::max(varmax, std::abs(charges[i] - last_charges[i]));
			dq = std::max(dq, std::abs(vec_sum(sig_pop_vector[i].second) - vec_sum(copy_of_input[i].second)));
			err_checkf(std::isfinite(charges[i]), "MBIS diverged: the charge of atom " + std::to_string(i) + " is not finite", file);
			if (debug)
				file << "Atom " << std::setw(3) << i << " charge: " << charges[i] << "\n";
		}
		//res: the largest change of a pro-atom density, Int |rho_A(out) - rho_A(in)| in electrons (4 pi / 8 pi = 0.5); it bounds
		//the change of the charge and is blind to shells trading population at equal density and to the width of an empty shell
#pragma omp parallel for
		for (int i = 0; i < ncen; i++) {
			l1[i] = 0.0;
			for (int k = 0; k < static_cast<int>(rr.size()); k++) {
				double d = 0.0;
				for (int shell = 0; shell < nshell_cache[i]; shell++) {
					const double so = sig_pop_vector[i].first[shell], si = copy_of_input[i].first[shell];
					d += sig_pop_vector[i].second[shell] / (so * so * so) * exp(-rr[k] / so) - copy_of_input[i].second[shell] / (si * si * si) * exp(-rr[k] / si);
				}
				l1[i] += rw[k] * std::abs(d);
			}
			l1[i] *= 0.5;
		}
		for (int i = 0; i < ncen; i++)
			if (l1[i] > res) res = l1[i], ra = i;
		//two shells of one atom at nearly one width are one shell: the split of their population is a flat direction EM crawls along and
		//leaves wherever the start sends it. Merge them, population summed and <r> = 3 sigma kept, the freed shell stays empty
		bool merged = false;
		for (int j = 0; merge > 0 && j < ncen; j++) {
			const double mg = l1[j] > 1E-3 ? twin : merge;
			if (mg <= 0) continue;
			vec &si = sig_pop_vector[j].first, &pop = sig_pop_vector[j].second;
			for (int a = 0; a < nshell_cache[j]; a++)
				for (int b = a + 1; b < nshell_cache[j]; b++)
					if (pop[a] > 1E-8 && pop[b] > 1E-8 && std::abs(log(si[a] / si[b])) < mg) {
						if (tr) *tr << "MBIS: atom " << j << " shells " << si[a] << "/" << pop[a] << " and " << si[b] << "/" << pop[b] << " merged at iteration " << it << ", L: " << std::setprecision(10) << Lq << std::setprecision(6) << "\n";
						si[a] = (pop[a] * si[a] + pop[b] * si[b]) / (pop[a] + pop[b]);
						pop[a] += pop[b], pop[b] = 0.0, merged = true;
					}
		}
		if (merged) {
			best.clear();
			L_ref = std::numeric_limits<double>::lowest(), it_ref = it, nq = qhold = 0, nw_active = false;
			copy_of_input = sig_pop_vector;
			last_charges = charges;
			sq = squarem();
			continue;
		}
		//ln sigma and population of every shell, the ln sigma rows weighed by the population so an empty shell drops out and keeps its EM step.
		//Only the pass from an x1 is tested, against e res: res alone stops plain EM early where it crawls. A flat maximum keeps e res up
		//long after L stopped: res below 10 crit and L up by less than lstall in 100 iterations stop it as well. The charges are what is
		//used: e dq, the charge change still to come, below crit in two tested passes in a row (one small dq can be a charge turning round)
		//stops once res is below the merge gate, whatever the core shells still trade
		vec xo;
		bool test = mix == 0, off = false;
		if (mix > 0) {
			vec x, f, w;
			ivec kind;
			for (int j = 0; j < ncen; j++)
				for (int shell = 0; shell < nshell_cache[j]; shell++) {
					const double p = sig_pop_vector[j].second[shell];
					x.push_back(log(copy_of_input[j].first[shell])); x.push_back(copy_of_input[j].second[shell]);
					f.push_back(log(sig_pop_vector[j].first[shell])); f.push_back(p);
					w.push_back(p); w.push_back(1.0);
					kind.push_back(p > 1E-8 ? 0 : 2); kind.push_back(p > 1E-8 ? 1 : 2);
				}
			nw_stop = false;
			if (!nw_active) {
				test = sq.step(x, f, w, Lq, res, kind, xo, ltol);
				off = sq.rej;
				//SQUAREM brings the fit near the maximum, Newton finishes it: the gate is a small EM step or ngate passes
				if (newton && !becke && !nw_dead && !sq.rej && (res < 1E-2 || it >= ngate)) {
					if (nw_at(x, f)) {
						L_k = Lq, delta = 1.0, nrej = 0, ratio = 0.0;
						nw_solve();
						xo = xn, nw_active = true, test = false;
					}
					else nw_dead = true;
				}
			}
			else {
				//x is the trial x_k + s: kept when the rise of L by the trapezoid rule on the gradient is a tenth of the model's prediction
				//and the grid sum of L did not fall, or held while the gradient fell
				const vec gv = nw_g(x, f);
				const double gn = scaled_norm(gv, dsc, true);
				ratio = pred > 0 ? 0.5 * (vdot(g_k, s_nw) + vdot(gv, s_nw)) / pred : 0.0;
				if ((pred > 0 && ratio >= 0.1 && Lq >= L_k - ltol) || (Lq >= L_k - ltol && gn < gn_k)) {
					if (pred > 0 && ratio > 0.75 && sn > 0.9 * delta) delta = std::min(2 * delta, 10.0);
					else if (pred > 0 && ratio < 0.25) delta = 0.25 * sn;
					nrej = 0, L_k = Lq;
					if ((ratio >= 0.5 && nw_up(x, gv)) || nw_at(x, f)) nw_solve(), xo = xn;
					else xo = x, nw_active = false, nw_dead = true, sq = squarem();
				}
				else {
					nrej++, delta = 0.25 * sn, off = true;
					if (delta < 1E-6 || nrej >= 4)
						xo = x_k, nw_active = false, nw_dead = true, sq = squarem();
					else nw_solve(), xo = xn;
				}
				test = false;
			}
		}
		//the charges are the result: none moved by more than qtol over the last qwin passes while L rose by less than ltol, in three passes
		//in a row, stops the fit at any pass. Along a flat valley the charges creep on, which no residual of one pass sees; on a ridge
		//the charges stand still for tens of passes while L still climbs, before they turn. A pass from a rejected x' is not recorded
		if (!off) {
			std::copy(charges.begin(), charges.end(), qh.begin() + (nq % (qwin + 1)) * (ncen + 1));
			qh[(nq % (qwin + 1)) * (ncen + 1) + ncen] = Lq;
			const int q0 = ((nq + 1) % (qwin + 1)) * (ncen + 1);
			double qd = nq < qwin ? 1.0 : 0.0, dl = 0.0;
			for (int i = 0; nq >= qwin && i < ncen; i++)
				qd = std::max(qd, std::abs(charges[i] - qh[q0 + i]));
			for (int k = 0; nq >= qwin && k <= qwin; k++)
				dl = std::max(dl, std::abs(qh[k * (ncen + 1) + ncen] - qh[q0 + ncen]));
			qhold = qd < qtol && dl < ltol ? qhold + 1 : 0, nq++;
		}
		if (test) qok = qstop && res < 1E-3 && it - it_ref >= 6 && sq.e * dq < crit ? qok + 1 : 0;
		if (or_test ? varmax < crit || varsig < crit : (qstop && qhold >= 3) || nw_stop || (test && (sq.e * res < crit || qok >= 2 || (res < 10 * crit && it - it_ref >= 100 && Lq - L_ref < lstall)))) {
			//two shells of one atom at one width keep the ratio of their responsibilities under EM and never part, a lower maximum or a saddle
			//(SMEM, Ueda et al., Neural Comput. 12, 2109 (2000)): merge them, split the widest shell with the freed one, iterate on, keep the higher L
			bool split = false;
			if (!best.empty() && Lq <= best_L) {
				sig_pop_vector = best, Lq = best_L;
				for (int i = 0; i < ncen; i++)
					charges[i] = wavy.get_atom_charge(i) - vec_sum(sig_pop_vector[i].second);
			}
			else if (!or_test && reseeds < max_reseed) {
				sp_vec t = sig_pop_vector;
				for (int j = 0; j < ncen; j++) {
					vec &si = t[j].first, &pop = t[j].second;
					const int n = nshell_cache[j];
					for (int a = 0; a < n; a++)
						for (int b = a + 1; b < n; b++)
							if (std::abs(log(si[a] / si[b])) < 1E-2) {
								int o = 0;
								for (int s = 1; s < n; s++)
									if (s != b && si[s] > si[o]) o = s;
								pop[a] += pop[b];
								pop[b] = pop[o] /= 2.0;
								si[b] = si[o] * 1.2, si[o] /= 1.2;
								split = true, a = b = n;
							}
				}
				if (split) {
					if (tr) *tr << "MBIS: shells of one width merged and the widest split at L: " << std::setprecision(10) << Lq << std::setprecision(6) << std::endl;
					best = sig_pop_vector, best_L = Lq, reseeds++;
					L_ref = std::numeric_limits<double>::lowest(), it_ref = it, nq = qhold = 0, nw_active = false;
					copy_of_input = t;
					last_charges = charges;
					sq = squarem();
					continue;
				}
			}
			if (tr) *tr << "MBIS converged after " << it << " iterations, L: " << std::setprecision(10) << Lq << std::setprecision(6) << "\n";
			for (int i = 0; tr && i < ncen; i++)
				*tr << "MBIS charge " << i << ": " << std::setprecision(10) << charges[i] << std::setprecision(6) << "\n";
			const std::streamsize pr = file.precision();
			file << "MBIS converged with max charge change: " << std::scientific << varmax << ", max sig change: " << varsig << ", residual: " << res << std::fixed << std::setprecision(7) << " and L: " << Lq << std::setprecision(pr) << std::endl;
			file << "Promolecular charges:\n";
			for (int i = 0; i < wavy.get_ncen(); i++) {
				file << "Atom " << std::setw(3) << i << ": " << charges[i] << "\n";
			}
			if (tr)
				for (int j = 0; j < ncen; j++) {
					*tr << "Atom " << j << " sigma/pop:";
					for (int shell = 0; shell < nshell_cache[j]; shell++) *tr << " " << sig_pop_vector[j].first[shell] << "/" << sig_pop_vector[j].second[shell];
					*tr << "\n";
				}
			return sig_pop_vector;
		}
		if (test && it - it_ref >= 100)
			L_ref = Lq, it_ref = it;
		copy_of_input = sig_pop_vector;
		for (int j = 0, t = 0; mix > 0 && j < ncen; j++)
			for (int shell = 0; shell < nshell_cache[j]; shell++, t += 2) {
				copy_of_input[j].first[shell] = exp(xo[t]);
				copy_of_input[j].second[shell] = xo[t + 1];
			}
		last_charges = charges;

	}
	if (!best.empty() && best_L >= Lq)
		sig_pop_vector = best, Lq = best_L;
	const std::streamsize pr = file.precision();
	file << "MBIS NOT converged after " << maxit << " iterations with max charge change: " << std::scientific << varmax << ", max sig change: " << varsig << ", residual: " << res << std::fixed << std::setprecision(7) << " and L: " << Lq << std::setprecision(pr) << std::endl << "Returning last iteration results." << std::endl << "BE CAREFUL WITH THESE RESULTS, THEY MIGHT NOT BE RELIABLE!" << std::endl;
	for (int i = 0; tr && i < ncen; i++)
		*tr << "MBIS charge " << i << ": " << std::setprecision(10) << charges[i] << std::setprecision(6) << "\n";
	if (tr)
		for (int j = 0; j < ncen; j++) {
			*tr << "Atom " << j << " sigma/pop:";
			for (int shell = 0; shell < nshell_cache[j]; shell++) *tr << " " << sig_pop_vector[j].first[shell] << "/" << sig_pop_vector[j].second[shell];
			*tr << "\n";
		}
	return sig_pop_vector;
}

// grids here are the total_grid in the SF calculator functions, just as a not to myself and future me
//Implemented according to the modified Multiwfn version by FJR and Anker
std::vector<std::pair<vec2, vec>> make_EMBIS_tensors(
	const WFN &wavy,
	const vec3 &grid,
	const ivec &num_grid_points,
	const bool debug,
	const std::vector<std::pair<vec, vec>> MBIS_vectors,
	std::ostream &file,
	const std::vector<std::pair<vec2, vec>> &start,
	const double crit0,
	int *sweeps,
	const int mix0,
	std::ostream *trace)
{
	using sp_vec = std::vector<std::pair<vec2, vec>>;
	const double crit = tuning_or(tuning("NOS_MBIS_CRIT"), crit0), f0 = tuning_or(tuning("NOS_MBIS_START"), 1.0);
	const int mix = static_cast<int>(tuning_or(tuning("NOS_MBIS_MIX"), mix0)), maxit = static_cast<int>(tuning_or(tuning("NOS_MBIS_MAXIT"), 500));
	const double lstall = tuning_or(tuning("NOS_MBIS_LSTALL"), 1E-7), ltol = tuning_or(tuning("NOS_MBIS_LTOL"), 1E-4);
	const bool or_test = tuning("NOS_MBIS_OR") != nullptr, qstop = mix > 0 && tuning("NOS_MBIS_NOQSTOP") == nullptr;
	const double qtol = tuning_or(tuning("NOS_MBIS_QTOL"), std::min(5E-4, 50 * crit));
	const double bfgs = tuning_or(tuning("NOS_MBIS_BFGS"), 3.0), kn = tuning_or(tuning("NOS_MBIS_KILLN"), 0.5);
	const int qwin = static_cast<int>(tuning_or(tuning("NOS_MBIS_QWIN"), 10));
	squarem sq;
	std::ostream *tr = debug ? &file : trace;
	auto atoms = wavy.get_atoms();
	vec charges(atoms.size(), 0.0);
	vec last_charges(atoms.size(), 0.0);
	double varmax = 0, varsig = 0, res = 0, dq = 0, Lq = 0.0, L_ref = std::numeric_limits<double>::lowest();
	int it_ref = 0, qok = 0, nq = 0, qhold = 0;
	int ra = 0;
	vec rr, rw, l1(atoms.size()), qh((qwin + 1) * (atoms.size() + 1));
	residual_grid(rr, rw);
	sp_vec sig_pop_vector = start;
	vec zeros_6(6, 0.0);
	sp_vec tens1, tens2;
	if (start.empty() && MBIS_vectors.size() == 0) {
		for (auto &atom : atoms) {
			const auto sp = get_shsig_shpop(atom.get_charge());
			sig_pop_vector.emplace_back(std::make_pair(sigma_to_alpha(sp), sp.second));
		}
	}
	else if (start.empty()) {
		for (auto &vector : MBIS_vectors) {
			sig_pop_vector.emplace_back(std::make_pair(sigma_to_alpha(vector), vector.second));
		}
	}
	//NOS_MBIS_START=f scales the start widths by f, alpha by 1/f^2
	for (int j = 0; start.empty() && j < static_cast<int>(sig_pop_vector.size()); j++)
		for (int s = 0; s < static_cast<int>(sig_pop_vector[j].first.size()); s++)
			for (int c = 0; c < 6; c++)
				sig_pop_vector[j].first[s][c] /= f0 * f0;
	sp_vec copy_of_input = sig_pop_vector;

	const int ncen = wavy.get_ncen();
	//int grid_inex = 0;
	vec atom_coords(ncen * 3);
	ivec nshell_cache(ncen);
	ivec ECP_els(ncen);
	std::vector<Thakkar> ECP_electron_helper;
	std::vector<Spherical_Gaussian_Density> ECP_correction_helper;
	ivec has_ECP(ncen);
	for (int j = 0; j < ncen; j++) {
		atom_coords[j * 3 + 0] = atoms[j].get_coordinate(0);
		atom_coords[j * 3 + 1] = atoms[j].get_coordinate(1);
		atom_coords[j * 3 + 2] = atoms[j].get_coordinate(2);
		const int c = atoms[j].get_charge();
		nshell_cache[j] = constants::MBIS_function[c];
		ECP_electron_helper.emplace_back(c, wavy.get_ECP_mode());
		ECP_correction_helper.emplace_back(c, wavy.get_ECP_mode());
		ECP_els[j] = atoms[j].get_ECP_electrons();
		has_ECP[j] = (atoms[j].get_ECP_electrons() > 0);
	}
	//per-atom stride of the lanes, own and og, as in make_MBIS_vectors
	const int ms = *std::max_element(nshell_cache.begin(), nshell_cache.end());
	vec2 core_r, core_w;
	const bool core1d = ECP_core_grid(wavy, core_r, core_w, debug, file);
	vec lx(110), ly(110), lz(110), lw(110);
	lebedev_sphere ls;
	ls.ld_by_order(110, lx.data(), ly.data(), lz.data(), lw.data());
	for (int j = 0; core1d && j < ncen; j++)
		has_ECP[j] = 0;
	vec2 corrected_dens(ncen);
#pragma omp parallel for schedule(dynamic,1)
	for (int i = 0; i < ncen; i++) {
		const int end = num_grid_points[i];
		const double *gx = grid[i][0].data(), *gy = grid[i][1].data(), *gz = grid[i][2].data();
		corrected_dens[i] = grid[i][7];

		double tmp = 0.0, density = 0.0, rho0 = 0.0, temp_res = 0.0, r0s = 0.0, dist;
		int j, ind, *ECP_els_j;
		double *d_local;
		vec dx(ncen * 3);
		double d_cache[6] = { 0.0 };


		for (int point = 0; point < end; point++) {
			// Pre-load grid coordinates once instead of accessing multiple times
			const double gx_pt = gx[point];
			const double gy_pt = gy[point];
			const double gz_pt = gz[point];

			for (j = 0; j < ncen; j++) {
				if (!has_ECP[j])
					continue; // Skip ECP correction if not needed, most points will skip this, so it should be a good optimization
				ind = j * 3;
				d_local = dx.data() + ind;
				d_local[0] = gx_pt - atom_coords[ind + 0];
				d_local[1] = gy_pt - atom_coords[ind + 1];
				d_local[2] = gz_pt - atom_coords[ind + 2];
				d_cache[0] = d_local[0] * d_local[0];
				d_cache[1] = d_local[0] * d_local[1];
				d_cache[2] = d_local[0] * d_local[2];
				d_cache[3] = d_local[1] * d_local[1];
				d_cache[4] = d_local[1] * d_local[2];
				d_cache[5] = d_local[2] * d_local[2];
				const double dist_sq = d_cache[0] + d_cache[3] + d_cache[5];
				// Check distance squared first to avoid sqrt for far away points
				if (dist_sq > constants::far_away_sq)
					continue;

				dist = std::sqrt(dist_sq);
				ECP_els_j = &ECP_els[j];
				corrected_dens[i][point] += ECP_electron_helper[j].get_core_density(dist, *ECP_els_j) + ECP_correction_helper[j].get_radial_density(dist);
			}
		}
	}
	//as in make_MBIS_vectors: A's own grid with the atom weights, unless NOS_MBIS_BECKE
	const bool becke = tuning("NOS_MBIS_BECKE") != nullptr;
	const bool crt_exp = tuning("NOS_EXP_CRT") != nullptr;
	//fixed 256-point chunks summed lane by lane and the lanes in order, as in make_MBIS_vectors
	ivec ck;
	for (int i = 0; i < ncen; i++)
		for (int p = 0; p < num_grid_points[i]; p += 256)
			ck.push_back(i), ck.push_back(p);
	const int nck = static_cast<int>(ck.size()) / 2, nl = std::max(1, std::min(128, nck)), nw = ncen * 7 * ms + 1;
	vec lanes(static_cast<size_t>(nl) * nw);
	//trust-region Newton on the six alpha components and N of the shells holding electrons, as in make_MBIS_vectors. With u = d d^T and m_c = 2 off the diagonal,
	//v_c = dln rho0_s/dalpha_c = m_c/2 ((alpha^-1)_c - u_c/g): dL/dalpha_c = m_c/2 P (alpha^-1 - alpha_EM^-1)_c, dL/dN = P/N - 1
	const int newton = static_cast<int>(tuning_or(tuning("NOS_MBIS_NEWTON"), 1)), ngate = static_cast<int>(tuning_or(tuning("NOS_MBIS_NGATE"), 30)), nmax = static_cast<int>(tuning_or(tuning("NOS_MBIS_NMAX"), 3000));
	const int ci[6] = { 0, 0, 0, 1, 1, 2 }, cj[6] = { 0, 1, 2, 1, 2, 2 }, dg[3] = { 0, 3, 5 }, f9[9] = { 0, 1, 2, 1, 3, 4, 2, 4, 5 };
	const double mc[6] = { 1, 2, 2, 1, 2, 1 };
	bool nw_active = false, nw_dead = false, nw_stop = false;
	int nrej = 0;
	double delta = 1.0, L_k = 0.0, gn_k = 0.0, mu = 0.0, pred = 0.0, sn = 0.0, ratio = 0.0, best_res = DBL_MAX;
	sp_vec x_k, xn, best;
	vec best_q;
	int it = 0, best_it = 0;
	ivec act, aat, cmp, soff(ncen + 1, 0);
	for (int j = 0; j < ncen; j++)
		soff[j + 1] = soff[j] + nshell_cache[j];
	const double screen = tuning_or(tuning("NOS_MBIS_SCREEN"), 1E-6), lr = log(tuning_or(tuning("NOS_MBIS_ANISO"), 20.0));
	const vec cb = chunk_bounds(grid, num_grid_points, ck, atom_coords);
	ivec sat(soff[ncen]);
	ivec2 lst;
	vec spf(soff[ncen]), kmin(soff[ncen]), kmax(soff[ncen]);
	for (int j = 0; j < ncen; j++)
		for (int s = soff[j]; s < soff[j + 1]; s++) sat[s] = j;
	vec g_k, lam, cc, dsc, s_nw, H, V, Hs;
	auto inv3 =[](const double *a, double *b) {
		const double D = a[0] * a[3] * a[5] - a[0] * a[4] * a[4] - a[3] * a[2] * a[2] - a[5] * a[1] * a[1] + 2 * a[1] * a[2] * a[4];
		b[0] = (a[3] * a[5] - a[4] * a[4]) / D, b[1] = (a[2] * a[4] - a[1] * a[5]) / D, b[2] = (a[1] * a[4] - a[2] * a[3]) / D;
		b[3] = (a[0] * a[5] - a[2] * a[2]) / D, b[4] = (a[2] * a[1] - a[0] * a[4]) / D, b[5] = (a[0] * a[3] - a[1] * a[1]) / D;
		return D;
	};
	auto pd3 = [](const double *a) {
		return a[0] > 0 && a[0] * a[3] - a[1] * a[1] > 0 && a[0] * a[3] * a[5] - a[0] * a[4] * a[4] - a[3] * a[2] * a[2] - a[5] * a[1] * a[1] + 2 * a[1] * a[2] * a[4] > 0;
	};
	auto nw_g = [&](const sp_vec &x, const sp_vec &f) {
		vec g(7 * act.size());
		for (int k = 0; k < static_cast<int>(act.size()); k++) {
			const int j = aat[k], s = act[k] - soff[j];
			const double p = f[j].second[s];
			double a[6], e[6];
			inv3(x[j].first[s].data(), a), inv3(f[j].first[s].data(), e);
			for (int c = 0; c < 6; c++)
				g[7 * k + c] = 0.5 * mc[c] * p * (a[c] - e[c]);
			g[7 * k + 6] = x[j].second[s] > 0 ? p / x[j].second[s] - 1 : 0.0;
		}
		return g;
	};
	//the Hessian is Int rho (d2rho0/rho0 - drho0 drho0/rho0^2), row A on A's grid; d2ln rho0_s/dalpha_c dalpha_e = m_c m_e u_c u_e/(4 g^3) - tr(alpha^-1 E_c alpha^-1 E_e)/2
	auto nw_at = [&](const sp_vec &x, const sp_vec &f) {
		act.clear(), aat.clear(), cmp.assign(soff[ncen], -1);
		for (int j = 0; j < ncen; j++)
			for (int s = 0; s < nshell_cache[j]; s++)
				if (x[j].second[s] > 1E-8) cmp[soff[j] + s] = static_cast<int>(act.size()), act.push_back(soff[j] + s), aat.push_back(j);
		const int n = 7 * static_cast<int>(act.size());
		if (n > nmax || n == 0) return false;
		x_k = x, g_k = nw_g(x, f);
		vec al(6 * soff[ncen]), ai(6 * soff[ncen]), dp(soff[ncen]), nn(soff[ncen]);
		for (int j = 0; j < ncen; j++)
			for (int s = 0; s < nshell_cache[j]; s++) {
				const int t = soff[j] + s;
				std::copy(x[j].first[s].begin(), x[j].first[s].end(), al.begin() + 6 * t);
				nn[t] = x[j].second[s], dp[t] = nn[t] * constants::INV_EIGHT_PI * std::sqrt(inv3(al.data() + 6 * t, ai.data() + 6 * t));
				if (!(std::abs(dp[t]) >= constants::cutoff)) dp[t] = 0.0;
			}
		H.assign(static_cast<size_t>(n) * n, 0.0);
#pragma omp parallel for schedule(dynamic, 1)
		for (int i = 0; i < ncen; i++) {
			int k0 = -1, nr = 0;
			for (int s = soff[i]; s < soff[i + 1]; s++)
				if (cmp[s] >= 0) nr++, k0 = k0 < 0 ? cmp[s] : k0;
			if (nr == 0) continue;
			vec B(static_cast<size_t>(7 * nr) * n, 0.0), fk(soff[ncen]), gk(soff[ncen]), uu(6 * ncen), ev(7 * soff[ncen]), gq(soff[ncen]), ex(soff[ncen]);
			ivec kk(soff[ncen]), ui(soff[ncen]), ei(soff[ncen]), sl(soff[ncen]), su(soff[ncen]);
			int m = 0, ns = 0, nu = 0;
			double rho0 = 0.0;
			//at collects the shells of atom j within reach of the point, fin takes their exponentials in one vector loop
			auto at = [&](const int j, const double dx, const double dy, const double dz) {
				double *u = uu.data() + 6 * nu;
				u[0] = dx * dx, u[1] = dx * dy, u[2] = dx * dz, u[3] = dy * dy, u[4] = dy * dz, u[5] = dz * dz;
				for (int s = soff[j]; s < soff[j + 1]; s++) {
					const double *a = al.data() + 6 * s;
					const double g2 = a[0] * u[0] + a[3] * u[3] + a[5] * u[5] + 2 * (a[1] * u[1] + a[2] * u[2] + a[4] * u[4]);
					if (g2 > 1764.0 || dp[s] == 0.0) continue;
					sl[ns] = s, su[ns] = nu, gq[ns++] = std::sqrt(g2);
				}
				nu++;
			};
			auto fin = [&]() {
				if (crt_exp)
					for (int k = 0; k < ns; k++)
						ex[k] = exp(-gq[k]);
				else {
#pragma omp simd
					for (int k = 0; k < ns; k++)
						ex[k] = exp_kernel(-gq[k]);
				}
				rho0 = 0.0, m = 0;
				for (int k = 0; k < ns; k++) {
					const int s = sl[k];
					const double v = dp[s] * ex[k];
					rho0 += v;
					if (cmp[s] >= 0) kk[m] = cmp[s], fk[m] = v, gk[m] = gq[k], ui[m++] = su[k];
				}
				ns = 0, nu = 0;
			};
			auto add = [&](const double W) {
				int ne = 0;
				for (int q = 0; q < m; q++) {
					const double a = fk[q] / rho0;
					if (a < 1E-6) continue;
					const int k = kk[q], l = k - k0, t = act[k];
					const double *u = uu.data() + 6 * ui[q], *A = ai.data() + 6 * t;
					double v[6];
					for (int c = 0; c < 6; c++)
						v[c] = 0.5 * mc[c] * (A[c] - u[c] / gk[q]), ev[7 * ne + c] = a * v[c];
					ev[7 * ne + 6] = a / nn[t], ei[ne++] = 7 * k;
					if (l < 0 || l >= nr) continue;
					double *rb = B.data() + static_cast<size_t>(7 * l) * n + 7 * k;
					const double g3 = 0.25 / (gk[q] * gk[q] * gk[q]);
					for (int c = 0; c < 6; c++) {
						for (int e = 0; e < 6; e++)
							rb[c * n + e] += W * a * (mc[c] * mc[e] * u[c] * u[e] * g3 + v[c] * v[e]);
						rb[c * n + 6] += W * a * v[c] / nn[t];
						rb[6 * n + c] += W * a * v[c] / nn[t];
					}
				}
				for (int q = 0; q < ne; q++) {
					const int r = ei[q] - 7 * k0;
					if (r < 0 || r >= 7 * nr) continue;
					for (int c = 0; c < 7; c++) {
						double *rb = B.data() + static_cast<size_t>(r + c) * n;
						const double we = W * ev[7 * q + c];
						for (int d = 0; d < ne; d++) {
							double *o = rb + ei[d];
							const double *e = ev.data() + 7 * d;
							for (int x = 0; x < 7; x++)
								o[x] -= we * e[x];
						}
					}
				}
			};
			const double *w = grid[i][3].data(), *dn = corrected_dens[i].data(), *gx = grid[i][0].data(), *gy = grid[i][1].data(), *gz = grid[i][2].data();
			for (int p = 0; p < num_grid_points[i]; p++) {
				for (int j = 0; j < ncen; j++) {
					const double dx = gx[p] - atom_coords[3 * j], dy = gy[p] - atom_coords[3 * j + 1], dz = gz[p] - atom_coords[3 * j + 2];
					if (dx * dx + dy * dy + dz * dz <= constants::far_away_sq) at(j, dx, dy, dz);
				}
				fin();
				if (rho0 > 0.0) add(w[p] * dn[p]);
			}
			for (int q = 0; core1d && q < static_cast<int>(core_r[i].size()); q++)
				for (int l = 0; l < 110; l++) {
					at(i, core_r[i][q] * lx[l], core_r[i][q] * ly[l], core_r[i][q] * lz[l]);
					fin();
					if (rho0 > 0.0) add(core_w[i][q] * lw[l]);
				}
			std::copy(B.begin(), B.end(), H.begin() + static_cast<size_t>(7 * k0) * n);
		}
		for (int k = 0; k < n / 7; k++) {
			const double *A = ai.data() + 6 * act[k], p = f[aat[k]].second[act[k] - soff[aat[k]]];
			for (int c = 0; c < 6; c++)
				for (int e = 0; e < 6; e++) {
					const int a = ci[c], b = cj[c], r = ci[e], t = cj[e];
					H[static_cast<size_t>(7 * k + c) * n + 7 * k + e] -= 0.5 * mc[e] * p * (A[f9[3 * r + a]] * A[f9[3 * b + t]] + (a != b ? A[f9[3 * r + b]] * A[f9[3 * a + t]] : 0.0));
				}
		}
		for (int i = 0; i < n; i++)
			for (int j = i + 1; j < n; j++) H[static_cast<size_t>(i) * n + j] = H[static_cast<size_t>(j) * n + i] = 0.5 * (H[static_cast<size_t>(i) * n + j] + H[static_cast<size_t>(j) * n + i]);
		dsc.resize(n);
		for (int k = 0; k < n; k++) {
			const double *a = al.data() + 6 * act[k / 7];
			const int c = k % 7;
			dsc[k] = std::sqrt(std::max(std::abs(H[static_cast<size_t>(k) * n + k]), c == 6 ? 1E-3 : 1.0 / (a[dg[ci[c]]] * a[dg[cj[c]]])));
		}
		Hs.resize(H.size());
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) Hs[static_cast<size_t>(i) * n + j] = H[static_cast<size_t>(i) * n + j] / (dsc[i] * dsc[j]);
		lam.resize(0);
		gn_k = scaled_norm(g_k, dsc, true);
		return true;
	};
	//BFGS update of H along the accepted step while the active set holds, H+ s = g(x) - g_k: the Hessian is built once per active set
	auto nw_up = [&](const sp_vec &x, const vec &gv) {
		for (int j = 0; j < ncen; j++)
			for (int s = 0; s < nshell_cache[j]; s++)
				if ((x[j].second[s] > 1E-8) != (cmp[soff[j] + s] >= 0)) return false;
		const int n = static_cast<int>(gv.size());
		vec y(n), b = symv(H, s_nw);
		for (int i = 0; i < n; i++) y[i] = g_k[i] - gv[i], b[i] = -b[i];
		const double ys = vdot(y, s_nw), sb = vdot(s_nw, b);
		if (!(ys > 0 && sb > 0) || (bfgs > 0 && ys > bfgs * sb)) return false;
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) H[static_cast<size_t>(i) * n + j] += b[i] * b[j] / sb - y[i] * y[j] / ys;
		x_k = x, g_k = gv;
		Hs.resize(H.size());
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) Hs[static_cast<size_t>(i) * n + j] = H[static_cast<size_t>(i) * n + j] / (dsc[i] * dsc[j]);
		lam.resize(0);
		gn_k = scaled_norm(g_k, dsc, true);
		return true;
	};
	auto nw_solve = [&]() {
		const int n = static_cast<int>(dsc.size()), na = n / 7;
		vec gs(n), L(Hs.size());
		for (int k = 0; k < n; k++)
			gs[k] = g_k[k] / dsc[k];
		for (int k = 0; k < static_cast<int>(Hs.size()); k++)
			L[k] = -Hs[k];
		//a negative definite Hessian needs no eigenvectors: the Newton step, or the dogleg from the Cauchy point towards it when it leaves the trust region; mu > 0 marks a boundary step
		mu = 0.0;
		if (cholesky_factor(L, n) == 0) {
			s_nw = gs;
			cholesky_solve(L, n, s_nw);
			if (std::sqrt(vdot(s_nw, s_nw)) > delta) {
				const double gg = vdot(gs, gs), f = gg / -vdot(gs, symv(Hs, gs));
				vec sc(n), p(n);
				for (int k = 0; k < n; k++)
					sc[k] = gs[k] * f, p[k] = s_nw[k] - sc[k];
				if (std::sqrt(vdot(sc, sc)) >= delta)
					for (int k = 0; k < n; k++)
						s_nw[k] = gs[k] * (delta / std::sqrt(gg));
				else {
					const double a = vdot(p, p), b = vdot(sc, p), c = vdot(sc, sc) - delta * delta, z = (-b + std::sqrt(b * b - a * c)) / a;
					for (int k = 0; k < n; k++)
						s_nw[k] = sc[k] + p[k] * z;
				}
				mu = 1.0;
			}
			for (int k = 0; k < n; k++)
				s_nw[k] /= dsc[k];
		}
		else {
			if (static_cast<int>(lam.size()) != n) {
				V = Hs, lam.resize(n), cc.assign(n, 0.0);
				make_Eigenvalues(V, lam);
				for (int i = 0; i < n; i++)
					for (int j = 0; j < n; j++) cc[j] += V[static_cast<size_t>(i) * n + j] * gs[i];
			}
			auto yn = [&](const double m) {
				double t = 0.0;
				for (int k = 0; k < n; k++)
					if (m - lam[k] > 0) t += cc[k] * cc[k] / ((m - lam[k]) * (m - lam[k]));
				return std::sqrt(t);
			};
			if (!(lam[n - 1] < 0 && yn(0.0) <= delta)) {
				double lo = std::max(lam[n - 1], 0.0), hi = lo + std::sqrt(vdot(cc, cc)) / delta;
				for (int b = 0; b < 100; b++) {
					const double m = 0.5 * (lo + hi);
					if (yn(m) > delta) lo = m;
					else hi = m;
				}
				mu = hi;
			}
			vec c(n);
			for (int k = 0; k < n; k++)
				c[k] = mu - lam[k] > 0 ? cc[k] / (mu - lam[k]) : 0.0;
			s_nw = symv(V, c);
			for (int k = 0; k < n; k++)
				s_nw[k] /= dsc[k];
		}
		//a small shell the full step empties while EM shrinks it as well sits on its bound N = 0: it is emptied outright and cuts no other step
		ivec kill(na, 0);
		int nk = 0;
		for (int k = 0; k < na; k++) {
			const double N = x_k[aat[k]].second[act[k] - soff[aat[k]]];
			if (N < (N + s_nw[7 * k + 6] < -N ? kn : 0.1) && N + s_nw[7 * k + 6] < 0 && g_k[7 * k + 6] < 0) {
				kill[k] = 1, nk++, s_nw[7 * k + 6] = -N;
				std::fill(s_nw.begin() + 7 * k, s_nw.begin() + 7 * k + 6, 0.0);
			}
		}
		//each other shell's step is cut on its own: alpha stays within e^-2..e^2 of its start along any direction, N above half
		const vec s0 = s_nw;
		double t = 1.0;
		int kt = -1;
		for (int k = 0; k < na; k++) {
			if (kill[k]) continue;
			const int j = aat[k], s = act[k] - soff[j];
			const double *a = x_k[j].first[s].data();
			double tk = 1.0;
			for (int b = 0; b < 60; b++, tk *= 0.5) {
				double lo[6], hi[6];
				for (int e = 0; e < 6; e++)
					lo[e] = (1 - exp(-2.0)) * a[e] + tk * s_nw[7 * k + e], hi[e] = (exp(2.0) - 1) * a[e] - tk * s_nw[7 * k + e];
				if (pd3(lo) && pd3(hi) && tk * s_nw[7 * k + 6] >= -0.5 * x_k[j].second[s]) break;
			}
			for (int e = 0; e < 7; e++)
				s_nw[7 * k + e] *= tk;
			if (tk < t) t = tk, kt = k;
		}
		pred = vdot(g_k, s_nw) + 0.5 * vdot(s_nw, symv(H, s_nw));
		if (!(pred > 0)) {
			for (int k = 0; k < n; k++)
				s_nw[k] = t * s0[k];
			pred = vdot(g_k, s_nw) + 0.5 * vdot(s_nw, symv(H, s_nw));
		}
		sn = scaled_norm(s_nw, dsc, false);
		xn = x_k;
		vec dqa(ncen, 0.0);
		double dw = 0.0;
		for (int k = 0; k < na; k++) {
			const int j = aat[k], s = act[k] - soff[j];
			const double *a = x_k[j].first[s].data();
			for (int e = 0; e < 6; e++) {
				xn[j].first[s][e] += s_nw[7 * k + e];
				dw = std::max(dw, 0.5 * x_k[j].second[s] * std::abs(s_nw[7 * k + e]) / std::sqrt(a[dg[ci[e]]] * a[dg[cj[e]]]));
			}
			xn[j].second[s] += s_nw[7 * k + 6];
			dqa[j] += s_nw[7 * k + 6];
		}
		double dqm = 0.0;
		for (int j = 0; j < ncen; j++)
			dqm = std::max(dqm, std::abs(dqa[j]));
		nw_stop = mu == 0.0 && t == 1.0 && dqm < crit && dw < crit;
		if (tr) *tr << "EMBIS newton: ratio " << ratio << " pred " << pred << " delta " << delta << " mu " << mu << " gnorm " << gn_k << " dq " << dqm << " t " << t << " n " << n << " emptied " << nk;
		if (tr && lam.size()) *tr << " lmax " << lam[n - 1];
		if (tr && kt >= 0) *tr << " cut atom " << aat[kt] << " shell " << act[kt] - soff[aat[kt]] << " N " << x_k[aat[kt]].second[act[kt] - soff[aat[kt]]] << " sN " << s0[7 * kt + 6];
		if (tr) *tr << "\n";
	};
	for (; it < maxit; it++) {
		if (sweeps) *sweeps = it + 1;
		for (int j = 0; j < ncen; j++) {
			std::fill(sig_pop_vector[j].first.begin(), sig_pop_vector[j].first.end(), zeros_6);
			std::fill(sig_pop_vector[j].second.begin(), sig_pop_vector[j].second.end(), 0.0);
		}
		if (it == 0) file << "Starting EMBIS iterations..." << std::endl;
		else if (tr) *tr << "EMBIS iteration: " << std::setw(4) << it << " max charge/alpha change: " << varmax << "/" << varsig << " residual: " << res << " at atom " << ra << " dq: " << dq << " e: " << sq.e << " L: " << std::setprecision(10) << Lq << std::setprecision(6) << std::endl;
		varmax = 0.0, varsig = 0.0, res = 0.0, dq = 0.0;
		std::fill(lanes.begin(), lanes.end(), 0.0);
		//the determinants do not change per point; e^(-g) lies between e^(-sqrt(l_max) r) and e^(-sqrt(l_min) r), l the eigenvalues of alpha
		for (int k = 0; k < ncen; k++)
			for (int shell = 0; shell < nshell_cache[k]; shell++) {
				const double *a = copy_of_input[k].first[shell].data();
				const double det = sqrt(a[0] * a[3] * a[5] - a[0] * a[4] * a[4] - a[3] * a[2] * a[2] - a[5] * a[1] * a[1] + 2 * a[1] * a[2] * a[4]);
				const int s = soff[k] + shell;
				spf[s] = copy_of_input[k].second[shell] * constants::INV_EIGHT_PI * det;
				vec V3, l;
				sym3_eig(a, V3, l);
				kmin[s] = std::sqrt(std::max(l[0], 0.0)), kmax[s] = std::sqrt(std::max(l[2], 0.0));
			}
		screen_chunks(ck, cb, atom_coords, soff, spf, kmin, kmax, screen, lst);
#pragma omp parallel
		{
			const int no = becke ? ncen : 1;
			vec rho(256), ex(256), gs(256), scr(256), c7(1792), own(no * ms * 256), og(no * ms * 256), od(no * 768);
			double density, rho0, r0s, temp_res, dens_rho0_inv, *alpha, *pop_p;
#pragma omp for schedule(dynamic, 1)
			for (int l = 0; l < nl; l++) for (int c = l; c < nck; c += nl) {
				const int i = ck[2 * c], p0 = ck[2 * c + 1], np = std::min(p0 + 256, num_grid_points[i]) - p0;
				double *acc = lanes.data() + static_cast<size_t>(l) * nw;
				//5 is the becke weight, 3 the atom weight, corrected_dens the ECP-corrected electron density, GridIndex X = 0, Y = 1, Z = 2
				const double *b_weight = grid[i][becke ? 5 : 3].data() + p0, *dens = corrected_dens[i].data() + p0, *gx = grid[i][0].data() + p0, *gy = grid[i][1].data() + p0, *gz = grid[i][2].data() + p0;
				const int j0 = becke ? 0 : i, j1 = becke ? ncen : i + 1, *ls = lst[c].data(), nls = static_cast<int>(lst[c].size());
				std::fill(rho.begin(), rho.end(), 0.0);
				std::fill(own.begin(), own.end(), 0.0);
				//the chunk's shells in atom order, each over all points at once; c7 holds xx, xy, xz, yy, yz, zz and |d|^2 of the current atom
				for (int k = 0, jl = -1; k < nls; k++) {
					const int s = ls[k], j = sat[s], shell = s - soff[j];
					const bool mine = j >= j0 && j < j1;
					if (j != jl) {
						jl = j;
						const double ax = atom_coords[j * 3], ay = atom_coords[j * 3 + 1], az = atom_coords[j * 3 + 2];
#pragma omp simd
						for (int p = 0; p < np; p++) {
							const double x = gx[p] - ax, y = gy[p] - ay, z = gz[p] - az;
							c7[p] = x * x;
							c7[256 + p] = x * y;
							c7[512 + p] = x * z;
							c7[768 + p] = y * y;
							c7[1024 + p] = y * z;
							c7[1280 + p] = z * z;
							c7[1536 + p] = c7[p] + c7[768 + p] + c7[1280 + p];
						}
						if (mine)
							for (int p = 0; p < np; p++) {
								od[(j - j0) * 768 + p] = gx[p] - ax;
								od[(j - j0) * 768 + 256 + p] = gy[p] - ay;
								od[(j - j0) * 768 + 512 + p] = gz[p] - az;
							}
					}
					const double dp = spf[s], *a = copy_of_input[j].first[shell].data();
					if (abs(dp) < constants::cutoff)
						continue;
					double *o = mine ? own.data() + ((j - j0) * ms + shell) * 256 : scr.data(), *g2 = mine ? og.data() + ((j - j0) * ms + shell) * 256 : gs.data();
					//order here is 11, 12, 13, 21, 22, 23, 31, 32, 33; g^2 beyond 42^2 drops out below, the clamp only keeps exp(-g) out of the subnormals
#pragma omp simd
					for (int p = 0; p < np; p++) {
						g2[p] = a[0] * c7[p] + a[3] * c7[768 + p] + a[5] * c7[1280 + p] + 2 * (a[1] * c7[256 + p] + a[2] * c7[512 + p] + a[4] * c7[1024 + p]);
						ex[p] = -sqrt(std::min(g2[p], 1849.0));
					}
					if (crt_exp)
						for (int p = 0; p < np; p++)
							ex[p] = exp(ex[p]);
					else
#pragma omp simd
						for (int p = 0; p < np; p++)
							ex[p] = exp_kernel(ex[p]);
#pragma omp simd
					for (int p = 0; p < np; p++) {
						o[p] = c7[1536 + p] > constants::far_away_sq || g2[p] > 1764.0 ? 0.0 : dp * ex[p];
						rho[p] += o[p];
					}
				}
				for (int p = 0; p < np; p++) {
					rho0 = rho[p];
					if (rho0 == 0.0)
						continue; // Avoid division by zero, if rho0 is zero, the point does not contribute to the integral
					density = b_weight[p] * dens[p];
					r0s = 0.0;
					for (int q = 0; q < (j1 - j0) * ms; q++)
						r0s += own[q * 256 + p];
					acc[nw - 1] += density * r0s / rho0 * log(rho0);
					dens_rho0_inv = density / rho0;
					for (int j = j0; j < j1; j++) {
						const double *dl = od.data() + (j - j0) * 768 + p;
						const double dd[6] = { dl[0] * dl[0], dl[0] * dl[256], dl[0] * dl[512], dl[256] * dl[256], dl[256] * dl[512], dl[512] * dl[512] };
						pop_p = acc + j * 7 * ms + 6 * ms;
						for (int shell = 0; shell < nshell_cache[j]; shell++) {
							const int q = ((j - j0) * ms + shell) * 256 + p;
							r0s = own[q];
							if (r0s <= constants::cutoff)
								continue;
							temp_res = dens_rho0_inv * r0s;
							const double temp_res_g = temp_res * (1.0 / sqrt(og[q]));
							alpha = acc + j * 7 * ms + shell * 6;
							for (int k = 0; k < 6; k++)
								alpha[k] += temp_res_g * dd[k];
							pop_p[shell] += temp_res;
						}
					}
				}
			}
		}
		Lq = 0.0;
		for (int l = 0; l < nl; l++) {
			const double *acc = lanes.data() + static_cast<size_t>(l) * nw;
			Lq += acc[nw - 1];
			for (int j = 0; j < ncen; j++) {
				const int nshell = nshell_cache[j];
				for (int shell = 0; shell < nshell; shell++) {
					const int alpha_offset = j * 7 * ms + shell * 6;
					double *sig_alpha = sig_pop_vector[j].first[shell].data();
					sig_alpha[0] += acc[alpha_offset + 0];
					sig_alpha[1] += acc[alpha_offset + 1];
					sig_alpha[2] += acc[alpha_offset + 2];
					sig_alpha[3] += acc[alpha_offset + 3];
					sig_alpha[4] += acc[alpha_offset + 4];
					sig_alpha[5] += acc[alpha_offset + 5];
					sig_pop_vector[j].second[shell] += acc[j * 7 * ms + 6 * ms + shell];
				}
			}
		}
		//the 1D core on a 110-point Lebedev sphere per radius, own shells only; d = r u gives alpha += t r/q u u^T with q = sqrt(u^T alpha u)
		for (int j = 0; core1d && j < ncen; j++) {
			if (core_r[j].empty())
				continue;
			const int nshell = nshell_cache[j];
			double dp[7], q[7], r0[7];
			for (int shell = 0; shell < nshell; shell++) {
				const double *a = copy_of_input[j].first[shell].data();
				dp[shell] = copy_of_input[j].second[shell] * constants::INV_EIGHT_PI * sqrt(a[0] * a[3] * a[5] - a[0] * a[4] * a[4] - a[3] * a[2] * a[2] - a[5] * a[1] * a[1] + 2 * a[1] * a[2] * a[4]);
				if (!(abs(dp[shell]) >= constants::cutoff))
					dp[shell] = 0.0;
			}
			for (int l = 0; l < 110; l++) {
				const double u[6] = { lx[l] * lx[l], lx[l] * ly[l], lx[l] * lz[l], ly[l] * ly[l], ly[l] * lz[l], lz[l] * lz[l] };
				for (int shell = 0; shell < nshell; shell++) {
					const double *a = copy_of_input[j].first[shell].data();
					q[shell] = sqrt(a[0] * u[0] + a[3] * u[3] + a[5] * u[5] + 2 * (a[1] * u[1] + a[2] * u[2] + a[4] * u[4]));
				}
				for (int k = 0; k < static_cast<int>(core_r[j].size()); k++) {
					const double r = core_r[j][k];
					double rho0 = 0.0;
					for (int shell = 0; shell < nshell; shell++) {
						r0[shell] = dp[shell] * exp(-r * q[shell]);
						rho0 += r0[shell];
					}
					if (rho0 == 0.0)
						continue;
					Lq += core_w[j][k] * lw[l] * log(rho0);
					for (int shell = 0; shell < nshell; shell++) {
						const double t = core_w[j][k] * lw[l] * r0[shell] / rho0;
						double *a = sig_pop_vector[j].first[shell].data();
						for (int c = 0; c < 6; c++)
							a[c] += t * r / q[shell] * u[c];
						sig_pop_vector[j].second[shell] += t;
					}
				}
			}
		}
		//back to the cycle main loop, we updated sig and pop based on information loss :)
		for (int j = 0; j < ncen; j++)
			Lq -= vec_sum(copy_of_input[j].second);
		//alpha = pop adj(M) / det(M), its eigenvalues within NOS_MBIS_ANISO of the middle one: a needle or a disc can sit on the
		//points of the angular grid and raise L without bound. A shell with no population or a singular M keeps its input
		for (int i = 0; i < ncen; i++) {
			for (int shell = 0; shell < constants::MBIS_function[wavy.get_atom_charge(i)]; shell++) {
				double *s = sig_pop_vector[i].first[shell].data();
				const double *a_in = copy_of_input[i].first[shell].data(), p = sig_pop_vector[i].second[shell];
				const double D = s[0] * s[3] * s[5] - s[0] * s[4] * s[4] - s[3] * s[2] * s[2] - s[5] * s[1] * s[1] + 2 * s[1] * s[2] * s[4];
				if (D > 0 && p > 0) {
					const double m[6] = { s[0], s[1], s[2], s[3], s[4], s[5] }, f = p / D;
					//                0   1   2   X   3   4   X   X   5
					// Order here is 11, 12, 13, 21, 22, 23, 31, 32, 33
					s[0] = (m[3] * m[5] - m[4] * m[4]) * f;
					s[1] = (m[2] * m[4] - m[1] * m[5]) * f;
					s[2] = (m[1] * m[4] - m[2] * m[3]) * f;
					s[3] = (m[0] * m[5] - m[2] * m[2]) * f;
					s[4] = (m[2] * m[1] - m[0] * m[4]) * f;
					s[5] = (m[0] * m[3] - m[1] * m[1]) * f;
				}
				if (!(D > 0) || !(p > 0) || !sym3_clip(s, lr))
					for (int n = 0; n < 6; n++) s[n] = a_in[n];
				for (int n = 0; n < 6; n++)
					varsig = std::max(varsig, std::abs(s[n] - a_in[n]));
			}
			charges[i] = wavy.get_atom_charge(i) - vec_sum(sig_pop_vector[i].second);
			varmax = std::max(varmax, std::abs(charges[i] - last_charges[i]));
			dq = std::max(dq, std::abs(vec_sum(sig_pop_vector[i].second) - vec_sum(copy_of_input[i].second)));
			if (debug)
				file << "Atom " << std::setw(3) << i << " charge: " << charges[i] << "\n";
		}
		//a shell collapsing to a point (alpha -> inf) can overflow on a coarse angular grid: stop and fall back to the best iterate
		if (!std::isfinite(vec_sum(charges) + Lq + varsig)) break;
		//res as in MBIS, on the 110 Lebedev directions times the radial grid: a shell is dp exp(-r q) with q = sqrt(u^T alpha u)
#pragma omp parallel for schedule(dynamic,1)
		for (int i = 0; i < ncen; i++) {
			const int nshell = nshell_cache[i];
			double dp[14], q[14];
			for (int s = 0; s < 2 * nshell; s++) {
				const double *a = (s < nshell ? sig_pop_vector[i].first[s] : copy_of_input[i].first[s - nshell]).data();
				dp[s] = (s < nshell ? sig_pop_vector[i].second[s] : -copy_of_input[i].second[s - nshell]) * sqrt(a[0] * a[3] * a[5] - a[0] * a[4] * a[4] - a[3] * a[2] * a[2] - a[5] * a[1] * a[1] + 2 * a[1] * a[2] * a[4]);
			}
			l1[i] = 0.0;
			const int nr = static_cast<int>(rr.size());
			vec d(nr), e(nr);
			for (int l = 0; l < 110; l++) {
				const double u[6] = { lx[l] * lx[l], lx[l] * ly[l], lx[l] * lz[l], ly[l] * ly[l], ly[l] * lz[l], lz[l] * lz[l] };
				for (int s = 0; s < 2 * nshell; s++) {
					const double *a = (s < nshell ? sig_pop_vector[i].first[s] : copy_of_input[i].first[s - nshell]).data();
					q[s] = sqrt(a[0] * u[0] + a[3] * u[3] + a[5] * u[5] + 2 * (a[1] * u[1] + a[2] * u[2] + a[4] * u[4]));
				}
				std::fill(d.begin(), d.end(), 0.0);
				for (int s = 0; s < 2 * nshell; s++) {
					if (crt_exp)
						for (int k = 0; k < nr; k++)
							e[k] = exp(-rr[k] * q[s]);
					else
#pragma omp simd
						for (int k = 0; k < nr; k++)
							e[k] = exp_kernel(-rr[k] * q[s]);
#pragma omp simd
					for (int k = 0; k < nr; k++)
						d[k] += dp[s] * e[k];
				}
				for (int k = 0; k < nr; k++)
					l1[i] += lw[l] * rw[k] * std::abs(d[k]);
			}
			l1[i] *= 0.5;
		}
		for (int i = 0; i < ncen; i++)
			if (l1[i] > res) res = l1[i], ra = i;
		if (!std::isfinite(vec_sum(l1))) break;
		if (res < best_res) best = sig_pop_vector, best_q = charges, best_res = res, best_it = it;
		//matrix log of alpha (positive definite after the step) and population of every shell, weighed and tested as in MBIS
		vec xo;
		bool test = mix == 0, off = false, nwx = false;
		nw_stop = false;
		if (mix > 0 && !nw_active) {
			vec x, f, w;
			ivec kind;
			double l[6];
			for (int j = 0; j < ncen; j++)
				for (int shell = 0; shell < nshell_cache[j]; shell++) {
					const double p = sig_pop_vector[j].second[shell];
					sym3_map(copy_of_input[j].first[shell].data(), l, true); x.insert(x.end(), l, l + 6);
					sym3_map(sig_pop_vector[j].first[shell].data(), l, true); f.insert(f.end(), l, l + 6);
					x.push_back(copy_of_input[j].second[shell]);
					f.push_back(p);
					w.insert(w.end(), 6, p);
					w.push_back(1.0);
					kind.insert(kind.end(), 6, p > 1E-8 ? 0 : 2);
					kind.push_back(p > 1E-8 ? 1 : 2);
				}
			test = sq.step(x, f, w, Lq, res, kind, xo, ltol);
			off = sq.rej;
			if (newton && !becke && !nw_dead && !sq.rej && (res < 1E-2 || it >= ngate)) {
				if (nw_at(copy_of_input, sig_pop_vector)) {
					L_k = Lq, delta = 1.0, nrej = 0, ratio = 0.0;
					nw_solve();
					nw_active = true, test = false, nwx = true;
				}
				else nw_dead = true;
			}
		}
		else if (mix > 0) {
			//the rise of L along the step by the trapezoid rule on the moment gradient, as in make_MBIS_vectors; near the maximum
			//the grid sum of L is noisier than that, so it only vetoes a step that leaves it 10 ltol below the last accepted point
			const vec gv = nw_g(copy_of_input, sig_pop_vector);
			const double gn = scaled_norm(gv, dsc, true);
			ratio = pred > 0 ? 0.5 * (vdot(g_k, s_nw) + vdot(gv, s_nw)) / pred : 0.0;
			if (Lq >= L_k - 10 * ltol && ((pred > 0 && ratio >= 0.1) || (Lq >= L_k - ltol && gn < gn_k))) {
				if (pred > 0 && ratio > 0.75 && sn > 0.9 * delta) delta = std::min(2 * delta, 10.0);
				else if (pred > 0 && ratio < 0.25) delta = 0.25 * sn;
				nrej = 0, L_k = Lq;
				if ((ratio >= 0.5 && nw_up(copy_of_input, gv)) || nw_at(copy_of_input, sig_pop_vector)) nw_solve();
				else xn = copy_of_input, nw_active = false, nw_dead = true, sq = squarem();
			}
			else {
				nrej++, delta = 0.25 * sn, off = true;
				if (delta < 1E-6 || nrej >= 4)
					xn = x_k, nw_active = false, nw_dead = true, sq = squarem();
				else nw_solve();
			}
			test = false, nwx = true;
		}
		//the charge drift stop of MBIS
		if (!off) {
			std::copy(charges.begin(), charges.end(), qh.begin() + (nq % (qwin + 1)) * (ncen + 1));
			qh[(nq % (qwin + 1)) * (ncen + 1) + ncen] = Lq;
			const int q0 = ((nq + 1) % (qwin + 1)) * (ncen + 1);
			double qd = nq < qwin ? 1.0 : 0.0, dl = 0.0;
			for (int i = 0; nq >= qwin && i < ncen; i++)
				qd = std::max(qd, std::abs(charges[i] - qh[q0 + i]));
			for (int k = 0; nq >= qwin && k <= qwin; k++)
				dl = std::max(dl, std::abs(qh[k * (ncen + 1) + ncen] - qh[q0 + ncen]));
			qhold = qd < qtol && dl < ltol ? qhold + 1 : 0, nq++;
		}
		if (test) qok = qstop && res < 1E-3 && it - it_ref >= 6 && sq.e * dq < crit ? qok + 1 : 0;
		if (or_test ? varmax < crit || varsig < crit : (qstop && qhold >= 3) || nw_stop || (test && (sq.e * res < crit || qok >= 2 || (res < 10 * crit && it - it_ref >= 100 && Lq - L_ref < lstall)))) {
			if (tr) *tr << "EMBIS converged after " << it << " iterations\n";
			for (int i = 0; tr && i < ncen; i++)
				*tr << "EMBIS charge " << i << ": " << std::setprecision(10) << charges[i] << std::setprecision(6) << "\n";
			const std::streamsize pr = file.precision();
			file << "EMBIS converged with max charge change: " << std::scientific << varmax << ", max alpha change: " << varsig << ", residual: " << res << std::fixed << std::setprecision(7) << " and L: " << Lq << std::setprecision(pr) << std::endl;
			file << "Promolecular charges:\n";
			for (int i = 0; i < wavy.get_ncen(); i++) {
				file << "Atom " << std::setw(3) << i << ": " << charges[i] << "\n";
			}
			return sig_pop_vector;
		}
		if (test && it - it_ref >= 100)
			L_ref = Lq, it_ref = it;
		copy_of_input = nwx ? xn : sig_pop_vector;
		for (int j = 0, t = 0; mix > 0 && !nwx && j < ncen; j++)
			for (int shell = 0; shell < nshell_cache[j]; shell++, t += 7) {
				sym3_map(xo.data() + t, copy_of_input[j].first[shell].data(), false);
				copy_of_input[j].second[shell] = xo[t + 6];
			}
		for (int j = 0; j < ncen; j++)
			for (int shell = 0; shell < nshell_cache[j]; shell++)
				sym3_clip(copy_of_input[j].first[shell].data(), lr);
		last_charges = charges;

	}
	const std::streamsize pr = file.precision();
	file << "EMBIS NOT converged after " << it << " iterations with max charge change: " << std::scientific << varmax << ", max alpha change: " << varsig << ", residual: " << res << std::fixed << std::setprecision(7) << " and L: " << Lq << std::setprecision(pr) << std::endl;
	if (!best.empty()) {
		sig_pop_vector = best, charges = best_q;
		file << "Returning the iterate with the lowest residual: iteration " << best_it << ", residual " << std::scientific << best_res << std::fixed << std::endl;
	}
	file << "BE CAREFUL WITH THESE RESULTS, THEY MIGHT NOT BE RELIABLE!" << std::endl;
	for (int i = 0; tr && i < ncen; i++)
		*tr << "EMBIS charge " << i << ": " << std::setprecision(10) << charges[i] << std::setprecision(6) << "\n";
	return sig_pop_vector;
}

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC optimize("-fno-fast-math") //gcc fails to converge in this function when using fast math, so not use it
#endif
// TCA 106, 178 (2001), eq. 19
double get_r_outer(const double &max_error,
	const double &alpha_outer,
	const int &l,
	const double &guess)
{
	double cutoff = constants::cutoff;
	const int m = 2 * l;
	double r = guess;
	double r_old = 1.0e50;
	double c, a, e;
	double step = 0.5;
	double sign, sign_old;
	double f = 1.0e50;

	int iter = 0;
	int no_flip_count = 0;

	sign = (f > max_error) ? 1.0 : -1.0;
	while (step > cutoff)
	{
		c = tgamma((m + 3.0) / 2.0);
		a = std::pow(alpha_outer * r * r, (m + 1.0) / 2.0);
		e = std::exp(-alpha_outer * r * r);
		f = c * a * e;

		sign_old = sign;
		sign = (f > max_error) ? 1.0 : -1.0;

		if (r < 0.0)
			sign = 1.0;

		if (sign != sign_old) {
			step *= 0.1;
			no_flip_count = 0;
		}
		else
		{
			no_flip_count++;
			if (no_flip_count >= constants::grid_max_no_flip)
			{
				step *= 0.1;
				no_flip_count = 0;
			}
		}

		r += sign * step;
		iter++;
	}
	return r;
}

// TCA 106, 178 (2001), eqs. 17 and 18
double get_h(const double &max_error, const int &l, const double &guess)
{
	double cutoff = std::max(9.9999999999999999e-16, constants::cutoff);
	const int m = 2 * l;
	double h = guess;
	double h_old = h * 2;
	double step = 0.1 * guess;
	double sign = -1.0, sign_old, f, pl, rd0, e0;
	const double cm = constants::TG32 / tgamma((m + 3.0) / 2.0);
	int no_flip_count = 0;

	while (step > cutoff)
	{
		e0 = std::exp(-constants::PI2 / (2.0 * h));
		pl = std::pow(constants::PI / h, l);
		rd0 = constants::C0 / h * e0;
		f = cm * pl * rd0;

		sign_old = sign;
		(f > max_error) ? (sign = -1.0) : (sign = 1.0);
		if (h < 0.0)
			sign = 1.0;
		if (sign != sign_old) {
			step *= 0.1;
			no_flip_count = 0;
		}
		else
		{
			no_flip_count++;
			if (no_flip_count >= constants::grid_max_no_flip)
			{
				step *= 0.1;
				no_flip_count = 0;
			}
		}

		h_old = h;
		h += sign * step;
		//if (h < 0.007) h = 0.007;
	}

	return h;
}
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC optimize("fast-math")
#endif
