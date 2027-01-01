#include "pch.h"
#include "XCW_wrapper.h"
#ifdef NOSPHERA2_USE_GPU
#include "xcw_grid_gpu.h"
#endif
#include "basis_set.h"
#include "wfn_dusk.h"
#include "gaussian_atom.h"
#include "SALTED_utilities.h"
#include "bondwise_analysis.h"
#include "tuning.h"
#include "dense_la.h"
#include "CI_XCW_solver.h"
#include "xcw_population.h"
#include <dusk/tddft.hpp>
#include <bite/drivers.hpp>
#include <bite/grid.hpp>
#include <bite/stored_jk.hpp>
#include <limits>

XCW_wrapper::XCW_wrapper(options& opt_in) : opt(&opt_in), sf(opt_in) {
	std::cout << "XCW orbital basis set: " << sf.orbital_basis->get_name() << std::endl;
	if (opt_in.xcw_settings.broken_symmetry > 0 && (opt_in.xcw_settings.hf_type != options::spin_kind::unrestricted || opt_in.xcw_settings.rohf || opt_in.xcw_settings.multiplicity != 1))
		std::cout << "A broken-symmetry guess was requested but applies to closed-shell UHF only; the guess is left as it is." << std::endl;
	writer.WAEmpiRe();
	sf.weight_log_ = &writer.log;
	writer.log << "XCW orbital basis set: " << sf.orbital_basis->get_name() << std::endl;
	writer.log << sf.model_summary << std::endl;
	const auto& xs = opt_in.xcw_settings;
	if (xs.weight != options::SF_settings::weight_scheme::sigma || xs.robust_c > 0)
		writer.log << "Weighting: " << sf.weight_report() << " on top of the " << (xs.XWR_type == 2 ? "1/|H|^2-weighted" : "classical") << " criterion" << std::endl;
}

//z_h = (k sqrt(y_h) |F_calc,h| - |F_obs,h|) / sigma_h for the converged F_calc, scale k and extinction y over
//strong reflections (|F_obs|/sigma >= xcw_strong_cutoff), tested against
//N(0,1) after a global shape/scale rescale. The reflections of a free set (`free_set`) are left out.
//Background: tests/P1_test/XCW_plan.md, Src/core/xcw/xcw_halting.h.
void XCW_wrapper::evaluate_gaussian_halting(const double lambda) {
	sf.ensure_hkl_ordered();

	const int n_total = sf.model_data.nr;
	vec z_raw;
	vec resolution;
	vec abs_F;
	z_raw.reserve(n_total);
	resolution.reserve(n_total);
	abs_F.reserve(n_total);

	for (int i = 0; i < n_total; i++) {
		if (sf.scatter_data.sigma_obs[i] <= 0.0 || sf.scatter_data.hkl_free[i]) {
			continue;
		}
		const double f_over_sigma = sf.scatter_data.abs_F_obs[i] / sf.scatter_data.sigma_obs[i];
		if (f_over_sigma < opt->xcw_settings.xcw_strong_cutoff) {
			continue;
		}
		const double scaled_F_calc = sf.scatter_data.scale * sf.ext_sqrt_y(i) * std::abs(sf.scatter_data.F_calc[i]);
		const double diff = scaled_F_calc - sf.scatter_data.abs_F_obs[i];
		z_raw.push_back(diff / sf.scatter_data.sigma_obs[i]);
		resolution.push_back(sf.unit_cell.get_stl_of_hkl(sf.hkl_ordered_[i]));
		abs_F.push_back(sf.scatter_data.abs_F_obs[i]);
	}

	GaussianHaltEntry entry;
	entry.lambda = lambda;
	entry.n_total = n_total;
	entry.n_used = static_cast<int>(z_raw.size());

	if (entry.n_used < 8) {
		writer.log << "Gaussian halting criterion: only " << entry.n_used
			<< " strong reflections (|F|/sigma >= " << opt->xcw_settings.xcw_strong_cutoff
			<< ") at lambda=" << lambda << ", skipping (need >= 8)." << std::endl;
		gaussian_halt_history_.push_back(entry);
		return;
	}

	//Decouple shape from scale: one global factor rescaling z so <z^2> ~ 1, not the
	//resolution-uniform weighting of XCW_plan.md 4.1
	double mean_z2 = 0.0;
	for (const double v : z_raw) {
		mean_z2 += v * v;
	}
	mean_z2 /= entry.n_used;
	entry.sigma_scale = (mean_z2 > 0.0) ? std::sqrt(mean_z2) : 1.0;

	vec z(entry.n_used);
	for (int i = 0; i < entry.n_used; i++) {
		z[i] = z_raw[i] / entry.sigma_scale;
	}

	entry.A2 = anderson_darling_statistic(z);
	entry.ad_reject_5pct = entry.A2 > ANDERSON_DARLING_CRITICAL_5PCT;

	const ProbabilityPlotFit pp = normal_probability_plot_fit(z);
	entry.pp_slope = pp.slope;
	entry.pp_intercept = pp.intercept;

	entry.skewness = sample_skewness(z);
	entry.excess_kurtosis = sample_excess_kurtosis(z);
	entry.jarque_bera = jarque_bera_statistic(z);

	const int n_bins = std::clamp(entry.n_used / 20, 2, 10);
	const BinnedTrend res_trend = binned_z_squared_trend(z, resolution, n_bins);
	entry.resolution_trend_slope = res_trend.slope;
	entry.resolution_trend_r = res_trend.spearman_r;
	entry.resolution_trend_flagged = res_trend.flagged;

	const BinnedTrend int_trend = binned_z_squared_trend(z, abs_F, n_bins);
	entry.intensity_trend_slope = int_trend.slope;
	entry.intensity_trend_r = int_trend.spearman_r;
	entry.intensity_trend_flagged = int_trend.flagged;

	writer.log << "Gaussian halting criterion at lambda=" << std::fixed << std::setprecision(5) << lambda << ":\n"
		<< "  n_used=" << entry.n_used << "/" << entry.n_total << " (|F|/sigma >= " << opt->xcw_settings.xcw_strong_cutoff
		<< "), sigma_scale=" << entry.sigma_scale << "\n"
		<< "  A^2=" << entry.A2 << (entry.ad_reject_5pct ? " (rejects N(0,1) at 5%)" : " (consistent with N(0,1) at 5%)") << "\n"
		<< "  probability-plot slope=" << entry.pp_slope << " intercept=" << entry.pp_intercept << "\n"
		<< "  skewness=" << entry.skewness << " excess_kurtosis=" << entry.excess_kurtosis
		<< " Jarque-Bera=" << entry.jarque_bera << "\n"
		<< "  resolution-binned <z^2> trend: slope=" << entry.resolution_trend_slope
		<< " spearman_r=" << entry.resolution_trend_r << (entry.resolution_trend_flagged ? " [FLAGGED]" : "") << "\n"
		<< "  |F|-binned <z^2> trend: slope=" << entry.intensity_trend_slope
		<< " spearman_r=" << entry.intensity_trend_r << (entry.intensity_trend_flagged ? " [FLAGGED]" : "") << std::endl;

	gaussian_halt_history_.push_back(entry);
}

//Full per-lambda table to the SCF log, then the final recommendation
void XCW_wrapper::report_gaussian_halting_summary() {
	if (gaussian_halt_history_.empty()) {
		return;
	}

	writer.log << "\n____________________________________________________________________________\n"
		<< "Gaussian halting criterion summary (tests/P1_test/XCW_plan.md)\n"
		<< " Lambda\t\tA^2\treject5%\tpp_slope\tpp_intercept\tskew\tkurt\tres_trend_r\tint_trend_r\tn_used\n";
	for (const GaussianHaltEntry& e : gaussian_halt_history_) {
		writer.log << "\t" << std::fixed << std::setprecision(5) << e.lambda
			<< "\t" << std::setprecision(4) << e.A2
			<< "\t" << (e.ad_reject_5pct ? "yes" : "no")
			<< "\t\t" << e.pp_slope << "\t\t" << e.pp_intercept
			<< "\t" << e.skewness << "\t" << e.excess_kurtosis
			<< "\t" << e.resolution_trend_r << "\t\t" << e.intensity_trend_r
			<< "\t" << e.n_used << "\n";
	}

	report_halting_progress_estimate(true);
}

//lambda* is the argmin of A^2 over steps with enough strong reflections. A flagged
//binned-trend test means spatially correlated residuals that a marginal normality
//test would miss, so it is warned about. See XCW_wrapper.h for the full behaviour.
void XCW_wrapper::report_halting_progress_estimate(bool is_final) {
	const GaussianHaltEntry* best = nullptr;
	double max_valid_lambda = 0.0;
	vec fit_lambda, fit_A2;
	for (const GaussianHaltEntry& e : gaussian_halt_history_) {
		if (e.n_used < 8) {
			continue;
		}
		if (!best || e.A2 < best->A2) {
			best = &e;
		}
		max_valid_lambda = std::max(max_valid_lambda, e.lambda);
		fit_lambda.push_back(e.lambda);
		fit_A2.push_back(e.A2);
	}
	if (!best) {
		return;
	}

	//A minimum at the last evaluated lambda is a scan-boundary artifact, not a
	//reached lambda*, so it is flagged rather than reported as the answer
	const bool at_boundary = (best->lambda >= max_valid_lambda - 1e-12) && (fit_lambda.size() > 1);
	const bool trend_ok = !best->resolution_trend_flagged && !best->intensity_trend_flagged;

	//AIC picks between candidate forms of the A^2(lambda) trend; quartic only enters
	//once the scan has enough steps, via fit_polynomial's degree + 3 minimum
	std::vector<PolynomialFit> candidates;
	const PolynomialFit fit = choose_best_polynomial_fit(fit_lambda, fit_A2, { 2, 4 }, &candidates);

	std::ostream* streams[2] = { &writer.log, &std::cout };
	for (std::ostream* s : streams) {
		*s << "____________________________________________________________________________\n";
		if (!is_final) {
			*s << "Gaussian halting criterion: progress update after " << fit_lambda.size() << " lambda steps\n";
		}
		*s << "Recommended halting lambda* = " << std::fixed << std::setprecision(5) << best->lambda
			<< " (A^2=" << std::setprecision(4) << best->A2 << ")";
		if (!trend_ok) {
			*s << " -- WARNING: binned <z^2> trend test flagged at this lambda; "
				<< "residuals may be spatially correlated, inspect before trusting lambda*.";
		}
		*s << "\n";

		for (const PolynomialFit& c : candidates) {
			*s << "  candidate fit: degree=" << c.degree;
			if (!c.valid) {
				*s << " -- not enough points yet (need >= degree+3 evaluated lambda steps)\n";
				continue;
			}
			*s << " RSS=" << std::setprecision(4) << c.rss << " R^2=" << c.r_squared
				<< " AIC=" << c.aic << ((fit.valid && c.degree == fit.degree) ? " [chosen]" : "")
				<< "\n";
		}

		if (at_boundary) {
			*s << "WARNING: A^2 is still falling at the last evaluated lambda (" << std::setprecision(5)
				<< max_valid_lambda << "); this is a scan-boundary value, not a confirmed interior minimum. "
				<< "Extend the scan (larger max_value in -do_XCW stepsize max_value) to find the true optimum.";
			if (fit.valid && fit.has_minimum && fit.vertex_x > max_valid_lambda) {
				*s << " Degree-" << fit.degree << " polynomial extrapolation (best fit by AIC, R^2="
					<< std::setprecision(4) << fit.r_squared << ") of the A^2(lambda) trend so far estimates "
					<< "the minimum near lambda ~= " << std::setprecision(5) << fit.vertex_x
					<< " (extrapolated, not yet observed -- treat as a rough guide to where to extend the scan, not a final answer).";
			}
			else if (!fit.valid) {
				*s << " Not enough points yet to extrapolate an estimate (need >= 5 evaluated lambda steps).";
			}
			else if (!fit.has_minimum) {
				*s << " The trend so far is not curving upward yet within the search window; "
					<< "cannot extrapolate a stopping estimate, extend the scan further.";
			}
			else {
				//fit.vertex_x <= max_valid_lambda: the fitted curve turns before the last step
				//while the observed A^2 is still falling there - a flat, noisy trend, so no
				//estimate is offered
				*s << " The degree-" << fit.degree << " fit places its minimum at lambda ~= "
					<< std::setprecision(5) << fit.vertex_x << ", inside the range already scanned, "
					<< "which contradicts A^2 still falling at the last step; the trend is too flat "
					<< "here to extrapolate from, only further steps can decide it.";
			}
			*s << "\n";
		}
	}
}

//lambda as the result files name it: its digits without the point, padded to seven (0.01 -> 0010000)
static std::string lambda_tag(const double lambda) {
	std::string value = std::to_string(lambda);
	value.erase(std::remove(value.begin(), value.end(), '.'), value.end());
	while (value.length() < 7) value += '0';
	return value;
}

//Guess for the next lambda step: the last orbitals rotated on by t times the rotation that led
//to them from the step before. In the last step's MO frame the previous occupied projector has
//the occupied-virtual block P(a,i) ~ kappa(a,i) of that rotation, so C exp(-t kappa) by the
//Cayley transform, per spin. dusk takes the orbitals as its guess, the density follows from them
static void extrapolate_orbitals(dusk::Wavefunction& w, const dusk::Wavefunction& prev, const dMatrix2& S, const double t) {
	const int m = static_cast<int>(w.nmo), n = static_cast<int>(w.nbf);
	for (int b = 0; b < (w.unrestricted ? 2 : 1); b++) {
		const int nocc = b == 0 ? w.nalpha : w.nbeta, nv = m - nocc;
		//C and prev C row-major nbf x nmo: X = C^T S C_prev,occ (nmo x nocc)
		const dusk::Matrix& Cb = w.C[b];
		vec SC(static_cast<size_t>(n) * nocc), X(static_cast<size_t>(m) * nocc);
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, nocc, n, 1.0, S.data(), n, prev.C[b].data(), static_cast<int>(prev.C[b].cols), 0.0, SC.data(), nocc);
		cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, m, nocc, n, 1.0, Cb.data(), static_cast<int>(Cb.cols), SC.data(), nocc, 0.0, X.data(), nocc);
		//Pvo = X_v X_o^T, K its antisymmetric embedding, C (I - K)^-1 (I + K)
		vec Pvo(static_cast<size_t>(nv) * nocc);
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, nv, nocc, nocc, 1.0, X.data() + static_cast<size_t>(nocc) * nocc, nocc, X.data(), nocc, 0.0, Pvo.data(), nocc);
		vec A(static_cast<size_t>(m) * m, 0.0), B(static_cast<size_t>(m) * m, 0.0);
		for (int i = 0; i < m; i++) A[static_cast<size_t>(i) * m + i] = B[static_cast<size_t>(i) * m + i] = 1.0;
		for (int a = 0; a < nv; a++)
			for (int i = 0; i < nocc; i++) {
				const double k = 0.5 * t * Pvo[static_cast<size_t>(a) * nocc + i];
				const size_t ai = static_cast<size_t>(nocc + a) * m + i, ia = static_cast<size_t>(i) * m + nocc + a;
				//K(a, i) = -k, K(i, a) = k
				A[ai] = k; A[ia] = -k;
				B[ai] = -k; B[ia] = k;
			}
		err_checkf(solve_linear_systems(A, m, B, m) == 0, "extrapolate_orbitals: I - K is singular", std::cout);
		dusk::Matrix Cn(Cb.rows, Cb.cols);
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, m, m, 1.0, Cb.data(), static_cast<int>(Cb.cols), B.data(), m, 0.0, Cn.data(), static_cast<int>(Cn.cols));
		w.C[b] = std::move(Cn);
	}
}

//Half the total density of w as the structure factors take it
static dMatrix2 spin_summed(const dusk::Wavefunction& w) {
	return half_density(w);
}

void XCW_wrapper::evaluate_cryst_crit(const dMatrix2& dm, const bool incremental) {
	dMatrix2 averaged;
	if (cluster_.order() > 1) {
		averaged = dm;
		cluster_.average(averaged);
	}
	const dMatrix2& dm_eff = cluster_.order() > 1 ? averaged : dm;
	//density-following shares refit at this evaluation only when NOSPHERA2_XCW_WEIGHT_UPDATE asks for it
	sf.XG.refresh = sf.XG.ws && lambda_ != 0.0 && (weight_every_ > 0 ? weight_count_ % weight_every_ == 0 : weight_every_ == 0 && weight_count_ == 0);
	weight_count_++;
	//between solves refits also follow the density inside one while it moves by more than NOSPHERA2_XCW_WEIGHT_DTOL, and hold
	//still for the rest of the solve once it moves less, so that TRAH near convergence sees one objective
	if (sf.XG.ws && lambda_ != 0.0 && weight_every_ < 0 && weight_dtol_ > 0.0 && !weight_hold_) {
		const int n = static_cast<int>(dm_eff.extent(0));
		double d = static_cast<int>(weight_D_fit_.extent(0)) == n ? 0.0 : 1e300;
		for (int i = 0; i < n && d <= weight_dtol_; i++)
			for (int j = 0; j < n; j++) d = std::max(d, std::abs(dm_eff(i, j) - weight_D_fit_(i, j)));
		sf.XG.refresh = d > weight_dtol_;
		weight_hold_ = !sf.XG.refresh && weight_moved_;
		weight_moved_ = weight_moved_ || sf.XG.refresh;
		//a refit mid-solve needs no more than the density it follows has: 1e-2 of that move, between the tight 1e-6 and 1e-3
		sf.XG.tol = std::min(1e-3, 1e-2 * d);
	}
	if (sf.XG.refresh) weight_D_fit_ = dm_eff;
	sf.XG.track = incremental;
	sf.calc_F_calc(dm_eff);
	sf.XG.track = false;
	sf.XG.refresh = false;
	sf.XG.tol = 0.0;
	sf.eval_scale();
	sf.calc_criteria();
}

//NOSPHERA2_XCW_GRID_PTOL: bound on the entries of lambda P the blocks kept from the last iteration may leave out, 0 (off) by default.

//WIP, see XG in structure_factors.h
void XCW_wrapper::perturbation_matrix(dMatrix2& perturb, const bool unrestricted, const double lambda, const bool incremental) {
	const char* pt = tuning("NOSPHERA2_XCW_GRID_PTOL");
	const double ptol = pt && incremental && lambda != 0.0 ? std::atof(pt) / std::abs(lambda) : 0.0;
	sf.perturbation(perturb, unrestricted, writer.log, ptol);
	if (cluster_.order() > 1) cluster_.average(perturb);
}

dMatrix2 XCW_wrapper::perturbation_matrix_response(const dMatrix2& dD_eff, const double lambda) {
	if (cluster_.order() < 2) return sf.perturbation_response(dD_eff, lambda);
	dMatrix2 dD = dD_eff;
	cluster_.average(dD);
	dMatrix2 P = sf.perturbation_response(dD, lambda);
	cluster_.average(P);
	return P;
}

fit_quality XCW_wrapper::cryst_crit() const {
	return { sf.criterion(false), sf.quality_criteria.GooF2, sf.quality_criteria.R1, sf.criterion(true), sf.quality_criteria.R1_all, sf.quality_criteria.wR2, sf.quality_criteria.wR2_all };
}

void XCW_wrapper::save_F_calc() {
	sf.save_F_calc();
}

void XCW_wrapper::restore_F_calc() {
	sf.restore_F_calc();
}

bool XCW_wrapper::F_calc_of(const dMatrix2& dm_eff, cvec& F) {
	if (sf.XG.ws) return false;
	sf.calc_F_calc(dm_eff);
	F = sf.scatter_data.F_calc;
	return true;
}

void XCW_wrapper::evaluate_cryst_crit_from(const cvec& F) {
	sf.scatter_data.F_calc = F;
	sf.eval_scale();
	sf.calc_criteria();
}

vec XCW_wrapper::ri_tshb_coefficients() {
	const bite::Basis& A = *sf.XR.aux;
	if (tshb_map_.empty()) {
		const aux_density_table t(*tshb_aux_.get_atoms_ptr());
		if (t.n_sh != static_cast<int>(A.nshell()) || t.n_coef != sf.XR.naux) return vec();
		std::mt19937 gen(5);
		std::normal_distribution<double> nd;
		vec unit(t.n_coef, 0.0);
		const int np = 48;
		for (int s = 0; s < t.n_sh; s++) {
			const int l = t.sh_l[s], m = 2 * l + 1, o = t.coef_off[s];
			const bite::ShellView sh = A.shell(s);
			if (sh.l != l || static_cast<int>(sh.offset) != o) { tshb_map_.clear(); return vec(); }
			//points where the shell is not negligible: the spread of its most diffuse primitive
			double amin = sh.exps[0];
			for (int q = 1; q < sh.nprim; q++) amin = std::min(amin, sh.exps[q]);
			vec p(3 * static_cast<size_t>(np)); //x, y, z of each point
			for (int i = 0; i < np; i++)
				for (int d = 0; d < 3; d++) p[3 * static_cast<size_t>(i) + d] = sh.center[d] + nd(gen) / std::sqrt(2.0 * amin);
			dMatrix2 N(np, m);
			for (int k = 0; k < m; k++) {
				unit[o + k] = 1.0;
				for (int i = 0; i < np; i++) N(i, k) = t(p[3 * static_cast<size_t>(i)], p[3 * static_cast<size_t>(i) + 1], p[3 * static_cast<size_t>(i) + 2], unit.data());
				unit[o + k] = 0.0;
			}
			const size_t only = s;
			dMatrix2 O(np, m); //row-major, as bite writes it
			bite::ao_values(A, std::span<const size_t>(&only, 1), np, p.data(), 0, O.data());
			//phi_bite = phi_nos X, so rho = phi_bite c = phi_nos (X c)
			dMatrix2 X = la::lstsq(N, O);
			if (la::max_abs(la::add(la::mm(N, X), O, -1.0)) > 1e-9 * la::max_abs(O)) { tshb_map_.clear(); return vec(); }
			tshb_map_.push_back(std::move(X));
		}
	}
	const aux_density_table t(*tshb_aux_.get_atoms_ptr());
	vec c(t.n_coef, 0.0);
	for (int s = 0; s < t.n_sh; s++) {
		const int m = 2 * t.sh_l[s] + 1, o = t.coef_off[s];
		for (int i = 0; i < m; i++)
			for (int k = 0; k < m; k++) c[static_cast<size_t>(o) + i] += tshb_map_[s](i, k) * sf.XR.c[static_cast<size_t>(o) + k];
	}
	return c;
}

//The fit is another partition than the table's, so the two differ at the 1e-2 level in F; -ri_fit names
//the aux basis, AutoAux otherwise
void XCW_wrapper::write_tshb(WFN& wave, const tsc_block<int, cdouble>& table, const std::string& name) {
	if (tshb_aux_.get_ncen() == 0) {
		std::vector<std::shared_ptr<BasisSet>> aux = opt->aux_basis;
		if (aux.empty())
			aux.push_back(std::make_shared<BasisSet>(wave));
		//on the RI partition the basis it fits in, so its coefficients carry over
		if (sf.XR.on) aux = { sf.XR.aux_set };
		tshb_aux_ = generate_aux_wfn(wave, aux, false);
	}
	DensityFitting::CONFIG config = DensityFitting::config_from_options(*opt);
	config.partition_cache = &tshb_cache_;
	//the RI partition's own fit when it runs, so the .tshb and the scored F share one fit; NOSPHERA2_XCW_TSHB_FIT fits anew
	vec c = sf.XR.on && !tuning("NOSPHERA2_XCW_TSHB_FIT") ? ri_tshb_coefficients() : vec();
	const bool own = !c.empty();
	if (!own) c = DensityFitting::density_fit(wave, tshb_aux_, config);
	const Gaussian_Molecule ml(tshb_aux_, c);
	const ScattererLabels& keys = table.get_scatterers();
	const svec names = table.get_scatterers_string();
	//the scatterers keep their order over the steps, and only the first step's wavefunction went through
	//the CIF reader that gives its atoms their ids
	if (tshb_atoms_.empty()) {
		tshb_atoms_.assign(keys.size(), -1);
		for (int scatterer = 0; scatterer < keys.size(); scatterer++) {
			for (int a = 0; a < wave.get_ncen() && tshb_atoms_[scatterer] < 0; a++)
				if (wave.get_id_for_atom(a).to_hex_string() == names[scatterer] || wave.get_atom_label(a) == names[scatterer])
					tshb_atoms_[scatterer] = a;
			err_checkf(tshb_atoms_[scatterer] >= 0, "-tshb: no atom of the XCW wavefunction for scatterer " + names[scatterer], writer.log);
		}
	}
	svec labels(keys.size());
	for (int scatterer = 0; scatterer < keys.size(); scatterer++)
		labels[scatterer] = sf.asym_atoms[tshb_atoms_[scatterer]].label;
	ml.tshb(labels, keys, tshb_atoms_, wave, wave.get_ECP_mode(), opt->electron_diffraction).write(name);
	writer.log << "Wrote " << name << ": " << keys.size() << " atom(s), " << (own ? "the RI partition's fit" : "RI fit of the converged density") << std::endl;
}

//The files of a converged lambda step, all named NA2_<lambda>: the scattering factor table (.tscb, or the
//.tshb fit with -tshb), the wavefunction (.wfn, .fchk, and .47 for NBO when asked), with -print_F the F_calc it was
//scored on and, with -rgbi, the RGBI analysis of the refined wavefunction
//Half the total density of w with occupations per spin and MO (0..2 restricted, 0..1 unrestricted), the aufbau one without
static dMatrix2 half_density(const dusk::Wavefunction& w, const std::array<vec, 2>* occupations) {
	if (!occupations) return half_density(w);
	const int n = static_cast<int>(w.nbf);
	dMatrix2 D(n, n);
	for (int s = 0; s < (w.unrestricted ? 2 : 1); s++)
		for (int k = 0; k < static_cast<int>(w.nmo); k++) {
			const double o = 0.5 * (*occupations)[s][k];
			if (o != 0.0)
				for (int i = 0; i < n; i++)
					for (int j = 0; j < n; j++) D(i, j) += o * w.C[s](i, k) * w.C[s](j, k);
		}
	return D;
}

void XCW_wrapper::write_step_results(const dusk::Wavefunction& wfn, const double lambda, const std::array<vec, 2>* occupations) {
	//what the step's writers print (tscb check, AutoAux, the .tshb fit) goes to SCF.log, so the console keeps
	//only the lambda table; fatal errors still reach the console, error_check restores cout first
	struct cout_restore { std::streambuf* b; ~cout_restore() { std::cout.rdbuf(b); } } console{ std::cout.rdbuf(writer.log.rdbuf()) };
	writer.log << "Creating .tscb file from converged SCF calculation..." << std::endl;
	//the energy of the run that left wfn, without the perturbation
	dusk::Result r;
	r.wfn = wfn;
	r.energy = writer.v.E_total;
	std::vector<WFN> sf_wave_vec;
	sf_wave_vec.push_back(wfn_from_dusk(r, dusk_->in, occupations));
	const _time_point fwd_t0 = get_time();
	dMatrix2 D_total = half_density(wfn, occupations);
	if (cluster_.order() > 1) cluster_.average(D_total);
	//the scattering factor table of the converged density: by the tsc route at the first step, from the grid after it
	const itsc_block result = sf.result_table(D_total, sf_wave_vec, writer.log, weight_every_ > 0 && lambda != 0.0);
	//the atomic charges of density-following shares, from the partitioned rho of the table
	if (sf.XG.ws && (!sf.XR.on || sf.XR.lmax >= 0)) {
		writer.log << "XCW grid charges at lambda " << std::fixed << std::setprecision(5) << lambda << ":" << std::setprecision(6);
		for (int a = 0; a < sf.model_data.ncen; a++) {
			double e = 0;
			for (int p = 0; p < static_cast<int>(sf.XG.rho_s[a].size()); p++) e += sf.XG.rho_s[a][p];
			writer.log << " " << sf.asym_atoms[a].label << " " << sf.asym_atoms[a].type - e;
		}
		writer.log << std::endl;
	}
	//NOSPHERA2_XCW_GRID_FCHECK: F_calc from the scattering factors of this table against the one the SCF
	//used at the same density
	if (tuning("NOSPHERA2_XCW_GRID_FCHECK")) {
		const double fwd_ms = get_msec(fwd_t0, get_time());
		const cvec F_I = sf.scatter_data.F_calc;
		sf.calc_F_calc(result);
		double dmax = 0.0, fmax = 0.0, num = 0.0, den = 0.0;
		for (size_t r = 0; r < F_I.size(); r++) {
			const double d = std::abs(sf.scatter_data.F_calc[r] - F_I[r]);
			dmax = std::max(dmax, d);
			fmax = std::max(fmax, std::abs(F_I[r]));
			num += std::abs(std::abs(sf.scatter_data.F_calc[r]) - std::abs(F_I[r]));
			den += std::abs(F_I[r]);
		}
		sf.scatter_data.F_calc = F_I;
		std::cout << "grid F check lambda " << lambda << ": max|dF|/max|F| " << std::scientific << std::setprecision(2) << dmax / fmax
			<< " sum||F_grid|-|F_I||/sum|F_I| " << num / den << std::fixed << " forward " << fwd_ms << " ms" << std::endl;
	}
	const std::string base = "NA2_" + lambda_tag(lambda);
	if (opt->write_tshb)
		write_tshb(sf_wave_vec[0], result, base + ".tshb");
	//NOSPHERA2_XCW_TSHB_TABLE: the table beside the .tshb, to compare the two
	if (!opt->write_tshb || tuning("NOSPHERA2_XCW_TSHB_TABLE"))
		result.write_tscb_file("test.cif", base + ".tscb");
	sf_wave_vec[0].write_wfn(base + ".wfn", false, true);
	if (!sf.ext_p_.empty())
		writer.log << "XCW lambda " << lambda << ": " << sf.extinction_report() << std::endl;
	if (opt->print_F)
		sf.write_F_calc(base + "_Fcalc.txt");
	//Gaussian's phases are bite's: no f(+-3), g(+-3), g(+-4) sign flips here
	err_checkf(wfn.nmo == wfn.nbf, "XCW: " + base + ".fchk would need all " + std::to_string(wfn.nbf) + " orbitals, the basis is linearly dependent (" + std::to_string(wfn.nmo) + " kept)", writer.log);
	la::scale(D_total, 2.0);
	write_pure_fchk(base + ".fchk", dusk_->in, wfn, to_dusk(D_total), writer.v.E_total);
	if (opt->xcw_settings.nbo_output)
		sf_wave_vec[0].write_nbo(base + ".47", opt->debug, &writer.log);
	//Neither file written above can carry this analysis - a .wfn has bare primitives and
	//the fchk reader keeps no shells - so -rgbi runs it here, on the refined wavefunction,
	//and its report goes to a file of its own per lambda
	if (opt->rgbi) {
		std::ofstream rgbi_out(base + "_RGBI.txt");
		std::streambuf* const cout_buf = std::cout.rdbuf(rgbi_out.rdbuf());
		Roby_information Roby(sf_wave_vec[0], opt->rgbi_group_sets, !opt->rgbi_no_sym,
			opt->rgbi_orbital_basis == RGBIOrbitalBasis::ANO, opt->rgbi_EVs, opt->rgbi_theta,
			opt->rgbi_legacy_cutoff);
		std::cout.rdbuf(cout_buf);
		writer.log << "RGBI analysis written to " << base << "_RGBI.txt" << std::endl;
	}
}

//The atoms (bohr), the orbital basis (and the density fitting basis when one is set) and dusk's SCF
bite::Basis XCW_wrapper::setup_system() {
	const options::XCW_settings& xs = opt->xcw_settings;
	err_checkf(xs.scf_backend == "dusk", "scf_backend " + xs.scf_backend + ": only dusk; occ's SCF is removed", std::cout);
	ivec Z;
	std::vector<d3> pos;
	for (int a = 0; a < static_cast<int>(sf.asym_atoms.size()); a++) {
		Z.push_back(sf.asym_atoms[a].type);
		pos.push_back(sf.asym_atoms[a].pos);
	}
	//XCW applies no ECP, and a def2 set beyond Kr is the valence set of one: its core electrons would sit in valence functions
	if (xs.basis_overrides.empty() && sf.orbital_basis->get_name().find("def2") != std::string::npos)
		for (int a = 0; a < static_cast<int>(Z.size()); a++)
			err_checkf(constants::ECP_core_electrons(constants::ECP_electrons, Z[a]) == 0, "XCW applies no ECPs and " + sf.orbital_basis->get_name() +
				" leaves the core of " + constants::atnr2letter(Z[a]) + " to one: use an all-electron basis such as jorge-DZP", std::cout);
	dusk::Input in = dusk_input(Z, pos, xs.charge, xs.multiplicity, *sf.orbital_basis);
	// The SCF gets its slice of the settings and no more
	options::SCF_settings scf_settings = xs;
	scf_settings.incremental = opt->xcw_incremental;
	dusk::Options& o = in.options;
	o = scf_options(scf_settings, writer.log);
	if (opt->xcw_int_precision > 0.0) o.integral_threshold = opt->xcw_int_precision;
	o.threads = std::max(0, opt->threads); //NoSpherA2's -1 (unset) is dusk's 0, the OpenMP default
	o.memory_mb = opt->dusk_memory_mb();
	//save_eri / read_eri: dusk reads <path>.dusk when it holds the integrals of this basis and geometry, else builds and
	//writes it, in bite's format
	const std::filesystem::path& eri = xs.eri_save_path.empty() ? xs.eri_read_path : xs.eri_save_path;
	if (!eri.empty()) o.eri_file = eri.string() + ".dusk";
	else o.spill = dusk::Spill::Never; //reading the integrals back is no faster than recomputing them
	//NOSPHERA2_DUSK_WARM_TRAH: a warm-started lambda goes straight to the second-order solver; unset keeps dusk's
	//default (on), =0 starts it under DIIS
	if (const char* e = tuning("NOSPHERA2_DUSK_WARM_TRAH")) o.warm_start_second_order = std::string(e) != "0";
	//NOSPHERA2_DUSK_VERBOSE: dusk's own iteration lines and solver messages on the console
	if (const char* e = tuning("NOSPHERA2_DUSK_VERBOSE")) o.verbosity = std::atoi(e);
	if (!xs.guess_basis_name.empty()) in.guess_basis = dusk_basis(*BasisSetLibrary::get_basis_set(xs.guess_basis_name), Z);
	if (!xs.df_basis_name.empty()) {
		in.aux_basis = dusk_basis(*fitting_set(xs.df_basis_name, Z, pos, *sf.orbital_basis), Z);
		o.jk = dusk::JKMethod::RI;
	}
	const bite::Basis ao = dusk_bite_basis(in);
	if (xs.cluster_symmetry && xs.grown) {
		cluster_ = cluster_symmetry(sf.full_cell, in, ao);
		writer.log << "Cluster symmetry: " << cluster_.order() << " space-group operations map the cluster onto itself:" << cluster_.operations << std::endl;
	}
	std::string hessian_df = xs.hessian_df_basis_name;
	if (hessian_df.empty() && xs.df_basis_name.empty() && eri.empty()) {
		bite::ExecOptions e;
		e.screening.threshold = o.integral_threshold;
		const double store = bite::StoredJK::bytes_needed(ao, e) / 1048576.0;
		if (store > o.memory_mb) {
			hessian_df = "def2-universal-jkfit";
			o.hessian_threshold = 100.0 * o.integral_threshold;
			writer.log << "Two-electron integrals (" << static_cast<long long>(store) << " MB) exceed the budget of " << static_cast<long long>(o.memory_mb) <<
				" MB: recomputed every build; second-order products fitted with " << hessian_df << " if that fits, else screened at " << o.hessian_threshold << std::endl;
		}
	}
	if (!hessian_df.empty() && hessian_df != "none") in.hessian_aux_basis = dusk_basis(*fitting_set(hessian_df, Z, pos, *sf.orbital_basis), Z);
	integral_cost_table(in, xs.df_basis_name, *sf.orbital_basis, true, writer.log);
	writer.log << "XCW SCF backend: dusk";
	if (!eri.empty()) writer.log << "; integral file " << o.eri_file << (xs.df_basis_name.empty() ? "" : " (unused: df_basis fits them)");
	writer.log << std::endl;
	dusk_ = std::make_unique<dusk_solver>(std::move(in), writer, static_cast<SCF_coupling&>(*this));
	if (cluster_.order() > 1) dusk_->hold_symmetry(&cluster_);
	//GPU: J and K from the integrals the device holds when there is one; -tune NOSPHERA2_XCW_GPU_JK=0 keeps dusk's builder
	const char* gpu_jk = tuning("NOSPHERA2_XCW_GPU_JK");
	dusk_->use_device_jk(ao, opt->use_gpu && opt->gpu_itensor && !(gpu_jk && std::string(gpu_jk) == "0"), !opt->no_date);
	return ao;
}

//Everything a converged step puts on screen, in the order it always has: the halting statistic
//first so its A^2 can be the last column of the row
void XCW_wrapper::report_lambda(const double lambda, const dusk::Wavefunction& wfn, const bool write_result) {
	//lambda 0 does not feel F: density-following shares are fit once, to the converged density, and the row is of them
	if (lambda == 0.0 && sf.XG.ws) {
		weight_D_fit_ = spin_summed(wfn);
		sf.XG.refresh = true;
		sf.calc_F_calc(weight_D_fit_);
		sf.XG.refresh = false;
		sf.eval_scale();
		sf.calc_criteria();
	}
	if (cluster_.order() > 1) {
		dMatrix2 D = spin_summed(wfn);
		writer.log << "Cluster symmetry: largest element of D - its average " << std::scientific << std::setprecision(2) << 2.0 * cluster_.average(D) << std::defaultfloat << std::endl;
	}
	if (opt->xcw_settings.xcw_gaussian_halt)
		evaluate_gaussian_halting(lambda);
	const fit_quality fit = cryst_crit();
	writer.v.criterion = fit.criterion;
	writer.v.GooF2 = fit.GooF2;
	writer.v.R1 = fit.R1;
	writer.v.criterion_all = fit.criterion_all;
	writer.v.R1_all = fit.R1_all;
	writer.v.wR2 = fit.wR2;
	writer.v.wR2_all = fit.wR2_all;
	writer.v.has_A2 = opt->xcw_settings.xcw_gaussian_halt && !gaussian_halt_history_.empty();
	if (writer.v.has_A2) writer.v.A2 = gaussian_halt_history_.back().A2;
	writer.v.has_free = opt->xcw_settings.free_percent > 0;
	if (writer.v.has_free) {
		sf.calc_free_criteria();
		writer.v.criterion_free = sf.quality_criteria.criterion_free;
		writer.v.R1_free = sf.quality_criteria.R1_free;
		//an intermediate step of approach_lambda has no files to go back to
		if (write_result) free_last_lambda_ = lambda;
		if (write_result && (free_best_ < 0 || writer.v.criterion_free < free_best_)) {
			free_best_ = writer.v.criterion_free;
			free_best_lambda_ = lambda;
		}
	}
	writer.v.scale = sf.scatter_data.scale;
	writer.v.extinction = sf.extinction_report();
	writer.lambda_line();
	writer.log << "XCW lambda " << std::fixed << std::setprecision(5) << lambda << " to all digits: criterion " << std::scientific << std::setprecision(12)
		<< fit.criterion << " GooF2 " << fit.GooF2 << " energy " << writer.v.E_total << " target " << writer.v.quant << std::defaultfloat << std::endl;
	last_row_ = writer.v;
	if (write_result) {
		const _time_point tscb_t0 = get_time();
		write_step_results(wfn, lambda);
		throughput::record_time("XCW tscb", false, get_msec(tscb_t0, get_time()));
	}
	if (tuning("NOSPHERA2_XCW_WEIGHT_CHECK") && sf.XG.ws)
		weight_check(wfn, lambda);
	const std::string shares = sf.grid_weight_report();
	if (!shares.empty()) {
		std::ostringstream s;
		s << "XCW lambda " << std::fixed << std::setprecision(5) << lambda << ": " << shares;
		if (weight_every_ < 0 && lambda != 0.0) s << ", " << weight_rounds_ << " more solves";
		std::cout << s.str() << std::endl;
		writer.log << s.str() << std::endl;
	}
	weight_rounds_ = 0;
}

//F_calc, scale and criteria are left of the refit shares
bool XCW_wrapper::refit_moves(const dusk::Wavefunction& wfn, const double lambda) {
	const dMatrix2 D = spin_summed(wfn);
	sf.calc_F_calc(D);
	const cvec F0 = sf.scatter_data.F_calc;
	weight_D_fit_ = D;
	sf.XG.refresh = true;
	sf.calc_F_calc(D);
	sf.XG.refresh = false;
	sf.eval_scale();
	sf.calc_criteria();
	double d = 0, m = 0;
	for (int r = 0; r < sf.model_data.nr; r++) {
		d = std::max(d, std::abs(sf.scatter_data.F_calc[r] - F0[r]));
		m = std::max(m, std::abs(F0[r]));
	}
	const char* ft = tuning("NOSPHERA2_XCW_WEIGHT_FTOL");
	const bool moved = d > (ft ? std::atof(ft) : 1e-5) * m;
	writer.log << "XCW lambda " << std::fixed << std::setprecision(5) << lambda << ": shares refit to the converged density, max |dF| "
		<< std::scientific << std::setprecision(3) << d << " of max |F| " << m << (moved ? ", solved again" : "") << std::defaultfloat << std::endl;
	weight_rounds_ += moved;
	return moved;
}

//F(D1, s1) against F(D1, s0), what the shares' move over the step does, and F(D1, s0) against F(D0, s0), what the density's does,
//D0 and s0 the step before's; the first is the derivative term the perturbation leaves out, taken over a whole step
void XCW_wrapper::weight_check(const dusk::Wavefunction& wfn, const double lambda) {
	const dMatrix2 D1 = spin_summed(wfn);
	const vec2 w1 = sf.XG.w;
	if (weight_D_.extent(0) == 0) {
		weight_D_ = D1;
		weight_w_ = w1;
		return;
	}
	const cvec F_keep = sf.scatter_data.F_calc;
	const double scale_keep = sf.scatter_data.scale;
	const auto q_keep = sf.quality_criteria;
	double R1[3];
	cvec F[3];
	const dMatrix2* Ds[3] = { &D1, &D1, &weight_D_ };
	const vec2* ws[3] = { &w1, &weight_w_, &weight_w_ };
	for (int c = 0; c < 3; c++) {
		sf.XG.w = *ws[c];
		sf.grid_F(*Ds[c]);
		sf.solve_scale();
		sf.calc_criteria();
		F[c] = sf.scatter_data.F_calc;
		R1[c] = sf.quality_criteria.R1;
	}
	double dw = 0, dd = 0, fm = 0;
	for (int r = 0; r < sf.model_data.nr; r++) {
		dw = std::max(dw, std::abs(F[0][r] - F[1][r]));
		dd = std::max(dd, std::abs(F[1][r] - F[2][r]));
		fm = std::max(fm, std::abs(F[0][r]));
	}
	std::ostringstream s;
	s << "XCW share check lambda " << std::fixed << std::setprecision(5) << lambda << ": max |dF| over the step from the shares "
		<< std::scientific << std::setprecision(3) << dw << ", from the density " << dd << " (max |F| " << fm << "); R1(gt) "
		<< std::fixed << std::setprecision(5) << R1[0] << " with this step's shares, " << R1[1] << " with the last step's";
	std::cout << s.str() << std::endl;
	writer.log << s.str() << std::endl;
	sf.XG.w = w1;
	sf.scatter_data.F_calc = F_keep;
	sf.scatter_data.scale = scale_keep;
	sf.quality_criteria = q_keep;
	weight_D_ = D1;
	weight_w_ = w1;
}

//The structure factor side of the run: Debye-Waller and phase factors, the anomalous dispersion
//corrections, XCW's integration grid and the RI partition when asked for, on the device when asked to
void XCW_wrapper::setup_structure_factors(const bite::Basis& ao) {
	sf.set_DW();
	sf.set_phases();
	sf.set_anom();
	//the symmetry links of the reflections, the AO pair screen, the atom grids and the AO values on them in blocks
	sf.setup_grid(ao);
	//(mu nu|P) and the factorised fit metric of the RI partition
	if (opt->xcw_partition == "ri")
		sf.setup_ri(ao);
	const char* wu = tuning("NOSPHERA2_XCW_WEIGHT_UPDATE");
	weight_every_ = wu ? std::max(0, std::atoi(wu)) : -1;
	const char* wd = tuning("NOSPHERA2_XCW_WEIGHT_DTOL");
	weight_dtol_ = wd ? std::atof(wd) : 1e-3;
#ifdef NOSPHERA2_USE_GPU
	//GPU: the grid's two block GEMMs on the device, the transform between them stays on the host.
	//Single precision there, so not under i_double
	if (opt->gpu_itensor && opt->use_gpu && !opt->xcw_settings.grid_double) {
		const bool held = sf.hold_grid_gpu();
		if (!(opt->no_date))
			std::cerr << "GPU in use: XCW grid blocks on " << (held ? "the device" : "the CPU - device unavailable or the blocks too large") << std::endl;
	}
#endif
}

//The orbitals a previous run wrote for the start lambda, when the settings ask for them
bool XCW_wrapper::read_start_guess(dusk::Wavefunction& wfn, const bite::Basis& ao) {
	if (!opt->xcw_settings.read_first_guess) return false;
	wfn = dusk_guess_from_fchk("NA2_" + lambda_tag(opt->xcw_settings.xcw_start_value) + ".fchk", ao);
	return true;
}

//One SCF at lambda from the orbitals in wfn (a fresh guess unless use_guess), reported when it
//converged; wfn holds the result
bool XCW_wrapper::run_lambda(const double lambda, dusk::Wavefunction& wfn, const bool use_guess, const bool write_result) {
	using ws = options::SF_settings::weight_scheme;
	const ws scheme = opt->xcw_settings.weight;
	//SHELX weights held fixed for the whole step (as SHELXL within a cycle), P from the Fc it starts from; the
	//first step fills them at its first evaluation (ensure_cryst_weights)
	if ((scheme != ws::sigma || opt->xcw_settings.robust_c > 0) && !sf.sig_I_.empty()) {
		sf.update_cryst_weights();
		writer.log << "XCW weight: " << sf.weight_report() << std::endl;
	}
	lambda_ = lambda;
	weight_count_ = 0;
	weight_hold_ = weight_moved_ = false;
	//DIIS iterations with damping, level shift and rescue, then TRAH steps where DIIS stalls
	auto solve = [&](const bool guess) { return dusk_->run(lambda, wfn, guess); };
	bool converged = solve(use_guess);
	//shares held within a solve and refit to its density until that no longer moves F: the fixed point refitting at every
	//evaluation goes for, with every solve one objective for TRAH to accept steps on
	for (int round = 0; converged && weight_every_ < 0 && sf.XG.ws && lambda != 0.0 && round < 20 && refit_moves(wfn, lambda); round++)
		converged = (weight_hold_ = true) && solve(true);
	if (converged) report_lambda(lambda, wfn, write_result);
	//new_shelx / chebyshev_opt: a, b or A_r refit to this step's converged Fc, used from the next step on
	if (converged && (scheme == ws::shelx_opt || scheme == ws::chebyshev_opt)) {
		sf.optimise_cryst_weights();
		const std::string s = "XCW weight refit: " + sf.weight_report();
		writer.log << s << std::endl;
		std::cout << s << std::endl;
	}
	return converged;
}

//After lambda failed from last_lambda: halve the step until one converges, then try lambda again
//from there, until lambda converges or the step falls below min_step. last_lambda and last_wfn
//follow every intermediate step that converged
bool XCW_wrapper::approach_lambda(const double lambda, const double min_step, double& last_lambda, dusk::Wavefunction& last_wfn, dusk::Wavefunction& wfn) {
	double lambda_step = lambda - last_lambda;
	bool converged = false;
	while (!converged && lambda_step > min_step) {
		lambda_step *= 0.5;
		const double trial_lambda = std::min(lambda, last_lambda + lambda_step);
		writer.log << "XCW: retrying lambda " << std::fixed << std::setprecision(8) << trial_lambda
			<< " from converged lambda " << last_lambda << " with step " << lambda_step << std::endl;
		std::cout << "XCW: retrying lambda " << std::fixed << std::setprecision(8) << trial_lambda
			<< " with step " << lambda_step << std::endl;
		dusk::Wavefunction trial = last_wfn;
		if (!run_lambda(trial_lambda, trial, true, trial_lambda == lambda)) continue;
		if (trial_lambda == lambda) {
			wfn = std::move(trial);
			return true;
		}
		last_lambda = trial_lambda;
		last_wfn = trial;
		lambda_step = std::min(2.0 * lambda_step, lambda - last_lambda);
		wfn = last_wfn;
		converged = run_lambda(lambda, wfn, true, true);
	}
	return converged;
}

//At the end of the planned scan with A^2 still falling, one more step, up to max_extra_steps
//beyond the requested range, so a trend that never turns at most doubles the scan
void XCW_wrapper::extend_scan(const double lambda, int& planned_steps, int& extra_steps, const int max_extra_steps) {
	double estimated_minimum = 0.0;
	if (!halting_minimum_beyond_scan(gaussian_halt_history_, estimated_minimum)) return;
	std::ostringstream msg;
	msg << std::fixed << std::setprecision(5)
		<< "XCW: A^2 is still falling at lambda " << lambda << ", so the minimum is outside the requested range - ";
	if (extra_steps < max_extra_steps) {
		planned_steps++;
		extra_steps++;
		msg << "extending the scan to lambda " << (lambda + opt->xcw_settings.xcw_step_size)
			<< " (extra step " << extra_steps << " of at most " << max_extra_steps << ")";
		if (estimated_minimum > 0.0)
			msg << ", extrapolated minimum near lambda ~= " << estimated_minimum;
	}
	else
		msg << "stopping anyway, the scan has already been extended by its limit of "
			<< max_extra_steps << " steps; raise max_value in -do_XCW to continue";
	writer.log << msg.str() << std::endl;
	std::cout << msg.str() << std::endl;
}

void XCW_wrapper::run() {
	//the molecule, the orbital basis and the SCF solver
	const bite::Basis ao = setup_system();
	//DW, phase and anomalous dispersion factors, the integration grid with its AO values and the RI partition
	setup_structure_factors(ao);
	//NOSPHERA2_XCW_RCHECK=<fchk>: scale, extinction and R1 of that converged wavefunction against this model and
	//data, its F_calc in rcheck_Fcalc.txt, then stop; no integrals, no SCF
	if (const char* rc = tuning("NOSPHERA2_XCW_RCHECK")) {
		weight_D_fit_ = spin_summed(dusk_guess_from_fchk(rc, ao));
		sf.XG.refresh = true;
		sf.calc_F_calc(weight_D_fit_);
		sf.XG.refresh = false;
		//the SCF calls eval_scale every iteration, so scale and extinction have settled by convergence
		for (int i = 0; i < 10; i++) sf.eval_scale();
		//shelx_opt / chebyshev_opt: refit the parameters and the scale and extinction under them until they hold to 1e-4
		const auto ws = opt->xcw_settings.weight;
		for (int i = 0; i < 50 && (ws == options::SF_settings::weight_scheme::shelx_opt || ws == options::SF_settings::weight_scheme::chebyshev_opt); i++) {
			const vec ab = sf.weight_ab_;
			sf.optimise_cryst_weights();
			for (int j = 0; j < 10; j++) sf.eval_scale();
			std::cout << "XCW weight refit: " << sf.weight_report() << std::endl;
			bool held = ab.size() == sf.weight_ab_.size();
			for (size_t k = 0; held && k < ab.size(); k++) held = std::abs(ab[k] - sf.weight_ab_[k]) < 1e-4;
			if (held) break;
		}
		sf.calc_criteria();
		std::ostringstream s;
		s << "XCW RCHECK " << rc << ": R1 " << sf.quality_criteria.R1 << " R1(all) " << sf.quality_criteria.R1_all
			<< " wR2 " << sf.quality_criteria.wR2 << " wR2(all) " << sf.quality_criteria.wR2_all
			<< " GooF " << sf.quality_criteria.GooF2 << " scale " << sf.scatter_data.scale << " " << sf.extinction_report();
		s << " weight " << sf.weight_report();
		std::cout << s.str() << std::endl;
		writer.log << s.str() << std::endl;
		sf.write_F_calc("rcheck_Fcalc.txt");
		return;
	}
	dusk::Wavefunction last_wfn, prev_wfn;
	bool has_guess = read_start_guess(last_wfn, ao);
	dMatrix2 S_ao(ao.nbf(), ao.nbf());
	bite::overlap(ao, S_ao.data());
	std::cout << "More detailed output in SCF.log file..." << std::endl;
	if (opt->xcw_settings.XWR_type == 2) {
		std::cout << "XCW: fitting against the 1/|H|^2-weighted residual self-energy criterion "
			<< "Criterion below is the square of this weighted quantity, not the classical GooF^2." << std::endl;
		writer.log << "XCW: fitting against the 1/|H|^2-weighted residual self-energy criterion "
			<< "Criterion below is the square of this weighted quantity, not the classical GooF^2." << std::endl;
	}
	const bool fixed_orbitals = opt->xcw_casci_orbitals > 0 || opt->xcw_excited_root >= 0;
	err_checkf(opt->xcw_casci_orbitals == 0 || opt->xcw_excited_root < 0, "-xcw_casci and -xcw_excited are separate fits", std::cout);
	if (opt->xcw_casci_orbitals > 0)
		run_casci(last_wfn, has_guess);
	else if (opt->xcw_excited_root >= 0)
		run_excited(last_wfn, has_guess);
	else
		XCW_log_writer::console_header(opt->xcw_settings.xcw_gaussian_halt, opt->xcw_settings.free_percent > 0);
	//The lambda scan: each step starts from the orbitals of the last converged one, extrapolated
	//along the path of the two before when asked to (-xcw_extrapolate)
	const double min_lambda_step = opt->xcw_settings.xcw_step_size / 128.0;
	double last_lambda = opt->xcw_settings.xcw_start_value, prev_lambda = last_lambda;
	bool have_prev = false;
	int planned_steps = fixed_orbitals ? 0 : opt->xcw_settings.num_xcw_steps, extra_steps = 0;
	const int max_extra_steps = opt->xcw_settings.num_xcw_steps;
	for (int step = 0; step < planned_steps; step++) {
		const double lambda = step * opt->xcw_settings.xcw_step_size + opt->xcw_settings.xcw_start_value;
		dusk::Wavefunction wfn = last_wfn;
		if (opt->xcw_extrapolate && have_prev)
			extrapolate_orbitals(wfn, prev_wfn, S_ao, (lambda - last_lambda) / (last_lambda - prev_lambda));
		//one SCF at this lambda and, when it converged, its row and its files
		bool converged = run_lambda(lambda, wfn, has_guess, true);
		//after the first step, so that density-following shares are the scheme's
		if (step == 0 && converged && tuning("NOSPHERA2_XCW_ADJOINT_CHECK"))
			sf.check_adjoint();
		if (step == 0 && converged && tuning("NOSPHERA2_DUSK_FD_CHECK"))
			dusk_->fd_check(wfn, std::cout);
		if (!converged && step > 0)
			converged = approach_lambda(lambda, min_lambda_step, last_lambda, last_wfn, wfn);
		if (!converged) {
			//step 0 has no converged neighbour to continue from, so it is not retried
			std::ostringstream why;
			why << "XCW: unable to converge lambda " << std::fixed << std::setprecision(8) << lambda;
			if (step == 0)
				why << " in " << opt->xcw_settings.max_scf_iterations << " SCF iterations (raise max_iter or loosen the criteria); stopping scan.";
			else
				why << " with a continuation step above " << min_lambda_step << "; stopping scan.";
			writer.log << why.str() << std::endl;
			std::cout << why.str() << std::endl;
			break;
		}
		//the jump off the unconstrained lambda 0 is far from linear, so it is never extrapolated
		have_prev = has_guess && lambda > last_lambda && last_lambda != 0.0;
		prev_wfn = std::move(last_wfn);
		prev_lambda = last_lambda;
		last_wfn = std::move(wfn);
		last_lambda = lambda;
		has_guess = true;
		if (opt->xcw_settings.xcw_gaussian_halt && step + 1 == planned_steps)
			extend_scan(lambda, planned_steps, extra_steps, max_extra_steps);
		//Progress estimate every 5 lambda steps; not at the last one, the summary below prints a final one
		if (opt->xcw_settings.xcw_gaussian_halt && (step + 1) % 5 == 0 && step + 1 < planned_steps)
			report_halting_progress_estimate(false);
	}
	if (opt->xcw_settings.xcw_gaussian_halt)
		report_gaussian_halting_summary();
#ifdef NOSPHERA2_USE_GPU
	//GPU: gives the grid blocks back
	xcw_grid_gpu_release();
	sf.XG.on_device = false;
#endif
	//the device's integrals go back with the scan
	dusk_->release_device_jk();
	//the model summary of the last converged step; the (all) values only where the fit set leaves reflections out
	{
		const XCW_log_writer::values& v = last_row_;
		std::ostringstream s;
		s << "XCW final model: lambda " << std::fixed << std::setprecision(5) << v.lambda << " R1 " << v.R1 << " wR2 " << v.wR2;
		if (v.R1_all != v.R1 || v.wR2_all != v.wR2) s << " R1(all) " << v.R1_all << " wR2(all) " << v.wR2_all;
		s << " GooF " << std::setprecision(4) << v.GooF2 << " scale " << std::setprecision(6) << v.scale;
		if (!v.extinction.empty()) s << " " << v.extinction;
		s << " weight " << sf.weight_report();
		writer.log << s.str() << std::endl;
		std::cout << s.str() << std::endl;
	}
	if (free_best_ >= 0) {
		std::ostringstream s;
		s << "XCW free set: lowest Crit(free) " << std::fixed << std::setprecision(4) << free_best_ << " at lambda " << std::setprecision(5) << free_best_lambda_
			<< ", files NA2_" << lambda_tag(free_best_lambda_) << ".*";
		if (free_best_lambda_ == free_last_lambda_) s << "; this is the last lambda of the scan, so the minimum may lie beyond it";
		writer.log << s.str() << std::endl;
		std::cout << s.str() << std::endl;
	}
	std::cout << "Finished XCW fitting procedure." << std::endl;
}

//The lambda-0 RHF, then per lambda of the settings the CI vector minimising E + lambda criterion (CI_XCW_solver), each
//step from the last one's; its row, its largest determinant weights and its natural orbitals as the step's files
void XCW_wrapper::run_casci(dusk::Wavefunction& wfn, const bool has_guess) {
	using ws = options::SF_settings::weight_scheme;
	const ws scheme = opt->xcw_settings.weight;
	err_checkf(opt->xcw_settings.hf_type == options::spin_kind::restricted && !opt->xcw_settings.rohf && opt->xcw_settings.multiplicity == 1, "-xcw_casci needs a closed-shell RHF reference", std::cout);
	err_checkf(!sf.XG.ws, "-xcw_casci holds the atoms' shares fixed: not with -tfvc, -mbis or -embis", std::cout);
	err_checkf(!opt->xcw_settings.xcw_gaussian_halt, "-xcw_casci scans the settings' lambdas without the Gaussian halting", std::cout);
	err_checkf(opt->xcw_settings.free_percent <= 0, "-xcw_casci reports no free set: remove free_set", std::cout);
	weight_count_ = 0;
	err_checkf(dusk_->run(0.0, wfn, has_guess), "-xcw_casci: the lambda-0 RHF did not converge", std::cout);
	const double E_rhf = writer.v.E_total;
	dusk::CIOptions ci;
	ci.frozen_core = (wfn.nalpha + wfn.nbeta - opt->xcw_casci_electrons) / 2;
	ci.active_orbitals = opt->xcw_casci_orbitals;
	ci.active_electrons = opt->xcw_casci_electrons;
	std::unique_ptr<dusk::CIOperator> op;
	try { op = std::make_unique<dusk::CIOperator>(dusk_->scf, dusk_->last, ci); }
	catch (const std::exception& e) { err_checkf(false, std::string("-xcw_casci: ") + e.what(), std::cout); }
	const int ni = op->frozen_core(), n = op->active_orbitals(), ne = op->active_electrons(), nbf = static_cast<int>(wfn.nbf);
	const dMatrix2 C = from_dusk(wfn.C[0]), C_act = la::block(C, 0, ni, nbf, n);
	CI_XCW_solver fit(std::move(*op), la::block(C, 0, 0, nbf, ni), C_act, *this);
	std::ostringstream head;
	head << "XCW CASCI(" << ne << "," << n << ") above " << ni << " internal orbitals of the lambda-0 RHF, E(RHF) "
		<< std::fixed << std::setprecision(9) << E_rhf << "; the orbitals stay fixed, the CI vector is fitted";
	std::cout << head.str() << std::endl;
	writer.log << head.str() << std::endl;
	XCW_log_writer::console_header(false);
	for (int step = 0; step < opt->xcw_settings.num_xcw_steps; step++) {
		const double lambda = step * opt->xcw_settings.xcw_step_size + opt->xcw_settings.xcw_start_value;
		if ((scheme != ws::sigma || opt->xcw_settings.robust_c > 0) && !sf.sig_I_.empty())
			sf.update_cryst_weights();
		fit.lambda = lambda;
		const bool converged = fit.run(step > 0);
		writer.log << "XCW CASCI lambda " << lambda << ": " << fit.iterations() << " Newton steps" << (converged ? "" : ", not converged") << std::endl;
		if (!converged) {
			std::cout << "XCW: unable to converge the CI vector at lambda " << std::fixed << std::setprecision(8) << lambda << "; stopping scan." << std::endl;
			break;
		}
		const fit_quality q = fit.cryst_crit();
		writer.v = {};
		writer.v.lambda = lambda;
		writer.v.E_total = fit.energy();
		writer.v.quant = fit.target();
		writer.v.criterion = q.criterion;
		writer.v.GooF2 = q.GooF2;
		writer.v.R1 = q.R1;
		writer.v.criterion_all = q.criterion_all;
		writer.v.R1_all = q.R1_all;
		writer.v.wR2 = q.wR2;
		writer.v.wR2_all = q.wR2_all;
		writer.v.scale = sf.scatter_data.scale;
		writer.v.extinction = sf.extinction_report();
		writer.lambda_line();
		last_row_ = writer.v;
		//the natural orbitals of the step: the active block diagonalises g, internal ones hold two electrons
		vec g_eig;
		dMatrix2 U;
		err_checkf(la::sym_eig(fit.g(), g_eig, U), "-xcw_casci: dsyev failed on the active 1-RDM", std::cout);
		dusk::Wavefunction w = wfn;
		std::array<vec, 2> occupations{ vec(wfn.nmo, 0.0), vec() };
		vec n_act(n);
		for (int k = 0; k < ni; k++) occupations[0][k] = 2.0;
		for (int k = 0; k < n; k++) {
			n_act[k] = occupations[0][ni + k] = g_eig[n - 1 - k];
			for (int i = 0; i < nbf; i++) {
				double x = 0.0;
				for (int t = 0; t < n; t++) x += C_act(i, t) * U(t, n - 1 - k);
				w.C[0](i, ni + k) = x;
			}
		}
		const vec& c = fit.root().c;
		vec c2(c.size());
		for (size_t k = 0; k < c.size(); k++) c2[k] = c[k] * c[k];
		ivec order(c2.size());
		std::iota(order.begin(), order.end(), 0);
		const int top = std::min(4, static_cast<int>(order.size()));
		//ties at the printed digits by index: degenerate determinants come out in one order whatever the round-off
		std::partial_sort(order.begin(), order.begin() + top, order.end(), [&](int a, int b) {
			const double ra = std::round(1e6 * c2[a]), rb = std::round(1e6 * c2[b]);
			return ra != rb ? ra > rb : a < b;
		});
		std::ostringstream s;
		s << "XCW CASCI lambda " << std::fixed << std::setprecision(5) << lambda << ": |c|^2" << std::setprecision(6);
		for (int k = 0; k < top; k++) s << " " << c2[order[k]] << " (det " << order[k] << ")";
		s << ", active natural occupations";
		for (int k = 0; k < n; k++) s << " " << n_act[k];
		std::cout << s.str() << std::endl;
		writer.log << s.str() << std::endl;
		write_step_results(w, lambda, &occupations);
		if (scheme == ws::shelx_opt || scheme == ws::chebyshev_opt) {
			sf.optimise_cryst_weights();
			const std::string r = "XCW weight refit: " + sf.weight_report();
			writer.log << r << std::endl;
			std::cout << r << std::endl;
		}
	}
}

//The lambda-0 RHF, the unrelaxed density of one CIS root and the population p of D(p) = (1 - p) D_0 + p D_exc that fits
//the data best; p is an occupancy, so no lambda is scanned
void XCW_wrapper::run_excited(dusk::Wavefunction& wfn, const bool has_guess) {
	using ws = options::SF_settings::weight_scheme;
	const int root = opt->xcw_excited_root;
	err_checkf(opt->xcw_settings.hf_type == options::spin_kind::restricted && !opt->xcw_settings.rohf && opt->xcw_settings.multiplicity == 1, "-xcw_excited needs a closed-shell RHF reference", std::cout);
	err_checkf(!sf.XG.ws, "-xcw_excited holds the atoms' shares fixed: not with -tfvc, -mbis or -embis", std::cout);
	err_checkf(!opt->xcw_settings.xcw_gaussian_halt, "-xcw_excited scans no lambdas: not with the Gaussian halting", std::cout);
	err_checkf(opt->xcw_settings.free_percent <= 0, "-xcw_excited scans no lambdas: not with free_set", std::cout);
	//the CIS products need non-symmetric exchange, which a host J/K builder does not give: dusk's own from the start
	dusk_->release_device_jk();
	weight_count_ = 0;
	err_checkf(dusk_->run(0.0, wfn, has_guess), "-xcw_excited: the lambda-0 RHF did not converge", std::cout);
	const double E0 = writer.v.E_total;
	dusk::TDOptions o;
	o.kind = dusk::TDKind::TDA;
	o.nroots = root + 1;
	dusk::TDResult td;
	try { td = dusk::tddft(dusk_->scf, dusk_->last, o); }
	catch (const std::exception& e) { err_checkf(false, std::string("-xcw_excited: ") + e.what(), std::cout); }
	err_checkf(root < static_cast<int>(td.states.size()), "-xcw_excited: the CIS has no root " + std::to_string(root), std::cout);
	const dusk::ExcitedState& r = td.states[root];
	//half densities, as the SCF hands them to the structure factors; a restricted singlet's alpha difference density is
	//half the total change
	const int nbf = static_cast<int>(wfn.nbf);
	const dMatrix2 d0 = half_density(wfn);
	dMatrix2 D0(nbf, nbf), Dx(nbf, nbf);
	for (int i = 0; i < nbf; i++)
		for (int j = 0; j < nbf; j++) {
			D0(i, j) = 0.5 * (d0(i, j) + d0(j, i));
			Dx(i, j) = D0(i, j) + 0.5 * (r.difference_density[0](i, j) + r.difference_density[0](j, i));
		}
	if ((opt->xcw_settings.weight != ws::sigma || opt->xcw_settings.robust_c > 0) && !sf.sig_I_.empty())
		sf.update_cryst_weights();
	const population_fit p = fit_population(*this, D0, Dx);
	const fit_quality q = cryst_crit();
	std::ostringstream s;
	s << "XCW excited state: CIS root " << root << " of the lambda-0 RHF (E " << std::fixed << std::setprecision(9) << E0 << " Eh), omega "
		<< std::setprecision(8) << r.energy << " Eh = " << std::setprecision(4) << r.energy * 27.211386245988 << " eV, f " << std::setprecision(6) << r.oscillator_strength << "\n"
		<< "XCW excited-state population p " << p.p << ", E(p) " << std::setprecision(9) << E0 + p.p * r.energy
		<< " Eh, Criterion " << std::setprecision(4) << q.criterion << " GooF(F2) " << q.GooF2 << " R1 " << std::setprecision(5) << q.R1 << " wR2 " << q.wR2;
	std::cout << s.str() << std::endl;
	writer.log << s.str() << std::endl << "XCW excited-state population: " << p.iterations << " evaluations" << std::endl;
	last_row_ = {};
	last_row_.R1 = q.R1;
	last_row_.R1_all = q.R1_all;
	last_row_.wR2 = q.wR2;
	last_row_.wR2_all = q.wR2_all;
	last_row_.GooF2 = q.GooF2;
	last_row_.scale = sf.scatter_data.scale;
	last_row_.extinction = sf.extinction_report();
	//the files of D(p) from its natural orbitals: C^T S D(p) S C in the RHF MO basis, the occupied block plus p dD
	const dMatrix2 C = from_dusk(wfn.C[0]), SC = la::mm(from_dusk(dusk_->scf.overlap()), C);
	vec n_eig;
	dMatrix2 U;
	err_checkf(la::sym_eig(la::congruence(SC, la::add(D0, la::add(Dx, D0, -1.0), p.p)), n_eig, U), "-xcw_excited: dsyev failed on D(p)", std::cout);
	const int nmo = static_cast<int>(wfn.nmo);
	dusk::Wavefunction w = wfn;
	std::array<vec, 2> occupations{ vec(nmo, 0.0), vec() };
	for (int k = 0; k < nmo; k++) {
		occupations[0][k] = 2.0 * n_eig[nmo - 1 - k];
		for (int i = 0; i < nbf; i++) {
			double x = 0.0;
			for (int m = 0; m < nmo; m++) x += C(i, m) * U(m, nmo - 1 - k);
			w.C[0](i, k) = x;
		}
	}
	write_step_results(w, 0.0, &occupations);
}
