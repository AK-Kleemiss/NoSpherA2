#include "pch.h"
#include "dusk_scf.h"
#include "dense_la.h"
#include "eri_jk.h"
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
#include "itensor_gpu.h"
#endif

dusk::Matrix to_dusk(const dMatrix2& A) {
	dusk::Matrix M(A.extent(0), A.extent(1));
	std::copy(A.data(), A.data() + A.size(), M.data());
	return M;
}

dMatrix2 from_dusk(const dusk::Matrix& A) {
	dMatrix2 M(A.rows, A.cols);
	std::copy(A.data(), A.data() + A.size(), M.data());
	return M;
}

dMatrix2 half_density(const dusk::Wavefunction& w) {
	const int n = static_cast<int>(w.nbf);
	dMatrix2 D(n, n);
	for (int s = 0; s < (w.unrestricted ? 2 : 1); s++) {
		//D += f C_occ C_occ^T, C_occ the leading columns of the row-major nbf x nmo C
		const dusk::Matrix& C = w.C[s];
		const int nocc = s == 0 ? w.nalpha : w.nbeta;
		if (n == 0 || nocc == 0) continue;
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, n, n, nocc, w.unrestricted ? 0.5 : 1.0,
			C.data(), static_cast<int>(C.cols), C.data(), static_cast<int>(C.cols), 1.0, D.data(), n);
	}
	return D;
}

dusk::Options scf_options(const options::SCF_settings& s, std::ostream& log) {
	dusk::Options o;
	o.verbosity = 0;
	o.convergence = { s.quant_diff, s.max_diis_error, s.gradient, s.RMSP_diff, s.MaxP_diff, true, true };
	o.max_iterations = s.max_scf_iterations;
	o.reference = s.rohf ? dusk::Reference::RestrictedOpen
		: s.hf_type == options::spin_kind::unrestricted ? dusk::Reference::Unrestricted : dusk::Reference::Restricted;
	//`nodiis`: one stored Fock matrix, Roothaan steps that dusk shortens to the minimum of the energy's quadratic model
	o.diis_size = s.use_diis ? s.diis_size : 1;
	o.soscf = s.use_soscf;
	o.second_order = s.use_trah ? dusk::SecondOrder::Auto : dusk::SecondOrder::Off;
	//`nososcf`: TRAH takes SOSCF's place at the same DIIS error
	if (!s.use_soscf && s.use_trah) o.second_order_start = o.soscf_start;
	o.rescues = 3;
	//each refinement step costs one XCW response (grid density, structure factors, adjoint)
	o.trah_refine_steps = 2;
	o.confirm_convergence = true;
	o.stability_check = s.stability_check;
	o.broken_symmetry = s.broken_symmetry;
	o.check_hessian = s.check_hessian;
	o.damping = s.method_apply_damping ? s.alpha_damp : 0.0;
	o.damping_off = s.diis_stop_damping;
	o.level_shift = s.method_apply_shift ? s.level_shift : 0.0;
	o.level_shift_off = s.diis_stop_shift;
	o.incremental_fock = s.incremental;
	o.full_rebuild_drop = 10;
	//-occ's early iterations: K in single precision and of the occupied orbitals alone (fitted K only), Vxc on the coarsest grid; dusk
	//converges with the full settings
	o.ri_mixed_precision = true;
	o.ri_occ_k_from = 1000;
	o.xc_coarse_level = 1;
	o.xc_grid_final = 1e-5;
	if (!s.guess_basis_name.empty()) {
		o.guess = dusk::Guess::SmallBasis;
		o.guess_basis = s.guess_basis_name;
	}
	if (s.rohf) log << "dusk: rohf is HIGHLY EXPERIMENTAL, not for use yet (dusk::Reference::RestrictedOpen)\n";
	return o;
}

double xcw_perturbation::evaluate(const dusk::Matrix& D, dusk::Matrix& F) {
	const int n = static_cast<int>(D.rows);
	dMatrix2 dm(n, n);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) dm(i, j) = 0.5 * D(i, j);
	coupling_->evaluate_cryst_crit(dm, incremental);
	fit = coupling_->cryst_crit();
	evaluations++;
	if (lambda != 0) {
		dMatrix2 P;
		coupling_->perturbation_matrix(P, false, lambda, incremental);
		F = to_dusk(P);
	}
	return fit.criterion;
}

bool xcw_perturbation::response(const dusk::Matrix& D, const dusk::Matrix& dD, dusk::Matrix& F1) {
	const int n = static_cast<int>(dD.rows);
	dMatrix2 dm(n, n);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) dm(i, j) = 0.5 * dD(i, j);
	F1 = to_dusk(coupling_->perturbation_matrix_response(dm, 1.0));
	return true;
}

//the input with the criterion as its first term (index 0), for the member initialiser of scf
static dusk::Input with_term(dusk::Input in, const std::shared_ptr<xcw_perturbation>& xcw) {
	in.perturbations.insert(in.perturbations.begin(), { xcw, 0.0 });
	return in;
}

dusk_solver::dusk_solver(dusk::Input in_, XCW_log_writer& writer, SCF_coupling& coupling)
	: xcw(std::make_shared<xcw_perturbation>(coupling)), in(std::move(in_)), scf(dusk::make_scf(with_term(in, xcw))), writer_(&writer) {
	//the row of an SCF.log iteration: the fit of the density this Fock build evaluated, E_total without lambda * criterion
	scf.set_iteration_callback([this](const dusk::IterationInfo& i) {
		const fit_quality& f = xcw->fit;
		const double penalty = xcw->lambda * i.perturbation_energies[0];
		writer_->v = { i.iteration, xcw->lambda, f.criterion, f.GooF2, f.R1, i.energy - penalty, penalty, i.energy, f.criterion_all, f.R1_all, 0.0, false, f.wR2, f.wR2_all };
		writer_->iteration_line();
		});
}

void dusk_solver::use_device_jk(const bite::Basis& ao, const bool allowed, const bool console) {
	release_device_jk();
	const dusk::Options& o = in.options;
	std::string method = o.method;
	for (char& c : method) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
	std::string why;
	std::ostringstream what;
	if (!allowed) why = "the device is switched off";
	else if (o.jk == dusk::JKMethod::RI || (o.jk == dusk::JKMethod::Auto && !in.aux_basis.empty())) why = "density fitting";
	else if (method != "hf") why = "method " + o.method + " (the device path is Hartree-Fock only)";
	else {
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
		const auto t0 = std::chrono::steady_clock::now();
		packed_eri E;
		E.screen(ao, o.integral_threshold);
		const double mb = E.bytes() / 1048576.0;
		if (mb > o.memory_mb) why = "the integrals (" + std::to_string(static_cast<long long>(mb)) + " MB) exceed memory_mb";
		else {
			E.fill(ao, o.integral_threshold);
			device_jk_ = eri_gpu_hold(E.v.data(), E.n, E.npairs(), E.pa.data(), E.pb.data(), E.first.data(), E.idx.data());
			if (!device_jk_) why = "no device, an APU without fast fp64, or the integrals too large for the device";
		}
		if (device_jk_) {
			scf.set_jk_builder(jk_callback([](const double* D, double* J, double* K) {
				if (!eri_gpu_JK(D, J, K)) throw std::runtime_error("XCW: the J/K build on the device failed");
				}, E.n));
			what << std::fixed << std::setprecision(1) << mb << " MB of two-electron integrals over " << E.npairs() << " of "
				<< (size_t)E.n * (E.n + 1) / 2 << " basis-function pairs, computed and uploaded in "
				<< std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s";
		}
#else
		why = "a build without GPU support";
#endif
	}
	const std::string line = device_jk_ ? "XCW J/K builder: device (" + what.str() + ")" : "XCW J/K builder: dusk (" + why + ")";
	writer_->log << line << std::endl;
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
	if (console && allowed) std::cerr << "GPU in use: XCW J/K on " << (device_jk_ ? "the device" : "the CPU - " + why) << std::endl;
#else
	(void)console;
#endif
}

void dusk_solver::release_device_jk() {
	if (!device_jk_) return;
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
	eri_gpu_release();
#endif
	scf.set_jk_builder({});
	device_jk_ = false;
}

dusk_solver::~dusk_solver() {
	release_device_jk();
}

bool dusk_solver::run(const double lambda, dusk::Wavefunction& wfn, const bool use_guess) {
	writer_->start_lambda(lambda);
	scf.set_strength(index_, lambda);
	if (use_guess) scf.set_guess(wfn);
	const int evaluations = xcw->evaluations;
	last = scf.run();
	const dusk::Result& r = last;
	wfn = r.wfn;
	const double E = r.energy - r.components.at("perturbation");
	std::ostringstream s;
	s << "***SCF " << (r.converged ? "converged" : "did not converge") << " in " << r.iterations << " iterations (dusk)***";
	print_centered_message(s.str(), 100, writer_->log);
	writer_->log << "dusk: E " << std::fixed << std::setprecision(10) << E << " Eh, lambda criterion " << r.components.at("perturbation")
		<< ", criterion " << xcw->fit.criterion << ", " << xcw->evaluations - evaluations << " perturbation evaluations, "
		<< r.fock_builds << " Fock builds, " << r.response_builds << " response builds";
	if (r.response_builds_df) writer_->log << " (" << r.response_builds_df << " density-fitted)";
	if (!std::isnan(r.lowest_hessian_eigenvalue)) writer_->log << ", lowest Hessian eigenvalue " << std::scientific << r.lowest_hessian_eigenvalue;
	writer_->log << std::defaultfloat << std::endl;
	if (r.noise_floor_limited)
		writer_->log << "dusk: converged at the noise floor of the criterion: commutator " << std::scientific << std::setprecision(2) << r.criteria.commutator
			<< ", orbital gradient " << r.criteria.gradient << ", density change RMS " << r.criteria.density_rms << " max " << r.criteria.density_max
			<< std::defaultfloat << std::endl;
	if (r.converged && wfn.unrestricted) {
		const double sz = 0.5 * std::abs(wfn.nalpha - wfn.nbeta);
		writer_->log << "<S^2>: expected " << std::fixed << std::setprecision(4) << sz * (sz + 1.0) << ", found " << r.s_squared << std::defaultfloat << std::endl;
	}
	writer_->v.lambda = lambda;
	writer_->v.E_total = E;
	writer_->v.quant = r.energy;
	return r.converged;
}

void dusk_solver::fd_check(const dusk::Wavefunction& wfn, std::ostream& out) {
	const int n = static_cast<int>(wfn.nbf);
	dMatrix2 Dt = half_density(wfn);
	la::scale(Dt, 2.0);
	const dusk::Matrix D = to_dusk(Dt);
	const double keep = xcw->lambda, h = 1e-4;
	xcw->incremental = false;
	xcw->lambda = keep == 0 ? 1.0 : keep;
	std::mt19937 gen(7);
	std::normal_distribution<double> nd;
	out << std::scientific << std::setprecision(3);
	for (int k = 0; k < 4; k++) {
		dMatrix2 X(n, n);
		for (int i = 0; i < n; i++)
			for (int j = 0; j <= i; j++) X(i, j) = X(j, i) = nd(gen);
		la::scale(X, 1.0 / la::max_abs(X));
		dusk::Matrix F0(n, n), F1(n, n), Fp(n, n), Fm(n, n);
		xcw->evaluate(D, F0);
		xcw->response(D, to_dusk(X), F1);
		const double Ep = xcw->evaluate(to_dusk(la::add(Dt, X, h)), Fp), Em = xcw->evaluate(to_dusk(la::add(Dt, X, -h)), Fm);
		double an = 0.0, dF_max = 0.0, err_max = 0.0;
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++) {
				const double dF = (Fp(i, j) - Fm(i, j)) / (2 * h);
				an += F0(i, j) * X(i, j);
				dF_max = std::max(dF_max, std::abs(dF));
				err_max = std::max(err_max, std::abs(F1(i, j) - dF));
			}
		const double fd = (Ep - Em) / (2 * h);
		out << "dusk FD check " << k << ": dE_p/dD.X " << an << " central difference " << fd << " rel " << std::abs(an - fd) / std::abs(fd)
			<< "; response max|F1 - dF| / max|dF| " << err_max / dF_max << std::endl;
	}
	dusk::Matrix F(n, n);
	xcw->evaluate(D, F);
	xcw->lambda = keep;
	out << std::defaultfloat;
}
