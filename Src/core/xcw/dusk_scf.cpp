#include "pch.h"
#include "dusk_scf.h"
#include "eri_jk.h"
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
#include "itensor_gpu.h"
#endif

dusk::Matrix to_dusk(const Mat& A) {
	dusk::Matrix M(A.rows(), A.cols());
	Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(M.data(), A.rows(), A.cols()) = A;
	return M;
}

Mat half_density(const dusk::Wavefunction& w) {
	const Eigen::Index n = static_cast<Eigen::Index>(w.nbf);
	Mat D = Mat::Zero(n, n);
	for (int s = 0; s < (w.unrestricted ? 2 : 1); s++) {
		const Mat C = eigen_view(w.C[s]).leftCols(s == 0 ? w.nalpha : w.nbeta);
		D += (w.unrestricted ? 0.5 : 1.0) * C * C.transpose();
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
		Mat P;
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
	const dusk::Result r = scf.run();
	wfn = r.wfn;
	const double E = r.energy - r.components.at("perturbation");
	std::ostringstream s;
	s << "***SCF " << (r.converged ? "converged" : "did not converge") << " in " << r.iterations << " iterations (dusk)***";
	print_centered_message(s.str(), 100, writer_->log);
	writer_->log << "dusk: E " << std::fixed << std::setprecision(10) << E << " Eh, lambda criterion " << r.components.at("perturbation")
		<< ", criterion " << xcw->fit.criterion << ", " << xcw->evaluations - evaluations << " perturbation evaluations, "
		<< r.fock_builds << " Fock builds, " << r.response_builds << " response builds";
	if (!std::isnan(r.lowest_hessian_eigenvalue)) writer_->log << ", lowest Hessian eigenvalue " << std::scientific << r.lowest_hessian_eigenvalue;
	writer_->log << std::defaultfloat << std::endl;
	writer_->v.lambda = lambda;
	writer_->v.E_total = E;
	writer_->v.quant = r.energy;
	return r.converged;
}

void dusk_solver::fd_check(const dusk::Wavefunction& wfn, std::ostream& out) {
	const Eigen::Index n = static_cast<Eigen::Index>(wfn.nbf);
	const Mat Dt = 2.0 * half_density(wfn);
	const dusk::Matrix D = to_dusk(Dt);
	const double keep = xcw->lambda, h = 1e-4;
	xcw->incremental = false;
	xcw->lambda = keep == 0 ? 1.0 : keep;
	std::mt19937 gen(7);
	std::normal_distribution<double> nd;
	out << std::scientific << std::setprecision(3);
	for (int k = 0; k < 4; k++) {
		Mat X(n, n);
		for (Eigen::Index i = 0; i < n; i++)
			for (Eigen::Index j = 0; j <= i; j++) X(i, j) = X(j, i) = nd(gen);
		X /= X.cwiseAbs().maxCoeff();
		dusk::Matrix F0(n, n), F1(n, n), Fp(n, n), Fm(n, n);
		xcw->evaluate(D, F0);
		xcw->response(D, to_dusk(X), F1);
		const double Ep = xcw->evaluate(to_dusk(Dt + h * X), Fp), Em = xcw->evaluate(to_dusk(Dt - h * X), Fm);
		const double fd = (Ep - Em) / (2 * h), an = (eigen_view(F0).array() * X.array()).sum();
		const Mat dF = (eigen_view(Fp) - eigen_view(Fm)) / (2 * h);
		out << "dusk FD check " << k << ": dE_p/dD.X " << an << " central difference " << fd << " rel " << std::abs(an - fd) / std::abs(fd)
			<< "; response max|F1 - dF| / max|dF| " << (eigen_view(F1) - dF).cwiseAbs().maxCoeff() / dF.cwiseAbs().maxCoeff() << std::endl;
	}
	dusk::Matrix F(n, n);
	xcw->evaluate(D, F);
	xcw->lambda = keep;
	out << std::defaultfloat;
}
