#include "pch.h"
#include "dusk_scf.h"
#include "dense_la.h"
#include "eri_jk.h"
#include <bite/grid.hpp>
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

cluster_symmetry::cluster_symmetry(cell c, const dusk::Input& in, const bite::Basis& ao) {
	const int na = static_cast<int>(in.positions.size());
	//fractional to Cartesian, upper triangular
	const vec A[3] = { c.get_coords_cartesian(1, 0, 0), c.get_coords_cartesian(0, 1, 0), c.get_coords_cartesian(0, 0, 1) };
	const auto frac = [&](const double x, const double y, const double z) {
		const double w = z / A[2][2], v = (y - A[2][1] * w) / A[1][1];
		return vec{ (x - A[1][0] * v - A[2][0] * w) / A[0][0], v, w };
		};
	vec2 f(na);
	for (int a = 0; a < na; a++) f[a] = frac(in.positions[a][0], in.positions[a][1], in.positions[a][2]);
	std::vector<ivec> shells(na);
	int lmax = 0;
	for (int s = 0; s < static_cast<int>(ao.nshell()); s++) {
		shells[ao.shell(s).atom].push_back(s);
		lmax = std::max(lmax, ao.shell(s).l);
	}
	for (const cell::cluster_operation& o : c.cluster_operations(in.atomic_numbers, f)) {
		const int op = o.op;
		const ivec& image = o.image;
		const vec origin = c.apply_symmetry({ 0.0, 0.0, 0.0 }, op);
		//the Cartesian rotation, column by column
		double R[3][3];
		for (int x = 0; x < 3; x++) {
			const vec g = c.apply_symmetry(frac(x == 0, x == 1, x == 2), op), r = c.get_coords_cartesian(g[0] - origin[0], g[1] - origin[1], g[2] - origin[2]);
			for (int y = 0; y < 3; y++) R[y][x] = r[y];
		}
		//D(m', m) with chi_m(R^T r) = sum_m' D(m', m) chi_m'(r), from the functions themselves at more points than functions
		vec2 D(lmax + 1);
		for (int l = 0; l <= lmax; l++) {
			bite::Shell sh;
			sh.l = l, sh.exponents = { 0.5 }, sh.coefficients = { 1.0 };
			const bite::Basis one({ sh }, ao.angular());
			const int m = static_cast<int>(one.nbf()), np = 4 * m + 8;
			vec p(3 * np), q(3 * np), X(np * m), Y(np * m), XX(m * m, 0.0), XY(m * m, 0.0);
			for (int k = 0; k < np; k++) {
				const double z = 1 - (2.0 * k + 1) / np, s = std::sqrt(1 - z * z);
				p[3 * k] = s * std::cos(2.399963229728653 * k), p[3 * k + 1] = s * std::sin(2.399963229728653 * k), p[3 * k + 2] = z;
				for (int x = 0; x < 3; x++) q[3 * k + x] = R[0][x] * p[3 * k] + R[1][x] * p[3 * k + 1] + R[2][x] * p[3 * k + 2];
			}
			bite::ao_values(one, np, p.data(), 0, X.data());
			bite::ao_values(one, np, q.data(), 0, Y.data());
			for (int k = 0; k < np; k++)
				for (int i = 0; i < m; i++)
					for (int j = 0; j < m; j++) XX[i * m + j] += X[k * m + i] * X[k * m + j], XY[i * m + j] += X[k * m + i] * Y[k * m + j];
			err_checkf(solve_linear_systems(XX, m, XY, m) == 0, "cluster_symmetry: no rotation of the functions of l = " + std::to_string(l), std::cout);
			D[l] = XY;
		}
		std::vector<std::vector<std::pair<int, double>>> t(ao.nbf());
		for (int a = 0; a < na; a++)
			for (int k = 0; k < static_cast<int>(shells[a].size()); k++) {
				const bite::ShellView from = ao.shell(shells[a][k]), to = ao.shell(shells[image[a]][k]);
				const int m = from.nfunc_per_contr;
				for (int i = 0; i < from.nfunc; i++)
					for (int j = 0; j < m; j++) {
						const double d = D[from.l][(i % m) * m + j];
						if (std::abs(d) > 1e-13) t[to.offset + i].push_back({ static_cast<int>(from.offset) + i - i % m + j, d });
					}
			}
		T.push_back(std::move(t));
		operations += "  " + c.symop_string(op);
	}
}

void cluster_symmetry::add_image(const int g, const double* A, double* B) const {
	const int n = static_cast<int>(T[g].size());
#pragma omp parallel for schedule(dynamic, 8)
	for (int i = 0; i < n; i++) {
		vec row(n, 0.0);
		for (const auto& [k, d] : T[g][i]) cblas_daxpy(n, d, A + static_cast<size_t>(k) * n, 1, row.data(), 1);
		for (int j = 0; j < n; j++)
			for (const auto& [k, d] : T[g][j]) B[static_cast<size_t>(i) * n + j] += d * row[k];
	}
}

//The largest difference of two matrices, B scaled
static double largest_difference(const double* A, const double* B, const size_t n, const double scale = 1.0) {
	double d = 0.0;
	for (size_t i = 0; i < n; i++) d = std::max(d, std::abs(A[i] - scale * B[i]));
	return d;
}

double cluster_symmetry::average(dMatrix2& A) const {
	dMatrix2 B(A.extent(0), A.extent(1));
	std::fill(B.data(), B.data() + B.size(), 0.0);
	for (int g = 0; g < order(); g++) add_image(g, A.data(), B.data());
	for (size_t i = 0; i < B.size(); i++) B.data()[i] /= order();
	const double change = largest_difference(A.data(), B.data(), A.size());
	A = std::move(B);
	return change;
}

void cluster_symmetry::choose_swap(const std::vector<dusk::Matrix>& F) {
	const size_t n = F[0].a.size();
	if (largest_difference(F[0].data(), F[1].data(), n) < 1e-8) return;
	swap.assign(order(), 0);
	for (int g = 0; g < order(); g++) {
		vec image(n, 0.0);
		add_image(g, F[0].data(), image.data());
		swap[g] = largest_difference(image.data(), F[1].data(), n) < 0.75 * largest_difference(image.data(), F[0].data(), n);
	}
	//swaps that do not follow the group make no projection: all spins kept then
	std::vector<dusk::Matrix> once = F;
	project(once);
	std::vector<dusk::Matrix> twice = once;
	if (project(twice) > 1e-10) swap.assign(order(), 0);
}

double cluster_symmetry::project(std::vector<dusk::Matrix>& F) {
	if (may_swap && swap.empty() && F.size() == 2) choose_swap(F);
	const std::vector<dusk::Matrix> A = F;
	double change = 0.0;
	for (int s = 0; s < static_cast<int>(F.size()); s++) {
		std::fill(F[s].a.begin(), F[s].a.end(), 0.0);
		for (int g = 0; g < order(); g++) add_image(g, A[!swap.empty() && F.size() == 2 && swap[g] ? 1 - s : s].data(), F[s].data());
		for (double& x : F[s].a) x /= order();
		change = std::max(change, largest_difference(A[s].data(), F[s].data(), F[s].a.size()));
	}
	return change;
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

void dusk_solver::hold_symmetry(cluster_symmetry* cluster) {
	cluster_ = cluster;
	if (!cluster) return scf.set_fock_projector({});
	cluster->may_swap = in.options.reference == dusk::Reference::Unrestricted && in.multiplicity == 1;
	scf.set_fock_projector([cluster](std::vector<dusk::Matrix>& F) { cluster->project(F); });
}

bool dusk_solver::run(const double lambda, dusk::Wavefunction& wfn, const bool use_guess) {
	writer_->start_lambda(lambda);
	scf.set_strength(index_, lambda);
	if (use_guess) scf.set_guess(wfn);
	const int evaluations = xcw->evaluations;
	last = scf.run();
	if (cluster_ && last.converged) {
		std::vector<dusk::Matrix> D;
		for (int s = 0; s < (last.wfn.unrestricted ? 2 : 1); s++) {
			const dusk::Matrix& C = last.wfn.C[s];
			const int n = static_cast<int>(C.rows), m = static_cast<int>(C.cols), nocc = s ? last.wfn.nbeta : last.wfn.nalpha;
			D.emplace_back(n, n);
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, n, n, nocc, 1.0, C.data(), m, C.data(), m, 0.0, D[s].data(), n);
		}
		const double off = cluster_->project(D);
		writer_->log << "Cluster symmetry: spin densities within " << std::scientific << std::setprecision(1) << off << std::defaultfloat << " of it";
		if (std::count(cluster_->swap.begin(), cluster_->swap.end(), 1)) writer_->log << ", alpha and beta swapped by " << std::count(cluster_->swap.begin(), cluster_->swap.end(), 1) << " of its operations";
		writer_->log << std::endl;
		if (off > 1e-3) {
			writer_->log << "Cluster symmetry: a degenerate level is partly filled, the orbitals are left free from here on" << std::endl;
			hold_symmetry(nullptr);
			scf.set_guess(last.wfn);
			last = scf.run();
		}
	}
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
