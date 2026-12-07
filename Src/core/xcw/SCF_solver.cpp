#include "pch.h"
#include "SCF_solver.h"
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
#include "itensor_gpu.h"
#endif
#include "basis_set.h"
#include "citations.h"
#include "constants.h"
#include <limits>
#include <random>

SCF_solver::SCF_solver(const occ::core::Molecule& mol, const occ::qm::AOBasis& basis, const options::SCF_settings& settings_in, SCF_log_writer& writer) : settings(settings_in), mol_(mol), nmo_(static_cast<int>(basis.nbf())), writer_(&writer) {}

//C = op(A) op(B) for column-major occ matrices through MKL, Src/core's Eigen being serial
static occ::Mat gemm(const occ::Mat& A, const occ::Mat& B, const bool ta = false, const bool tb = false)
{
	const int m = static_cast<int>(ta ? A.cols() : A.rows()), k = static_cast<int>(ta ? A.rows() : A.cols()), n = static_cast<int>(tb ? B.rows() : B.cols());
	occ::Mat C(m, n);
	cblas_dgemm(CblasColMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans, m, n, k, 1.0, A.data(), static_cast<int>(A.rows()), B.data(), static_cast<int>(B.rows()), 0.0, C.data(), m);
	return C;
}

occ::core::Molecule SCF_solver::setup_SCF_mol(const std::vector<asym_atom>& atoms, const int charge, const int multiplicity) {
	double bohr2angstrom = constants::bohr2ang(1);
	std::ostringstream init_stream;

	const int ncen = atoms.size();

	init_stream << ncen << "\n\n";

	for (int i = 0; i < ncen; ++i) {
		init_stream
			<< constants::atnr2letter(atoms[i].type) << " "
			<< atoms[i].pos[0] * bohr2angstrom << " "
			<< atoms[i].pos[1] * bohr2angstrom << " "
			<< atoms[i].pos[2] * bohr2angstrom;

		if (i != ncen - 1)
			init_stream << "\n";
	}

	occ::core::Molecule mol = occ::io::molecule_from_xyz_string(init_stream.str());
	mol.set_charge(charge);
	mol.set_multiplicity(multiplicity);
	return mol;
}

//avail is the memory left for the stored integrals (under -mem when given); they get it less a reserve
void SCF_solver::setup_eri(const occ::qm::HartreeFock& hf, const size_t avail) {
	eri_.clear();
	const _time_point eri_t0 = get_time();
	//The reserve is for what the SCF allocates beside them, the matrices that grow with nbf^2: a fifth
	//on a small machine, else 1 GB or a twentieth. At least 1: a budget of 0 means "no budget" to stored_eri
	const size_t reserve = std::min(avail / 5, std::max<size_t>(size_t(1) << 30, avail / 20));
	const size_t budget = avail ? std::max<size_t>(avail - reserve, 1) : 0;
	const bool read = !settings.eri_read_path.empty() && eri_.load(settings.eri_read_path, hf, budget, writer_->log);
	if (!read && eri_.build(hf, budget, writer_->log))
		throughput::record_time((label_ + " two-electron integrals").c_str(), false, get_msec(eri_t0, get_time()));
	if (eri_ && !settings.eri_save_path.empty() && !eri_.save(settings.eri_save_path, hf))
		writer_->log << label_ << ": could not write the two-electron integrals to " << settings.eri_save_path.string() << std::endl;
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
	//GPU: copies the stored integrals to the device, where eri_fock then contracts them
	if (eri_ && settings.gpu_eri) {
		const auto up_t0 = get_time();
		eri_on_device_ = eri_gpu_hold(eri_.data(), eri_.nbf(), eri_.npairs(), eri_.pair_a().data(), eri_.pair_b().data(),
			eri_.first_pair().data(), eri_.pair_index().data());
		if (eri_on_device_) throughput::record_time((label_ + " two-electron integrals upload").c_str(), true, get_msec(up_t0, get_time()));
		if (!settings.no_date)
			std::cerr << "GPU in use: " << label_ << " Fock build from the stored integrals on "
			<< (eri_on_device_ ? "the device" : "the CPU - device unavailable, an APU without fast fp64, or the integrals too large") << std::endl;
	}
#endif
}

void SCF_solver::release_device() {
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
	eri_gpu_release();
#endif
	eri_on_device_ = false;
}

bool SCF_solver::run(occ::qm::HartreeFock& hf, occ::qm::Wavefunction& wfn, const bool use_guess) {
	//the stabilisers as configured, whatever the rescues of the last run made of them
	if (base_.level_shift < 0)
		base_ = { settings.diis_stop_shift, settings.diis_stop_damping, settings.level_shift };
	settings.diis_stop_shift = base_.stop_shift;
	settings.diis_stop_damping = base_.stop_damping;
	settings.level_shift = base_.level_shift;
	occ::qm::SCF scf(hf, settings.hf_type);
	double alpha_damp = settings.alpha_damp;
	bool has_local_guess = use_guess;
	scf.set_charge_multiplicity(settings.charge, settings.multiplicity);
	scf.maxiter = settings.max_scf_iterations;
	scf.update_occupied_orbital_count();
	const bool converged = do_SCF(alpha_damp, scf, wfn, has_local_guess);
	wfn = scf.wavefunction();
	return converged;
}

void SCF_solver::begin_log() {
	writer_->start_run(label_);
}

void SCF_solver::log_iteration(const scf_t& scf) {
	writer_->iteration_line(scf.iter, scf.ctx.energy.at("total"));
}

//The same walk as OCC's SOAD guess with a converged Hartree-Fock density in place of the
//tabulated atoms: F = H + fock_2e(D_small) through the mixed-basis build, the orbitals from its
//diagonalisation. The spin blocks are summed, the first iteration polarises them again.
void SCF_solver::small_basis_guess(scf_t& scf) {
	const occ::qm::AOBasis small_bs = setup_basis(mol_, settings.guess_basis_name);
	occ::qm::HartreeFock hf_small(small_bs);
	occ::qm::SCF scf_small(hf_small, settings.hf_type);
	scf_small.set_charge_multiplicity(settings.charge, settings.multiplicity);
	scf_small.maxiter = settings.max_scf_iterations;
	const double e_small = scf_small.compute_scf_energy();
	writer_->log << label_ << ": initial guess from a " << settings.guess_basis_name << " Hartree-Fock (" << small_bs.nbf()
		<< " functions), E = " << std::fixed << std::setprecision(8) << e_small << " Eh" << std::endl;

	occ::qm::MolecularOrbitals guess;
	guess.kind = scf.ctx.mo.kind;
	guess.n_ao = static_cast<int>(small_bs.nbf());
	guess.n_alpha = scf.n_alpha();
	guess.n_beta = scf.n_beta();
	guess.D = settings.hf_type == occ::qm::SpinorbitalKind::Unrestricted
		? occ::Mat(occ::qm::block::a(scf_small.ctx.mo.D) + occ::qm::block::b(scf_small.ctx.mo.D))
		: scf_small.ctx.mo.D;

	scf.update_occupied_orbital_count();
	scf.set_core_matrices();
	scf.ctx.F = scf.ctx.H;
	scf.set_conditioning_orthogonalizer();
	const bool same_basis = guess.kind == occ::qm::SpinorbitalKind::Restricted && small_bs.nbf() == scf.m_procedure.aobasis().nbf() && small_bs == scf.m_procedure.aobasis();
	scf.ctx.F += same_basis ? scf.m_procedure.compute_fock_from_density(guess) : scf.m_procedure.compute_fock_mixed_basis(guess, small_bs, false);
	scf.ctx.orthogonalizer.orthogonalize_molecular_orbitals(scf.ctx.mo, scf.ctx.F);
	scf.m_have_initial_guess = true;
}

occ::qm::AOBasis SCF_solver::setup_basis(const occ::core::Molecule& mol, const std::string& basis_set_name) {
	std::shared_ptr<BasisSet> basis_set = BasisSetLibrary::get_basis_set(basis_set_name);
	return basis_set->to_AOBasis(mol.atoms());
}

double SCF_solver::dynamic_damping(const scf_t& scf, const double& current_alpha_damp, const double& quant_diff, double& quant_diff_mem) {
	double new_alpha_damp = current_alpha_damp;
	if (quant_diff < quant_diff_mem / 10) {
		new_alpha_damp *= 0.75;
		quant_diff_mem = quant_diff;
		if (quant_diff < 10 * scf.convergence_settings.energy_threshold) {
			print_centered_message("***Turned off damping***", 100, writer_->log);
			new_alpha_damp = 0;
			settings.apply_damping = false;
		}
		else {
			std::stringstream print_;
			print_ << "***Decreased damping to " << std::fixed << std::setprecision(3) << new_alpha_damp << "***";
			print_centered_message(print_.str(), 100, writer_->log);
		}
	}
	return new_alpha_damp;
	// closing function
}

void SCF_solver::apply_level_shift(const occ::Mat& C_old, const scf_t& scf, occ::Mat& F_diis) {
	const int nocc = scf.ctx.mo.Cocc.cols();
	if (scf.ctx.mo.kind == occ::qm::SpinorbitalKind::Restricted) {
		const occ::Mat SC_virt = scf.ctx.S * C_old.rightCols(nmo_ - nocc);
		F_diis.noalias() += settings.level_shift * SC_virt * SC_virt.transpose();
	}
	else {
		const int nao = C_old.rows() / 2;
		const auto S_ao = scf.ctx.S.topRows(nao);
		//Cocc has max(n_alpha, n_beta) columns, the spin counts differ for open shells
		const occ::Mat SC_virt_a = S_ao * C_old.topRows(nao).rightCols(nmo_ - scf.ctx.mo.n_alpha);
		const occ::Mat SC_virt_b = S_ao * C_old.bottomRows(nao).rightCols(nmo_ - scf.ctx.mo.n_beta);
		F_diis.topRows(nao).noalias() += settings.level_shift * SC_virt_a * SC_virt_a.transpose();
		F_diis.bottomRows(nao).noalias() += settings.level_shift * SC_virt_b * SC_virt_b.transpose();
	}
}

bool SCF_solver::do_SCF(double& alpha_damp, scf_t& scf, occ::qm::Wavefunction& last_wfn, bool& has_guess) {
#if !defined(__APPLE__) && !defined(NSA2_OPENBLAS)
	//The SCF's own MKL calls (DIIS, the diagonalisation) run serial: they are small against the Fock
	//build, and threaded they wait for a time slice at every barrier once another job loads the host
	mkl_set_num_threads_local(1);
#endif
	const _time_point scf_start = get_time();
	settings.clear();
	diis_F_.clear();
	diis_E_.clear();
	adiis_ = occ::qm::ADIIS(2, static_cast<size_t>(settings.diis_size));
	soscf_active_ = soscf_left_ = false;
	soscf_entries_ = 0;
	stability_follows_ = 0;
	soscf_s_.clear();
	soscf_y_.clear();
	soscf_kappa_.resize(0);
	const char* ss = tuning("NOSPHERA2_SOSCF_START");
	soscf_start_ = ss ? std::atof(ss) : 3.3e-3;
	best_quant_ = std::numeric_limits<double>::infinity();
	rescues_ = 0;
	builds_ = {};
	trah_reset();
	warm_start_ = has_guess;
	begin_log();

	// Compute first guess and update the energy according to this guess
	const _time_point guess_t0 = get_time();
	if (has_guess) {
		scf.set_initial_guess_from_wfn(last_wfn);
	}
	else {
		if (settings.guess_basis_name.empty())
			scf.compute_initial_guess();
		else
			small_basis_guess(scf);
		has_guess = true;
		occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
		if (settings.broken_symmetry > 0 && !settings.rohf && mo.kind == occ::qm::SpinorbitalKind::Unrestricted && mo.n_alpha == mo.n_beta && mo.n_alpha > 0) {
			//ORCA's GuessMix: the alpha HOMO and LUMO rotated by the angle, the beta orbitals left as they are
			const double t = settings.broken_symmetry * constants::PI / 180.0;
			const Eigen::Index n = mo.C.rows() / 2, h = static_cast<Eigen::Index>(mo.n_alpha) - 1;
			const occ::Vec homo = mo.C.block(0, h, n, 1), lumo = mo.C.block(0, h + 1, n, 1);
			mo.C.block(0, h, n, 1) = std::cos(t) * homo + std::sin(t) * lumo;
			mo.C.block(0, h + 1, n, 1) = -std::sin(t) * homo + std::cos(t) * lumo;
			mo.update_occupied_orbitals();
			mo.update_density_matrix();
			writer_->log << "Broken-symmetry guess: alpha HOMO and LUMO rotated by " << std::fixed << std::setprecision(1) << settings.broken_symmetry << " degrees" << std::endl;
		}
	}
	scf.ctx.K = scf.m_procedure.compute_schwarz_ints();
	scf.update_scf_energy(false);
	fock_2e_last_.resize(0, 0);
	reuse_best_fock_2e_ = false;
	last_full_build_ = 0;
	next_full_build_error_ = 0.0;

	throughput::record_time((label_ + " initial guess").c_str(), false, get_msec(guess_t0, get_time()));
	bool converged;
	double last_quant = 0;
	double quant_diff_mem = 0;
	occ::Mat dm_last = scf.ctx.mo.D;
	const std::string iteration_timer = label_ + " SCF iteration";
	for (;;) {
		do {
			const _time_point scf_t0 = get_time();
			converged = SCF_iteration(scf, alpha_damp, quant_diff_mem, last_quant, dm_last);
			throughput::record_time(iteration_timer.c_str(), false, get_msec(scf_t0, get_time()));
		} while (!converged && !trah_stalled_ && scf.iter < scf.maxiter);
		if (!converged) break;
		const bool confirmed = confirm_SCF(scf, dm_last, last_quant);
		if (confirmed) {
			const occ::Mat D_conv = scf.ctx.mo.D;
			if (!settings.stability_check || !stability_analysis(scf, last_quant)) break;
			dm_last = D_conv;
		}
		converged = false;
		if (scf.iter >= scf.maxiter) break;
		//on from the canonical orbitals as a warm start, which takes the next iteration to TRAH (SOSCF under `notrah`)
		if (!confirmed) print_centered_message("***Confirmation iteration not converged: on from its canonical orbitals***", 100, writer_->log);
		trah_reset();
		soscf_active_ = false;
		warm_start_ = true;
	}

	writer_->log << "____________________________________________________________________________________________________\n";
	if (converged) {
		std::stringstream print_;
		print_ << "***SCF converged in " << scf.iter << " iterations***";
		print_centered_message(print_.str(), 100, writer_->log);
		const long long ms = get_msec(scf_start, get_time());
		std::ostringstream took;
		took << "Time taken for this SCF: " << ms / 3600000 << " hours " << ms / 60000 % 60 << " minutes " << std::fixed << std::setprecision(3) << ms % 60000 / 1000.0 << " seconds\n";
		writer_->log << took.str();
	}
	else
		print_centered_message("***SCF did not converge***", 100, writer_->log);
	writer_->log << "Fock builds: " << builds_.iter + builds_.hessian + builds_.rebuild << " (" << builds_.iter << " iterations, "
		<< builds_.hessian << " Hessian products, " << builds_.rebuild << " rebuilds)" << std::endl;
	if (converged && scf.ctx.mo.kind == occ::qm::SpinorbitalKind::Unrestricted) {
		//<S^2> = S_z^2 + (N_alpha + N_beta) / 2 - sum_ij |<phi_i^alpha|phi_j^beta>|^2 over the occupied orbitals; occ puts the majority spin in beta
		const occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
		const Eigen::Index n = mo.C.rows() / 2, na = static_cast<Eigen::Index>(mo.n_alpha), nb = static_cast<Eigen::Index>(mo.n_beta);
		const occ::Mat O = mo.C.topRows(n).leftCols(na).transpose() * scf.ctx.S.topRows(n) * mo.C.bottomRows(n).leftCols(nb);
		const double sz = 0.5 * std::abs(static_cast<double>(na - nb)), exact = sz * (sz + 1.0);
		std::ostringstream row;
		row << "<S^2>: expected " << std::fixed << std::setprecision(4) << exact << ", found "
			<< std::max(exact, sz * sz + 0.5 * static_cast<double>(na + nb) - O.squaredNorm()) << "\n";
		writer_->log << row.str();
	}
	if (converged)
		end_log(scf);
	else {
		const struct { bool ok; const char* what; double target, current; } rows[] = {
			{ settings.conv_quant_diff, "perturbed energy", settings.quant_diff, settings.current_quant_diff },
			{ settings.conv_max_diis_error, "DIIS error", settings.max_diis_error, settings.current_max_diis_error },
			{ settings.conv_gradient, "orbital gradient", settings.gradient, settings.current_gradient },
			{ settings.conv_MaxP_diff, "maximum difference in density matrix", settings.MaxP_diff, settings.current_MaxP_diff },
			{ settings.conv_RMSP_diff, "RMSD of density matrix", settings.RMSP_diff, settings.current_RMSP_diff } };
		for (const auto& r : rows) {
			//scientific on a stream of its own, so the log keeps its format
			std::ostringstream row;
			row << (r.ok ? "CONVERGED" : "NOT CONVERGED") << " for " << r.what << ": " << std::scientific << r.target << " (current: " << r.current << ") \n";
			writer_->log << row.str();
		}
	}
	return converged;
}

double SCF_solver::compute_orbital_gradient(const scf_t& scf) {
	occ::Vec h;
	if (settings.rohf) return 0.5 * orbital_rotation_gradient(scf, h).norm();
	if (settings.hf_type == occ::qm::SpinorbitalKind::Restricted) {
		const occ::Mat& C = scf.molecular_orbitals().C;
		const occ::Mat& Cocc = scf.molecular_orbitals().Cocc;
		const occ::Mat Cvir = C.rightCols(C.cols() - Cocc.cols());
		return 2.0 * gemm(Cvir, gemm(scf.ctx.F, Cocc), true).norm();
	}
	else if (settings.hf_type == occ::qm::SpinorbitalKind::Unrestricted) {
		occ::Mat C_alpha = scf.molecular_orbitals().C.topRows(nmo_);
		occ::Mat C_beta = scf.molecular_orbitals().C.bottomRows(nmo_);
		occ::Mat Cocc_alpha = C_alpha.leftCols(scf.ctx.mo.n_alpha);
		occ::Mat Cocc_beta = C_beta.leftCols(scf.ctx.mo.n_beta);
		occ::Mat Cvir_alpha = C_alpha.rightCols(C_alpha.cols() - Cocc_alpha.cols());
		occ::Mat Cvir_beta = C_beta.rightCols(C_beta.cols() - Cocc_beta.cols());
		occ::Mat grad_alpha = Cvir_alpha.transpose() * scf.ctx.F.topRows(nmo_) * Cocc_alpha;
		occ::Mat grad_beta = Cvir_beta.transpose() * scf.ctx.F.bottomRows(nmo_) * Cocc_beta;
		return (std::hypot(grad_alpha.norm(), grad_beta.norm()));
	}
	err_not_impl_f("Orbital gradient for a general spinorbital kind", std::cout);
	return 0.0;
}

//F C = e S C through the orthogonaliser's X, one spin block at a time: X^T F X diagonalised
//by MKL, C = X C'. occ's MolecularOrbitals::update does the same with Eigen, which occ
//compiles serial; the occupation, smearing and density steps stay occ's. ROHF: the mean of the blocks, in both
void SCF_solver::solve_orbitals(scf_t& scf, const occ::Mat& F_in) const {
	occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
	const occ::Mat& X = scf.ctx.orthogonalizer.transformation_matrix();
	const occ::Mat F = settings.rohf ? occ::Mat((0.5 * (F_in.topRows(X.rows()) + F_in.bottomRows(X.rows()))).replicate(2, 1)) : F_in;
	const int n = static_cast<int>(X.rows()), m = static_cast<int>(X.cols()), nb = mo.kind == occ::qm::SpinorbitalKind::Unrestricted ? 2 : 1, ldf = static_cast<int>(F.rows());
	occ::Mat FX(n, m), Fp(m, m);
	mo.C.resize(static_cast<Eigen::Index>(nb) * n, m);
	mo.energies.resize(static_cast<Eigen::Index>(nb) * m);
	for (int b = 0; b < nb; b++) {
		cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, m, n, 1.0, F.data() + b * n, ldf, X.data(), n, 0.0, FX.data(), n);
		cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, m, m, n, 1.0, X.data(), n, FX.data(), n, 0.0, Fp.data(), m);
#if defined(__APPLE__)
		int mm = m, lwork = -1, liwork = -1, iwq = 0, info = 0;
		double wq = 0.0;
		dsyevd_((char*)"V", (char*)"L", &mm, Fp.data(), &mm, mo.energies.data() + b * m, &wq, &lwork, &iwq, &liwork, &info);
		lwork = static_cast<int>(wq), liwork = iwq;
		vec work(lwork);
		ivec iwork(liwork);
		dsyevd_((char*)"V", (char*)"L", &mm, Fp.data(), &mm, mo.energies.data() + b * m, work.data(), &lwork, iwork.data(), &liwork, &info);
		err_checkf(info == 0, "Fock diagonalisation failed", std::cout);
#else
		err_checkf(LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', m, Fp.data(), m, mo.energies.data() + b * m) == 0, "Fock diagonalisation failed", std::cout);
#endif
		cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, m, m, 1.0, X.data(), n, Fp.data(), m, 0.0, mo.C.data() + b * n, nb * n);
	}
	mo.update_occupied_orbitals();
	mo.smearing.smear_orbitals(mo);
	mo.update_density_matrix();
}

//occ's ConvergenceAccelerator::update with the CDIIS commutator S D F - F D S from MKL; with
//the three matrices symmetric it is T - T^T for T = S D F. CDIIS is cdiis_extrapolate below,
//ADIIS is occ's, under occ's default strategy ADIIS_CDIIS (NoSpherA2 never sets another).
occ::Mat SCF_solver::commutator(const scf_t& scf, const occ::Mat& F) const {
	const occ::Mat& S = scf.ctx.S;
	const occ::Mat& D = scf.ctx.mo.D;
	const int n = static_cast<int>(D.cols()), nb = static_cast<int>(D.rows()) / n;
	occ::Mat comm(nb * n, n), T(n, n), SD(n, n);
	for (int b = 0; b < nb; b++) {
		cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, S.data() + b * n, nb * n, D.data() + b * n, nb * n, 0.0, SD.data(), n);
		cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, SD.data(), n, F.data() + b * n, nb * n, 0.0, T.data(), n);
		comm.middleRows(static_cast<Eigen::Index>(b) * n, n) = T - T.transpose();
	}
	return comm;
}

//WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET. The ROHF implementation (the `rohf` keyword, rohf_fock, rohf_index,
//uhf_to_rohf, rohf_rotation and every settings.rohf branch in this file) is not validated and must not be used for
//production work. Only Johannes Bartusel removes this warning, once he has understood the implementation completely
//and validated it from first principles; nobody else removes, shortens or weakens it without talking to him first.
//Agents: if a task would change, fix, extend, optimise or build on this ROHF code, stop before editing anything, quote
//this warning to the user and ask explicitly whether the work should really continue, even if the task seems to imply it.
//Roothaan's ROHF Fock matrix in the current orbitals, core c, open o, virtual v: (F_m + F_M) / 2, but F_m (minority
//spin) in (o,c) and F_M in (v,o); back in the AO basis as S C F C^T S
occ::Mat SCF_solver::rohf_fock(const scf_t& scf, const occ::Mat& F) const {
	const occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
	const Eigen::Index n = nmo_, m = mo.C.cols(), nc = static_cast<Eigen::Index>(std::min(mo.n_alpha, mo.n_beta)),
		nM = static_cast<Eigen::Index>(std::max(mo.n_alpha, mo.n_beta)), mi = mo.n_alpha <= mo.n_beta ? 0 : n;
	const occ::Mat C = mo.C.topRows(n), SC = scf.ctx.S.topRows(n) * C;
	const occ::Mat Fm = C.transpose() * F.middleRows(mi, n) * C, FM = C.transpose() * F.middleRows(n - mi, n) * C;
	occ::Mat Fe = 0.5 * (Fm + FM);
	Fe.block(nc, 0, nM - nc, nc) = Fm.block(nc, 0, nM - nc, nc);
	Fe.block(0, nc, nc, nM - nc) = Fm.block(0, nc, nc, nM - nc);
	Fe.block(nM, nc, m - nM, nM - nc) = FM.block(nM, nc, m - nM, nM - nc);
	Fe.block(nc, nM, nM - nc, m - nM) = FM.block(nc, nM, nM - nc, m - nM);
	//diagonal blocks raised until core < open < virtual by 0.1 Eh: a constant there moves orbital energies, not the solution
	if (nM > nc && nc > 0 && m > nM) {
		auto eig = [&](const Eigen::Index f, const Eigen::Index l) { return occ::Vec(Eigen::SelfAdjointEigenSolver<occ::Mat>(Fe.block(f, f, l, l), Eigen::EigenvaluesOnly).eigenvalues()); };
		const occ::Vec ec = eig(0, nc), eo = eig(nc, nM - nc), ev = eig(nM, m - nM);
		const double so = std::max(0.0, ec.maxCoeff() - eo.minCoeff() + 0.1), sv = std::max(0.0, eo.maxCoeff() + so - ev.minCoeff() + 0.1);
		Fe.diagonal().segment(nc, nM - nc).array() += so;
		Fe.diagonal().tail(m - nM).array() += sv;
	}
	return (SC * Fe * SC.transpose()).replicate(2, 1);
}

//ROHF: CDIIS alone, ADIIS's energy model takes F as dE/dD
occ::Mat SCF_solver::diis_update(scf_t& scf) {
	const occ::Mat& D = scf.ctx.mo.D;
	const occ::Mat F = settings.rohf ? rohf_fock(scf, scf.ctx.F) : scf.ctx.F;
	const occ::Mat comm = commutator(scf, F);
	scf.diis_error = comm.array().abs().maxCoeff();
	occ::Mat F_cdiis = cdiis_extrapolate(F, comm);
	if (settings.rohf || scf.diis_error <= scf.convergence_settings.diis_switch_threshold) return F_cdiis;
	return adiis_.update(scf.ctx.mo.kind, D, F);
}

//Pulay's CDIIS on the Fock matrix, extrapolating from the second vector on: with a model term
//the Roothaan map is stiff and the plain steps occ's DIIS takes first already leave the linear
//regime. B c = 1 over B_ij = <E_i|E_j>, scaled by its largest diagonal element, is solved by
//the pseudo-inverse over the eigenvalues above eigenvalue_cutoff: near convergence the errors
//are almost collinear and a QR solve returns coefficients in the hundreds that amplify the
//noise of the stored Fock matrices. Should one still exceed max_coefficient the oldest vector
//is dropped and the system solved again.
occ::Mat SCF_solver::cdiis_extrapolate(const occ::Mat& F, const occ::Mat& E) {
	diis_F_.push_back(F);
	diis_E_.push_back(E);
	if (diis_F_.size() > static_cast<size_t>(settings.diis_size)) {
		diis_F_.pop_front();
		diis_E_.pop_front();
	}
	constexpr double eigenvalue_cutoff = 1e-14, max_coefficient = 100.0;
	while (diis_F_.size() > 1) {
		const int n = static_cast<int>(diis_F_.size());
		occ::Mat B(n, n);
		for (int i = 0; i < n; i++) {
			for (int j = 0; j <= i; j++) {
				B(i, j) = B(j, i) = diis_E_[i].cwiseProduct(diis_E_[j]).sum();
			}
		}
		const double scale = B.diagonal().maxCoeff();
		if (!(scale > 0.0)) return F;
		B /= scale;
		const Eigen::SelfAdjointEigenSolver<occ::Mat> es(B);
		const occ::Vec& w = es.eigenvalues();
		const occ::Mat& V = es.eigenvectors();
		//c = B^+ 1 / (1^T B^+ 1) minimises c^T B c under sum(c) = 1
		occ::Vec c = occ::Vec::Zero(n);
		for (int k = 0; k < n; k++) {
			if (w(k) <= eigenvalue_cutoff * w(n - 1)) continue;
			c += (V.col(k).sum() / w(k)) * V.col(k);
		}
		const double norm = c.sum();
		if (std::abs(norm) > 0.0 && c.cwiseAbs().maxCoeff() <= max_coefficient * std::abs(norm)) {
			c /= norm;
			occ::Mat F_out = c(0) * diis_F_[0];
			for (int i = 1; i < n; i++) F_out += c(i) * diis_F_[i];
			return F_out;
		}
		diis_F_.pop_front();
		diis_E_.pop_front();
	}
	return F;
}

//The change from the density of the previous iteration, dm_last, to the one this iteration
//built its Fock matrix from
void SCF_solver::get_density_criteria(double& RMSP_diff, double& maxP_diff, const occ::Mat& dm, const occ::Mat& dm_last) {
	occ::Mat difference = dm - dm_last;
	RMSP_diff = std::sqrt(difference.squaredNorm() / difference.size());
	maxP_diff = difference.cwiseAbs().maxCoeff();
	// closing function
}

bool SCF_solver::SCF_iteration(scf_t& scf, double& alpha_damp, double& quant_diff_mem, double& last_quant, occ::Mat& dm_last) {
	scf.iter++;
	const occ::Mat dm_old = scf.ctx.mo.D;
	//the model term at the density this iteration's Fock matrix is built from
	evaluate_model_term(scf, true);
	scf.m_procedure.update_core_hamiltonian(scf.ctx.mo, scf.ctx.H);
	scf.ctx.F = scf.ctx.H;
	const _time_point fock_t0 = get_time();
	//fock_2e(D) = fock_2e(D_last) + fock_2e(D - D_last): the direct kernel screens shell quartets on the density's
	//shell-block norms and the stored one skips integral segments on the difference's elements,
	//and the difference shrinks as the SCF converges. Rebuilt in full every 8 iterations or once
	//the DIIS error has fallen tenfold since the last full build, as OCC's own loop does, so the
	//screening error does not accumulate. A device that holds the integrals contracts the whole
	//density each time, nothing to skip.
	//Off while TRAH steers: it accepts or rejects a step on a rise of the functional far smaller
	//than the screening error of a difference build, and a rotation moves the whole density anyway
	const bool incremental = settings.incremental && !trah_active_ && !eri_on_device_ && scf.m_procedure.fock_build_properties().density_screened && fock_2e_last_.size() > 0
		&& scf.iter - last_full_build_ < 8 && scf.diis_error > next_full_build_error_;
	//a rescue restored best_mo_ and its fock_2e: the density is the one it was built from
	const bool reused = std::exchange(reuse_best_fock_2e_, false);
	if (reused) {}
	else if (incremental) {
		occ::Mat D_diff = scf.ctx.mo.D - D_last_build_;
		std::swap(scf.ctx.mo.D, D_diff);
		fock_2e_last_ += two_electron_fock(scf, true);
		std::swap(scf.ctx.mo.D, D_diff);
	}
	else {
		fock_2e_last_ = two_electron_fock(scf, false);
		last_full_build_ = scf.iter;
		next_full_build_error_ = scf.diis_error / 10.0;
	}
	D_last_build_ = scf.ctx.mo.D;
	scf.ctx.F += fock_2e_last_;
	if (!reused) builds_.iter++;
	if (!reused) throughput::record_time((label_ + " Fock build (OCC)").c_str(), eri_on_device_, get_msec(fock_t0, get_time()));
	scf.update_scf_energy(false);
	//the target quantity, the functional the SCF descends and the rescue ranks by
	quant_ = scf.ctx.energy["total"] + model_energy();
	log_iteration(scf);
	add_model_fock(scf.ctx.F);
	//a lost step goes to TRAH from the best orbitals where a rescue would not help: a warm start
	//sits next to its solution, so DIIS overshot it, and a cold start may have used all three rescues.
	//SOSCF judges its own steps and only records the best orbitals here
	const bool lost = !trah_active_ && !soscf_active_ && quant_ - best_quant_ >= rescue_rise_ && (warm_start_ || rescues_ >= 3);
	if (!trah_active_ && !lost && rescue_scf(scf, quant_, alpha_damp, !soscf_active_)) return false;

	// DIIS extrapolation; under `nodiis` only its error is used
	occ::Mat F_diis = diis_update(scf);
	if (!settings.use_diis) F_diis = settings.rohf ? rohf_fock(scf, scf.ctx.F) : scf.ctx.F;
	settings.current_max_diis_error = scf.diis_error;
	settings.update(writer_->log, alpha_damp);

	// Convergence check on the change of the target quantity, the functional that is minimised and stationary
	settings.current_gradient = compute_orbital_gradient(scf);
	settings.current_quant_diff = std::abs(quant_ - last_quant);
	//Under TRAH the density criteria judge the step still to come, the one trah_solve would take
	//without a Fock build once |g| is below the threshold, not the step just taken. The orbitals
	//returned are the current ones, consistent with their Fock matrix and model term.
	if (trah_active_ && settings.current_gradient < settings.gradient) {
		occ::Vec h;
		const occ::Vec g = orbital_rotation_gradient(scf, h);
		std::swap(h, trah_hdiag_);
		occ::Vec kappa = trah_precondition(scf, -g, 0);
		std::swap(h, trah_hdiag_);
		if (kappa.norm() > trah_trust_) kappa *= trah_trust_ / kappa.norm();
		const occ::qm::MolecularOrbitals here = scf.ctx.mo;
		rotate_orbitals(scf, here.C, kappa);
		dm_last = scf.ctx.mo.D;
		scf.ctx.mo = here;
	}
	if (SCF_convergence_check(scf, dm_last)) {
		return true;
	}
	last_quant = quant_;

	if (soscf_active_) {
		if (soscf_step(scf, quant_, scf.iter)) {
			dm_last = dm_old;
			return false;
		}
		soscf_left_ = true;
	}
	if (!trah_active_ && !soscf_active_) {
		if (scf.iter == 1 || settings.current_gradient < 0.5 * trah_patience_grad_) {
			trah_patience_grad_ = settings.current_gradient;
			trah_patience_iter_ = scf.iter;
		}
		//The ladder Roothaan < DIIS < SOSCF < TRAH, a method switched off giving its place to the next lower one. A cold
		//start runs DIIS (Roothaan under `nodiis`) until the DIIS error is below soscf_start_, then SOSCF (TRAH under
		//`nososcf`). A warm start sits in the quadratic region, where DIIS tends to overshoot, and goes straight to TRAH
		//(SOSCF under `notrah`), as does a step that is lost or stuck, or SOSCF giving up. check_hessian needs a
		//second-order step to check, so it enters TRAH at the DIIS error gate
		const bool second_order = settings.check_hessian;
		const int patience = second_order ? trah_.patience_requested : trah_.patience;
		const bool stuck = scf.iter - trah_patience_iter_ >= patience;
		const bool warm = warm_start_, gave_up = std::exchange(soscf_left_, false), can_soscf = settings.use_soscf && soscf_entries_ < 3;
		enum class next { none, soscf, trah } to = next::none;
		if (warm || lost || stuck || gave_up) to = settings.use_trah ? next::trah : can_soscf && !gave_up ? next::soscf : next::none;
		else if (second_order && scf.diis_error < trah_.start_threshold) to = settings.use_trah ? next::trah : next::none;
		else if (scf.diis_error < soscf_start_) to = can_soscf ? next::soscf : settings.use_trah && !settings.use_soscf ? next::trah : next::none;
		if (to != next::none) {
			std::ostringstream what;
			what << "***" << (warm ? std::string("Warm start") : lost ? functional_name() + " " + std::to_string(quant_ - best_quant_) + " Eh above its best"
				: stuck ? "Orbital gradient not halved in " + std::to_string(patience) + " iterations" : gave_up ? std::string("SOSCF gave up")
				: "DIIS error below " + std::to_string(to == next::soscf ? soscf_start_ : trah_.start_threshold))
				<< (to == next::trah ? ": second-order steps on the orbital rotations from here***" : ": quasi-Newton (SOSCF) steps on the orbital rotations from here***");
			print_centered_message(what.str(), 100, writer_->log);
			if (to == next::trah) citations::cite(citations::Method::TRAH, writer_->log, 100);
			//from the natural orbitals of the best density of this run, not from wherever DIIS left them, which can be
			//far uphill, and not from the orbitals of the last diagonalisation, whose density the damping never used.
			//The first step rebuilds the Fock matrix at them unless they reproduce the density it was built from
			const bool worse = quant_ > best_quant_ + trah_.noise && best_mo_.D.size() == scf.ctx.mo.D.size();
			if (worse)
				writer_->log << "\t\t" << (to == next::trah ? "TRAH" : "SOSCF") << " starts from the natural orbitals of the best density of this step, "
					<< std::scientific << std::setprecision(2) << quant_ - best_quant_ << " Eh below the current one" << std::endl;
			const occ::Mat D_start = worse ? best_mo_.D : scf.ctx.mo.D;
			const bool fresh = natural_orbitals(scf, D_start, !worse) && last_full_build_ == scf.iter;
			if (to == next::trah) {
				trah_active_ = true;
				trah_fresh_ = fresh;
			}
			else {
				soscf_active_ = true;
				soscf_fresh_ = fresh;
				soscf_entries_++;
				soscf_s_.clear();
				soscf_y_.clear();
				soscf_kappa_.resize(0);
				soscf_rises_ = 0;
			}
		}
	}
	if (trah_active_) {
		trah_step(scf, quant_);
		dm_last = dm_old;
		return false;
	}
	if (soscf_active_ && soscf_step(scf, quant_, scf.iter)) {
		dm_last = dm_old;
		return false;
	}
	soscf_active_ = false;

	// Apply level shift
	if (settings.apply_shift) {
		const occ::Mat& C_old = scf.ctx.mo.C;
		apply_level_shift(C_old, scf, F_diis);
	}

	// Solves central eigenvalue problem
	solve_orbitals(scf, F_diis);

	// Apply damping
	if (settings.apply_damping) {
		if (scf.iter == 2) {
			quant_diff_mem = settings.current_quant_diff;
		}
		if (scf.iter > 2) {
			alpha_damp = dynamic_damping(scf, alpha_damp, settings.current_quant_diff, quant_diff_mem);
		}
	}

	scf.ctx.mo.D *= (1 - alpha_damp);
	scf.ctx.mo.D += alpha_damp * dm_old;
	dm_last = dm_old;
	return false;

	//closing function
}

void SCF_solver::trah_reset() {
	trah_active_ = false;
	trah_patience_iter_ = 0;
	trah_patience_grad_ = 0;
	trah_B_.clear();
	trah_HB_.clear();
	trah_kappa_.resize(0);
	trah_grad_.resize(0);
	trah_hdiag_.resize(0);
	trah_C_.resize(0, 0);
	trah_quant_ = std::numeric_limits<double>::infinity();
	trah_pred_ = 0;
	trah_boundary_ = false;
	trah_floored_ = 0;
	trah_stalled_handoffs_ = 0;
	trah_handoff_quant_ = trah_handoff_grad_ = std::numeric_limits<double>::infinity();
	trah_stalled_ = false;
	//The radius the last run reached carries into this one: consecutive runs solve nearly the same
	//problem, and learning the radius again costs a rejected macro step per halving. Never above the
	//default, so an easy run cannot set a hard one up for a fall.
	trah_trust_ = std::clamp(trah_trust_, trah_.trust_min, trah_.trust_first);
	trah_micro_total_ = 0;
	trah_pcg_total_ = 0;
}

//The gradient of the functional with respect to the rotation kappa_ai of occupied orbital i
//into virtual a, C -> C exp(kappa), one spin block after the other: 4 F_ai for the restricted
//density 2 C_occ C_occ^T, 2 F_ai per spin block otherwise, F the Fock matrix (model term
//included) in the MO basis. diagonal_hessian gets the usual approximation of its diagonal, 4 (e_a - e_i) or
//2 (e_a - e_i) over the diagonal of that F, floored so a near-degenerate pair cannot blow up
//the step.
//ROHF rotations (o,c), (v,c), (v,o): the minority block's pairs, then the majority block's (v,o). For every pair of the
//unrestricted vector, its place in the ROHF one
static ivec rohf_index(const occ::qm::MolecularOrbitals& mo, const int n) {
	const int na = static_cast<int>(mo.n_alpha), nb = static_cast<int>(mo.n_beta), nc = std::min(na, nb), nM = std::max(na, nb), mi = na <= nb ? 0 : 1;
	ivec idx;
	for (int b = 0; b < 2; b++) {
		const int nocc = b == 0 ? na : nb;
		for (int i = 0; i < nocc; i++)
			for (int a = 0; a < n - nocc; a++)
				idx.push_back(b == mi ? i * (n - nc) + a : i < nc ? i * (n - nc) + nM - nc + a : nc * (n - nc) + (i - nc) * (n - nM) + a);
	}
	return idx;
}

//P^T g of an unrestricted vector, which sums the (v,c) entries of the two blocks
static occ::Vec uhf_to_rohf(const ivec& idx, const occ::Vec& g) {
	occ::Vec r = occ::Vec::Zero(*std::max_element(idx.begin(), idx.end()) + 1);
	for (int k = 0; k < static_cast<int>(idx.size()); k++) r(idx[k]) += g(k);
	return r;
}

//The antisymmetric K of a ROHF rotation p in the order of rohf_index, K(q,r) = p_qr for q in a higher space than r
static occ::Mat rohf_rotation(const occ::qm::MolecularOrbitals& mo, const int n, const occ::Vec& p) {
	const int nc = static_cast<int>(std::min(mo.n_alpha, mo.n_beta)), nM = static_cast<int>(std::max(mo.n_alpha, mo.n_beta));
	occ::Mat K = occ::Mat::Zero(n, n);
	int at = 0;
	for (int i = 0; i < nM; i++)
		for (int a = i < nc ? nc : nM; a < n; a++, at++) {
			K(a, i) = p(at);
			K(i, a) = -p(at);
		}
	return K;
}

//ROHF: P^T of the unrestricted gradient, 2 F_m(o,c), 2 (F_m + F_M)(v,c), 2 F_M(v,o), and of the diagonal
occ::Vec SCF_solver::orbital_rotation_gradient(const scf_t& scf, occ::Vec& diagonal_hessian) const {
	const occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
	const int n = nmo_, nb = mo.kind == occ::qm::SpinorbitalKind::Unrestricted ? 2 : 1;
	const double fac = nb == 1 ? 4.0 : 2.0, gap_floor = 0.02;
	Eigen::Index size = 0;
	for (int b = 0; b < nb; b++) {
		const Eigen::Index nocc = static_cast<Eigen::Index>(b == 0 ? mo.n_alpha : mo.n_beta);
		size += nocc * (n - nocc);
	}
	occ::Vec g(size);
	diagonal_hessian.resize(size);
	Eigen::Index at = 0;
	for (int b = 0; b < nb; b++) {
		const Eigen::Index nocc = static_cast<Eigen::Index>(b == 0 ? mo.n_alpha : mo.n_beta), nvir = n - nocc;
		const occ::Mat Cb = mo.C.middleRows(static_cast<Eigen::Index>(b) * n, n);
		const occ::Mat F_mo = Cb.transpose() * scf.ctx.F.middleRows(static_cast<Eigen::Index>(b) * n, n) * Cb;
		const occ::Vec e = F_mo.diagonal();
		for (Eigen::Index i = 0; i < nocc; i++) {
			for (Eigen::Index a = 0; a < nvir; a++, at++) {
				g(at) = fac * F_mo(nocc + a, i);
				diagonal_hessian(at) = fac * std::max(e(nocc + a) - e(i), gap_floor);
			}
		}
	}
	if (!settings.rohf) return g;
	const ivec idx = rohf_index(mo, n);
	diagonal_hessian = uhf_to_rohf(idx, diagonal_hessian);
	return uhf_to_rohf(idx, g);
}

//C_from exp(kappa) by the Cayley transform (I - K/2)^-1 (I + K/2), exactly orthogonal for the
//antisymmetric K that carries kappa in its occupied-virtual blocks, so the orbitals stay
//S-orthonormal. The first nocc columns stay the occupied ones; the density follows. ROHF: one K for both blocks
void SCF_solver::rotate_orbitals(scf_t& scf, const occ::Mat& C_from, const occ::Vec& kappa) const {
	occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
	const int n = nmo_, nb = mo.kind == occ::qm::SpinorbitalKind::Unrestricted ? 2 : 1;
	if (settings.rohf) {
		const occ::Mat K = 0.5 * rohf_rotation(mo, n, kappa), I = occ::Mat::Identity(n, n);
		const occ::Mat U = (I - K).partialPivLu().solve(I + K);
		for (int b = 0; b < 2; b++) mo.C.middleRows(static_cast<Eigen::Index>(b) * n, n) = C_from.middleRows(static_cast<Eigen::Index>(b) * n, n) * U;
	}
	Eigen::Index at = 0;
	for (int b = 0; b < nb && !settings.rohf; b++) {
		const Eigen::Index nocc = static_cast<Eigen::Index>(b == 0 ? mo.n_alpha : mo.n_beta), nvir = n - nocc;
		occ::Mat K = occ::Mat::Zero(n, n);
		for (Eigen::Index i = 0; i < nocc; i++) {
			for (Eigen::Index a = 0; a < nvir; a++, at++) {
				K(nocc + a, i) = 0.5 * kappa(at);
				K(i, nocc + a) = -0.5 * kappa(at);
			}
		}
		const occ::Mat I = occ::Mat::Identity(n, n);
		const occ::Mat U = (I - K).partialPivLu().solve(I + K);
		mo.C.middleRows(static_cast<Eigen::Index>(b) * n, n) = C_from.middleRows(static_cast<Eigen::Index>(b) * n, n) * U;
	}
	mo.update_occupied_orbitals();
	mo.update_density_matrix();
}
//S D S c = n S c in the orthogonaliser's basis: X^T S D S X v = n v, c = X v, one spin block after the other,
//columns by decreasing n, so the first nocc are the occupied ones. Then semicanonical: the current Fock matrix
//diagonal within the occupied and within the virtual orbitals, so that its diagonal preconditions the rotations.
//ROHF: from the total density (occupations 2, 1, 0), semicanonical in the mean Fock matrix within c, o and v
bool SCF_solver::natural_orbitals(scf_t& scf, const occ::Mat& D, const bool built_from_D) {
	occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
	const occ::Mat& X = scf.ctx.orthogonalizer.transformation_matrix();
	const int n = static_cast<int>(X.rows()), m = static_cast<int>(X.cols()), nb = mo.kind == occ::qm::SpinorbitalKind::Unrestricted ? 2 : 1;
	const occ::Mat SX = scf.ctx.S.topRows(n) * X;
	const Eigen::Index nc = static_cast<Eigen::Index>(std::min(mo.n_alpha, mo.n_beta)), nM = static_cast<Eigen::Index>(std::max(mo.n_alpha, mo.n_beta));
	mo.C.resize(static_cast<Eigen::Index>(nb) * n, m);
	for (int b = 0; b < nb; b++) {
		const Eigen::Index row = static_cast<Eigen::Index>(b) * n, no = static_cast<Eigen::Index>(b == 0 ? mo.n_alpha : mo.n_beta), nv = m - no;
		const Eigen::SelfAdjointEigenSolver<occ::Mat> es(SX.transpose() * (settings.rohf ? occ::Mat(D.topRows(n) + D.bottomRows(n)) : occ::Mat(D.middleRows(row, n))) * SX);
		occ::Mat C = X * es.eigenvectors().rowwise().reverse();
		const occ::Mat Fm = C.transpose() * (settings.rohf ? occ::Mat(0.5 * (scf.ctx.F.topRows(n) + scf.ctx.F.bottomRows(n))) : occ::Mat(scf.ctx.F.middleRows(row, n))) * C;
		auto semi = [&](const Eigen::Index from, const Eigen::Index len) {
			if (len > 0) C.middleCols(from, len) = C.middleCols(from, len) * Eigen::SelfAdjointEigenSolver<occ::Mat>(Fm.block(from, from, len, len)).eigenvectors();
			};
		if (settings.rohf) {
			semi(0, nc);
			semi(nc, nM - nc);
			semi(nM, m - nM);
		}
		else {
			semi(0, no);
			semi(no, nv);
		}
		mo.C.middleRows(row, n) = C;
	}
	mo.update_occupied_orbitals();
	mo.update_density_matrix();
	return built_from_D && (mo.D - D).cwiseAbs().maxCoeff() < 1e-10;
}

//One SOSCF step, see soscf_active_ in the header. quant is the functional at the current orbitals; the first step of an
//entry rebuilds it there unless the Fock matrix already belongs to them. L-BFGS two-loop recursion over the pairs
//(s, y) = (kappa, g_new - g_old) with positive curvature, kappa = -B^-1 g, B_0 = diag(h)
bool SCF_solver::soscf_step(scf_t& scf, const double quant_in, const int iter) {
	const bool stepped = soscf_kappa_.size() > 0;
	const double quant = !stepped && !std::exchange(soscf_fresh_, true) ? rebuild_at(scf, scf.ctx.mo.C, occ::Vec()) : quant_in;
	const double noise = std::max(trah_.noise, 1e-10 * std::abs(quant));
	if (stepped && quant > soscf_quant_ + noise) {
		if (soscf_rises_++ == 0) {
			writer_->log << "\t\tSOSCF: " << functional_name() << " rose by " << std::scientific << std::setprecision(2) << quant - soscf_quant_
				<< " Eh, step halved" << std::endl;
			soscf_kappa_ *= 0.5;
			rotate_orbitals(scf, soscf_C_, soscf_kappa_);
			return true;
		}
		print_centered_message("***SOSCF: " + functional_name() + " still rising after the halved step***", 100, writer_->log);
		soscf_active_ = false;
		return false;
	}
	occ::Vec h;
	const occ::Vec g = orbital_rotation_gradient(scf, h);
	const double gn = g.norm();
	if (stepped) {
		const occ::Vec y = g - soscf_g_;
		if (soscf_kappa_.dot(y) > 1e-12 * soscf_kappa_.norm() * y.norm()) {
			soscf_s_.push_back(soscf_kappa_);
			soscf_y_.push_back(y);
			if (static_cast<int>(soscf_s_.size()) > soscf_memory_) {
				soscf_s_.pop_front();
				soscf_y_.pop_front();
			}
		}
	}
	if (!stepped || gn < 0.5 * soscf_patience_grad_) {
		soscf_patience_grad_ = gn;
		soscf_patience_iter_ = iter;
	}
	else if (iter - soscf_patience_iter_ >= trah_.patience_requested) {
		print_centered_message("***SOSCF: orbital gradient not halved in " + std::to_string(trah_.patience_requested) + " steps***", 100, writer_->log);
		soscf_active_ = false;
		return false;
	}
	soscf_rises_ = 0;
	const int np = static_cast<int>(soscf_s_.size());
	vec a(np), rho(np);
	occ::Vec q = -g;
	for (int i = np - 1; i >= 0; i--) {
		rho[i] = 1.0 / soscf_y_[i].dot(soscf_s_[i]);
		a[i] = rho[i] * soscf_s_[i].dot(q);
		q -= a[i] * soscf_y_[i];
	}
	occ::Vec kappa = q.cwiseQuotient(h);
	for (int i = 0; i < np; i++) kappa += (a[i] - rho[i] * soscf_y_[i].dot(kappa)) * soscf_s_[i];
	if (!(kappa.dot(g) < 0.0)) {
		kappa = -g.cwiseQuotient(h);
		soscf_s_.clear();
		soscf_y_.clear();
	}
	if (kappa.norm() > trah_.trust_first) kappa *= trah_.trust_first / kappa.norm();
	writer_->log << "\t\tSOSCF: |g| " << std::scientific << std::setprecision(1) << gn << ", |kappa| " << kappa.norm() << ", "
		<< soscf_s_.size() << " curvature pairs" << std::endl;
	soscf_C_ = scf.ctx.mo.C;
	soscf_g_ = g;
	soscf_quant_ = quant;
	soscf_kappa_ = kappa;
	rotate_orbitals(scf, soscf_C_, kappa);
	return true;
}

//One second-order macro iteration, see trah_active_ in the header. quant is the functional at the
//current orbitals, which the last step produced. If it lies above the value at the orbitals the
//step left by more than the noise of a Fock build, the step is rejected and solved again at the
//smaller radius in the subspace the micro-iterations already built. The radius follows
//occ::qm::trust_radius_update either way: it grows or shrinks with how well the quadratic model
//predicted the change. Two rejections at the smallest radius end the second-order phase and give
//DIIS the orbitals back. Otherwise a fresh gradient starts the next macro step.
void SCF_solver::trah_step(scf_t& scf, const double quant) {
	const bool stepped = trah_kappa_.size() > 0;
	//A step the model expects to gain less than the noise of a Fock build cannot be judged by what
	//the functional does: it keeps the radius and is taken unless the rise is beyond any noise.
	//The noise grows with the size of the functional.
	const double noise = std::max(trah_.noise, 1e-10 * std::abs(quant));
	const bool judged = -trah_pred_ > noise;
	if (stepped) {
		const double actual = quant - trah_quant_;
		writer_->log << "\t\tTRAH: predicted " << std::scientific << std::setprecision(3) << trah_pred_
			<< ", actual " << actual << " Eh, rho " << std::fixed << std::setprecision(2)
			<< (trah_pred_ < 0 ? actual / trah_pred_ : 0.0) << ", model error "
			<< std::scientific << std::setprecision(1) << std::abs(actual - trah_pred_) << std::endl;
		if (judged) trah_trust_ = occ::qm::trust_radius_update(trah_trust_, trah_kappa_.norm(), trah_pred_, actual, trah_boundary_, trah_);
	}
	if (stepped && quant > trah_quant_ + (judged ? noise : unjudged_rise_) && trah_kappa_.cwiseAbs().maxCoeff() > 1e-6) {
		//A radius this small is the model saying it is worthless at these orbitals, not that the
		//step should be shorter again. Two in a row and DIIS gets the orbitals back, with the
		//rescue path available again, rather than the run grinding out max_iter on steps too short
		//to move anything.
		trah_floored_ = trah_trust_ <= trah_.trust_min * 1.000001 ? trah_floored_ + 1 : 0;
		if (trah_floored_ >= 2) {
			std::ostringstream give_up;
			give_up << "***" << functional_name() << " still rising at the smallest trust radius: back to DIIS***";
			print_centered_message(give_up.str(), 100, writer_->log);
			//Progress since the last hand-off: a lower functional beyond the noise, or a gradient halved (the
			//patience rule). Without either, DIIS and TRAH are passing the same orbitals back and forth.
			const double gnorm = trah_grad_.norm();
			if (trah_quant_ < trah_handoff_quant_ - noise || gnorm < 0.5 * trah_handoff_grad_) {
				trah_handoff_quant_ = trah_quant_;
				trah_handoff_grad_ = gnorm;
				trah_stalled_handoffs_ = 0;
			}
			else if (++trah_stalled_handoffs_ >= trah_stall_handoffs_) {
				std::ostringstream stall;
				stall << "***" << trah_stalled_handoffs_ + 1 << " hand-offs to DIIS without a lower " << functional_name()
					<< " or a halved gradient: giving up this SCF***";
				print_centered_message(stall.str(), 100, writer_->log);
				trah_stalled_ = true;
			}
			//hand DIIS the orbitals the last accepted step left, not the rejected ones
			rotate_orbitals(scf, trah_C_, occ::Vec::Zero(trah_kappa_.size()));
			trah_active_ = false;
			trah_kappa_.resize(0);
			return;
		}
		std::ostringstream what;
		what << "***" << functional_name() << " " << std::scientific << std::setprecision(1) << quant - trah_quant_
			<< " Eh above the orbitals the step left: trust radius " << std::scientific << std::setprecision(2) << trah_trust_ << ", step re-solved***";
		print_centered_message(what.str(), 100, writer_->log);
		trah_solve(scf, false);
		rotate_orbitals(scf, trah_C_, trah_kappa_);
		return;
	}
	trah_floored_ = 0;
	if (!stepped) {
		const char* ft = tuning("NOSPHERA2_TRAH_FIRST_TRUST"), * fl = tuning("NOSPHERA2_TRAH_FIRST_TOL");
		if (ft) trah_trust_ = std::atof(ft);
		trah_tol_scale_ = fl ? std::atof(fl) : 1.0;
	}
	//The Roothaan iterations damp the density, so the Fock matrix of the iteration that hands
	//over belongs to a mix of densities, not to the orbitals: rebuilt from them once, so the
	//first gradient, Hessian and reference functional are consistent
	trah_quant_ = stepped || std::exchange(trah_fresh_, false) ? quant : rebuild_at(scf, scf.ctx.mo.C, occ::Vec());
	trah_grad_ = orbital_rotation_gradient(scf, trah_hdiag_);
	trah_B_.clear();
	trah_HB_.clear();
	trah_C_ = scf.ctx.mo.C;
	if (settings.check_hessian && !stepped) check_hessian(scf);
	trah_solve(scf, true);
	trah_tol_scale_ = 1.0;
	rotate_orbitals(scf, trah_C_, trah_kappa_);
}

//The step of the current macro iteration: the lowest eigenvector of the augmented Hessian
//[[0, a g^T], [a g, H]] in the Davidson subspace trah_B_ (H trah_B_ in trah_HB_), scaled to
//kappa = x / (a x0), with a >= 1 raised by bisection until |kappa| fits the trust radius
//(a = 1 is the plain augmented-Hessian step). With extend, the subspace grows by the
//preconditioned residual of the level-shifted Newton equation (H - ah_shift) kappa = -g, one
//exact Hessian-vector product per micro-iteration, until the residual is below a fraction of
//the gradient that shrinks with it, or trah_.micro_max is reached; without, the retained
//subspace is re-solved at the current radius (after a rejected step the Fock matrix belongs
//to the rejected orbitals, so no product could be added). Sets trah_kappa_, the predicted
//decrease g.kappa + kappa.H kappa / 2 and whether the step lies on the boundary.
void SCF_solver::trah_solve(scf_t& scf, const bool extend) {
	const occ::Vec& g = trah_grad_;
	const double gnorm = g.norm();
	//never below the convergence threshold on the orbital gradient: a residual under it buys nothing
	const double tol = std::max(trah_tol_scale_ * gnorm * std::min(0.1, std::max(1e-3, std::sqrt(gnorm))), settings.gradient);
	auto add = [&](occ::Vec b) {
		for (int pass = 0; pass < 2; pass++)
			for (const occ::Vec& Bk : trah_B_) b -= Bk.dot(b) * Bk;
		const double nb = b.norm();
		if (nb < 1e-10) return false;
		b /= nb;
		trah_HB_.push_back(hessian_vector(scf, b));
		trah_B_.push_back(b);
		return true;
	};
	//a gradient already below the convergence threshold only needs the step that settles the density:
	//the one from the Hessian without its two-electron part, no Fock build
	if (extend && trah_B_.empty() && gnorm < tol) {
		trah_kappa_ = trah_precondition(scf, -g, 0);
		if (trah_kappa_.norm() > trah_trust_) trah_kappa_ *= trah_trust_ / trah_kappa_.norm();
		trah_pred_ = g.dot(trah_kappa_) + 0.5 * trah_kappa_.dot(hessian_vector(scf, trah_kappa_, false));
		trah_boundary_ = false;
		writer_->log << "\t\tTRAH: |g| " << std::scientific << std::setprecision(1) << gnorm << " below the threshold, step without a Fock build, predicted " << trah_pred_ << " Eh" << std::endl;
		return;
	}
	if (extend && trah_B_.empty()) add(trah_precondition(scf, -g, 0));
	//the small problem at shift parameter a: ah_shift, x0, xs and |kappa|
	occ::Mat Hs;
	occ::Vec gs;
	double ah_shift = 0, x0 = 1, alpha = 1;
	occ::Vec xs;
	auto reduced = [&](const double a, double& th, double& v0, occ::Vec& v) {
		const Eigen::Index m = gs.size();
		occ::Mat A = occ::Mat::Zero(m + 1, m + 1);
		A(0, 0) = 0;
		A.block(0, 1, 1, m) = a * gs.transpose();
		A.block(1, 0, m, 1) = a * gs;
		A.block(1, 1, m, m) = Hs;
		Eigen::SelfAdjointEigenSolver<occ::Mat> es(A);
		th = es.eigenvalues()(0);
		const occ::Vec ev = es.eigenvectors().col(0);
		v0 = ev(0);
		v = ev.tail(m);
		return std::abs(v0) > 1e-14 ? v.norm() / (a * std::abs(v0)) : std::numeric_limits<double>::infinity();
	};
	int micro = 0;
	double knorm = 0, rnorm = 0;
	occ::Vec kappa, Hkappa;
	for (;;) {
		const Eigen::Index m = static_cast<Eigen::Index>(trah_B_.size());
		Hs.resize(m, m);
		gs.resize(m);
		for (Eigen::Index i = 0; i < m; i++) {
			gs(i) = trah_B_[i].dot(g);
			for (Eigen::Index j = 0; j <= i; j++) Hs(i, j) = Hs(j, i) = 0.5 * (trah_B_[i].dot(trah_HB_[j]) + trah_B_[j].dot(trah_HB_[i]));
		}
		alpha = 1;
		knorm = reduced(alpha, ah_shift, x0, xs);
		trah_boundary_ = knorm > trah_trust_;
		if (trah_boundary_) {
			//|kappa| falls monotonically with a: bracket, then bisect on log a
			double lo = 1, hi = 1;
			while (hi < 1e8 && reduced(hi, ah_shift, x0, xs) > trah_trust_) { lo = hi; hi *= 2; }
			for (int it = 0; it < 60 && hi / lo > 1 + 1e-6; it++) {
				const double mid = std::sqrt(lo * hi);
				if (reduced(mid, ah_shift, x0, xs) > trah_trust_) lo = mid; else hi = mid;
			}
			alpha = hi;
			knorm = reduced(alpha, ah_shift, x0, xs);
		}
		kappa = occ::Vec::Zero(g.size());
		Hkappa = occ::Vec::Zero(g.size());
		for (Eigen::Index i = 0; i < m; i++) {
			kappa += xs(i) * trah_B_[i];
			Hkappa += xs(i) * trah_HB_[i];
		}
		if (std::isfinite(knorm)) {
			kappa /= alpha * x0;
			Hkappa /= alpha * x0;
			//the bisection tolerance may leave the step a hair outside: scale, do not resolve
			if (knorm > trah_trust_) {
				kappa *= trah_trust_ / knorm;
				Hkappa *= trah_trust_ / knorm;
				knorm = trah_trust_;
			}
		}
		else {
			//no finite step from the subspace: the preconditioned gradient, scaled into the radius.
			//Its curvature may come from a Fock build only while the Fock matrix still belongs to
			//these orbitals - after a rejected step (!extend) the diagonal is all there is
			kappa = -g.cwiseQuotient(trah_hdiag_);
			kappa *= trah_trust_ / kappa.norm();
			Hkappa = extend ? hessian_vector(scf, kappa) : trah_hdiag_.cwiseProduct(kappa);
			knorm = trah_trust_;
			trah_boundary_ = true;
		}
		const occ::Vec r = g + Hkappa - ah_shift * kappa;
		rnorm = r.norm();
		if (!extend || rnorm < tol || micro >= trah_.micro_max) break;
		if (!add(trah_precondition(scf, -r, ah_shift))) break;
		micro++;
	}
	trah_micro_total_ += micro;
	trah_kappa_ = kappa;
	trah_pred_ = g.dot(kappa) + 0.5 * kappa.dot(Hkappa);
	writer_->log << "\t\tTRAH: " << micro << " micro-iterations (" << trah_micro_total_ << " in this " << step_name_ << ", " << trah_pcg_total_ << " PCG), |g| " << std::scientific << std::setprecision(1) << gnorm
		<< ", residual " << rnorm << ", |kappa| " << knorm << (trah_boundary_ ? " on" : " within") << " the trust radius " << std::fixed << std::setprecision(3) << trah_trust_
		<< ", shift " << std::scientific << std::setprecision(1) << ah_shift << ", predicted " << trah_pred_ << " Eh" << std::endl;
}

//H v for the rotation direction v, the derivative of orbital_rotation_gradient along it:
//dC_occ = C_vir V, dC_vir = -C_occ V^T from C exp(kappa); dD from the density's own
//convention (C_occ C_occ^T, halved per spin block for UHF); dF = fock_2e(dD) by the same Fock
//build the SCF uses, plus the response of the model term (add_model_response); and
//H v = fac (dC_vir^T F C_occ + C_vir^T dF C_occ + C_vir^T F dC_occ) with F the Fock matrix
//of the current orbitals, model term included. The occupied-occupied and virtual-virtual parts of
//the second-order orbital change leave the functional alone, so this is the exact Hessian.
//ROHF: dC = C K with the whole shared K; its (o,c) and (v,o) parts leave dD alone but enter the F terms, as F(v,c) of one
//spin alone does not vanish at an ROHF solution. H v is P^T of the unrestricted products
occ::Vec SCF_solver::hessian_vector(scf_t& scf, const occ::Vec& v, const bool two_electron) {
	occ::qm::MolecularOrbitals& mo = scf.ctx.mo;
	const int n = nmo_, nb = mo.kind == occ::qm::SpinorbitalKind::Unrestricted ? 2 : 1;
	const double fac = nb == 1 ? 4.0 : 2.0, dfac = nb == 1 ? 1.0 : 0.5;
	occ::Mat dC = occ::Mat::Zero(mo.C.rows(), n), dD = occ::Mat::Zero(mo.D.rows(), n), dCo = occ::Mat::Zero(mo.Cocc.rows(), mo.Cocc.cols());
	const ivec idx = settings.rohf ? rohf_index(mo, n) : ivec();
	const occ::Mat K = settings.rohf ? rohf_rotation(mo, n, v) : occ::Mat();
	Eigen::Index at = 0;
	for (int b = 0; b < nb; b++) {
		const Eigen::Index nocc = static_cast<Eigen::Index>(b == 0 ? mo.n_alpha : mo.n_beta), nvir = n - nocc, row = static_cast<Eigen::Index>(b) * n;
		const occ::Mat Cocc = mo.C.block(row, 0, n, nocc), Cvir = mo.C.block(row, nocc, n, nvir);
		if (settings.rohf) dC.middleRows(row, n) = mo.C.middleRows(row, n) * K;
		else {
			occ::Mat V(nvir, nocc);
			for (Eigen::Index i = 0; i < nocc; i++)
				for (Eigen::Index a = 0; a < nvir; a++, at++) V(a, i) = v(at);
			dC.block(row, 0, n, nocc) = Cvir * V;
			dC.block(row, nocc, n, nvir) = -Cocc * V.transpose();
		}
		const occ::Mat dCocc = dC.block(row, 0, n, nocc);
		const occ::Mat X = dCocc * Cocc.transpose();
		dD.middleRows(row, n) = dfac * (X + X.transpose());
		dCo.block(row, 0, n, nocc) = dCocc;
	}
	occ::Mat dF;
	const occ::qm::HartreeFock* df = hessian_df_ ? hessian_df_.get() : !eri_ && scf.m_procedure.using_density_fitting() ? &scf.m_procedure : nullptr;
	if (two_electron && df) {
		//occ's fitted exchange reads Cocc, not D: swapping in dD would give the exchange of the
		//current density. fock_2e is linear in the density and dD = (D(X + tY) - D(X - tY)) / 2t for
		//X = Cocc, Y = dCocc in the density's own convention, so two builds; t keeps X +- tY of
		//one size, the difference then loses no digits
		const double y = dCo.norm();
		dF = occ::Mat::Zero(mo.D.rows(), n);
		if (y > 0) {
			const double t = mo.Cocc.norm() / y;
			occ::qm::MolecularOrbitals m = mo;
			m.Cocc = mo.Cocc + t * dCo;
			m.update_density_matrix();
			dF = df->compute_fock(m);
			m.Cocc = mo.Cocc - t * dCo;
			m.update_density_matrix();
			dF -= df->compute_fock(m);
			dF /= 2 * t;
		}
		builds_.hessian++;
	}
	else if (two_electron) {
		//fock_2e(dD): the Fock build reads mo.D, and a screen on the density would drop the small dD
		std::swap(mo.D, dD);
		dF = two_electron_fock(scf, false);
		builds_.hessian++;
		std::swap(mo.D, dD);
	}
	else dF = occ::Mat::Zero(mo.D.rows(), n);
	add_model_response(scf, dD, dF);
	occ::Vec Hv(settings.rohf ? static_cast<Eigen::Index>(idx.size()) : v.size());
	at = 0;
	for (int b = 0; b < nb; b++) {
		const Eigen::Index nocc = static_cast<Eigen::Index>(b == 0 ? mo.n_alpha : mo.n_beta), nvir = n - nocc, row = static_cast<Eigen::Index>(b) * n;
		const occ::Mat Cocc = mo.C.block(row, 0, n, nocc), Cvir = mo.C.block(row, nocc, n, nvir);
		const occ::Mat dCocc = dC.block(row, 0, n, nocc), dCvir = dC.block(row, nocc, n, nvir);
		const occ::Mat F = scf.ctx.F.middleRows(row, n), dFb = dF.middleRows(row, n);
		//grouped so every product is n x n x nocc, not n x n x n
		const occ::Mat M = fac * (dCvir.transpose() * (F * Cocc) + Cvir.transpose() * (dFb * Cocc + F * dCocc));
		for (Eigen::Index i = 0; i < nocc; i++)
			for (Eigen::Index a = 0; a < nvir; a++, at++) Hv(at) = M(a, i);
	}
	return settings.rohf ? uhf_to_rohf(idx, Hv) : Hv;
}

//(H - ah_shift)^-1 rhs for the Davidson subspace: the diagonal, refined when there is a model term
//by up to trah_pcg_ conjugate-gradient steps on H without its two-electron part, whose products
//cost a model evaluation instead of a Fock build. That part is what the diagonal misses: a model
//term like XCW's criterion is stiff along few directions. Davidson takes the exact product of whatever
//comes back, so this only decides how many Fock builds the step costs.
occ::Vec SCF_solver::trah_precondition(scf_t& scf, const occ::Vec& rhs, const double ah_shift) {
	const occ::Vec d = (trah_hdiag_.array() - ah_shift).max(1e-2).matrix();
	occ::Vec x = rhs.cwiseQuotient(d);
	if (!model_active()) return x;
	occ::Vec r = rhs - (hessian_vector(scf, x, false) - ah_shift * x);
	occ::Vec z = r.cwiseQuotient(d), p = z;
	double rz = r.dot(z);
	const double stop = trah_pcg_tol_ * rhs.norm();
	for (int k = 0; k < trah_pcg_ && r.norm() > stop; k++) {
		const occ::Vec Ap = hessian_vector(scf, p, false) - ah_shift * p;
		const double pAp = p.dot(Ap);
		if (!(pAp > 0)) break;
		const double a = rz / pAp;
		x += a * p;
		r -= a * Ap;
		z = r.cwiseQuotient(d);
		const double rzn = r.dot(z);
		p = z + (rzn / rz) * p;
		rz = rzn;
		trah_pcg_total_++;
	}
	return x;
}

//The orbitals C_from exp(kappa) (the current ones, density rebuilt from them, for an empty
//kappa) with everything that depends on them rebuilt: model term, Fock matrix and energy, the
//way SCF_iteration does it. Returns the functional there.
double SCF_solver::rebuild_at(scf_t& scf, const occ::Mat& C_from, const occ::Vec& kappa) {
	if (kappa.size() > 0) rotate_orbitals(scf, C_from, kappa);
	else {
		scf.ctx.mo.update_occupied_orbitals();
		scf.ctx.mo.update_density_matrix();
	}
	evaluate_model_term(scf, false);
	builds_.rebuild++;
	scf.ctx.F = scf.ctx.H + two_electron_fock(scf, false);
	scf.update_scf_energy(false);
	add_model_fock(scf.ctx.F);
	return scf.ctx.energy["total"] + model_energy();
}

//orbital_rotation_gradient at C_from exp(kappa), rebuilt there and put back afterwards. Only
//the Hessian check pays for it.
occ::Vec SCF_solver::gradient_at(scf_t& scf, const occ::Mat& C_from, const occ::Vec& kappa) {
	const occ::qm::MolecularOrbitals mo_saved = scf.ctx.mo;
	const occ::Mat F_saved = scf.ctx.F;
	const auto energy_saved = scf.ctx.energy;
	save_model_state();
	rebuild_at(scf, C_from, kappa);
	occ::Vec h;
	const occ::Vec g = orbital_rotation_gradient(scf, h);
	scf.ctx.mo = mo_saved;
	scf.ctx.F = F_saved;
	scf.ctx.energy = energy_saved;
	restore_model_state();
	return g;
}

//Central finite difference of the gradient along a fixed pseudo-random direction against
//hessian_vector, reported to the SCF log; `check_hessian` runs it on the first second-order step
void SCF_solver::check_hessian(scf_t& scf) {
	std::mt19937 rng(7);
	std::normal_distribution<double> gauss;
	occ::Vec v(trah_grad_.size());
	for (Eigen::Index i = 0; i < v.size(); i++) v(i) = gauss(rng);
	v /= v.norm();
	const occ::Vec Hv = hessian_vector(scf, v);
	const double eps = 1e-4;
	const occ::Mat C0 = scf.ctx.mo.C;
	const occ::Vec fd = (gradient_at(scf, C0, eps * v) - gradient_at(scf, C0, -eps * v)) / (2.0 * eps);
	writer_->log << "\t\tHessian check: |Hv - FD| / |FD| = " << std::scientific << std::setprecision(2) << (Hv - fd).norm() / fd.norm()
		<< " (|Hv| " << Hv.norm() << ", |FD| " << fd.norm() << ", v.Hv " << v.dot(Hv) << ", v.FD " << v.dot(fd) << ")" << std::endl;
}

//Davidson for the lowest eigenpair of the orbital Hessian H at the converged orbitals: Ritz pairs in the span of exact
//Hessian products, grown by the residual r = H x - theta x preconditioned at theta, from the rotations of the three
//smallest diagonal elements, each with seeded noise of norm 1e-2 so a symmetry of the start cannot hide the lowest mode.
//theta, a Rayleigh quotient, bounds the lowest eigenvalue from above, so theta below -1e-4 (beyond the noise of the
//products) proves a saddle point. Then the orbitals rotate along x by 0.1, 0.2, 0.4, 0.8 (the other sign if the first step rises) while the
//functional falls, and the lowest point below quant beyond the noise is where the run goes on
bool SCF_solver::stability_analysis(scf_t& scf, const double quant) {
	occ::Vec hdiag;
	orbital_rotation_gradient(scf, hdiag);
	const Eigen::Index size = hdiag.size();
	const int builds0 = builds_.hessian;
	std::vector<occ::Vec> B, HB;
	auto add = [&](occ::Vec b) {
		for (int pass = 0; pass < 2; pass++)
			for (const occ::Vec& Bk : B) b -= Bk.dot(b) * Bk;
		const double nb = b.norm();
		if (nb < 1e-10) return false;
		b /= nb;
		HB.push_back(hessian_vector(scf, b));
		B.push_back(b);
		return true;
	};
	std::mt19937 rng(11);
	std::normal_distribution<double> gauss;
	std::vector<Eigen::Index> order(size);
	std::iota(order.begin(), order.end(), 0);
	const int nstart = static_cast<int>(std::min<Eigen::Index>(3, size));
	std::partial_sort(order.begin(), order.begin() + nstart, order.end(), [&](const Eigen::Index a, const Eigen::Index b) { return hdiag(a) < hdiag(b); });
	for (int k = 0; k < nstart; k++) {
		occ::Vec b(size);
		for (Eigen::Index i = 0; i < size; i++) b(i) = 1e-2 * gauss(rng) / std::sqrt(static_cast<double>(size));
		b(order[k]) += 1.0;
		add(b);
	}
	//trah_precondition reads trah_hdiag_, which TRAH never filled under `notrah`
	std::swap(hdiag, trah_hdiag_);
	double theta = 0, rnorm = 0;
	occ::Vec x;
	for (;;) {
		const Eigen::Index m = static_cast<Eigen::Index>(B.size());
		occ::Mat Hs(m, m);
		for (Eigen::Index i = 0; i < m; i++)
			for (Eigen::Index j = 0; j <= i; j++) Hs(i, j) = Hs(j, i) = 0.5 * (B[i].dot(HB[j]) + B[j].dot(HB[i]));
		const Eigen::SelfAdjointEigenSolver<occ::Mat> es(Hs);
		theta = es.eigenvalues()(0);
		x = occ::Vec::Zero(size);
		occ::Vec Hx = occ::Vec::Zero(size);
		for (Eigen::Index i = 0; i < m; i++) {
			x += es.eigenvectors()(i, 0) * B[i];
			Hx += es.eigenvectors()(i, 0) * HB[i];
		}
		rnorm = (Hx - theta * x).norm();
		if (rnorm < 1e-3 || (theta < -1e-4 && rnorm < -0.25 * theta) || builds_.hessian - builds0 >= stability_products_
			|| !add(trah_precondition(scf, theta * x - Hx, theta))) break;
	}
	std::swap(hdiag, trah_hdiag_);
	const bool saddle = theta < -1e-4;
	std::ostringstream row;
	row << "Stability analysis: lowest orbital Hessian eigenvalue " << std::scientific << std::setprecision(3) << theta << " (residual "
		<< std::setprecision(1) << rnorm << ", " << builds_.hessian - builds0 << " Hessian products): "
		<< (saddle ? "a saddle point" : rnorm < 1e-3 ? "a minimum" : "no negative eigenvalue found") << '\n';
	writer_->log << row.str();
	if (!saddle) return false;
	if (stability_follows_ >= 2) {
		print_centered_message("***Saddle point found twice already in this " + step_name_ + ": not followed again***", 100, writer_->log);
		return false;
	}
	const occ::qm::MolecularOrbitals mo_saved = scf.ctx.mo;
	const occ::Mat F_saved = scf.ctx.F;
	const auto energy_saved = scf.ctx.energy;
	save_model_state();
	const double noise = std::max(trah_.noise, 1e-10 * std::abs(quant));
	double best = quant, s_best = 0;
	for (double sign = 1; sign > -2 && s_best == 0; sign -= 2)
		for (double s = 0.1; s < 1.0; s *= 2) {
			const double q = rebuild_at(scf, mo_saved.C, sign * s * x);
			writer_->log << "\t\tAlong the eigenvector by " << std::fixed << std::setprecision(1) << sign * s << ": " << functional_name() << " "
				<< std::setprecision(10) << q << std::endl;
			if (!(q < best - noise)) break;
			best = q;
			s_best = sign * s;
		}
	if (s_best == 0) {
		scf.ctx.mo = mo_saved;
		scf.ctx.F = F_saved;
		scf.ctx.energy = energy_saved;
		restore_model_state();
		print_centered_message("***No lower point along the eigenvector: the run ends here***", 100, writer_->log);
		return false;
	}
	stability_follows_++;
	rotate_orbitals(scf, mo_saved.C, s_best * x);
	std::ostringstream what;
	what << "***Saddle point: on from the orbitals " << std::fixed << std::setprecision(1) << s_best << " along its eigenvector, "
		<< std::scientific << std::setprecision(2) << quant - best << " Eh lower***";
	print_centered_message(what.str(), 100, writer_->log);
	return true;
}

//The rescue of a lost SCF step, see best_mo_ in the header. True when it restarted the step:
//the orbitals are the best ones again, the iteration ends here and the next one takes their
//two-electron part from best_fock_2e_ instead of building it again. Each rescue doubles the level
//shift, halves the undamped share of the density and holds both ten times longer: the start
//state with the start settings would only repeat the failure. All of it lasts for this run
//only, do_SCF resets it.
bool SCF_solver::rescue_scf(scf_t& scf, const double quant, double& alpha_damp, const bool allow) {
	if (quant < best_quant_) {
		best_quant_ = quant;
		best_mo_ = scf.ctx.mo;
		best_fock_2e_ = fock_2e_last_;
		return false;
	}
	if (!allow || quant - best_quant_ < rescue_rise_ || rescues_ >= 3) return false;
	rescues_++;
	const double tighten = std::pow(10.0, rescues_);
	settings.diis_stop_shift = (base_.stop_shift > 0 ? base_.stop_shift : 1e-2) / tighten;
	settings.diis_stop_damping = (base_.stop_damping > 0 ? base_.stop_damping : 1e-3) / tighten;
	settings.level_shift = std::max(base_.level_shift, 0.25) * std::pow(2.0, rescues_);
	alpha_damp = 1.0 - (1.0 - settings.alpha_damp) / std::pow(2.0, rescues_);
	std::ostringstream what1, what2, what3;
	what1 << "***" << functional_name() << " " << std::fixed << std::setprecision(3) << quant - best_quant_
		<< " Eh above its best: back to the best orbitals";
	what2 << "level shift " << std::setprecision(2) << settings.level_shift
		<< ", damping " << alpha_damp << " until DIIS error "
		<< std::scientific << std::setprecision(0) << settings.diis_stop_shift << " / " << settings.diis_stop_damping;
	what3 << "(rescue " << rescues_ << "/3)***";
	print_centered_message(what1.str(), 100, writer_->log);
	print_centered_message(what2.str(), 100, writer_->log);
	print_centered_message(what3.str(), 100, writer_->log);
	scf.ctx.mo = best_mo_;
	fock_2e_last_ = best_fock_2e_;
	reuse_best_fock_2e_ = true;
	diis_F_.clear();
	diis_E_.clear();
	adiis_.reset();
	settings.apply_shift = true;
	settings.apply_damping = true;
	return true;
}

//The confirmation iteration of a converged run: model term and Fock matrix rebuilt in full at the converged density, then
//F C = e S C without shift or damping, so the orbitals are canonical and their energies the eigenvalues. SOSCF and TRAH
//leave the occupied and the virtual orbitals rotated among themselves; the density moves only by the residual gradient.
//True when every criterion holds, judged as an iteration from the converged density; dm_last and last_quant are then
//where an iteration that goes on from here starts
bool SCF_solver::confirm_SCF(scf_t& scf, occ::Mat& dm_last, double& last_quant) {
	dm_last = scf.ctx.mo.D;
	const double quant0 = quant_;
	evaluate_model_term(scf, true);
	scf.m_procedure.update_core_hamiltonian(scf.ctx.mo, scf.ctx.H);
	scf.ctx.F = scf.ctx.H + two_electron_fock(scf, false);
	builds_.iter++;
	scf.update_scf_energy(false);
	quant_ = scf.ctx.energy["total"] + model_energy();
	add_model_fock(scf.ctx.F);
	last_quant = quant_;
	settings.current_quant_diff = std::abs(quant_ - quant0);
	const occ::Mat F = settings.rohf ? rohf_fock(scf, scf.ctx.F) : scf.ctx.F;
	settings.current_max_diis_error = commutator(scf, F).array().abs().maxCoeff();
	settings.current_gradient = compute_orbital_gradient(scf);
	solve_orbitals(scf, F);
	const bool ok = SCF_convergence_check(scf, dm_last);
	std::ostringstream row;
	row << "Confirmation iteration (full Fock build, canonical orbitals): " << functional_name() << " " << std::fixed << std::setprecision(10) << quant_
		<< std::scientific << std::setprecision(2) << ", change " << quant_ - quant0 << ", DIIS error " << settings.current_max_diis_error
		<< ", orbital gradient " << settings.current_gradient << ", density change RMS " << settings.current_RMSP_diff << " max " << settings.current_MaxP_diff
		<< (ok ? "" : " - not converged") << '\n';
	writer_->log << row.str();
	return ok;
}

bool SCF_solver::SCF_convergence_check(scf_t& scf, occ::Mat& dm_last) {
	get_density_criteria(settings.current_RMSP_diff, settings.current_MaxP_diff, scf.ctx.mo.D, dm_last);
	settings.conv_quant_diff = settings.current_quant_diff < settings.quant_diff;
	settings.conv_max_diis_error = settings.current_max_diis_error < settings.max_diis_error;
	settings.conv_gradient = settings.current_gradient < settings.gradient;
	settings.conv_RMSP_diff = settings.current_RMSP_diff < settings.RMSP_diff;
	settings.conv_MaxP_diff = settings.current_MaxP_diff < settings.MaxP_diff;
	return settings.convergence_check();
	// closing function
}

occ::Mat SCF_solver::two_electron_fock(scf_t& scf, const bool screen) const {
	return eri_ ? eri_fock(scf.ctx.mo, screen) : scf.m_procedure.compute_fock(scf.ctx.mo, scf.ctx.K);
}

//The stored integrals' two-electron Fock part, contracted on the device when it holds them
occ::Mat SCF_solver::eri_fock(const occ::qm::MolecularOrbitals& mo, bool screen) const {
	stored_eri::jk_fn jk;
#if defined(NOSPHERA2_USE_GPU) || defined(NOSPHERA2_USE_METAL)
	//GPU: J and K from the integrals the device holds, the same contraction as on the CPU
	if (eri_on_device_) {
		jk = [](const occ::Mat& D, occ::Mat& J, occ::Mat& K) {
			J.resize(D.rows(), D.cols());
			K.resize(D.rows(), D.cols());
			err_checkf(eri_gpu_JK(D.data(), J.data(), K.data()), "Fock build on the device failed", std::cout);
		};
	}
#endif
	return eri_.fock(mo, screen, jk);
}
