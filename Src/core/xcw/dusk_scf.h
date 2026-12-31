#pragma once
#include "convenience.h"
#include "SCF_log_writer.h"
#include "cell.h"
#include <dusk/input.hpp>

// The crystallographic quantities of the current density, as the SCF prints and descends them
struct fit_quality {
	double criterion, GooF2, R1, criterion_all, R1_all, wR2, wR2_all;
};

// What the SCF needs from the structure factors, implemented by XCW_wrapper so that the SCF never
// sees the structure factors, the grid or the reflection data
class SCF_coupling {

public:

	virtual ~SCF_coupling() = default;
	// F_calc, scale and the crystallographic refinement criteria of the effective density (half the total); incremental:
	// from the last incremental call, the atoms that cannot have moved by more than the grid's tolerance kept
	virtual void evaluate_cryst_crit(const dMatrix2& dm_eff, const bool incremental) = 0;
	// The criteria evaluate_cryst_crit found
	virtual fit_quality cryst_crit() const = 0;
	// The perturbation matrix, the derivative of the criterion at the last evaluate_cryst_crit;
	// incremental as evaluate_cryst_crit, against lambda times it
	virtual void perturbation_matrix(dMatrix2& perturb, const bool unrestricted, const double lambda, const bool incremental) = 0;
	// lambda times the change of the perturbation matrix for a change of the effective density,
	// the scale moving along; leaves F_calc and the scale as they were
	virtual dMatrix2 perturbation_matrix_response(const dMatrix2& dD_eff, const double lambda) = 0;
	// F_calc and scale as they are now, and back
	virtual void save_F_calc() = 0;
	virtual void restore_F_calc() = 0;
	// F_calc of a density, and the criteria of a given F_calc with the scale refitted, for fits in which F_calc is
	// linear in their parameter; false where F_calc is not linear in D (density-following shares)
	virtual bool F_calc_of(const dMatrix2&, cvec&) { return false; }
	virtual void evaluate_cryst_crit_from(const cvec&) {}
};

// dusk's row-major matrix as a read-only view, no copy
using cdMatrixRef2 = Kokkos::mdspan<const double, Kokkos::extents<unsigned long long, std::dynamic_extent, std::dynamic_extent>>;
inline cdMatrixRef2 dusk_view(const dusk::Matrix& A) {
	return cdMatrixRef2(A.data(), A.rows, A.cols);
}
// Both are row-major: a copy of the storage
dusk::Matrix to_dusk(const dMatrix2& A);
dMatrix2 from_dusk(const dusk::Matrix& A);
// Half the total density of the occupied orbitals of w, the effective density the structure factors take
dMatrix2 half_density(const dusk::Wavefunction& w);
// The SCF settings as dusk's options: NoSpherA2's criteria and measures, the ladder Roothaan < DIIS < SOSCF < TRAH, the
// rescue, the confirmation iteration and the stability analysis
dusk::Options scf_options(const options::SCF_settings& s, std::ostream& log);

// The space-group operations that map a cluster onto itself, acting on its basis functions
class cluster_symmetry {

public:

	cluster_symmetry() = default;
	// c holds every operation of the space group
	cluster_symmetry(cell c, const dusk::Input& in, const bite::Basis& ao);
	int order() const { return static_cast<int>(T.size()); }
	// A <- (1/h) sum_g T_g A T_g^T; returns the largest change of an element
	double average(dMatrix2& A) const;
	// The same for alpha and beta matrices (or the one of a restricted run), an operation that swaps the spins taking each from the
	// other. swap says which do; unset, the first differing pair decides: a rotated singlet guess goes from one half to the
	// other either with its spin or against it. Returns the largest change of an element
	double project(std::vector<dusk::Matrix>& F);
	bool may_swap = false;
	ivec swap;
	std::string operations;

private:

	// [g][function of the image]: the functions it takes and their coefficients
	std::vector<std::vector<std::vector<std::pair<int, double>>>> T;
	// B(i, :) += T_g A T_g^T, all rows
	void add_image(const int g, const double* A, double* B) const;
	void choose_swap(const std::vector<dusk::Matrix>& F);
};

// The XCW criterion as a perturbation of dusk's SCF: E_p = criterion, dE_p/dD from the coupling, strength lambda
class xcw_perturbation : public dusk::Perturbation {

public:

	explicit xcw_perturbation(SCF_coupling& coupling) : coupling_(&coupling) {}
	// The strength the SCF holds it at (it tells us): at 0 the perturbation matrix is not built
	double lambda = 0;
	void strength_changed(double strength) override { lambda = strength; }
	// dusk's DIIS and SOSCF iterations: F_calc and the perturbation matrix from the last incremental evaluation;
	// second-order steps, rebuilds and the confirmation evaluate in full
	bool incremental = false;
	void exact_evaluation(bool exact) override { incremental = !exact; }
	// The fit quality at the last evaluate, and how many there were
	fit_quality fit{};
	int evaluations = 0;
	double evaluate(const dusk::Matrix& D, dusk::Matrix& F) override;
	// At the density of the last evaluate
	bool response(const dusk::Matrix& D, const dusk::Matrix& dD, dusk::Matrix& F1) override;
	void save() override { coupling_->save_F_calc(); }
	void restore() override { coupling_->restore_F_calc(); }

private:

	SCF_coupling* coupling_;
};

// The SCF of the XCW fit: one dusk SCF for the whole lambda scan, warm-started from the orbitals the wrapper hands it;
// its J/K builder lives as long as the scan. The per-iteration table of SCF.log comes from dusk's iteration callback
class dusk_solver {

public:

	// The SCF of in with the XCW criterion as its first perturbation, at strength 0 until run sets lambda
	dusk_solver(dusk::Input in_, XCW_log_writer& writer, SCF_coupling& coupling);
	// One SCF at lambda from the orbitals in wfn when use_guess; the result is left in wfn. False when it did not converge
	bool run(const double lambda, dusk::Wavefunction& wfn, const bool use_guess);
	// NOSPHERA2_DUSK_FD_CHECK: at the density of wfn, dE_p/dD and the response of the perturbation against central
	// differences along random symmetric directions, as relative errors to out
	void fd_check(const dusk::Wavefunction& wfn, std::ostream& out);
	// The J/K builder of every Fock build of the scan: the device's from integrals it holds when allowed (-no_gpu,
	// -no_gpu_itensor and -tune NOSPHERA2_XCW_GPU_JK=0 say no), the run is four-centre Hartree-Fock (dusk refuses its
	// hook for density fitting and range-separated exchange), a device is present and the integrals fit dusk's
	// memory_mb and the device; dusk's own builder otherwise. Writes which one runs to the log, and to the console
	// when console. ao is dusk's basis of in
	void use_device_jk(const bite::Basis& ao, bool allowed, bool console);
	// Gives the device's integrals back and restores dusk's builder
	void release_device_jk();
	bool device_jk() const { return device_jk_; }
	// Holds the spin Fock matrices to the symmetry of the cluster, so the orbitals have it; a run whose density does not (a partly
	// filled degenerate level) is repeated without
	void hold_symmetry(cluster_symmetry* cluster);
	~dusk_solver();
	std::shared_ptr<xcw_perturbation> xcw;
	// The input without the criterion: atoms, charge, multiplicity and basis of the WFN outputs
	const dusk::Input in;
	dusk::SCF scf;
	// The Result of the last run, which dusk's post-SCF methods (CI, TDDFT) take with scf
	dusk::Result last;

private:

	XCW_log_writer* writer_;
	size_t index_ = 0;
	bool device_jk_ = false;
	cluster_symmetry* cluster_ = nullptr;
};
