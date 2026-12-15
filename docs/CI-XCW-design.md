# CI-weight XCW: design note (Phase 4 of the CI/TD-DFT brief)

Status: design and checks of the existing interfaces only. No solver class is built and no synthetic F^2 run was
made; see "What was not done" at the end.

Written against occ (`occ/qm/cc/ci.cpp`, `XCW_solver`, `scf.ctx.mo.D`). Since occ was replaced by DUSK, the
solver this note led to (`Src/core/xcw/CI_XCW_solver.cpp`, `-xcw_casci`, and `xcw_population.cpp`, `-xcw_excited`)
runs on `dusk::CIOperator` (`dusk/ci.hpp`: `sigma(c, &dh)` with the added one-electron operator, `one_electron`,
`transition_dm1`, `state`, `solve` with guesses) and on `dusk::tddft` (TDA, `difference_density[0]`, half the total
change for a restricted singlet). The coupling is `SCF_coupling` in `Src/core/xcw/dusk_scf.h`, whose `half_density()`
hands it the half-density normalisation of section 2; `CiXcwTests.RestrictedDensityNormalisationIsPinned` tests it.
Where the sections below name occ or `XCW_solver`, read DUSK and `dusk_scf`.

## 1. The functional and its stationarity

Fix the orbitals (CASCI: internal i, active t, u, ...; orbitals from an RHF or a previous CASSCF) and vary only the
normalised CI vector c. XCW's functional is

    L(c) = E(c) + lambda * chi2(D(c)),        <c|c> = 1,

E(c) = <c|H|c> with H the active-space Hamiltonian of occ/qm/cc/ci.cpp (core energy, h'_tu, (tu|vw)), and chi2 the
criterion of XCW_solver (GooF^2 against F or F^2; the criterion() of SCF_coupling). The density enters chi2 only
through the AO density

    D_AO(c) = D_int + C_act g(c) C_act^T,     g_tu(c) = <c|E_tu|c> = g1a_tu + g1b_tu,

with D_int = 2 C_int C_int^T. Then

    dL/dc = 2 H c + lambda * sum_tu (d chi2 / d g_tu) * 2 E_tu c
          = 2 (H + lambda * sum_tu P_tu E_tu) c,     P_tu = (C_act^T P_AO C_act)_tu,

where P_AO = d chi2 / d D_AO is exactly the perturbation matrix XCW already builds (SCF_coupling::perturbation_matrix
fills it for the SCF Fock matrix). With the constraint, stationarity is the eigenproblem

    (H + lambda * sum_tu P_tu E_tu) c = eps c,

i.e. the CI Hamiltonian with one more one-electron operator: in the string-driven sigma of ci.cpp it is a change of
h'_tu only (h'_tu += lambda P_tu, symmetrised). No new sigma code is needed.

## 2. Which basis P lives in (checked in the code)

XCW_solver::evaluate_model_term passes the SCF's AO density (scf.ctx.mo.D, nbf x nbf, alpha and beta blocks summed for
UHF by effective_dm) to SCF_coupling::evaluate_cryst_crit, and add_model_fock adds lambda * perturbation_ to the AO
Fock matrix. So P is an AO-basis matrix (nbf x nbf, two stacked spin blocks for UHF, the same matrix in both).
The CI needs P_tu = C_act^T P C_act. One convention to fix before coding: for a restricted SCF effective_dm passes
occ's restricted mo.D unchanged while for UHF it passes D_alpha + D_beta; the CI driver must hand the coupling the
same normalisation the restricted SCF does (occ's restricted D, i.e. half of the total density), or the factor 2
appears in P_tu. A unit test that evaluates chi2 for one density through both an SCF-shaped and a CI-shaped call
pins it.

## 3. The self-consistent loop

P depends on c through F_calc (and through the scale and extinction refit inside the coupling), so:

1. CI at the current P (Davidson, warm start from the last c): c_k.
2. g(c_k) -> D_AO -> evaluate_cryst_crit -> criterion, perturbation_matrix -> P_{k+1}.
3. Converge on |P_{k+1} - P_k| and on L; damp P (P = (1-a) P_old + a P_new) or DIIS on P, which is small (n_act^2).
4. Second order: perturbation_matrix_response(dD_eff) gives dP for a density change, so the CI Hessian including
   the response of P to c is available as H + lambda (P + dP[g(c, dc)]) - eps; useful only if the plain loop
   oscillates, which is expected only at large lambda.

The lambda ladder, the halting (xcw_halting.cpp) and all reporting stay in XCW_wrapper: the new solver must offer the
same run(lambda, warm start) -> converged / fit_quality contract as XCW_solver so XCW_wrapper::run_lambda can drive it.
Proposed class: CI_XCW_solver next to XCW_solver, owning an occ::qm::cc::CIResult-like state (strings, c, H) and the
SCF_coupling pointer, behind no CLI flag; the active-space Hamiltonian is built once (orbitals fixed).

## 4. Synthetic test (planned, not run)

Generate F^2 from a CAS(2,2) density of stretched H2 or twisted ethylene in a P1 box with the existing XCW synthetic
route (tests/xcw_matrix/make_fixture.py's truth_amplitudes, or -occ casci + -cif -dmin and the tsc-to-|F| route of
scripts/xcw_chemspace_sweep.py, which reproduces -print_F to R 1e-5). Start from the CI ground state at a different
geometry (or with h'_tu perturbed), fit at rising lambda and report the CI weights (c_0^2 of the closed shell and of
the doubly excited determinant) against lambda; they should move toward the generating weights. Both pieces of the
truth path exist, so the cost is the solver itself.

## 5. Excited-state variant (photocrystallography)

A ground/excited population p: D(p) = (1 - p) D_0 + p D_exc, D_exc from Phase 2 (TDA/RPA unrelaxed density, or a CI
root). With fixed orbitals and fixed D_0, D_exc this is a one-parameter fit: d chi2/dp = tr(P (D_exc - D_0)), no
eigenproblem, a 1-D minimisation per lambda (or no lambda at all: p is a crystallographic occupancy, fitted with the
scale). It is not the same machinery: it uses the coupling (criterion and P) but no CI solve. Letting the excited
state relax with the data (TDA amplitudes under the perturbation) would be the CI-weight machinery applied to the
CIS space, with the response kernel left fixed.

## 6. CASSCF-XCW

Relaxing the orbitals too adds the orbital gradient of L: the generalised Fock matrix of the CI RDMs (g, G) plus the
XCW term lambda (C^T P C)_pq g_qp, exactly the SCF's model term in the active/inactive rotations. The CIResult of
Phase 1 already exposes g and G and the rotation U to the canonical orbitals, which is what a two-step (CI, orbital
rotation) or a quasi-Newton CASSCF needs; the XCW-specific part is only P in the gradient and dP in the Hessian, both
provided by SCF_coupling today.

## 7. What was not done

- No CI_XCW_solver class, no synthetic F^2 data, no weights-vs-lambda table.
- The restricted-D normalisation of section 2 is inferred from reading XCW_solver.cpp, not tested.
