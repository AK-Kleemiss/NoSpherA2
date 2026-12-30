#pragma once
#include "convenience.h"
#include <dusk/input.hpp>
#include <dusk/scf.hpp>

class BasisSet;
class WFN;

//The shells of set for the elements Z, as dusk::Input takes them: per element in the set's order, coefficients of
//normalised primitives; dusk scales every contracted spherical function to unit norm (Normalization::Unit)
dusk::BasisInput dusk_basis(const BasisSet& set, const ivec& Z);
//the orbital basis called name: the library's set of exactly that name, else DUSK's file (or the given .gbs file). Never the library's
//guess, which takes def2-svpd for def2-svpd-rifit
dusk::BasisInput dusk_orbital_basis(const std::string& name, const ivec& Z, std::ostream& log);
//Atoms (Z, bohr), charge, multiplicity and the orbital basis of an SCF; options, aux basis and terms are the caller's
dusk::Input dusk_input(const ivec& Z, const std::vector<d3>& pos, const int charge, const int mult, const BasisSet& orbital);
//The basis dusk runs on for in: spherical, Normalization::Unit, atom by atom, m = -l..l, p as y z x
bite::Basis dusk_bite_basis(const dusk::Input& in);
//The fitting set `name` for the atoms Z at pos: a copy, since the library's set is shared and AutoAux adds the elements it lacks (U in def2-universal-jkfit)
std::shared_ptr<BasisSet> fitting_set(const std::string& name, const ivec& Z, const std::vector<d3>& pos, const BasisSet& orbital);
//What the two-electron integrals of in need in memory or on disk, the -mem that takes and the rough time of a Fock build for every way
//to keep them, then the way this run takes. df: the name of in's aux_basis, empty without one. The times come from a short pilot
//build on this machine, so constants::hide_timings (-no_date) leaves the table out
void integral_cost_table(const dusk::Input& in, const std::string& df, const BasisSet& orbital, const bool xcw, std::ostream& log);
//The orbitals of r on the atoms and basis of in as a WFN of origin XCW_fit: primitives, MOs (occupied and virtual), DM,
//the spherical coefficients (MO_sph) and the energy without the perturbation; occupations per spin and MO replace the aufbau
//ones (natural orbitals of a correlated density)
WFN wfn_from_dusk(const dusk::Result& r, const dusk::Input& in, const std::array<vec, 2>* occupations = nullptr);
//The orbitals of an fchk with pure shells (Gaussian's order, bite's phases) in basis order, for
//SCF::set_guess; the fchk's shells must be those of basis
dusk::Wavefunction dusk_guess_from_fchk(const std::filesystem::path& fchk, const bite::Basis& basis);
//True when fchk exists and has the pure shells of basis, these atoms and electron counts and complete orbitals: dusk_guess_from_fchk
//then reads it without an error
bool fchk_fits_guess(const std::filesystem::path& fchk, const bite::Basis& basis, const int nalpha, const int nbeta, const ivec& atomic_numbers);
//The orbitals of w as a formatted checkpoint with pure shells in Gaussian's order and bite's phases, what
//dusk_guess_from_fchk reads back, D (total density, bite order) as its SCF density; needs w.nmo == w.nbf
void write_pure_fchk(const std::filesystem::path& file, const dusk::Input& in, const dusk::Wavefunction& w, const dusk::Matrix& D, const double E);
