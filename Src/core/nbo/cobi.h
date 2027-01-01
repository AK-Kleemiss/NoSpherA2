#pragma once
#include "convenience.h"
#include "cobi_options.h"
#include <filesystem>

class WFN;

//Crystal orbital bond index, Mueller, Ertural, Hempelmann & Dronskowski, J. Phys. Chem. C 125 (2021) 7959, for a molecule:
//COBI_mn(E) = P_mn sum_j Re(c*_mj c_nj) delta(E - e_j) in an orthonormal local basis, and over z centres
//COBI(z)(E) = 1/2^(z-1) sum_p P_m... sum_j Re(c*_xj c_mj) delta(E - e_j), p the z! orders of the centres.
//Integrated to the HOMO it is ICOBI, for z = 2 the Wiberg-Mayer bond order. An open shell sums its spins:
//with P = 2 P_s the prefactor becomes 1 per spin.

struct CobiResult {
	CobiBasis basis = CobiBasis::IAO;
	std::string note;             //why it is not the basis asked for
	ivec atom, l;                 //of every basis function
	double weight = 2.0;          //2: one block holding half the closed-shell density, 1: alpha and beta
	std::vector<dMatrix2> P;      //per spin, occupations 0..1 on the diagonal
	std::vector<dMatrix2> C;      //(function, MO) per spin; empty for natural orbitals and for readers without coefficients
	std::vector<dMatrix2> H;      //Fock matrix per spin, hartree; empty unless the MOs are complete
	vec2 energy, occ;             //per spin and MO, hartree and 0..1
	vec charge;                   //Z (less an ECP's core) minus the population
	vec charge_w;                 //IAO only: d and f shells weighted by their occupation
};

CobiResult cobi_matrices(const WFN &wavy, CobiBasis basis = CobiBasis::IAO);
//Stops unless atoms are 2 to 9 different ones of nat
void check_cobi_centres(const ivec &atoms, int nat);
//ICOBI(z) of z >= 2 different atoms (0-based)
double icobi(const CobiResult &r, const ivec &atoms);
//Contribution of every MO as if it were occupied, per spin: the weights of the delta functions of COBI(z)(E)
vec2 cobi_orbitals(const CobiResult &r, const ivec &atoms);
//sum_mn P_mn H_mn in eV, m on a and n on b, of one spin or (-1) both, negative when bonding, as LOBSTER lists it: every pair once,
//so twice the sum over all pairs and the on-site terms add up to sum_j n_j e_j
double icohp(const CobiResult &r, int a, int b, int spin = -1);

//The table to out; <stem>.cobi_mo and <stem>.cobi_curve beside stem when the orbital energies are known
void cobi_report(const WFN &wavy, const CobiOptions &opt, const std::filesystem::path &stem, std::ostream &out);
