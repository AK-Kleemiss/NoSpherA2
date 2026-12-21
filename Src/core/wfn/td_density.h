#pragma once
#include "convenience.h"

class WFN;

//An excitation beside the natural orbitals of its density (<stem>.td_dens next to <stem>.molden, written by -occ with
//method cis, tda, tdhf or tddft): the AO transition density T (rho_0n = sum T_mn chi_m chi_n, mu = tr(T r)), the
//spin-summed difference density dD and the ground-state density D0, total densities, all in DUSK's (bite's) AO order of
//the run's basis, and C, the natural orbitals of the molden in that order (the alpha ones of an open shell, Cb the beta ones,
//empty for a closed shell), occ their occupations as the molden lists them; mo() carries a matrix to C. Row-major
struct TdDensity
{
	int root = 0;
	double omega = 0.0;
	d3 mu{ 0.0, 0.0, 0.0 };
	dMatrix2 C, T, dD, D0, Cb;
	vec occ;
	std::filesystem::path source;
	//M over the molden's orbitals: C^-1 M_AO C^-T, rho(r) = sum M_pq phi_p phi_q
	dMatrix2 mo(const dMatrix2& M_ao) const;
};

bool write_td_density(const std::filesystem::path& path, const TdDensity& t);
//<stem>.td_dens beside wave.get_path(); false, with the reason on log, when it is missing, belongs to another orbital
//count or other occupations, or D0 + dD is not the density of its natural orbitals and occupations (1e-6)
bool load_td_density(const WFN& wave, TdDensity& t, std::ostream& log);
//sum M_pq phi_p(r) phi_q(r) over the wavefunction's MOs, M from TdDensity::mo
double td_density_at(const WFN& wave, const dMatrix2& M_mo, const d3& p);
