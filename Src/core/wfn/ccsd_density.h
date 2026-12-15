#pragma once
#include <filesystem>
#include <iosfwd>

class WFN;

//-occ <file.toml> and the .toml parts of -cmtc: the [scf] table of an occ input run as a DUSK SCF over a basis of
//BasisSetLibrary; memory_mb is DUSK's budget, the iterations go to scf_log. mp2 (relaxed), mp3, mp4(sdq), mp4, ccsd and
//ccsd(t) give the natural orbitals of their density on an exact-integral HF reference. casci/fci (dusk/ci.hpp, ci_* keys)
//write <toml stem>.molden and <toml stem>.ci_rdm2 beside the toml, which load_ci_rdm2 reads; cis/tda/tdhf/tddft
//(dusk/tddft.hpp, td_* keys) write <toml stem>.molden and <toml stem>.td_dens; both return the natural orbitals.
WFN wavefunction_from_toml(const std::filesystem::path& toml, const double memory_mb, const std::filesystem::path& scf_log, std::ostream& log);
