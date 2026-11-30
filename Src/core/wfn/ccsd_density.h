#pragma once
#include <filesystem>
#include <iosfwd>

class WFN;

//-occ <file.toml> and the .toml parts of -cmtc: the [scf] table of an occ input run as a DUSK SCF over a basis of
//BasisSetLibrary; memory_mb is DUSK's budget, the iterations go to scf_log. mp2 (relaxed) and ccsd (unrelaxed) give the
//natural orbitals of their density on an exact-integral HF reference; other correlated methods are refused.
WFN wavefunction_from_toml(const std::filesystem::path& toml, const double memory_mb, const std::filesystem::path& scf_log, std::ostream& log);
