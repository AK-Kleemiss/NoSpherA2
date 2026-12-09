#pragma once
#include <occ/io/occ_input.h>
#include <occ/qm/cc/density.h>
#include <occ/qm/cc/ci.h>
#include <occ/qm/cc/tddft.h>
#include <occ/qm/wavefunction.h>
#include <iosfwd>
#include <string>

//the correlated densities (relaxed MP2, unrelaxed CCSD and CCSD(T) from the Lambda equations, local CCSD(T)) live in
//occ, occ/qm/cc/density.h; these names keep NoSpherA2's callers and tests
using CcsdDensityOptions = occ::qm::cc::CorrelatedDensityOptions;
using CcsdDensityResult = occ::qm::cc::CorrelatedDensity;

//occ's densities with NoSpherA2's log summary; occ's exceptions end the run through err_checkf
CcsdDensityResult ccsd_natural_orbitals(const occ::qm::Wavefunction &scf, const CcsdDensityOptions &opts, std::ostream &log);
CcsdDensityResult local_ccsd_natural_orbitals(const occ::qm::Wavefunction &scf, const CcsdDensityOptions &opts, std::ostream &log);
CcsdDensityResult mp2_natural_orbitals(const occ::qm::Wavefunction &scf, const CcsdDensityOptions &opts, std::ostream &log);
//unrelaxed MP3 (order 3) or MP4 (order 4, MP4(SDQ) unless opts.triples), as ORCA's AutoCI
CcsdDensityResult mpn_natural_orbitals(const occ::qm::Wavefunction &scf, int order, const CcsdDensityOptions &opts, std::ostream &log);

//-occ with method = "mp2", "mp3", "mp4(sdq)", "mp4", "ccsd" or "ccsd(t)": occ's RHF, then the density; ccsd_* keys of the toml's [scf] table
CcsdDensityResult ccsd_density_from_occ_input(const std::string &toml_path, occ::io::OccInput config, std::ostream &log);

//-occ with method = "casci" or "fci": occ's RHF, then the determinant CI of occ/qm/cc/ci.h; ci_* keys of [scf]. Writes
//<toml stem>.molden (the natural orbitals) and <toml stem>.ci_rdm2 beside the toml, which load_ci_rdm2 reads, so a
//later -fba or -eli_family on the molden gets the exact DI/lambda and ELIA
occ::qm::cc::CIResult ci_from_occ_input(const std::string &toml_path, occ::io::OccInput config, std::ostream &log);

//-occ with method = "cis", "tda", "tdhf" or "tddft": the closed-shell SCF of td_functional (hf by default; cis and tdhf
//always hf), then occ's linear response (occ/qm/cc/tddft.h, TDA for cis/tda, RPA otherwise); td_roots, td_root,
//td_triplet in [scf]. The natural orbitals of td_root's unrelaxed density are the -occ wavefunction
occ::qm::cc::TDResult td_from_occ_input(const std::string &toml_path, occ::io::OccInput config, std::ostream &log);

//every -occ toml goes through here: MP2, MP3, MP4, CCSD, CCSD(T), CASCI, FCI and the excited states give their natural
//orbitals, anything else is occ's SCF
occ::qm::Wavefunction wavefunction_from_occ_input(const std::string &toml_path, const occ::io::OccInput &config, std::ostream &log);
