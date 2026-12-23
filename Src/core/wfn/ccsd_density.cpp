#include "pch.h"
#include "ccsd_density.h"
#include "convenience.h"
#include "ci_rdm2.h"
#include "td_density.h"

#include <occ/core/util.h>
#include <occ/dft/fxc.h>
#include <occ/driver/method_parser.h>
#include <occ/main/occ_scf.h>
#include <toml++/toml.hpp>

#include <algorithm>
#include <iomanip>
#include <ostream>
#include <stdexcept>

namespace
{
	//occ throws on bad input or non-convergence; NoSpherA2 ends the run through err_checkf
	template <typename F>
	CcsdDensityResult guarded(F &&f, std::ostream &log)
	{
		try
		{
			return f();
		}
		catch (const std::exception &e)
		{
			err_checkf(false, e.what(), log);
		}
		return {};
	}

	std::string integrals_label(const CcsdDensityResult &r)
	{
		return r.backend == "exact" ? std::string("exact integrals") : "DF integrals, " + r.aux_basis;
	}

	void occupations_summary(const CcsdDensityResult &r, std::ostream &log)
	{
		const int nmo = static_cast<int>(r.occupations.size());
		for (int k = 0; k < std::min(nmo, 8); k++) log << " " << std::setprecision(6) << r.occupations(k);
		log << (nmo > 8 ? " ..." : "") << "\n  sum of occupations: " << std::setprecision(8) << r.occupations.sum()
			<< ", smallest " << std::scientific << std::setprecision(3) << r.occupations(nmo - 1) << std::defaultfloat << std::endl;
	}

	//occ's method parser has no MPn kinds: "mp3" -> 3, "mp4(sdq)" -> 4, "mp4" / "mp4(sdtq)" -> 4 with triples, else 0
	int mpn_order(const std::string &method, bool &triples)
	{
		const std::string m = occ::util::to_lower_copy(method);
		triples = m == "mp4" || m == "mp4(sdtq)";
		if (m == "mp3") return 3;
		return triples || m == "mp4(sdq)" ? 4 : 0;
	}
}

CcsdDensityResult ccsd_natural_orbitals(const occ::qm::Wavefunction &scf, const CcsdDensityOptions &opts, std::ostream &log)
{
	const CcsdDensityResult r = guarded([&] { return occ::qm::cc::ccsd_density(scf, opts); }, log);
	log << "\n" << (opts.triples ? "CCSD(T)" : "CCSD") << " density (unrelaxed, Lambda equations), " << integrals_label(r) << "\n"
		<< "  correlated: " << r.n_occ << " occupied, " << r.n_vir << " virtual; frozen core: " << r.n_frozen << " orbitals\n"
		<< std::fixed << std::setprecision(10) << "  E(CCSD correlation) = " << r.e_corr << "  (" << r.cc_iterations << " iterations)\n";
	if (opts.triples) log << "  E(T) = " << r.e_triples << "\n";
	log << "  Lambda equations converged in " << r.lambda_iterations << " iterations\n"
		<< std::setprecision(6) << "  |t1| = " << r.t1_norm << "  |t2| = " << r.t2_norm << "  |l1| = " << r.l1_norm << "  |l2| = " << r.l2_norm << "\n"
		<< "  natural occupations:";
	occupations_summary(r, log);
	return r;
}

CcsdDensityResult mp2_natural_orbitals(const occ::qm::Wavefunction &scf, const CcsdDensityOptions &opts, std::ostream &log)
{
	const CcsdDensityResult r = guarded([&] { return occ::qm::cc::mp2_relaxed_density(scf, opts); }, log);
	log << "\nMP2 density (relaxed, Z-vector), " << integrals_label(r) << "\n"
		<< "  correlated: " << r.n_occ << " occupied, " << r.n_vir << " virtual; frozen core: " << r.n_frozen << " orbitals\n"
		<< std::fixed << std::setprecision(10) << "  E(MP2 correlation) = " << r.e_corr << "\n"
		<< "  Z-vector equations converged in " << r.lambda_iterations << " iterations\n" << "  natural occupations:";
	occupations_summary(r, log);
	return r;
}

CcsdDensityResult mpn_natural_orbitals(const occ::qm::Wavefunction &scf, const int order, const CcsdDensityOptions &opts, std::ostream &log)
{
	const CcsdDensityResult r = guarded([&] { return occ::qm::cc::mpn_density(scf, order, opts); }, log);
	log << "\n" << r.natural.method << " density (unrelaxed, MPn Lagrangian as ORCA's AutoCI), " << integrals_label(r) << "\n"
		<< "  correlated: " << r.n_occ << " occupied, " << r.n_vir << " virtual; frozen core: " << r.n_frozen << " orbitals\n"
		<< std::fixed << std::setprecision(10) << "  E(" << r.natural.method << " correlation) = " << r.e_corr << "\n";
	if (order == 4 && opts.triples) log << "  E4(T) = " << r.e_triples << "\n";
	log << "  natural occupations:";
	occupations_summary(r, log);
	return r;
}

CcsdDensityResult local_ccsd_natural_orbitals(const occ::qm::Wavefunction &scf, const CcsdDensityOptions &opts, std::ostream &log)
{
	const CcsdDensityResult r = guarded([&] { return occ::qm::cc::local_ccsd_density(scf, opts); }, log);
	log << "\n" << (opts.triples ? "local CCSD(T)" : "local CCSD") << " density (cluster-in-molecule, unrelaxed Lambda densities), "
		<< (r.backend == "df" ? "DF integrals, " + r.aux_basis : std::string("exact integrals")) << "\n"
		<< "  " << r.n_lmo << " Pipek-Mezey LMOs, frozen core: " << r.n_frozen << " orbitals; candidate radius " << opts.cluster_radius
		<< " A, domain threshold " << opts.domain_threshold << ", pair threshold " << opts.pair_threshold << " Eh, LNO threshold " << opts.lno_threshold << "\n"
		<< "  candidates " << std::fixed << std::setprecision(1) << r.mean_candidates << " LMOs, PAO domains " << r.mean_domain << " virtuals on average\n"
		<< "  " << r.n_clusters << " clusters: occupied " << r.mean_cluster_occ << " on average (max " << r.max_cluster_occ << "), virtual "
		<< r.mean_cluster_vir << " (max " << r.max_cluster_vir << ")\n"
		<< std::setprecision(10) << "  E(CCSD correlation, sum over clusters) = " << r.e_corr << "\n"
		<< "  natural occupations:";
	occupations_summary(r, log);
	return r;
}

CcsdDensityResult ccsd_density_from_occ_input(const std::string &toml_path, occ::io::OccInput config, std::ostream &log)
{
	const auto spec = occ::driver::parse_method_string(config.method.name);
	const bool mp2 = spec.kind == occ::driver::MethodKind::MP2;
	bool mpn_triples = false;
	const int mpn = mpn_order(config.method.name, mpn_triples);
	err_checkf(mp2 || mpn || spec.kind == occ::driver::MethodKind::CCSD || spec.kind == occ::driver::MethodKind::CCSD_T,
		"Method '" + config.method.name + "' has no density here; MP2, MP3, MP4(SDQ), MP4, CCSD and CCSD(T) do (method = \"mp2\", \"mp3\", \"mp4(sdq)\", \"mp4\", \"ccsd\" or \"ccsd(t)\")", log);
	err_checkf(!mp2 || occ::util::to_lower_copy(config.method.mp2_spin_scaling) == "none",
		"SCS/SOS-MP2 has no density here (mp2_spin_scaling = \"" + config.method.mp2_spin_scaling + "\"); the plain MP2 density is the relaxed one", log);
	const auto input = toml::parse_file(toml_path);  //the view below points into it, so it must outlive the reads
	const auto scf_table = input["scf"];
	CcsdDensityOptions opts;
	opts.triples = spec.kind == occ::driver::MethodKind::CCSD_T || mpn_triples;
	if (mp2 && config.method.mp2_backend != "auto") opts.backend = config.method.mp2_backend;
	if (!spec.backend.empty()) opts.backend = spec.backend;  //"df-ccsd", as occ reads it
	opts.n_frozen = scf_table["ccsd_frozen_core"].value_or(opts.n_frozen);
	opts.backend = scf_table["ccsd_backend"].value_or(opts.backend);
	opts.max_memory_gb = scf_table["ccsd_max_memory_gb"].value_or(opts.max_memory_gb);
	opts.tol = scf_table["ccsd_tol"].value_or(opts.tol);
	opts.aux_basis = config.basis.ri_basis;
	const bool local = scf_table["ccsd_local"].value_or(false);
	opts.cluster_radius = scf_table["ccsd_cluster_radius"].value_or(opts.cluster_radius);
	opts.domain_threshold = scf_table["ccsd_domain_threshold"].value_or(opts.domain_threshold);
	opts.pair_threshold = scf_table["ccsd_pair_threshold"].value_or(opts.pair_threshold);
	opts.lno_threshold = scf_table["ccsd_lno_threshold"].value_or(opts.lno_threshold);
	config.method.name = "rhf";
	//exact CCSD on an exact-J/K reference, as ORCA's NoRI
	const std::string backend = occ::util::to_lower_copy(opts.backend);
	if (backend != "df" && backend != "ri") config.method.ri_policy = occ::io::RIPolicy::None;
	err_checkf(!(mp2 || mpn) || !local, "ccsd_local applies to CCSD and CCSD(T), not to MP2, MP3 or MP4", log);
	const occ::qm::Wavefunction scf = occ::main::run_scf_external(config, false);
	if (mp2) return mp2_natural_orbitals(scf, opts, log);
	if (mpn) return mpn_natural_orbitals(scf, mpn, opts, log);
	return local ? local_ccsd_natural_orbitals(scf, opts, log) : ccsd_natural_orbitals(scf, opts, log);
}

occ::qm::cc::CIResult ci_from_occ_input(const std::string &toml_path, occ::io::OccInput config, std::ostream &log)
{
	const std::string method = occ::util::to_lower_copy(config.method.name);
	const auto input = toml::parse_file(toml_path);
	const auto t = input["scf"];
	occ::qm::cc::CIOptions o;
	o.n_active = t["ci_active_orbitals"].value_or(o.n_active);
	o.n_active_electrons = t["ci_active_electrons"].value_or(o.n_active_electrons);
	o.n_internal = t["ci_internal"].value_or(o.n_internal);
	o.nroots = t["ci_roots"].value_or(o.nroots);
	o.root = t["ci_root"].value_or(o.root);
	o.multiplicity = t["ci_multiplicity"].value_or(o.multiplicity);
	o.tol = t["ci_tol"].value_or(o.tol);
	o.max_memory_mb = t["ci_max_memory_mb"].value_or(static_cast<int64_t>(o.max_memory_mb));
	if (method == "fci") {
		o.n_internal = 0;
		o.n_active = 0;
		o.n_active_electrons = -1;
	}
	else
		err_checkf(o.n_active > 0 && o.n_active_electrons >= 0, "method = \"casci\" needs ci_active_orbitals and ci_active_electrons in [scf]", log);
	err_checkf(config.electronic.multiplicity == 1 && config.electronic.spinorbital_kind == occ::qm::SpinorbitalKind::Restricted,
		"CASCI/FCI needs a closed-shell RHF reference (multiplicity = 1, not unrestricted); ci_multiplicity sets the states'", log);
	config.method.name = "rhf";
	config.method.ri_policy = occ::io::RIPolicy::None;
	const occ::qm::Wavefunction scf = occ::main::run_scf_external(config, false);
	occ::qm::cc::CIResult r;
	try { r = occ::qm::cc::casci(scf, o); }
	catch (const std::exception &e) { err_checkf(false, e.what(), log); }
	log << "\n" << (method == "fci" ? "FCI" : "CASCI") << "(" << r.n_alpha + r.n_beta << "," << r.n_active << ") above " << r.n_internal
		<< " internal orbitals, " << r.alpha_strings.size() * r.beta_strings.size() << " determinants, " << r.iterations << " Davidson iterations\n";
	for (size_t k = 0; k < r.roots.size(); k++)
		log << "  root " << k << ": E = " << std::fixed << std::setprecision(10) << r.roots[k].energy << " Eh, <S^2> = " << std::setprecision(6) << r.roots[k].s2
			<< (static_cast<int>(k) == r.root ? "  (density)" : "") << "\n";
	log << "  active natural occupations:";
	for (int k = 0; k < r.n_active; k++) log << " " << std::setprecision(6) << r.occupations(r.n_internal + k);
	log << "\n";
	//the natural orbitals and the selected root's 2-RDM beside the toml, for -fba / -eli_family on the molden
	std::filesystem::path base(toml_path);
	base.replace_extension("");
	const std::filesystem::path molden = base.string() + ".molden", side = base.string() + ".ci_rdm2";
	occ::qm::Wavefunction(r.natural).save(molden.string());
	CiRdm2 c;
	const occ::qm::cc::CIRoot &sel = r.roots[r.root];
	c.first = r.n_internal;
	c.n = r.n_active;
	c.g1[0].assign(sel.g1a.data(), sel.g1a.data() + sel.g1a.size());
	c.g1[1].assign(sel.g1b.data(), sel.g1b.data() + sel.g1b.size());
	c.G.assign(sel.G.data(), sel.G.data() + sel.G.size());
	c.Gab.assign(sel.Gab.data(), sel.Gab.data() + sel.Gab.size());
	err_checkf(write_ci_rdm2(side, c), "could not write " + side.string(), log);
	CiDets ds;
	ds.first = r.n_internal;
	for (int a = 0; a < r.U.rows(); a++)
		for (int b = 0; b < r.U.cols(); b++) ds.U.push_back(r.U(a, b));
	for (size_t a = 0; a < r.alpha_strings.size(); a++)
		for (size_t b = 0; b < r.beta_strings.size(); b++) {
			const double x = sel.c(a * r.beta_strings.size() + b);
			if (std::abs(x) < 1e-6) continue;
			//occ creates all alphas before the betas, ORCA orbital by orbital: each alpha passes the betas below it
			std::string s(r.n_active, '0');
			int swaps = 0, below = 0;
			for (int o = 0; o < r.n_active; o++) {
				const bool up = r.alpha_strings[a] >> o & 1, down = r.beta_strings[b] >> o & 1;
				s[o] = up && down ? '2' : up ? 'u' : down ? 'd' : '0';
				if (up) swaps += below;
				below += down;
			}
			ds.dets.emplace_back(s, swaps & 1 ? -x : x);
		}
	const std::filesystem::path det_file = base.string() + ".ci_dets";
	err_checkf(write_ci_dets(det_file, ds), "could not write " + det_file.string(), log);
	log << "  natural orbitals in " << molden.filename().string() << ", the 2-RDM in " << side.filename().string() << ", the determinants in "
		<< det_file.filename().string() << "\n";
	return r;
}

occ::qm::cc::TDResult td_from_occ_input(const std::string &toml_path, occ::io::OccInput config, std::ostream &log)
{
	const std::string method = occ::util::to_lower_copy(config.method.name);
	const auto input = toml::parse_file(toml_path);
	const auto t = input["scf"];
	occ::qm::cc::TDOptions o;
	o.nroots = t["td_roots"].value_or(o.nroots);
	o.root = t["td_root"].value_or(o.root);
	o.triplet = t["td_triplet"].value_or(o.triplet);
	o.solver = occ::util::to_lower_copy(t["td_solver"].value_or(o.solver));
	err_checkf(o.solver == "auto" || o.solver == "dense" || o.solver == "davidson", "td_solver must be auto, dense or davidson", log);
	o.tda = method == "cis" || method == "tda";
	const bool relaxed = t["td_relaxed"].value_or(false);
	err_checkf(!relaxed || !o.triplet, "td_relaxed needs a singlet root (td_triplet = false)", log);
	const std::string func = method == "cis" || method == "tdhf" ? "hf" : occ::util::to_lower_copy(t["td_functional"].value_or(std::string("hf")));
	err_checkf(config.electronic.multiplicity == 1 && config.electronic.spinorbital_kind == occ::qm::SpinorbitalKind::Restricted,
		"CIS/TDA/TD-DFT needs a closed-shell reference (multiplicity = 1, not unrestricted)", log);
	config.method.name = func == "hf" ? "rhf" : func;
	config.method.ri_policy = occ::io::RIPolicy::None;
	const occ::qm::Wavefunction scf = occ::main::run_scf_external(config, false);
	occ::qm::cc::TDResult r;
	occ::qm::cc::TDKernel kernel;
	occ::Mat dD;
	int z_it = 0;
	try {
		kernel = occ::dft::td_kernel(func, scf.basis, config.method.dft_grid);
		kernel.jfit = t["td_jfit"].value_or(std::string());
		kernel.eri_store_mb = static_cast<size_t>(t["td_eri_store_mb"].value_or(static_cast<int64_t>(kernel.eri_store_mb)));
		r = occ::qm::cc::tddft(scf, kernel, o);
		dD = relaxed ? occ::qm::cc::td_relaxed_difference_density(scf, kernel, r.roots[r.root], 1e-9, &z_it)
			: occ::Mat(scf.mo.C * occ::qm::cc::td_difference_density(r.roots[r.root], r.n_occ, r.n_occ + r.n_vir) * scf.mo.C.transpose());
	}
	catch (const std::exception &e) { err_checkf(false, e.what(), log); }
	const occ::Mat Co = scf.mo.C.leftCols(r.n_occ), Cv = scf.mo.C.rightCols(r.n_vir), D0 = 2.0 * Co * Co.transpose();
	//the relaxed density's natural orbitals: C^T S (D0 + dD) S C in the orthonormal MOs
	if (relaxed) {
		const occ::Mat SC = occ::qm::HartreeFock(scf.basis).compute_overlap_matrix() * scf.mo.C;
		Eigen::SelfAdjointEigenSolver<occ::Mat> nat(SC.transpose() * (D0 + dD) * SC);
		r.occupations = nat.eigenvalues().reverse();
		r.natural.mo.C = scf.mo.C * nat.eigenvectors().rowwise().reverse();
		r.natural.mo.occupation = 0.5 * r.occupations;
		r.natural.mo.D = 0.5 * r.natural.mo.C * r.occupations.asDiagonal() * r.natural.mo.C.transpose();
	}
	log << "\n" << (o.tda ? "TDA" : "RPA") << " " << (o.triplet ? "triplet" : "singlet") << " excitations of " << func << " (" << r.n_occ << " x " << r.n_vir << " pairs, " << r.solver;
	if (r.solver == "davidson") log << ": " << r.info.iterations << " iterations, " << r.info.products << " products";
	log << "):\n";
	for (size_t k = 0; k < r.roots.size(); k++)
		log << "  root " << k << ": " << std::fixed << std::setprecision(8) << r.roots[k].omega << " Eh = " << std::setprecision(4) << r.roots[k].omega * 27.211386245988
			<< " eV, f = " << std::setprecision(6) << r.roots[k].f << (static_cast<int>(k) == r.root ? "  (density)" : "") << "\n";
	log << "  " << (relaxed ? "relaxed (Z-vector, " + std::to_string(z_it) + " CG iterations)" : std::string("unrelaxed")) << " density of root " << r.root << ", natural occupations either side of the ground state's gap: " << std::setprecision(6) << r.occupations(r.n_occ - 1) << " " << r.occupations(r.n_occ) << "\n";
	//the natural orbitals and the root's transition and difference densities beside the toml
	std::filesystem::path base(toml_path);
	base.replace_extension("");
	const std::filesystem::path molden = base.string() + ".molden", side = base.string() + ".td_dens";
	occ::qm::Wavefunction(r.natural).save(molden.string());
	const occ::qm::cc::TDRoot &sel = r.roots[r.root];
	TdDensity td;
	td.root = r.root;
	td.omega = sel.omega;
	td.mu = { sel.mu(0), sel.mu(1), sel.mu(2) };
	td.C = r.natural.mo.C;
	td.T = o.triplet ? occ::Mat::Zero(Co.rows(), Co.rows()) : occ::qm::cc::td_transition_density(sel, Co, Cv);
	td.dD = dD;
	td.D0 = D0;
	err_checkf(write_td_density(side, td), "could not write " + side.string(), log);
	log << "  natural orbitals in " << molden.filename().string() << ", the transition and difference densities in " << side.filename().string() << "\n";
	return r;
}

occ::qm::Wavefunction wavefunction_from_occ_input(const std::string &toml_path, const occ::io::OccInput &config, std::ostream &log)
{
	const std::string method = occ::util::to_lower_copy(config.method.name);
	if (method == "casci" || method == "fci")
		return ci_from_occ_input(toml_path, config, log).natural;
	if (method == "cis" || method == "tda" || method == "tdhf" || method == "tddft")
		return td_from_occ_input(toml_path, config, log).natural;
	const auto kind = occ::driver::parse_method_string(config.method.name).kind;
	bool mpn_triples = false;
	if (kind != occ::driver::MethodKind::MP2 && kind != occ::driver::MethodKind::CCSD && kind != occ::driver::MethodKind::CCSD_T &&
		!mpn_order(config.method.name, mpn_triples))
		return occ::main::run_scf_external(config, true);
	return ccsd_density_from_occ_input(toml_path, config, log).natural;
}
