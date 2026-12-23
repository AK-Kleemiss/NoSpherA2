#include "pch.h"
#include "basis_set.h"
#include "convenience.h"
#include "libCintMain.h"
#include <occ/gto/io/json_basis.h>

std::shared_ptr<std::array<std::vector<primitive>, 118>> BasisSet::get_data() {
	if (_convertedData[0].size() == 0) {
		for (int i = 0; i < 118; i++) {
			_convertedData[i].resize(_elementCounts[i]);
			int prim_offset = _elementOffsets[i];
			for (int j = 0; j < _elementCounts[i]; j++) {
				_convertedData[i][j] = primitive(_primitives[j + prim_offset]);
			}
		}
	}
	return std::make_shared<std::array<std::vector<primitive>, 118>>(_convertedData);
};

const std::span<const SimplePrimitive> BasisSet::operator[](const int& element) const {
	err_checkf(_elementCounts[element] != 0, "Basis set " + _name + " has no functions for " + constants::atnr2letter(element + 1) + "!", std::cout);
	return { _primitives + _elementOffsets[element], static_cast<std::size_t>(_elementCounts[element]) };
}

constexpr std::array<int, 118> compute_prefix_sum(const std::array<int, 118>& counts) {
	std::array<int, 118> offsets{};
	int sum = 0;
	for (int i = 0; i < 118; ++i) {
		offsets[i] = (counts[i] == 0) ? -1 : sum;
		sum += counts[i];
	}
	return offsets;
}
//Look through all primitives in the main basisset and see if they are defined in the other basis set, if so, add them to this basis set
void BasisSet::operator+=(const BasisSet& other) {
	_name += "_plus_" + other._name;
	std::vector<SimplePrimitive> new_primitives;
	for (int elem = 0; elem < 118; elem++) {
		//If this basis set has primitives for this element, add them
		int count_this = _elementCounts[elem];
		if (count_this != 0) {
			new_primitives.insert(new_primitives.end(), _primitives + _elementOffsets[elem], _primitives + _elementOffsets[elem] + count_this);
			continue;
		}

		//If not, look if the other basis set has primitives for this element, if so, add them
		int count_other = other._elementCounts[elem];
		if (count_other != 0) {
			new_primitives.insert(new_primitives.end(), other._primitives + other._elementOffsets[elem], other._primitives + other._elementOffsets[elem] + count_other);
			_elementCounts[elem] = count_other;
			continue;
		}
	}
	_ownedPrimitives = new_primitives;
	_primitiveCount = static_cast<uint32_t>(_ownedPrimitives.size());
	_elementOffsets = compute_prefix_sum(_elementCounts);
	_primitives = _ownedPrimitives.data();
}


void BasisSet::write_occ_json(const std::filesystem::path& path, const ivec& atomic_numbers) const {
	std::ofstream f(path);
	err_checkf(f.is_open(), "Cannot write " + path.string(), std::cout);
	f << std::setprecision(17) << "{\"elements\":{";
	for (int i = 0; i < static_cast<int>(atomic_numbers.size()); i++) {
		const std::span<const SimplePrimitive> primitives = this->operator[](atomic_numbers[i] - 1);
		f << (i ? ",\"" : "\"") << atomic_numbers[i] << "\":{\"electron_shells\":[";
		int p = 0;
		for (int shell_nr = 0; shell_nr <= primitives.back().shell; shell_nr++) {
			f << (shell_nr ? ",{" : "{") << "\"function_type\":\"gto\",\"angular_momentum\":[" << primitives[p].type << "],\"exponents\":[";
			const int p0 = p;
			for (; p < static_cast<int>(primitives.size()) && primitives[p].shell == shell_nr; p++)
				f << (p > p0 ? "," : "") << primitives[p].exp;
			f << "],\"coefficients\":[[";
			for (int q = p0; q < p; q++)
				f << (q > p0 ? "," : "") << primitives[q].coefficient;
			f << "]]}";
		}
		f << "]}";
	}
	f << "}}" << std::endl;
}

occ::qm::AOBasis BasisSet::to_AOBasis(const std::vector<occ::core::Atom>& atoms) const {
	err_checkf(_primitiveCount != 0, "No basis data available in BasisSet Object, please load something first!", std::cout);
	std::vector<occ::gto::Shell> shells;
	std::vector<occ::gto::Shell> ecp_shells;

	ivec ecp_electrons(atoms.size(), 0);
	//int nsh_ecp = 0;
	for (size_t a = 0; a < atoms.size(); ++a) {
		std::array<double, 3> origin = { atoms[a].x, atoms[a].y, atoms[a].z };
		const std::size_t Z = atoms[a].atomic_number - 1;
		const std::span<const SimplePrimitive> primitives = this->operator[](Z);
		int primitive_idx = 0;
		for (int shell_nr = 0; shell_nr <= primitives.back().shell; shell_nr++) {
			int l = primitives[primitive_idx].type;
			vec exponents;
			vec coefficients;
			while (primitive_idx < primitives.size() && shell_nr == primitives[primitive_idx].shell) {
				exponents.push_back(primitives[primitive_idx].exp);
				coefficients.push_back(primitives[primitive_idx].coefficient);
				primitive_idx++;
			}

			occ::gto::Shell shell(l, exponents, { coefficients }, origin);
			shell.kind = occ::gto::Shell::Kind::Spherical;
			shell.incorporate_shell_norm();
			shells.push_back(shell);
			//shells.emplace_back(l, exponents, vec2(1,coefficients), origin);
			//shells.back().kind = occ::gto::Shell::Kind::Spherical;
			//shells.back().incorporate_shell_norm();
		}
		// TODO: Handle ECPs if needed, currently not supported
		//if (element_basis.ecp_electrons > 0) {
		//    occ::log::debug("Setting ECPs on atom {}", a);
		//    if (element_basis.ecp_shells.size() < 1) {
		//        std::string errmsg =
		//            fmt::format("Element (z={}) in basis '{}' has ECP electrons but "
		//                "no defined ECP shells",
		//                Z, json_filepath);
		//        throw std::runtime_error(errmsg);
		//    }
		//    for (const auto& s : element_basis.ecp_shells) {
		//        // handle general contractions by splitting
		//        for (int i = 0; i < s.angular_momentum.size(); i++) {
		//            ecp_shells.push_back(Shell(s.angular_momentum[i], s.exponents,
		//                { s.coefficients[i] }, origin));
		//            const auto& n = s.r_exponents;
		//            auto& shell = ecp_shells[nsh_ecp];
		//            shell.ecp_r_exponents = Eigen::Map<const IVec>(n.data(), n.size());
		//            nsh_ecp++;
		//        }
		//    }
		//    ecp_electrons[a] = element_basis.ecp_electrons;
		//}
	}
	occ::qm::AOBasis result(atoms, shells, _name, ecp_shells);
	//result.set_ecp_electrons(ecp_electrons);
	return result;
}

//https://pyscf.org/_modules/pyscf/df/autoaux.html
//The AutoAux algorithm by ORCA
//JCTC, 13 (2016), 554
namespace auto_aux_constants {
	inline constexpr double BETA_SMALL = 1.8;
	// Index by total L (0..), fallback used if L exceeds size
	inline const vec BETA_BIG = { 1.8, 2.0, 2.2, 2.2, 2.2, 2.3, 3.0, 3.0, 3.0, 3.0 };
	// Cap factors for compact L (0..2*l_val)
	inline const vec F_LAUX = { 20, 7.0, 4.0, 4.0, 3.5, 2.5, 2.0, 2.0, 2.0, 2.0 };

	inline double gaussian_int(int n, double exp) {
		double n1 = (n + 1) * 0.5;
		return std::tgamma(n1) / (2.0 * pow(exp, n1));
	}
}

void BasisSet::gen_auto_aux(const WFN& orbital_wfn) {
	if (_ownedPrimitives.size() != 0) {
		std::cout << "Basis set already generated! Using this one!" << std::endl;
		return;
	}
	_name = "auto-aux-basis";

	ivec seen_elements;
	for (const atom& atm : orbital_wfn.get_atoms()) {
		const int Z = atm.get_charge();
		if (std::find(seen_elements.begin(), seen_elements.end(), Z) != seen_elements.end()) continue;
		if (!_auto_aux_elements.empty() && std::find(_auto_aux_elements.begin(), _auto_aux_elements.end(), Z) == _auto_aux_elements.end()) continue;
		err_checkf(atm.get_basis_set().size() != 0,
			"Can not generate auto-aux! Orbital Basis for Element: " + std::to_string(Z) + " is not defined!",
			std::cout);
		seen_elements.emplace_back(Z);

		gen_auto_aux_for_element(atm);

	}
	//SVD_prune_aux_basis(orbital_wfn);
}

/// Deduplicate candidates within tolerance on same atom
vec dedup_exponents(vec exps, double tol = 0.1) {
	std::sort(exps.begin(), exps.end(), std::greater<double>());
	vec out;
	for (double e : exps) {
		bool dup = false;
		for (double x : out) {
			if (std::abs(e - x) / std::max(e, x) < tol) {
				dup = true;
				break;
			}
		}
		if (!dup) out.push_back(e);
	}
	return out;
}

/// Pivoted Cholesky decomposition for selecting linearly independent functions
ivec pivoted_cholesky(dMatrix2& A, double threshold) {
	const int n = A.extent(0);
	ivec pivot_idx;
	vec diag(n);
	for (int i = 0; i < n; ++i) {
		diag[i] = A(i, i);
	}
	dMatrix2 L(n, n);
	ivec perm(n);
	std::iota(perm.begin(), perm.end(), 0);

	for (int k = 0; k < n; ++k) {
		int max_idx = k;
		double max_val = diag[k];
		for (int i = k + 1; i < n; ++i) {
			if (diag[i] > max_val) {
				max_val = diag[i];
				max_idx = i;
			}
		}

		if (max_val < threshold)
			break;

		if (max_idx != k) {
			std::swap(perm[k], perm[max_idx]);
			std::swap(diag[k], diag[max_idx]);
			for (int j = 0; j < k; ++j) {
				std::swap(L(k, j), L(max_idx, j));
			}
		}

		pivot_idx.push_back(perm[k]);
		L(k, k) = std::sqrt(max_val);

		for (int i = k + 1; i < n; ++i) {
			int orig_i = perm[i];
			int orig_k = perm[k];
			double sum = 0.0;
			for (int j = 0; j < k; ++j) {
				sum += L(i, j) * L(k, j);
			}
			L(i, k) = (A(orig_i, orig_k) - sum) / L(k, k);

			double diag_sum = 0.0;
			for (int j = 0; j <= k; ++j) {
				diag_sum += L(i, j) * L(i, j);
			}
			diag[i] = std::max(0.0, A(orig_i, orig_i) - diag_sum);
		}
	}

	return pivot_idx;
}

vec prune_element_candidates_for_L(
	int L,
	const vec& exponents,
	double threshold)
{
	if (exponents.empty()) return {};

	vec unique_exps = dedup_exponents(exponents, 0.1);
	const int n = static_cast<int>(unique_exps.size());
	if (n <= 1) return unique_exps;

	atom tmp_atom("H", {}, 1, 0.0, 0.0, 0.0, 1);
	for (int i = 0; i < unique_exps.size(); i++) {
		tmp_atom.push_back_basis_set(unique_exps[i], 1.0, L, i);
	}
	WFN tmp_wfn(e_origin::NOT_YET_DEFINED);
	tmp_wfn.push_back_atom(tmp_atom);

	Int_Params tmp_params(tmp_wfn);
	vec res;
	compute2C<Coulomb2C_SPH>(tmp_params, res);
	dMatrixRef2 V(res.data(), tmp_params.get_nao(), tmp_params.get_nao());

	const int funcs_per_shell = 2 * L + 1;
	dMatrix2 V_shell(n, n);

	for (int i = 0; i < n; ++i) {
		int i0 = i * funcs_per_shell;
		for (int j = 0; j < n; ++j) {
			int j0 = j * funcs_per_shell;
			double acc = 0.0;
			for (int m = 0; m < funcs_per_shell; ++m) {
				acc += V(i0 + m, j0 + m);
			}
			V_shell(i, j) = acc / funcs_per_shell;
		}
	}

	vec d(n);
	for (int i = 0; i < n; i++) {
		d[i] = V_shell(i, i);
	}

	for (int i = 0; i < n; ++i) {
		d[i] = std::sqrt(std::max(d[i], 1e-16));
	}
	for (int i = 0; i < n; ++i) {
		for (int j = 0; j < n; ++j) {
			V_shell(i, j) /= d[i] * d[j];
		}
	}

	auto keep = pivoted_cholesky(V_shell, threshold);

	vec pruned;
	pruned.reserve(keep.size());
	for (int idx : keep) {
		pruned.push_back(unique_exps[idx]);
	}

	std::sort(pruned.begin(), pruned.end(), std::greater<double>());
	return pruned;
}

void BasisSet::gen_auto_aux_for_element(const atom& atm) {
	const int Z = atm.get_charge();
	// ---- Gather primitive-level per-l stats: min, max, and "effective" max ----
	int l_max = 0;
	// We’ll size after we learn l_max; first pass to detect it:
	for (const basis_set_entry& p : atm.get_basis_set()) {
		l_max = std::max(l_max, (int)(p.get_type() - 1));
	}
	const int l_max1 = l_max + 1;

	vec a_min_by_l(l_max1, std::numeric_limits<double>::infinity());
	vec a_max_by_l(l_max1, 0.0);
	vec a_eff_by_l(l_max1, 0.0); // can be tuned; we use max of "effective" primitives

	int prim_idx = 0;
	for (unsigned int shell = 0; shell < atm.get_shellcount_size(); shell++)
	{
		const int shelltype = atm.get_basis_set_type(prim_idx) - 1;
		const int shellsize = atm.get_shellcount(shell);
		vec coefs(shellsize), exps(shellsize);
		for (int i = 0; i < shellsize; i++) {
			coefs[i] = atm.get_basis_set_coefficient(i + prim_idx);
			exps[i] = atm.get_basis_set_exponent(i + prim_idx);
			a_min_by_l[shelltype] = std::min(a_min_by_l[shelltype], exps[i]);
			a_max_by_l[shelltype] = std::max(a_max_by_l[shelltype], exps[i]);
		}
		prim_idx += shellsize;
		coefs = Int_Params::normalize_gto(coefs, exps, shelltype);  //TODO: What norm is better, we have to still figure out....
		//for (int i = 0; i < coefs.size(); i++)
		//{
		//    coefs[i] *= std::sqrt(constants::PI * 4 / constants::double_ft[2 * shelltype + 1]); // Conversion factor from GBW to libcint  ... something something, spherical harmonics...
		//}

		vec r_exp(shellsize, 0.0);
		for (int i = 0; i < shellsize; i++) {
			for (int j = 0; j < shellsize; j++) {
				r_exp[i] += coefs[i] * auto_aux_constants::gaussian_int(shelltype * 2 + 2, exps[i] + exps[j]) * coefs[j];
			}
		}
		const double k = (std::pow(2.0, (2 * shelltype + 1)) * constants::ftd[shelltype + 1] * constants::ftd[shelltype + 1]) /
			constants::ftd[2 * shelltype + 2];
		const double kk2 = 2.0 * k * k;
		for (int i = 0; i < shellsize; i++) {
			const double e_eff = (kk2) / (constants::PI * r_exp[i] * r_exp[i]);
			a_eff_by_l[shelltype] = std::max(e_eff, a_eff_by_l[shelltype]);
		}
	}
	vec2 a_min_prim(l_max1, vec(l_max1));
	vec2 a_max_prim(l_max1, vec(l_max1));
	vec2 a_max_aux(l_max1, vec(l_max1));

	for (int li = 0; li < l_max1; li++) {
		for (int lj = 0; lj < l_max1; lj++) {
			a_min_prim[li][lj] = a_min_by_l[li] + a_min_by_l[lj];
			a_max_prim[li][lj] = a_max_by_l[li] + a_max_by_l[lj];
			a_max_aux[li][lj] = a_eff_by_l[li] + a_eff_by_l[lj];
		}
	}
	int l_occ_max = 3;
	if (Z <= 2) {
		l_occ_max = 0;
	}
	else if (Z <= 18) {
		l_occ_max = 1;
	}
	else if (Z <= 54) {
		l_occ_max = 2;
	}
	int l_inc = 1;
	if (Z > 18) {
		l_inc = 2;
	}

	int l_keep_max = std::max(2 * l_occ_max, l_occ_max + l_max + l_inc);
	int l_max_aux = std::min(l_keep_max, 2 * l_max);

	vec a_min_by_l_aux(l_max_aux + 1);
	vec a_max_by_l_aux(l_max_aux + 1);
	vec a_aux_by_l_aux(l_max_aux + 1);
	for (int ll = 0; ll <= l_max_aux; ll++) {
		double min_val = std::numeric_limits<double>::infinity();
		double max_val = 0.0;
		double aux_val = 0.0;
		for (int li = 0; li < l_max1; li++) {
			for (int lj = 0; lj < l_max1; lj++) {
				if (std::abs(li - lj) <= ll && ll <= (li + lj)) {
					min_val = std::min(min_val, a_min_prim[li][lj]);
					max_val = std::max(max_val, a_max_prim[li][lj]);
					aux_val = std::max(aux_val, a_max_aux[li][lj]);
				}
			}
		}
		a_min_by_l_aux[ll] = min_val;
		a_max_by_l_aux[ll] = max_val;
		a_aux_by_l_aux[ll] = aux_val;
	}
	vec a_max_adjusted(l_max_aux + 1);
	//l_max_aux can be below 2*l_occ_max (K with an s-only basis), so the first loop must stop at l_max_aux
	for (int l = 0; l <= std::min(l_occ_max * 2, l_max_aux); ++l) {
		a_max_adjusted[l] = std::min(
			auto_aux_constants::F_LAUX[l] * a_aux_by_l_aux[l],
			a_max_by_l_aux[l]
		);
	}
	for (int l = l_occ_max * 2 + 1; l <= l_max_aux; ++l) {
		if (a_aux_by_l_aux[l] > 1e7) { //Small guard against rediculous exponents...
			a_max_adjusted[l] = a_max_by_l_aux[l];
		}
		else {
			a_max_adjusted[l] = a_aux_by_l_aux[l];
		}
	}

	int added_functions = 0;


	int shell = 0, n_funcs;
	double beta, ns;
	for (int l = 0; l <= l_max_aux; l++) {
		beta = (l < l_occ_max * 2 + 1) ? auto_aux_constants::BETA_SMALL : auto_aux_constants::BETA_BIG[l];
		ns = std::log(a_max_adjusted[l] / a_min_by_l_aux[l]) / std::log(beta);
		n_funcs = static_cast<int>(std::ceil(ns)) + 1;

		//vec candidate_exps(n_funcs);
		//for (int i = n_funcs - 1; i >= 0; --i) {
		//    candidate_exps[i] = a_min_by_l_aux[l] * std::pow(beta, i);
		//}
		//auto kept = prune_element_candidates_for_L(l, candidate_exps, 5e-5);
		//std::cout << "Element " << Z << ", L = " << l << " with beta = " << beta << ": Generated " << n_funcs << " candidates, kept " << kept.size() << " after pruning." << std::endl;
		//n_funcs = static_cast<int>(kept.size());
		//if (n_funcs <= 0) continue;
		//for (double exp : kept) {
		//    add_owned_primitive({ 0, l, exp, 1.0, shell });
		//    ++shell;
		//    ++added_functions;
		//}

		std::cout << "Beta for Element " << Z << " and l " << l << " : " << beta << " with " << n_funcs << " Functions.\n";
		if (n_funcs <= 0) continue;
		for (int i = n_funcs - 1; i >= 0; --i, ++added_functions, shell++) {
			double exp = a_min_by_l_aux[l] * std::pow(beta, i);
			add_owned_primitive({ 0, l,
				exp,
				1.0, shell
				});
		}
	}
	set_count_for_element(Z - 1, added_functions);
	_elementOffsets[Z - 1] -= added_functions; //Small hack to set the correct offset
}


namespace {
	std::string normalize_basis_name(std::string basis_name) {
		std::replace(basis_name.begin(), basis_name.end(), '_', '-');
		return to_lower(basis_name);
	}

	// Stored names carry their file suffix ("def2-tzvp-basis", "def2-tzvp-rifit"), so a substring search is ambiguous:
	// match by decreasing specificity and never pick one of several equal candidates. On -1 candidates holds the
	// ambiguous matches (empty: no match); exact is false for a guess, the only case reported.
	int find_basis_set_index(const std::string& basis_name, std::vector<std::string>& candidates, bool& exact) {
		const int count = static_cast<int>(basis_set_count);
		candidates.clear();
		exact = true;

		//1: the name exactly as stored
		for (int i = 0; i < count; i++)
			if (basis_sets[i].name == basis_name) return i;

		//2: the orbital basis set of that name
		const std::string orbital_name = basis_name + "-basis";
		for (int i = 0; i < count; i++)
			if (basis_sets[i].name == orbital_name) return i;

		exact = false;

		//3: the name followed by any suffix, e.g. "def2-svpd" -> "def2-svpd-rifit"
		ivec hits;
		const std::string prefix = basis_name + "-";
		for (int i = 0; i < count; i++)
			if (basis_sets[i].name.substr(0, std::min(prefix.size(), basis_sets[i].name.size())) == prefix) hits.push_back(i);

		//4: anywhere in the name, only used if 3 found nothing
		if (hits.empty())
			for (int i = 0; i < count; i++)
				if (basis_sets[i].name.find(basis_name) != std::string_view::npos) hits.push_back(i);

		if (hits.size() == 1) return hits.front();
		for (const int i : hits) candidates.emplace_back(basis_sets[i].name);
		return -1;
	}

	std::string join_candidates(const std::vector<std::string>& candidates) {
		std::string list;
		for (size_t i = 0; i < candidates.size(); i++) {
			if (i != 0) list += ", ";
			list += candidates[i];
		}
		return list;
	}
}

std::shared_ptr<BasisSet> BasisSetLibrary::get_basis_set(std::string basis_name) {
	if (basis_name == "") {
		std::cout << "No Basis Name Supplied! Aborting!!!" << std::endl;
		exit(1);
	}
	basis_name = normalize_basis_name(basis_name);

	std::vector<std::string> candidates;
	bool exact = false;
	const int selected_idx = find_basis_set_index(basis_name, candidates, exact);
	err_checkf(selected_idx >= 0 || candidates.empty(),
		"Basis set " + basis_name + " is ambiguous in BasisSetLibrary, candidates are: " + join_candidates(candidates) + ". Please give the full name!", std::cout);
	err_checkf(selected_idx >= 0, "Basis set " + basis_name + " not defined in BasisSetLibrary!", std::cout);
	//Only a guess is worth reporting; "def2-tzvp" -> "def2-tzvp-basis" is the convention.
	if (!exact)
		std::cout << "Basis set " << basis_name << " resolved to " << basis_sets[selected_idx].name << std::endl;
	return std::make_shared<BasisSet>(basis_sets[selected_idx]);
}


bool BasisSetLibrary::check_basis_set_exists(std::string basis_name) {
	std::vector<std::string> candidates;
	bool exact = false;
	return find_basis_set_index(normalize_basis_name(basis_name), candidates, exact) >= 0;
}

bool BasisSetLibrary::is_orbital_basis(const std::string& basis_name) {
	std::vector<std::string> candidates;
	bool exact = false;
	const int i = find_basis_set_index(normalize_basis_name(basis_name), candidates, exact);
	return i >= 0 && (exact || basis_sets[i].name.ends_with("-basis"));
}

std::shared_ptr<BasisSet> BasisSetLibrary::get_basis_set_with_overrides(const std::string& basis_name, const std::filesystem::path& path) {
	const auto base = get_basis_set(basis_name);
	if (!std::filesystem::is_regular_file(path)) throw std::runtime_error("XCW basis overrides file not found: " + path.string());
	occ::gto::io::JsonBasisReader reader(path.string());
	const auto& elements = reader.element_map();
	if (elements.empty()) throw std::runtime_error("XCW basis overrides contain no elements");
	for (const auto& [z, data] : elements)
		if (z < 1 || z > 118) throw std::runtime_error("Invalid atomic number in XCW basis overrides");
	auto result = std::make_shared<BasisSet>();
	result->set_name(base->get_name() + "_overrides_" + path.filename().string());
	for (int z = 1; z <= 118; z++) {
		auto found = elements.find(z);
		if (found == elements.end()) {
			if (!base->has_element(z)) continue;
			const auto prims = (*base)[z - 1];
			result->set_count_for_element(z - 1, static_cast<int>(prims.size()));
			for (int p = 0; p < static_cast<int>(prims.size()); p++) result->add_owned_primitive(prims[p]);
			continue;
		}
		const auto& data = found->second;
		if (data.ecp_electrons != 0 || !data.ecp_shells.empty())
			throw std::runtime_error("XCW basis overrides must be all-electron, Z = " + std::to_string(z));
		if (data.electron_shells.empty()) throw std::runtime_error("XCW basis override has no shells, Z = " + std::to_string(z));
		int count = 0, shell = 0;
		const int start = result->get_primitive_count();
		for (int s = 0; s < static_cast<int>(data.electron_shells.size()); s++) {
			const auto& sh = data.electron_shells[s];
			if ((sh.function_type != "gto" && sh.function_type != "gto_spherical") || sh.angular_momentum.empty() ||
				sh.exponents.empty() || sh.coefficients.empty() ||
				(sh.angular_momentum.size() > 1 && sh.angular_momentum.size() != sh.coefficients.size()))
				throw std::runtime_error("Invalid Gaussian shell in XCW basis override, Z = " + std::to_string(z));
			for (int c = 0; c < static_cast<int>(sh.coefficients.size()); c++, shell++) {
				const int l = sh.angular_momentum[sh.angular_momentum.size() == 1 ? 0 : c];
				if (l < 0 || l > 10 || sh.coefficients[c].size() != sh.exponents.size())
					throw std::runtime_error("Invalid contraction in XCW basis override, Z = " + std::to_string(z));
				if (std::none_of(sh.coefficients[c].begin(), sh.coefficients[c].end(), [](double v) { return v != 0; }))
					throw std::runtime_error("Zero contraction in XCW basis override, Z = " + std::to_string(z));
				for (int p = 0; p < static_cast<int>(sh.exponents.size()); p++) {
					if (!std::isfinite(sh.exponents[p]) || sh.exponents[p] <= 0 || !std::isfinite(sh.coefficients[c][p]))
						throw std::runtime_error("Invalid primitive in XCW basis override, Z = " + std::to_string(z));
					// A general contraction lists every exponent for every contraction; the zeros would each cost a
					// full primitive in every integral (an all-electron U set: ~10^5 x the ERI work)
					if (sh.coefficients[c][p] == 0) continue;
					result->add_owned_primitive({ 0, l, sh.exponents[p], sh.coefficients[c][p], shell });
					count++;
				}
			}
		}
		result->set_range_for_element(z - 1, start, count);
	}
	return result;
}



int load_basis_into_WFN(WFN& wavy,const std::shared_ptr<BasisSet> b, const bool decontract, const bool complete)
{
	int nex_ = 0;
	vec exponents_;
	ivec types_;
	ivec centers_;
	int overall_idx = 0;
	wavy.set_basis_set_ptr((*b).get_data());
	int nr_coefs = 0;
	for (int i = 0; i < wavy.get_ncen(); i++)
	{
		int current_charge = wavy.get_atom_charge(i) - 1;
		const std::span<const SimplePrimitive> basis = (*b)[current_charge];
		int size = (int)basis.size();
		if (decontract) {
			for (int e = 0; e < size; e++)
			{
				wavy.push_back_atom_basis_set(i, basis[e].exp, 1.0, basis[e].type, e);  //We decontract the basis, this makes it easier to handle in the long run.
				nr_coefs += 2 * basis[e].type + 1; //HIER WEITER MACHEN!!
			}
		}
		else {
			int shell = -1;
			for (int e = 0; e < size; e++)
			{
				if (basis[e].shell != shell)
				{
					shell = basis[e].shell;
					nr_coefs += 2 * basis[e].type + 1;
				}
				wavy.push_back_atom_basis_set(i, basis[e].exp, basis[e].coefficient, basis[e].type, basis[e].shell);
			}
		}
		if (complete) {
			atom atom_ = wavy.get_atom(i);
			for (int b = 0; b < atom_.get_basis_set_size(); b++) {
				basis_set_entry bf_ = wavy.get_atom_basis_set_entry(i, b);
				int temp_type = bf_.get_type();
				double temp_exp = bf_.get_exponent();
				//the wfn primitive types are Cartesian (d = 5..10, f = 11..20, ...), so a shell of l emits (l+1)(l+2)/2 primitives
				//starting at 1 + l(l+1)(l+2)/6; the old switch stopped at h and left i and up at type 0
				int end = (temp_type + 1) * (temp_type + 2) / 2;
				int effective_type = 1 + temp_type * (temp_type + 1) * (temp_type + 2) / 6;
				for (int idx = 0; idx < end; idx++, nex_++, effective_type++) {
					exponents_.push_back(temp_exp);
					types_.push_back(effective_type);
					centers_.push_back(i + 1);
				}
			}
		}
	}
	if (complete) {
		wavy.set_exponents(exponents_);
		wavy.set_types(types_);
		wavy.set_center(centers_);
	}
	return nr_coefs;
}

void gen_missing_basis_auto_aux(const WFN& orbital_wfn, std::shared_ptr<BasisSet>& current_basis) {
	std::shared_ptr<BasisSet> missing_basis = std::make_shared<BasisSet>();
	for (const atom& atm : orbital_wfn.get_atoms()) {
		const int Z = atm.get_charge();
		if (!current_basis->has_element(Z) && !missing_basis->has_element(Z)) {
			missing_basis->gen_auto_aux_for_element(atm);
			std::cout << "Element " << Z << " was missing in the auxiliary basis set! Generated using auto-aux!\n";
		}
	}
	(*current_basis) += (*missing_basis);
}

bool basis_set_complete(const WFN& orbital_wfn, std::shared_ptr<BasisSet> aux_basis) {
	for (const atom& atm : orbital_wfn.get_atoms()) {
		if (!aux_basis->has_element(atm.get_charge())) return false;
	}
	return true;
}

WFN generate_aux_wfn(const WFN& orbital_wfn, std::vector<std::shared_ptr<BasisSet>>& aux_basis, const bool decontract) {
	err_checkf(aux_basis.size() > 0, "Aux-Basis Vecor == 0, something went wrong... try calling -ri_fit and see what happens", std::cout);
	//Check every basis set in the vector, if it is empty, generate it using auto_aux
	for (int basis_nr = 0; basis_nr < aux_basis.size(); basis_nr++) { if ((*aux_basis[basis_nr]).get_primitive_count() == 0)(*aux_basis[basis_nr]).gen_auto_aux(orbital_wfn); }

	//If two or more basis sets are supplied, combine them into one
	std::shared_ptr<BasisSet> combined_aux_basis = aux_basis[0];
	for (int basis_nr = 1; basis_nr < aux_basis.size(); basis_nr++) { (*combined_aux_basis) += (*aux_basis[basis_nr]); }

	if (!basis_set_complete(orbital_wfn, combined_aux_basis)) {
		gen_missing_basis_auto_aux(orbital_wfn, combined_aux_basis);
	}

	WFN wavy_aux(e_origin::NOT_YET_DEFINED);
	wavy_aux.set_atoms(orbital_wfn.get_atoms());
	wavy_aux.set_ncen(orbital_wfn.get_ncen());
	// The fitted density carries the charge of the density it fits, or the aux wavefunction looks neutral
	// downstream. A file-read wavefunction usually leaves the charge unset, so count the occupations: exactly
	// the electrons the fit sees, ECP cores excluded.
	if (orbital_wfn.get_nmo() > 0) {
		double occupied = 0.0;
		for (int mo = 0; mo < orbital_wfn.get_nmo(); ++mo)
			occupied += orbital_wfn.get_MO_occ(mo);
		int nuclear = 0;
		for (int a = 0; a < orbital_wfn.get_ncen(); ++a)
			nuclear += orbital_wfn.get_atom_charge(a)
				- orbital_wfn.get_atom_ECP_electrons(a);
		wavy_aux.set_charge(nuclear - static_cast<int>(std::lround(occupied)));
	}
	else
		wavy_aux.set_charge(orbital_wfn.get_charge());
	wavy_aux.set_multi(orbital_wfn.get_multi());
	wavy_aux.delete_basis_set();
	load_basis_into_WFN(wavy_aux, combined_aux_basis, decontract);

	return std::move(wavy_aux);
}

/**
 * Reads a basis set from a file and sets it in the given WFN object.
 * Does not perform basis set changes or checks.
 *
 * @param basis_set_path The path to the directory containing the basis set files.
 * @param wave The WFN object to set the basis set in.
 * @param debug A boolean flag indicating whether to enable debug mode.
 * @param manual A boolean flag indicating whether to manually input the basis set name.
 * @return Returns true if the basis set is successfully read and set, false otherwise.
 */
bool BasisSetLibrary::read_basis_set_vanilla(const std::filesystem::path& basis_set_path, WFN& wave, const bool& debug)
{
	using namespace std;
	string basis_set_name;
	std::filesystem::path temp_name;
	bool end = false;
	while (!end)
	{
		basis_set_name = wave.get_basis_set_name();
		// assemble basis set name and look if file exists
		temp_name = basis_set_path / basis_set_name;
		if (exists(temp_name))
		{
			if (debug)
				std::cout << "basis set is valid, continuing...\n";
			end = true;
		}
		else
		{
			std::cout << "sorry, could not find this basis set in the basis set directory specified in the programs.config file!\n";
			return false;
			//std::cout << "What is the name of the basis set in the directory: ";
			// cin >> basis_set_name;
		}
	}
	wave.set_basis_set_name(basis_set_name);
	if (debug)
		std::cout << "File of basis set to load: " << temp_name << endl;
	ifstream ifile(temp_name, ios::in);
	//  Looking for all the types of atoms we need to find
	svec elements_list;
	bool found = false;
	for (int i = 0; i < wave.get_ncen(); i++)
	{
		if (debug)
			std::cout << "i: " << i << "\n";
		for (int j = 0; j < elements_list.size(); j++)
		{
			if (elements_list[j].compare(wave.get_atom_label(i)) == 0)
				found = true;
			if (debug)
				std::cout << "   j: " << j << " Atom label: " << wave.get_atom_label(i) << "\n";
		}
		if (!found)
		{
			elements_list.emplace_back(wave.get_atom_label(i));
			if (debug)
				std::cout << "Added an atom which was not there yet! " << wave.get_atom_label(i) << "!\n";
		}
		found = false;
	}
	if (debug)
	{
		std::cout << "Number of elements in elements_list: " << elements_list.size() << endl;
		std::cout << "This is the elements list:" << endl;
		for (int l = 0; l < elements_list.size(); l++)
			std::cout << l << ": " << elements_list[l] << ",\n";
	}
	// int found_counter = 0;
	for (int i = 0; i < elements_list.size(); i++)
	{
		if (debug)
			std::cout << "before: " << elements_list[i] << " " << i << "\n";
		while (elements_list[i].find(" ") != -1)
		{
			elements_list[i].erase(elements_list[i].find(" "), 1);
		} // Cut out spaces
		elements_list[i].append(":");
		if (debug)
		{
			std::cout << "after: " << elements_list[i] << " " << i << "\n";
		}
		// scan the tonto style basis set file for the entries we are looking or:
		string line;
		getline_universal(ifile, line);
		int file_type = 0;
		// check if we support that type of basis set
		while (line.find("keys=") == -1 && !ifile.eof())
			getline_universal(ifile, line);
		if (debug)
		{
			std::cout << "Line after looking for keys=: " << line << "\n";
		}
		if (line.find("keys=") < line.size() && debug)
			std::cout << "Found keys=!\n";
		if (line.find("turbomole") < line.size())
		{
			file_type = 1;
			if (debug)
				std::cout << "This file is written in turbomole type!\n";
		}
		else if (line.find("gamess-us") < line.size())
		{
			file_type = 2;
			if (debug)
				std::cout << "This file is written in gamess-us type!\n";
		}
		else if (line.find("gaussian") < line.size())
		{
			file_type = 3;
			if (debug)
				std::cout << "This file is written in gaussian type!\n";
		}
		else if (line.find("CRYSTAL") < line.size())
		{
			file_type = 1;
			wave.set_d_f_switch(true);
			if (debug)
				std::cout << "This file is written in CRYSTAL type!\n";
		}
		else
		{
			std::cout << "This type of file is not supported, please provide another basis set!\n";
			return false;
		}
		if (ifile.eof())
		{
			std::cout << "Please provide a basis set in the turbomole, gaussian or gamess-us format compatible with tonto."
				<< "Look at the example files \"examble.basis\" and \"examble2.basis\" in the wfn_cpp folder if you want to see how it has to look like\n";
			return false;
		}
		while (!(line.find(elements_list[i]) < line.size()) && !ifile.eof())
			getline_universal(ifile, line);
		if (debug)
			std::cout << "line while search for " << elements_list[i] << " :" << line << "\n";
		if (debug && line.find(elements_list[i]) != -1)
		{
			std::cout << "I found an entry i know from the element list!\n";
			std::cout << "The line is: " << line << "\n";
		}
		if (ifile.eof())
		{
			std::cout << "Could not find the atom you were looking for in the basis set file... \n";
			return false;
		}
		unsigned int shell = 0;
		if (line.find("{") == -1)
		{
			getline_universal(ifile, line);
			if (debug)
			{
				std::cout << "I read an additional line!\n";
			}
		}
		while (line.find("}") == string::npos && !ifile.eof())
		{
			getline_universal(ifile, line);
			stringstream stream;
			stream << line;
			if (line.find("}") != string::npos)
				break;
			int count = 0;
			//int nr_exp = 0;
			char c_temp = '?';
			double temp_vals[2]{ 0, 0 };
			int dum = 0;
			if (file_type == 1)
			{
				stream >> count >> c_temp;
				if (debug)
					std::cout << "count: " << count << " type: " << c_temp << "\n";
			}
			else if (file_type == 2 || file_type == 3)
			{
				stream >> c_temp >> count;
				if (debug)
					std::cout << "count: " << count << " type: " << c_temp << "\n";
			}
			for (int j = 0; j < count; j++)
			{
				getline_universal(ifile, line);
				if (debug)
				{
					std::cout << "read the " << j << ". line: " << line << "\n";
				}
				stringstream stream2;
				stream2 << line;
				if (file_type == 1)
					stream2 >> temp_vals[0] >> temp_vals[1];
				else if (file_type == 2)
					stream2 >> dum >> temp_vals[0] >> temp_vals[1];
				else if (file_type == 3)
					stream2 >> temp_vals[0] >> temp_vals[1];
				// this is where i started copying
				for (int h = 0; h < wave.get_ncen(); h++)
				{
					string temp_label;
					temp_label = wave.get_atom_label(h);
					while (temp_label.find(" ") != -1)
						temp_label.erase(temp_label.find(" "), 1);
					temp_label.append(":");
					if (elements_list[i].find(temp_label) != -1)
					{
						int type = 0;
						switch (c_temp)
						{
						case 's':
						case 'S':
							type = 1;
							break;
						case 'p':
						case 'P':
							type = 2;
							break;
						case 'd':
						case 'D':
							type = 3;
							break;
						case 'f':
						case 'F':
							type = 4;
							break;
						default:
							std::cout << "Sorry, orbital types higher than f-type are not yet supported!\n";
							return false;
						} // end switch of types
						if (!wave.push_back_atom_basis_set(h, temp_vals[0], temp_vals[1], type, shell))
						{
							std::cout << "ERROR while pushing back atoms basis set\n";
						}
						if (debug)
							std::cout << "Pushing back on atom: " << h + 1 << " with coef: " << temp_vals[1]
							<< " and exp: " << temp_vals[0] << " and type " << type << "\n";
					} // end if(find atom_label + :
				}     // end for h = ncen
				//nr_exp++;
				if (debug)
					std::cout << "recapitulation[" << j << "]... type: " << c_temp << " coef: " << temp_vals[0] << " exp: " << temp_vals[1] << "\n";
				if (dum > count)
				{
					std::cout << "this should not happen, lets stop before i do something silly!\n";
					return false;
				}
			}
			shell++;
		} // end while line != }
		if (debug)
			std::cout << "I found }: " << line << "\n";
		ifile.seekg(0);
	} // end for element_list.size()
	if (debug)
	{
		std::cout << "FINISHED WITH READING BASIS SET!" << endl;
	}
	ifile.close();
	return true;
};

/**
 * Reads a basis set from a specified file path and updates the basis set information in the given WFN object.
 * Only applies it to atoms wihtout basis set info.
 *
 * @param basis_set_path The file path of the basis set.
 * @param wave The WFN object to update with the basis set information.
 * @param debug Flag indicating whether to enable debug mode.
 * @return Returns true if the basis set was successfully read and updated, false otherwise.
 */
bool BasisSetLibrary::read_basis_set_missing(const std::filesystem::path& basis_set_path, WFN& wave, bool debug)
{
	using namespace std;
	filesystem::path temp_p;
	bool end = false;
	while (!end)
	{
		// assemble basis set name and look if file exists
		temp_p = basis_set_path / wave.get_basis_set_name();
		if (exists(temp_p))
		{
			if (debug)
				std::cout << "basis set is valid, continueing...\n";
			end = true;
		}
		else
		{
			std::cout << "sorry, could not find this basis set in the basis set directory specified in the programs.config file!\n";
			return false;
			// manual = true;
			//std::cout << "What is the name of the basis set in the directory: ";
			// cin >> basis_set_name;
		}
	}
	if (debug)
		std::cout << "File of basis set to load: " << temp_p << endl;
	ifstream ifile(temp_p, ios::in);
	//  Looking for all the types of atoms we need to find
	svec elements_list;
	bool found = false;
	for (int i = 0; i < wave.get_ncen(); i++)
	{
		if (debug)
			std::cout << "i: " << i << "\n";
		for (int j = 0; j < elements_list.size(); j++)
		{
			if (elements_list[j].find(wave.get_atom_label(i)) != -1)
				found = true;
			if (debug)
				std::cout << "   j: " << j << "\n";
		}
		if (!found)
		{
			elements_list.emplace_back(wave.get_atom_label(i));
			if (debug)
				std::cout << "Added an atom which was not there yet! " << wave.get_atom_label(i) << "\n";
		}
		found = false;
	}
	if (debug)
	{
		std::cout << "Number of elements in elements_list: " << elements_list.size() << endl;
		std::cout << "This is the elements list:" << endl;
		for (int l = 0; l < elements_list.size(); l++)
			std::cout << l << ": " << elements_list[l] << "\n";
	}
	// int found_counter = 0;
	for (int i = 0; i < elements_list.size(); i++)
	{
		if (debug)
			std::cout << "before: " << elements_list[i] << " " << i << "\n";
		while (elements_list[i].find(" ") != -1)
			elements_list[i].erase(elements_list[i].find(" "), 1);
		elements_list[i].append(":");
		if (debug)
		{
			std::cout << "after: " << elements_list[i] << " " << i << "\n";
		}
		// scan the tonto style basis set file for the entries we are looking or:
		string line;
		getline_universal(ifile, line);
		int file_type = 0;
		// check if we support that type of basis set
		while (line.find("keys=") == -1 && !ifile.eof())
		{
			if (debug)
			{
				std::cout << "line.size of first line: " << line.size() << "line.find(\"keys=\"): " << line.find("keys=") << "\n";
			}
			getline_universal(ifile, line);
		}
		if (debug)
		{
			std::cout << "Line after looking for keys=: " << line << "\n";
		}
		if (line.find("keys=") < line.size() && debug)
			std::cout << "Found keys=!\n";
		if (line.find("turbomole") < line.size())
		{
			file_type = 1;
			if (debug)
				std::cout << "This file is written in turbomole type!\n";
		}
		else if (line.find("gamess-us") < line.size())
		{
			file_type = 2;
			if (debug)
				std::cout << "This file is written in gamess-us type!\n";
		}
		else if (line.find("gaussian") < line.size())
		{
			file_type = 3;
			if (debug)
				std::cout << "This file is written in gaussian type!\n";
		}
		else
		{
			std::cout << "This type of file is not supported, please provide another basis set!\n";
			return false;
		}
		if (ifile.eof())
		{
			std::cout << "Please provide a basis set in the turbomole, gaussian or gamess-us format compatible with tonto."
				<< "Look at the example files \"examble.basis\" and \"examble2.basis\" in the wfn_cpp folder if you want to see how it has to look like\n";
			return false;
		}
		while (!(line.find(elements_list[i]) < line.size()) && !ifile.eof())
		{
			getline_universal(ifile, line);
			if (debug)
				std::cout << "line while search for " << elements_list[i] << " :" << line << "\n";
		}
		if (debug && line.find(elements_list[i]) != -1)
		{
			std::cout << "I found an entry i know from the element list!\n";
			std::cout << "The line is: " << line << "\n";
		}
		if (ifile.eof())
		{
			std::cout << "Could not find the atom you were looking for in the basis set file... \n";
			return false;
		}
		unsigned int shell = 0;
		bvec had_basis(wave.get_ncen());
		for (int h = 0; h < wave.get_ncen(); h++)
			had_basis[h] = wave.get_atom_basis_set_loaded(h);
		if (line.find("{") == -1)
		{
			getline_universal(ifile, line);
			if (debug)
				std::cout << "I read an additional line!\n";
		}
		while (line.find("}") == -1 && !ifile.eof())
		{
			getline_universal(ifile, line);
			stringstream stream;
			stream << line;
			int count = 0;
			//int nr_exp = 0;
			char c_temp = '?';
			double temp_num[2]{ 0, 0 };
			int dum = 0;
			if (file_type == 1)
			{
				stream >> count >> c_temp;
				if (debug)
					std::cout << "count: " << count << " type: " << c_temp << "\n";
			}
			else if (file_type == 2)
			{
				stream >> c_temp >> count;
				if (debug)
					std::cout << "count: " << count << " type: " << c_temp << "\n";
			}
			else if (file_type == 3)
			{
				stream >> c_temp >> count;
				if (debug)
					std::cout << "count: " << count << " type: " << c_temp << "\n";
			}
			for (int j = 0; j < count; j++)
			{
				getline_universal(ifile, line);
				if (debug)
				{
					std::cout << "read the " << j << ". line: " << line << "\n";
				}
				stringstream stream2;
				stream2 << line;
				if (file_type == 1)
					stream2 >> temp_num[0] >> temp_num[1];
				else if (file_type == 2)
					stream2 >> dum >> temp_num[0] >> temp_num[1];
				else if (file_type == 3)
					stream2 >> temp_num[0] >> temp_num[1];
				// this is where i started copying
				for (int h = 0; h < wave.get_ncen(); h++)
				{
					// skip atoms that already had a basis set before this block
					if (had_basis[h])
						continue;
					string temp_label;
					temp_label = wave.get_atom_label(h);
					while (temp_label.find(" ") != -1)
						temp_label.erase(temp_label.find(" "), 1);
					temp_label.append(":");
					if (elements_list[i].find(temp_label) != -1)
					{
						if (debug)
						{
							std::cout << "It's a match!\n";
							std::cout << "element_label: " << elements_list[i] << " temp_label: " << temp_label << "\n";
						}
						switch (c_temp)
						{
						case 's':
						case 'S':
							if (!wave.push_back_atom_basis_set(h, temp_num[0], temp_num[1], 1, shell))
							{
								std::cout << "ERROR while pushing back atoms basis set\n";
							}
							if (debug)
								std::cout << "Pushing back on atom: " << h + 1 << " with coef: " << temp_num[1]
								<< " and exp: " << temp_num[0] << " and type S\n";
							break;
						case 'p':
						case 'P':
							if (!wave.push_back_atom_basis_set(h, temp_num[0], temp_num[1], 2, shell))
							{
								std::cout << "ERROR while pushing back atoms basis set\n";
							}
							if (debug)
								std::cout << "Pushing back on atom: " << h + 1 << " with coef: " << temp_num[1]
								<< " and exp: " << temp_num[0] << " and type P\n";
							break;
						case 'd':
						case 'D':
							if (!wave.push_back_atom_basis_set(h, temp_num[0], temp_num[1], 3, shell))
							{
								std::cout << "ERROR while pushing back atoms basis set\n";
							}
							if (debug)
								std::cout << "Pushing back on atom: " << h + 1 << " with coef: " << temp_num[1]
								<< " and exp: " << temp_num[0] << " and type D\n";
							break;
						case 'f':
						case 'F':
							if (!wave.push_back_atom_basis_set(h, temp_num[0], temp_num[1], 4, shell))
							{
								std::cout << "ERROR while pushing back atoms basis set\n";
							}
							if (debug)
								std::cout << "Pushing back on atom: " << h + 1 << " with coef: " << temp_num[1]
								<< " and exp: " << temp_num[0] << " and type F\n";
							break;
						default:
							std::cout << "Sorry, orbital types higher than f-type are not yet supported!\n";
							return false;
						} // end switch of types
					}     // end if(find atom_label + :
				}         // end for h = ncen
				//nr_exp++;
				if (debug)
					std::cout << "recapitulation[" << j << "]... type: " << c_temp << " coef: " << temp_num[0] << " exp: " << temp_num[1] << "\n";
				if (dum > count)
				{
					std::cout << "this should not happen, lets stop before i do something silly!\n";
					return false;
				}
			}
			shell++;
		} // end while line != }
		if (debug)
			std::cout << "I found }!\n";
		ifile.seekg(0);
	} // end for element_list.size()
	if (debug)
	{
		std::cout << "FINISHED WITH READING BASIS SET!" << endl;
	}
	ifile.close();
	return true;
};


#include "../../basis_data.cpp"
