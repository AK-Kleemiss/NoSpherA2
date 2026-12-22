#pragma once
#include <filesystem>

#include "convenience.h"
#include "SALTED_io.h"
#include "SALTED_utilities.h"
#include "SALTED_descriptors.h"
#include "wfn_class.h"

using salted_block = std::shared_ptr<const dMatrix2>;
//The model of one run held for its parts, so a later part reads neither the file nor a block again: open files and
//(species, lambda) blocks by model file, shared and never copied. keep = false: a block is handed out once and dropped
// shortcut: keeps every block of the run until the last part, not bounded by -mem; release per lambda if models outgrow desktop memory
struct SALTED_model_store
{
	std::map<std::filesystem::path, std::shared_ptr<SALTED_BINARY_FILE>> files;
	std::map<std::pair<std::filesystem::path, std::string>, std::pair<salted_block, salted_block>> blocks;
	bool keep = true;
};

//-SALTED_distance, one atom and one model covering it: kmax0 the largest l = 0 kernel to a reference environment
//(row nearest of the model's block), self = p0.p0, nov0 = 1 - |k0^zeta V|^2 / self^zeta the share of the atom's own
//kernel outside the span of the references, role assigned/shared/alternative, status ok/filled/empty environment/not computable;
//split: neighbour pair channel -> (|p0_c|^2 / self, its share of nov0, the shares summing to nov0), empty unless zeta is an
//integer; absent: the atom's channels on which every reference of its element is zero among the kept features;
//unrepresented: the atom's channels (by its neighbours within rcut) the model keeps no feature of, model_unrepresented all
//of those; path: how K_MM was inverted
struct salted_novelty
{
	int atom = -1, nearest = -1;
	std::string label, element, model, role, status, path;
	double kmax0 = NAN, cosine = NAN, self = NAN, nov0 = NAN, zeta = NAN;
	std::map<std::string, std::pair<double, double>> split;
	svec absent, unrepresented, model_unrepresented;
};

//The SALTED prediction for a structure as a flat table with its coefficients, so rho and the ESP
//can be evaluated at points without a wavefunction (xyz input); opt.salted_model_dir names the model
class SALTEDPredictor
{
public:
	//merged_part: one model of a merged prediction, whose fill charges the merge never reads
	SALTEDPredictor(WFN wavy, options &opt_in, const bool merged_part = false);
	SALTEDPredictor() = default;
	//The parts of a run share one load of the model; the caller owns the store and frees it after the last part
	void share_model(const std::shared_ptr<SALTED_model_store>& s);

	const std::string get_dfbasis_name() const;
	vec gen_SALTED_densities();
	const std::filesystem::path get_salted_filename() const
	{
		return config.salted_filename;
	};
	WFN wavy;
	// The input before the filter erased any atom: what a CIF's asymmetric unit is matched against (set_charge_scope)
	WFN input_wavy;
	// A crystal's cluster is cut wherever the display cut it, so its net charge is unknown; the asymmetric unit's is
	// -charge. Per atom of input_wavy its site weight (1 / site multiplicity, 0 outside the asymmetric unit): the
	// correction then holds sum weight (Z - core - pop) = charge, a filled atom counting with its fill charge
	void set_charge_scope(const vec& weight_of_input);
	void shrink_intermediate_vectors();
	const bool basis_set_loaded() const { return bbasis_set_loaded; };
	//The basis this model predicts in: its own BASIS block if it has one, else the library set it names
	std::shared_ptr<BasisSet> get_model_basis() const;
	//One row per atom of full (the structure this predictor was made from), in its order, and per model covering it;
	//only the l = 0 block is built, K_MM factored once per model and species: Cholesky where K_MM - eigcut I is positive
	//definite, else (or with eig) the eigendecomposition
	std::vector<salted_novelty> kernel_novelty(const WFN& full, const double eigcut, const bool eig = false);

private:
	bool bbasis_set_loaded = false;
	//An atom's coefficients mean something only with the basis they were trained on; kept for stitching models
	std::shared_ptr<BasisSet> model_basis{};
	// Several models (on the command line, or a folder's lead + element models): each element goes to the first model trained on it,
	// an atom bonded to an element model's element to that model (first shell), and the per-atom blocks are stitched back together.
	// Empty for a single model.
	std::vector<std::unique_ptr<SALTEDPredictor>> sub_models{};
	// Per atom of the merged structure: which sub model predicts it, and its index there
	ivec atom_model{}, atom_in_model{};
	// A first-shell atom bonded to the elements of several models: every (model, index, weight) of its weighted mean,
	// the one in atom_model included; empty when one model predicts it
	std::vector<std::vector<std::tuple<int, int, double>>> atom_also{};
	// Per atom: (model, index) of the same element's files in the other subgroups, its own included; empty without any
	std::vector<std::vector<std::pair<int, int>>> atom_alt{};
	// Per atom of this model: the cosine to its closest reference environment at l = 0 (predict), -1 where unknown
	vec env_score{};
	// The atoms of wavy predict() makes descriptor centres, sorted, all when empty; score_only stops it after env_score
	ivec centres{};
	bool score_only = false;
	//Bytes the per-centre arrays of predict() may take: -mem, else 4 GiB or half of what is available
	size_t mem_budget = 0;
	//Centres per slice of gen_SALTED_densities from mem_budget and the model's shapes (read_model_data first)
	int centre_chunk();
	// -no_salted_charge_correction clears it; a sub model of a merged prediction never corrects its share
	bool charge_correction = true;
	vec correct_charge(vec coefs);
	// set_charge_scope: per atom of wavy its site weight (empty: the whole structure), and the weighted fill charge
	vec charge_weight{};
	double scope_fill_charge = 0.0;
	// per filled atom its input coordinates and the charge the fill carries (estimate_fill_charges)
	std::vector<std::array<double, 4>> fill_records{};
	// kernel_novelty: the eigenvalue cut of K_MM (off below 0), the eigendecomposition forced, and per atom of wavy its l = 0 novelty
	double novelty_eigcut = -1.0;
	bool novelty_eig = false;
	vec kmax0{}, self0{}, nov0{};
	ivec nearest0{};
	// per atom of wavy its salted_novelty split, absent and unrepresented channels, the model's unrepresented ones, per species the K_MM path
	std::vector<std::map<std::string, std::pair<double, double>>> split0{};
	std::vector<svec> absent0{}, unrep0{};
	svec unrep_model0{};
	std::map<std::string, std::string> path0{};
	void build_merged(const WFN& wavy_in, options& opt_in, const pathvec& models);
	vec merge_predictions();
	// Estimate what the spherically filled atoms should carry, so the size of the
	// neutral-fill assumption is reported rather than hidden
	void estimate_fill_charges(const WFN& wavy_in, const std::vector<char>& use_thakkar, options& opt_in);
	// Set when atoms were moved to the spherical Thakkar fill. The charge
	// constraint needs it: with a mixed ML/Thakkar system the split of a net
	// charge between the two regions is undefined.
	bool spherical_fill_used = false;
	// EEQ estimate of the charge sitting on the spherically filled atoms, and
	// how many there are. Used to say how wrong the neutral-fill assumption is.
	double filled_eeq_charge = 0.0;
	// The part of that charge the spherical fill can actually carry (an ion
	// must be tabulated for the element). The ML target is shifted by exactly
	// this, so predicted + filled still sums to the right number of electrons.
	double applied_fill_charge = 0.0;
	int n_filled = 0;
	SALTEDConfig config;
	int natoms;
	std::filesystem::path SALTED_DIR;
	std::filesystem::path coef_file;
	bool debug;
	std::vector<std::string> atomic_symbols{};
	std::unordered_map<std::string, ivec> atom_idx{};

	std::unordered_map<std::string, int> natom_dict{}, lmax{}, nmax{};
	SALTEDDescriptors v1, v2;
	// Both hyperparameter sets identical: v2 is conj(v1), never filled, equicomb conjugates on read
	bool v2_is_conj_of_v1 = false;
	//The symbol bookkeeping of setup_atomic_environment without the descriptors: atomic_symbols, atom_idx,
	//natom_dict and natoms of the current centres; returns featomic's sample selection
	std::vector<int32_t> collect_centres();
	//slice: a slice of a sliced prediction, whose featomic system is always cut to its centres' environment
	void setup_atomic_environment(const bool slice = false);

	vec weights{};
	std::unordered_map<std::string, salted_block> Vmat{};
	// Projector shapes for every species the model knows, present or not: the flat
	// weight vector is laid out over all of them, so absent widths shift the offsets
	std::unordered_map<std::string, std::array<size_t, 2>> proj_dims{};
	// Start of each present (species, l) block in that flat vector: n-major, one projector width per n
	std::unordered_map<std::string, size_t> weight_offset{};
	// A VERSION 4 file (PROJW) stores the projectors with the weights already folded in
	bool projector_folded = false;
	// VERSION 4, zeta = 1: ENVW holds VW^T F, the projector is in it (fold_salted_file)
	bool env_folded = false;
	// ENVW without REF0: no reference features, env_score stays -1 and the subgroup pick cannot move an atom
	bool env_unscored = false;
	// VERSION 4, zeta != 1: the (species, l) keys GENV holds G for, in place of features and projector
	std::unordered_map<std::string, SALTED_BINARY_FILE::block_ref> g_index{};
	// Held open for the whole prediction, indexed by (species, lambda)
	std::shared_ptr<SALTED_BINARY_FILE> model_file{};
	std::weak_ptr<SALTED_model_store> store{};
	// For -v: time and dataset bytes of the blocks read whole (CONFG, BASIS, WEIGH, WIG, AVERG, FPS)
	double eager_s = 0.0;
	size_t eager_bytes = 0;
	std::unordered_map<std::string, SALTED_BINARY_FILE::block_ref> feat_index{};
	std::unordered_map<std::string, SALTED_BINARY_FILE::block_ref> proj_index{};
	std::unordered_set<std::string> model_species{};
	std::unordered_map<std::string, int> Mspe{};
	std::unordered_map<int, std::vector<int64_t>> vfps{};
	std::unordered_map<int, vec> wigner3j{};
	std::unordered_map<std::string, salted_block> power_env_sparse{};
	// zeta = 1: the l = 0 reference features, FEATS before the projector goes in or REF0 of a folded file
	std::unordered_map<std::string, salted_block> ref0{};
	std::unordered_map<std::string, vec> av_coefs{};
	std::unordered_map<int, int> featsize{};

	featomic::SimpleSystem featomic_system;
	void read_model_data();
	// Drop the model matrices of one lambda; read_model_data() only indexes
	void free_model_lambda(const int lam);
	// (species+lambda key, projector, features)
	using lambda_blocks = std::vector<std::tuple<std::string, salted_block, salted_block>>;
	lambda_blocks read_model_lambda(const int lam);
	void install_model_lambda(lambda_blocks blocks, const int lam);

	vec predict();
};

// Writes the model `in` to `out` as VERSION 4: weights and features folded into ENVW (zeta = 1) or
// GENV + FEATL + PROJW (zeta != 1), which replace FEATS, PROJ and WEIGH
void fold_salted_file(const std::filesystem::path& in, const std::filesystem::path& out, const std::string& ref0_species = "");
// -SALTED_distance: the kernel novelty of every atom of xyz against model (file or folder) in the log and in
// <xyz stem>_salted_distance.csv in the working directory
std::vector<salted_novelty> salted_distance(const std::filesystem::path& model, const std::filesystem::path& xyz, const double eigcut, options& opt);

