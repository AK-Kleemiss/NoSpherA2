#ifdef NOSPHERA2_USE_GPU
#include "sf_gpu.h"
#endif
#include "pch.h"

#include "core/NoSpherA2.h"

namespace {

struct UT_Result {
	bool success;
	std::string message;
};

static const std::regex kNumberPattern(R"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)");
static const std::regex kGpuBackend(R"( on (CUDA|HIP)\b)");
static const std::regex kSweepCount(R"(^(E?MBIS (?:NOT )?converged) after \d+ iterations)");
static const std::regex kEqcConverge(R"(, \d+ iterations to re-converge$)");
static const std::regex kEqcMode(R"((; SCF iterations parent )\d.*$)");
static const std::regex kEqcRow(R"(\d+(\s+\S+\s+(?:ORCA gbw, re-converged in DUSK|DUSK \S+, seeded)))");
static const std::regex kResiduals(R"((E?MBIS (?:NOT )?converged .*with ).*?( and L:))");
static const std::regex kFitQuality(R"((candidate fit: degree=\d+ )RSS=\S+( R\^2=\S+) AIC=[^ ]+)");
static const std::regex kFieldCount(R"(^(Quadrature points sent along the field: )\d+)");

static std::vector<std::string> read_lines_stripped(const std::filesystem::path& path)
{
	std::ifstream f(path);
	std::vector<std::string> lines;
	std::string line;
	while (std::getline(f, line)) {
		if (!line.empty() && line.back() == '\r') {
			line.pop_back();
		}
		// Citation lines ("[QTAIM] Bader, ..., DOI 10.") are dropped so a new reference does not shift
		// every golden; CitationTests covers them.
		const bool is_citation = line.size() > 1 && line.front() == '[' &&
								 line.find(", DOI 10.") != std::string::npos;
		// "QTAIM basin field on the device: auto, ..." says which machine path ran and why, so it
		// differs between a machine with a GPU and one without while the results agree. Dropped the
		// same way.
		const bool is_placement = line.find(" on the host: ") != std::string::npos ||
								  line.find(" on the device: ") != std::string::npos;
		// "GPU in use: ... on CUDA" names the backend of the machine that ran; a HIP device runs the
		// same kernels, so the two compare as one and a golden made on either passes on both.
		if (line.rfind("GPU in use:", 0) == 0) {
			line = std::regex_replace(line, kGpuBackend, " on <gpu>");
		}
		// "MBIS converged after 64 iterations ...": the sweep count of the SQUAREM fixed point
		// moves with the thread count (reduction order) while the charges agree, so only it is masked.
		line = std::regex_replace(line, kSweepCount, "$1 after <n> iterations");
		// the residuals of its last sweep as well; the objective L stays
		line = std::regex_replace(line, kResiduals, "$1<residuals>$2");
		// residual sum of the curve fit to chi2(lambda) and its logarithm magnify the last digits of chi2,
		// which differ between compilers; R^2, the degree chosen and lambda* stay
		line = std::regex_replace(line, kFitQuality, "$1RSS=<rss>$2 AIC=<aic>");
		// the same for the SCF iterations in an EQC log (16 or 17 for a water fragment, by processor)
		line = std::regex_replace(line, kEqcConverge, ", <n> iterations to re-converge");
		line = std::regex_replace(line, kEqcMode, "$1<n>");
		line = std::regex_replace(line, kEqcRow, "<n>$1");
		// which points count as near a basin boundary turns on the last bits of the density, so the
		// count differs between ISAs (38500 vs 38938 for uh6) while the populations agree
		line = std::regex_replace(line, kFieldCount, "$1<n>");
		if (!line.empty() && !is_citation && !is_placement) {
			lines.push_back(line);
		}
	}
	return lines;
}

//the numbers of a line, each with one unit in its last printed digit
static std::vector<std::pair<double, double>> extract_floats(const std::string& line)
{
	std::vector<std::pair<double, double>> result;
	for (auto it = std::sregex_iterator(line.begin(), line.end(), kNumberPattern);
		 it != std::sregex_iterator();
		 ++it) {
		const std::string t = it->str();
		const size_t e = t.find_first_of("eE"), end = e == std::string::npos ? t.size() : e, dot = t.find('.');
		const int decimals = dot == std::string::npos ? 0 : static_cast<int>(end - dot) - 1, exponent = e == std::string::npos ? 0 : std::stoi(t.substr(e + 1));
		result.emplace_back(std::stod(t), std::pow(10.0, exponent - decimals));
	}
	return result;
}

static std::string normalize_whitespace(const std::string& s)
{
	std::istringstream iss(s);
	std::ostringstream oss;
	std::string token;
	bool first = true;
	while (iss >> token) {
		if (!first) {
			oss << ' ';
		}
		oss << token;
		first = false;
	}
	return oss.str();
}

static std::string make_skeleton(const std::string& line)
{
	return normalize_whitespace(std::regex_replace(line, kNumberPattern, "<num>"));
}

static bool numeric_line_matches(const std::string& expected,
	const std::string& actual,
	double rtol,
	double atol)
{
	const auto exp_nums = extract_floats(expected);
	const auto act_nums = extract_floats(actual);
	if (exp_nums.empty() || act_nums.empty() || exp_nums.size() != act_nums.size()) {
		return false;
	}
	if (make_skeleton(expected) != make_skeleton(actual)) {
		return false;
	}
	for (size_t i = 0; i < exp_nums.size(); ++i) {
		//one unit in the last digit is rounding; an integer without a unit to spare (a count, an index) has to be equal
		const double unit = std::max(exp_nums[i].second, act_nums[i].second);
		const double diff = std::abs(exp_nums[i].first - act_nums[i].first);
		const double allowed = std::max({ unit < 1.0 ? 1.01 * unit : 0.0, std::abs(act_nums[i].first) * rtol, atol });
		if (diff > allowed) {
			return false;
		}
	}
	return true;
}

static std::string compare_files_numeric(const std::filesystem::path& good_path,
	const std::filesystem::path& actual_path,
	double rtol,
	double atol)
{
	const auto expected = read_lines_stripped(good_path);
	const auto actual = read_lines_stripped(actual_path);

	std::ostringstream failures;
	bool bad = false;
	const size_t n = (expected.size() > actual.size()) ? expected.size() : actual.size();
	for (size_t i = 0; i < n; ++i) {
		if (i >= expected.size()) {
			failures << "  Extra line " << (i + 1) << " in actual: " << actual[i] << "\n";
			bad = true;
		}
		else if (i >= actual.size()) {
			failures << "  Missing line " << (i + 1) << ": " << expected[i] << "\n";
			bad = true;
		}
		else if (expected[i] == actual[i]) {
			continue;
		}
		else if (numeric_line_matches(expected[i], actual[i], rtol, atol)) {
			continue;
		}
		else {
			failures << "  Line " << (i + 1) << ":\n"
					 << "    expected: " << expected[i] << "\n"
					 << "    actual:   " << actual[i] << "\n";
			bad = true;
		}
	}
	return bad ? failures.str() : std::string{};
}

struct TomlTestDef {
	std::string directory;
	std::string goodFile;
	std::string actualFile;
	double rtol = 1e-4;  //relative; `rtol` and `atol` in tests.toml loosen it for one test, with the reason beside them
	double atol = 0.0;
	bool full = false;
	// Each entry is a flat list of CLI tokens to append after "-key".
	// For scalar args this is a single value; for array args this is N values.
	std::vector<std::pair<std::string, std::vector<std::string>>> args;
};

static std::string trim(std::string s)
{
	auto is_space = [](unsigned char c) { return std::isspace(c) != 0; };
	while (!s.empty() && is_space(static_cast<unsigned char>(s.front()))) {
		s.erase(s.begin());
	}
	while (!s.empty() && is_space(static_cast<unsigned char>(s.back()))) {
		s.pop_back();
	}
	return s;
}

static std::string unquote_if_needed(std::string v)
{
	v = trim(v);
	if (v.size() >= 2 && v.front() == '"' && v.back() == '"') {
		return v.substr(1, v.size() - 2);
	}
	return v;
}

static std::string strip_comment(const std::string& line)
{
	// TOML comments start with #, but ignore if inside a quoted string.
	bool in_quotes = false;
	for (size_t i = 0; i < line.size(); ++i) {
		char c = line[i];
		if (c == '"') {
			in_quotes = !in_quotes;
		}
		if (!in_quotes && c == '#') {
			return line.substr(0, i);
		}
	}
	return line;
}

static std::optional<std::string> parse_section_name(const std::string& line)
{
	// [section]
	auto t = trim(line);
	if (t.size() < 3 || t.front() != '[' || t.back() != ']') {
		return std::nullopt;
	}
	auto inner = t.substr(1, t.size() - 2);
	inner = trim(inner);
	if (inner.empty()) {
		return std::nullopt;
	}
	return inner;
}

static std::optional<std::pair<std::string, std::string>> parse_kv(const std::string& line)
{
	// key = value
	auto pos = line.find('=');
	if (pos == std::string::npos) {
		return std::nullopt;
	}

	std::string key = trim(line.substr(0, pos));
	std::string value = trim(line.substr(pos + 1));
	if (key.empty() || value.empty()) {
		return std::nullopt;
	}
	return std::make_pair(key, value);
}

static bool is_array_start(const std::string& v)
{
	auto t = trim(v);
	return !t.empty() && t.front() == '[';
}

static bool is_array_end(const std::string& v)
{
	auto t = trim(v);
	return !t.empty() && t.back() == ']';
}

static std::vector<std::string> split_array_items(const std::string& inner)
{
	// Minimal TOML array splitting: handles quoted strings and numbers/bools.
	// No nested arrays.
	std::vector<std::string> out;
	std::string cur;
	bool in_quotes = false;
	for (size_t i = 0; i < inner.size(); ++i) {
		char c = inner[i];
		if (c == '"') {
			in_quotes = !in_quotes;
			cur.push_back(c);
			continue;
		}
		if (!in_quotes && c == ',') {
			auto tok = trim(cur);
			if (!tok.empty()) {
				out.push_back(unquote_if_needed(tok));
			}
			cur.clear();
			continue;
		}
		cur.push_back(c);
	}
	auto tok = trim(cur);
	if (!tok.empty()) {
		out.push_back(unquote_if_needed(tok));
	}
	return out;
}

static std::optional<std::vector<std::string>> parse_array_value(std::string value,
	std::istream& in)
{
	// Supports:
	//   key = [1, 2, 3]
	//   key = [
	//     "a",
	//     1,
	//   ]
	value = strip_comment(value);
	value = trim(value);
	if (!is_array_start(value)) {
		return std::nullopt;
	}

	std::string buf = value;
	while (!is_array_end(buf)) {
		std::string more;
		if (!std::getline(in, more)) {
			break;
		}
		more = strip_comment(more);
		more = trim(more);
		if (more.empty()) {
			continue;
		}
		buf += " " + more;
	}

	auto t = trim(buf);
	if (t.size() < 2 || t.front() != '[' || t.back() != ']') {
		return std::nullopt;
	}
	auto inner = t.substr(1, t.size() - 2);
	inner = trim(inner);
	if (inner.empty()) {
		return std::vector<std::string>{};
	}
	return split_array_items(inner);
}

static std::optional<TomlTestDef> load_test_def_from_toml(const std::filesystem::path& toml_path,
	const std::string& test_name)
{
	std::ifstream in(toml_path);
	if (!in) {
		return std::nullopt;
	}

	const std::string section_main = test_name;
	const std::string section_args = test_name + ".args";

	enum class Mode { None, InMain, InArgs };
	Mode mode = Mode::None;

	TomlTestDef def;
	// Defaults from [defaults] in tests/tests.toml, mirrored here.
	def.args.emplace_back("all_charges", std::vector<std::string>{"true"});
	def.args.emplace_back("no_date", std::vector<std::string>{"true"});
	// The integration grid weights went to the GPU by default, which adds a line to
	// the log on a machine with a card and none on a machine without, so every
	// reference log here matched on one kind of machine and failed on the other.
	// Pin the CPU path the way the fp32/fp64 tests pin theirs; the tests that want
	// the device pass -gpu_grid themselves and, coming after this one, win.
	def.args.emplace_back("no_gpu_grid", std::vector<std::string>{"true"});
	std::string line;
	while (std::getline(in, line)) {
		line = strip_comment(line);
		line = trim(line);
		if (line.empty()) {
			continue;
		}

		if (auto sec = parse_section_name(line); sec.has_value()) {
			if (sec.value() == section_main) {
				mode = Mode::InMain;
			} else if (sec.value() == section_args) {
				mode = Mode::InArgs;
			} else {
				mode = Mode::None;
			}
			continue;
		}

		auto kv = parse_kv(line);
		if (!kv.has_value()) {
			continue;
		}

		const std::string key = kv->first;
		std::string value = kv->second;

		if (mode == Mode::InMain) {
			if (key == "directory") {
				def.directory = unquote_if_needed(value);
			} else if (key == "good") {
				def.goodFile = unquote_if_needed(value);
			} else if (key == "actual") {
				def.actualFile = unquote_if_needed(value);
			}
			else if (key == "rtol") {
				def.rtol = std::stod(value);
			}
			else if (key == "atol") {
				def.atol = std::stod(value);
			} else if (key == "full") {
				auto v = unquote_if_needed(value);
				def.full = (v == "true" || v == "True" || v == "1");
			}
		} else if (mode == Mode::InArgs) {
			// Scalars or arrays.
			if (auto arr = parse_array_value(value, in); arr.has_value()) {
				std::vector<std::string> vals;
				vals.reserve(arr->size());
				for (const auto& v : *arr) {
					vals.push_back(unquote_if_needed(v));
				}
				def.args.emplace_back(key, vals);
			} else {
				def.args.emplace_back(key, std::vector<std::string>{unquote_if_needed(value)});
			}
		}
	}

	if (def.directory.empty()) {
		return std::nullopt;
	}

	return def;
}

static UT_Result run_inprocess_test(const std::filesystem::path& repo_root,
	const std::string& test_name)
{
	const auto toml_path = repo_root / "tests" / "tests.toml";
	auto def_opt = load_test_def_from_toml(toml_path, test_name);
	if (!def_opt.has_value()) {
		return UT_Result{false, "Test definition not found for test '" + test_name + "'"};
	}

	const auto test_src_dir = repo_root / "tests" / def_opt->directory;
	if (!std::filesystem::exists(test_src_dir)) {
		return UT_Result{false, "Test source directory does not exist: " + test_src_dir.string()};
	}

	// Build argv: NoSpherA2 -key value...
	std::vector<std::string> argv_storage;
	argv_storage.emplace_back("NoSpherA2");
	for (const auto& kv : def_opt->args) {
		const std::string flag = "-" + kv.first;
		argv_storage.emplace_back(flag);
		for (const auto& val : kv.second) {
			if (val == "true" || val == "True" || val == "") {
				// flag-only semantics: keep just -key
				continue;
			}
			if (val == "false" || val == "False") {
				// omit false values
				continue;
			}
			argv_storage.emplace_back(val);
		}
	}

	std::vector<char*> argv;
	argv.reserve(argv_storage.size() + 1);
	for (auto& s : argv_storage) {
		argv.push_back(s.data());
	}
	argv.push_back(nullptr);

	const auto old_cwd = std::filesystem::current_path();
	// Move to the directory of the test:
	std::filesystem::current_path(test_src_dir);
	int rc = run_app(static_cast<int>(argv_storage.size()), argv.data());
	std::filesystem::current_path(old_cwd);
	if (rc != 0) {
		return UT_Result{false, "Test failed with error code: " + std::to_string(rc)};
	}

	std::filesystem::path out_file = test_src_dir / "NoSpherA2.log";
	if (!def_opt->actualFile.empty()) {
		out_file = test_src_dir / def_opt->actualFile;
	}

	if (!std::filesystem::exists(out_file)) {
		return UT_Result{false, "Output file does not exist: " + out_file.string()};
	}

	const std::string good_name = def_opt->goodFile.empty() ? (test_name + ".good") : def_opt->goodFile;
	const auto good_path = test_src_dir / good_name;

	if (!std::filesystem::exists(good_path)) {
		return UT_Result{false, "Good file does not exist: " + good_path.string()};
	}

	const auto diff = compare_files_numeric(good_path, out_file, def_opt->rtol, def_opt->atol);
	if (!diff.empty()) {
		return UT_Result{false, "Logfile location: " + out_file.string() + "\nFiles differ: " + diff};
	}

	return UT_Result{true, ""};
}

} // namespace

namespace NoSpherA2Integration {

static std::filesystem::path repo_root;
std::filesystem::path get_repo_root()
{
	if (repo_root.empty()) {
		repo_root = nos_test_repo_root();
	}
	return repo_root;
}
TEST(TomlIntegrationTests, AlanineOcc)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "alanine_occ");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, AlanineIntegratedOcc)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "alanine_integrated_occ");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, CcsdOccWater)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ccsd_occ_water");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, CcsdOrcaNat)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ccsd_orca_nat");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, CcsdTOccWater)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ccsd_t_occ_water");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, CcsdTOrcaAutoci)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ccsd_t_orca_autoci");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, Mp2OccWater)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "mp2_occ_water");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, Mp2OrcaNat)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "mp2_orca_nat");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, Mp4OccWater)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "mp4_occ_water");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, DisorderTHPP)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "disorder_THPP");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, P1_test_XCW)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_test_XCW");
	EXPECT_TRUE(result.success) << result.message;
}

// The other subset goldens read the stored integrals P1_test_XCW saves; outside ctest's fixture order they make them first
static void ensure_p1_eri()
{
	if (!std::filesystem::exists(get_repo_root() / "tests" / "P1_test" / "p1_eri.bin"))
		run_inprocess_test(get_repo_root(), "P1_test_XCW");
}

// Longer lambda scan (6 requested steps vs. P1_test_XCW's 2), with
// `gaussian_halt` in its settings file so the Gaussian halting criterion
// (tests/P1_test/XCW_plan.md) gets exercised against a real trajectory
// instead of two points; A^2 still falls at 0.05 in the F-weighted cases, so
// those extend themselves to twelve steps. Tens of seconds per case (a fresh
// SCF plus warm-started XCW steps): some seconds each on 16 threads.
// GPU variants run whenever the runtime finds a device, not behind an environment variable, so a path is never left untested.
static bool gpu_device_present()
{
#ifdef NOSPHERA2_USE_GPU
	return sf_gpu_available();
#else
	return false;
#endif
}

// The grid-weight kernel is bit-identical to the CPU path, so it is held to the CPU reference.
TEST(TomlIntegrationTests, sucrose_SF_gpu_grid)
{
	if (!gpu_device_present()) {
		GTEST_SKIP() << "No GPU device present; the -gpu_grid path cannot run here";
	}
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_SF_gpu_grid");
	EXPECT_TRUE(result.success) << result.message;
}

// Each sincos kernel pinned by flag (on Auto the card picks one for both tests), both held to the CPU reference.
TEST(TomlIntegrationTests, sucrose_SF_gpu_fp64)
{
	if (!gpu_device_present()) {
		GTEST_SKIP() << "No GPU device present; the -gpu_fp64 path cannot run here";
	}
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_SF_gpu_fp64");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, sucrose_SF_gpu_fp32)
{
	if (!gpu_device_present()) {
		GTEST_SKIP() << "No GPU device present; the -gpu_fp32 path cannot run here";
	}
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_SF_gpu_fp32");
	EXPECT_TRUE(result.success) << result.message;
}

// The grid block GEMMs run in single precision on the device, which moves the energies, hence its own reference.
TEST(TomlIntegrationTests, P1_test_XCW_gpu)
{
	if (!gpu_device_present()) {
		GTEST_SKIP() << "No GPU device present; the -gpu_itensor path cannot run here";
	}
	ensure_p1_eri();
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_test_XCW_gpu");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, P1_test_XCW_full)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_test_XCW_full");
	EXPECT_TRUE(result.success) << result.message;
}

// `weighted` variant of P1_test_XCW (2 lambda steps): fits against
// the 1/|H|^2-weighted residual self-energy criterion instead of the
// classical GoF^2 (see Src/core/xcw/xcw_halting.h and structure_factors::ensure_inv_H2_weights).
TEST(TomlIntegrationTests, P1_test_XCW_h2)
{
	ensure_p1_eri();
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_test_XCW_h2");
	EXPECT_TRUE(result.success) << result.message;
}

// `weighted` variant of P1_test_XCW_full.
TEST(TomlIntegrationTests, P1_test_XCW_h2_full)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_test_XCW_h2_full");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, P1_F2_test_XCW)
{
	ensure_p1_eri();
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_F2_test_XCW");
	EXPECT_TRUE(result.success) << result.message;
}

// -xcw_incremental builds the Fock two-electron part from the difference density on stored integrals;
// the goldens equal the full builds to SCF convergence, so a broken segment skip shows here.
TEST(TomlIntegrationTests, P1_test_XCW_incremental)
{
	ensure_p1_eri();
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_test_XCW_incremental");
	EXPECT_TRUE(result.success) << result.message;
}

// -twin under XCW: the twin mates widen the table only, the fit (lambda table) is P1_test_XCW's
TEST(TomlIntegrationTests, P1_test_XCW_twin)
{
	ensure_p1_eri();
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_test_XCW_twin");
	EXPECT_TRUE(result.success) << result.message;
}

// -xcw_casci: the CI weights of H2's (2,2) space over fixed lambda-0 orbitals, scanned in lambda
TEST(TomlIntegrationTests, ci_xcw_h2)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ci_xcw_h2");
	EXPECT_TRUE(result.success) << result.message;
}

// -xcw_excited: the population of H2's CIS root 0 against CASCI truth, p = 0.313667
TEST(TomlIntegrationTests, ci_xcw_h2_excited)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ci_xcw_h2_excited");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, P1_F2_test_XCW_full)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_F2_test_XCW_full");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, P1_F2_test_XCW_h2)
{
	ensure_p1_eri();
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_F2_test_XCW_h2");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, P1_F2_test_XCW_h2_full)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "P1_F2_test_XCW_h2_full");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, Fractal)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "fractal");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, EqcEthane)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "eqc_ethane");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, EqcWaterFAndGShells)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "eqc_water_fg");
	EXPECT_TRUE(result.success) << result.message;
}

//Mode 1 with a functional and charged fragments: CH3F -> CH3+ + F-, PBE0/def2-SVP
TEST(TomlIntegrationTests, EqcCh3fHeterolyticPbe0)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "eqc_ch3f_pbe0");
	EXPECT_TRUE(result.success) << result.message;
}

//Mode 2 on the same reaction, every term read from ORCA wfx files
TEST(TomlIntegrationTests, EqcCh3fFromWfx)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "eqc_ch3f_wfx");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, GrownWater)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "grown_water");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, HybridMode)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "Hybrid_mode");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, MalbacSfEcp)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "malbac_SF_ECP");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, Properties)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "properties");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, IntermolecularNCI)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "intermolecular_nci");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, Fukui)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "fukui");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, EliSpinCh3)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "eli_spin_ch3");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, FukuiPBC)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "fukui_pbc");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RiFit)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ri_fit");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RiFitMultipoles)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ri_fit_multipoles");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RubredoxinCmtc)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "rubredoxin_cmtc");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RubredoxinCmtcTshb)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "rubredoxin_cmtc_tshb");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SaltedFillTshb)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SALTED_fill_tshb");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, HybridOrbitallessTshb)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "Hybrid_orbitalless_tshb");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SaltedDisorderTshb)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SALTED_disorder_tshb");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SALTED)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SALTED");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SaltedNoChargeCorrection)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SALTED_no_charge_correction");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SaltedDistance)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SALTED_distance");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SucroseIAM)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_IAM");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SucrosePtb)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_ptb");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SucrosePtbNoEcp)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_ptb_no_ECP");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SucroseSF)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_SF");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SucroseTwin)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "sucrose_twin");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, WfnReading)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "wfn_reading");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, FchkConversion)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "fchk_conversion");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, TFVC)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "TFVC");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, TFVCEcp)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "TFVC_ECP");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, EcpAutoCore)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ECP_auto_core");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, HgI2Ecp)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "HgI2_ECP");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, HgI2EcpAuto)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "HgI2_ECP_auto");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, HgI2EcpMtc)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "HgI2_ECP_mtc");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, HgI2EcpMtcAuto)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "HgI2_ECP_mtc_auto");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RGBI_Groups_NH3BH3_sym)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "RGBI_Groups_NH3BH3_sym");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RGBI_Groups_NH3BH3_sym_ANO)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "RGBI_Groups_NH3BH3_sym_ANO");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RGBI_NH3Li)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "RGBI_NH3Li");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, ELI_NH3Li)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ELI_NH3Li");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, ELI_NH3Li_RI)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ELI_NH3Li_RI");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, ELI_HgH2_ECP)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ELI_HgH2_ECP");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, ELI_UH6)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ELI_UH6");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, ELI_contributions_epoxide)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ELI_contributions_epoxide");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, COBI_epoxide)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "COBI_epoxide");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, PIO_epoxide)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "PIO_epoxide");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RGBI_NH3Li_ANO)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "RGBI_NH3Li_ANO");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RGBI_NH3Li_direct)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "RGBI_NH3Li_direct");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, QTAIM_NH3Li)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "QTAIM_NH3Li");
	EXPECT_TRUE(result.success) << result.message;
}
TEST(TomlIntegrationTests, cube_rho)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_rho");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_esp)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_esp");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_elf)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_elf");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_energy_density)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_energy_density");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_lol)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_lol");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, topology_energy_densities)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "topology_energy_densities");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, interaction_energies_json)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "interaction_energies_json");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_hirsh)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_hirsh");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_MO)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_MO");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, esp_isosurface)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "esp_isosurface");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, density_difference)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "density_difference");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, dipole_moments)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "dipole_moments");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, laplacian_bonds)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "laplacian_bonds");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, laplacian_bond_paths)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "laplacian_bond_paths");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, convert_to_47)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "convert_to_47");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, tscb_to_tsc)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "tscb_to_tsc");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, merge_tscs)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "merge_tscs");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, merge_tscs_nocheck)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "merge_tscs_nocheck");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SF_becke)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SF_becke");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SF_mbis)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SF_mbis");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SF_embis)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SF_embis");
	EXPECT_TRUE(result.success) << result.message;
}

// The epoxide tests again on the ORCA 7.0.0 (gbw format v3) wavefunction in tests/epoxide_gbw_orca7
TEST(TomlIntegrationTests, RiFit_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ri_fit_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, RiFitMultipoles_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ri_fit_multipoles_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, ELI_contributions_epoxide_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ELI_contributions_epoxide_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_rho_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_rho_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_esp_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_esp_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_elf_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_elf_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_hirsh_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_hirsh_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, cube_MO_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "cube_MO_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, esp_isosurface_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "esp_isosurface_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, dipole_moments_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "dipole_moments_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, laplacian_bonds_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "laplacian_bonds_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, laplacian_bond_paths_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "laplacian_bond_paths_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, convert_to_47_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "convert_to_47_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SF_becke_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SF_becke_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SF_mbis_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SF_mbis_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SF_embis_orca7)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SF_embis_orca7");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, hirshfeld_surface)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "hirshfeld_surface");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, polarizabilities)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "polarizabilities");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, gbw2wfn)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "gbw2wfn");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SALTED_write_coefs)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SALTED_write_coefs");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, SALTED_coef_file)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "SALTED_coef_file");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, QTAIM_NiCO4)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "QTAIM_NiCO4");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, ELI_NiCO4)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "ELI_NiCO4");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, NPA_Au2Br2)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "NPA_Au2Br2");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, IBO_cube_epoxide)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "IBO_cube_epoxide");
	EXPECT_TRUE(result.success) << result.message;
}

TEST(TomlIntegrationTests, NBO_cube_epoxide)
{
	const UT_Result result = run_inprocess_test(get_repo_root(), "NBO_cube_epoxide");
	EXPECT_TRUE(result.success) << result.message;
}
}
