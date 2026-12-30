#pragma once

#include "convenience.h"

#include <cctype>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <type_traits>
#include <unordered_set>
#include "atoms.h"

using ScattererLabel = std::variant<std::string, atomID>;
using ScattererLabels = std::vector<ScattererLabel>;

// CCTBX smtbx::structure_factors::table_based::table_reader reads each
// SCATTERER_IDS entry as a raw scatterer_id_big (three int32 coordinates,
// one int16 data field, Z, and reserved), i.e. exactly 16 bytes.
static_assert(sizeof(atomID) == 16,
	"atomID must remain binary-compatible with CCTBX scatterer_id_big");

template <typename T>
concept ScattererValue =
std::same_as<std::remove_cv_t<T>, std::string> ||
std::same_as<std::remove_cv_t<T>, atomID> ||
std::same_as<std::remove_cv_t<T>, ScattererLabel>;

template <typename numtype_index, typename numtype>
class tsc_block
{
private:
	cvec2 sf_;                                         // [scatterer][reflection]
	ScattererLabels scatterers_;
	std::vector<std::vector<numtype_index>> indices_; // [dimension][reflection]
	std::string header_;
	bool anomalous_dispersion_ = false;

	static constexpr const char* nan_message_ = "NaN in SF!";

	//std::isnan, not x != x: /fp:fast (NoSpherA2Optimizations.cmake) folds the self-compare to false
	static bool has_nan(const cdouble& value)
	{
		return std::isnan(value.real()) || std::isnan(value.imag());
	}

	static bool has_nan(const cvec& row)
	{
		return std::any_of(row.begin(), row.end(), [](const cdouble& value) { return has_nan(value); });
	}

	//an atomID is the atom, so a repeated one is dropped; two atoms (disorder parts) can share a label, so that one is refused
	static bool is_first(std::unordered_set<ScattererLabel>& seen, const ScattererLabel& key)
	{
		if (seen.insert(key).second)
			return true;
		if (std::holds_alternative<std::string>(key))
			throw std::runtime_error("Scatterer label " + std::get<std::string>(key) + " occurs more than once in one table");
		std::cout << "Warning: Duplicate scatterer: " << std::get<atomID>(key) << "\n";
		return false;
	}

	//the first of a repeated key stays, a later one goes with its row
	void drop_duplicate_scatterers()
	{
		if (sf_.size() != scatterers_.size())
			return; // left to validate_dimensions()
		std::unordered_set<ScattererLabel> seen;
		seen.reserve(scatterers_.size());
		std::size_t kept = 0;
		for (std::size_t i = 0; i < scatterers_.size(); ++i)
		{
			if (!is_first(seen, scatterers_[i]))
				continue;
			if (kept != i)
			{
				scatterers_[kept] = std::move(scatterers_[i]);
				sf_[kept] = std::move(sf_[i]);
			}
			++kept;
		}
		scatterers_.resize(kept);
		sf_.resize(kept);
	}

	static bool header_has_AD(const std::string& header)
	{
		std::istringstream input(header);
		std::string line;
		while (getline_universal(input, line))
			if (line.starts_with("AD:"))
			{
				const std::size_t at = line.find_first_not_of(" \t", 3);
				return at != std::string::npos && (line[at] == 'T' || line[at] == 't');
			}
		return false;
	}

	static cvec2 copy_and_validate_sf(
		const std::vector<std::vector<numtype>>& given_sf)
	{
		cvec2 result(given_sf.size());
		bool bad = false;

#pragma omp parallel for reduction(||:bad)
		for (int i = 0; i < static_cast<int>(given_sf.size()); ++i)
		{
			result[i].assign(given_sf[i].begin(), given_sf[i].end());
			bad = bad || has_nan(result[i]);
		}
		//not in the loop: exit() from a thread of the team hangs the process
		err_checkf(!bad, nan_message_, std::cout);
		return result;
	}

	static std::vector<std::vector<numtype_index>> copy_indices(
		const std::vector<std::vector<numtype_index>>& given_indices)
	{
		return given_indices;
	}

	template <typename ReflectionRange>
	static std::vector<std::vector<numtype_index>> convert_indices(
		const ReflectionRange& given_indices)
	{
		std::vector<std::vector<numtype_index>> result(3);
		for (auto& dimension : result)
			dimension.reserve(given_indices.size());

		for (const auto& hkl : given_indices)
		{
			for (std::size_t dimension = 0; dimension < 3; ++dimension)
			{
				result[dimension].push_back(
					static_cast<numtype_index>(hkl[dimension]));
			}
		}
		return result;
	}

	template <ScattererValue Label, typename IndexInput>
	void initialize(
		const std::vector<std::vector<numtype>>& given_sf,
		const std::vector<Label>& given_scatterers,
		const IndexInput& given_indices,
		std::string given_header)
	{
		sf_ = copy_and_validate_sf(given_sf);
		scatterers_.assign(given_scatterers.begin(), given_scatterers.end());
		drop_duplicate_scatterers();

		if constexpr (std::same_as<
			std::remove_cvref_t<IndexInput>,
			std::vector<std::vector<numtype_index>>>)
		{
			indices_ = copy_indices(given_indices);
		}
		else
		{
			indices_ = convert_indices(given_indices);
		}

		header_ = std::move(given_header);
		anomalous_dispersion_ = header_has_AD(header_);
	}

	[[nodiscard]] bool uses_ids() const
	{
		return !scatterers_.empty() &&
			std::holds_alternative<atomID>(scatterers_.front());
	}

	void validate_uniform_scatterer_type() const
	{
		if (scatterers_.empty())
			return;

		const std::size_t expected_index = scatterers_.front().index();
		const bool uniform = std::all_of(
			scatterers_.begin(), scatterers_.end(),
			[expected_index](const ScattererLabel& value)
			{
				return value.index() == expected_index;
			});

		if (!uniform)
			throw std::runtime_error("Scatterer list contains mixed labels and IDs");
	}

	void validate_dimensions() const
	{
		if (indices_.size() != 3)
			throw std::runtime_error("TSC index array must contain exactly three dimensions");

		if (sf_.size() != scatterers_.size())
			throw std::runtime_error("Scatterer and structure-factor counts differ");

		if (indices_[0].size() != indices_[1].size() ||
			indices_[1].size() != indices_[2].size())
		{
			throw std::runtime_error("TSC index dimensions have different lengths");
		}

		const std::size_t reflections = indices_[0].size();
		for (const auto& row : sf_)
		{
			if (row.size() != reflections)
				throw std::runtime_error("Structure-factor rows have inconsistent lengths");
		}
	}

	static void check_stream(const std::ios& stream, const char* message)
	{
		if (!stream)
			throw std::runtime_error(message);
	}

	template <typename T>
	static void write_scalar(std::ostream& out, const T& value)
	{
		out.write(reinterpret_cast<const char*>(&value), sizeof(T));
		check_stream(out, "Failed to write binary TSC value");
	}

	template <typename T>
	static T read_scalar(std::istream& in)
	{
		T value{};
		in.read(reinterpret_cast<char*>(&value), sizeof(T));
		check_stream(in, "Failed to read binary TSC value");
		return value;
	}

	static void write_bytes(
		std::ostream& out,
		const char* data,
		std::size_t size)
	{
		if (size == 0)
			return;
		out.write(data, static_cast<std::streamsize>(size));
		check_stream(out, "Failed to write binary TSC payload");
	}

	static std::string read_bytes(std::istream& in, std::size_t size)
	{
		std::string result(size, '\0');
		if (size != 0)
		{
			in.read(result.data(), static_cast<std::streamsize>(size));
			check_stream(in, "Failed to read binary TSC payload");
		}
		return result;
	}

	static std::int32_t checked_binary_size(
		const std::size_t size,
		const char* description)
	{
		if (size > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
			throw std::runtime_error(std::string(description) + " exceeds the 32-bit TSCB limit");
		return static_cast<std::int32_t>(size);
	}

	void write_scatterer_text(std::ostream& out) const
	{
		validate_uniform_scatterer_type();

		if (uses_ids())
		{
			out << "\nSCATTERER_IDS:" << std::hex;
			for (const auto& scatterer : scatterers_)
				out << ' ' << std::get<atomID>(scatterer).to_hex_string();
			out << std::dec;
		}
		else
		{
			out << "\nSCATTERERS:";
			for (const auto& scatterer : scatterers_)
				out << ' ' << std::get<std::string>(scatterer);
		}
	}

	void write_binary_scatterers(std::ostream& out) const
	{
		validate_uniform_scatterer_type();

		std::string payload;
		std::int32_t payload_size;
		if (uses_ids())
		{
			payload.resize(scatterers_.size() * sizeof(atomID));
			char* destination = payload.data();
			for (const auto& scatterer : scatterers_)
			{
				std::memcpy(destination, &std::get<atomID>(scatterer), sizeof(atomID));
				destination += sizeof(atomID);
			}
			payload_size = checked_binary_size(scatterers_.size(), "Scatterer count");
		}
		else
		{
			for (std::size_t i = 0; i < scatterers_.size(); ++i)
			{
				payload += std::get<std::string>(scatterers_[i]);
				if (i + 1 < scatterers_.size()) {
					payload.push_back(' ');
				}
			}
			payload_size = checked_binary_size(payload.size(), "Scatterer payload");
		}
		write_scalar(out, payload_size);
		write_bytes(out, payload.data(), payload.size());
	}

	[[nodiscard]] std::string binary_header() const
	{
		std::istringstream input(header_);
		std::string result = uses_ids() ? "SCATTERER_IDS" : "";
		std::string line;

		// The scatterer encoding is a property of the data, rather than a
		// caller-supplied header detail. Remove any stale marker; the
		// matching marker, when needed, was written as the first line above.
		while (getline_universal(input, line))
		{
			if (line == "SCATTERER_IDS")
				continue;

			if (!result.empty())
				result.push_back('\n');
			result += line;
		}

		return result;
	}

	void read_binary_scatterers(std::istream& in)
	{
		const std::int32_t count = read_scalar<std::int32_t>(in);
		if (count < 0)
			throw std::runtime_error("Negative scatterer payload size in TSCB file");
		scatterers_.clear();

		const bool id_payload =
			header_.find("SCATTERER_IDS") != std::string::npos;

		if (id_payload)
		{
			const std::string payload = read_bytes(in, count * sizeof(atomID));
			scatterers_.reserve(count);
			for (std::size_t i = 0; i < count; ++i)
			{
				atomID id{};
				std::memcpy(
					&id,
					payload.data() + i * sizeof(atomID),
					sizeof(id));
				scatterers_.emplace_back(id);
			}
		}
		else
		{
			const std::string payload = read_bytes(in, count * sizeof(char));
			const svec labels = split_string<std::string>(payload, " ");
			scatterers_.insert(scatterers_.end(), labels.begin(), labels.end());
		}
	}

	template <typename IndexWriter>
	void write_text_file(
		const std::filesystem::path& cif,
		const std::filesystem::path& name,
		IndexWriter&& write_index) const
	{
		validate_dimensions();

		std::ofstream out(name);
		check_stream(out, "Failed to open TSC file for writing");

		out << "TITLE: " << cif.stem().string()
			<< "\nSYMM: expanded";
		if (anomalous_dispersion_)
			out << "\nAD: TRUE";

		write_scatterer_text(out);
		out << "\nDATA:\n";

		// %.8e through to_chars, byte-identical to the stream's scientific/8; chunks of about 4 MB per thread, written in order
		const std::size_t nr = reflection_size(), rows = std::max<std::size_t>(1, (4u << 20) / (32 * sf_.size() + 64));
		const int nt = std::max(1, omp_get_max_threads());
		std::vector<std::string> text(nt);
		for (std::size_t r0 = 0; r0 < nr; r0 += nt * rows)
		{
#pragma omp parallel for schedule(static, 1)
			for (int t = 0; t < nt; t++)
			{
				std::string& s = text[t];
				s.clear();
				char buf[320];   // DBL_MAX in fixed, 3 decimals: 314 characters
				const std::size_t end = std::min(nr, r0 + (t + 1) * rows);
				for (std::size_t r = r0 + t * rows; r < end; r++)
				{
					for (int d = 0; d < 3; d++)
					{
						write_index(s, buf, indices_[d][r]);
						s.push_back(' ');
					}
					for (const auto& row : sf_)
					{
						s.append(buf, std::to_chars(buf, buf + sizeof(buf), std::real(row[r]), std::chars_format::scientific, 8).ptr);
						s.push_back(',');
						s.append(buf, std::to_chars(buf, buf + sizeof(buf), std::imag(row[r]), std::chars_format::scientific, 8).ptr);
						s.push_back(' ');
					}
					s.push_back('\n');
				}
			}
			for (int t = 0; t < nt; t++)
				out.write(text[t].data(), text[t].size());
		}
	}

	void verify_compatible_reflections(
		const tsc_block& rhs,
		std::ostream& log) const
	{
		err_checkf(
			reflection_size() == rhs.reflection_size(),
			"Inconsistent number of reflections!",
			log);

		for (std::size_t reflection = 0;
			reflection < reflection_size();
			++reflection)
		{
			for (std::size_t dimension = 0; dimension < 3; ++dimension)
			{
				err_checkf(
					indices_[dimension][reflection] ==
					rhs.indices_[dimension][reflection],
					"Mismatch in indices in append!",
					log);
			}
		}
	}

	template <typename Block>
	void append_impl(Block&& rhs, std::ostream& log)
	{
		if (reflection_size() == 0)
		{
			*this = std::forward<Block>(rhs);
			return;
		}
		if (rhs.reflection_size() == 0)
			return;

		verify_compatible_reflections(rhs, log);

		std::unordered_set<ScattererLabel> existing(
			scatterers_.begin(), scatterers_.end());

		for (std::size_t i = 0; i < rhs.scatterers_.size(); ++i)
		{
			if (!existing.insert(rhs.scatterers_[i]).second)
			{
				std::cout << "Warning: Duplicate scatterer in append: ";
				std::visit([](const auto& value) { std::cout << value; }, rhs.scatterers_[i]);
				std::cout << "\n";
				continue;
			}

			if constexpr (std::is_rvalue_reference_v<Block&&>)
			{
				scatterers_.push_back(std::move(rhs.scatterers_[i]));
				sf_.push_back(std::move(rhs.sf_[i]));
			}
			else
			{
				scatterers_.push_back(rhs.scatterers_[i]);
				sf_.push_back(rhs.sf_[i]);
			}
		}

		validate_dimensions();
	}

public:
	tsc_block() = default;
	~tsc_block() = default;
	tsc_block(const tsc_block&) = default;
	tsc_block(tsc_block&&) noexcept = default;
	tsc_block& operator=(const tsc_block&) = default;
	tsc_block& operator=(tsc_block&&) noexcept = default;

	template <ScattererValue Label>
	tsc_block(
		const std::vector<std::vector<numtype>>& given_sf,
		const std::vector<Label>& given_scatterers,
		const std::vector<std::vector<numtype_index>>& given_indices,
		std::string given_header = {})
	{
		initialize(
			given_sf,
			given_scatterers,
			given_indices,
			std::move(given_header));
	}

	template <ScattererValue Label>
	tsc_block(
		const std::vector<std::vector<numtype>>& given_sf,
		const std::vector<Label>& given_scatterers,
		const hkl_list& given_indices,
		std::string given_header = {})
	{
		initialize(
			given_sf,
			given_scatterers,
			given_indices,
			std::move(given_header));
	}

	template <ScattererValue Label>
	tsc_block(
		const std::vector<std::vector<numtype>>& given_sf,
		const std::vector<Label>& given_scatterers,
		const hkl_list_d& given_indices,
		std::string given_header = {})
	{
		initialize(
			given_sf,
			given_scatterers,
			given_indices,
			std::move(given_header));
	}

	explicit tsc_block(const std::filesystem::path& file_name)
	{
		std::ifstream in(file_name, std::ios::binary);
		check_stream(in, "Failed to open TSCB file");

		const std::int32_t header_size = read_scalar<std::int32_t>(in);
		if (header_size < 0)
			throw std::runtime_error("Negative header size in TSCB file");
		header_ = read_bytes(in, static_cast<std::size_t>(header_size));
		anomalous_dispersion_ = header_has_AD(header_);

		read_binary_scatterers(in);

		const std::int32_t reflection_count = read_scalar<std::int32_t>(in);
		if (reflection_count < 0)
			throw std::runtime_error("Negative reflection count in TSCB file");
		if (reflection_count == 0)
			throw std::runtime_error("TSCB file contains no reflections");
		indices_.assign(3, {});
		for (auto& dimension : indices_)
			dimension.reserve(static_cast<std::size_t>(reflection_count));

		sf_.assign(scatterers_.size(), {});
		for (auto& row : sf_)
			row.reserve(static_cast<std::size_t>(reflection_count));

		for (std::int32_t reflection = 0;
			reflection < reflection_count;
			++reflection)
		{
			for (std::size_t dimension = 0; dimension < 3; ++dimension)
				indices_[dimension].push_back(read_scalar<numtype_index>(in));

			for (auto& row : sf_)
				row.push_back(read_scalar<std::complex<double>>(in));
		}

		// A valid TSCB stream should be consumed exactly here. Trailing bytes
		// indicate an incompatible layout (for example, wrong HKL index width).
		if (in.peek() != std::char_traits<char>::eof())
			throw std::runtime_error("Unexpected trailing bytes in TSCB file; incompatible binary layout");

		for (const auto& row : sf_)
			if (has_nan(row))
				throw std::runtime_error(std::string(nan_message_) + " in " + file_name.string());
		drop_duplicate_scatterers();
		validate_dimensions();
	}

	[[nodiscard]] const cvec& get_sf_for_scatterer(std::size_t nr) const
	{
		return sf_.at(nr);
	}

	[[nodiscard]] const cvec& get_sf_for_scatterer(
		std::size_t nr,
		std::ostream& log) const
	{
		err_checkf(nr < sf_.size(), "Wrong number in get SF", log);
		return sf_.at(nr);
	}

	[[nodiscard]] const ScattererLabel& get_scatterer(std::size_t nr) const
	{
		return scatterers_.at(nr);
	}

	[[nodiscard]] const ScattererLabel& get_scatterer(
		std::size_t nr,
		std::ostream& log) const
	{
		err_checkf(nr < scatterers_.size(), "Invalid nr of scatterer", log);
		return scatterers_.at(nr);
	}

	[[nodiscard]] const ScattererLabels& get_scatterers() const noexcept
	{
		return scatterers_;
	}

	template <typename ReturnType>
		requires (
	std::same_as<ReturnType, std::string> ||
		std::same_as<ReturnType, std::uint64_t>)
		[[nodiscard]] std::vector<ReturnType> get_scatterers_as() const
	{
		std::vector<ReturnType> result;
		result.reserve(scatterers_.size());
		for (const auto& scatterer : scatterers_)
			result.push_back(std::get<ReturnType>(scatterer));
		return result;
	}


	[[nodiscard]] std::vector<std::string> get_scatterers_string() const
	{
		std::vector<std::string> result;
		result.reserve(scatterers_.size());
		for (const auto& scatterer : scatterers_)
			if (!uses_ids())
				result.push_back(std::get<std::string>(scatterer));
			else {
				result.push_back(std::get<atomID>(scatterer).to_hex_string());
			}
		return result;
	}

	void set_AD(bool value) noexcept { anomalous_dispersion_ = value; }
	[[nodiscard]] bool get_AD() const noexcept { return anomalous_dispersion_; }
	[[nodiscard]] const std::string& get_header() const noexcept { return header_; }

	[[nodiscard]] std::array<numtype_index, 3> get_indices(
		std::size_t reflection) const
	{
		return {
			indices_.at(0).at(reflection),
			indices_.at(1).at(reflection),
			indices_.at(2).at(reflection) };
	}

	[[nodiscard]] numtype_index get_index(
		std::size_t dimension,
		std::size_t reflection) const
	{
		return indices_.at(dimension).at(reflection);
	}

	[[nodiscard]] bool is_empty() const noexcept
	{
		return sf_.empty() && scatterers_.empty() && indices_.empty();
	}

	[[nodiscard]] std::size_t scatterer_size() const noexcept
	{
		return sf_.size() == scatterers_.size() ? scatterers_.size() : 0;
	}

	[[nodiscard]] std::size_t reflection_size() const noexcept
	{
		if (sf_.empty() || indices_.size() != 3)
			return 0;

		const std::size_t size = indices_[0].size();
		if (indices_[1].size() != size || indices_[2].size() != size)
			return 0;

		return std::all_of(
			sf_.begin(), sf_.end(),
			[size](const auto& row) { return row.size() == size; })
			? size
			: 0;
	}

	[[nodiscard]] const std::vector<std::vector<numtype_index>>&
		get_index_vector() const noexcept
	{
		return indices_;
	}

	void append(const tsc_block& rhs, std::ostream& log)
	{
		append_impl(rhs, log);
	}

	void append(tsc_block&& rhs, std::ostream& log)
	{
		append_impl(std::move(rhs), log);
	}

	void write_tsc_file(
		const std::filesystem::path& cif,
		const std::filesystem::path& name = "experimental.tsc") const
	{
		write_text_file(
			cif,
			name,
			[](std::string& out, char* buf, numtype_index value)
			{
				out.append(buf, std::to_chars(buf, buf + 320, value).ptr);
			});
	}

	void write_tsc_file_non_integer(
		const std::filesystem::path& cif,
		const std::filesystem::path& name = "experimental.tsc") const
	{
		write_text_file(
			cif,
			name,
			[](std::string& out, char* buf, numtype_index value)
			{
				if constexpr (std::is_integral_v<numtype_index>)
					out.append(buf, std::to_chars(buf, buf + 320, value).ptr);
				else
					out.append(buf, std::to_chars(buf, buf + 320, value, std::chars_format::fixed, 3).ptr);
			});
	}

	[[nodiscard]] std::string get_tsc_cif_block(const options& opt) const
	{
		std::string partition = "Unknown";
		switch (opt.partition_type)
		{
		case PartitionType::Becke:      partition = "Becke"; break;
		case PartitionType::TFVC:       partition = "TFVC"; break;
		case PartitionType::Hirshfeld:  partition = "Hirshfeld"; break;
		case PartitionType::RI:         partition = "RI-Fit"; break;
		case PartitionType::MBIS:       partition = "MBIS"; break;
		case PartitionType::EMBIS:      partition = "EMBIS"; break;
		default: break;
		}

		std::ostringstream result;
		result << "_aspheric_ffs_partitioning.name     '" << partition << "'\n"
			<< "_aspheric_ffs_partitioning.software 'NoSpherA2'\n"
			<< "_aspheric_ffs_partitioning.source   "
			"'partitioned molecular wavefunction calculation'\n\n"
			<< "loop_\n"
			<< "_aspheric_ff.index_h\n"
			<< "_aspheric_ff.index_k\n"
			<< "_aspheric_ff.index_l\n"
			<< "_aspheric_ff.form_factor_real\n"
			<< "_aspheric_ff.form_factor_imag\n ";

		for (std::size_t reflection = 0;
			reflection < reflection_size();
			++reflection)
		{
			for (std::size_t dimension = 0; dimension < 3; ++dimension)
				result << indices_[dimension][reflection] << ' ';

			result << "'[";
			for (const auto& row : sf_)
				result << std::real(row[reflection]) << ' ';

			result << "]' '[";
			for (const auto& row : sf_)
				result << std::imag(row[reflection]) << ' ';

			result << "]'\n ";
		}
		return result.str();
	}

	// --- streaming write -------------------------------------------------
	// The payload is reflection-major, so a table can be emitted a block of reflections
	// at a time; reuses the serialisation above so streamed and one-shot files match.
	// Static because a streamed table has only the scatterer list, never a populated block.
	static void write_tscb_prologue(std::ostream& out,
									const ScattererLabels& scatterers,
									const std::string& header,
									const std::size_t reflection_count)
	{
		tsc_block prototype;
		prototype.scatterers_ = scatterers;
		prototype.header_ = header;
		prototype.validate_uniform_scatterer_type();
		std::unordered_set<ScattererLabel> seen;
		for (const auto& scatterer : scatterers)
			is_first(seen, scatterer);
		const std::string binary_file_header = prototype.binary_header();
		write_scalar(out, checked_binary_size(binary_file_header.size(), "Header size"));
		write_bytes(out, binary_file_header.data(), binary_file_header.size());
		prototype.write_binary_scatterers(out);
		write_scalar(out, checked_binary_size(reflection_count, "Reflection count"));
	}

	void write_tscb_prologue(std::ostream& out, const std::size_t reflection_count) const
	{
		write_tscb_prologue(out, scatterers_, header_, reflection_count);
	}

	// sf_block is [scatterer][reflection within the block], idx is [dimension][same]; buffer is the caller's scratch,
	// reused across blocks. Filled in place: an insert per value made this transpose slower than the SALTED transform.
	static void write_tscb_reflection_block(
		std::ostream& out,
		const std::vector<std::vector<numtype_index>>& idx,
		const cvec2& sf_block,
		std::vector<char>& buffer)
	{
		constexpr std::size_t fs = sizeof(cdouble), head = 3 * sizeof(numtype_index);
		const std::size_t n = idx.empty() ? 0 : idx[0].size(), rec = head + sf_block.size() * fs;
		if (buffer.size() < n * rec)
			buffer.resize(n * rec);
		for (std::size_t r = 0; r < n; ++r)
		{
			char* p = buffer.data() + r * rec;
			for (std::size_t dimension = 0; dimension < 3; ++dimension)
				std::memcpy(p + dimension * sizeof(numtype_index), &idx[dimension][r], sizeof(numtype_index));
			for (std::size_t a = 0; a < sf_block.size(); ++a)
			{
				if (has_nan(sf_block[a][r]))
					throw std::runtime_error(nan_message_);
				std::memcpy(p + head + a * fs, &sf_block[a][r], fs);
			}
		}
		write_bytes(out, buffer.data(), n * rec);
	}

	void write_tscb_file(
		const std::filesystem::path & /*cif_name*/ = "test.cif",
		const std::filesystem::path& name = "experimental.tscb") const
	{
		validate_dimensions();
		validate_uniform_scatterer_type();

		std::ofstream out(name, std::ios::binary | std::ios::trunc);
		check_stream(out, "Failed to open TSCB file for writing");

		const std::string binary_file_header = binary_header();
		const std::int32_t header_size =
			checked_binary_size(binary_file_header.size(), "Header size");
		write_scalar(out, header_size);
		write_bytes(out, binary_file_header.data(), binary_file_header.size());

		write_binary_scatterers(out);

		const std::size_t reflection_count = reflection_size();
		const std::int32_t reflections =
			checked_binary_size(reflection_count, "Reflection count");
		write_scalar(out, reflections);

		constexpr std::size_t buffer_capacity = 16 * 1024 * 1024;
		std::vector<char> buffer;
		buffer.reserve(buffer_capacity);

		auto flush_buffer = [&]()
		{
			write_bytes(out, buffer.data(), buffer.size());
			buffer.clear();
		};
		auto append_scalar = [&]<typename T>(const T& value)
		{
			static_assert(std::is_trivially_copyable_v<T>);
			if (buffer.size() + sizeof(T) > buffer_capacity)
				flush_buffer();
			const char *const bytes = reinterpret_cast<const char *>(&value);
			buffer.insert(buffer.end(), bytes, bytes + sizeof(T));
		};

		for (std::size_t reflection = 0; reflection < reflection_count; ++reflection)
		{
			for (std::size_t dimension = 0; dimension < 3; ++dimension)
				append_scalar(indices_[dimension][reflection]);

			for (const auto& row : sf_)
				append_scalar(row[reflection]);
		}
		flush_buffer();
	}
};

// Merge implementation shared by merge_tscs() and merge_tscs_without_checks().
namespace tsc_merge_detail
{
	enum class ReflectionPolicy
	{
		MatchIncludingFriedelMates,
		AssumeIdenticalOrder
	};

	struct ParsedHeader
	{
		ScattererLabels file_labels;
		std::string header;
	};

	struct ReflectionKey
	{
		int h{};
		int k{};
		int l{};
	};

	inline i3 friedel_mate(const i3& h) noexcept
	{
		return { -h[0], -h[1], -h[2] };
	}

	inline ScattererLabel parse_label(
		const std::string& token,
		bool ids)
	{
		if (ids)
			return atomID(token);
		return token;
	}

	inline ParsedHeader read_header(
		std::istream& input,
		ScattererLabels& labels,
		bool keep_header)
	{
		ParsedHeader result;
		std::string line;
		bool found_data = false;

		while (getline_universal(input, line))
		{
			const bool is_ids = line.find("SCATTERER_IDS:") != std::string::npos;
			const bool is_names = line.find("SCATTERERS:") != std::string::npos;

			if (is_ids || is_names)
			{
				std::istringstream labels_input(line.substr(line.find(':') + 1));
				std::string token;

				while (labels_input >> token)
					result.file_labels.push_back(parse_label(token, is_ids));
				continue;
			}

			if (line.find("DATA:") != std::string::npos)
			{
				found_data = true;
				break;
			}

			if (keep_header)
			{
				result.header += line;
				result.header.push_back('\n');
			}
		}

		if (!found_data)
			throw std::runtime_error("TSC file contains no DATA section");

		if (result.file_labels.empty())
			throw std::runtime_error("TSC file contains no scatterers");

		labels = result.file_labels;
		return result;
	}

	inline bool parse_data_row(
		const std::string& line,
		ReflectionKey& key,
		cvec& values)
	{
		if (line.find_first_not_of(" \t\r") == std::string::npos)
			return false;
		std::istringstream input(line);
		if (!(input >> key.h >> key.k >> key.l))
			throw std::runtime_error("No integer h k l in TSC row: " + line.substr(0, 60));

		values.clear();
		std::string token;
		while (input >> token)
		{
			const auto comma = token.find(',');
			if (comma == std::string::npos)
				throw std::runtime_error("Invalid TSC complex value: " + token);

			values.emplace_back(
				std::stod(token.substr(0, comma)),
				std::stod(token.substr(comma + 1)));
		}

		return true;
	}

	inline void append_reflection(
		ivec2& indices,
		const ReflectionKey& key)
	{
		indices[0].push_back(key.h);
		indices[1].push_back(key.k);
		indices[2].push_back(key.l);
	}

	inline void read_unchecked_data(
		std::istream& input,
		std::size_t /*file_index*/,
		const ParsedHeader& parsed,
		ivec2& indices,
		cvec2& form_factors)
	{
		std::string line;
		ReflectionKey key;
		cvec values;

		while (getline_universal(input, line))
		{
			if (!parse_data_row(line, key, values))
				continue;
			if (values.size() != parsed.file_labels.size())
				throw std::runtime_error("Scatterer and form-factor counts differ in TSC row");

			append_reflection(indices, key);
			for (std::size_t i = 0; i < values.size(); ++i)
				form_factors[i].push_back(values[i]);
		}

		if (indices[0].empty())
			throw std::runtime_error("TSC file contains no reflections");
	}

	//.tscb by its extension, anything else as text
	inline tsc_block<int, cdouble> read_table(const std::filesystem::path& file)
	{
		std::string extension = file.extension().string();
		std::transform(extension.begin(), extension.end(), extension.begin(),
			[](unsigned char c) { return static_cast<char>(std::tolower(c)); });
		if (extension == ".tscb")
			return tsc_block<int, cdouble>(file);

		std::ifstream input(file);
		if (!input)
			throw std::runtime_error("Failed to open TSC file: " + file.string());
		ScattererLabels labels;
		ivec2 indices(3);
		const ParsedHeader parsed = read_header(input, labels, true);
		cvec2 form_factors(labels.size());
		read_unchecked_data(input, 0, parsed, indices, form_factors);
		return tsc_block<int, cdouble>(form_factors, labels, indices, parsed.header);
	}

	using row_map = std::map<i3, std::size_t>;

	//f(-h) = f(h)* stands in for an absent h unless the table holds anomalous dispersion
	inline row_map::const_iterator find_row(const row_map& rows, const i3& h, const bool mates)
	{
		const auto found = rows.find(h);
		return found == rows.end() && mates ? rows.find(friedel_mate(h)) : found;
	}

	//the reflections every table has, in the order of the first; the others are counted, a Friedel pair once
	inline ivec2 common_reflections(const std::vector<row_map>& rows, const tsc_block<int, cdouble>& first, const bool mates)
	{
		ivec2 indices(3);
		std::set<i3> written, left_out;
		for (std::size_t r = 0; r < first.reflection_size(); ++r)
		{
			const i3 h = first.get_indices(r);
			if (std::all_of(rows.begin(), rows.end(), [&](const row_map& part) { return find_row(part, h, mates) != part.end(); }) && written.insert(h).second)
				append_reflection(indices, { h[0], h[1], h[2] });
		}
		if (written.empty())
			throw std::runtime_error("The tables have no reflection in common");
		for (const row_map& part : rows)
			for (const auto& [h, r] : part)
				if (!written.contains(h) && !(mates && written.contains(friedel_mate(h))))
					left_out.insert(mates ? std::max(h, friedel_mate(h)) : h);
		if (!left_out.empty())
		{
			const i3& h = *left_out.rbegin();
			//std::cout is the log here
			for (std::ostream* out : { &std::cout, &std::cerr })
				*out << "WARNING: " << left_out.size() << " reflection(s) are not in every table and are left out, e.g. "
					<< h[0] << ' ' << h[1] << ' ' << h[2] << '\n';
		}
		return indices;
	}

	//the rows of part in the order of indices, which has to come from common_reflections
	inline cvec2 match_reflections(const tsc_block<int, cdouble>& part, const row_map& rows, const ivec2& indices, const bool mates)
	{
		const std::size_t size = indices[0].size();
		std::vector<std::size_t> source(size);
		bvec conjugate(size, false);
		for (std::size_t r = 0; r < size; ++r)
		{
			const i3 h{ indices[0][r], indices[1][r], indices[2][r] };
			const auto found = find_row(rows, h, mates);
			source[r] = found->second;
			conjugate[r] = found->first != h;
		}

		cvec2 result(part.scatterer_size(), cvec(size));
		for (std::size_t s = 0; s < result.size(); ++s)
		{
			const cvec& row = part.get_sf_for_scatterer(s);
			for (std::size_t r = 0; r < size; ++r)
				result[s][r] = conjugate[r] ? std::conj(row[source[r]]) : row[source[r]];
		}
		return result;
	}

	inline bool merge_tscs_impl(
		const std::string& mode,
		const pathvec& files,
		bool old_tsc,
		ReflectionPolicy policy)
	{
		try
		{
			if (mode.empty() || files.empty())
				throw std::runtime_error("needs at least one table");

			const bool match = policy == ReflectionPolicy::MatchIncludingFriedelMates;
			std::vector<tsc_block<int, cdouble>> parts;
			std::vector<row_map> rows(match ? files.size() : 0);
			for (std::size_t file_index = 0; file_index < files.size(); ++file_index)
			{
				std::cout << "Reading file number " << file_index + 1
					<< ": " << files[file_index] << '\n';
				parts.push_back(read_table(files[file_index]));
				const tsc_block<int, cdouble>& part = parts.back();
				if (part.get_AD() != parts[0].get_AD())
				{
					if (match)
						throw std::runtime_error("Only some of the tables are marked AD: TRUE (anomalous dispersion)");
					std::cout << "WARNING: AD (anomalous dispersion) differs from the first file, whose flag is kept\n";
				}
				if (match)
					for (std::size_t r = 0; r < part.reflection_size(); ++r)
						rows[file_index].emplace(part.get_indices(r), r);
				else if (part.reflection_size() != parts[0].reflection_size())
					throw std::runtime_error("A merged TSC file contains a different number of reflections");
			}

			const bool mates = !parts[0].get_AD();
			const ivec2 indices = match ? common_reflections(rows, parts[0], mates) : parts[0].get_index_vector();
			tsc_block<int, cdouble> combined;
			for (std::size_t file_index = 0; file_index < files.size(); ++file_index)
			{
				const tsc_block<int, cdouble> part = std::move(parts[file_index]);
				cvec2 form_factors;
				if (match)
					form_factors = match_reflections(part, rows[file_index], indices, mates);
				else
					for (std::size_t s = 0; s < part.scatterer_size(); ++s)
						form_factors.push_back(part.get_sf_for_scatterer(s));

				const std::size_t before = combined.scatterer_size();
				combined.append(
					tsc_block<int, cdouble>(form_factors, part.get_scatterers(), indices, part.get_header()),
					std::cout);
				std::cout << "Read " << part.scatterer_size()
					<< " atoms, " << combined.scatterer_size() - before
					<< " are new.\nData for " << indices[0].size()
					<< " indices read.\n";
			}

			std::cout << "Writing combined file...\n";
			if (old_tsc)
				combined.write_tsc_file("combined", "combined.tsc");
			else
				combined.write_tscb_file("combined.cif", "combined.tscb");

			std::cout << "Done!\n";
			return true;
		}
		catch (const std::exception& error)
		{
			//Olex2 shows stdout only
			std::cout << "Could not merge TSC files: " << error.what() << '\n';
			std::cerr << "Could not merge TSC files: " << error.what() << '\n';
			return false;
		}
	}
} // namespace tsc_merge_detail

inline bool merge_tscs(
	const std::string& mode,
	const pathvec& files,
	bool old_tsc)
{
	return tsc_merge_detail::merge_tscs_impl(
		mode,
		files,
		old_tsc,
		tsc_merge_detail::ReflectionPolicy::MatchIncludingFriedelMates);
}

inline bool merge_tscs_without_checks(
	const std::string& mode,
	const pathvec& files,
	bool old_tsc)
{
	return tsc_merge_detail::merge_tscs_impl(
		mode,
		files,
		old_tsc,
		tsc_merge_detail::ReflectionPolicy::AssumeIdenticalOrder);
}
