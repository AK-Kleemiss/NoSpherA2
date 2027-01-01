#include "pch.h"
#include "rings.h"
#include "wfn_class.h"
#include "cobi.h"
#include "citations.h"

namespace
{
	//HOMA: R_opt (Angstrom) and alpha; FLU: delta_ref of benzene, pyridine and borazine from QTAIM basins, PBE0/def2-TZVP
	struct pair_data { int a, b; double R, alpha, di; };
	constexpr pair_data known[] = {
		{6, 6, 1.388, 257.7, 1.394}, {6, 7, 1.334, 93.52, 1.307}, {6, 8, 1.265, 157.38, 0.0}, {6, 15, 1.698, 118.91, 0.0}, {6, 16, 1.677, 94.09, 0.0},
		{7, 7, 1.309, 130.33, 0.0}, {7, 8, 1.248, 57.21, 0.0}, {5, 7, 1.402, 72.03, 0.494}};

	const pair_data *find_pair(const int a, const int b)
	{
		for (const pair_data &p : known)
			if (p.a == std::min(a, b) && p.b == std::max(a, b)) return &p;
		return nullptr;
	}
}

ivec2 smallest_rings(const ivec2 &neighbours, const int longest)
{
	const int n = static_cast<int>(neighbours.size());
	ivec2 rings;
	std::set<ivec> known_rings;
	for (int a = 0; a < n; a++)
		for (const int b : neighbours[a]) {
			if (b < a) continue;
			//distance to b without the bond a-b, then every path of that length from a down to b
			ivec dist(n, -1), queue = {b};
			dist[b] = 0;
			for (int i = 0; i < static_cast<int>(queue.size()); i++)
				for (const int v : neighbours[queue[i]]) {
					if (dist[v] >= 0 || (queue[i] == b && v == a)) continue;
					dist[v] = dist[queue[i]] + 1;
					queue.push_back(v);
				}
			if (dist[a] < 0 || dist[a] >= longest) continue;
			ivec2 open = {{a}};
			while (!open.empty()) {
				const ivec path = open.back();
				open.pop_back();
				if (path.back() == b) {
					ivec key = path;
					std::sort(key.begin(), key.end());
					if (known_rings.insert(key).second) rings.push_back(path);
					continue;
				}
				for (const int v : neighbours[path.back()]) {
					if (dist[v] != dist[path.back()] - 1 || (path.back() == a && v == b)) continue;
					open.push_back(path);
					open.back().push_back(v);
				}
			}
		}
	return rings;
}

//Atoms of the largest piece of a's neighbours that hangs together without a: its hapticity
static int hapticity(const ivec2 &neighbours, const int a)
{
	ivec left = neighbours[a];
	int most = 0;
	while (!left.empty()) {
		ivec piece = {left.back()};
		left.pop_back();
		for (int i = 0; i < static_cast<int>(piece.size()); i++)
			for (const int b : neighbours[piece[i]]) {
				const auto at = std::find(left.begin(), left.end(), b);
				if (at == left.end()) continue;
				piece.push_back(b);
				left.erase(at);
			}
		most = std::max(most, static_cast<int>(piece.size()));
	}
	return most;
}

ivec2 rings_and_ligand_rings(const ivec2 &neighbours, const ivec &Z)
{
	const auto metal = [&](const int a) { const int z = Z[a]; return z == 3 || z == 4 || (z > 10 && z < 14) || (z > 18 && z < 32) || (z > 36 && z < 51) || (z > 54 && z < 85) || z > 86; };
	const auto without = [](const ivec2 &g, const auto &gone) {
		ivec2 rest(g.size());
		for (int a = 0; a < static_cast<int>(g.size()); a++)
			if (!gone(a)) std::copy_if(g[a].begin(), g[a].end(), std::back_inserter(rest[a]), [&](const int b) { return !gone(b); });
		return rest;
	};
	ivec2 rings = smallest_rings(neighbours);
	const ivec2 bare = without(neighbours, metal), ligands = without(bare, [&](const int a) { return Z[a] > 13 && hapticity(bare, a) > 3; });
	const int n = static_cast<int>(rings.size());
	for (const ivec &r : smallest_rings(ligands))
		if (std::none_of(rings.begin(), rings.begin() + n, [&](const ivec &k) { return std::is_permutation(k.begin(), k.end(), r.begin(), r.end()); })) rings.push_back(r);
	return rings;
}

double ring_reference_di(const int Za, const int Zb)
{
	const pair_data *p = find_pair(Za, Zb);
	return p ? p->di : 0.0;
}

ring_indices ring_aromaticity(const WFN &wavy, const ivec &ring, const dMatrix2 &di, const vec &valence)
{
	const double nan = std::numeric_limits<double>::quiet_NaN();
	const int n = static_cast<int>(ring.size());
	ring_indices r{nan, 0.0, 1.0, nan};
	if (n == 6) r.PDI = (di(ring[0], ring[3]) + di(ring[1], ring[4]) + di(ring[2], ring[5])) / 3.0;
	for (int i = 0; i < n; i++) {
		const int a = ring[i], b = ring[(i + 1) % n];
		const pair_data *p = find_pair(wavy.get_atom_charge(a), wavy.get_atom_charge(b));
		const double ratio = std::max(valence[a], valence[b]) / std::min(valence[a], valence[b]), R = constants::bohr2ang(array_length(wavy.get_atom_pos(a), wavy.get_atom_pos(b)));
		r.FLU += p && p->di > 0.0 ? std::pow(ratio * (di(a, b) - p->di) / p->di, 2) / n : nan;
		r.HOMA -= p ? p->alpha * std::pow(R - p->R, 2) / n : nan;
	}
	return r;
}

void report_rings(const WFN &wavy, const delocalization_result &r, const ivec &basin_atom, const std::vector<std::array<int, 2>> &paths, std::ostream &out)
{
	const int ncen = wavy.get_ncen();
	dMatrix2 di(ncen, ncen);
	vec valence(ncen, 0.0);
	for (int p = 0; p < static_cast<int>(r.pairs.size()); p++) {
		const int a = basin_atom[r.pairs[p][0]], b = basin_atom[r.pairs[p][1]];
		if (a >= 0) valence[a] += r.di[p];
		if (b >= 0) valence[b] += r.di[p];
		if (a >= 0 && b >= 0) di(a, b) += r.di[p], di(b, a) = di(a, b);
	}
	ivec2 neighbours(ncen);
	for (const std::array<int, 2> &p : paths) {
		if (p[0] < 0 || p[0] == p[1] || di(p[0], p[1]) < 0.25 || std::find(neighbours[p[0]].begin(), neighbours[p[0]].end(), p[1]) != neighbours[p[0]].end()) continue;
		neighbours[p[0]].push_back(p[1]);
		neighbours[p[1]].push_back(p[0]);
	}
	for (ivec &n : neighbours) std::sort(n.begin(), n.end());
	ivec Z(ncen);
	for (int a = 0; a < ncen; a++) Z[a] = wavy.get_atom_charge(a);
	const ivec2 rings = rings_and_ligand_rings(neighbours, Z);
	if (rings.empty()) return;
	const std::ios_base::fmtflags flags = out.flags();
	const std::streamsize digits = out.precision();
	out << "\nRing indices: PDI (six-membered rings), FLU (0 in benzene), HOMA (1 in benzene) and ICOBI(n), the bond index over all n atoms.\n"
		<< "A ring is closed by bond paths with delta(A,B) >= 0.25; '-': no reference value for one of its bonds, or the index does not exist.\n";
	citations::cite(citations::Method::Aromaticity, out);
	const bool basis = wavy.get_nr_basis_set_loaded() == ncen && !wavy.get_d_f_switch();
	std::optional<CobiResult> cobi;
	if (basis) {
		cobi = cobi_matrices(wavy, CobiBasis::IAO);
		out << "ICOBI(n) in the basis of " << (cobi->basis == CobiBasis::IAO ? "IAOs" : "NAOs") << "\n";
		citations::cite(citations::Method::COBI, out);
	}
	out << "\n   n       PDI       FLU      HOMA  ICOBI(n)   ring\n";
	for (const ivec &ring : rings) {
		ring_indices x = ring_aromaticity(wavy, ring, di, valence);
		if (cobi && ring.size() <= 9) x.ICOBI = icobi(*cobi, ring);
		out << std::setw(4) << ring.size() << std::fixed << std::setprecision(4);
		for (const double v : {x.PDI, x.FLU, x.HOMA, x.ICOBI})
			if (std::isnan(v)) out << std::setw(10) << "-";
			else out << std::setw(10) << v;
		out << "   ";
		for (int i = 0; i < static_cast<int>(ring.size()); i++) out << (i ? "-" : "") << wavy.get_atom_label(ring[i]) << ring[i];
		out << "\n";
	}
	out.flags(flags);
	out.precision(digits);
}
