#include "pch.h"
#include "igmh.h"
#include "pio.h"
#include "wfn_class.h"
#include "constants.h"
#include "citations.h"
#include "properties.h"
#include "cube.h"
#include "GridManager.h"
#include "spherical_density.h"

namespace
{
	struct hirshfeld_gradients
	{
		int ncen;
		std::vector<Thakkar> model;
		std::vector<d3> pos;

		explicit hirshfeld_gradients(const WFN &wavy) : ncen(wavy.get_ncen())
		{
			for (int a = 0; a < ncen; a++) model.emplace_back(wavy.get_atom_charge(a)), pos.push_back(wavy.get_atom_pos(a));
		}

		//f: rho and its gradient at r; g: g_i of every atom; n: scratch for the densities of the free atoms
		void operator()(const d3 &r, const double *f, std::vector<d3> &g, vec &n) const
		{
			double n0 = 0.0;
			d3 g0{ 0.0, 0.0, 0.0 };
			for (int a = 0; a < ncen; a++) {
				double d1, d2;
				const double d = std::max(array_length(r, pos[a]), 1e-8);
				//the free hydrogen atom; Thakkar's table holds the contracted one of a bond
				if (model[a].get_atomic_number() == 1) n[a] = std::exp(-2.0 * d) / constants::PI, d1 = -2.0 * n[a];
				else n[a] = model[a].get_radial_density(d, d1, d2);
				n0 += n[a];
				for (int c = 0; c < 3; c++) g[a][c] = d1 * (r[c] - pos[a][c]) / d, g0[c] += g[a][c];
			}
			for (int a = 0; a < ncen; a++)
				for (int c = 0; c < 3; c++) {
					const double w = n0 > 0.0 ? n[a] / n0 : 0.0;
					g[a][c] = n0 > 0.0 ? w * f[1 + c] - f[0] / n0 * (g[a][c] - w * g0[c]) : 0.0;
				}
		}
	};

	double delta_g(const d3 &a, const d3 &b)
	{
		return array_length(a) + array_length(b) - array_length(d3{ a[0] + b[0], a[1] + b[1], a[2] + b[2] });
	}

	d3 sum_of(const std::vector<d3> &g, const ivec &atoms)
	{
		d3 s{ 0.0, 0.0, 0.0 };
		for (const int a : atoms)
			for (int c = 0; c < 3; c++) s[c] += g[a][c];
		return s;
	}
}

vec2 igmh_pairs(const WFN &wavy, const ivec &A, const ivec &B, double &inter, const int accuracy)
{
	const hirshfeld_gradients atoms(wavy);
	const int nA = static_cast<int>(A.size()), nB = static_cast<int>(B.size());
	GridConfiguration config;
	config.accuracy = accuracy;
	config.partition_type = PartitionType::Becke;
	config.no_density_eval = true;
	GridManager gm(config);
	ivec all(atoms.ncen);
	std::iota(all.begin(), all.end(), 0);
	std::ostringstream quiet;
	gm.setup3DGridsForMolecule(wavy, all, bvec(atoms.ncen, true), cell(), false, quiet);
	const GridData &gd = gm.getGridData();
	vec2 G(nA, vec(nB, 0.0));
	inter = 0.0;
	for (int k = 0; k < atoms.ncen; k++) {
		const vec2 &p = gd.atomic_grids[k];
		const int np = gd.num_points_per_atom[k];
		vec f(5 * static_cast<size_t>(np));
		wavy.compute_fields_batch(np, p[0].data(), p[1].data(), p[2].data(), false, f.data());
#pragma omp parallel
		{
			std::vector<d3> g(atoms.ncen);
			vec n(atoms.ncen), mine(nA * nB, 0.0);
			double sum = 0.0;
#pragma omp for schedule(static)
			for (int i = 0; i < np; i++) {
				const double w = p[GridData::BECKE_WEIGHT][i];
				atoms({ p[0][i], p[1][i], p[2][i] }, &f[5 * static_cast<size_t>(i)], g, n);
				for (int a = 0; a < nA; a++)
					for (int b = 0; b < nB; b++) mine[a * nB + b] += w * delta_g(g[A[a]], g[B[b]]);
				sum += w * delta_g(sum_of(g, A), sum_of(g, B));
			}
#pragma omp critical
			{
				inter += sum;
				for (int a = 0; a < nA; a++)
					for (int b = 0; b < nB; b++) G[a][b] += mine[a * nB + b];
			}
		}
	}
	return G;
}

void igmh_report(const WFN &wavy, ivec2 fragments, const properties_options &grid, const std::filesystem::path &stem, std::ostream &out)
{
	using namespace std;
	const int ncen = wavy.get_ncen();
	complete_fragments("-igmh", fragments, ncen);
	const ivec &A = fragments[0], &B = fragments[1];
	const auto label = [&](const int a) { return string(constants::atnr2letter(wavy.get_atom_charge(a))) + to_string(a + 1); };
	const ios_base::fmtflags flags = out.flags();
	const streamsize digits = out.precision();
	double inter, total = 0.0;
	const vec2 G = igmh_pairs(wavy, A, B, inter);
	vec atom(ncen, 0.0);
	vector<tuple<double, int, int>> pairs;
	for (int a = 0; a < static_cast<int>(A.size()); a++)
		for (int b = 0; b < static_cast<int>(B.size()); b++) {
			total += G[a][b], atom[A[a]] += G[a][b], atom[B[b]] += G[a][b];
			pairs.push_back({ G[a][b], A[a], B[b] });
		}
	stable_sort(pairs.begin(), pairs.end(), [](const auto &x, const auto &y) { return get<0>(x) > get<0>(y) + 1e-7; });
	out << "\nIndependent gradient model on the Hirshfeld partition (IGMH)\n";
	citations::cite(citations::Method::IGMH, out);
	for (int x = 0; x < 2; x++) {
		out << "  Fragment " << "AB"[x] << ":";
		for (const int a : fragments[x]) out << " " << label(a);
		out << "\n";
	}
	out << fixed << setprecision(4) << "  Integral of delta g between the fragments: " << inter << " a.u., sum over the pairs of atoms " << total << " a.u.\n\n"
		<< "  Pair              d/A   delta G       %     IBSIW   (pairs >= 1 %)\n";
	for (const auto &[v, a, b] : pairs) {
		if (v < 0.01 * total) break;
		const double d = constants::bohr2ang(array_length(wavy.get_atom_pos(a), wavy.get_atom_pos(b)));
		out << "  " << left << setw(12) << label(a) + "-" + label(b) << right << setw(9) << setprecision(3) << d << setw(10) << setprecision(4) << v
			<< setw(8) << setprecision(2) << 100.0 * v / total << setw(10) << setprecision(4) << 100.0 * v / (d * d) << "\n";
	}
	out << "\n  Atom     delta G       %   (share of its fragment)\n";
	for (int x = 0; x < 2; x++)
		for (const int a : fragments[x])
			if (atom[a] >= 0.01 * total)
				out << "  " << left << setw(6) << label(a) << right << setw(10) << setprecision(4) << atom[a] << setw(8) << setprecision(2) << 100.0 * atom[a] / total << "\n";
	const hirshfeld_gradients atoms(wavy);
	properties_options o = grid;
	readxyzMinMax_fromWFN(wavy, o, false);
	WFN parent(wavy);
	cube q[2] = { cube(o.NbSteps, ncen, true), cube(o.NbSteps, ncen, true) };
	for (int x = 0; x < 2; x++) {
		q[x].give_parent_wfn(parent);
		for (int i = 0; i < 3; i++) q[x].set_origin(i, o.MinMax[i]), q[x].set_vector(i, i, constants::ang2bohr(o.resolution));
		q[x].set_path((stem.parent_path() / stem.stem()).string() + (x == 0 ? "_IGMH_inter.cube" : "_IGMH_signed_rho.cube"));
	}
	const int ny = o.NbSteps[1], nz = o.NbSteps[2], np = ny * nz;
	vec px(np), py(np), pz(np), f(11 * static_cast<size_t>(np));
	for (int x = 0; x < o.NbSteps[0]; x++) {
		for (int y = 0; y < ny; y++)
			for (int z = 0; z < nz; z++) {
				const d3 r = q[0].get_pos(x, y, z);
				px[y * nz + z] = r[0], py[y * nz + z] = r[1], pz[y * nz + z] = r[2];
			}
		wavy.compute_fields_batch(np, px.data(), py.data(), pz.data(), true, f.data());
#pragma omp parallel
		{
			vector<d3> g(ncen);
			vec n(ncen);
#pragma omp for schedule(static)
			for (int i = 0; i < np; i++) {
				const double *v = &f[11 * static_cast<size_t>(i)];
				atoms({ px[i], py[i], pz[i] }, v, g, n);
				double H[9] = { v[5], v[8], v[9], v[8], v[6], v[10], v[9], v[10], v[7] };
				q[0].set_value(x, i / nz, i % nz, delta_g(sum_of(g, A), sum_of(g, B)));
				q[1].set_value(x, i / nz, i % nz, get_lambda_1(H) < 0.0 ? -v[0] : v[0]);
			}
		}
	}
	out << "\n";
	for (int x = 0; x < 2; x++) {
		q[x].write_file(true);
		out << "  wrote " << q[x].get_path().filename().string() << "\n";
	}
	out << endl;
	out.flags(flags);
	out.precision(digits);
}
