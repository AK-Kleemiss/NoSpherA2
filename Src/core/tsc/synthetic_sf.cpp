#include "pch.h"
#include "synthetic_sf.h"
#include "structure_factors.h"
#include "spherical_density.h"
//sha256.h's CH macro would rewrite pocketfft's lambdas
#undef CH
#include <occ/3rdparty/pocketfft.h>

//a cube of the whole cell in the standard layout (header line i is axis i): n[i] points along axis i, L the cell (bohr,
//column i axis i), rho with the last index fastest, atoms and origin fractional
struct cell_cube
{
	int n[3];
	double L[3][3], Linv[3][3], origin[3];
	ivec Z;
	vec2 frac;
	vec rho;
};

static void invert3(const double A[3][3], double B[3][3])
{
	const double det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++)
			B[j][i] = (A[(i + 1) % 3][(j + 1) % 3] * A[(i + 2) % 3][(j + 2) % 3] - A[(i + 1) % 3][(j + 2) % 3] * A[(i + 2) % 3][(j + 1) % 3]) / det;
}

//the cube's cell is n x step, or (n - 1) x step when the last point of every axis repeats the first, which is dropped;
//either must have the CIF's metric
static cell_cube read_cell_cube(const std::filesystem::path& path, const cell& uc, std::ostream& log)
{
	using namespace std;
	ifstream in(path, ios::binary);
	err_checkf(in.good(), "Cannot open " + path.string(), log);
	string text((istreambuf_iterator<char>(in)), istreambuf_iterator<char>());
	const char* p = text.c_str() + text.find('\n', text.find('\n') + 1) + 1;
	char* e;
	const auto num = [&]() {
		const double v = strtod(p, &e);
		err_checkf(e != p, "Cannot read the cube " + path.string(), log);
		p = e;
		return v;
	};
	const auto next_line = [&]() { p = strchr(p, '\n'), p = p ? p + 1 : text.c_str() + text.size(); };
	cell_cube c;
	const int na = static_cast<int>(num());
	double step[3][3];
	for (int i = 0; i < 3; i++)
		c.origin[i] = num();
	next_line();
	for (int i = 0; i < 3; i++) {
		c.n[i] = static_cast<int>(num());
		for (int j = 0; j < 3; j++)
			step[i][j] = num() * (c.n[i] < 0 ? constants::ang2bohr(1) : 1.0);
		c.n[i] = abs(c.n[i]);
		next_line();
	}
	vec2 pos(abs(na), vec(3));
	c.Z.resize(abs(na));
	for (int a = 0; a < abs(na); a++) {
		c.Z[a] = static_cast<int>(num());
		num();
		for (int j = 0; j < 3; j++)
			pos[a][j] = num();
		next_line();
	}
	if (na < 0)
		next_line();
	const size_t N = static_cast<size_t>(c.n[0]) * c.n[1] * c.n[2];
	vec rho(N);
	for (size_t v = 0; v < N; v++)
		rho[v] = num();
	double G[3][3];
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++) {
			G[i][j] = 0.0;
			for (int x = 0; x < 3; x++)
				G[i][j] += uc.get_cm(i, x) * uc.get_cm(j, x);
		}
	const auto fits = [&](const int drop) {
		double dev = 0.0;
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++) {
				double g = 0.0;
				for (int x = 0; x < 3; x++)
					g += (c.n[i] - drop) * step[i][x] * (c.n[j] - drop) * step[j][x];
				dev = max(dev, abs(g - G[i][j]));
			}
		return dev < 1e-4 * max(G[0][0], max(G[1][1], G[2][2]));
	};
	const int drop = fits(0) ? 0 : fits(1) ? 1 : -1;
	err_checkf(drop >= 0, "The cube " + path.string() + " does not span the cell of the CIF (n or n - 1 steps along every axis)", log);
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++)
			c.L[j][i] = (c.n[i] - drop) * step[i][j];
	invert3(c.L, c.Linv);
	if (drop) {
		c.rho.resize(static_cast<size_t>(c.n[0] - 1) * (c.n[1] - 1) * (c.n[2] - 1));
		size_t v = 0;
		for (int i = 0; i < c.n[0] - 1; i++)
			for (int j = 0; j < c.n[1] - 1; j++)
				for (int k = 0; k < c.n[2] - 1; k++)
					c.rho[v++] = rho[(static_cast<size_t>(i) * c.n[1] + j) * c.n[2] + k];
		for (int i = 0; i < 3; i++)
			c.n[i]--;
	}
	else
		c.rho.swap(rho);
	c.frac.assign(abs(na), vec(3, 0.0));
	for (int a = 0; a < abs(na); a++)
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				c.frac[a][i] += c.Linv[i][j] * pos[a][j];
	double o[3] = { 0, 0, 0 };
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++)
			o[i] += c.Linv[i][j] * c.origin[j];
	for (int i = 0; i < 3; i++)
		c.origin[i] = o[i];
	log << "Cube " << path.filename().string() << ": " << c.n[0] << " x " << c.n[1] << " x " << c.n[2] << " points of the cell"
		<< (drop ? " (the repeated last point of every axis dropped)" : "") << ", " << abs(na) << " atoms" << endl;
	return c;
}

cvec2 periodic_form_factors(structure_factors& sf, const std::filesystem::path& path, const int threads, std::ostream& log)
{
	using namespace std;
	const cell_cube c = read_cell_cube(path, sf.unit_cell, log);
	const int n0 = c.n[0], n1 = c.n[1], n2 = c.n[2], nh = n2 / 2 + 1, nc = static_cast<int>(c.Z.size()), na = sf.model_data.ncen, ns = sf.unit_cell.get_num_syms();
	const size_t N = static_cast<size_t>(n0) * n1 * n2;
	const double dv = abs(c.L[0][0] * (c.L[1][1] * c.L[2][2] - c.L[1][2] * c.L[2][1]) - c.L[0][1] * (c.L[1][0] * c.L[2][2] - c.L[1][2] * c.L[2][0]) + c.L[0][2] * (c.L[1][0] * c.L[2][1] - c.L[1][1] * c.L[2][0])) / N;
	const vec2 trans = sf.unit_cell.get_trans();
	ivec of(nc, -1), op(nc, -1), copies(na, 0);
	for (int x = 0; x < nc; x++)
		for (int a = 0; a < na && of[x] < 0; a++) {
			if (sf.asym_atoms[a].type != c.Z[x])
				continue;
			for (int s = 0; s < ns && of[x] < 0; s++) {
				double d[3], r2 = 0.0;
				for (int i = 0; i < 3; i++) {
					d[i] = c.frac[x][i] - trans[i][s];
					for (int j = 0; j < 3; j++)
						d[i] -= sf.unit_cell.get_sym(j, i, s) * sf.asym_atoms[a].frac_pos[j];
					d[i] -= round(d[i]);
				}
				for (int i = 0; i < 3; i++)
					r2 += pow(c.L[i][0] * d[0] + c.L[i][1] * d[1] + c.L[i][2] * d[2], 2);
				if (r2 < 0.01)
					of[x] = a, op[x] = s, copies[a]++;
			}
		}
	for (int x = 0; x < nc; x++)
		err_checkf(of[x] >= 0, "Atom " + to_string(x + 1) + " (Z = " + to_string(c.Z[x]) + ") of the cube is no symmetry image of an atom of the CIF", log);
	for (int a = 0; a < na; a++)
		err_checkf(copies[a] > 0, "The cube holds no copy of " + sf.asym_atoms[a].label, log);
	//Thakkar densities on 0.002 bohr steps out to where they fall below 1e-10
	const double dr = 0.002;
	map<int, vec> table;
	map<int, double> reach;
	for (int x = 0; x < nc; x++) {
		if (table.count(c.Z[x]))
			continue;
		const Thakkar t(c.Z[x]);
		vec& v = table[c.Z[x]];
		for (int k = 0; k * dr < 20.0; k++)
			v.push_back(t.get_radial_density(k * dr));
		int last = static_cast<int>(v.size()) - 1;
		while (last > 0 && v[last] < 1e-10)
			last--;
		v.resize(last + 2, 0.0);
		reach[c.Z[x]] = last * dr;
	}
	//f(voxel, Thakkar density) on every voxel within reach of atom x, once per lattice image of it
	const auto around = [&](const int x, const auto& f) {
		const vec& v = table.at(c.Z[x]);
		const double R = reach.at(c.Z[x]);
		int ext[3], ctr[3];
		for (int i = 0; i < 3; i++) {
			ext[i] = static_cast<int>(ceil(R * sqrt(c.Linv[i][0] * c.Linv[i][0] + c.Linv[i][1] * c.Linv[i][1] + c.Linv[i][2] * c.Linv[i][2]) * c.n[i])) + 1;
			ctr[i] = static_cast<int>(lround((c.frac[x][i] - c.origin[i]) * c.n[i]));
		}
#pragma omp parallel for if(2 * ext[0] < n0)
		for (int i = -ext[0]; i <= ext[0]; i++)
			for (int j = -ext[1]; j <= ext[1]; j++)
				for (int k = -ext[2]; k <= ext[2]; k++) {
					const double d[3] = { c.origin[0] + double(ctr[0] + i) / n0 - c.frac[x][0], c.origin[1] + double(ctr[1] + j) / n1 - c.frac[x][1], c.origin[2] + double(ctr[2] + k) / n2 - c.frac[x][2] };
					double r2 = 0.0;
					for (int y = 0; y < 3; y++)
						r2 += pow(c.L[y][0] * d[0] + c.L[y][1] * d[1] + c.L[y][2] * d[2], 2);
					if (r2 >= R * R)
						continue;
					const double t = sqrt(r2) / dr;
					const int m = static_cast<int>(t);
					f((static_cast<size_t>(((ctr[0] + i) % n0 + n0) % n0) * n1 + ((ctr[1] + j) % n1 + n1) % n1) * n2 + ((ctr[2] + k) % n2 + n2) % n2, v[m] + (t - m) * (v[m + 1] - v[m]));
				}
	};
	vec pro(N, 0.0);
	for (int x = 0; x < nc; x++)
		around(x, [&](const size_t idx, const double w) { pro[idx] += w; });
	vector<i3> hkl(sf.scatter_data.hkl_enlarged.begin(), sf.scatter_data.hkl_enlarged.end());
	for (int e = 0; e < hkl.size(); e++)
		err_checkf(2 * abs(hkl[e][0]) < n0 && 2 * abs(hkl[e][1]) < n1 && 2 * abs(hkl[e][2]) < n2, "The grid of the cube does not reach the reflection " + to_string(hkl[e][0]) + " " + to_string(hkl[e][1]) + " " + to_string(hkl[e][2]), log);
	const pocketfft::shape_t shape{ size_t(n0), size_t(n1), size_t(n2) }, axes{ 0, 1, 2 };
	const pocketfft::stride_t in_stride{ ptrdiff_t(sizeof(double)) * n1 * n2, ptrdiff_t(sizeof(double)) * n2, ptrdiff_t(sizeof(double)) },
		out_stride{ ptrdiff_t(sizeof(cdouble)) * n1 * nh, ptrdiff_t(sizeof(cdouble)) * nh, ptrdiff_t(sizeof(cdouble)) };
	vec buf(N);
	cvec out(static_cast<size_t>(n0) * n1 * nh);
	//the integral of buf times exp(2 pi i h.x) over the cell, the -h half of the r2c spectrum by conjugation
	const auto transform = [&]() { pocketfft::r2c(shape, in_stride, out_stride, axes, pocketfft::BACKWARD, buf.data(), out.data(), dv, size_t(max(threads, 1))); };
	const auto at = [&](const i3& h) {
		const int i = (h[0] % n0 + n0) % n0, j = (h[1] % n1 + n1) % n1, l = (h[2] % n2 + n2) % n2;
		const cdouble F = l < nh ? out[(static_cast<size_t>(i) * n1 + j) * nh + l] : conj(out[(static_cast<size_t>((n0 - i) % n0) * n1 + (n1 - j) % n1) * nh + (n2 - l) % n2]);
		return F * polar(1.0, constants::TWO_PI * (h[0] * c.origin[0] + h[1] * c.origin[1] + h[2] * c.origin[2]));
	};
	//copy x = R x_a + t of atom a about its own position: g_x(h) = f_a(h R), so f_a(k) = mean over the copies of g_x(k R^-1)
	cvec2 sfs(na, cvec(hkl.size(), 0.0));
	vec pop(nc, 0.0);
	for (int x = 0; x < nc; x++) {
		fill(buf.begin(), buf.end(), 0.0);
		around(x, [&](const size_t idx, const double w) { if (pro[idx] > 0.0) buf[idx] += w / pro[idx] * c.rho[idx]; });
		for (size_t v = 0; v < N; v++)
			pop[x] += buf[v] * dv;
		transform();
		double R[3][3], Ri[3][3];
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				R[i][j] = sf.unit_cell.get_sym(j, i, op[x]);
		invert3(R, Ri);
		const int a = of[x];
#pragma omp parallel for
		for (int e = 0; e < hkl.size(); e++) {
			i3 k{ 0, 0, 0 };
			for (int j = 0; j < 3; j++)
				for (int i = 0; i < 3; i++)
					k[j] += static_cast<int>(lround(hkl[e][i] * Ri[i][j]));
			sfs[a][e] += at(k) * polar(1.0, -constants::TWO_PI * (k[0] * c.frac[x][0] + k[1] * c.frac[x][1] + k[2] * c.frac[x][2])) / double(copies[a]);
		}
	}
	double total = 0.0, parted = 0.0;
	int Z = 0;
	for (size_t v = 0; v < N; v++)
		total += c.rho[v] * dv;
	for (int x = 0; x < nc; x++)
		Z += c.Z[x], parted += pop[x];
	log << "Electrons in the cube: " << fixed << setprecision(4) << total << ", partitioned " << parted << ", nuclear charge " << Z << "\nHirshfeld charges (mean and spread over the copies in the cube):\n";
	for (int a = 0; a < na; a++) {
		double lo = 1e300, hi = -1e300, mean = 0.0;
		for (int x = 0; x < nc; x++)
			if (of[x] == a)
				lo = min(lo, c.Z[x] - pop[x]), hi = max(hi, c.Z[x] - pop[x]), mean += (c.Z[x] - pop[x]) / copies[a];
		log << "  " << left << setw(8) << sf.asym_atoms[a].label << right << setw(10) << mean << setw(10) << hi - lo << setw(5) << copies[a] << "\n";
	}
	copy(c.rho.begin(), c.rho.end(), buf.begin());
	transform();
	sf.calc_F_calc(sfs);
	double dev = 0.0, big = 0.0;
	int r = 0;
	for (const i3& h : sf.scatter_data.hkl) {
		dev = max(dev, abs(sf.scatter_data.F_calc[r++] - at(h)));
		big = max(big, abs(at(h)));
	}
	log << "Static F of the model against the transform of the whole cube: max deviation " << scientific << setprecision(3) << dev << " of max |F| " << fixed << setprecision(2) << big << endl;
	return sfs;
}

int run_synthetic_sf(options& opt, const char*, std::ostream& log)
{
	using namespace std;
	err_checkf(!opt.cif.empty() && filesystem::exists(opt.cif), "-synthetic_sf needs a CIF: -synthetic_sf <wfn> <cif>", log);
	err_checkf(opt.hkl_min_max_given, "-synthetic_sf needs the reflections to write: -hkl_min_max h_min h_max k_min k_max l_min l_max", log);
	if (!opt.xcw_settings_path.empty())
		opt.loadXCWsettings();
	const string ext = opt.wfn.extension().string();
	const bool periodic = ext == ".cube" || ext == ".cub";
	err_checkf(!periodic || !opt.xcw_settings.grown, "-synthetic_sf: a periodic density takes the CIF's asymmetric unit, not a grown model", log);
	ostringstream sink;
	const cell uc(opt.cif, sink, opt.debug);
	const ivec2& b = opt.hkl_min_max;
	const double dmin = opt.dmin < 99.0 ? opt.dmin : 0.0;
	hkl_list hkl;
	for (int h = b[0][0]; h <= b[0][1]; h++)
		for (int k = b[1][0]; k <= b[1][1]; k++)
			for (int l = b[2][0]; l <= b[2][1]; l++)
				if ((h || k || l) && uc.get_d_of_hkl(i3{ h, k, l }) >= dmin)
					hkl.emplace(i3{ h, k, l });
	err_checkf(!hkl.empty(), "-synthetic_sf: no reflection in the -hkl_min_max box" + string(dmin > 0.0 ? " beyond -dmin" : ""), log);
	log << "Synthetic structure factors of " << opt.wfn.filename().string() << " in the crystal model of " << opt.cif.filename().string() << ": " << hkl.size() << " reflections" << endl;
	structure_factors sf(opt, &hkl);
	log << sf.model_summary;
	sf.set_phases();
	if (periodic) {
		const cvec2 sfs = periodic_form_factors(sf, opt.wfn, opt.threads, log);
		sf.set_DW();
		sf.set_anom();
		sf.calc_F_calc(sfs);
	}
	else {
		sf.set_DW();
		sf.set_anom();
		vector<WFN> wavy;
		wavy.emplace_back(opt.wfn, opt.charge, opt.mult, opt.debug);
		if (opt.ECP)
			wavy[0].set_has_ECPs(true, true, opt.ECP_mode);
		if (opt.groups[0].empty())
			opt.groups[0].push_back(0);
		//the whole table comes back to calc_F_calc instead of being streamed to a tscb
		opt.tsc_block_size = 0, opt.tsc_block_given = true;
		opt.label_tsc_output = true;
		sf.calc_F_calc(wavy, &sf.tsc_grids, log);
	}
	write_shelx_hkl(opt.wfn.parent_path() / (opt.wfn.stem().string() + "_synthetic.hkl"), sf.scatter_data.hkl, sf.scatter_data.F_calc, log);
	return 0;
}
