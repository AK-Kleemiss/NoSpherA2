#include "pch.h"
#include "crystal_energies.h"
#include "nos_math.h"
#include <nlohmann/json.hpp>

namespace crystal_energies {
	vec2 real_sh_rotation(const int l, const vec2& R)
	{
		const int n = 2 * l + 1, K = 4 * n + 8;
		vec2 D(n, vec(n, 0.0));
		if (l == 0) { D[0][0] = 1.0; return D; }
		//Y_lm(R^-1 u) = sum_k D[k][m] Y_lk(u), least squares over a Fibonacci sphere, R^-1 = R^T
		vec2 Y(K, vec(n)), Yr(K, vec(n)), G(n, vec(n, 0.0));
		for (int k = 0; k < K; k++) {
			const double z = 1.0 - 2.0 * (k + 0.5) / K, r = std::sqrt(1.0 - z * z), phi = k * 2.399963229728653;
			const double u[3] = { r * std::cos(phi), r * std::sin(phi), z };
			double v[3];
			for (int x = 0; x < 3; x++) v[x] = R[0][x] * u[0] + R[1][x] * u[1] + R[2][x] * u[2];
			for (int m = 0; m < n; m++) Y[k][m] = constants::spherical_harmonic(l, m - l, u), Yr[k][m] = constants::spherical_harmonic(l, m - l, v);
		}
		for (int i = 0; i < n; i++)
			for (int j = 0; j < n; j++)
				for (int k = 0; k < K; k++) G[i][j] += Y[k][i] * Y[k][j];
		for (int m = 0; m < n; m++) {
			vec b(n, 0.0);
			for (int i = 0; i < n; i++)
				for (int k = 0; k < K; k++) b[i] += Y[k][i] * Yr[k][m];
			solve_linear_system(G, b);
			for (int i = 0; i < n; i++) D[i][m] = b[i];
		}
		return D;
	}

	void transform(WFN& aux, vec& coef, const vec2& R, const vec& t)
	{
		std::vector<atom> atoms = aux.get_atoms();
		std::map<int, vec2> D;
		int offset = 0;
		for (int a = 0; a < (int)atoms.size(); a++) {
			double x[3];
			for (int i = 0; i < 3; i++) x[i] = t[i] + R[i][0] * atoms[a].get_coordinate(0) + R[i][1] * atoms[a].get_coordinate(1) + R[i][2] * atoms[a].get_coordinate(2);
			for (int i = 0; i < 3; i++) atoms[a].set_coordinate(i, x[i]);
			int prim = 0;
			for (int shell = 0; shell < (int)atoms[a].get_shellcount_size(); shell++) {
				const int l = atoms[a].get_basis_set_entry(prim).get_type(), n = 2 * l + 1;
				if (D.find(l) == D.end()) D[l] = real_sh_rotation(l, R);
				err_checkf(offset + n <= (int)coef.size(), "More auxiliary functions than coefficients", std::cout);
				const vec c(coef.begin() + offset, coef.begin() + offset + n);
				for (int i = 0; i < n; i++) {
					coef[offset + i] = 0.0;
					for (int j = 0; j < n; j++) coef[offset + i] += D[l][i][j] * c[j];
				}
				offset += n, prim += atoms[a].get_shellcount(shell);
			}
		}
		err_checkf(offset == (int)coef.size(), "Coefficient count does not match the auxiliary basis", std::cout);
		aux.set_atoms(atoms);
	}

	std::vector<symop> symops(const cell& c)
	{
		const ivec3 sym = c.get_sym();
		const vec2 trans = c.get_trans();
		std::vector<symop> ops(trans[0].size());
		for (int s = 0; s < (int)ops.size(); s++) {
			ops[s].rot.assign(3, ivec(3));
			ops[s].trans.resize(3);
			for (int i = 0; i < 3; i++) {
				ops[s].trans[i] = trans[i][s];
				for (int j = 0; j < 3; j++) ops[s].rot[i][j] = sym[j][i][s];
			}
		}
		return ops;
	}

	std::string symop_string(const symop& op, const ivec& n)
	{
		const char axis[3] = { 'x', 'y', 'z' };
		std::string s;
		for (int i = 0; i < 3; i++) {
			std::string comp;
			for (int j = 0; j < 3; j++) {
				if (op.rot[i][j] == 0) continue;
				comp += op.rot[i][j] < 0 ? "-" : comp.empty() ? "" : "+";
				if (std::abs(op.rot[i][j]) != 1) comp += std::to_string(std::abs(op.rot[i][j])) + "*";
				comp += axis[j];
			}
			const double t = op.trans[i] + n[i];
			if (std::abs(t) > 1e-6) {
				const int twelfths = (int)std::lround(t * 12.0);
				if (std::abs(twelfths - t * 12.0) < 1e-6) {
					const int g = std::gcd(std::abs(twelfths), 12);
					comp += (twelfths < 0 ? "-" : "+") + std::to_string(std::abs(twelfths) / g) + (g == 12 ? "" : "/" + std::to_string(12 / g));
				}
				else comp += (t < 0 ? "-" : "+") + std::to_string(std::abs(t));
			}
			s += (i ? "," : "") + comp;
		}
		return s;
	}

	vec2 cell_matrix(const cell& c)
	{
		vec2 M(3, vec(3));
		for (int j = 0; j < 3; j++) {
			const vec v = c.get_coords_cartesian(j == 0, j == 1, j == 2, true);
			for (int i = 0; i < 3; i++) M[i][j] = v[i];
		}
		return M;
	}

	vec2 inverse3(const vec2& M)
	{
		vec2 I(3, vec(3));
		const double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
		err_checkf(std::abs(det) > 1e-12, "Singular cell matrix", std::cout);
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++) {
				const int r1 = (j + 1) % 3, r2 = (j + 2) % 3, c1 = (i + 1) % 3, c2 = (i + 2) % 3;
				I[i][j] = (M[r1][c1] * M[r2][c2] - M[r1][c2] * M[r2][c1]) / det;
			}
		return I;
	}

	namespace {
		std::string key(const vec& x)
		{
			char s[64];
			snprintf(s, sizeof(s), "%.3f %.3f %.3f", x[0], x[1], x[2]);
			return s;
		}
		vec mul(const vec2& M, const vec& v)
		{
			vec r(3, 0.0);
			for (int i = 0; i < 3; i++)
				for (int j = 0; j < 3; j++) r[i] += M[i][j] * v[j];
			return r;
		}
		vec2 mul(const vec2& A, const vec2& B)
		{
			vec2 C(3, vec(3, 0.0));
			for (int i = 0; i < 3; i++)
				for (int j = 0; j < 3; j++)
					for (int k = 0; k < 3; k++) C[i][j] += A[i][k] * B[k][j];
			return C;
		}
	}

	std::vector<pair> contacts(const cell& c, const std::vector<WFN>& mol, const double cutoff, const double radius)
	{
		const std::vector<symop> ops = symops(c);
		const vec2 M = cell_matrix(c), Mi = inverse3(M);
		const double cut = constants::ang2bohr(cutoff), cut2 = cut * cut, rl = constants::ang2bohr(radius);
		const int nm = (int)mol.size();
		vec2 cen(nm, vec(3, 0.0));
		vec rad(nm, 0.0), spacing(3);
		for (int i = 0; i < nm; i++) {
			const int na = mol[i].get_ncen();
			err_checkf(na > 0, "A molecule without atoms", std::cout);
			for (int a = 0; a < na; a++)
				for (int x = 0; x < 3; x++) cen[i][x] += mol[i].get_atom_coordinate(a, x) / na;
			for (int a = 0; a < na; a++) {
				double d2 = 0.0;
				for (int x = 0; x < 3; x++) d2 += std::pow(mol[i].get_atom_coordinate(a, x) - cen[i][x], 2);
				rad[i] = std::max(rad[i], std::sqrt(d2));
			}
		}
		//interplanar spacing along axis x is 1/|row x of M^-1|
		for (int x = 0; x < 3; x++) spacing[x] = 1.0 / std::sqrt(Mi[x][0] * Mi[x][0] + Mi[x][1] * Mi[x][1] + Mi[x][2] * Mi[x][2]);
		std::vector<pair> out;
		for (int i = 0; i < nm; i++) {
			const int na = mol[i].get_ncen();
			vec2 PA(na, vec(3));
			for (int a = 0; a < na; a++)
				for (int x = 0; x < 3; x++) PA[a][x] = mol[i].get_atom_coordinate(a, x);
			for (int j = i; j < nm; j++) {
				std::set<std::string> seen;
				const vec cA = mul(Mi, cen[i]);
				const int nb = mol[j].get_ncen();
				for (int s = 0; s < (int)ops.size(); s++) {
					vec2 Rf(3, vec(3));
					for (int x = 0; x < 3; x++)
						for (int y = 0; y < 3; y++) Rf[x][y] = ops[s].rot[x][y];
					const vec2 R = mul(M, mul(Rf, Mi));
					//rotated atoms and centroid of B, the lattice translation is added per image
					vec2 XB(nb, vec(3));
					for (int b = 0; b < nb; b++) {
						vec p(3);
						for (int x = 0; x < 3; x++) p[x] = mol[j].get_atom_coordinate(b, x);
						XB[b] = mul(R, p);
					}
					const vec cR = mul(R, cen[j]);
					vec cB0 = mul(Rf, mul(Mi, cen[j]));
					ivec base(3), range(3), n(3);
					for (int x = 0; x < 3; x++) cB0[x] += ops[s].trans[x], base[x] = (int)std::lround(cA[x] - cB0[x]), range[x] = (int)std::ceil(std::max(rad[i] + rad[j] + cut, rl) / spacing[x]) + 1;
					for (n[0] = base[0] - range[0]; n[0] <= base[0] + range[0]; n[0]++)
						for (n[1] = base[1] - range[1]; n[1] <= base[1] + range[1]; n[1]++)
							for (n[2] = base[2] - range[2]; n[2] <= base[2] + range[2]; n[2]++) {
								vec t(3), cX(3);
								for (int x = 0; x < 3; x++) t[x] = ops[s].trans[x] + n[x];
								const vec tc = mul(M, t);
								for (int x = 0; x < 3; x++) cX[x] = cR[x] + tc[x];
								double dc2 = 0.0;
								for (int x = 0; x < 3; x++) dc2 += std::pow(cX[x] - cen[i][x], 2);
								//no atom pair can be closer than the centroids minus both extents
								const double dc = std::sqrt(dc2);
								if (dc - rad[i] - rad[j] >= cut && dc >= rl) continue;
								double dmin2 = DBL_MAX;
								for (int b = 0; b < nb; b++)
									for (int a = 0; a < na; a++) {
										double d2 = 0.0;
										for (int x = 0; x < 3; x++) d2 += std::pow(XB[b][x] + tc[x] - PA[a][x], 2);
										dmin2 = std::min(dmin2, d2);
									}
								if (dmin2 >= cut2 && dc >= rl) continue;
								if (i == j && dc2 < 1e-6) continue;
								if (!seen.insert(key(cX)).second) continue;
								int w = 1;
								if (i == j) {
									//the same pair seen from B: A is the image of B under the inverse operation, a second neighbour of A unless it is B
									vec d(3), cY(3, 0.0);
									for (int x = 0; x < 3; x++) d[x] = cen[i][x] - tc[x];
									for (int x = 0; x < 3; x++)
										for (int y = 0; y < 3; y++) cY[x] += R[y][x] * d[y];
									w = key(cY) == key(cX) ? 1 : 2;
									seen.insert(key(cY));
								}
								pair p;
								p.A = i, p.B = j, p.op = s, p.w = w, p.contact = dmin2 < cut2, p.n = n, p.distance = constants::bohr2ang(dc), p.R = R, p.t = tc;
								p.centroid_A = cen[i], p.centroid_B = cX;
								for (int x = 0; x < 3; x++) p.centroid_A[x] = constants::bohr2ang(p.centroid_A[x]), p.centroid_B[x] = constants::bohr2ang(p.centroid_B[x]);
								p.symop = symop_string(ops[s], n);
								out.push_back(p);
							}
				}
			}
		}
		std::sort(out.begin(), out.end(), [](const pair& a, const pair& b) { return a.A != b.A ? a.A < b.A : a.B != b.B ? a.B < b.B : a.distance < b.distance; });
		return out;
	}

	dipole cell_dipole(const cell& c, const std::vector<Gaussian_Molecule>& molecules)
	{
		const std::vector<symop> ops = symops(c);
		const vec2 M = cell_matrix(c), Mi = inverse3(M);
		dipole D;
		D.M.assign(3, 0.0);
		for (const Gaussian_Molecule& m : molecules) {
			const std::vector<Gaussian_Atom>& at = m.atoms();
			const std::vector<Multipoles> q = m.electrical_moments(1);
			vec cen(3, 0.0), mu(3, 0.0);
			for (const Gaussian_Atom& a : at)
				for (int x = 0; x < 3; x++) cen[x] += a.centre()[x] / at.size();
			for (int a = 0; a < (int)at.size(); a++) {
				//q_1m in m = -1, 0, 1 order is the electron moment along y, z, x
				const double Q = at[a].Z() - q[a].q[0], p[3] = { q[a].q[3], q[a].q[1], q[a].q[2] };
				for (int x = 0; x < 3; x++) mu[x] += Q * (at[a].centre()[x] - cen[x]) - p[x];
			}
			//the images of a molecule on a special position coincide, each counts once
			std::set<std::array<long, 3>> seen;
			const vec f = mul(Mi, cen);
			for (const symop& op : ops) {
				vec2 Rf(3, vec(3));
				for (int x = 0; x < 3; x++)
					for (int y = 0; y < 3; y++) Rf[x][y] = op.rot[x][y];
				const vec g = mul(Rf, f);
				std::array<long, 3> k;
				for (int x = 0; x < 3; x++) k[x] = ((std::lround((g[x] + op.trans[x]) * 1000) % 1000) + 1000) % 1000;
				if (!seen.insert(k).second) continue;
				const vec Rmu = mul(mul(M, mul(Rf, Mi)), mu);
				for (int x = 0; x < 3; x++) D.M[x] += Rmu[x];
				D.Z++;
			}
		}
		D.volume = std::abs(M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]));
		D.E = -2.0 * constants::PI * (D.M[0] * D.M[0] + D.M[1] * D.M[1] + D.M[2] * D.M[2]) / (3.0 * D.volume * D.Z);
		return D;
	}

	bool read_charge(const std::string& s, int& q)
	{
		const char* b = s.data() + (s.size() > 1 && s[0] == '+');
		const auto r = std::from_chars(b, s.data() + s.size(), q);
		return !s.empty() && r.ec == std::errc() && r.ptr == s.data() + s.size();
	}

	job read_job(const std::filesystem::path& file)
	{
		err_checkf(std::filesystem::exists(file), "The job file does not exist: " + file.string(), std::cout);
		const std::filesystem::path dir = file.parent_path();
		auto resolve = [&dir](const std::string& p) { const std::filesystem::path q(p); return q.is_absolute() ? q : dir / q; };
		job J;
		J.output = resolve("interaction_energies.txt");
		std::ifstream in(file);
		std::string line;
		while (getline_universal(in, line)) {
			const std::string entry = trim(line);
			if (entry.empty() || entry[0] == '#') continue;
			std::istringstream ss(entry);
			std::string key, a, b;
			ss >> key >> a;
			std::getline(ss, b);
			b = trim(b);
			if (key == "cif") J.cif = resolve(a);
			else if (key == "cutoff") J.cutoff = std::stod(a);
			else if (key == "lattice") J.lattice = std::stod(a);
			else if (key == "output") J.output = resolve(a);
			else if (key == "molecule") {
				//molecule <structure> [<charge>] [<coef.npy>]
				std::istringstream rest(b);
				std::string first;
				rest >> first;
				int q = 0;
				const bool has_q = read_charge(first, q);
				if (has_q) b.clear(), std::getline(rest, b), b = trim(b);
				J.structures.push_back(resolve(a)), J.coefficients.push_back(b.empty() ? std::filesystem::path() : resolve(b));
				J.charges.push_back(has_q ? std::optional<int>(q) : std::nullopt);
			}
			else err_checkf(false, "Unknown keyword \"" + key + "\" in " + file.string(), std::cout);
		}
		err_checkf(!J.cif.empty(), "The job file " + file.string() + " names no cif", std::cout);
		err_checkf(!J.structures.empty(), "The job file " + file.string() + " names no molecule", std::cout);
		return J;
	}

	/*E_latt = 1/(2 N) sum_A sum_X E_AX in kJ/mol, a listed pair stands for w neighbours of A, or for one of A and one of B;
	the weight falls linearly over the outer fifth of the sphere, the mean of the sums over those radii, which damps the
	shell-to-shell jumps of a sharp cutoff on polar molecules
	*/
	static vec lattice_sum(const std::vector<pair>& pairs, const int nm, const double radius, int& np)
	{
		const double kJ = constants::kcal_mol_per_hartree * 4.184;
		vec E(6, 0.0);
		np = 0;
		for (const pair& p : pairs) {
			if (p.distance >= radius) continue;
			const double f = (p.A == p.B ? p.w : 2) * std::min(1.0, (radius - p.distance) / (0.2 * radius)) * kJ / (2.0 * nm), e[6] = { p.E.electrostatic(), p.E.pol_A + p.E.pol_B, p.E.disp, p.E.rep - p.E.rep_x, p.E.rep_x, p.E.total() };
			for (int k = 0; k < 6; k++) E[k] += f * e[k];
			np++;
		}
		return E;
	}

	void write_table(const std::vector<pair>& pairs, const pathvec& structures, const dipole& D, std::ostream& out, const double radius)
	{
		const double kJ = constants::kcal_mol_per_hartree * 4.184;
		out << "# NoSpherA2 interaction energies in kJ/mol; B = symop(B) + n, centroids and R_AB in Angstrom\n";
		for (int i = 0; i < (int)structures.size(); i++) out << "# molecule " << i << " " << structures[i].string() << "\n";
		out << "# A B symop n1 n2 n3 R_AB xA yA zA xB yB zB E_elst E_pol E_disp E_rep E_xc E_total\n";  // E_rep = kinetic (or overlap) repulsion, E_xc = its exchange part
		for (const pair& p : pairs) {
			if (!p.contact) continue;
			out << p.A << " " << p.B << " " << p.symop << " " << p.n[0] << " " << p.n[1] << " " << p.n[2] << std::fixed << std::setprecision(4) << " " << p.distance;
			for (int x = 0; x < 3; x++) out << " " << p.centroid_A[x];
			for (int x = 0; x < 3; x++) out << " " << p.centroid_B[x];
			out << std::setprecision(3) << " " << p.E.electrostatic() * kJ << " " << (p.E.pol_A + p.E.pol_B) * kJ << " " << p.E.disp * kJ << " " << (p.E.rep - p.E.rep_x) * kJ << " " << p.E.rep_x * kJ << " " << p.E.total() * kJ << "\n";
		}
		const double debye = constants::bohr2ang(1.0) / constants::e_A2Debye;
		out << "# cell_dipole Mx My Mz |M| (Debye) Z V (A^3) dE_dip (kJ/mol per molecule, spherical direct sum to tin-foil)\n"
			<< std::setprecision(4) << "# cell_dipole " << D.M[0] * debye << " " << D.M[1] * debye << " " << D.M[2] * debye << " "
			<< std::sqrt(D.M[0] * D.M[0] + D.M[1] * D.M[1] + D.M[2] * D.M[2]) * debye << " " << D.Z << " " << constants::bohr2ang_p(D.volume, 3) << " " << D.E * kJ << "\n";
		if (radius > 0) {
			int np = 0;
			const vec E = lattice_sum(pairs, (int)structures.size(), radius, np);
			out << "# lattice R pairs E_elst E_pol E_disp E_rep E_xc E_total E_total+dE_dip (kJ/mol per molecule, molecule-centred sphere of radius R in A, tapered over 0.8-1 R)\n"
				<< std::setprecision(3) << "# lattice " << radius << " " << np;
			for (int k = 0; k < 6; k++) out << " " << E[k];
			out << " " << E[5] + D.E * kJ << "\n";
		}
		out << std::flush;
	}

	void write_json(const std::vector<pair>& pairs, const pathvec& structures, const dipole& D, const std::filesystem::path& file, const double radius, const options& opt)
	{
		using json = nlohmann::ordered_json;
		const double kJ = constants::kcal_mol_per_hartree * 4.184;
		const char *term[6] = { "E_ele", "E_pol", "E_disp", "E_rep", "E_xc", "E_tot" }, *exchange[4] = { "dirac", "pbe", "b88", "r2scan" };
		json j = { { "units", "kJ/mol, angstrom" }, { "molecules", json::array() },
			{ "model", { { "repulsion_overlap", opt.repulsion_overlap }, { "repulsion_exchange", exchange[opt.repulsion_exchange] }, { "d4", opt.d4_functional }, { "scale", json::object() } } }, { "pairs", json::array() } };
		for (int i = 0; i < (int)structures.size(); i++) j["molecules"].push_back(structures[i].generic_string());
		for (int k = 0; k < 5; k++) j["model"]["scale"][term[k]] = 1.0;
		for (const pair& p : pairs) {
			if (!p.contact) continue;
			const double e[6] = { p.E.electrostatic(), p.E.pol_A + p.E.pol_B, p.E.disp, p.E.rep - p.E.rep_x, p.E.rep_x, p.E.total() };
			json q = { { "A", p.A }, { "B", p.B }, { "symop", p.symop }, { "n", p.n }, { "distance", p.distance }, { "weight", p.w }, { "centroid_A", p.centroid_A }, { "centroid_B", p.centroid_B } };
			for (int k = 0; k < 6; k++) q[term[k]] = e[k] * kJ;
			j["pairs"].push_back(q);
		}
		j["cell_dipole_energy"] = D.E * kJ;
		if (radius > 0) {
			int np = 0;
			const vec E = lattice_sum(pairs, (int)structures.size(), radius, np);
			j["lattice"] = { { "radius", radius }, { "pairs", np } };
			for (int k = 0; k < 6; k++) j["lattice"][term[k]] = E[k];
			j["lattice"]["E_tot_dipole_corrected"] = E[5] + D.E * kJ;
		}
		std::ofstream out(file);
		err_checkf(out.good(), "Could not write " + file.string(), std::cout);
		out << j.dump(1) << "\n";
	}

	int run(options& opt)
	{
		const job J = read_job(opt.interaction_energies_job);
		cell c(J.cif, std::cout, opt.debug, true);
		std::cout << std::endl;
		std::vector<Gaussian_Molecule> mol;
		std::vector<WFN> aux;
		for (int i = 0; i < (int)J.structures.size(); i++) {
			WFN w(J.structures[i]);
			if (J.charges[i]) w.set_charge(*J.charges[i]);
			mol.emplace_back(w, opt, J.coefficients[i]);
			aux.push_back(mol.back().basis());
		}
		double radius = J.lattice;
		for (int i = 0; i < (int)mol.size() && radius > 0; i++) {
			//a fractional charge q adds q^2 pi rho R^2 to a spherical sum: scale the density to the nearest integer charge
			const double q = mol[i].charge(), N = mol[i].electrons(), qi = std::round(q);
			vec cf = mol[i].coefficients();
			for (int k = 0; k < (int)cf.size(); k++) cf[k] *= (N + q - qi) / N;
			mol[i] = Gaussian_Molecule(mol[i].basis(), cf);
			std::cout << "Molecule " << i << " net charge " << std::fixed << std::setprecision(4) << q << ", density scaled by " << (N + q - qi) / N << " to " << qi << "\n";
			//a charged molecule needs an Ewald sum
			if (qi != 0) radius = 0, std::cout << "Charged molecule, no lattice sum\n";
		}
		std::vector<pair> pairs = contacts(c, aux, J.cutoff, radius);
		std::cout << pairs.size() << " molecule pairs within " << J.cutoff << " A";
		if (radius > 0) std::cout << " or centroids within " << radius << " A";
		std::cout << std::endl;
		const double kJ = constants::kcal_mol_per_hartree * 4.184;
		for (int p = 0; p < (int)pairs.size(); p++) {
			pairs[p].E = mol[pairs[p].A].interaction(mol[pairs[p].B].transformed(pairs[p].R, pairs[p].t), opt.repulsion_overlap, opt.repulsion_exchange, opt.d4_functional);
			// flushed per pair: Olex2 tails this line for its progress display
			std::cout << "PAIR " << p + 1 << "/" << pairs.size() << " " << pairs[p].A << " " << pairs[p].B << " " << pairs[p].symop << " n=" << pairs[p].n[0] << "," << pairs[p].n[1] << "," << pairs[p].n[2]
					  << std::fixed << std::setprecision(3) << " R=" << pairs[p].distance << " total=" << pairs[p].E.total() * kJ << " kJ/mol" << std::endl;
		}
		const dipole D = cell_dipole(c, mol);
		std::ofstream out(J.output);
		err_checkf(out.good(), "Could not write " + J.output.string(), std::cout);
		write_table(pairs, J.structures, D, out, radius);
		write_table(pairs, J.structures, D, std::cout, radius);
		//an output that is itself .json keeps the table: the pairs go beside it
		const std::filesystem::path json = std::filesystem::path(J.output).replace_extension(J.output.extension() == ".json" ? ".pairs.json" : ".json");
		write_json(pairs, J.structures, D, json, radius, opt);
		std::cout << "Wrote " << J.output.string() << " and " << json.string() << std::endl;
		return 0;
	}
}
