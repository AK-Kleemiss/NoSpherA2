#include "pch.h"
#include "td_density.h"
#include "wfn_class.h"
#include "dense_la.h"
#include <cstring>

//03: spin count, beta natural orbitals and occupations (02 had neither, 01 was occ's column-major)
static const char td_magic[8] = { 'N', 'O', 'S', 'T', 'D', 'D', '0', '3' };

//C^-1, false if C is singular
static bool inverse(const dMatrix2& C, dMatrix2& Xm) {
	const int n = static_cast<int>(C.extent(0));
	vec A = C.container(), X(n * n, 0.0);
	for (int k = 0; k < n; k++) X[k * n + k] = 1.0;
	if (solve_linear_systems(A, n, X, n) != 0) return false;
	Xm = reshape<dMatrix2>(X, Shape2D(n, n));
	return true;
}

dMatrix2 TdDensity::mo(const dMatrix2& M_ao) const {
	dMatrix2 Xm;
	err_checkf(inverse(C, Xm), "TdDensity: the natural orbitals are singular", std::cout);
	return la::mm(Xm, la::mm(M_ao, Xm, false, true));
}

bool write_td_density(const std::filesystem::path& path, const TdDensity& t) {
	std::ofstream o(path, std::ios::binary);
	const int32_t head[3] = { static_cast<int32_t>(t.C.extent(0)), t.Cb.size() ? 2 : 1, t.root };
	const double val[4] = { t.omega, t.mu[0], t.mu[1], t.mu[2] };
	o.write(td_magic, 8);
	o.write(reinterpret_cast<const char*>(head), sizeof(head));
	o.write(reinterpret_cast<const char*>(val), sizeof(val));
	for (const dMatrix2* m : { &t.C, &t.T, &t.dD, &t.D0, &t.Cb }) o.write(reinterpret_cast<const char*>(m->data()), static_cast<std::streamsize>(m->size() * sizeof(double)));
	o.write(reinterpret_cast<const char*>(t.occ.data()), static_cast<std::streamsize>(t.occ.size() * sizeof(double)));
	return bool(o) && t.occ.size() == size_t(head[1]) * head[0];
}

bool load_td_density(const WFN& wave, TdDensity& t, std::ostream& log) {
	std::filesystem::path side = wave.get_path();
	side.replace_extension(".td_dens");
	auto refuse = [&](const std::string& why) {
		log << "  no transition density from " << side.filename().string() << ": " << why << "\n";
		return false;
	};
	std::ifstream in(side, std::ios::binary);
	char magic[8];
	int32_t head[3];
	double val[4];
	if (!in.read(magic, 8) || std::memcmp(magic, td_magic, 8) != 0 || !in.read(reinterpret_cast<char*>(head), sizeof(head)) || !in.read(reinterpret_cast<char*>(val), sizeof(val)))
		return refuse("missing or not a transition-density file of this build");
	const int n = head[0], ns = head[1];
	if (n <= 0 || (ns != 1 && ns != 2) || ns * n != wave.get_nmo()) return refuse(std::to_string(ns * n) + " orbitals, the wavefunction has " + std::to_string(wave.get_nmo()));
	t.Cb = dMatrix2();
	for (dMatrix2* m : { &t.C, &t.T, &t.dD, &t.D0, &t.Cb }) {
		if (m == &t.Cb && ns == 1) break;
		*m = dMatrix2(n, n);
		if (!in.read(reinterpret_cast<char*>(m->data()), static_cast<std::streamsize>(m->size() * sizeof(double)))) return refuse("truncated");
	}
	t.occ = vec(ns * n);
	if (!in.read(reinterpret_cast<char*>(t.occ.data()), static_cast<std::streamsize>(t.occ.size() * sizeof(double)))) return refuse("truncated");
	t.root = head[2];
	t.omega = val[0];
	t.mu = { val[1], val[2], val[3] };
	t.source = side;
	double dev = 0.0;
	for (int i = 0; i < ns * n; i++) dev = std::max(dev, std::abs(t.occ[i] - wave.get_MO_occ(i)));
	if (dev > 1e-6) return refuse("its occupations differ from the wavefunction's by " + std::to_string(dev));
	//D0 + dD = sum_s C_s diag(occ_s) C_s^T
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++) {
			double P = t.D0(i, j) + t.dD(i, j);
			for (int s = 0; s < ns; s++) {
				const dMatrix2& C = s == 0 ? t.C : t.Cb;
				for (int k = 0; k < n; k++) P -= t.occ[s * n + k] * C(i, k) * C(j, k);
			}
			dev = std::max(dev, std::abs(P));
		}
	if (dev > 1e-6) return refuse("D0 + dD differs from the orbitals' density by " + std::to_string(dev) + ": not the density of these orbitals");
	return true;
}

double td_density_at(const WFN& wave, const dMatrix2& M_mo, const d3& p) {
	const int nmo = static_cast<int>(M_mo.extent(0));
	vec phi(nmo);
	for (int m = 0; m < nmo; m++) phi[m] = wave.computeMO(p, m);
	double rho = 0.0;
	for (int a = 0; a < nmo; a++)
		for (int b = 0; b < nmo; b++) rho += phi[a] * M_mo(a, b) * phi[b];
	return rho;
}
