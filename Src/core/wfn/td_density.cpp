#include "pch.h"
#include "td_density.h"
#include "wfn_class.h"

static const char td_magic[8] = { 'N', 'O', 'S', 'T', 'D', 'D', '0', '1' };

occ::Mat TdDensity::mo(const occ::Mat& M_ao) const {
	const Eigen::PartialPivLU<occ::Mat> lu(C);
	const occ::Mat X = lu.solve(M_ao);
	return lu.solve(X.transpose()).transpose();
}

bool write_td_density(const std::filesystem::path& path, const TdDensity& t) {
	std::ofstream o(path, std::ios::binary);
	const int32_t head[3] = { static_cast<int32_t>(t.C.rows()), static_cast<int32_t>(t.C.cols()), t.root };
	const double val[4] = { t.omega, t.mu[0], t.mu[1], t.mu[2] };
	o.write(td_magic, 8);
	o.write(reinterpret_cast<const char*>(head), sizeof(head));
	o.write(reinterpret_cast<const char*>(val), sizeof(val));
	for (const occ::Mat* m : { &t.C, &t.T, &t.dD, &t.D0 }) o.write(reinterpret_cast<const char*>(m->data()), static_cast<std::streamsize>(m->size() * sizeof(double)));
	return bool(o);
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
	if (head[0] <= 0 || head[1] != wave.get_nmo() || head[0] < head[1]) return refuse(std::to_string(head[1]) + " orbitals, the wavefunction has " + std::to_string(wave.get_nmo()));
	t.C.resize(head[0], head[1]);
	for (occ::Mat* m : { &t.T, &t.dD, &t.D0 }) m->resize(head[0], head[0]);
	for (occ::Mat* m : { &t.C, &t.T, &t.dD, &t.D0 })
		if (!in.read(reinterpret_cast<char*>(m->data()), static_cast<std::streamsize>(m->size() * sizeof(double)))) return refuse("truncated");
	t.root = head[2];
	t.omega = val[0];
	t.mu = { val[1], val[2], val[3] };
	t.source = side;
	occ::Mat N = t.mo(t.D0 + t.dD);
	double dev = 0.0;
	for (int p = 0; p < N.rows(); p++) {
		dev = std::max(dev, std::abs(N(p, p) - wave.get_MO_occ(p)));
		N(p, p) = 0.0;
	}
	dev = std::max(dev, N.cwiseAbs().maxCoeff());
	if (dev > 1e-6) return refuse("D0 + dD differs from the orbital occupations by " + std::to_string(dev) + ": not the density of these orbitals");
	return true;
}

double td_density_at(const WFN& wave, const occ::Mat& M_mo, const d3& p) {
	const int nmo = static_cast<int>(M_mo.rows());
	occ::Vec phi(nmo);
	for (int m = 0; m < nmo; m++) phi[m] = wave.computeMO(p, m);
	return phi.dot(M_mo * phi);
}
