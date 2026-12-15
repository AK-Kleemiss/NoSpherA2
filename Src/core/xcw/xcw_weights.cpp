#include "pch.h"
#include "structure_factors.h"
#include "AtomGrid.h"
#include "spherical_density.h"
#include "tuning.h"
#include <bite/grid.hpp>
#include "citations.h"

//TFVC, MBIS and EMBIS shares on XCW's grid from the density the SCF carries, see structure_factors::xcw_grid. The fits are
//the stand-alone ones, make_chi, make_MBIS_vectors and make_EMBIS_tensors, on setup_grid's points, each MBIS/EMBIS fit
//starting from the last. Their response to rho is left out of the perturbation: within an evaluation the shares are fixed
struct xcw_weights {
	explicit xcw_weights(const bite::Basis& b) : ao(b) {}
	PartitionType part = PartitionType::Hirshfeld;
	WFN atoms;
	vec3 grid; //[atom][GridData::GridIndex] what the fits read: points, w0 and rho
	ivec np;
	bite::Basis ao;
	vec x, y, z, chi;
	ivec Z;
	std::vector<std::pair<vec, vec>> mbis;
	std::vector<std::pair<vec2, vec>> embis;
	int fits = 0, sweeps = 0;
	double ms = 0;
	std::string said;
};

void structure_factors::setup_grid_weights(const bite::Basis& ao)
{
	const int ng = static_cast<int>(XG.w0.size());
	XG.ws = std::make_shared<xcw_weights>(ao);
	xcw_weights& W = *XG.ws;
	W.part = opt->partition_type;
	W.x.resize(ng); W.y.resize(ng); W.z.resize(ng); W.Z.resize(ng);
	W.grid.assign(ng, vec2(GridData::GridIndex::WFN_DENSITY + 1));
	W.np.resize(ng);
	for (int g = 0; g < ng; g++) {
		atom a;
		for (int i = 0; i < 3; i++) a.set_coordinate(i, asym_atoms[g].pos[i]);
		a.set_charge(asym_atoms[g].type);
		W.atoms.push_back_atom(a);
		W.x[g] = asym_atoms[g].pos[0]; W.y[g] = asym_atoms[g].pos[1]; W.z[g] = asym_atoms[g].pos[2]; W.Z[g] = asym_atoms[g].type;
		const int n = W.np[g] = static_cast<int>(XG.w0[g].size());
		vec2& G = W.grid[g];
		G[GridData::GridIndex::X].resize(n); G[GridData::GridIndex::Y].resize(n); G[GridData::GridIndex::Z].resize(n);
		for (int p = 0; p < n; p++) {
			G[GridData::GridIndex::X][p] = W.x[g] + XG.d1[g][p];
			G[GridData::GridIndex::Y][p] = W.y[g] + XG.d2[g][p];
			G[GridData::GridIndex::Z][p] = W.z[g] + XG.d3[g][p];
		}
		G[GridData::GridIndex::WEIGHT] = XG.w0[g];
		G[GridData::GridIndex::WFN_DENSITY].resize(n);
	}
	XG.rho_s.assign(ng, vec());
	std::cout << "XCW " << (W.part == PartitionType::TFVC ? "TFVC" : W.part == PartitionType::MBIS ? "MBIS" : "EMBIS")
		<< " shares on the grid follow the density; Hirshfeld's until the first one" << std::endl;
	citations::cite(W.part == PartitionType::TFVC ? citations::Method::TFVC : citations::Method::MBIS, std::cout);
	if (W.part == PartitionType::EMBIS) citations::cite(citations::Method::EMBIS, std::cout);
}

void structure_factors::update_grid_weights(const vec2& rho, const dMatrix2& D)
{
	xcw_weights& W = *XG.ws;
	const auto t0 = std::chrono::steady_clock::now();
	const int ng = static_cast<int>(W.np.size());
	const char* tl = tuning("NOSPHERA2_XCW_WEIGHT_TOL");
	const double tol = std::max(XG.tol, tl ? std::atof(tl) : 1e-6);
	if (W.part == PartitionType::TFVC) {
		//chi from the line densities of D itself, rho = 2 chi^T D chi as grid_rho has it
		const int n = static_cast<int>(D.extent(0));
		const DensityBatch line = [&](const int m, const double* x, const double* y, const double* z, double* out) {
			vec p(3 * static_cast<size_t>(m)), phi(static_cast<size_t>(m) * n), t(static_cast<size_t>(m) * n);
			for (int i = 0; i < m; i++) { p[3 * static_cast<size_t>(i)] = x[i]; p[3 * static_cast<size_t>(i) + 1] = y[i]; p[3 * static_cast<size_t>(i) + 2] = z[i]; }
			//phi row-major m x n as bite writes it, t = phi D
			bite::ao_values(W.ao, m, p.data(), 0, phi.data());
			if (m > 0 && n > 0)
				cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, n, n, 1.0, phi.data(), n, D.data(), n, 0.0, t.data(), n);
			for (int i = 0; i < m; i++) {
				double s = 0.0;
				for (int j = 0; j < n; j++) s += t[static_cast<size_t>(i) * n + j] * phi[static_cast<size_t>(i) * n + j];
				out[i] = 2.0 * s;
			}
		};
		//make_chi's warnings once each, not at every fit
		std::stringstream said;
		std::streambuf* const old = std::cout.rdbuf(said.rdbuf());
		vec dab(static_cast<size_t>(ng) * ng);
		for (int a = 0; a < ng; a++)
			for (int b = 0; b < ng; b++) dab[static_cast<size_t>(a) * ng + b] = std::hypot(W.x[b] - W.x[a], W.y[b] - W.y[a], W.z[b] - W.z[a]);
		vec chi = make_chi(W.atoms, 40, true, false, line);
		//a neighbour pair whose line density has no minimum falls back to chi 1 in make_chi; here it takes d_A/d_B at the
		//inflection where the minimum and the maximum met (vertex of the sampled slope), so chi stays continuous in rho
		for (int a = 0; a < ng && !tuning("NOSPHERA2_XCW_CHI_FALLBACK"); a++)
			for (int b = a + 1; b < ng; b++) {
				const size_t ab = static_cast<size_t>(a) * ng + b, ba = static_cast<size_t>(b) * ng + a;
				if (chi[ab] != 1.0 || dab[ab] > constants::far_away) continue;
				const double mx = 0.5 * (W.x[a] + W.x[b]), my = 0.5 * (W.y[a] + W.y[b]), mz = 0.5 * (W.z[a] + W.z[b]);
				bool nb = true;
				for (int c = 0; c < ng && nb; c++)
					nb = c == a || c == b || std::hypot(mx - W.x[c], my - W.y[c], mz - W.z[c]) >= 0.5 * dab[ab];
				if (!nb) continue;
				const int m = 40;
				vec t(m), x(m), y(m), z(m), r(m);
				for (int i = 0; i < m; i++) {
					t[i] = 1e-6 + i * (1.0 - 2e-6) / (m - 1);
					x[i] = W.x[a] + t[i] * (W.x[b] - W.x[a]); y[i] = W.y[a] + t[i] * (W.y[b] - W.y[a]); z[i] = W.z[a] + t[i] * (W.z[b] - W.z[a]);
				}
				line(m, x.data(), y.data(), z.data(), r.data());
				int k = 1, turns = 0;
				for (int i = 1; i < m - 1; i++) {
					turns += (r[i] - r[i - 1]) * (r[i + 1] - r[i]) < 0.0;
					if (std::abs(r[i + 1] - r[i]) < std::abs(r[k + 1] - r[k])) k = i;
				}
				if (turns > 0 || k + 2 >= m) continue;
				const double s0 = r[k] - r[k - 1], s1 = r[k + 1] - r[k], s2 = r[k + 2] - r[k + 1], den = s0 - 2.0 * s1 + s2;
				const double u = std::abs(den) > 0.0 ? std::clamp(0.5 * (s0 - s2) / den, -1.0, 1.0) : 0.0;
				const double tt = t[k] + (0.5 + u) * (t[1] - t[0]);
				chi[ab] = tt / (1.0 - tt);
				chi[ba] = 1.0 / chi[ab];
			}
		W.chi = chi;
		std::cout.rdbuf(old);
		if (said.str() != W.said) std::cout << said.str();
		W.said = said.str();
		//NOSPHERA2_XCW_TFVC_OLD: the Becke and TFVC pass of the stand-alone grid, the reference
		const bool old_tfvc = tuning("NOSPHERA2_XCW_TFVC_OLD") != nullptr;
#pragma omp parallel
		{
			vec pa(ng), dist(ng), pa_b(ng);
			for (int g = 0; g < ng; g++) {
				const vec2& G = W.grid[g];
#pragma omp for schedule(dynamic, 256) nowait
				for (int p = 0; p < W.np[g]; p++)
					XG.w[g][p] = XG.w0[g][p] * (old_tfvc ? get_integration_weights(ng, W.Z.data(), W.x.data(), W.y.data(), W.z.data(), g,
						G[GridData::GridIndex::X][p], G[GridData::GridIndex::Y][p], G[GridData::GridIndex::Z][p], pa_b, pa, W.chi, dab.data())[1]
						: get_tfvc_weight(ng, W.x.data(), W.y.data(), W.z.data(), g, G[GridData::GridIndex::X][p], G[GridData::GridIndex::Y][p],
						G[GridData::GridIndex::Z][p], pa, dist, W.chi, dab.data()));
			}
		}
	}
	else {
		for (int g = 0; g < ng; g++)
			for (int p = 0; p < W.np[g]; p++) W.grid[g][GridData::GridIndex::WFN_DENSITY][p] = rho[g][p] / XG.w0[g][p];
		std::ostream none(nullptr);
		//NOSPHERA2_XCW_WEIGHT_MIX: 1 SQUAREM on the fits, 0 the plain fixed point
		const char* mx = tuning("NOSPHERA2_XCW_WEIGHT_MIX");
		const int mix = mx ? std::atoi(mx) : 1;
		int k = 0;
		if (W.part == PartitionType::MBIS || W.embis.empty()) {
			W.mbis = make_MBIS_vectors(W.atoms, W.grid, W.np, false, none, W.mbis, tol, &k, mix);
			W.sweeps += k;
		}
		if (W.part == PartitionType::EMBIS) {
			W.embis = make_EMBIS_tensors(W.atoms, W.grid, W.np, false, W.mbis, none, W.embis, tol, &k, mix);
			W.sweeps += k;
		}
		std::vector<MBIS_Atom> m;
		std::vector<EMBIS_Atom> e;
		for (int a = 0; a < ng; a++)
			if (W.part == PartitionType::MBIS) m.emplace_back(W.Z[a], W.mbis[a].first, W.mbis[a].second);
			else e.emplace_back(W.Z[a], W.embis[a].first, W.embis[a].second);
		//the share of g at its own points, rho_g / Sum_a rho_a of the fitted pro-atoms out to the fits' reach
#pragma omp parallel
		for (int g = 0; g < ng; g++) {
			const vec2& G = W.grid[g];
#pragma omp for schedule(static) nowait
			for (int p = 0; p < W.np[g]; p++) {
				double own = 0, all = 0;
				for (int a = 0; a < ng; a++) {
					const d3 d = { G[GridData::GridIndex::X][p] - W.x[a], G[GridData::GridIndex::Y][p] - W.y[a], G[GridData::GridIndex::Z][p] - W.z[a] };
					const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
					if (r2 > constants::far_away_sq) continue;
					const double v = W.part == PartitionType::MBIS ? m[a].get_radial_density(std::sqrt(r2)) : e[a].get_density(d);
					all += v;
					if (a == g) own = v;
				}
				XG.w[g][p] = all > 0.0 ? XG.w0[g][p] * own / all : 0.0;
			}
		}
	}
	W.fits++;
	W.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

std::string structure_factors::grid_weight_report()
{
	if (!XG.ws) return "";
	xcw_weights& W = *XG.ws;
	std::ostringstream s;
	s << (W.part == PartitionType::TFVC ? "TFVC" : W.part == PartitionType::MBIS ? "MBIS" : "EMBIS") << " shares: " << W.fits << " fits";
	if (W.part != PartitionType::TFVC) s << ", " << W.sweeps << " sweeps";
	s << ", " << std::fixed << std::setprecision(2) << W.ms / 1000.0 << " s";
	W.fits = W.sweeps = 0;
	W.ms = 0;
	return s.str();
}
