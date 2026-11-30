#include "pch.h"
#include "core/base/convenience.h"
#include "core/wfn/wfn_class.h"
#include "core/wfn/basis_set.h"
#include "core/integration/integration_params.h"
#include "core/integration/libCintKernels.h"
#include "core/integration/libCintMain.h"
#include "core/integration/gto_integrals.h"

//Temporary gate of the libcint -> bite switch: every integral NoSpherA2 takes from libcint, computed both ways in one
//binary, must agree to 1e-10 of the largest element. Removed with libcint.
namespace {
	double rel_diff(const vec& a, const vec& b) {
		EXPECT_EQ(a.size(), b.size());
		double d = 0.0, m = 0.0;
		for (size_t i = 0; i < std::min(a.size(), b.size()); i++) {
			d = std::max(d, std::abs(a[i] - b[i]));
			m = std::max(m, std::abs(a[i]));
		}
		return m > 0.0 ? d / m : d;
	}
	struct Case { const char* dir; const char* file; const char* aux; };
	const Case cases[] = {
		{ "epoxide_gbw", "epoxide.gbw", "combo_basis_fit" },
		{ "water_pv6z", "water.gbw", "def2-universal-jkfit" },
		{ "molden_file", "F_full.molden", "def2-universal-jkfit" },
		{ "alanine_occ", "alanine.owf.fchk", "def2-universal-jkfit" },
		{ "RGBI_groups", "nh3li.gbw", "combo_basis_fit" },
		{ "ECP_SF", "Au2Br2.gbw", "def2-universal-jkfit" },
	};
	constexpr double tol = 1e-10;
}

TEST(BiteGateTests, TwoCentreIntegralsMatchLibcint) {
	for (const Case& c : cases) {
		const std::filesystem::path p = nos_test_repo_root() / "tests" / c.dir / c.file;
		if (!std::filesystem::exists(p)) { ADD_FAILURE() << p << " missing"; continue; }
		WFN wave(p);
		std::vector<std::shared_ptr<BasisSet>> basis{ BasisSetLibrary::get_basis_set(c.aux) };
		const WFN aux = generate_aux_wfn(wave, basis);
		Int_Params np(wave), ap(aux);
		vec a, b;
		compute2C<Overlap2C_SPH>(np, a); compute2C(Int2C::Overlap_SPH, np, b);
		const double s = rel_diff(a, b);
		compute2C<Dipole2C_SPH>(np, a, 3); compute2C(Int2C::Dipole_SPH, np, b);
		const double r = rel_diff(a, b);
		compute2C<Coulomb2C_SPH>(ap, a); compute2C(Int2C::Coulomb_SPH, ap, b);
		const double j = rel_diff(a, b);
		compute2C<Overlap2C_SPH>(ap, a); compute2C(Int2C::Overlap_SPH, ap, b);
		const double sa = rel_diff(a, b);
		Int_Params pab(np, ap);
		compute2C<Coulomb2C_SPH>(pab, a, 1, (int)np.get_nbas()); compute2C(Int2C::Coulomb_SPH, pab, b, (int)np.get_nbas());
		const double jab = rel_diff(a, b);
		compute2C<Overlap2C_CRT>(np, a); compute2C(Int2C::Overlap_CRT, np, b);
		const double sc = rel_diff(a, b);
		compute2C<Coulomb2C_CRT>(ap, a); compute2C(Int2C::Coulomb_CRT, ap, b);
		const double jc = rel_diff(a, b);
		std::cout << c.file << ": S " << s << " r " << r << " J_aux " << j << " S_aux " << sa << " J_AB " << jab << " S_cart " << sc << " J_cart " << jc << std::endl;
		EXPECT_LT(s, tol) << c.file; EXPECT_LT(r, tol) << c.file; EXPECT_LT(j, tol) << c.file; EXPECT_LT(sa, tol) << c.file;
		EXPECT_LT(jab, tol) << c.file; EXPECT_LT(sc, tol) << c.file; EXPECT_LT(jc, tol) << c.file;
	}
}

TEST(BiteGateTests, DensityProjectionsMatchLibcint) {
	for (const Case& c : cases) {
		const std::filesystem::path p = nos_test_repo_root() / "tests" / c.dir / c.file;
		if (!std::filesystem::exists(p)) { ADD_FAILURE() << p << " missing"; continue; }
		WFN wave(p);
		std::vector<std::shared_ptr<BasisSet>> basis{ BasisSetLibrary::get_basis_set(c.aux) };
		const WFN aux = generate_aux_wfn(wave, basis);
		Int_Params np(wave), ap(aux);
		const dMatrix2 dm = wave.get_dm();
		vec a, b, sens((size_t)ap.get_nao());
		for (size_t i = 0; i < sens.size(); i++) sens[i] = 1.0 + 0.1 * (i % 7);
		computeRho<Coulomb3C_SPH>(np, ap, dm, a); computeRho(Int3C::Coulomb_SPH, np, ap, dm, b);
		const double full = rel_diff(a, b);
		computeRho<Coulomb3C_SPH>(np, ap, dm, a, std::nullopt, &sens); computeRho(Int3C::Coulomb_SPH, np, ap, dm, b, &sens);
		const double screened = rel_diff(a, b);
		computeRho<Overlap3C_SPH>(np, ap, dm, a); computeRho(Int3C::Overlap_SPH, np, ap, dm, b);
		const double ovl = rel_diff(a, b);
		std::cout << c.file << ": rho_J " << full << " screened " << screened << " rho_S " << ovl << std::endl;
		EXPECT_LT(full, tol) << c.file; EXPECT_LT(screened, tol) << c.file; EXPECT_LT(ovl, tol) << c.file;
	}
}
