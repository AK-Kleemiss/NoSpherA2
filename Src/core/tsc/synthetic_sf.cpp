#include "pch.h"
#include "synthetic_sf.h"
#include "structure_factors.h"

int run_synthetic_sf(options& opt, const char*, std::ostream& log)
{
	using namespace std;
	err_checkf(!opt.cif.empty() && filesystem::exists(opt.cif), "-synthetic_sf needs a CIF: -synthetic_sf <wfn> <cif>", log);
	err_checkf(opt.hkl_min_max_given, "-synthetic_sf needs the reflections to write: -hkl_min_max h_min h_max k_min k_max l_min l_max", log);
	if (!opt.xcw_settings_path.empty())
		opt.loadXCWsettings();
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
	sf.set_DW();
	sf.set_phases();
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
	write_shelx_hkl(opt.wfn.parent_path() / (opt.wfn.stem().string() + "_synthetic.hkl"), sf.scatter_data.hkl, sf.scatter_data.F_calc, log);
	return 0;
}
