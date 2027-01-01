#pragma once
//Probability density analysis (Luechow): the local maxima of |Psi(r1..rn)|^2 as the most likely arrangements of
//all electrons, each weighted with the probability of its basin of attraction. Heuer, Reuter & Luechow,
//Molecules 26 (2021) 911. Psi is one determinant or the determinant CI ORCA printed; there is no Jastrow factor.
#include "wfn_class.h"
#include "ci_rdm2.h"

struct options;
namespace pda
{
	struct settings
	{
		int samples = 10000;
		double d_sim = 0.2;     //bohr: maxima whose electrons all move less than this are one arrangement
		unsigned seed = 1;
	};
	//Psi over the electrons, alpha first; positions are x y z per electron in bohr
	class psi
	{
	public:
		//Occupations of 0, 1 and 2 give one determinant, others need dets (ORCA's strings over the active orbitals
		//behind the internal ones); err_checkf on anything else
		explicit psi(const WFN& w, const CiDets& ci = {});
		int n_el[2]{ 0, 0 };
		int n() const { return n_el[0] + n_el[1]; }
		size_t n_det() const { return det_c.size(); }
		struct work
		{
			vec phi, dphi;             //[e][orb] and [e][orb][3]
			vec W;                     //[e][orb]: d Psi / d phi_orb(r_e)
			vec D[2], adj[2], A;
			double value = 0.0;
		};
		void orbitals(const double* r, double* phi, double* dphi) const;
		void build(work& w, int spin = -1) const; //value and W from phi; spin >= 0: only that spin's rows of phi changed
		double minus_ln_p(const double* R, work& w, double* grad) const;
		int n_orb = 0;
	private:
		struct shell { int center; double exponent; int first, last; };
		std::vector<shell> shells;
		std::vector<std::array<int, 3>> lmn;
		vec coef, xyz;                 //[function][orb], [center][3]
		std::vector<ivec> strings[2];
		std::vector<std::array<int, 2>> det_s;
		vec det_c;
	};
	struct cluster
	{
		double weight = 0.0, err = 0.0; //basin probability; standard error from the independent walkers
		double phi = 0.0;               //-ln |Psi|^2 at its highest maximum
		vec R;                          //positions there
		vec corr;                       //[n*n] spin correlation 4 <ms_i ms_j> over the cluster
		int maxima = 0;                 //different maxima in it
	};
	struct site
	{
		enum { core, lone, shared } kind = lone;
		int atom = 0, bond = -1;        //the nucleus it is nearer to; index of the bond
	};
	struct bond_split
	{
		int a = 0, b = 0;
		std::map<std::array<int, 2>, double> weight; //electrons of the bond nearer to a, nearer to b
	};
	struct result
	{
		std::vector<cluster> clusters;  //by weight
		ivec2 bonded;
		std::vector<bond_split> bonds;
		int samples = 0, lost = 0;
		double acceptance = 0.0;
	};
	result analyse(const WFN& w, const psi& p, const settings& s);
	std::vector<site> sites(const WFN& w, const ivec2& bonds, const double* R, int n);
	//"C1-C2 1:1, O3 4": the electrons of every bond on either side, then the unshared ones
	std::string describe(const WFN& w, const ivec2& bonds, const std::vector<site>& s);
	//Exported for the tests: the permutation of B with the smallest summed distance; the largest single distance
	double match(const double* A, const double* B, int n, ivec& perm);
	int run(options& opt, std::ostream& file);
}
