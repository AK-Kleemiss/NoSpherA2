#pragma once
#include <dusk/scf.hpp>
#include <bite/basis.hpp>
#include <cstddef>
#include <functional>
#include <vector>

//(ab|cd) over the basis-function pairs a >= b that survive a Schwarz screen, packed over the 8-fold symmetry in the
//layout eri_gpu_hold takes: kept pairs numbered in (a, b) order, the integrals the lower triangle over that numbering,
//k >= l at k(k+1)/2 + l. The pairs of first index c run first[c] .. first[c + 1]; idx[a(a+1)/2 + b] is the kept-pair
//number of a pair, -1 for a dropped one. The integrals of a shell quartet whose Schwarz bound is below the threshold
//stay 0.
struct packed_eri {
	int n = 0;
	std::vector<double> v;
	std::vector<int> pa, pb, first, idx;
	int npairs() const { return static_cast<int>(pa.size()); }
	size_t bytes() const { return sizeof(double) * (size_t)npairs() * (npairs() + 1) / 2; }
	//The kept pairs from the diagonal quartets (ab|ab): a pair stays where sqrt((ab|ab)) times the largest such bound
	//reaches threshold. Computes no other integral, so bytes() tells what fill() would allocate
	void screen(const bite::Basis& basis, double threshold);
	//The integrals of the kept pairs, with bite
	void fill(const bite::Basis& basis, double threshold);
	//Host contraction of the same integrals for one symmetric n x n density (row- and column-major alike):
	//J_ab = sum_cd (ab|cd) D_cd, K_ab = sum_cd (ac|bd) D_cd, the scaling of eri_gpu_JK and of dusk::JKCallback.
	//K may be null
	void jk(const double* D, double* J, double* K) const;
	void clear() { *this = packed_eri{}; }

private:
	//Schwarz bound of each shell pair P >= Q, packed P(P+1)/2 + Q
	std::vector<double> qsh_;
};

//One density's J and K, as eri_gpu_JK or packed_eri::jk: D, J and K n x n, symmetric
using single_jk = std::function<void(const double* D, double* J, double* K)>;

//dusk's J/K hook (contract at dusk::JKCallback) from a build of one density: J and K of each of the nd spin densities
//in turn, K into scratch when dusk asks for J only. Throws std::invalid_argument for a matrix that is not n x n
dusk::JKCallback jk_callback(single_jk one, int n);
