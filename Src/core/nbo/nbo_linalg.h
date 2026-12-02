#pragma once
#include "convenience.h"
#include "nos_math.h"

#include <algorithm>
#include <cmath>

//Dense helpers on the row-major dMatrix2 for the NBO module, on top of the BLAS/LAPACK wrappers in nos_math.
//Matrices are small (basis size), so the helpers return by value; hot loops call cblas directly.
namespace nbo_la
{
	inline int nrows(const dMatrix2 &a) { return static_cast<int>(a.extent(0)); }
	inline int ncols(const dMatrix2 &a) { return static_cast<int>(a.extent(1)); }

	//op(a) op(b) by dgemm, op = transpose where the flag is set; any extent may be 0
	inline dMatrix2 mm(const dMatrix2 &a, const dMatrix2 &b, const bool ta = false, const bool tb = false)
	{
		const int m = ta ? ncols(a) : nrows(a), k = ta ? nrows(a) : ncols(a);
		const int n = tb ? nrows(b) : ncols(b);
		err_checkf(k == (tb ? ncols(b) : nrows(b)), "nbo_la::mm: inner dimensions differ", std::cout);
		dMatrix2 c(m, n);
		if (m == 0 || n == 0 || k == 0) return c;
		cblas_dgemm(CblasRowMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans, m, n, k, 1.0,
			a.data(), ncols(a), b.data(), ncols(b), 0.0, c.data(), n);
		return c;
	}

	//a^T s a, the overlap or density of the columns of a
	inline dMatrix2 congruence(const dMatrix2 &a, const dMatrix2 &s) { return mm(a, mm(s, a), true); }

	//op(a) x
	inline vec mv(const dMatrix2 &a, const vec &x, const bool ta = false)
	{
		const int m = nrows(a), n = ncols(a);
		vec y(ta ? n : m, 0.0);
		err_checkf(static_cast<int>(x.size()) == (ta ? m : n), "nbo_la::mv: dimensions differ", std::cout);
		if (m == 0 || n == 0) return y;
		cblas_dgemv(CblasRowMajor, ta ? CblasTrans : CblasNoTrans, m, n, 1.0, a.data(), n, x.data(), 1, 0.0, y.data(), 1);
		return y;
	}

	inline dMatrix2 identity(const int n)
	{
		dMatrix2 r(n, n);
		for (int i = 0; i < n; i++) r(i, i) = 1.0;
		return r;
	}

	inline dMatrix2 transposed(const dMatrix2 &a)
	{
		dMatrix2 r(a.extent(1), a.extent(0));
		for (size_t i = 0; i < a.extent(0); i++)
			for (size_t j = 0; j < a.extent(1); j++) r(j, i) = a(i, j);
		return r;
	}

	inline dMatrix2 block(const dMatrix2 &a, const int r0, const int c0, const int nr, const int nc)
	{
		dMatrix2 r(nr, nc);
		for (int i = 0; i < nr; i++)
			for (int j = 0; j < nc; j++) r(i, j) = a(r0 + i, c0 + j);
		return r;
	}

	inline vec col(const dMatrix2 &a, const int j)
	{
		vec v(a.extent(0));
		for (size_t i = 0; i < v.size(); i++) v[i] = a(i, j);
		return v;
	}

	inline void set_col(dMatrix2 &a, const int j, const vec &v)
	{
		for (size_t i = 0; i < v.size(); i++) a(i, j) = v[i];
	}

	inline vec diagonal(const dMatrix2 &a)
	{
		vec d(std::min(a.extent(0), a.extent(1)));
		for (size_t i = 0; i < d.size(); i++) d[i] = a(i, i);
		return d;
	}

	//a + f b, elementwise
	inline dMatrix2 add(dMatrix2 a, const dMatrix2 &b, const double f = 1.0)
	{
		for (size_t i = 0; i < a.size(); i++) a.data()[i] += f * b.data()[i];
		return a;
	}

	inline double max_abs(const dMatrix2 &a)
	{
		double m = 0.0;
		for (size_t i = 0; i < a.size(); i++) m = std::max(m, std::abs(a.data()[i]));
		return m;
	}

	//diag(d) a and a diag(d)
	inline dMatrix2 scale_rows(dMatrix2 a, const vec &d)
	{
		for (size_t i = 0; i < a.extent(0); i++)
			for (size_t j = 0; j < a.extent(1); j++) a(i, j) *= d[i];
		return a;
	}
	inline dMatrix2 scale_cols(dMatrix2 a, const vec &d)
	{
		for (size_t i = 0; i < a.extent(0); i++)
			for (size_t j = 0; j < a.extent(1); j++) a(i, j) *= d[j];
		return a;
	}

	inline double dotv(const vec &a, const vec &b)
	{
		double s = 0.0;
		for (size_t i = 0; i < a.size(); i++) s += a[i] * b[i];
		return s;
	}
	inline double norm2(const vec &a) { return dotv(a, a); }
	inline double norm(const vec &a) { return std::sqrt(dotv(a, a)); }

	//Symmetric eigendecomposition (dsyev): w ascending, eigenvector k in column k of v. a is read, not changed.
	//Returns false if dsyev did not converge.
	inline bool sym_eig(const dMatrix2 &a, vec &w, dMatrix2 &v)
	{
		const int n = nrows(a);
		w.assign(n, 0.0);
		v = dMatrix2(n, n);
		if (n == 0) return true;
		vec A(a.data(), a.data() + static_cast<size_t>(n) * n);
		if (!try_make_Eigenvalues(A, w)) return false;
		std::copy(A.begin(), A.end(), v.data());
		return true;
	}

	//Eigenvalues only, ascending
	inline vec sym_eigvals(const dMatrix2 &a)
	{
		const int n = nrows(a);
		vec w(n, 0.0);
		if (n == 0) return w;
		vec A(a.data(), a.data() + static_cast<size_t>(n) * n);
		make_Eigenvalues(A, w);
		return w;
	}

	//v diag(f(w)) v^T
	template <typename F>
	inline dMatrix2 sym_function(const vec &w, const dMatrix2 &v, F f)
	{
		vec fw(w.size());
		for (size_t i = 0; i < w.size(); i++) fw[i] = f(w[i]);
		return mm(scale_cols(v, fw), v, false, true);
	}

	//Cholesky factor of a symmetric a, for spd_solve; false if a is not positive definite
	inline bool cholesky(const dMatrix2 &a, vec &L)
	{
		const size_t n = a.extent(0);
		L.assign(a.data(), a.data() + n * n);
		return n == 0 || cholesky_factor(L, n) == 0;
	}

	//a^-1 b from the factor of cholesky(); b row-major n x m
	inline dMatrix2 spd_solve(const vec &L, const dMatrix2 &b)
	{
		const size_t n = b.extent(0), m = b.extent(1);
		dMatrix2 x(n, m);
		if (n == 0 || m == 0) return x;
		vec bc(n * m);  //column-major for dpotrs
		for (size_t i = 0; i < n; i++)
			for (size_t j = 0; j < m; j++) bc[j * n + i] = b(i, j);
		cholesky_solve(L, n, bc, m);
		for (size_t i = 0; i < n; i++)
			for (size_t j = 0; j < m; j++) x(i, j) = bc[j * n + i];
		return x;
	}
}
