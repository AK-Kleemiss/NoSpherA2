#pragma once
#include "convenience.h"
#include "nos_math.h"

#include <algorithm>
#include <cmath>

//Dense helpers on the row-major dMatrix2 for the NBO and XCW code, on top of the BLAS/LAPACK wrappers in nos_math.
//Matrices are small (basis size), so the helpers return by value; hot loops call cblas directly.
namespace la
{
	inline int nrows(const dMatrix2 &a) { return static_cast<int>(a.extent(0)); }
	inline int ncols(const dMatrix2 &a) { return static_cast<int>(a.extent(1)); }

	//op(a) op(b) by dgemm, op = transpose where the flag is set; any extent may be 0
	inline dMatrix2 mm(const dMatrix2 &a, const dMatrix2 &b, const bool ta = false, const bool tb = false)
	{
		const int m = ta ? ncols(a) : nrows(a), k = ta ? nrows(a) : ncols(a);
		const int n = tb ? nrows(b) : ncols(b);
		err_checkf(k == (tb ? ncols(b) : nrows(b)), "la::mm: inner dimensions differ", std::cout);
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
		err_checkf(static_cast<int>(x.size()) == (ta ? m : n), "la::mv: dimensions differ", std::cout);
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

	//a += f b, elementwise, in place
	inline void add_to(dMatrix2 &a, const dMatrix2 &b, const double f = 1.0)
	{
		for (size_t i = 0; i < a.size(); i++) a.data()[i] += f * b.data()[i];
	}

	//a as an r x c zero matrix, reusing its storage when the shape matches
	inline void set_zero(dMatrix2 &a, const int r, const int c)
	{
		if (nrows(a) == r && ncols(a) == c) std::fill(a.data(), a.data() + a.size(), 0.0);
		else a = dMatrix2(r, c);
	}

	inline void scale(dMatrix2 &a, const double f)
	{
		for (size_t i = 0; i < a.size(); i++) a.data()[i] *= f;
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

	inline double trace(const dMatrix2 &a)
	{
		double t = 0.0;
		for (size_t i = 0; i < std::min(a.extent(0), a.extent(1)); i++) t += a(i, i);
		return t;
	}

	//squared Frobenius norm
	inline double frob2(const dMatrix2 &a)
	{
		double s = 0.0;
		for (size_t i = 0; i < a.size(); i++) s += a.data()[i] * a.data()[i];
		return s;
	}

	//Tr(v^T m v)
	inline double trace_congruence(const dMatrix2 &v, const dMatrix2 &m)
	{
		const dMatrix2 mv_ = mm(m, v);
		double t = 0.0;
		for (size_t i = 0; i < v.size(); i++) t += v.data()[i] * mv_.data()[i];
		return t;
	}

	//a x + b y
	inline vec axpby(const double a, const vec &x, const double b, const vec &y)
	{
		vec r(x.size());
		for (size_t i = 0; i < x.size(); i++) r[i] = a * x[i] + b * y[i];
		return r;
	}

	inline long count_above(const vec &x, const double cut)
	{
		return static_cast<long>(std::count_if(x.begin(), x.end(), [&](const double e) { return e > cut; }));
	}

	inline double dotv(const vec &a, const vec &b)
	{
		double s = 0.0;
		for (size_t i = 0; i < a.size(); i++) s += a[i] * b[i];
		return s;
	}
	inline double norm2(const vec &a) { return dotv(a, a); }
	inline double norm(const vec &a) { return std::sqrt(dotv(a, a)); }

	//dsyev on the n x n symmetric a, row-major, upper triangle: w ascending; with vectors, eigenvector k in column k of a
	inline int dsyev_row_major(const bool vectors, int n, double *a, double *w)
	{
		int info = 0;
#if defined(__APPLE__)
		//column-major: the symmetric input reads the same, the eigenvectors come back transposed
		char jobz = vectors ? 'V' : 'N', uplo = 'L';
		int lwork = -1;
		double work_query = 0.0;
		dsyev_(&jobz, &uplo, &n, a, &n, w, &work_query, &lwork, &info);
		lwork = static_cast<int>(work_query);
		vec work(std::max(1, lwork));
		if (info == 0) dsyev_(&jobz, &uplo, &n, a, &n, w, work.data(), &lwork, &info);
		if (info == 0 && vectors)
			for (int i = 0; i < n; i++)
				for (int j = i + 1; j < n; j++) std::swap(a[i * n + j], a[j * n + i]);
#else
		info = static_cast<int>(LAPACKE_dsyev(LAPACK_ROW_MAJOR, vectors ? 'V' : 'N', 'U', n, a, n, w));
#endif
		return info;
	}

	//Sign convention for eigenvectors and orbital coefficient sets, so phases do not depend on the LAPACK build:
	//the component of largest |c| is made positive; components equal to it in |c| within 1e-12 relative are a
	//tie, which the lowest index wins. Column vector c[0], c[stride], ..., c[(n-1)*stride].
	inline void fix_sign(double *c, const size_t n, const size_t stride = 1)
	{
		double big = 0.0;
		for (size_t i = 0; i < n; i++) big = std::max(big, std::abs(c[i * stride]));
		if (big == 0.0) return;
		const double cut = big * (1.0 - 1e-12);
		for (size_t i = 0; i < n; i++)
			if (std::abs(c[i * stride]) >= cut) {
				if (c[i * stride] < 0.0)
					for (size_t j = 0; j < n; j++) c[j * stride] = -c[j * stride];
				return;
			}
	}

	inline void fix_sign(vec &v) { fix_sign(v.data(), v.size()); }

	//fix_sign on every column of v
	inline void fix_column_signs(dMatrix2 &v)
	{
		const size_t r = v.extent(0), c = v.extent(1);
		for (size_t j = 0; j < c; j++) fix_sign(v.data() + j, r, c);
	}

	//Symmetric eigendecomposition (dsyev): w ascending, eigenvector k in column k of v, signed by fix_column_signs.
	//a is read, not changed. Returns false if dsyev did not converge.
	inline bool sym_eig(const dMatrix2 &a, vec &w, dMatrix2 &v)
	{
		const int n = nrows(a);
		w.assign(n, 0.0);
		v = a;
		if (n == 0) return true;
		if (dsyev_row_major(true, n, v.data(), w.data()) != 0) return false;
		fix_column_signs(v);
		return true;
	}

	//The spectrum alone, ascending
	inline vec sym_eigvals(const dMatrix2 &a)
	{
		const int n = nrows(a);
		vec w(n, 0.0);
		if (n == 0) return w;
		dMatrix2 A = a;
		const int info = dsyev_row_major(false, n, A.data(), w.data());
		err_checkf(info == 0, "la::sym_eigvals: dsyev returned " + std::to_string(info), std::cout);
		return w;
	}

	//min ||a x - b||_2 by SVD (dgelsd), the minimum-norm solution for a rank-deficient a; b is rows(a) x m
	inline dMatrix2 lstsq(const dMatrix2 &a, const dMatrix2 &b, const double rcond = -1.0)
	{
		const size_t m = a.extent(0), n = a.extent(1), r = b.extent(1);
		dMatrix2 x(n, r);
		if (m == 0 || n == 0 || r == 0) return x;
		const vec A(a.data(), a.data() + m * n), Bv(b.data(), b.data() + m * r);
		const vec xs = solve_least_squares_min_norm(A, m, n, Bv, r, rcond);
		std::copy(xs.begin(), xs.end(), x.data());
		return x;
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
