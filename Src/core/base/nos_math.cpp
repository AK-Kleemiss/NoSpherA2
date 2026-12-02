#include "pch.h"
#include "nos_math.h"

#if defined(__APPLE__)
// On macOS we are using Accelerate for BLAS/LAPACK
#define __ASSERT_MACROS_DEFINE_VERSIONS_WITHOUT_UNDERSCORES 0
#include <Accelerate/Accelerate.h>
#elif !defined(NSA2_OPENBLAS)
// Linux/Windows with oneMKL
#include <mkl.h>
#endif
#include "omp.h"


template <typename T>
T conj(const T& val)
{
	if constexpr (std::is_same_v<T, cdouble> || std::is_same_v<T, std::complex<int>>)
	{
		return std::conj(val);
	}
	else
	{
		return val;
	}
}

// Reorder 3D Vectors following a given order
template <typename T>
std::vector<std::vector<std::vector<T>>> reorder3D(const std::vector<std::vector<std::vector<T>>>& original)
{
	if (original.empty() || original[0].empty() || original[0][0].empty())
	{
		return {}; // Return an empty vector if the original vector is empty or not properly sized
	}

	size_t size1 = original.size();       // Original first dimension size
	size_t size2 = original[0].size();    // Original second dimension size
	size_t size3 = original[0][0].size(); // Original third dimension size

	// New vector with dimensions rearranged according to (2, 0, 1)
	std::vector<std::vector<std::vector<T>>> transposed(size3, std::vector<std::vector<T>>(size1, std::vector<T>(size2)));

	for (size_t i = 0; i < size1; ++i)
	{
		for (size_t j = 0; j < size2; ++j)
		{
			for (size_t k = 0; k < size3; ++k)
			{
				transposed[k][i][j] = original[i][j][k];
			}
		}
	}

	return transposed;
}
template vec3 reorder3D(const vec3& original);

// Element-wise exponentiation of a matrix
vec2 elementWiseExponentiation(const vec2& matrix, double exponent)
{
	vec2 result = matrix; // Copy the original matrix to preserve its dimensions

	for (size_t i = 0; i < matrix.size(); ++i)
	{ // Iterate over rows
		for (size_t j = 0; j < matrix[i].size(); ++j)
		{                                                    // Iterate over columns
			result[i][j] = std::pow(matrix[i][j], exponent); // Apply exponentiation
		}
	}

	return result;
}
dMatrix2 elementWiseExponentiation(dMatrix2& matrix, double exponent)
{
	vec result(matrix.size(), 0.0);
	dMatrix2 result_m = reshape<dMatrix2>(result, Shape2D({ matrix.extent(0), matrix.extent(1) }));

	// OpenMP, not std::execution::par: with libstdc++ that policy runs on the TBB backend as soon as
	// <tbb/tbb.h> is on the include path (the micromamba env's include directory, MKL's), which left
	// undefined tbb:: symbols in NoSpherA2Core and a second thread pool next to libiomp5. Inside the
	// callers' parallel regions (SALTED kernels) the nested region runs serially.
	const double* in = matrix.container().data();
	double* out = result_m.data();
	const long long n = static_cast<long long>(matrix.container().size());
#pragma omp parallel for if (n > 4096)
	for (long long i = 0; i < n; ++i)
		out[i] = std::pow(in[i], exponent);

	return result_m;
}

int solve_linear_system(const vec2& A, vec& b)
{
	err_checkf(A.size() == b.size(), "Inconsitent size of arrays in linear_solve", std::cout);
	vec temp = flatten<double>(A);
	return solve_linear_system(temp, A.size(), b);
}

int solve_linear_system(vec& A, const size_t& size_A, vec& b)
{

	err_checkf(size_A == b.size(), "Inconsitent size of arrays in linear_solve", std::cout);
	// LAPACK variables
	const lapack_int n = (int)size_A; // The order of the matrix eri2c
	const lapack_int nrhs = 1;   // Number of right-hand sides (columns of rho and )
	const lapack_int lda = n;    // Leading dimension of eri2c
	const lapack_int ldb = 1;    // Leading dimension of rho
	ivec ipiv(n, 0);              // Pivot indices
	lapack_int info = 0;

#if defined(__APPLE__)
	// Convert row-major to column-major for Accelerate
	vec A_col_major(A.size());
	for (int i = 0; i < n; ++i) {
		for (int j = 0; j < n; ++j) {
			A_col_major[j * n + i] = A[i * n + j]; // Transpose
		}
	}
	int n_copy = n;
	int nrhs_copy = nrhs;
	int lda_copy = n;
	int ldb_copy = n;
	dgesv_(&n_copy, &nrhs_copy, A_col_major.data(), &lda_copy, ipiv.data(), b.data(), &ldb_copy, &info);
#else
	// MKL/LAPACKE: C interface, row-major
	info = LAPACKE_dgesv(LAPACK_ROW_MAJOR, n, nrhs, A.data(), lda, (lapack_int*)ipiv.data(), b.data(), ldb);
#endif
	if (info != 0)
	{
		std::cout << "Error: LAPACKE_dgesv returned " << info << std::endl;
	}
	return info;
}

//Column-major lower: for a symmetric A that is the row-major upper triangle, so neither call copies or transposes.
int cholesky_factor(vec& A, const size_t& n)
{
	vec diag(n);
	for (size_t i = 0; i < n; i++) diag[i] = A[i * (n + 1)];
	lapack_int info = 0;
#if defined(__APPLE__)
	int n_ = (int)n;
	dpotrf_((char*)"L", &n_, A.data(), &n_, &info);
#else
	info = LAPACKE_dpotrf(LAPACK_COL_MAJOR, 'L', (lapack_int)n, A.data(), (lapack_int)n);
#endif
	if (info != 0) cholesky_unfactor(A, n, diag);
	return info;
}

void cholesky_unfactor(vec& A, const size_t& n, const vec& diag)
{
	for (size_t j = 0; j < n; j++) {
		A[j * (n + 1)] = diag[j];
		for (size_t i = j + 1; i < n; i++) A[i + j * n] = A[j + i * n];
	}
}

void cholesky_solve(const vec& L, const size_t& n, vec& b, const size_t& nrhs)
{
	err_checkf(b.size() == n * nrhs && L.size() == n * n, "Inconsistent size of arrays in cholesky_solve", std::cout);
	lapack_int info = 0;
#if defined(__APPLE__)
	int n_ = (int)n, nrhs_ = (int)nrhs;
	dpotrs_((char*)"L", &n_, &nrhs_, (double*)L.data(), &n_, b.data(), &n_, &info);
#else
	info = LAPACKE_dpotrs(LAPACK_COL_MAJOR, 'L', (lapack_int)n, (lapack_int)nrhs, L.data(), (lapack_int)n, b.data(), (lapack_int)n);
#endif
	err_checkf(info == 0, "cholesky_solve: dpotrs returned " + std::to_string(info), std::cout);
}

int solve_spd_system(vec& A, const size_t& n, vec& b)
{
	const int info = cholesky_factor(A, n);
	if (info == 0) {
		cholesky_solve(A, n, b);
		return 0;
	}
	std::cout << "Matrix not positive definite (dpotrf " << info << "), solving with LU instead" << std::endl;
	return solve_linear_system(A, n, b);
}

int solve_linear_system(vec& A, const unsigned long long& rows_A, const unsigned long long& cols_A, vec& b)
{
	err_checkf(rows_A == b.size(), "Inconsitent size of arrays in linear_solve", std::cout);
	// LAPACK variables
	const int m = (int)rows_A;
	const int n = (int)cols_A; // colums of matrix A
	const int nrhs = 1;   // Number of right-hand sides (columns of rho and X)
	const int lda = n;    // Leading dimension of eri2c
	const int ldb = m;    // Leading dimension of rho
	int info = 0;

	// Call LAPACK function to solve the system
#if defined(__APPLE__)
	// Convert row-major to column-major for Accelerate
	vec A_col_major(A.size());
	for (int i = 0; i < m; ++i) {
		for (int j = 0; j < n; ++j) {
			A_col_major[j * m + i] = A[i * n + j]; // Transpose
		}
	}
	char trans = 'N'; // Column-major layout already stored in A_col_major
	int m_work = m;
	int n_work = n;
	int nrhs_work = nrhs;
	int lda_cm = m;
	int ldb_cm = m;
	int lwork = -1;
	double work_query = 0.0;
	dgels_(&trans, &m_work, &n_work, &nrhs_work, A_col_major.data(), &lda_cm, b.data(), &ldb_cm, &work_query, &lwork, &info);
	lwork = static_cast<int>(work_query);
	vec work(lwork);
	dgels_(&trans, &m_work, &n_work, &nrhs_work, A_col_major.data(), &lda_cm, b.data(), &ldb_cm, work.data(), &lwork, &info);
#else
	info = LAPACKE_dgels(LAPACK_COL_MAJOR, 'T', n, m, nrhs, A.data(), lda, b.data(), ldb);
#endif

	double error = 0.0;
	std::cout << "Error: ";
	for (int i = n; i < m; i++)
	{
		error += b[i] * b[i];
	}
	// std::fixed/precision are sticky on std::cout; restore them so later prints keep their format
	const std::ios_base::fmtflags flags = std::cout.flags();
	const std::streamsize prec = std::cout.precision();
	std::cout << std::fixed << std::showpoint << std::setprecision(12) << std::sqrt(error) << std::endl;
	std::cout.flags(flags);
	std::cout.precision(prec);

	if (info != 0)
	{
		std::cout << "Error: LAPACKE_dgels returned " << info << std::endl;
	}
	return info;
}

int solve_linear_systems(vec& A, const size_t& n, vec& B, const size_t& nrhs)
{
	err_checkf(A.size() == n * n && B.size() == n * nrhs, "Inconsistent size of arrays in solve_linear_systems", std::cout);
	if (n == 0 || nrhs == 0)
		return 0;
	std::vector<lapack_int> ipiv(n, 0);
	lapack_int info = 0;
#if defined(__APPLE__)
	// Accelerate takes column-major: A^T X^T = B^T would need no copy, but then ipiv is of A^T, so transpose both
	vec A_cm(n * n), B_cm(n * nrhs);
	for (size_t i = 0; i < n; i++) {
		for (size_t j = 0; j < n; j++) A_cm[j * n + i] = A[i * n + j];
		for (size_t r = 0; r < nrhs; r++) B_cm[r * n + i] = B[i * nrhs + r];
	}
	int n_ = (int)n, nrhs_ = (int)nrhs;
	dgesv_(&n_, &nrhs_, A_cm.data(), &n_, ipiv.data(), B_cm.data(), &n_, &info);
	for (size_t i = 0; i < n; i++)
		for (size_t r = 0; r < nrhs; r++) B[i * nrhs + r] = B_cm[r * n + i];
#else
	info = LAPACKE_dgesv(LAPACK_ROW_MAJOR, (lapack_int)n, (lapack_int)nrhs, A.data(), (lapack_int)n, ipiv.data(), B.data(), (lapack_int)nrhs);
#endif
	return info;
}

vec solve_least_squares_min_norm(const vec& A, const size_t& m, const size_t& n, const vec& b, const size_t& nrhs, const double rcond, int* rank_out)
{
	err_checkf(A.size() == m * n && b.size() == m * nrhs, "Inconsistent size of arrays in solve_least_squares_min_norm", std::cout);
	const size_t ldb = std::max<size_t>({ m, n, 1 });
	//Column-major copies: dgelsd destroys A, and B must hold the n x nrhs solution as well as the m x nrhs right-hand side
	vec A_cm(m * n), B_cm(ldb * nrhs, 0.0), S(std::min(m, n));
	for (size_t i = 0; i < m; i++) {
		for (size_t j = 0; j < n; j++) A_cm[j * m + i] = A[i * n + j];
		for (size_t r = 0; r < nrhs; r++) B_cm[r * ldb + i] = b[i * nrhs + r];
	}
	lapack_int info = 0, rank = 0;
	if (m > 0 && n > 0 && nrhs > 0) {
		const lapack_int lda = (lapack_int)std::max<size_t>(m, 1);
#if defined(__APPLE__)
		int m_ = (int)m, n_ = (int)n, nrhs_ = (int)nrhs, lda_ = lda, ldb_ = (int)ldb, lwork = -1, iwork_query = 0;
		double rcond_ = rcond, work_query = 0.0;
		dgelsd_(&m_, &n_, &nrhs_, A_cm.data(), &lda_, B_cm.data(), &ldb_, S.data(), &rcond_, &rank, &work_query, &lwork, &iwork_query, &info);
		if (info == 0) {
			lwork = static_cast<int>(work_query);
			vec work(std::max(1, lwork));
			std::vector<int> iwork(std::max(1, iwork_query));
			dgelsd_(&m_, &n_, &nrhs_, A_cm.data(), &lda_, B_cm.data(), &ldb_, S.data(), &rcond_, &rank, work.data(), &lwork, iwork.data(), &info);
		}
#else
		info = LAPACKE_dgelsd(LAPACK_COL_MAJOR, (lapack_int)m, (lapack_int)n, (lapack_int)nrhs, A_cm.data(), lda,
			B_cm.data(), (lapack_int)ldb, S.data(), rcond, &rank);
#endif
	}
	err_checkf(info == 0, "solve_least_squares_min_norm: dgelsd returned " + std::to_string(info), std::cout);
	if (rank_out != nullptr)
		*rank_out = (int)rank;
	vec x(n * nrhs);
	for (size_t i = 0; i < n; i++)
		for (size_t r = 0; r < nrhs; r++) x[i * nrhs + r] = B_cm[r * ldb + i];
	return x;
}

//#include <linalg.hpp>
//void _test_lahva() {
//    lahva::cpu::Vector<double> p(5, 2.0);
//
//    using namespace lahva::cpu;
//    // construct a 5 by 5 matrix, using the Shape struct and initializing the values to 1.0
//    Matrix<float> s(lahva::Shape(5, 5), 1.0);
//
//
//    //lahva::gpu::Vector<double> p(5, 2.0);
//
//    //using namespace lahva::gpu;
//    //// similar to the CPU Matrix, we have a quadratic 5 x 5 matrix
//    //// here we explicitly give the template parameters for the Allocators instead of relying on default values.
//    //Matrix<float, CudaHostAllocator<float>, CudaDeviceAsyncAllocator<float>> s(5, 1.0);
//
//}


NNLSResult nnls(dMatrix2& A,
	dMatrix1& b,
	int maxiter) {

	int m = A.extent(0), n = A.extent(1);

	if (maxiter == -1) maxiter = 3 * n;

	ivec inds(n);
	vec w(n), x(n), work(m), zz(m);

	for (int i = 0; i < n; ++i)
		inds[i] = i;

	int iteration = 0, iz1 = 0, nrow = 0, nsetp = 0, jj = 0;
	double tau = 0.0, unorm = 0.0, alpha, beta, cc, ss, wmax, T, tmp;
	bool skip = false;

	while (iz1 < n && nsetp < m) {
		// simulating a goto from col independence check
		if (skip) {
			skip = false;
		}
		else {
			std::fill(w.begin() + iz1, w.end(), 0.0);
			for (int i = iz1; i < n; ++i) {
				for (int j = nrow; j < m; ++j) {
					w[i] += b(j) * A(j, inds[i]);
				}
			}
		}

		//Find the largest w[j] and its index.
		vec::iterator max_it = std::max_element(w.begin() + iz1, w.end());
		wmax = *max_it;
		int izmax = std::distance(w.begin(), max_it);

		int iz = izmax;
		int j = inds[iz];

		// If wmax <= 0.0, terminate since this is a KKT certificate.
		if (wmax <= 0.0) break;

		//# The sign of wmax is OK for j to be moved to set p.Begin the transformation
		for (int i = nrow; i < m; ++i) {
			work[i] = A(i, j);
		}
		int tmpint = m - nrow;

#if defined(__APPLE__)
		lapack_int incx = 1;
		dlarfg_(&tmpint, &work[nrow], &work[nrow + 1], &incx, &tau);
#else
		LAPACKE_dlarfg(tmpint, &work[nrow], &work[nrow + 1], 1, &tau);
#endif
		beta = work[nrow];
		work[nrow] = 1.0;
		unorm = 0.0;
		if (nsetp > 0) {
			for (int i = 0; i < nsetp; ++i) {
				unorm += A(i, j) * A(i, j);
			}
			unorm = std::sqrt(unorm);
		}
		// Lawson-Hanson's DIFF(unorm + |beta|*0.01, unorm) > 0 spelled out: it asks
		// whether |beta|*0.01 survives rounding against unorm. Written as the
		// rounding trick, /fp:fast folds it to |beta|*0.01 > 0 and a duplicated
		// column whose Householder residue is 1e-16 instead of 0 (MKL's kernel
		// choice differs by CPU) enters the active set and divides by that residue.
		if (std::abs(beta) * 0.01 > unorm * std::numeric_limits<double>::epsilon()) {
			// Column j is sufficiently independent.Copy b into zz and solve for
			// ztest which is the new prospective value for x[j].
			std::copy(b.data(), b.data() + m, zz.begin());

#if defined(__APPLE__)
			char side = 'L';
			lapack_int one = 1;
			vec work_temp(tmpint, 0.0);
			dlarfx_(&side, &tmpint, &one, &work[nrow], &tau, &zz[nrow], &tmpint, work_temp.data());
#else
			LAPACKE_dlarfx(LAPACK_COL_MAJOR, 'L', tmpint, 1.0, &work[nrow], tau, &zz[nrow], tmpint, &tmp);
#endif

			if (zz[nrow] / beta <= 0.0) {
				// reject column j as a candidate to be moved from set z to set p.
				// Set its w to 0.0 and move to the next greatest entry in w without
				// recomputing w (scipy's skip): recomputing gives the rejected column its
				// gradient back and a dependent column with a +eps gradient never ends.
				w[iz] = 0.0;
				skip = true;
				continue;
			}
		}
		else {
			// Column j is not numerically independent, reject column j
			w[iz] = 0.0;
			skip = true;
			continue;
		}
		// column j accepted
		A(nrow, j) = beta;
		std::copy(zz.begin(), zz.end(), b.data());
		inds[iz] = inds[iz1];
		inds[iz1] = j;
		iz1 += 1;
		nsetp += 1;

		if (iz1 < n) {
			for (int i = iz1; i < n; ++i) {
				int col = inds[i];
				for (int _j = nrow; _j < m; ++_j) {
					zz[_j] = A(_j, col);
				}
#if defined(__APPLE__)
				char side = 'L';
				lapack_int one = 1;
				vec work_temp(tmpint, 0.0);
				dlarfx_(&side, &tmpint, &one, &work[nrow], &tau, &zz[nrow], &tmpint, work_temp.data());
#else
				LAPACKE_dlarfx(LAPACK_COL_MAJOR, 'L', tmpint, 1.0, &work[nrow], tau, &zz[nrow], tmpint, &tmp);
#endif
				for (int _j = nrow; _j < m; ++_j) {
					A(_j, col) = zz[_j];
				}
			}
		}
		nrow += 1;

		if (nsetp < m - 1) {
			for (int i = nrow; i < m; ++i) {
				A(i, j) = 0.0;
			}
		}
		w[j] = 0.0;

		std::copy(b.container().begin(), b.container().end(), zz.begin());
		for (int k = 0; k < nsetp; ++k) {
			int ip = nsetp - k - 1;
			if (k != 0) {
				for (int ii = 0; ii < ip + 1; ++ii) {
					zz[ii] -= A(ii, jj) * zz[ip + 1];
				}
			}
			jj = inds[ip];
			zz[ip] /= A(ip, jj);
		}

		while (true) {
			iteration++;
			if (iteration > maxiter) {
				std::cerr << "NNLS did not converge after " << maxiter << " iterations.\n";
				return NNLSResult{ x, 0.0, 1 };
			}

			alpha = 2.0;
			for (int ip = 0; ip < nsetp; ++ip) {
				int k = inds[ip];
				if (zz[ip] <= 0.0) {
					T = -x[k] / (zz[ip] - x[k]);
					if (alpha > T) {
						alpha = T;
						jj = ip;
					}
				}
			}
			if (alpha == 2.0) break;

			for (int i = 0; i < nsetp; ++i) {
				x[inds[i]] = (1 - alpha) * x[inds[i]] + alpha * zz[i];
			}

			// Modify A, B, and the indices to move coefficient
			// i from set p to set z.While loop simulates a goto
			int i = inds[jj];
			while (true)
			{
				x[i] = 0.0;
				if (jj != nsetp) {
					jj += 1;
					for (int j = jj; j < nsetp; ++j) {
						int ii = inds[j];
						inds[j - 1] = ii;
#if defined(__APPLE__)
						dlartg_(&A(j - 1, ii), &A(j, ii), &cc, &ss, &A(j - 1, ii));
#else
						LAPACKE_dlartgp(A(j - 1, ii), A(j, ii), &cc, &ss, &A(j - 1, ii));
#endif
						A(j, ii) = 0.0;
						for (int col = 0; col < n; ++col) {
							if (col != ii) {
								tmp = A(j - 1, col);
								A(j - 1, col) = cc * tmp + ss * A(j, col);
								A(j, col) = -ss * tmp + cc * A(j, col);
							}
						}
						tmp = b(j - 1);
						b(j - 1) = cc * tmp + ss * b(j);
						b(j) = -ss * tmp + cc * b(j);
					}
				}
				nrow -= 1;
				nsetp -= 1;
				iz1 -= 1;
				inds[iz1] = i;
				bool loop_broken = false;
				for (int _jj = 0; _jj < nsetp; ++_jj) {
					i = inds[_jj];
					if (x[i] <= 0.0) {
						loop_broken = true;
						break;
					}
				}
				if (!loop_broken) break;
			}
			std::copy(b.container().begin(), b.container().end(), zz.begin());
			for (int k = 0; k < nsetp; ++k) {
				int ip = nsetp - k - 1;
				if (k != 0) {
					for (int ii = 0; ii < ip + 1; ++ii) {
						zz[ii] -= A(ii, jj) * zz[ip + 1];
					}
				}
				jj = inds[ip];
				zz[ip] /= A(ip, jj);
			}
		}
		for (int i = 0; i < nsetp; ++i) {
			x[inds[i]] = zz[i];
		}

	}
	//Calculate the residual np.linalg.norm(b[nrow:])
	double res = cblas_dnrm2(m - nrow, &b(nrow), 1);
	return NNLSResult{ x, res, 0 };
}

ivec morton_order(const int n, const double* x, const double* y, const double* z)
{
	const double* v[3] = { x, y, z };
	double lo[3] = { 1e300, 1e300, 1e300 }, hi[3] = { -1e300, -1e300, -1e300 };
	for (int p = 0; p < n; p++)
		for (int k = 0; k < 3; k++) lo[k] = std::min(lo[k], v[k][p]), hi[k] = std::max(hi[k], v[k][p]);
	auto spread = [](uint64_t a) {
		a &= 0x1fffff;
		a = (a | a << 32) & 0x1f00000000ffffull;
		a = (a | a << 16) & 0x1f0000ff0000ffull;
		a = (a | a << 8) & 0x100f00f00f00f00full;
		a = (a | a << 4) & 0x10c30c30c30c30c3ull;
		return (a | a << 2) & 0x1249249249249249ull;
	};
	std::vector<std::pair<uint64_t, int>> key(n);
	for (int p = 0; p < n; p++) {
		uint64_t k = 0;
		for (int d = 0; d < 3; d++) {
			const double s = hi[d] - lo[d] > 1e-12 ? (v[d][p] - lo[d]) / (hi[d] - lo[d]) : 0.0;
			k |= spread(static_cast<uint64_t>(std::clamp(s, 0.0, 1.0) * 2097151.0)) << d;
		}
		key[p] = { k, p };
	}
	std::sort(key.begin(), key.end());
	ivec perm(n);
	for (int p = 0; p < n; p++) perm[p] = key[p].second;
	return perm;
}


// Remaining functions which were separated for readability
#include "mat_nos_math.inl"
#include "vec_nos_math.inl"
