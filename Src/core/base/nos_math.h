#pragma once
#include "convenience.h"

struct Shape2D
{
	unsigned long long rows;
	unsigned long long cols;
	Shape2D() : rows(0), cols(0) {}
	Shape2D(unsigned long long rows, unsigned long long cols) : rows(rows), cols(cols) {
		err_checkf(rows >= 0, "cannot have negative size!", std::cout);
		err_checkf(cols >= 0, "cannot have negative cols!", std::cout);
	}
};

struct Shape3D
{
	unsigned long long depth;
	unsigned long long rows;
	unsigned long long cols;
	Shape3D() : depth(0), rows(0), cols(0) {}
	Shape3D(unsigned long long depth, unsigned long long rows, unsigned long long cols) : depth(depth), rows(rows), cols(cols) {
		err_checkf(depth >= 0, "cannot have negative size!", std::cout);
		err_checkf(rows >= 0, "cannot have negative size!", std::cout);
		err_checkf(cols >= 0, "cannot have negative size!", std::cout);
	}
};

struct Shape4D
{
	unsigned long long depth;
	unsigned long long rows;
	unsigned long long cols;
	unsigned long long time;
	Shape4D() : depth(0), rows(0), cols(0), time(0) {}
	Shape4D(unsigned long long depth, unsigned long long rows, unsigned long long cols, unsigned long long time) : depth(depth), rows(rows), cols(cols), time(time) {
		err_checkf(depth >= 0, "cannot have negative size!", std::cout);
		err_checkf(rows >= 0, "cannot have negative size!", std::cout);
		err_checkf(cols >= 0, "cannot have negative size!", std::cout);
		err_checkf(time >= 0, "cannot have negative size!", std::cout);
	}
};

template <typename mat_t, typename vec_t, typename Shape_t>
mat_t reshape(const vec_t& flatVec, const Shape_t size);

// TRANSPOSES
// 3D MATRIX
template <typename T>
std::vector<std::vector<std::vector<T>>> transpose(const std::vector<std::vector<std::vector<T>>>& originalVec);

// 2D MATRIX
template <class T>
std::vector<std::vector<T>> transpose(const std::vector<std::vector<T>>& mat);
template <typename T>
Kokkos::Experimental::mdarray<T, Kokkos::extents<unsigned long long, std::dynamic_extent, std::dynamic_extent>> transpose(const Kokkos::Experimental::mdarray<T, Kokkos::extents<unsigned long long, std::dynamic_extent, std::dynamic_extent>>& mat);
// Flat 2D MATRIX
template <class T>
std::vector<T> transpose(const std::vector<T>& mat, const int rows, const int cols);

// vec -> 2D MATRIX
template <typename T>
std::vector<std::vector<T>> transpose(const std::vector<T>& vector);


// Reorder 3D std::vectors following a given order
template <typename T>
std::vector<std::vector<std::vector<T>>> reorder3D(const std::vector<std::vector<std::vector<T>>>& original);

// FLATTEN Operation
//  Flatten vector 2D
template <typename T>
std::vector<T> flatten(const std::vector<std::vector<T>>& vec2D);
// Flatten vector 3D
template <typename T>
std::vector<T> flatten(const std::vector<std::vector<std::vector<T>>>& vec3D);

template <typename T1, typename T2>
T1 flatten(const T2& vecND);


// Matrix multiplication

// 2D x 2D MATRIX MULTIPLICATION
//BLAS implementation of matrix multiplication
template <typename T>
T dot(const T& mat1, const T& mat2, bool transp1 = false, bool transp2 = false);

//BLAS implementation of matrix multiplication 2D x 2D
template <typename T>
Kokkos::Experimental::mdarray<T, Kokkos::extents<unsigned long long, std::dynamic_extent, std::dynamic_extent>> dot_BLAS(const std::vector<T>& flatMat1, const std::vector<T>& flatMat2, const int& m, const int& k1, const int& k2, const int& n, bool transp1 = false, bool transp2 = false);
template <typename T>
T dot_BLAS(const T& Mat1, const T& Mat2, const int& m, const int& k1, const int& k2, const int& n, bool transp1, bool transp2);

//Own implementation of matrix multiplication
template <typename T>
T self_dot(const T& mat1, const T& mat2, bool transp1 = false, bool transp2 = false);


// 2D x 1D MATRIX MULTIPLICATION
// Wrapper for BLAS dot product
template <typename T>
std::vector<T> dot(const std::vector<std::vector<T>>& mat,
	const std::vector<T>& vec,
	bool transp = false);

template <typename T, typename T2>
T dot(const T2& mat,
	const T& vec,
	bool transp = false);

//BLAS implementation of matrix multiplication 2D x 1D
template <typename T>
std::vector<T> dot_BLAS(const std::vector<T>& flatMat, const std::vector<T>& vec, const int& m, const int& n, bool transp = false);
template <typename T, typename T2>
T dot_BLAS(const T2& Mat, const T& vec, bool transp = false);

template <typename T>
std::vector<T> self_dot(const std::vector<std::vector<T>>& mat, const std::vector<T>& vec, bool transp1 = false);


// 1D x 1D MATRIX MULTIPLICATION
// Wrapper for BLAS dot product
template <typename T>
T dot(const std::vector<T>& vec1, const std::vector<T>& vec2, bool conjugate = false);
// Plain loop version of the same, conj(vec1)·vec2 when conjugate (scalar T only, vec2 x vec2 keeps the matrix overload)
template <typename T>
	requires (!std::is_class_v<T> || std::is_same_v<T, cdouble>)
T self_dot(const std::vector<T>& vec1, const std::vector<T>& vec2, bool conjugate = false);

//BLAS implementation of matrix multiplication 1D x 1D
template <typename T>
T dot_BLAS(const std::vector<T>& vec1, const std::vector<T>& vec2, bool conjugate = false);

//Trace product used for Roby analysis
template <typename T, typename T2>
T trace_product(const T2& a, const T2& b, const bool transp = false);

template <typename T>
T get_rectangle(const T& a, const ivec& rows);

template<typename T>
bool isSymmetricViaEigenvalues(const T& A, int n, double tol = 1E-15);

template <typename T, typename T2>
void get_submatrix(const T2& full, T& sub, const ivec& indices);

template <typename T, typename T2>
void get_submatrix(const T2& full, T& sub, const ivec& val_indices, const ivec& vec_indices);

template <typename T, typename T2>
void get_submatrices(const T2& D_full, const T2& S_full, T& D_sub, T& S_sub, const ivec& indices);

//How the pseudo-inverse decided the rank. The cutoff is a hard threshold, so a singular value near it decides the rank
//alone and two matrices differing by a rotation can fall on opposite sides, splitting symmetry-equivalent groups. A caller
//preserving a symmetry needs this report; filling it does not change the inverse.
struct PinvRank {
	int n = 0;                     //min(rows, cols), i.e. how many singular values there were
	int kept = 0;                  //how many were above the cutoff and inverted
	double largest = 0.0;          //the largest singular value, for a relative view of the cutoff
	double smallest_kept = 0.0;    //the smallest one that was inverted (0.0 if none was)
	double largest_dropped = 0.0;  //the largest one that was zeroed (0.0 if none was)
	//True when a value within a decade of the cutoff on either side, not a gap in the spectrum, fixed the rank
	bool marginal(const double cutoff) const {
		return (kept > 0 && smallest_kept < 10.0 * cutoff) || largest_dropped > 0.1 * cutoff;
	}
};

//calculates the Moore-Penrose pseudo-inverse of a matrix A using SVD
dMatrix2 LAPACKE_invert(const dMatrix2& A, const double cutoff = 1E-5, PinvRank* rank_out = nullptr);

// Symmetric eigendecomposition of A (n x n, row-major). On return, W holds the
// ascending eigenvalues and A holds the eigenvectors as columns, row-major
// (eigenvector j is {A[0*n+j], A[1*n+j], ..., A[(n-1)*n+j]}) on both MKL/LAPACKE
// and Accelerate backends. Returns false (leaving A/W unspecified) if the
// underlying dsyev call fails to converge, instead of aborting.
bool try_make_Eigenvalues(vec& A, vec& W);
// Same as try_make_Eigenvalues but aborts via err_checkf on failure.
void make_Eigenvalues(vec& A, vec& W);
//Zeroing eigenvalues below the cutoff is a rank decision like the pseudo-inverse's (RGBI's pair overlap spectra reach
//1e-8), so it is reported the same way.
vec mat_sqrt(vec& A, vec& W, const double cutoff = 1E-5, PinvRank* rank_out = nullptr);
// Generalized symmetric-definite eigenproblem A x = lambda B x (dsygvd), A symmetric and B symmetric positive definite,
// both n x n with n = W.size(), either storage order. As for try_make_Eigenvalues, W holds the ascending eigenvalues and
// A the eigenvectors as columns, row-major; they are B-orthonormal (X^T B X = 1). B is overwritten by its Cholesky
// factor. Returns false (A/W unspecified) if B is not positive definite or the iteration does not converge.
bool try_make_generalized_Eigenvalues(vec& A, vec& B, vec& W);

template <typename T>
void swap_rows_cols_symm(T& mat, const int i, const int j);


template <typename T>
Kokkos::Experimental::mdarray<T, Kokkos::extents<unsigned long long, std::dynamic_extent, std::dynamic_extent>> diag_dot(const Kokkos::Experimental::mdarray<T, Kokkos::extents<unsigned long long, std::dynamic_extent, std::dynamic_extent>>& mat, const std::vector<T>& _vec, bool transp1 = false);

// Element-wise exponentiation of a matrix
vec2 elementWiseExponentiation(const vec2& matrix, double exponent);
dMatrix2 elementWiseExponentiation(dMatrix2& matrix, double exponent);

void _test_lahva();

// all three overwrite b with the solution and return the LAPACK info (0 = success)
int solve_linear_system(const vec2& A, vec& b);
int solve_linear_system(vec& A, const size_t& size_A, vec& b);
int solve_linear_system(vec& A, const unsigned long long& rows_A, const unsigned long long& cols_A, vec& b);
//Symmetric n x n A, either storage order. cholesky_factor writes L over one triangle and keeps the other (returns LAPACK
//info; on > 0, not positive definite, A is unchanged); cholesky_solve overwrites the nrhs systems stored one after another
//in b; cholesky_unfactor rebuilds A from the kept triangle and the saved diagonal.
int cholesky_factor(vec& A, const size_t& n);
void cholesky_solve(const vec& L, const size_t& n, vec& b, const size_t& nrhs = 1);
void cholesky_unfactor(vec& A, const size_t& n, const vec& diag);
//Half the flops of LU for a positive definite A, which then holds L; otherwise A is restored and LU solves it.
int solve_spd_system(vec& A, const size_t& n, vec& b);
//n x n A (row-major) solved by LU (dgesv) for nrhs right-hand sides at once: B is n x nrhs, row-major, and is
//overwritten with the solution, A with its factors. Returns the LAPACK info (0 = success, > 0 singular).
int solve_linear_systems(vec& A, const size_t& n, vec& B, const size_t& nrhs);
//Minimum-norm least squares min ||A x - b||_2 for an m x n A (row-major) of any shape and rank, by SVD (dgelsd), i.e.
//x = pinv(A) b: the solver for rank-deficient or ill-conditioned systems. b is m x nrhs, row-major; the returned x is
//n x nrhs, row-major. Singular values <= rcond times the largest count as zero (rcond < 0: machine precision);
//rank_out gets the effective rank. Aborts if the SVD does not converge.
vec solve_least_squares_min_norm(const vec& A, const size_t& m, const size_t& n, const vec& b, const size_t& nrhs = 1,
	const double rcond = -1.0, int* rank_out = nullptr);
//The order of n points along a Morton curve over their bounding box (21 bits per axis): consecutive points are neighbours
//in space, so a block of them touches few basis functions
ivec morton_order(const int n, const double* x, const double* y, const double* z);

//Small implementation of the non-negative least squares problem
// A small struct to hold results
struct NNLSResult {
	vec x;   // solution
	double rnorm;            // residual norm
	int status;              // 0 if success, 1 if the iteration limit was hit
};

/*
 * Solves the non-negative least squares problem:
 *
 * min ||Ax - B||_2 subject to x >= 0
 *
 * Parameters:
 * - A: Matrix A in ROW-major order (vector of doubles)
 * - m: Number of rows in matrix A
 * - n: Number of columns in matrix A
 * - B: Vector B (vector of doubles)
 * - maxiter: Maximum number of iterations (default is 3 * n)
 *
 * Returns:
 * - NNLSResult: Struct containing the solution vector x, residual norm, and status code
 *
 * Note:
 * - Requires LAPACKE and CBLAS libraries for matrix operations
 * - If LAPACKE or CBLAS is not available, the function will terminate with an error message
 * - Bro, Rasmus and de Jong, Sijmen, "A Fast Non-Negativity-
	   Constrained Least Squares Algorithm", Journal Of Chemometrics, 1997,
	   :doi:`10.1002/(SICI)1099-128X(199709/10)11:5<393::AID-CEM483>3.0.CO;2-L`
 */
NNLSResult nnls(
	dMatrix2& A, dMatrix1& B,
	int maxiter = -1);
