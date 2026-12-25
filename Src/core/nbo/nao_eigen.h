#pragma once
#include "convenience.h"

#include <Eigen/Dense>

//dMatrix2 <-> Eigen copies shared by nao.cpp, nbo.cpp and nrt.cpp
inline Eigen::MatrixXd to_eigen(const dMatrix2& m)
{
	const int r = static_cast<int>(m.extent(0)), c = static_cast<int>(m.extent(1));
	Eigen::MatrixXd out(r, c);
	for (int i = 0; i < r; i++)
		for (int j = 0; j < c; j++)
			out(i, j) = m(i, j);
	return out;
}

//op(A) op(B) through the threaded BLAS; Eigen's own products run on one core (EIGEN_DONT_PARALLELIZE)
inline Eigen::MatrixXd blas_product(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, const bool ta = false, const bool tb = false)
{
	const int m = static_cast<int>(ta ? A.cols() : A.rows()), n = static_cast<int>(tb ? B.rows() : B.cols());
	const int k = static_cast<int>(ta ? A.rows() : A.cols());
	Eigen::MatrixXd C = Eigen::MatrixXd::Zero(m, n);
	if (m == 0 || n == 0 || k == 0) return C;
	cblas_dgemm(CblasColMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans, m, n, k, 1.0, A.data(),
		static_cast<int>(A.rows()), B.data(), static_cast<int>(B.rows()), 0.0, C.data(), m);
	return C;
}

inline dMatrix2 to_dmatrix(const Eigen::MatrixXd& m)
{
	dMatrix2 out(m.rows(), m.cols());
	for (int i = 0; i < m.rows(); i++)
		for (int j = 0; j < m.cols(); j++)
			out(i, j) = m(i, j);
	return out;
}
