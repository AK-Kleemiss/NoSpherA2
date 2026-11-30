#pragma once
#include <Eigen/Dense>

//The dense column-major types the SCF and XCW code works in
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;
using IVec = Eigen::VectorXi;
using Mat3N = Eigen::Matrix<double, 3, Eigen::Dynamic>;
