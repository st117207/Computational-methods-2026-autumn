#include <gtest/gtest.h>
#include "../include/linear_solvers.h"
#include "test_eigen.hpp"

TEST(SolversTest, Cramer3x3) {
    Eigen::MatrixXd A(3, 3);
    A << 2, 1, -1,
        -3, -1, 2,
        -2, 1, 2;
    Eigen::VectorXd x_true(3);
    x_true << 8, -11, -3;
    Eigen::VectorXd b = A * x_true;

    Eigen::VectorXd x = solve_cramer(A, b);
    EXPECT_TRUE(x.isApprox(x_true, 1e-6));
}

TEST(SolversTest, LU4x4) {
    Eigen::MatrixXd A(4, 4);
    A << 4, 3, 2, 1,
         3, 4, 3, 2,
         2, 3, 4, 3,
         1, 2, 3, 4;
    Eigen::VectorXd x_true(4);
    x_true << 1, 2, 3, 4;
    Eigen::VectorXd b = A * x_true;

    Eigen::VectorXd x = solve_lu(A, b);
    EXPECT_TRUE(x.isApprox(x_true, 1e-6));
}

TEST(SolversTest, Cholesky3x3) {
    Eigen::MatrixXd A(3, 3);
    A << 4, 12, -16,
         12, 37, -43,
         -16, -43, 98;
    Eigen::VectorXd x_true(3);
    x_true << 1, 2, 3;
    Eigen::VectorXd b = A * x_true;

    Eigen::VectorXd x = solve_cholesky(A, b);
    EXPECT_TRUE(x.isApprox(x_true, 1e-6));
}

TEST(SolversTest, Jacobi5x5) {
    Eigen::MatrixXd A(5, 5);
    A << 10, -1,  2,  0,  1,
         -1, 11, -1,  3,  0,
          2, -1, 10, -1,  2,
          0,  3, -1,  8, -1,
          1,  0,  2, -1,  9;
    Eigen::VectorXd x_true(5);
    x_true << 1, 1, 1, 1, 1;
    Eigen::VectorXd b = A * x_true;

    Eigen::VectorXd x = solve_jacobi(A, b); 
    EXPECT_TRUE(x.isApprox(x_true, 1e-6));
}

TEST(SolversTest, CompareAllMethods) {
    Eigen::MatrixXd A(4, 4);
    A << 10, 1, 2, 3,
         1, 10, 3, 2,
         2, 3, 10, 1,
         3, 2, 1, 10;
    Eigen::VectorXd x_true(4);
    x_true << 1, -1, 1, -1;
    Eigen::VectorXd b = A * x_true;

    EXPECT_TRUE(solve_cramer(A, b).isApprox(x_true, 1e-6));
    EXPECT_TRUE(solve_lu(A, b).isApprox(x_true, 1e-6));
    EXPECT_TRUE(solve_cholesky(A, b).isApprox(x_true, 1e-6));
    
    // Исправлено
    EXPECT_TRUE(solve_jacobi(A, b).isApprox(x_true, 1e-6));
}

Eigen::MatrixXd generate_symmetric_matrix(int n, int seed = 12345) {
    double* a = new double[n * n];
    double* q = new double[n * n];
    double* lambda = new double[n];
    
    r8symm_gen(n, 10.0, 2.0, seed, a, q, lambda);
    
    Eigen::MatrixXd A(n, n);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            A(i, j) = a[i + j * n];
        }
    }
    
    delete[] a; delete[] q; delete[] lambda;
    return A;
}

Eigen::MatrixXd generate_nonsymmetric_matrix(int n, int seed = 54321) {
    double* a = new double[n * n];
    double* q = new double[n * n];
    double* t = new double[n * n];
    
    r8nsymm_gen(n, 10.0, 2.0, seed, a, q, t);
    
    Eigen::MatrixXd A(n, n);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            A(i, j) = a[i + j * n];
        }
    }
    
    delete[] a; delete[] q; delete[] t;
    return A;
}

TEST(LargeMatrixTest, LU100x100) {
    int n = 100;
    Eigen::MatrixXd A = generate_nonsymmetric_matrix(n);
    
    Eigen::VectorXd x_true = Eigen::VectorXd::Ones(n);
    Eigen::VectorXd b = A * x_true;

    Eigen::VectorXd x = solve_lu(A, b);
    
    EXPECT_TRUE(x.isApprox(x_true, 1e-6));
}


TEST(LargeMatrixTest, Cholesky100x100) {
    int n = 100;
    Eigen::MatrixXd A = generate_symmetric_matrix(n);
    
    Eigen::VectorXd x_true = Eigen::VectorXd::Ones(n);
    Eigen::VectorXd b = A * x_true;

    Eigen::VectorXd x = solve_cholesky(A, b);
    EXPECT_TRUE(x.isApprox(x_true, 1e-6));
}
TEST(LargeMatrixTest, Jacobi100x100) {
    int n = 100;
    Eigen::MatrixXd A = generate_symmetric_matrix(n);
    
    Eigen::VectorXd x_true = Eigen::VectorXd::Ones(n);
    Eigen::VectorXd b = A * x_true;

    SolverSettings settings;
    settings.jacobi_max_iter = 10000; 
    EXPECT_NO_THROW({
        Eigen::VectorXd x = solve_jacobi(A, b, settings);
    });
}