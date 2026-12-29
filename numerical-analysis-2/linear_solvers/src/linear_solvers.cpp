#include "linear_solvers.h"
#include <cmath>
#include <stdexcept>

using namespace Eigen;

VectorXd solve_cramer(const MatrixXd& A, const VectorXd& b, const SolverSettings& settings) {
    int n = A.rows();
    double detA = A.determinant();
    if (std::abs(detA) < settings.det_tol)
        throw std::runtime_error("Cramer: Matrix is singular (det is too small)");

    VectorXd x(n);
    for (int i = 0; i < n; ++i) {
        MatrixXd Ai = A;
        Ai.col(i) = b;
        x(i) = Ai.determinant() / detA;
    }
    return x;
}

bool lu_decompose(const MatrixXd& A, MatrixXd& L, MatrixXd& U, const SolverSettings& settings) {
    int n = A.rows();
    L = MatrixXd::Identity(n, n);
    U = MatrixXd::Zero(n, n);

    for (int j = 0; j < n; ++j) {
        for (int k = j; k < n; ++k) {
            double sum = 0.0;
            for (int m = 0; m < j; ++m)
                sum += L(j, m) * U(m, k);
            U(j, k) = A(j, k) - sum;
        }

        for (int i = j + 1; i < n; ++i) {
            double sum = 0.0;
            for (int m = 0; m < j; ++m)
                sum += L(i, m) * U(m, j);

            if (std::abs(U(j, j)) < settings.pivot_tol)
                throw std::runtime_error("LU: Zero pivot encountered");

            L(i, j) = (A(i, j) - sum) / U(j, j);
        }
    }
    return true;
}

VectorXd solve_lu(const MatrixXd& A, const VectorXd& b, const SolverSettings& settings) {
    int n = A.rows();
    MatrixXd L, U;
    
    lu_decompose(A, L, U, settings);

    VectorXd y = VectorXd::Zero(n);
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < i; ++j)
            sum += L(i, j) * y(j);
        y(i) = b(i) - sum; 
    }

    VectorXd x = VectorXd::Zero(n);
    for (int i = n - 1; i >= 0; --i) {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j)
            sum += U(i, j) * x(j);
        x(i) = (y(i) - sum) / U(i, i);
    }

    return x;
}

VectorXd solve_cholesky(const MatrixXd& A, const VectorXd& b, const SolverSettings& settings) {
    int n = A.rows();
    MatrixXd L = MatrixXd::Zero(n, n);

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = 0.0;
            for (int k = 0; k < j; ++k)
                sum += L(i, k) * L(j, k);

            if (i == j) {
                double val = A(i, i) - sum;
                if (val <= settings.pivot_tol)
                    throw std::runtime_error("Cholesky: Matrix is not positive definite");
                L(i, i) = std::sqrt(val);
            } else {
                if (std::abs(L(j, j)) < settings.pivot_tol)
                    throw std::runtime_error("Cholesky: Zero pivot");
                L(i, j) = (A(i, j) - sum) / L(j, j);
            }
        }
    }

    VectorXd y = VectorXd::Zero(n);
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < i; ++j)
            sum += L(i, j) * y(j);
        y(i) = (b(i) - sum) / L(i, i);
    }

    VectorXd x = VectorXd::Zero(n);
    for (int i = n - 1; i >= 0; --i) {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j)
            sum += L(j, i) * x(j);
        x(i) = (y(i) - sum) / L(i, i);
    }

    return x;
}

VectorXd solve_jacobi(const MatrixXd& A, const VectorXd& b, const SolverSettings& settings) {
    int n = A.rows();
    VectorXd x = VectorXd::Zero(n);
    VectorXd x_new(n);

    for (int iter = 0; iter < settings.jacobi_max_iter; ++iter) {
        for (int i = 0; i < n; ++i) {
            double sum = 0.0;
            for (int j = 0; j < n; ++j) {
                if (i != j)
                    sum += A(i, j) * x(j); 
            }
            if (std::abs(A(i, i)) < settings.diag_tol)
                throw std::runtime_error("Jacobi: Zero on diagonal");
            x_new(i) = (b(i) - sum) / A(i, i);
        }

        if ((x_new - x).norm() < settings.jacobi_tol)
            return x_new;

        x = x_new;
    }

    throw std::runtime_error("Jacobi: Failed to converge within max_iter");
}