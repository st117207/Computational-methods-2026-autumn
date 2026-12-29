#ifndef LINEAR_SOLVERS_H
#define LINEAR_SOLVERS_H

#include <Eigen/Dense>

struct SolverSettings {
    double det_tol = 1e-12;    
    double pivot_tol = 1e-12;  
    double diag_tol = 1e-12;   
    double jacobi_tol = 1e-6;  
    int jacobi_max_iter = 1000;
};

Eigen::VectorXd solve_cramer(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, 
                             const SolverSettings& settings = SolverSettings());

bool lu_decompose(const Eigen::MatrixXd& A, Eigen::MatrixXd& L, Eigen::MatrixXd& U, 
                  const SolverSettings& settings = SolverSettings());
Eigen::VectorXd solve_lu(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, 
                         const SolverSettings& settings = SolverSettings());

Eigen::VectorXd solve_cholesky(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, 
                               const SolverSettings& settings = SolverSettings());

Eigen::VectorXd solve_jacobi(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, 
                             const SolverSettings& settings = SolverSettings());

#endif