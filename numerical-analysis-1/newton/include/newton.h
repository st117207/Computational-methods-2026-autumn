#pragma once
#include <functional>
#include <iostream>
#include <cmath>

struct SolverParams {
    double xtol = 1e-8;   
    double ftol = 1e-10;  
    int max_iter = 100;   
    double df_tol = 1e-15;
    int max_line_search = 10;
};

struct SolverResult {
    double root;
    double residual;     
    int iterations;     
    bool converged;      
};

SolverResult solve_newton_damped(
    std::function<double(double)> F,
    std::function<double(double)> dF,  
    double x0,                         
    const SolverParams& params = SolverParams()
);