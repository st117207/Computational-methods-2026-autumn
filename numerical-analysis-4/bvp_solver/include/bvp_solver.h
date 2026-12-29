#pragma once

#include <vector>
#include <functional>

struct BVPParams {
    double a = 1.0;        
    double b = 4.0;        
    double alpha = 9.0;    
    double phi_a = 1.0;    
    double phi_b = 0.0;    
    int N = 40;            
    double eps = 1e-15;    
};

struct BVPResult {
    std::vector<double> R; 
    std::vector<double> phi_num;
    std::vector<double> phi_exact;
    std::vector<double> u_num;    
    std::vector<double> u_exact;    
    double h = 0.0;                 
    double err_phi = 0.0;           
    double err_u = 0.0;             
};

double exact_phi(double R);

double exact_u(double R);

std::vector<double> thomas_algorithm(
    const std::vector<double>& a,
    const std::vector<double>& b,
    const std::vector<double>& c,
    const std::vector<double>& f,
    double eps = 1e-15
);

std::vector<double> finite_difference_method(
    std::function<double(double)> p,
    std::function<double(double)> q,
    std::function<double(double)> f,
    double a, double b,
    double alpha_bc, double beta_bc,
    int N,
    double eps = 1e-15
);

std::vector<double> compute_velocity(const std::vector<double>& phi, double h);

BVPResult solve_bvp(const BVPParams& params);