#ifndef ODE_SOLVER_H
#define ODE_SOLVER_H

#include <cstddef>
#include <functional>
#include <vector>

namespace ode {

using State  = std::vector<double>;
using Matrix = std::vector<std::vector<double>>;

using RhsFunction      = std::function<State(double t, const State& y)>;
using JacobianFunction = std::function<Matrix(double t, const State& y)>;  // J[i][j] = df_i/dy_j

struct Solution {
    std::vector<double> t;
    std::vector<State>  y;   
};

struct NewtonSettings {
    int    max_iter = 50;
    double tol      = 1e-10;  
    double fd_eps   = 1e-7;   
};


Solution solve_rk4(const RhsFunction& f, const State& y0,
                   double t0, double t_end, double h);

Solution solve_implicit_euler(const RhsFunction& f, const JacobianFunction& jac,
                              const State& y0, double t0, double t_end, double h,
                              const NewtonSettings& settings = NewtonSettings());


Matrix numerical_jacobian(const RhsFunction& f, double t, const State& y, double eps);
State  solve_linear_system(Matrix A, State b);   // метод Гаусса с выбором главного элемента

} 


namespace falling_body {

struct Params {
    double d;       
    double rho;     
    double rhof;    
    double nu;      
    double g = 9.8;
};


double drag_coefficient(double Re);


double drag_exponent(double Re);


double acceleration(double v, const Params& p);


double acceleration_derivative(double v, const Params& p);


double terminal_velocity(const Params& p, double cd);


ode::RhsFunction      make_rhs(const Params& p);
ode::JacobianFunction make_jacobian(const Params& p);

} 

#endif 