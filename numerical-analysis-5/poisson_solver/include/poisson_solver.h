#ifndef POISSON_SOLVER_H
#define POISSON_SOLVER_H


#include <functional>
#include <vector>


namespace poisson {


using Field      = std::vector<std::vector<double>>; 
using Matrix     = std::vector<std::vector<double>>;
using Function2D = std::function<double(double x, double y)>;


struct Domain {
    double Lx;
    double Ly;
    int    nx;  
    int    ny;  


    double hx() const { return Lx / nx; }
    double hy() const { return Ly / ny; }
    double x(int i) const { return i * hx(); }
    double y(int j) const { return j * hy(); }
};


enum class Method { Jacobi, GaussSeidel, SOR };


const char* method_name(Method m);  
struct IterSettings {
    double tol            = 1e-6;    
    int    max_iter       = 1000000;
    double omega          = 0.0;     
    bool   record_history = true;    
};


struct Result {
    Field  u;                               
    int    iterations = 0;
    bool   converged  = false;
    double last_update = 0.0;              
    double residual    = 0.0;                
    std::vector<double> residual_history;    
};


Result solve(Method method, const Domain& d,
             const Function2D& g, const Function2D& bc,
             const IterSettings& settings = IterSettings());


double optimal_sor_omega(const Domain& d);


struct LinearSystem {
    Matrix A;
    std::vector<double> b;
};
LinearSystem build_system(const Domain& d, const Function2D& g, const Function2D& bc);


Field solve_direct(const Domain& d, const Function2D& g, const Function2D& bc);


Field  make_field(const Domain& d, double value = 0.0);
Field  sample(const Domain& d, const Function2D& f);                   
double residual_norm(const Domain& d, const Field& u, const Field& g); 


double max_diff_refined(const Field& coarse, const Field& fine, int ratio);


std::vector<double> slice_at_y(const Domain& d, const Field& u, double y0);


} 


namespace vortex_flow {


struct Params {
    double omega0 = 10.0;
    double x_min = 0.3, x_max = 0.7;
    double y_min = 0.3, y_max = 0.7;
};


double vorticity(double x, double y, const Params& p);


poisson::Function2D make_rhs(const Params& p);  
poisson::Function2D make_boundary();             


struct Velocity {
    poisson::Field u;
    poisson::Field v;
};


Velocity velocity(const poisson::Domain& d, const poisson::Field& psi);


}


#endif