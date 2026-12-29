#include "newton.h"

SolverResult solve_newton_damped(
    std::function<double(double)> F, 
    std::function<double(double)> dF, 
    double x0, 
    const SolverParams& params
) {
    double x = x0;
    double f_val = F(x);
    double f0_abs = std::abs(f_val);
    SolverResult res;
    res.converged = false;

    for (int i = 0; i < params.max_iter; ++i) {
        double df_val = dF(x);

        if (std::abs(df_val) < params.df_tol) {
            res.root = x;
            res.residual = f_val;
            res.iterations = i;
            return res; 
        }

        double step = -f_val / df_val;
        
        double lambda = 1.0;
        double x_new = x + lambda * step;
        double f_new = F(x_new);

        int line_search_iters = 0;
        while (std::abs(f_new) >= std::abs(f_val) && line_search_iters < params.max_line_search) {
            lambda *= 0.5;
            x_new = x + lambda * step;
            f_new = F(x_new);
            line_search_iters++;
        }

        bool x_converged = std::abs(x_new - x) < params.xtol * (1.0 + std::abs(x));
        bool f_converged = std::abs(f_new) < params.ftol * (1.0 + f0_abs);

        x = x_new;
        f_val = f_new;

        if (x_converged || f_converged) {
            res.root = x;
            res.residual = f_val;
            res.iterations = i + 1;
            res.converged = true;
            return res;
        }
    }

    res.root = x;
    res.residual = f_val;
    res.iterations = params.max_iter;
    return res;
}