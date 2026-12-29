#include "newton.h"
#include <iostream>

int main() {
    auto F = [](double x) { return x*x*x - 2*x - 5; };
    auto dF = [](double x) { return 3*x*x - 2; };

    double x0 = 2.0; 

    std::cout << "Решение уравнения x^3 - 2x - 5 = 0 с x0 = " << x0 << "\n";
    
    SolverParams params;
    params.xtol = 1e-8;
    params.ftol = 1e-10;
    params.max_iter = 50;

    SolverResult res = solve_newton_damped(F, dF, x0, params);

    if (res.converged) {
        std::cout << "Сошлось за " << res.iterations << " итераций.\n";
        std::cout << "Корень: " << res.root << "\n";
        std::cout << "Невязка F(x): " << res.residual << "\n";
    } else {
        std::cout << "Не сошлось за " << res.iterations << " итераций.\n";
    }

    return 0;
}