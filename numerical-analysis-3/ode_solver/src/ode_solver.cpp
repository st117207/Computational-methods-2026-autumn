#include "ode_solver.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace ode {

namespace {

std::size_t count_steps(const State& y0, double t0, double t_end, double h) {
    if (y0.empty())  throw std::invalid_argument("ode: empty initial state");
    if (h <= 0.0)    throw std::invalid_argument("ode: step h must be positive");
    if (t_end < t0)  throw std::invalid_argument("ode: t_end < t0");
    return static_cast<std::size_t>(std::ceil((t_end - t0) / h - 1e-9));
}

// y + a * k
State axpy(const State& y, double a, const State& k) {
    State r(y.size());
    for (std::size_t i = 0; i < y.size(); ++i) r[i] = y[i] + a * k[i];
    return r;
}

}

Solution solve_rk4(const RhsFunction& f, const State& y0,
                   double t0, double t_end, double h) {
    const std::size_t n_steps = count_steps(y0, t0, t_end, h);

    Solution sol;
    sol.t.push_back(t0);
    sol.y.push_back(y0);

    State  y = y0;
    double t = t0;

    for (std::size_t i = 0; i < n_steps; ++i) {
        const double t_next = std::min(t0 + static_cast<double>(i + 1) * h, t_end);
        const double hh = t_next - t;

        const State k1 = f(t, y);
        const State k2 = f(t + 0.5 * hh, axpy(y, 0.5 * hh, k1));
        const State k3 = f(t + 0.5 * hh, axpy(y, 0.5 * hh, k2));
        const State k4 = f(t + hh,       axpy(y, hh,       k3));

        for (std::size_t j = 0; j < y.size(); ++j)
            y[j] += hh / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
        t = t_next;

        sol.t.push_back(t);
        sol.y.push_back(y);
    }
    return sol;
}

Matrix numerical_jacobian(const RhsFunction& f, double t, const State& y, double eps) {
    const std::size_t n = y.size();
    Matrix J(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) {
        const double hj = eps * std::max(1.0, std::abs(y[j]));
        State yp = y, ym = y;
        yp[j] += hj;
        ym[j] -= hj;
        const State fp = f(t, yp);
        const State fm = f(t, ym);
        for (std::size_t i = 0; i < n; ++i)
            J[i][j] = (fp[i] - fm[i]) / (2.0 * hj);
    }
    return J;
}

State solve_linear_system(Matrix A, State b) {
    const std::size_t n = b.size();
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t pivot = col;
        for (std::size_t r = col + 1; r < n; ++r)
            if (std::abs(A[r][col]) > std::abs(A[pivot][col])) pivot = r;
        if (std::abs(A[pivot][col]) < 1e-14)
            throw std::runtime_error("ode: singular matrix in linear solver");
        std::swap(A[pivot], A[col]);
        std::swap(b[pivot], b[col]);

        for (std::size_t r = col + 1; r < n; ++r) {
            const double m = A[r][col] / A[col][col];
            for (std::size_t c = col; c < n; ++c) A[r][c] -= m * A[col][c];
            b[r] -= m * b[col];
        }
    }
    State x(n);
    for (std::size_t i = n; i-- > 0;) {
        double s = b[i];
        for (std::size_t c = i + 1; c < n; ++c) s -= A[i][c] * x[c];
        x[i] = s / A[i][i];
    }
    return x;
}

Solution solve_implicit_euler(const RhsFunction& f, const JacobianFunction& jac,
                              const State& y0, double t0, double t_end, double h,
                              const NewtonSettings& settings) {
    const std::size_t n_steps = count_steps(y0, t0, t_end, h);
    const std::size_t dim = y0.size();

    Solution sol;
    sol.t.push_back(t0);
    sol.y.push_back(y0);

    State  y = y0;
    double t = t0;

    for (std::size_t i = 0; i < n_steps; ++i) {
        const double t_next = std::min(t0 + static_cast<double>(i + 1) * h, t_end);
        const double hh = t_next - t;

        State y_new = y;
        bool converged = false;

        for (int iter = 0; iter < settings.max_iter; ++iter) {
            const State  fv = f(t_next, y_new);
            const Matrix J  = jac ? jac(t_next, y_new)
                                  : numerical_jacobian(f, t_next, y_new, settings.fd_eps);

            Matrix A(dim, std::vector<double>(dim));
            State  G(dim);
            for (std::size_t r = 0; r < dim; ++r) {
                for (std::size_t c = 0; c < dim; ++c)
                    A[r][c] = (r == c ? 1.0 : 0.0) - hh * J[r][c];
                G[r] = y_new[r] - y[r] - hh * fv[r];
            }

            const State delta = solve_linear_system(A, G);
            double max_delta = 0.0;
            for (std::size_t r = 0; r < dim; ++r) {
                y_new[r] -= delta[r];
                max_delta = std::max(max_delta, std::abs(delta[r]));
            }
            if (max_delta < settings.tol) { converged = true; break; }
        }
        if (!converged)
            throw std::runtime_error("ode: Newton iteration did not converge");

        y = y_new;
        t = t_next;
        sol.t.push_back(t);
        sol.y.push_back(y);
    }
    return sol;
}

} 
namespace falling_body {

double drag_coefficient(double Re) {
    if (Re <= 0.0)   return 0.0;   
    if (Re <= 1.0)   return 24.0 / Re;
    if (Re < 400.0)  return 24.0 / std::pow(Re, 0.646);
    if (Re < 3e5)    return 0.5;
    if (Re < 2e6)    return 0.000366 * std::pow(Re, 0.4275);
    return 0.18;
}

double drag_exponent(double Re) {
    if (Re <= 1.0)  return -1.0;
    if (Re < 400.0) return -0.646;
    if (Re < 3e5)   return 0.0;
    if (Re < 2e6)   return 0.4275;
    return 0.0;
}

namespace {
double added_mass_coeff(const Params& p) { return 1.0 / (1.0 + 0.5 * p.rhof / p.rho); }
double drag_factor(const Params& p)      { return 3.0 * p.rhof / (4.0 * p.rho * p.d); }
} 

double acceleration(double v, const Params& p) {
    const double Re = std::abs(v) * p.d / p.nu;
    const double buoyancy = (1.0 - p.rhof / p.rho) * p.g;
    const double drag = drag_factor(p) * v * std::abs(v) * drag_coefficient(Re);
    return added_mass_coeff(p) * (buoyancy - drag);
}

double acceleration_derivative(double v, const Params& p) {
    double dD;
    if (v == 0.0) {
        dD = 24.0 * p.nu / p.d;             
    } else {
        const double Re = std::abs(v) * p.d / p.nu;
        dD = (drag_exponent(Re) + 2.0) * std::abs(v) * drag_coefficient(Re);
    }
    return -added_mass_coeff(p) * drag_factor(p) * dD;
}

double terminal_velocity(const Params& p, double cd) {
    const double b = (1.0 - p.rhof / p.rho) * p.g;
    const double v = std::sqrt(std::abs(b) * 4.0 * p.rho * p.d / (3.0 * p.rhof * cd));
    return std::copysign(v, b);
}

ode::RhsFunction make_rhs(const Params& p) {
    return [p](double /*t*/, const ode::State& y) {
        return ode::State{acceleration(y[0], p), y[0]};   // dv/dt = F(v), dz/dt = v
    };
}

ode::JacobianFunction make_jacobian(const Params& p) {
    return [p](double /*t*/, const ode::State& y) {
        return ode::Matrix{{acceleration_derivative(y[0], p), 0.0},
                           {1.0,                              0.0}};
    };
}

} 