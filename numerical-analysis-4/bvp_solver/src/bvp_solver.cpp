#include "bvp_solver.h"
#include <cmath>
#include <algorithm>
#include <stdexcept>

double exact_phi(double R) {
    return R * R * R - 24.0 * std::log(R);
}

double exact_u(double R) {
    return 3.0 * R * R - 24.0 / R;
}

std::vector<double> thomas_algorithm(
    const std::vector<double>& a,
    const std::vector<double>& b,
    const std::vector<double>& c,
    const std::vector<double>& f,
    double eps
) {
    int n = static_cast<int>(f.size());
    if (n == 0) return {};

    std::vector<double> alpha(n, 0.0);
    std::vector<double> beta(n, 0.0);
    std::vector<double> y(n, 0.0);

    if (std::abs(b[0]) < eps) {
        throw std::runtime_error("Нулевой диагональный элемент при индексе 0 в методе прогонки (меньше eps).");
    }
    alpha[0] = -c[0] / b[0];
    beta[0] = f[0] / b[0];

    for (int i = 1; i < n; ++i) {
        double denom = b[i] + a[i] * alpha[i - 1];
        if (std::abs(denom) < eps) {
            throw std::runtime_error("Нулевой знаменатель в методе прогонки (меньше eps).");
        }
        alpha[i] = (i < n - 1) ? (-c[i] / denom) : 0.0;
        beta[i] = (f[i] - a[i] * beta[i - 1]) / denom;
    }

    y[n - 1] = beta[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        y[i] = alpha[i] * y[i + 1] + beta[i];
    }

    return y;
}

std::vector<double> finite_difference_method(
    std::function<double(double)> p,
    std::function<double(double)> q,
    std::function<double(double)> f,
    double a, double b,
    double alpha_bc, double beta_bc,
    int N,
    double eps
) {
    if (N < 2) {
        throw std::invalid_argument("Количество интервалов N должно быть не менее 2.");
    }

    double h = (b - a) / N;
    std::vector<double> x(N + 1);
    for (int i = 0; i <= N; ++i) {
        x[i] = a + i * h;
    }

    std::vector<double> a_diag(N + 1, 0.0);
    std::vector<double> b_diag(N + 1, 0.0);
    std::vector<double> c_diag(N + 1, 0.0);
    std::vector<double> rhs(N + 1, 0.0);

    for (int i = 1; i < N; ++i) {
        double p_left = p(x[i] - h / 2.0);
        double p_right = p(x[i] + h / 2.0);

        a_diag[i] = -p_left / (h * h);
        c_diag[i] = -p_right / (h * h);
        b_diag[i] = q(x[i]) - a_diag[i] - c_diag[i];
        rhs[i] = f(x[i]);
    }

    b_diag[0] = 1.0;
    rhs[0] = alpha_bc;

    b_diag[N] = 1.0;
    rhs[N] = beta_bc;

    return thomas_algorithm(a_diag, b_diag, c_diag, rhs, eps);
}

std::vector<double> compute_velocity(const std::vector<double>& phi, double h) {
    int n = static_cast<int>(phi.size());
    if (n < 3) {
        throw std::invalid_argument("Для дифференцирования 2-го порядка требуется минимум 3 узла сетки.");
    }

    std::vector<double> u(n, 0.0);

    u[0] = (-3.0 * phi[0] + 4.0 * phi[1] - phi[2]) / (2.0 * h);

    for (int i = 1; i < n - 1; ++i) {
        u[i] = (phi[i + 1] - phi[i - 1]) / (2.0 * h);
    }

    u[n - 1] = (3.0 * phi[n - 1] - 4.0 * phi[n - 2] + phi[n - 3]) / (2.0 * h);

    return u;
}

BVPResult solve_bvp(const BVPParams& params) {
    BVPResult res;
    int N = params.N;
    res.h = (params.b - params.a) / N;

    auto p = [](double R) { return R; };
    auto q = [](double) { return 0.0; };
    double alpha = params.alpha;
    auto f = [alpha](double R) { return -alpha * R * R; };

    res.phi_num = finite_difference_method(
        p, q, f,
        params.a, params.b,
        params.phi_a, params.phi_b,
        N,
        params.eps 
    );

    res.u_num = compute_velocity(res.phi_num, res.h);

    res.R.resize(N + 1);
    res.phi_exact.resize(N + 1);
    res.u_exact.resize(N + 1);

    res.err_phi = 0.0;
    res.err_u = 0.0;

    for (int i = 0; i <= N; ++i) {
        double r_val = params.a + i * res.h;
        res.R[i] = r_val;
        res.phi_exact[i] = exact_phi(r_val);
        res.u_exact[i] = exact_u(r_val);

        res.err_phi = std::max(res.err_phi, std::abs(res.phi_num[i] - res.phi_exact[i]));
        res.err_u = std::max(res.err_u, std::abs(res.u_num[i] - res.u_exact[i]));
    }

    return res;
}