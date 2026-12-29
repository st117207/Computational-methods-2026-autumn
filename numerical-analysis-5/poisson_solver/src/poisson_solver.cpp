#include "poisson_solver.h"


#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>


namespace poisson {


namespace {


void check_domain(const Domain& d) {
    if (d.nx < 2 || d.ny < 2)
        throw std::invalid_argument("poisson: нужно не менее 2 интервалов в каждом направлении");
    if (d.Lx <= 0.0 || d.Ly <= 0.0)
        throw std::invalid_argument("poisson: размеры области должны быть положительными");
}


void apply_boundary(Field& u, const Domain& d, const Function2D& bc) {
    for (int i = 0; i <= d.nx; ++i) {
        u[i][0]    = bc(d.x(i), d.y(0));
        u[i][d.ny] = bc(d.x(i), d.y(d.ny));
    }
    for (int j = 0; j <= d.ny; ++j) {
        u[0][j]    = bc(d.x(0),    d.y(j));
        u[d.nx][j] = bc(d.x(d.nx), d.y(j));
    }
}


std::vector<double> gauss_solve(Matrix A, std::vector<double> b) {
    const std::size_t n = b.size();
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t pivot = col;
        for (std::size_t r = col + 1; r < n; ++r)
            if (std::abs(A[r][col]) > std::abs(A[pivot][col])) pivot = r;
        if (std::abs(A[pivot][col]) < 1e-14)
            throw std::runtime_error("poisson: вырожденная матрица");
        std::swap(A[pivot], A[col]);
        std::swap(b[pivot], b[col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            const double m = A[r][col] / A[col][col];
            if (m == 0.0) continue;
            for (std::size_t c = col; c < n; ++c) A[r][c] -= m * A[col][c];
            b[r] -= m * b[col];
        }
    }
    std::vector<double> x(n);
    for (std::size_t i = n; i-- > 0;) {
        double s = b[i];
        for (std::size_t c = i + 1; c < n; ++c) s -= A[i][c] * x[c];
        x[i] = s / A[i][i];
    }
    return x;
}


} 


const char* method_name(Method m) {
    switch (m) {
        case Method::Jacobi:      return "jacobi";
        case Method::GaussSeidel: return "gauss_seidel";
        case Method::SOR:         return "sor";
    }
    return "unknown";
}


Field make_field(const Domain& d, double value) {
    return Field(d.nx + 1, std::vector<double>(d.ny + 1, value));
}


Field sample(const Domain& d, const Function2D& f) {
    Field r = make_field(d);
    for (int i = 0; i <= d.nx; ++i)
        for (int j = 0; j <= d.ny; ++j)
            r[i][j] = f(d.x(i), d.y(j));
    return r;
}


double residual_norm(const Domain& d, const Field& u, const Field& g) {
    const double cx = 1.0 / (d.hx() * d.hx());
    const double cy = 1.0 / (d.hy() * d.hy());
    double r_max = 0.0;
    for (int i = 1; i < d.nx; ++i) {
        for (int j = 1; j < d.ny; ++j) {
            const double Lu = cx * (u[i - 1][j] - 2.0 * u[i][j] + u[i + 1][j])
                            + cy * (u[i][j - 1] - 2.0 * u[i][j] + u[i][j + 1]);
            r_max = std::max(r_max, std::abs(g[i][j] - Lu));
        }
    }
    return r_max;
}


double optimal_sor_omega(const Domain& d) {
    check_domain(d);
    const double pi  = std::acos(-1.0);
    const double hx2 = d.hx() * d.hx();
    const double hy2 = d.hy() * d.hy();
    const double rho = (hy2 * std::cos(pi / d.nx) + hx2 * std::cos(pi / d.ny)) / (hx2 + hy2);
    return 2.0 / (1.0 + std::sqrt(1.0 - rho * rho));
}


Result solve(Method method, const Domain& d,
             const Function2D& g, const Function2D& bc,
             const IterSettings& s) {
    check_domain(d);
    if (s.tol <= 0.0)   throw std::invalid_argument("poisson: tol должен быть положительным");
    if (s.max_iter < 1) throw std::invalid_argument("poisson: max_iter должен быть >= 1");


    const double cx   = 1.0 / (d.hx() * d.hx());
    const double cy   = 1.0 / (d.hy() * d.hy());
    const double diag = 2.0 * (cx + cy);


    double omega = 1.0;
    if (method == Method::SOR) omega = (s.omega > 0.0) ? s.omega : optimal_sor_omega(d);
    if (omega <= 0.0 || omega >= 2.0)
        throw std::invalid_argument("poisson: параметр SOR должен принадлежать (0, 2)");


    const Field gf = sample(d, g);
    Field u = make_field(d);
    apply_boundary(u, d, bc);
    Field u_new = u;


    Result res;
    if (s.record_history) res.residual_history.push_back(residual_norm(d, u, gf));


    for (int k = 1; k <= s.max_iter; ++k) {
        double max_diff = 0.0;


        if (method == Method::Jacobi) {
            for (int i = 1; i < d.nx; ++i) {
                for (int j = 1; j < d.ny; ++j) {
                    u_new[i][j] = (cx * (u[i - 1][j] + u[i + 1][j])
                                 + cy * (u[i][j - 1] + u[i][j + 1])
                                 - gf[i][j]) / diag;
                    max_diff = std::max(max_diff, std::abs(u_new[i][j] - u[i][j]));
                }
            }
            std::swap(u, u_new);
        } else {
            for (int i = 1; i < d.nx; ++i) {
                for (int j = 1; j < d.ny; ++j) {
                    const double gs = (cx * (u[i - 1][j] + u[i + 1][j])
                                     + cy * (u[i][j - 1] + u[i][j + 1])
                                     - gf[i][j]) / diag;
                    const double val = (1.0 - omega) * u[i][j] + omega * gs;
                    max_diff = std::max(max_diff, std::abs(val - u[i][j]));
                    u[i][j] = val;
                }
            }
        }


        res.iterations  = k;
        res.last_update = max_diff;
        if (s.record_history) res.residual_history.push_back(residual_norm(d, u, gf));


        if (max_diff < s.tol) { res.converged = true; break; }
    }


    res.residual = residual_norm(d, u, gf);
    res.u = std::move(u);
    return res;
}


LinearSystem build_system(const Domain& d, const Function2D& g, const Function2D& bc) {
    check_domain(d);
    const int mx = d.nx - 1;
    const int my = d.ny - 1;
    const int n  = mx * my;
    const double cx   = 1.0 / (d.hx() * d.hx());
    const double cy   = 1.0 / (d.hy() * d.hy());
    const double diag = 2.0 * (cx + cy);


    auto idx = [mx](int i, int j) { return (j - 1) * mx + (i - 1); };


    LinearSystem sys;
    sys.A.assign(n, std::vector<double>(n, 0.0));
    sys.b.assign(n, 0.0);


    for (int j = 1; j < d.ny; ++j) {
        for (int i = 1; i < d.nx; ++i) {
            const int row = idx(i, j);
            sys.A[row][row] = diag;
            sys.b[row] = -g(d.x(i), d.y(j));


            if (i > 1) sys.A[row][idx(i - 1, j)] = -cx;
            else       sys.b[row] += cx * bc(d.x(0), d.y(j));
            if (i < d.nx - 1) sys.A[row][idx(i + 1, j)] = -cx;
            else              sys.b[row] += cx * bc(d.x(d.nx), d.y(j));


            if (j > 1) sys.A[row][idx(i, j - 1)] = -cy;
            else       sys.b[row] += cy * bc(d.x(i), d.y(0));
            if (j < d.ny - 1) sys.A[row][idx(i, j + 1)] = -cy;
            else              sys.b[row] += cy * bc(d.x(i), d.y(d.ny));
        }
    }
    return sys;
}


Field solve_direct(const Domain& d, const Function2D& g, const Function2D& bc) {
    const LinearSystem sys = build_system(d, g, bc);
    const std::vector<double> x = gauss_solve(sys.A, sys.b);


    Field u = make_field(d);
    apply_boundary(u, d, bc);
    const int mx = d.nx - 1;
    for (int j = 1; j < d.ny; ++j)
        for (int i = 1; i < d.nx; ++i)
            u[i][j] = x[(j - 1) * mx + (i - 1)];
    return u;
}


double max_diff_refined(const Field& coarse, const Field& fine, int ratio) {
    if (ratio < 1 || coarse.empty() || coarse[0].empty())
        throw std::invalid_argument("poisson: неверные аргументы в max_diff_refined");
    if (fine.size() != (coarse.size() - 1) * ratio + 1 ||
        fine[0].size() != (coarse[0].size() - 1) * ratio + 1)
        throw std::invalid_argument("poisson: сетки не являются вложенными при заданном коэффициенте");


    double m = 0.0;
    for (std::size_t i = 0; i < coarse.size(); ++i)
        for (std::size_t j = 0; j < coarse[0].size(); ++j)
            m = std::max(m, std::abs(coarse[i][j] - fine[i * ratio][j * ratio]));
    return m;
}


std::vector<double> slice_at_y(const Domain& d, const Field& u, double y0) {
    int j = static_cast<int>(std::lround(y0 / d.hy()));
    j = std::max(0, std::min(d.ny, j));
    std::vector<double> r(d.nx + 1);
    for (int i = 0; i <= d.nx; ++i) r[i] = u[i][j];
    return r;
}


} 


namespace vortex_flow {


namespace {


bool inside(double v, double lo, double hi) {
    const double eps = 1e-9;
    return v >= lo - eps && v <= hi + eps;
}


double d_dx(const poisson::Field& f, int i, int j, int nx, double hx) {
    if (i == 0)  return (-3.0 * f[0][j] + 4.0 * f[1][j] - f[2][j]) / (2.0 * hx);
    if (i == nx) return ( 3.0 * f[nx][j] - 4.0 * f[nx - 1][j] + f[nx - 2][j]) / (2.0 * hx);
    return (f[i + 1][j] - f[i - 1][j]) / (2.0 * hx);
}


double d_dy(const poisson::Field& f, int i, int j, int ny, double hy) {
    if (j == 0)  return (-3.0 * f[i][0] + 4.0 * f[i][1] - f[i][2]) / (2.0 * hy);
    if (j == ny) return ( 3.0 * f[i][ny] - 4.0 * f[i][ny - 1] + f[i][ny - 2]) / (2.0 * hy);
    return (f[i][j + 1] - f[i][j - 1]) / (2.0 * hy);
}


} 


double vorticity(double x, double y, const Params& p) {
    return (inside(x, p.x_min, p.x_max) && inside(y, p.y_min, p.y_max)) ? p.omega0 : 0.0;
}


poisson::Function2D make_rhs(const Params& p) {
    return [p](double x, double y) { return -vorticity(x, y, p); };
}


poisson::Function2D make_boundary() {
    return [](double, double) { return 0.0; };
}


Velocity velocity(const poisson::Domain& d, const poisson::Field& psi) {
    Velocity vel;
    vel.u = poisson::make_field(d);
    vel.v = poisson::make_field(d);
    for (int i = 0; i <= d.nx; ++i) {
        for (int j = 0; j <= d.ny; ++j) {
            vel.u[i][j] =  d_dy(psi, i, j, d.ny, d.hy());
            vel.v[i][j] = -d_dx(psi, i, j, d.nx, d.hx());
        }
    }
    return vel;
}


}