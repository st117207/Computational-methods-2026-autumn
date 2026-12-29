#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <functional>


#include "../include/poisson_solver.h"


using namespace poisson;


static const double kPi = std::acos(-1.0);


static Function2D zero_fn() {
    return [](double, double) { return 0.0; };
}


static double max_error(const Domain& d, const Field& u, const Function2D& exact) {
    double e = 0.0;
    for (int i = 0; i <= d.nx; ++i)
        for (int j = 0; j <= d.ny; ++j)
            e = std::max(e, std::abs(u[i][j] - exact(d.x(i), d.y(j))));
    return e;
}


TEST(PoissonSolver, AllMethodsConvergeToExactSolution) {
    const Function2D exact = [](double x, double y) { return std::sin(kPi * x) * std::sin(kPi * y); };
    const Function2D g = [&](double x, double y) { return -2.0 * kPi * kPi * exact(x, y); };
    const Domain d{1.0, 1.0, 32, 32};


    for (Method m : {Method::Jacobi, Method::GaussSeidel, Method::SOR}) {
        IterSettings s;
        s.tol = 1e-10;
        const Result r = solve(m, d, g, zero_fn(), s);
        EXPECT_TRUE(r.converged) << method_name(m);
        EXPECT_LT(max_error(d, r.u, exact), 2e-3) << method_name(m);
    }
}


TEST(PoissonSolver, SecondOrderAccuracy) {
    const Function2D exact = [](double x, double y) { return std::sin(kPi * x) * std::sin(kPi * y); };
    const Function2D g = [&](double x, double y) { return -2.0 * kPi * kPi * exact(x, y); };
    IterSettings s;
    s.tol = 1e-12;


    const Domain d1{1.0, 1.0, 16, 16};
    const Domain d2{1.0, 1.0, 32, 32};
    const double e1 = max_error(d1, solve(Method::SOR, d1, g, zero_fn(), s).u, exact);
    const double e2 = max_error(d2, solve(Method::SOR, d2, g, zero_fn(), s).u, exact);
    EXPECT_GT(e1 / e2, 3.5);   // ожидаем ~4
}


TEST(PoissonSolver, NonSquareDomain) {
    const Function2D exact = [](double x, double y) { return std::sin(0.5 * kPi * x) * std::sin(kPi * y); };
    const double lam = 0.25 * kPi * kPi + kPi * kPi;
    const Function2D g = [&](double x, double y) { return -lam * exact(x, y); };
    const Domain d{2.0, 1.0, 40, 20};


    IterSettings s;
    s.tol = 1e-11;
    const Result r = solve(Method::SOR, d, g, zero_fn(), s);
    EXPECT_TRUE(r.converged);
    EXPECT_LT(max_error(d, r.u, exact), 5e-3);
}


TEST(PoissonSolver, NonzeroBoundaryLinearSolutionIsExact) {
    const Function2D bc = [](double x, double y) { return x + y; };
    const Domain d{1.0, 1.0, 20, 20};


    for (Method m : {Method::Jacobi, Method::GaussSeidel, Method::SOR}) {
        IterSettings s;
        s.tol = 1e-12;
        const Result r = solve(m, d, zero_fn(), bc, s);
        EXPECT_TRUE(r.converged) << method_name(m);
        EXPECT_LT(max_error(d, r.u, bc), 1e-8) << method_name(m);
    }
}


TEST(PoissonSolver, IterativeMatchesDirectSolver) {
    const Function2D g  = [](double x, double y) { return std::sin(x) * std::cos(y) + x; };
    const Function2D bc = [](double x, double y) { return x * y + 1.0; };
    const Domain d{2.0, 1.0, 8, 6};


    IterSettings s;
    s.tol = 1e-12;
    const Field it  = solve(Method::SOR, d, g, bc, s).u;
    const Field dir = solve_direct(d, g, bc);


    double diff = 0.0;
    for (int i = 0; i <= d.nx; ++i)
        for (int j = 0; j <= d.ny; ++j)
            diff = std::max(diff, std::abs(it[i][j] - dir[i][j]));
    EXPECT_LT(diff, 1e-8);
}


TEST(PoissonSolver, MatrixStructure) {
    const Domain d{1.0, 1.0, 4, 4};  
    const LinearSystem sys = build_system(d, zero_fn(), [](double, double) { return 1.0; });


    ASSERT_EQ(sys.A.size(), 9u);
    EXPECT_DOUBLE_EQ(sys.A[0][0], 64.0);
    EXPECT_DOUBLE_EQ(sys.A[0][1], -16.0);
    EXPECT_DOUBLE_EQ(sys.A[0][3], -16.0);
    EXPECT_DOUBLE_EQ(sys.A[0][2], 0.0);
    for (int k : {1, 3, 5, 7}) EXPECT_DOUBLE_EQ(sys.A[4][k], -16.0);


    for (std::size_t i = 0; i < 9; ++i)
        for (std::size_t j = 0; j < 9; ++j)
            EXPECT_DOUBLE_EQ(sys.A[i][j], sys.A[j][i]);


    EXPECT_DOUBLE_EQ(sys.b[0], 32.0);
    EXPECT_DOUBLE_EQ(sys.b[1], 16.0);
    EXPECT_DOUBLE_EQ(sys.b[4], 0.0);
}


TEST(PoissonSolver, OptimalOmegaSquareGrid) {
    const Domain d{1.0, 1.0, 40, 40};
    EXPECT_NEAR(optimal_sor_omega(d), 2.0 / (1.0 + std::sin(kPi / 40.0)), 1e-12);
}


TEST(PoissonSolver, MethodsOrderedByIterationCount) {
    const Function2D g = [](double, double) { return -1.0; };
    const Domain d{1.0, 1.0, 20, 20};
    IterSettings s;
    s.tol = 1e-6;
    const int jac = solve(Method::Jacobi,      d, g, zero_fn(), s).iterations;
    const int gs  = solve(Method::GaussSeidel, d, g, zero_fn(), s).iterations;
    const int sor = solve(Method::SOR,         d, g, zero_fn(), s).iterations;
    EXPECT_LT(gs, 0.65 * jac);   
    EXPECT_LT(sor, gs);
}


TEST(PoissonSolver, ResidualHistory) {
    const Function2D g = [](double, double) { return -1.0; };
    const Domain d{1.0, 1.0, 16, 16};


    IterSettings s;
    const Result r = solve(Method::GaussSeidel, d, g, zero_fn(), s);
    ASSERT_EQ(r.residual_history.size(), static_cast<std::size_t>(r.iterations) + 1);
    EXPECT_LT(r.residual_history.back(), r.residual_history.front());


    s.record_history = false;
    EXPECT_TRUE(solve(Method::GaussSeidel, d, g, zero_fn(), s).residual_history.empty());
}


TEST(PoissonSolver, InvalidInputThrows) {
    EXPECT_THROW(solve(Method::Jacobi, Domain{1.0, 1.0, 1, 10}, zero_fn(), zero_fn()),
                 std::invalid_argument);
    IterSettings bad;
    bad.tol = 0.0;
    EXPECT_THROW(solve(Method::Jacobi, Domain{1.0, 1.0, 10, 10}, zero_fn(), zero_fn(), bad),
                 std::invalid_argument);
}


TEST(PoissonSolver, MaxDiffRefined) {
    const Domain dc{1.0, 1.0, 4, 4};
    const Domain df{1.0, 1.0, 8, 8};
    const Function2D f = [](double x, double y) { return x * y; };
    EXPECT_NEAR(max_diff_refined(sample(dc, f), sample(df, f), 2), 0.0, 1e-15);
}
TEST(VortexFlow, VorticityDistribution) {
    const vortex_flow::Params p;
    const Domain d{1.0, 1.0, 20, 20};
    EXPECT_DOUBLE_EQ(vortex_flow::vorticity(0.5, 0.5, p), 10.0);
    EXPECT_DOUBLE_EQ(vortex_flow::vorticity(0.1, 0.5, p), 0.0);
    EXPECT_DOUBLE_EQ(vortex_flow::vorticity(0.5, 0.9, p), 0.0);
  
    EXPECT_DOUBLE_EQ(vortex_flow::vorticity(d.x(6),  0.5, p), 10.0);
    EXPECT_DOUBLE_EQ(vortex_flow::vorticity(d.x(14), 0.5, p), 10.0);
    EXPECT_DOUBLE_EQ(vortex_flow::vorticity(d.x(5),  0.5, p), 0.0);
    EXPECT_DOUBLE_EQ(vortex_flow::vorticity(d.x(15), 0.5, p), 0.0);
}


TEST(VortexFlow, SolutionIsSymmetricPositiveAndPeaksAtCenter) {
    const vortex_flow::Params p;
    const int N = 40;
    const Domain d{1.0, 1.0, N, N};


    IterSettings s;
    s.tol = 1e-12;
    const Result r = solve(Method::SOR, d, vortex_flow::make_rhs(p), vortex_flow::make_boundary(), s);
    ASSERT_TRUE(r.converged);


    double psi_max = r.u[0][0];
    for (int i = 0; i <= N; ++i) {
        for (int j = 0; j <= N; ++j) {
            EXPECT_GE(r.u[i][j], -1e-12);                      
            EXPECT_NEAR(r.u[i][j], r.u[N - i][j], 1e-8);       
            EXPECT_NEAR(r.u[i][j], r.u[j][i],     1e-8);        
            psi_max = std::max(psi_max, r.u[i][j]);
        }
    }
    EXPECT_NEAR(psi_max, r.u[N / 2][N / 2], 1e-9);
    // стенки
    for (int k = 0; k <= N; ++k) {
        EXPECT_DOUBLE_EQ(r.u[0][k], 0.0);
        EXPECT_DOUBLE_EQ(r.u[N][k], 0.0);
        EXPECT_DOUBLE_EQ(r.u[k][0], 0.0);
        EXPECT_DOUBLE_EQ(r.u[k][N], 0.0);
    }
}


TEST(VortexFlow, VelocityMatchesAnalyticFunction) {
    const int N = 100;
    const Domain d{1.0, 1.0, N, N};
    const Field psi = sample(d, [](double x, double y) { return std::sin(kPi * x) * std::sin(kPi * y); });
    const vortex_flow::Velocity vel = vortex_flow::velocity(d, psi);


    for (int i = 0; i <= N; ++i) {
        for (int j = 0; j <= N; ++j) {
            const double x = d.x(i), y = d.y(j);
            EXPECT_NEAR(vel.u[i][j],  kPi * std::sin(kPi * x) * std::cos(kPi * y), 5e-3);
            EXPECT_NEAR(vel.v[i][j], -kPi * std::cos(kPi * x) * std::sin(kPi * y), 5e-3);
        }
    }
    for (int k = 0; k <= N; ++k) {
        EXPECT_NEAR(vel.v[k][0], 0.0, 1e-12);
        EXPECT_NEAR(vel.v[k][N], 0.0, 1e-12);
        EXPECT_NEAR(vel.u[0][k], 0.0, 1e-12);
        EXPECT_NEAR(vel.u[N][k], 0.0, 1e-12);
    }
}