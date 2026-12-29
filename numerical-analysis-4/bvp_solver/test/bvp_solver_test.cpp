#include <gtest/gtest.h>
#include <cmath>
#include <vector>
#include "bvp_solver.h"

class BVPSolverTest : public ::testing::Test {
protected:
    BVPParams base_params;

    void SetUp() override {
        base_params.a = 1.0;
        base_params.b = 4.0;
        base_params.alpha = 9.0;
        base_params.phi_a = 1.0;
        base_params.phi_b = 64.0 - 24.0 * std::log(4.0);
    }
};

TEST_F(BVPSolverTest, BoundaryConditionsMatchExact) {
    std::vector<int> test_grids = {10, 40, 100};

    for (int N : test_grids) {
        BVPParams params = base_params;
        params.N = N;
        BVPResult res = solve_bvp(params);

        ASSERT_EQ(res.phi_num.size(), static_cast<size_t>(N + 1));
        EXPECT_NEAR(res.phi_num.front(), base_params.phi_a, 1e-12)
            << "Left boundary condition mismatch for N=" << N;
        EXPECT_NEAR(res.phi_num.back(), base_params.phi_b, 1e-12)
            << "Right boundary condition mismatch for N=" << N;
    }
}

TEST_F(BVPSolverTest, ErrorsDecreaseMonotonicallyWithN) {
    std::vector<int> grid_sizes = {10, 20, 40, 80, 160};

    double prev_err_phi = std::numeric_limits<double>::max();
    double prev_err_u = std::numeric_limits<double>::max();

    for (int N : grid_sizes) {
        BVPParams params = base_params;
        params.N = N;
        BVPResult res = solve_bvp(params);

        EXPECT_LT(res.err_phi, prev_err_phi)
            << "Potential error did not decrease at N=" << N;
        EXPECT_LT(res.err_u, prev_err_u)
            << "Velocity error did not decrease at N=" << N;

        prev_err_phi = res.err_phi;
        prev_err_u = res.err_u;
    }
}

TEST_F(BVPSolverTest, SecondOrderConvergenceRate) {
    BVPParams p_coarse = base_params;
    p_coarse.N = 100;
    BVPResult res_coarse = solve_bvp(p_coarse);

    BVPParams p_fine = base_params;
    p_fine.N = 200;
    BVPResult res_fine = solve_bvp(p_fine);

    double order_phi = std::log2(res_coarse.err_phi / res_fine.err_phi);
    double order_u = std::log2(res_coarse.err_u / res_fine.err_u);

    EXPECT_NEAR(order_phi, 2.0, 0.05);
    EXPECT_NEAR(order_u, 2.0, 0.05);
}

TEST(ThomasAlgorithmTest, SolvesSimpleTridiagonalSystem) {
    std::vector<double> a = {0.0, -1.0, -1.0};
    std::vector<double> b = {2.0,  2.0,  2.0};
    std::vector<double> c = {-1.0, -1.0, 0.0};
    std::vector<double> f = {1.0,  0.0,  1.0};

    std::vector<double> y = thomas_algorithm(a, b, c, f);
    ASSERT_EQ(y.size(), 3u);
    EXPECT_NEAR(y[0], 1.0, 1e-12);
    EXPECT_NEAR(y[1], 1.0, 1e-12);
    EXPECT_NEAR(y[2], 1.0, 1e-12);
}