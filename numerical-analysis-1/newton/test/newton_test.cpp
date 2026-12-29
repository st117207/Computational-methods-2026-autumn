#include <gtest/gtest.h>
#include "newton.h"
#include <cmath>

TEST(NewtonTest, CubicEquation) {
    auto F = [](double x) { return x*x*x - 1.5*x - 2; }; 
    auto dF = [](double x) { return 3*x*x - 1.5; };
    
    SolverResult res = solve_newton_damped(F, dF, 1.0);
    EXPECT_TRUE(res.converged);
    EXPECT_NEAR(res.root, 1.6474266, 1e-6);
}

TEST(NewtonTest, Trigonometric) {
    auto F = [](double x) { return sin(x) - 0.5; }; 
    auto dF = [](double x) { return cos(x); };
    
    SolverResult res = solve_newton_damped(F, dF, 0.5);
    EXPECT_TRUE(res.converged);
    EXPECT_NEAR(res.root, M_PI/6.0, 1e-6);
}

TEST(NewtonTest, Exponential) {
    auto F = [](double x) { return exp(x) - 6.5; }; 
    auto dF = [](double x) { return exp(x); };
    
    SolverResult res = solve_newton_damped(F, dF, 1.0);
    EXPECT_TRUE(res.converged);
    EXPECT_NEAR(res.root, std::log(6.5), 1e-6); 
}

TEST(NewtonTest, Logarithmic) {
    auto F = [](double x) { return log(x) - 1.0; }; 
    auto dF = [](double x) { return 1.0/x; };
    
    SolverResult res = solve_newton_damped(F, dF, 3.0);
    EXPECT_TRUE(res.converged);
    EXPECT_NEAR(res.root, M_E, 1e-6);
}

TEST(NewtonTest, GlobalizationTest) {
    auto F = [](double x) { return x*x - 4.0; };
    auto dF = [](double x) { return 2*x; };
    
    SolverResult res = solve_newton_damped(F, dF, -0.1);
    EXPECT_TRUE(res.converged);
    EXPECT_NEAR(res.root, -2.0, 1e-6); 
}

TEST(NewtonTest, SteepFunction) {
    auto F = [](double x) { return 10.0 * (x - 5.0); }; 
    auto dF = [](double) { return 10.0; };     
    
    SolverResult res = solve_newton_damped(F, dF, 0.0);
    EXPECT_TRUE(res.converged);
    EXPECT_NEAR(res.root, 5.0, 1e-6);
    EXPECT_EQ(res.iterations, 1);
}

TEST(NewtonTest, SignSqrtFunction) {

    auto F = [](double x) { 
        return (x > 0) ? std::sqrt(x) : ((x < 0) ? -std::sqrt(-x) : 0.0); 
    };
    auto dF = [](double x) { 
        if (x == 0) return 1e10;
        return 0.5 / std::sqrt(std::abs(x)); 
    };
    SolverParams params;
    params.max_iter = 100;
    SolverResult res = solve_newton_damped(F, dF, 1.0, params);
    
    EXPECT_TRUE(res.converged);
    EXPECT_NEAR(res.root, 0.0, 1e-6);
}