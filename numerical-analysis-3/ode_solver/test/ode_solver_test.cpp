#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>

#include "../include/ode_solver.h"

using namespace falling_body;

static const Params kSteel{0.01, 8000.0, 1.22, 1.49e-5};
static const Params kBall{0.036, 1.22, 1000.0, 1e-6};


TEST(FallingBody, DragCoefficient) {
    EXPECT_NEAR(drag_coefficient(0.5), 48.0, 1e-9);
    EXPECT_NEAR(drag_coefficient(0.0), 0.0, 1e-12);
    EXPECT_NEAR(drag_coefficient(1000.0), 0.5, 1e-12);
    EXPECT_NEAR(drag_coefficient(1.0), 24.0, 1e-9);  
    EXPECT_NEAR(drag_coefficient(3e5), 0.000366 * std::pow(3e5, 0.4275), 1e-12);  
}

TEST(FallingBody, AccelerationAtRest) {
    const Params& p = kSteel;
    const double expected = (1.0 - p.rhof / p.rho) * p.g / (1.0 + 0.5 * p.rhof / p.rho);
    EXPECT_NEAR(acceleration(0.0, p), expected, 1e-9);
}

TEST(FallingBody, AnalyticDerivativeMatchesFiniteDifference) {
    for (const Params* p : {&kSteel, &kBall}) {
        for (double v : {0.0, 1e-3, 0.05, 1.0, 10.0, -10.0, -0.05, 5000.0, -5000.0}) {
            const double h = 1e-6 * std::max(1.0, std::abs(v));
            const double fd = (acceleration(v + h, *p) - acceleration(v - h, *p)) / (2 * h);
            const double an = acceleration_derivative(v, *p);
            EXPECT_NEAR(an, fd, 1e-4 * std::max(1.0, std::abs(an))) << "v = " << v;
        }
    }
}

TEST(FallingBody, TerminalVelocitySteel) {
    auto sol = ode::solve_rk4(make_rhs(kSteel), {0.0, 0.0}, 0.0, 10.0, 0.1);
    EXPECT_NEAR(sol.y.back()[0], terminal_velocity(kSteel, 0.5), 1.0);
}

TEST(FallingBody, ImplicitEulerStableForStiffCase) {
    auto sol = ode::solve_implicit_euler(make_rhs(kBall), make_jacobian(kBall),
                                         {0.0, 0.0}, 0.0, 0.5, 0.1);
    const double v = sol.y.back()[0];
    EXPECT_FALSE(std::isnan(v));
    EXPECT_FALSE(std::isinf(v));
    EXPECT_NEAR(v, terminal_velocity(kBall, 0.5), 1e-2); 
}
TEST(FallingBody, Rk4SmallStepConvergesForStiffCase) {
    auto sol = ode::solve_rk4(make_rhs(kBall), {0.0, 0.0}, 0.0, 0.5, 0.01);
    EXPECT_NEAR(sol.y.back()[0], terminal_velocity(kBall, 0.5), 1e-3);
}

static ode::RhsFunction decay() {   
    return [](double, const ode::State& y) { return ode::State{-y[0]}; };
}

TEST(OdeSolver, Rk4ExponentialDecay) {
    auto sol = ode::solve_rk4(decay(), {1.0}, 0.0, 1.0, 0.01);
    EXPECT_NEAR(sol.y.back()[0], std::exp(-1.0), 1e-8);
}

TEST(OdeSolver, Rk4FourthOrder) {
    auto err = [](double h) {
        auto s = ode::solve_rk4(decay(), {1.0}, 0.0, 1.0, h);
        return std::abs(s.y.back()[0] - std::exp(-1.0));
    };
    EXPECT_GT(err(0.1) / err(0.05), 12.0);   
}

TEST(OdeSolver, Rk4HarmonicOscillatorSystem) {
    const double two_pi = 2.0 * std::acos(-1.0);
    ode::RhsFunction f = [](double, const ode::State& y) { return ode::State{y[1], -y[0]}; };
    auto sol = ode::solve_rk4(f, {1.0, 0.0}, 0.0, two_pi, 0.001);
    EXPECT_NEAR(sol.t.back(), two_pi, 1e-12);   
    EXPECT_NEAR(sol.y.back()[0], 1.0, 1e-8);
    EXPECT_NEAR(sol.y.back()[1], 0.0, 1e-8);
}

TEST(OdeSolver, ImplicitEulerMatchesClosedForm) {
    ode::JacobianFunction jac = [](double, const ode::State&) { return ode::Matrix{{-1.0}}; };
    auto sol = ode::solve_implicit_euler(decay(), jac, {1.0}, 0.0, 1.0, 0.1);
    EXPECT_NEAR(sol.y.back()[0], std::pow(1.0 / 1.1, 10), 1e-9);
}

TEST(OdeSolver, ImplicitEulerNumericalJacobian) {
    auto sol = ode::solve_implicit_euler(decay(), nullptr, {1.0}, 0.0, 1.0, 0.1);
    EXPECT_NEAR(sol.y.back()[0], std::pow(1.0 / 1.1, 10), 1e-6);
}

TEST(OdeSolver, InvalidStepThrows) {
    EXPECT_THROW(ode::solve_rk4(decay(), {1.0}, 0.0, 1.0, 0.0), std::invalid_argument);
}