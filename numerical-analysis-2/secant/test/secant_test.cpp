#include <gtest/gtest.h>

#include "secant.h"
#include <cmath>

TEST(SecantTest, linear)
{
    SecantSettings s{[](Real x){return x;}, {0.9, 0.8}, std::numeric_limits<Real>::epsilon(), std::numeric_limits<Real>::epsilon(), 25};
    Result r = secant(s);
    std::cout<<r.x<<" "<<r.iterations<<std::endl;
    ASSERT_TRUE(r.converged);
    ASSERT_TRUE(std::abs(r.x)<=s.xtol);
}

TEST(SecantTest, parabolic)
{
    SecantSettings s{[](Real x){return x*x;}, {0.1, 0.2}, std::numeric_limits<Real>::epsilon(), std::numeric_limits<Real>::epsilon(), 50};
    Result r = secant(s);
    std::cout<<r.x<<" "<<r.iterations<<std::endl;
    ASSERT_TRUE(r.converged);
}

TEST(SecantTest, sine)
{
    SecantSettings s{[](Real x){return std::sin(x);}, {0.1, 0.2}, std::numeric_limits<Real>::epsilon(), std::numeric_limits<Real>::epsilon(), 25};
    Result r = secant(s);
    std::cout<<r.x<<" "<<r.iterations<<std::endl;
    ASSERT_TRUE(r.converged);
    ASSERT_TRUE(std::abs(r.x)<=s.xtol);
}

TEST(SecantTest, sine2)
{
    SecantSettings s{[](Real x){return std::sin(x)-1;}, {1, 2}, std::numeric_limits<Real>::epsilon(), std::numeric_limits<Real>::epsilon(), 50};
    Result r = secant(s);
    ASSERT_TRUE(r.converged);
}
