#include <gtest/gtest.h>

#include "fpi.h"
#include <cmath>

TEST(FpiTest, linear)
{
    FpiSettings s{[](Real x){return x;}, 0.9, 3.0, std::numeric_limits<Real>::epsilon(), 25};
    Result r = fpi(s);
    std::cout<<r.x<<" "<<r.iterations<<std::endl;
    ASSERT_TRUE(r.converged);
    ASSERT_TRUE(std::abs(r.x)<=s.xtol);
}

TEST(FpiTest, parabolic)
{
    FpiSettings s{[](Real x){return x*x;}, 50, .01,std::numeric_limits<Real>::epsilon(), 25};
    Result r = fpi(s);
    std::cout<<r.x<<" "<<r.iterations<<std::endl;
    ASSERT_FALSE(r.converged);
}

TEST(FpiTest, sine)
{
    FpiSettings s{[](Real x){return std::sin(x);}, 1, 1.5, std::numeric_limits<Real>::epsilon(), 25000};
    Result r = fpi(s);
    std::cout<<r.x<<" "<<r.iterations<<std::endl;
    ASSERT_TRUE(r.converged);
    ASSERT_TRUE(std::abs(r.x)<=s.xtol);
}

TEST(FpiTest, sine2)
{
    FpiSettings s{[](Real x){return std::sin(x)-1;}, 1, M_PI/2-0.1, std::numeric_limits<Real>::epsilon(), 25};
    Result r = fpi(s);
    ASSERT_FALSE(r.converged);
}
