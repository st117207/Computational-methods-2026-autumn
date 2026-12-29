#include <iostream>
#include <cmath>

#include "secant.h"

Result secant(const SecantSettings &s)
{
    Result r{0, 0, false, std::vector<Real>(s.Nmax)};
    Real x1 = s.x0.first;
    Real x2 = s.x0.second;
    std::cout<<0<<"\t"<<x1<<"\t"<<x2<<std::endl;
    for(;r.iterations < s.Nmax; ++r.iterations)
    {
        r.x = (s.F(x2)*x1-s.F(x1)*x2)/(s.F(x2)-s.F(x1));
        std::cout<<r.iterations+1<<"\t"<<r.x<<"\t"<<x2;
        if (!std::isfinite(r.x) || std::isnan(r.x))
        {
            break; // Guard against divergence
        }

        r.residual_log[r.iterations] = std::abs(r.x-x2);
        std::cout<<"\t"<<r.residual_log[r.iterations]<<std::endl;
        if(r.residual_log[r.iterations]<s.xtol || std::abs(s.F(r.x)-s.F(x2))<s.ftol)
        {
            r.converged = true;
            break;
        }
        x1=x2;
        x2=r.x;
    }
    return r;
}