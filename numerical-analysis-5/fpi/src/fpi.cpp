#include "fpi.h"
#include <cmath>

#include <iostream>

Result fpi(const FpiSettings &s)
{
    Result r{0, 0, false, std::vector<Real>(s.Nmax)};
    Real x_ = s.x0;
    std::cout<<0<<"\t"<<x_<<std::endl;
    for(;r.iterations < s.Nmax; ++r.iterations)
    {
        r.x = x_ - s.tau*s.F(x_);
        std::cout<<r.iterations+1<<"\t"<<r.x;
        if (!std::isfinite(r.x))
        {
            break; // Guard against divergence
        }

        r.residual_log[r.iterations] = std::abs(r.x-x_);
        std::cout<<"\t"<<r.residual_log[r.iterations]<<std::endl;
        if(r.residual_log[r.iterations]<s.xtol)
        {
            r.converged = true;
            break;
        }
        x_=r.x;
    }
    return r;
}
