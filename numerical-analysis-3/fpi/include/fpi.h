#ifndef FPI_H
#define FPI_H

#include<functional>
#include<vector>

#include<common.h>

struct FpiSettings
{
    std::function<Real(Real)> F;
    Real tau;
    Real x0;
    Real xtol;
    size_t Nmax;
};

Result fpi(const FpiSettings &s);


#endif //#ifndef FPI_H
