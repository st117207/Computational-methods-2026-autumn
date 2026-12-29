#ifndef SECANT_H
#define SECANT_H

#include<functional>

#include<vector>

#include<common.h>

struct SecantSettings
{
    std::function<Real(Real)> F;
    std::pair<Real,Real> x0;
    Real xtol;
    Real ftol;
    size_t Nmax;
};

Result secant(const SecantSettings &s);

#endif //SECANT_H
