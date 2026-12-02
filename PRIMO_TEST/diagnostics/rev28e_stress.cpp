#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <stdexcept>

#include "CAxisymmetricStress.hpp"

void Test(
    const char* name,
    double a,
    double b,
    double r,
    double mu,
    double shear = 0.0)
{
    const double ur = b*r;

    const double chi =
        AxisymmetricStress::RadialStrain(
            r, ur, b);

    const double div2D = a+b;

    double tau[2][2] = {
        {
            2.0*mu*a
            - (2.0/3.0)*mu*div2D,
            mu*shear
        },
        {
            mu*shear,
            2.0*mu*b
            - (2.0/3.0)*mu*div2D
        }
    };

    AxisymmetricStress::CorrectPlanarStress(
        tau, mu, chi);

    const double hoop =
        AxisymmetricStress::HoopStress(
            mu, a, b, chi);

    const double exact_zz =
        (4.0/3.0)*mu*(a-b);

    const double exact_rr =
        (2.0/3.0)*mu*(b-a);

    const double exact_zr = mu*shear;

    const double trace =
        tau[0][0]+tau[1][1]+hoop;

    const double error = std::max({
        std::abs(tau[0][0]-exact_zz),
        std::abs(tau[1][1]-exact_rr),
        std::abs(hoop-exact_rr),
        std::abs(tau[0][1]-exact_zr),
        std::abs(trace)
    });

    std::cout
        << "[REV28E_STRESS]"
        << " Test=" << name
        << " Radius=" << r
        << " Chi=" << chi
        << " TauZZ=" << tau[0][0]
        << " TauRR=" << tau[1][1]
        << " TauTheta=" << hoop
        << " TauZR=" << tau[0][1]
        << " Trace=" << trace
        << " Error=" << error
        << std::endl;

    if (!std::isfinite(error) ||
        error > 1.0e-12)
    {
        throw std::runtime_error(
            "REV28E stress test FAILED");
    }
}

int main()
{
    std::cout << std::scientific
              << std::setprecision(12);

    const double mu = 1.0e-4;

    Test("Uniform", 0, 0, 0.001, mu);

    Test("Isotropic", 1000, 1000,
         0.001, mu);

    Test("AxialExtension", 1000, 0,
         0.001, mu);

    Test("RadialExpansion", 0, 1000,
         0.001, mu);

    Test("Combined", 1000, 500,
         0.001, mu);

    Test("AxisLimit", 1000, 500,
         0.0, mu);

    Test("Compression", -1000, -500,
         0.001, mu);

    Test("Shear", 0, 0,
         0.001, mu, 2000);

    Test("CombinedShear", 1000, 500,
         0.001, mu, 2000);

    std::cout
        << "REV28E STRESS VALIDATION PASSED"
        << std::endl;

    return 0;
}
