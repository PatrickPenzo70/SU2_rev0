#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace ConservativeJacobian {

using Species = std::array<double,3>;

using Matrix57 =
    std::array<std::array<double,7>,5>;

using Matrix75 =
    std::array<std::array<double,5>,7>;

using Matrix77 =
    std::array<std::array<double,7>,7>;

inline Matrix57 build_transform(
    const Species& rho,
    const Species& etr,
    const Species& eve,
    const Species& cvtr,
    const Species& cvve,
    double uz,
    double ur)
{
    double Ctr = 0.0;
    double Cve = 0.0;
    double rhoTotal = 0.0;

    for (int s=0; s<3; ++s) {

        if (!std::isfinite(rho[s]) ||
            !std::isfinite(etr[s]) ||
            !std::isfinite(eve[s]) ||
            !std::isfinite(cvtr[s]) ||
            !std::isfinite(cvve[s]) ||
            rho[s]<0.0)
            throw std::runtime_error(
                "Invalid thermodynamic state");

        rhoTotal += rho[s];

        Ctr += rho[s]*cvtr[s];
        Cve += rho[s]*cvve[s];
    }

    if (!(rhoTotal>0.0) ||
        !std::isfinite(Ctr) ||
        !std::isfinite(Cve) ||
        !(Ctr>0.0) ||
        !(Cve>0.0) ||
        !std::isfinite(uz) ||
        !std::isfinite(ur))
        throw std::runtime_error(
            "Invalid heat capacity or velocity");

    const double kinetic =
        0.5*(uz*uz+ur*ur);

    Matrix57 J{};

    for (int s=0; s<3; ++s) {

        J[s][s] = 1.0;

        J[3][s] =
            (kinetic-etr[s])/Ctr;

        J[4][s] =
            -eve[s]/Cve;
    }

    J[3][3] = -uz/Ctr;
    J[3][4] = -ur/Ctr;

    J[3][5] = 1.0/Ctr;
    J[3][6] = -1.0/Ctr;

    J[4][6] = 1.0/Cve;

    for (const auto& row : J)
        for (double value : row)
            if (!std::isfinite(value))
                throw std::runtime_error(
                    "Non-finite transformation");

    return J;
}

inline Matrix77 multiply(
    const Matrix75& JSW,
    const Matrix57& JWU)
{
    Matrix77 JSU{};

    for (int i=0; i<7; ++i) {

        for (int j=0; j<7; ++j) {

            for (int k=0; k<5; ++k) {

                JSU[i][j] +=
                    JSW[i][k]*JWU[k][j];
            }

            if (!std::isfinite(JSU[i][j]))
                throw std::runtime_error(
                    "Non-finite conservative Jacobian");
        }
    }

    return JSU;
}

}
