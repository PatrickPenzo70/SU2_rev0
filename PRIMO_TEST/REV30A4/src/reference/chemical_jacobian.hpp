#pragma once

#include "Mixture.h"
#include "MixtureOptions.h"
#include "Constants.h"
#include "robust_chemical_fd.hpp"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>

using State = std::array<double,5>;
using Source = std::array<double,3>;
using Matrix = std::array<std::array<double,5>,3>;

using Mutation::Mixture;
using Mutation::MixtureOptions;

void set_state(Mixture& mix, const State& W)
{
    double rhos[3] = {W[0],W[1],W[2]};
    double T[2] = {W[3],W[4]};

    mix.setState(rhos,T,1);
}

Source evaluate(Mixture& mix, const State& W)
{
    set_state(mix,W);

    Source w{};

    mix.netProductionRates(w.data());

    return w;
}

double rel_error(double a, double b)
{
    if (!std::isfinite(a) || !std::isfinite(b))
        return std::numeric_limits<double>::infinity();

    return std::abs(a-b) /
        std::max({
            std::abs(a),
            std::abs(b),
            1.0e-280
        });
}

Matrix analytical_jacobian(
    Mixture& mix,
    const State& W,
    const Source& mw)
{
    set_state(mix,W);

    const double Th = W[3];
    const double Tv = W[4];
    const double Tp = std::sqrt(Th*Tv);

    const double A = 4.50e12;
    const double n = -1.0;
    const double Ta = 52500.0;

    double C[3];

    for (int s=0; s<3; ++s)
        C[s] = W[s]/mw[s];

    const double CM = C[0]+C[1]+C[2];

    const double kf =
        A*std::pow(Tp,n)*std::exp(-Ta/Tp);

    double g[3] = {};
    double h[3] = {};

    mix.speciesGOverRT(
        Th,Mutation::ONEATM,g
    );

    mix.speciesHOverRT(Th,h);

    const double delta_g =
        2.0*g[2]-g[1];

    const double lnKc =
        -delta_g +
        std::log(
            Mutation::ONEATM /
            (Mutation::RU*Th)
        );

    const double kb =
        std::exp(
            std::log(A)
            + n*std::log(Th)
            - Ta/Th
            - lnKc
        );

    const double delta_H_R =
        Th*(2.0*h[2]-h[1]);

    const double dkf_dTh =
        kf/(2.0*Th)*(n+Ta/Tp);

    const double dkf_dTv =
        kf/(2.0*Tv)*(n+Ta/Tp);

    const double dkb_dTh =
        kb*((n+1.0)/Th
        +(Ta-delta_H_R)/(Th*Th));

    const double B =
        kf*C[1]-kb*C[2]*C[2];

    State dR{};

    dR[0] = B/mw[0];

    dR[1] =
        (B+CM*kf)/mw[1];

    dR[2] =
        (B-2.0*CM*kb*C[2])/mw[2];

    dR[3] =
        CM*(C[1]*dkf_dTh
        -C[2]*C[2]*dkb_dTh);

    dR[4] =
        CM*C[1]*dkf_dTv;

    Matrix J{};

    for (int j=0; j<5; ++j) {

        J[0][j] = 0.0;

        J[1][j] =
            -mw[1]*dR[j];

        J[2][j] =
            2.0*mw[2]*dR[j];
    }

    return J;
}

