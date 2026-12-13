#pragma once

#include "chemical_jacobian.hpp"
#include "MillikanWhite.h"

using Mutation::Transfer::MillikanWhite;

struct VTResult {
    double source = 0.0;
    double tau = 0.0;
    double deltaEv = 0.0;
    double cvT = 0.0;
    double cvTv = 0.0;

    std::array<double,3> tauMW{};
    std::array<double,3> tauPark{};
    std::array<double,3> tauPair{};
    std::array<double,3> dtauPair_dT{};

    State jac{};
};

VTResult analytical_vt(
    Mixture& mix,
    const MillikanWhite& mw,
    const State& W)
{
    set_state(mix,W);

    const double Ru = Mutation::RU;
    const double kb = Mutation::KB;
    const double Na = Mutation::NA;
    const double pi = Mutation::PI;
    const double Patm = Mutation::ONEATM;

    const int m = 1;

    const double T = W[3];
    const double Tv = W[4];
    const double P = mix.P();
    const double Mm = mix.speciesMw(m);

    VTResult out;

    double C = 0.0;
    double D = 0.0;
    double S = 0.0;

    double Cj[3] = {};
    double Mj[3] = {};

    const double omega = mw[0].omega();

    const double sigma =
        T > 20000.0
        ? omega*6.25
        : omega*2.5e9/(T*T);

    for (int j=0; j<3; ++j) {

        Mj[j] = mix.speciesMw(j);
        Cj[j] = W[j]/Mj[j];

        const double a = mw[0][j].a();
        const double b = mw[0][j].b();
        const double mu = mw[0][j].mu();

        out.tauMW[j] =
            Patm/P *
            std::exp(
                a*(std::pow(T,-1.0/3.0)-b)
                -18.421
            );

        out.tauPark[j] =
            std::sqrt(pi*kb/(8.0*Na)) *
            std::sqrt(mu*T)/(sigma*P);

        out.tauPair[j] =
            out.tauMW[j]+out.tauPark[j];

        const double dMW =
            -out.tauMW[j] *
            (
                a/(3.0*std::pow(T,4.0/3.0))
                +1.0/T
            );

        const double dPark =
            T > 20000.0
            ? -0.5*out.tauPark[j]/T
            :  1.5*out.tauPark[j]/T;

        out.dtauPair_dT[j] = dMW+dPark;

        C += Cj[j];

        D += Cj[j]/out.tauPair[j];

        S += Cj[j]*out.dtauPair_dT[j] /
            (out.tauPair[j]*out.tauPair[j]);
    }

    out.tau = C/D;

    if (!(out.tau>0.0) ||
        !std::isfinite(out.tau))
    {
        throw std::runtime_error(
            "Invalid relaxation time"
        );
    }

    // Vibrational energy at T and Tv.

    double hv_eq[3] = {};
    double hv_ne[3] = {};

    mix.speciesHOverRT(
        T,T,T,T,T,
        nullptr,nullptr,nullptr,
        hv_eq,nullptr,nullptr
    );

    mix.speciesHOverRT(
        T,Tv,T,Tv,Tv,
        nullptr,nullptr,nullptr,
        hv_ne,nullptr,nullptr
    );

    out.deltaEv =
        Ru*T/Mm*(hv_eq[m]-hv_ne[m]);

    // Vibrational heat capacities.

    double cv_eq[3] = {};
    double cv_ne[3] = {};

    mix.speciesCvOverR(
        T,T,T,T,T,
        nullptr,nullptr,nullptr,
        cv_eq,nullptr
    );

    mix.speciesCvOverR(
        T,Tv,T,Tv,Tv,
        nullptr,nullptr,nullptr,
        cv_ne,nullptr
    );

    out.cvT = Ru/Mm*cv_eq[m];
    out.cvTv = Ru/Mm*cv_ne[m];

    out.source =
        W[m]*out.deltaEv/out.tau;

    // Density derivatives.

    for (int s=0; s<3; ++s) {

        const double direct =
            s==m
            ? out.deltaEv/out.tau
            : 0.0;

        const double indirect =
            W[m]*out.deltaEv /
            (Mj[s]*C*out.tauPair[s]);

        out.jac[s] = direct+indirect;
    }

    // Translational temperature derivative.

    out.jac[3] =
        W[m]*out.cvT/out.tau
        -W[m]*out.deltaEv*S/C;

    // Vibrational temperature derivative.

    out.jac[4] =
        -W[m]*out.cvTv/out.tau;

    return out;
}
