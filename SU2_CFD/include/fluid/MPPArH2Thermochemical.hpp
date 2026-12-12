#pragma once

// REV30A1: Analytical neutral Ar-H2-H thermochemistry.
// Derived from the validated REV29R4F3 checkpoint.
// Restricted to the validated neutral reaction mechanism.

#include "mutation++.h"
#include "MillikanWhite.h"
#include "Constants.h"

#include <array>
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace MPPArH2Thermochemical {


// Original file: chemical_jacobian.hpp
using State = std::array<double,5>;
using Source = std::array<double,3>;
using Matrix = std::array<std::array<double,5>,3>;

using Mutation::Mixture;
using Mutation::MixtureOptions;

inline void set_state(Mixture& mix, const State& W)
{
    double rhos[3] = {W[0],W[1],W[2]};
    double T[2] = {W[3],W[4]};

    mix.setState(rhos,T,1);
}

inline Source evaluate(Mixture& mix, const State& W)
{
    set_state(mix,W);

    Source w{};

    mix.netProductionRates(w.data());

    return w;
}



inline Matrix analytical_jacobian(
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


// Original file: vt_jacobian.hpp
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

inline VTResult analytical_vt(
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


// Original file: cv_jacobian.hpp
struct CVResult {

    double source = 0.0;
    double ev = 0.0;
    double cv = 0.0;
    double omegaH2 = 0.0;

    State jac{};
};

inline double vibrational_energy(
    Mixture& mix,
    const State& W)
{
    set_state(mix,W);

    double hv[3] = {};

    mix.speciesHOverRT(
        W[3],W[4],W[3],W[4],W[4],
        nullptr,nullptr,nullptr,
        hv,nullptr,nullptr
    );

    return Mutation::RU*W[3]/
           mix.speciesMw(1)*hv[1];
}

inline double vibrational_cv(
    Mixture& mix,
    const State& W)
{
    set_state(mix,W);

    double cvv[3] = {};

    mix.speciesCvOverR(
        W[3],W[4],W[3],W[4],W[4],
        nullptr,nullptr,nullptr,
        cvv,nullptr
    );

    return Mutation::RU/
           mix.speciesMw(1)*cvv[1];
}

inline CVResult analytical_cv(
    Mixture& mix,
    const State& W,
    const Source& mw)
{
    CVResult out;

    const Source omega =
        evaluate(mix,W);

    const Matrix Jchem =
        analytical_jacobian(mix,W,mw);

    out.ev = vibrational_energy(mix,W);

    out.cv = vibrational_cv(mix,W);

    out.omegaH2 = omega[1];

    out.source =
        out.omegaH2*out.ev;

    for (int j=0; j<5; ++j) {

        out.jac[j] =
            out.ev*Jchem[1][j];
    }

    out.jac[4] +=
        out.omegaH2*out.cv;

    return out;
}


// Original file: celec_jacobian.hpp
struct CElecResult {

    double source = 0.0;
    double ev = 0.0;
    double cv = 0.0;
    double omegaH2 = 0.0;

    State jac{};
};

inline double electronic_energy(
    Mixture& mix,
    const State& W)
{
    set_state(mix,W);

    double hel[3] = {};

    mix.speciesHOverRT(
        W[3],W[4],W[3],W[4],W[4],
        nullptr,nullptr,nullptr,
        nullptr,hel,nullptr
    );

    const double eH2 =
        Mutation::RU*W[3]/
        mix.speciesMw(1)*hel[1];

    const double eH =
        Mutation::RU*W[3]/
        mix.speciesMw(2)*hel[2];

    const double ratio =
        2.0*mix.speciesMw(2)/
        mix.speciesMw(1);

    return eH2-ratio*eH;
}

inline double electronic_cv(
    Mixture& mix,
    const State& W)
{
    set_state(mix,W);

    double cvel[3] = {};

    mix.speciesCvOverR(
        W[3],W[4],W[3],W[4],W[4],
        nullptr,nullptr,nullptr,
        nullptr,cvel
    );

    const double cvH2 =
        Mutation::RU/
        mix.speciesMw(1)*cvel[1];

    const double cvH =
        Mutation::RU/
        mix.speciesMw(2)*cvel[2];

    const double ratio =
        2.0*mix.speciesMw(2)/
        mix.speciesMw(1);

    return cvH2-ratio*cvH;
}

inline CElecResult analytical_celec(
    Mixture& mix,
    const State& W,
    const Source& mw)
{
    CElecResult out;

    const Source omega =
        evaluate(mix,W);

    const Matrix Jchem =
        analytical_jacobian(mix,W,mw);

    out.ev = electronic_energy(mix,W);

    out.cv = electronic_cv(mix,W);

    out.omegaH2 = omega[1];

    out.source =
        out.omegaH2*out.ev;

    for (int j=0; j<5; ++j) {

        out.jac[j] =
            out.ev*Jchem[1][j];
    }

    out.jac[4] +=
        out.omegaH2*out.cv;

    return out;
}


// Original file: thermochemical_jacobian.hpp
// Conservative source vector:
//
// 0 : rho_Ar
// 1 : rho_H2
// 2 : rho_H
// 3 : rho_uz
// 4 : rho_ur
// 5 : rho_E
// 6 : rho_Eve

using Source7 = std::array<double,7>;

using Matrix75 =
    std::array<std::array<double,5>,7>;

struct ThermochemicalResult {

    Source7 source{};

    Matrix75 jac{};

    double omegaVT = 0.0;
    double omegaCV = 0.0;
    double omegaCElec = 0.0;

    State jacVT{};
    State jacCV{};
    State jacCElec{};
};

// ==========================================
// Native Mutation++ source vector
// ==========================================

inline Source7 native_thermochemical_source(
    Mixture& mix,
    const State& W)
{
    set_state(mix,W);

    Source7 S{};

    double omega[3] = {};
    double omegaVE[1] = {};

    mix.netProductionRates(omega);

    mix.energyTransferSource(omegaVE);

    for (int s=0; s<3; ++s)
        S[s] = omega[s];

    S[6] = omegaVE[0];

    return S;
}

// ==========================================
// Analytical thermochemical Jacobian
// ==========================================

inline ThermochemicalResult
analytical_thermochemical_jacobian(
    Mixture& mix,
    const MillikanWhite& mwVT,
    const State& W,
    const Source& mw,
    bool reactive)
{
    if (mix.nSpecies()!=3 ||
        mix.nEnergyEqns()!=2 ||
        mix.hasElectrons() ||
        mix.speciesName(0)!="Ar" ||
        mix.speciesName(1)!="H2" ||
        mix.speciesName(2)!="H")
    {
        throw std::runtime_error(
            "Unsupported thermochemical mixture"
        );
    }

    if (mix.nReactions() !=
        (reactive ? 1 : 0))
    {
        throw std::runtime_error(
            "Inconsistent chemistry mode"
        );
    }

    for (double value : W) {

        if (!(value>0.0) ||
            !std::isfinite(value))
        {
            throw std::runtime_error(
                "Invalid thermochemical state"
            );
        }
    }

    ThermochemicalResult out;

    // --------------------------------------
    // VT contribution: always active
    // --------------------------------------

    const VTResult vt =
        analytical_vt(mix,mwVT,W);

    out.omegaVT = vt.source;

    out.jacVT = vt.jac;

    // --------------------------------------
    // Chemical contributions
    // --------------------------------------

    if (reactive) {

        const Source omega =
            evaluate(mix,W);

        const Matrix Jchem =
            analytical_jacobian(mix,W,mw);

        for (int s=0; s<3; ++s) {

            out.source[s] = omega[s];

            for (int j=0; j<5; ++j)
                out.jac[s][j] = Jchem[s][j];
        }

        const CVResult cv =
            analytical_cv(mix,W,mw);

        const CElecResult ce =
            analytical_celec(mix,W,mw);

        out.omegaCV = cv.source;
        out.omegaCElec = ce.source;

        out.jacCV = cv.jac;
        out.jacCElec = ce.jac;
    }

    // --------------------------------------
    // Total vibronic energy source
    // --------------------------------------

    out.source[6] =
        out.omegaVT
        + out.omegaCV
        + out.omegaCElec;

    for (int j=0; j<5; ++j) {

        out.jac[6][j] =
            out.jacVT[j]
            + out.jacCV[j]
            + out.jacCElec[j];
    }

    // Momentum and total energy rows
    // remain exactly zero.

    for (int i=0; i<7; ++i) {

        if (!std::isfinite(out.source[i]))
            throw std::runtime_error(
                "Non-finite source"
            );

        for (int j=0; j<5; ++j) {

            if (!std::isfinite(out.jac[i][j]))
                throw std::runtime_error(
                    "Non-finite Jacobian"
                );
        }
    }

    set_state(mix,W);

    return out;
}

} // namespace MPPArH2Thermochemical
