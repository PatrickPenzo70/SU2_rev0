#pragma once

#include "chemical_jacobian.hpp"
#include "vt_jacobian.hpp"
#include "cv_jacobian.hpp"
#include "celec_jacobian.hpp"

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
