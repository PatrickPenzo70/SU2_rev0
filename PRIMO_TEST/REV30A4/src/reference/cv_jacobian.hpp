#pragma once

#include "chemical_jacobian.hpp"

struct CVResult {

    double source = 0.0;
    double ev = 0.0;
    double cv = 0.0;
    double omegaH2 = 0.0;

    State jac{};
};

double vibrational_energy(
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

double vibrational_cv(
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

CVResult analytical_cv(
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
