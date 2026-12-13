#pragma once

#include "chemical_jacobian.hpp"

struct CElecResult {

    double source = 0.0;
    double ev = 0.0;
    double cv = 0.0;
    double omegaH2 = 0.0;

    State jac{};
};

double electronic_energy(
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

double electronic_cv(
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

CElecResult analytical_celec(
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
