#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace RobustChemicalFD {

using State = std::array<double,5>;
using Source = std::array<double,3>;

struct Rates {
    double forward;
    double backward;
};

inline Rates evaluate_rates(
    Mutation::Mixture& mix,
    const State& W)
{
    if (mix.nReactions() != 1)
        throw std::runtime_error(
            "Expected exactly one reaction");

    double rhos[3] = {W[0], W[1], W[2]};
    double T[2] = {W[3], W[4]};

    mix.setState(rhos,T,1);

    double rf[1] = {};
    double rb[1] = {};

    mix.forwardRatesOfProgress(rf);
    mix.backwardRatesOfProgress(rb);

    if (!std::isfinite(rf[0]) ||
        !std::isfinite(rb[0]))
        throw std::runtime_error(
            "Non-finite reaction rate");

    return {rf[0],rb[0]};
}

inline Source evaluate_source(
    Mutation::Mixture& mix,
    const State& W)
{
    double rhos[3] = {W[0],W[1],W[2]};
    double T[2] = {W[3],W[4]};

    mix.setState(rhos,T,1);

    Source omega = {};

    mix.netProductionRates(omega.data());

    return omega;
}

// Temperature derivative:
// separate forward and backward rates.

inline Source derivative_tve(
    Mutation::Mixture& mix,
    const State& W,
    const Source& mw,
    double h)
{
    if (!(h > 0.0 && W[4]-h > 0.0))
        throw std::runtime_error(
            "Invalid Tve perturbation");

    State Wp = W;
    State Wm = W;

    Wp[4] += h;
    Wm[4] -= h;

    const Rates rp = evaluate_rates(mix,Wp);
    const Rates rm = evaluate_rates(mix,Wm);

    const double df =
        (rp.forward-rm.forward)/(2.0*h);

    const double db =
        (rp.backward-rm.backward)/(2.0*h);

    const double dR = df-db;

    evaluate_rates(mix,W);

    return {
        0.0,
        -mw[1]*dR,
        2.0*mw[2]*dR
    };
}

// Third-order forward derivative:
// exact for cubic polynomials
// in exact arithmetic.

inline Source derivative_rhoH(
    Mutation::Mixture& mix,
    const State& W,
    double h)
{
    if (!(h > 0.0))
        throw std::runtime_error(
            "Invalid density perturbation");

    State W1 = W;
    State W2 = W;
    State W3 = W;

    W1[2] += h;
    W2[2] += 2.0*h;
    W3[2] += 3.0*h;

    const Source f0 = evaluate_source(mix,W);
    const Source f1 = evaluate_source(mix,W1);
    const Source f2 = evaluate_source(mix,W2);
    const Source f3 = evaluate_source(mix,W3);

    Source result = {};

    for (int i=0; i<3; ++i) {

        const double d1 = f1[i]-f0[i];
        const double d2 = f2[i]-f0[i];
        const double d3 = f3[i]-f0[i];

        result[i] =
            (18.0*d1-9.0*d2+2.0*d3)
            /(6.0*h);
    }

    evaluate_source(mix,W);

    return result;
}

}
