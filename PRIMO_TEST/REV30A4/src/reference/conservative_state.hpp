#pragma once

#include "thermochemical_jacobian.hpp"
#include "conservative_jacobian.hpp"

namespace ConservativeState {

using Vector7 = std::array<double,7>;

struct Result {

    Vector7 U{};

    ConservativeJacobian::Species etr{};
    ConservativeJacobian::Species eve{};

    ConservativeJacobian::Species cvtr{};
    ConservativeJacobian::Species cvve{};

    ConservativeJacobian::Matrix57 JWU{};

    double rho = 0.0;
    double Ctr = 0.0;
    double Cve = 0.0;
};

inline Result build(
    Mixture& mix,
    const State& W,
    double uz,
    double ur)
{
    set_state(mix,W);

    Result out;

    double energies[6] = {};
    double capacities[6] = {};

    mix.getEnergiesMass(energies);
    mix.getCvsMass(capacities);

    ConservativeJacobian::Species rho{};

    for (int s=0; s<3; ++s) {

        rho[s] = W[s];

        out.U[s] = W[s];

        out.rho += W[s];

        out.eve[s] = energies[3+s];

        out.etr[s] =
            energies[s]-energies[3+s];

        out.cvtr[s] = capacities[s];

        out.cvve[s] = capacities[3+s];

        out.Ctr += W[s]*out.cvtr[s];

        out.Cve += W[s]*out.cvve[s];

        out.U[5] += W[s]*energies[s];

        out.U[6] += W[s]*out.eve[s];
    }

    out.U[3] = out.rho*uz;

    out.U[4] = out.rho*ur;

    out.U[5] +=
        0.5*out.rho*(uz*uz+ur*ur);

    out.JWU =
        ConservativeJacobian::build_transform(
            rho,
            out.etr,
            out.eve,
            out.cvtr,
            out.cvve,
            uz,
            ur
        );

    for (double value : out.U)
        if (!std::isfinite(value))
            throw std::runtime_error(
                "Invalid conservative state"
            );

    return out;
}

}
