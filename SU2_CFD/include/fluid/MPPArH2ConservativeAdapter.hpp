#pragma once

#include "MPPArH2Thermochemical.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace MPPArH2ConservativeAdapter {

using Matrix75 =
    MPPArH2Thermochemical::Matrix75;

template<std::size_t N>
using MatrixNN =
    std::array<std::array<double,N>,N>;

template<std::size_t N>
struct Result {

    MatrixNN<N> chemistry{};
    MatrixNN<N> energyVE{};
    MatrixNN<N> combined{};
};

template<std::size_t N>
inline Result<N> transform(
    const Matrix75& JSW,
    const std::array<double,N>& dTdU,
    const std::array<double,N>& dTvedU,
    bool reactive)
{
    static_assert(
        N == 7 || N == 8,
        "Expected neutral Ar-H2-H in 2D or 3D"
    );

    Result<N> out{};

    constexpr std::size_t iVE = N-1;

    for (std::size_t j=0; j<N; ++j) {

        if (!std::isfinite(dTdU[j]) ||
            !std::isfinite(dTvedU[j])) {

            throw std::runtime_error(
                "Non-finite thermodynamic derivative"
            );
        }

        auto chain_rule =
            [&](std::size_t row) {

                double value =
                    JSW[row][3]*dTdU[j]
                    + JSW[row][4]*dTvedU[j];

                if (j < 3)
                    value += JSW[row][j];

                if (!std::isfinite(value))
                    throw std::runtime_error(
                        "Non-finite conservative Jacobian"
                    );

                return value;
            };

        // Chemical species rows only.
        if (reactive) {

            for (std::size_t s=0; s<3; ++s) {

                out.chemistry[s][j] =
                    chain_rule(s);
            }
        }

        // VE source row only.
        // Row 6 is the VE row of the validated kernel.
        out.energyVE[iVE][j] =
            chain_rule(6);

        for (std::size_t i=0; i<N; ++i) {

            out.combined[i][j] =
                out.chemistry[i][j]
                + out.energyVE[i][j];
        }
    }

    return out;
}

} // namespace MPPArH2ConservativeAdapter
