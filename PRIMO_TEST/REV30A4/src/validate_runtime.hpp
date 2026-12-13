#pragma once

#include "reference/conservative_state.hpp"

#include <array>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace REV30A4Runtime {

using Matrix77 =
    std::array<std::array<su2double,7>,7>;

inline void Validate(
    CNEMOGas& model,
    bool reactive,
    const char* outputFile)
{
    Mutation::MixtureOptions opt(
        "ArH2_87_13_rev29r2");

    opt.setStateModel("ChemNonEqTTv");

    if (!reactive)
        opt.setMechanism("none");

    Mutation::Mixture ref(opt);

    Mutation::Transfer::MillikanWhite mwVT(ref);

    const Source mw = {
        ref.speciesMw(0),
        ref.speciesMw(1),
        ref.speciesMw(2)
    };

    const double temperatures[10][2] = {
        {300,300},
        {1000,1000},
        {3000,3000},
        {5000,5000},
        {8000,8000},
        {10000,10000},
        {12000,12000},
        {10000,3000},
        {3000,10000},
        {12000,6000}
    };

    const double alphas[5] = {
        1e-10,1e-3,0.1,0.5,0.99
    };

    const double velocities[4][2] = {
        {0,0},
        {10,2},
        {300,20},
        {1500,-100}
    };

    constexpr double rho = 0.1;
    constexpr double YAr = 0.990008320946;
    constexpr double YHt = 1.0-YAr;

    constexpr double sentinel = -123456789.125;
    constexpr double tolerance = 1e-9;

    const double nan =
        std::numeric_limits<double>::quiet_NaN();

    unsigned long cases = 0;
    unsigned long jacChecks = 0;
    unsigned long sourceChecks = 0;
    unsigned long sentinelChecks = 0;
    unsigned long thermoChecks = 0;

    unsigned long failures = 0;
    unsigned long sentinelFailures = 0;
    unsigned long massFailures = 0;
    unsigned long zeroFailures = 0;

    double maxError = 0.0;

    std::ofstream csv(outputFile);

    if (!csv)
        throw std::runtime_error(
            "Cannot open REV30A4 output");

    csv << std::setprecision(17);

    csv << "Case,Mode,Ttr,Tve,Alpha,Uz,Ur,"
        << "Type,Row,Column,Reference,Runtime,"
        << "Error,Status\n";

    for (const auto& temp : temperatures)
    for (double alpha : alphas)
    for (const auto& vel : velocities) {

        ++cases;

        const State W = {
            rho*YAr,
            rho*YHt*(1.0-alpha),
            rho*YHt*alpha,
            temp[0],
            temp[1]
        };

        const auto base =
            ConservativeState::build(
                ref,W,vel[0],vel[1]);

        const auto thermo =
            analytical_thermochemical_jacobian(
                ref,mwVT,W,mw,reactive);

        const auto Jref =
            ConservativeJacobian::multiply(
                thermo.jac,base.JWU);

        const auto Sref =
            native_thermochemical_source(ref,W);

        std::vector<su2double> rhos = {
            W[0],W[1],W[2]
        };

        std::array<su2double,7> V = {
            W[0],W[1],W[2],
            W[3],W[4],
            vel[0],vel[1]
        };

        model.SetTDStateRhosTTv(
            rhos,W[3],W[4]);

        const auto eve =
            model.ComputeSpeciesEve(W[4]);

        const auto cvve =
            model.ComputeSpeciesCvVibEle(W[4]);

        std::array<su2double,7> dp;
        std::array<su2double,7> dT;
        std::array<su2double,7> dTv;

        dp.fill(nan);
        dT.fill(nan);
        dTv.fill(nan);

        model.ComputeThermoDerivatives(
            V.data(),
            eve,
            dp.data(),
            dT.data(),
            dTv.data());

        Matrix77 JC{};
        Matrix77 JV{};

        std::array<su2double*,7> pc{};
        std::array<su2double*,7> pv{};

        for (int i=0;i<7;++i) {

            JC[i].fill(sentinel);
            JV[i].fill(sentinel);

            pc[i] = JC[i].data();
            pv[i] = JV[i].data();
        }

        model.SetTDStateRhosTTv(
            rhos,W[3],W[4]);

        const auto omega =
            model.ComputeNetProductionRates(
                true,
                V.data(),
                eve.data(),
                cvve.data(),
                dT.data(),
                dTv.data(),
                pc.data());

        std::array<double,7> S{};

        for (int s=0;s<3;++s)
            S[s] = omega[s];

        model.SetTDStateRhosTTv(
            rhos,W[3],W[4]);

        S[6] = model.ComputeEveSourceTerm();

        model.GetEveSourceTermJacobian(
            V.data(),
            eve.data(),
            cvve.data(),
            dT.data(),
            dTv.data(),
            pv.data());

        auto check =
            [&](const char* type,
                int i,int j,
                double expected,
                double actual,
                double scale)
        {
            double error =
                std::numeric_limits<double>::infinity();

            if (std::isfinite(expected) &&
                std::isfinite(actual)) {

                error =
                    std::abs(actual-expected) /
                    std::max(scale,1e-280);
            }

            const bool pass =
                std::isfinite(error) &&
                error <= tolerance;

            if (!pass)
                ++failures;

            maxError =
                std::max(maxError,error);

            csv << cases << ","
                << (reactive?"REACTIVE":"FROZEN")
                << "," << W[3]
                << "," << W[4]
                << "," << alpha
                << "," << vel[0]
                << "," << vel[1]
                << "," << type
                << "," << i
                << "," << j
                << "," << expected
                << "," << actual
                << "," << error
                << "," << (pass?"PASS":"FAIL")
                << "\n";
        };

        for (int j=0;j<7;++j) {

            ++thermoChecks;

            check("dT",3,j,
                base.JWU[3][j],dT[j],
                std::max(
                    std::abs(base.JWU[3][j]),
                    std::abs(double(dT[j]))));

            ++thermoChecks;

            check("dTv",4,j,
                base.JWU[4][j],dTv[j],
                std::max(
                    std::abs(base.JWU[4][j]),
                    std::abs(double(dTv[j]))));

            ++thermoChecks;

            // REV30A4A3C3:
            // Reference the SU2 pressure EOS.
            // Mutation++ thermochemical constants
            // remain unchanged.
            constexpr double R_pressure =
                UNIVERSAL_GAS_CONSTANT;

            double pref = 0.0;

            for (int s=0;s<3;++s)
                pref += W[s] *
                    R_pressure/mw[s];

            pref *= base.JWU[3][j];

            if (j<3)
                pref += R_pressure/mw[j]*W[3];

            check("dp",-1,j,pref,dp[j],
                std::max(
                    std::abs(pref),
                    std::abs(double(dp[j]))));
        }

        Matrix77 J{};

        for (int i=0;i<7;++i)
        for (int j=0;j<7;++j) {

            if (i>=3) {

                ++sentinelChecks;

                if (JC[i][j]!=sentinel)
                    ++sentinelFailures;
            }

            if (i!=6) {

                ++sentinelChecks;

                if (JV[i][j]!=sentinel)
                    ++sentinelFailures;
            }

            if (i<3)
                J[i][j] = JC[i][j];

            if (i==6)
                J[i][j] = JV[i][j];

            double scale =
                std::max(
                    std::abs(Jref[i][j]),
                    std::abs(double(J[i][j])));

            for (int k=0;k<5;++k)
                scale = std::max(
                    scale,
                    std::abs(
                        thermo.jac[i][k] *
                        base.JWU[k][j]));

            ++jacChecks;

            check("Jacobian",i,j,
                Jref[i][j],J[i][j],scale);

            const bool structuralZero =
                i==0 ||
                (i>=3 && i<=5) ||
                (!reactive && i<3);

            if (structuralZero &&
                J[i][j]!=0.0)
                ++zeroFailures;
        }

        for (int i=0;i<7;++i) {

            ++sourceChecks;

            double scale =
                std::max(
                    std::abs(Sref[i]),
                    std::abs(S[i]));

            if (i==6) {

                scale = std::max(
                    scale,std::abs(thermo.omegaVT));

                scale = std::max(
                    scale,std::abs(thermo.omegaCV));

                scale = std::max(
                    scale,std::abs(thermo.omegaCElec));
            }

            check("Source",i,-1,
                Sref[i],S[i],scale);
        }

        const double massScale =
            std::max({
                std::abs(S[0]),
                std::abs(S[1]),
                std::abs(S[2]),
                1e-280
            });

        if (std::abs(S[0]+S[1]+S[2]) >
            1e-12*massScale)
            ++massFailures;

        for (int j=0;j<7;++j) {

            const double scale =
                std::max({
                    std::abs(double(J[0][j])),
                    std::abs(double(J[1][j])),
                    std::abs(double(J[2][j])),
                    1e-280
                });

            if (std::abs(
                J[0][j]+J[1][j]+J[2][j])
                > 1e-12*scale)
                ++massFailures;
        }
    }

    csv.close();

    const bool pass =
        cases==200 &&
        jacChecks==9800 &&
        sourceChecks==1400 &&
        sentinelChecks==14000 &&
        thermoChecks==4200 &&
        failures==0 &&
        sentinelFailures==0 &&
        massFailures==0 &&
        zeroFailures==0;

    std::cout
        << std::setprecision(17)
        << "[REV30A4_RUNTIME_SUMMARY]"
        << " Mode="
        << (reactive?"REACTIVE":"FROZEN")
        << " Cases=" << cases
        << " JacobianChecks=" << jacChecks
        << " SourceChecks=" << sourceChecks
        << " ThermoChecks=" << thermoChecks
        << " SentinelChecks=" << sentinelChecks
        << " Failures=" << failures
        << " SentinelFailures=" << sentinelFailures
        << " MassFailures=" << massFailures
        << " ZeroFailures=" << zeroFailures
        << " MaxError=" << maxError
        << " Status=" << (pass?"PASS":"FAIL")
        << std::endl;

    if (!pass)
        throw std::runtime_error(
            "REV30A4 runtime validation failed");
}

} // namespace REV30A4Runtime
