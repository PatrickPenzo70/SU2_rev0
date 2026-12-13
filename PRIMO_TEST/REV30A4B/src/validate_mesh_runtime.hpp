#pragma once

#include "../../REV30A4/src/reference/conservative_state.hpp"
#include <set>

#include <array>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace REV30A4MeshRuntime {

using Matrix77 =
    std::array<std::array<su2double,7>,7>;

struct MeshState {
    unsigned long pointID;
    double z;
    double r;
    State W;
    std::array<double,2> velocity;
    std::array<double,7> U;
};

inline void Validate(
    CNEMOGas& model,
    bool reactive,
    const char* outputFile,
    const std::vector<MeshState>& states)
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

    constexpr double sentinel = -123456789.125;
    constexpr double tolerance = 1e-9;

    const double nan =
        std::numeric_limits<double>::quiet_NaN();

    unsigned long cases = 0;
    unsigned long reconstructionChecks = 0;
    unsigned long reconstructionFailures = 0;
    double maxReconstructionError = 0.0;
    std::set<unsigned long> uniqueIDs;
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

    csv << "Case,PointID,z,r,Mode,Ttr,Tve,Alpha,Uz,Ur,"
        << "Type,Row,Column,Reference,Runtime,"
        << "Error,Status\n";

    for (const auto& state : states) {

        ++cases;

        if (!uniqueIDs.insert(state.pointID).second)
            throw std::runtime_error(
                "Duplicate mesh PointID");

        const State& W = state.W;
        const auto& vel = state.velocity;

        for (double value : W) {
            if (!std::isfinite(value) || value <= 0.0)
                throw std::runtime_error(
                    "Invalid mesh primitive state");
        }

        for (double value : vel) {
            if (!std::isfinite(value))
                throw std::runtime_error(
                    "Invalid mesh velocity");
        }

        const double alpha =
            W[2]/(W[1]+W[2]);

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
                << state.pointID << ","
                << state.z << ","
                << state.r << ","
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

        // Conservative reconstruction check.

        const double rhoTotal = W[0]+W[1]+W[2];

        const double kinetic =
            0.5*rhoTotal*
            (vel[0]*vel[0]+vel[1]*vel[1]);

        for (int j=0;j<7;++j) {

            ++reconstructionChecks;

            double scale = std::max({
                std::abs(base.U[j]),
                std::abs(state.U[j]),
                1e-280
            });

            if (j==5) {
                scale = std::max({
                    scale,
                    std::abs(base.U[6]),
                    std::abs(kinetic),
                    std::abs(base.Ctr*W[3])
                });
            }

            const double error =
                std::abs(base.U[j]-state.U[j])/scale;

            const bool passU =
                std::isfinite(base.U[j]) &&
                std::isfinite(state.U[j]) &&
                std::isfinite(error) &&
                error <= 1e-8;

            if (!passU)
                ++reconstructionFailures;

            if (std::isfinite(error))
                maxReconstructionError =
                    std::max(maxReconstructionError,error);
            else
                maxReconstructionError =
                    std::numeric_limits<double>::infinity();

            csv << cases << ","
                << state.pointID << ","
                << state.z << ","
                << state.r << ","
                << (reactive?"REACTIVE":"FROZEN")
                << "," << W[3]
                << "," << W[4]
                << "," << alpha
                << "," << vel[0]
                << "," << vel[1]
                << ",ConservativeState,"
                << j << ",-1,"
                << base.U[j] << ","
                << state.U[j] << ","
                << error << ","
                << (passU?"PASS":"FAIL")
                << "\n";
        }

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

    if (!csv)
        throw std::runtime_error(
            "Mesh validation CSV write failure");

    const bool pass =
        cases==15878 &&
        cases==states.size() &&
        uniqueIDs.size()==cases &&
        jacChecks==49*cases &&
        sourceChecks==7*cases &&
        sentinelChecks==70*cases &&
        thermoChecks==21*cases &&
        reconstructionChecks==7*cases &&
        reconstructionFailures==0 &&
        failures==0 &&
        sentinelFailures==0 &&
        massFailures==0 &&
        zeroFailures==0;

    std::cout
        << std::setprecision(17)
        << "[REV30A4B_MESH_SUMMARY]"
        << " Mode="
        << (reactive?"REACTIVE":"FROZEN")
        << " Cases=" << cases
        << " UniquePoints=" << uniqueIDs.size()
        << " ReconstructionChecks="
        << reconstructionChecks
        << " ReconstructionFailures="
        << reconstructionFailures
        << " MaxReconstructionError="
        << maxReconstructionError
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
            "REV30A4B mesh runtime validation failed");
}

} // namespace REV30A4MeshRuntime
