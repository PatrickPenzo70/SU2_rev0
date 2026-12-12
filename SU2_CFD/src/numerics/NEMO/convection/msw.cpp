
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <sstream>
#include <fstream>
#include <set>
#ifdef _OPENMP
#include <omp.h>
#endif
/*--- REV29D3B5C1A: optional benchmark mode ---*/

namespace {

bool REV29BenchmarkMode() {
    static const bool enabled = []() {
        const char* value =
            std::getenv("SU2_BENCHMARK_MODE");

        return value &&
               value[0] == '1' &&
               value[1] == '\0';
    }();

    return enabled;
}

} // namespace

#include <string>
#include <iostream>
/*!
 * \file msw.cpp
 * \brief Implementations of the modified Steger-Warming scheme.
 * \author ADL Stanford, S.R. Copeland, W. Maier, C. Garbacz
 * \version 8.5.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
 *
 * SU2 is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * SU2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with SU2. If not, see <http://www.gnu.org/licenses/>.
 */

#include "../../../../include/numerics/NEMO/convection/msw.hpp"
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CUpwMSW_NEMO::CUpwMSW_NEMO(unsigned short val_nDim, unsigned short val_nVar,
                           unsigned short val_nPrimVar, unsigned short val_nPrimVarGrad,
                           CConfig *config) :
  CNEMONumerics(val_nDim, val_nVar, val_nPrimVar, val_nPrimVarGrad, config),
  alpha(config->GetMSW_Alpha()) {

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  /*--- REV29D3D2A: optional diagnostic model ---*/

  const char* compare_env =
      std::getenv("SU2_REV29D3D2_COMPARE");

  if (compare_env &&
      std::string(compare_env) == "1") {

    bool serial_ok = (SU2_MPI::GetSize() == 1);

#ifdef _OPENMP
    serial_ok = serial_ok && (omp_get_max_threads() == 1);
#endif

    if (!serial_ok ||
        nDim != 2 ||
        nSpecies != 3 ||
        nVar != 7 ||
        ionization ||
        nEl != 0 ||
        config->GetKind_FluidModel() != MUTATIONPP ||
        config->GetKind_TimeIntScheme_Flow()
            != RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV29D3D2A diagnostic configuration.",
          CURRENT_FUNCTION);
    }

    rev29_compare_model.reset(
        new CMutationTCLib(config, nDim));

    rev29_jp.resize(nVar, 0.0);
    rev29_jt.resize(nVar, 0.0);
    rev29_jtv.resize(nVar, 0.0);

    rev29_max_abs.resize(nVar, 0.0);

    std::cout
        << "[REV29D3D2A_INIT]"
        << " Instance=" << this
        << " nVar=" << nVar
        << " nSpecies=" << nSpecies
        << " nDim=" << nDim
        << std::endl;
  }

#endif

  /*--- Allocate arrays ---*/
  Diff_U   = new su2double [nVar];
  Fc_i     = new su2double [nVar];
  Fc_j     = new su2double [nVar];
  Lambda_i = new su2double [nVar];
  Lambda_j = new su2double [nVar];

  rhos_i   = new su2double [nSpecies];
  rhos_j   = new su2double [nSpecies];
  rhosst_i = new su2double [nSpecies];
  rhosst_j = new su2double [nSpecies];
  ust_i    = new su2double [nDim];
  ust_j    = new su2double [nDim];
  Vst_i    = new su2double [nPrimVar];
  Vst_j    = new su2double [nPrimVar];
  Ust_i    = new su2double [nVar];
  Ust_j    = new su2double [nVar];
  dPdUst_i = new su2double [nVar];
  dPdUst_j = new su2double [nVar];

  /*--- REV29D3D2B: temperature derivative storage ---*/

  dTdUst_i.resize(nVar, 0.0);
  dTdUst_j.resize(nVar, 0.0);

  dTvedUst_i.resize(nVar, 0.0);
  dTvedUst_j.resize(nVar, 0.0);

  P_Tensor    = new su2double* [nVar];
  invP_Tensor = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    P_Tensor[iVar]    = new su2double [nVar];
    invP_Tensor[iVar] = new su2double [nVar];
  }

  Flux   = new su2double[nVar];
  Jacobian_i = new su2double* [nVar];
  Jacobian_j = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    Jacobian_i[iVar] = new su2double [nVar];
    Jacobian_j[iVar] = new su2double [nVar];
  }
}

CUpwMSW_NEMO::~CUpwMSW_NEMO() {

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  if (rev29_compare_model) {

    const bool accounting_ok =
        rev29_reconstructed + rev29_skipped
            == 2 * rev29_calls &&
        rev29_compared == rev29_reconstructed &&
        rev29_checks == rev29_compared * nVar;

    const bool passed =
        rev29_calls > 0 &&
        accounting_ok &&
        rev29_skipped == 0 &&
        rev29_nonfinite == 0 &&
        rev29_failed == 0;

    const double coverage =
        rev29_reconstructed > 0
        ? 100.0 * rev29_compared / rev29_reconstructed
        : 0.0;

    std::ostringstream report;

    report << std::setprecision(16)
        << "[REV29D3D2A_SUMMARY]"
        << " Instance=" << this
        << " Calls=" << rev29_calls
        << " ReconstructedStates=" << rev29_reconstructed
        << " SkippedStates=" << rev29_skipped
        << " ComparedStates=" << rev29_compared
        << " DerivativeChecks=" << rev29_checks
        << " NonFiniteDerivatives=" << rev29_nonfinite
        << " FailedComparisons=" << rev29_failed
        << " MaxNormalizedError=" << rev29_max_normalized
        << " CoveragePercent=" << coverage
        << " AccountingOK=" << accounting_ok
        << " Status="
        << (rev29_calls == 0
            ? "NO_CALLS"
            : (passed ? "PASS" : "FAIL"));

    std::cout << report.str() << std::endl;

    for (unsigned short k = 0; k < nVar; ++k) {

      std::ostringstream detail;

      detail << std::setprecision(16)
          << "[REV29D3D2A_MAXABS]"
          << " Instance=" << this
          << " Variable=" << k
          << " Error=" << rev29_max_abs[k];

      std::cout << detail.str() << std::endl;
    }
  }

#endif


  delete [] Diff_U;
  delete [] Fc_i;
  delete [] Fc_j;
  delete [] Lambda_i;
  delete [] Lambda_j;

  delete [] rhos_i;
  delete [] rhos_j;
  delete [] rhosst_i;
  delete [] rhosst_j;
  delete [] ust_i;
  delete [] ust_j;
  delete [] Ust_i;
  delete [] Vst_i;
  delete [] Ust_j;
  delete [] Vst_j;
  delete [] dPdUst_i;
  delete [] dPdUst_j;

  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete [] P_Tensor[iVar];
    delete [] invP_Tensor[iVar];
  }
  delete [] P_Tensor;
  delete [] invP_Tensor;
  delete [] Flux;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    delete [] Jacobian_i[iVar];
    delete [] Jacobian_j[iVar];
  }
  delete [] Jacobian_i;
  delete [] Jacobian_j;
}


#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

void CUpwMSW_NEMO::ComparePressureJacobian_REV29D3D2A(
    const su2double* V,
    const su2double* old_jp,
    bool reconstructed) {

  if (!rev29_compare_model)
    return;

  if (!reconstructed) {
    ++rev29_skipped;
    return;
  }

  ++rev29_reconstructed;

  rev29_compare_model->ComputeThermoDerivatives_MPP_Neutral(
      V,
      rev29_jp.data(),
      rev29_jt.data(),
      rev29_jtv.data());

  ++rev29_compared;

  const su2double rtol = 1.0e-9;

  /* Absolute tolerances in the SI units of each derivative. */

  for (unsigned short k = 0; k < nVar; ++k) {

    ++rev29_checks;

    const bool finite_old = std::isfinite(old_jp[k]);
    const bool finite_p   = std::isfinite(rev29_jp[k]);
    const bool finite_t   = std::isfinite(rev29_jt[k]);
    const bool finite_tv  = std::isfinite(rev29_jtv[k]);

    rev29_nonfinite += !finite_old;
    rev29_nonfinite += !finite_p;
    rev29_nonfinite += !finite_t;
    rev29_nonfinite += !finite_tv;

    if (!finite_old || !finite_p ||
        !finite_t || !finite_tv) {

      ++rev29_failed;
      continue;
    }

    const su2double atol =
        (k < nSpecies) ? 1.0e-8 : 1.0e-12;

    const su2double abs_error =
        std::abs(rev29_jp[k] - old_jp[k]);

    const su2double scale =
        atol + rtol *
        std::max(std::abs(rev29_jp[k]),
                 std::abs(old_jp[k]));

    const su2double normalized =
        abs_error / scale;

    rev29_max_abs[k] =
        std::max(rev29_max_abs[k], abs_error);

    rev29_max_normalized =
        std::max(rev29_max_normalized, normalized);

    if (normalized > 1.0) {

      ++rev29_failed;

      if (rev29_failed <= 20) {

        std::ostringstream report;

        report << std::setprecision(16)
            << "[REV29D3D2A_FAIL]"
            << " Instance=" << this
            << " Variable=" << k
            << " Th=" << V[T_INDEX]
            << " Tve=" << V[TVE_INDEX]
            << " OLD=" << old_jp[k]
            << " NEW=" << rev29_jp[k]
            << " AbsError=" << abs_error
            << " Normalized=" << normalized;

        std::cout << report.str() << std::endl;
      }
    }
  }
}

#endif

CNumerics::ResidualType<> CUpwMSW_NEMO::ComputeResidual(const CConfig *config) {


#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  /*--- REV29D3D4B: independent physical flux Jacobian ---*/

  const char* fd_env =
      std::getenv("SU2_REV29D3D4_FD");

  static bool fd_done = false;

  if (fd_env &&
      std::string(fd_env) == "1" &&
      !fd_done) {

    bool serial_ok = (SU2_MPI::GetSize() == 1);

#ifdef _OPENMP
    serial_ok = serial_ok &&
                (omp_get_max_threads() == 1);
#endif

    if (!serial_ok ||
        nDim != 2 ||
        nSpecies != 3 ||
        nVar != 7 ||
        ionization ||
        nEl != 0 ||
        config->GetKind_FluidModel() != MUTATIONPP ||
        config->GetKind_TimeIntScheme_Flow()
            != RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV29D3D4B configuration.",
          CURRENT_FUNCTION);
    }

    fd_done = true;

    CMutationTCLib test(config, nDim);

    const su2double states[8][2] = {
        {300.0,     300.0},
        {1000.0,   1000.0},
        {3000.0,   3000.0},
        {5000.0,   7000.0},
        {8000.0,  10000.0},
        {12000.0, 15000.0},
        {8000.0,   3000.0},
        {12000.0,  6000.0}
    };

    const su2double normals[3][2] = {
        {1.0, 0.0},
        {0.0, 1.0},
        {0.6, 0.8}
    };

    const su2double factors[8] = {
        5.0e-1,
        2.0e-1,
        1.0e-1,
        5.0e-2,
        1.0e-2,
        1.0e-3,
        1.0e-4,
        1.0e-5
    };

    const char* names[7] = {
        "rho_Ar",
        "rho_H2",
        "rho_H",
        "rho_uz",
        "rho_ur",
        "rho_E",
        "rho_Eve"
    };

    const unsigned short IE = nSpecies+nDim;
    const unsigned short IVE = IE+1;

    const su2double uz = 10.0;
    const su2double ur = 2.0;

    unsigned long comparisons = 0;
    unsigned long invalid = 0;
    unsigned long skipped = 0;

    const auto old_precision =
        std::cout.precision();

    std::cout.precision(17);

    for (unsigned short c = 0; c < 8; ++c) {

      const su2double Th = states[c][0];
      const su2double Tv = states[c][1];

      std::vector<su2double> rs = {
          1.35, 0.0135, 1.0e-6
      };

      const su2double rho =
          rs[0]+rs[1]+rs[2];

      test.SetTDStateRhosTTv(rs, Th, Tv);

      const auto energies =
          test.ComputeMixtureEnergies();

      if (energies.size() != 2) {
        SU2_MPI::Error(
            "REV29D3D4B: invalid energy vector.",
            CURRENT_FUNCTION);
      }

      std::vector<su2double> U(7, 0.0);

      for (unsigned short s = 0; s < 3; ++s)
        U[s] = rs[s];

      U[3] = rho*uz;
      U[4] = rho*ur;

      U[IE] =
          rho*(energies[0] +
               0.5*(uz*uz+ur*ur));

      U[IVE] = rho*energies[1];

      std::vector<su2double> V(nPrimVar, 0.0);

      V[T_INDEX] = Th;
      V[TVE_INDEX] = Tv;

      test.SetTDStateRhosTTv(rs, Th, Tv);

      if (!test.ReconstructMSWState_REV23C(
              U.data(), V.data())) {

        SU2_MPI::Error(
            "REV29D3D4B: base reconstruction failed.",
            CURRENT_FUNCTION);
      }

      su2double jp[7] = {};
      su2double jt[7] = {};
      su2double jtv[7] = {};

      test.ComputeThermoDerivatives_MPP_Neutral(
          V.data(), jp, jt, jtv);

      const su2double a = V[A_INDEX];

      if (!(a > 0.0) || !std::isfinite(a)) {
        SU2_MPI::Error(
            "REV29D3D4B: invalid sound speed.",
            CURRENT_FUNCTION);
      }

      const su2double D[7] = {
          rho,
          rho,
          rho,
          rho*a,
          rho*a,
          rho*a*a,
          rho*a*a
      };

      std::cout
          << "[REV29D3D4B_CASE]"
          << " Case=" << c+1
          << " Th=" << Th
          << " Tve=" << Tv
          << " ThRecovered=" << V[T_INDEX]
          << " TveRecovered=" << V[TVE_INDEX]
          << " Rho=" << rho
          << " Pressure=" << V[P_INDEX]
          << " SoundSpeed=" << a
          << " RhoE=" << U[IE]
          << " RhoEve=" << U[IVE]
          << std::endl;

      /* Independent physical flux evaluation. */

      auto fluxFromU =
          [&](const std::vector<su2double>& Q,
              const su2double* normal)
          -> std::vector<su2double> {

        std::vector<su2double> r(3, 0.0);

        su2double density = 0.0;

        for (unsigned short s = 0; s < 3; ++s) {
          r[s] = Q[s];
          density += r[s];
        }

        const su2double vz = Q[3]/density;
        const su2double vr = Q[4]/density;

        const su2double kinetic =
            0.5*density*(vz*vz+vr*vr);

        /* Reset initial thermodynamic state. */

        test.SetTDStateRhosTTv(rs, Th, Tv);

        const auto temps =
            test.ComputeTemperatures(
                r, Q[IE], Q[IVE],
                kinetic, Tv);

        if (temps.size() != 2 ||
            !std::isfinite(temps[0]) ||
            !std::isfinite(temps[1]) ||
            !(temps[0] > 50.0) ||
            !(temps[1] > 50.0) ||
            !(temps[0] < 8.0e4) ||
            !(temps[1] < 8.0e4)) {

          return {};
        }

        test.SetTDStateRhosTTv(
            r, temps[0], temps[1]);

        const su2double p =
            test.ComputePressure();

        if (!(p > 0.0) || !std::isfinite(p))
          return {};

        const su2double un =
            vz*normal[0]+vr*normal[1];

        std::vector<su2double> F(7, 0.0);

        for (unsigned short s = 0; s < 3; ++s)
          F[s] = Q[s]*un;

        F[3] = Q[3]*un+p*normal[0];
        F[4] = Q[4]*un+p*normal[1];

        F[IE] = (Q[IE]+p)*un;
        F[IVE] = Q[IVE]*un;

        return F;
      };

      for (unsigned short n = 0; n < 3; ++n) {

        su2double normal[2] = {
            normals[n][0],
            normals[n][1]
        };

        su2double A[7][7] = {};
        su2double* rows[7] = {};

        for (unsigned short i = 0; i < 7; ++i)
          rows[i] = A[i];

        GetInviscidProjJac(
            U.data(),
            V.data(),
            jp,
            normal,
            1.0,
            rows);

        for (unsigned short j = 0; j < 7; ++j) {

          su2double scale = std::abs(U[j]);

          if (j == 3 || j == 4)
            scale = std::max(scale, rho);

          if (j == IE)
            scale = std::max(
                scale, std::abs(V[P_INDEX]));

          for (const auto factor : factors) {

            const su2double delta = factor*scale;

            std::vector<su2double> Up = U;
            std::vector<su2double> Um = U;

            Up[j] += delta;
            Um[j] -= delta;

            const su2double actual_delta =
                Up[j]-Um[j];

            if (!(delta > 0.0) ||
                !(actual_delta > 0.0) ||
                !std::isfinite(actual_delta) ||
                (j < 3 && !(Um[j] > 0.0)) ||
                (j == IVE && !(Um[j] > 0.0))) {

              skipped += 7;

              std::cout
                  << "[REV29D3D4B_SKIP]"
                  << " Case=" << c+1
                  << " Normal=" << n+1
                  << " Column=" << j
                  << " Factor=" << factor
                  << std::endl;

              continue;
            }

            const auto Fp =
                fluxFromU(Up, normal);

            const auto Fm =
                fluxFromU(Um, normal);

            if (Fp.size() != 7 ||
                Fm.size() != 7) {

              invalid += 7;

              std::cout
                  << "[REV29D3D4B_INVALID]"
                  << " Case=" << c+1
                  << " Normal=" << n+1
                  << " Column=" << j
                  << " Factor=" << factor
                  << std::endl;

              continue;
            }

            for (unsigned short i = 0; i < 7; ++i) {

              const su2double numerical =
                  (Fp[i]-Fm[i])/actual_delta;

              const su2double analytical =
                  A[i][j];

              const su2double weight =
                  D[j]/(a*D[i]);

              const su2double an =
                  analytical*weight;

              const su2double fd =
                  numerical*weight;

              const su2double abs_error =
                  std::abs(an-fd);

              const su2double denominator =
                  std::max(
                      su2double(1.0),
                      std::max(
                          std::abs(an),
                          std::abs(fd)));

              const su2double error =
                  abs_error/denominator;

              const bool structural_zero =
                  (i < 3 && j >= IE) ||
                  (i == IVE && j == IE);

              const bool finite =
                  std::isfinite(an) &&
                  std::isfinite(fd) &&
                  std::isfinite(error);

              ++comparisons;

              if (!finite) ++invalid;

              std::cout
                  << "[REV29D3D4B_FD]"
                  << " Case=" << c+1
                  << " Normal=" << n+1
                  << " Row=" << i
                  << " Column=" << j
                  << " Equation=" << names[i]
                  << " Variable=" << names[j]
                  << " Factor=" << factor
                  << " Delta=" << delta
                  << " ActualDelta=" << actual_delta
                  << " Analytic=" << analytical
                  << " Numerical=" << numerical
                  << " AnalyticScaled=" << an
                  << " NumericalScaled=" << fd
                  << " Plus=" << Fp[i]
                  << " Minus=" << Fm[i]
                  << " AbsError=" << abs_error
                  << " Error=" << error
                  << " StructuralZero="
                  << structural_zero
                  << " Finite=" << finite
                  << std::endl;
            }
          }
        }
      }
    }

    std::cout
        << "[REV29D3D4B_COMPLETE]"
        << " Expected=9408"
        << " Comparisons=" << comparisons
        << " Invalid=" << invalid
        << " Skipped=" << skipped
        << std::endl;

    std::cout.precision(old_precision);
  }

#endif

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  /*--- REV29D3D4C3: independent physical flux Jacobian ---*/

  const char* fd_c3_env =
      std::getenv("SU2_REV29D3D4C_FD");

  static bool fd_c3_done = false;

  if (fd_c3_env &&
      std::string(fd_c3_env) == "1" &&
      !fd_c3_done) {

    bool serial_ok = (SU2_MPI::GetSize() == 1);

#ifdef _OPENMP
    serial_ok = serial_ok &&
                (omp_get_max_threads() == 1);
#endif

    if (!serial_ok ||
        nDim != 2 ||
        nSpecies != 3 ||
        nVar != 7 ||
        ionization ||
        nEl != 0 ||
        config->GetKind_FluidModel() != MUTATIONPP ||
        config->GetKind_TimeIntScheme_Flow()
            != RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV29D3D4C3 configuration.",
          CURRENT_FUNCTION);
    }

    fd_c3_done = true;

    CMutationTCLib test(config, nDim);


    struct CFDState {
      unsigned long point_id;
      su2double z;
      su2double r;
      std::vector<su2double> U;
      su2double Th;
      su2double Tv;
      su2double p;
    };

    const char* csv_path =
        std::getenv("SU2_REV29D3D4C_CSV");

    if (!csv_path) {
      SU2_MPI::Error(
          "Missing REV29D3D4C CSV path.",
          CURRENT_FUNCTION);
    }

    std::ifstream input(csv_path);

    if (!input.is_open()) {
      SU2_MPI::Error(
          "Cannot open REV29D3D4C CSV.",
          CURRENT_FUNCTION);
    }

    std::string line;

    std::getline(input, line);

    const std::string expected_header =
        "PointID,x,y,Density_0,Density_1,Density_2,"
        "Momentum_x,Momentum_y,Energy,Energy_ve,"
        "Temperature_tr,Temperature_ve,Pressure";

    if (line != expected_header) {
      SU2_MPI::Error(
          "Invalid REV29D3D4C CSV header.",
          CURRENT_FUNCTION);
    }

    std::vector<CFDState> states;
    std::set<unsigned long> point_ids;

    while (std::getline(input, line)) {

      if (line.empty()) continue;

      std::replace(
          line.begin(), line.end(), ',', ' ');

      std::istringstream row(line);

      CFDState state;
      state.U.resize(7);

      bool ok = bool(
          row >> state.point_id
              >> state.z >> state.r);

      for (unsigned short j = 0; j < 7; ++j)
        ok = bool(row >> state.U[j]) && ok;

      ok = bool(
          row >> state.Th >> state.Tv >> state.p
      ) && ok;

      std::string extra;
      if (row >> extra) ok = false;

      for (const auto value : state.U)
        ok = ok && std::isfinite(value);

      ok = ok &&
          std::isfinite(state.z) &&
          std::isfinite(state.r) &&
          std::isfinite(state.Th) &&
          std::isfinite(state.Tv) &&
          std::isfinite(state.p) &&
          state.U[0] > 0.0 &&
          state.U[1] > 0.0 &&
          state.U[2] > 0.0 &&
          state.U[6] > 0.0 &&
          state.Th > 50.0 &&
          state.Tv > 50.0 &&
          state.p > 0.0;

      if (!ok ||
          !point_ids.insert(state.point_id).second) {
        SU2_MPI::Error(
            "Invalid or duplicate CFD state.",
            CURRENT_FUNCTION);
      }

      states.push_back(state);
    }

    if (states.size() != 128) {
      SU2_MPI::Error(
          "Expected exactly 128 CFD states.",
          CURRENT_FUNCTION);
    }

    std::cout
        << "[REV29D3D4C3_INPUT]"
        << " States=" << states.size()
        << " UniquePoints=" << point_ids.size()
        << std::endl;

    const su2double normals[3][2] = {
        {1.0, 0.0},
        {0.0, 1.0},
        {0.6, 0.8}
    };

    const su2double factors[8] = {
        5.0e-1,
        2.0e-1,
        1.0e-1,
        5.0e-2,
        1.0e-2,
        1.0e-3,
        1.0e-4,
        1.0e-5
    };

    const char* names[7] = {
        "rho_Ar",
        "rho_H2",
        "rho_H",
        "rho_uz",
        "rho_ur",
        "rho_E",
        "rho_Eve"
    };

    const unsigned short IE = nSpecies+nDim;
    const unsigned short IVE = IE+1;



    unsigned long comparisons = 0;
    unsigned long invalid = 0;
    unsigned long skipped = 0;

    const auto old_precision =
        std::cout.precision();

    std::cout.precision(17);


    for (unsigned short c = 0;
         c < states.size(); ++c) {

      const auto& state = states[c];

      const su2double Th = state.Th;
      const su2double Tv = state.Tv;

      std::vector<su2double> U = state.U;

      std::vector<su2double> rs = {
          U[0], U[1], U[2]
      };

      const su2double rho =
          rs[0] + rs[1] + rs[2];

      std::vector<su2double> V(nPrimVar, 0.0);

      V[T_INDEX] = Th;
      V[TVE_INDEX] = Tv;

      test.SetTDStateRhosTTv(rs, Th, Tv);

      if (!test.ReconstructMSWState_REV23C(
              U.data(), V.data())) {

        SU2_MPI::Error(
            "REV29D3D4C3: base reconstruction failed.",
            CURRENT_FUNCTION);
      }


      const su2double errTh =
          std::abs(V[T_INDEX]-Th) /
          std::max(su2double(1.0), std::abs(Th));

      const su2double errTv =
          std::abs(V[TVE_INDEX]-Tv) /
          std::max(su2double(1.0), std::abs(Tv));

      const su2double errP =
          std::abs(V[P_INDEX]-state.p) /
          std::max(su2double(1.0), std::abs(state.p));

      if (!std::isfinite(errTh) ||
          !std::isfinite(errTv) ||
          !std::isfinite(errP) ||
          errTh > 1.0e-7 ||
          errTv > 1.0e-7 ||
          errP > 1.0e-7) {

        SU2_MPI::Error(
            "CFD base state reconstruction mismatch.",
            CURRENT_FUNCTION);
      }

      std::cout
          << "[REV29D3D4C3_BASE]"
          << " PointID=" << state.point_id
          << " ErrorTh=" << errTh
          << " ErrorTv=" << errTv
          << " ErrorP=" << errP
          << std::endl;

      su2double jp[7] = {};
      su2double jt[7] = {};
      su2double jtv[7] = {};

      test.ComputeThermoDerivatives_MPP_Neutral(
          V.data(), jp, jt, jtv);

      const su2double a = V[A_INDEX];

      if (!(a > 0.0) || !std::isfinite(a)) {
        SU2_MPI::Error(
            "REV29D3D4C3: invalid sound speed.",
            CURRENT_FUNCTION);
      }

      const su2double D[7] = {
          rho,
          rho,
          rho,
          rho*a,
          rho*a,
          rho*a*a,
          rho*a*a
      };

      std::cout
          << "[REV29D3D4C3_CASE]"
          << " Case=" << c+1
                  << " PointID=" << state.point_id
          << " Th=" << Th
          << " Tve=" << Tv
          << " ThRecovered=" << V[T_INDEX]
          << " TveRecovered=" << V[TVE_INDEX]
          << " Rho=" << rho
          << " Pressure=" << V[P_INDEX]
          << " SoundSpeed=" << a
          << " RhoE=" << U[IE]
          << " RhoEve=" << U[IVE]
          << std::endl;

      /* Independent physical flux evaluation. */

      auto fluxFromU =
          [&](const std::vector<su2double>& Q,
              const su2double* normal)
          -> std::vector<su2double> {

        std::vector<su2double> r(3, 0.0);

        su2double density = 0.0;

        for (unsigned short s = 0; s < 3; ++s) {
          r[s] = Q[s];
          density += r[s];
        }

        const su2double vz = Q[3]/density;
        const su2double vr = Q[4]/density;

        const su2double kinetic =
            0.5*density*(vz*vz+vr*vr);

        /* Reset initial thermodynamic state. */

        test.SetTDStateRhosTTv(rs, Th, Tv);

        const auto temps =
            test.ComputeTemperatures(
                r, Q[IE], Q[IVE],
                kinetic, Tv);

        if (temps.size() != 2 ||
            !std::isfinite(temps[0]) ||
            !std::isfinite(temps[1]) ||
            !(temps[0] > 50.0) ||
            !(temps[1] > 50.0) ||
            !(temps[0] < 8.0e4) ||
            !(temps[1] < 8.0e4)) {

          return {};
        }

        test.SetTDStateRhosTTv(
            r, temps[0], temps[1]);


        const auto recovered =
            test.ComputeMixtureEnergies();

        if (recovered.size() != 2)
          return {};

        const su2double target_tr =
            (Q[IE]-kinetic-Q[IVE])/density;

        const su2double target_ve =
            Q[IVE]/density;

        const su2double residual_tr =
            target_tr-(recovered[0]-recovered[1]);

        const su2double residual_ve =
            target_ve-recovered[1];

        const su2double tol_tr =
            1.0e-10 +
            1.0e-11*std::abs(target_tr);

        const su2double tol_ve =
            1.0e-12 +
            1.0e-10*std::abs(target_ve);

        if (!std::isfinite(residual_tr) ||
            !std::isfinite(residual_ve) ||
            std::abs(residual_tr) > 1.1*tol_tr ||
            std::abs(residual_ve) > 1.1*tol_ve) {

          std::cout
              << "[REV29D3D4C3_INVERSION]"
              << " PointID=" << state.point_id
              << " ResidualTR=" << residual_tr
              << " ResidualVE=" << residual_ve
              << " TolTR=" << tol_tr
              << " TolVE=" << tol_ve
              << std::endl;

          return {};
        }

        const su2double p =
            test.ComputePressure();

        if (!(p > 0.0) || !std::isfinite(p))
          return {};

        const su2double un =
            vz*normal[0]+vr*normal[1];

        std::vector<su2double> F(7, 0.0);

        for (unsigned short s = 0; s < 3; ++s)
          F[s] = Q[s]*un;

        F[3] = Q[3]*un+p*normal[0];
        F[4] = Q[4]*un+p*normal[1];

        F[IE] = (Q[IE]+p)*un;
        F[IVE] = Q[IVE]*un;

        return F;
      };

      for (unsigned short n = 0; n < 3; ++n) {

        su2double normal[2] = {
            normals[n][0],
            normals[n][1]
        };

        su2double A[7][7] = {};
        su2double* rows[7] = {};

        for (unsigned short i = 0; i < 7; ++i)
          rows[i] = A[i];

        GetInviscidProjJac(
            U.data(),
            V.data(),
            jp,
            normal,
            1.0,
            rows);

        for (unsigned short j = 0; j < 7; ++j) {

          su2double scale = std::abs(U[j]);

          if (j == 3 || j == 4)
            scale = std::max(scale, rho);

          if (j == IE)
            scale = std::max(
                scale, std::abs(V[P_INDEX]));

          for (const auto factor : factors) {

            const su2double delta = factor*scale;

            std::vector<su2double> Up = U;
            std::vector<su2double> Um = U;

            Up[j] += delta;
            Um[j] -= delta;

            const su2double actual_delta =
                Up[j]-Um[j];

            if (!(delta > 0.0) ||
                !(actual_delta > 0.0) ||
                !std::isfinite(actual_delta) ||
                (j < 3 && !(Um[j] > 0.0)) ||
                (j == IVE && !(Um[j] > 0.0))) {

              skipped += 7;

              std::cout
                  << "[REV29D3D4C3_SKIP]"
                  << " Case=" << c+1
                  << " PointID=" << state.point_id
                  << " Normal=" << n+1
                  << " Column=" << j
                  << " Factor=" << factor
                  << std::endl;

              continue;
            }

            const auto Fp =
                fluxFromU(Up, normal);

            const auto Fm =
                fluxFromU(Um, normal);

            if (Fp.size() != 7 ||
                Fm.size() != 7) {

              invalid += 7;

              std::cout
                  << "[REV29D3D4C3_INVALID]"
                  << " Case=" << c+1
                  << " PointID=" << state.point_id
                  << " Normal=" << n+1
                  << " Column=" << j
                  << " Factor=" << factor
                  << std::endl;

              continue;
            }

            for (unsigned short i = 0; i < 7; ++i) {

              const su2double numerical =
                  (Fp[i]-Fm[i])/actual_delta;

              const su2double analytical =
                  A[i][j];

              const su2double weight =
                  D[j]/(a*D[i]);

              const su2double an =
                  analytical*weight;

              const su2double fd =
                  numerical*weight;

              const su2double abs_error =
                  std::abs(an-fd);

              const su2double denominator =
                  std::max(
                      su2double(1.0),
                      std::max(
                          std::abs(an),
                          std::abs(fd)));

              const su2double error =
                  abs_error/denominator;

              const bool structural_zero =
                  (i < 3 && j >= IE) ||
                  (i == IVE && j == IE);

              const bool finite =
                  std::isfinite(an) &&
                  std::isfinite(fd) &&
                  std::isfinite(error);

              ++comparisons;

              if (!finite) ++invalid;

              std::cout
                  << "[REV29D3D4C3_FD]"
                  << " Case=" << c+1
                  << " PointID=" << state.point_id
                  << " Normal=" << n+1
                  << " Row=" << i
                  << " Column=" << j
                  << " Equation=" << names[i]
                  << " Variable=" << names[j]
                  << " Factor=" << factor
                  << " Delta=" << delta
                  << " ActualDelta=" << actual_delta
                  << " Analytic=" << analytical
                  << " Numerical=" << numerical
                  << " AnalyticScaled=" << an
                  << " NumericalScaled=" << fd
                  << " Plus=" << Fp[i]
                  << " Minus=" << Fm[i]
                  << " AbsError=" << abs_error
                  << " Error=" << error
                  << " StructuralZero="
                  << structural_zero
                  << " Finite=" << finite
                  << std::endl;
            }
          }
        }
      }
    }

    std::cout
        << "[REV29D3D4C3_COMPLETE]"
        << " Expected=150528"
        << " Comparisons=" << comparisons
        << " Invalid=" << invalid
        << " Skipped=" << skipped
        << std::endl;

    std::cout.precision(old_precision);
  }

#endif


  /*--- Set parameters in the numerical method ---*/
  const su2double epsilon = 0.0;

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  /*--- REV29D3D3A: characteristic decomposition diagnostic ---*/

  const char* characteristic_env =
      std::getenv("SU2_REV29D3D3_CHARACTERISTIC");

  const bool characteristic_enabled =
      characteristic_env &&
      std::string(characteristic_env) == "1";

  struct REV29CharacteristicStats {

    unsigned long long calls = 0;
    unsigned long long checked = 0;
    unsigned long long failed = 0;
    unsigned long long nonfinite = 0;
    unsigned long long side_i = 0;
    unsigned long long side_j = 0;

    double maxima[11] = {};

    ~REV29CharacteristicStats() {

      if (calls == 0)
        return;

      const bool accounting_ok =
          checked == 2*calls &&
          side_i == calls &&
          side_j == calls;

      std::ostringstream report;

      report << std::setprecision(16)
          << "[REV29D3D3A_SUMMARY]"
          << " Calls=" << calls
          << " CheckedStates=" << checked
          << " States_i=" << side_i
          << " States_j=" << side_j
          << " FailedStates=" << failed
          << " NonFiniteStates=" << nonfinite
          << " MaxNormalError=" << maxima[0]
          << " MaxBasisError=" << maxima[1]
          << " MaxSoundSpeedError=" << maxima[2]
          << " MaxPPinvError=" << maxima[3]
          << " MaxPinvPError=" << maxima[4]
          << " MaxEigenvectorError=" << maxima[5]
          << " MaxJacobianError=" << maxima[6]
          << " MaxSplittingError=" << maxima[7]
          << " MaxPhysicalFluxError=" << maxima[8]
          << " MaxEigenvalueError=" << maxima[9]
          << " MaxVelocityError=" << maxima[10]
          << " AccountingOK=" << accounting_ok
          << " CoveragePercent="
          << 100.0*checked/(2.0*calls)
          << " Status="
          << (accounting_ok && failed == 0 &&
              nonfinite == 0 ? "PASS" : "FAIL");

      std::cout << report.str() << std::endl;
    }
  };

  static REV29CharacteristicStats characteristic_stats;

  if (characteristic_enabled) {

    bool serial_ok = SU2_MPI::GetSize() == 1;

#ifdef _OPENMP
    serial_ok = serial_ok && omp_get_max_threads() == 1;
#endif

    if (!serial_ok ||
        nDim != 2 ||
        nSpecies != 3 ||
        nVar != 7 ||
        ionization ||
        nEl != 0 ||
        config->GetKind_FluidModel() != MUTATIONPP ||
        config->GetKind_TimeIntScheme_Flow()
            != RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV29D3D3A configuration.",
          CURRENT_FUNCTION);
    }

    ++characteristic_stats.calls;
  }

  auto check_characteristic =
      [&](const su2double* U,
          const su2double* V,
          const su2double* jp,
          const su2double* tangent,
          const su2double* split,
          const su2double projected_velocity,
          const bool positive) {

    if (!characteristic_enabled)
      return;

    auto& stats = characteristic_stats;

    ++stats.checked;

    if (positive)
      ++stats.side_i;
    else
      ++stats.side_j;

    constexpr unsigned short N = 7;

    double error[11] = {};

    const double rho = V[RHO_INDEX];
    const double a = V[A_INDEX];
    const double H = V[H_INDEX];
    const double eve = U[6]/rho;

    const double nx = UnitNormal[0];
    const double ny = UnitNormal[1];

    const double ux = V[VEL_INDEX];
    const double uy = V[VEL_INDEX+1];

    const double un = ux*nx + uy*ny;
    const double u2 = ux*ux + uy*uy;

    bool finite =
        std::isfinite(rho) && rho > 0.0 &&
        std::isfinite(a) && a > 0.0 &&
        std::isfinite(H) &&
        std::isfinite(eve) &&
        std::isfinite(Area) && Area > 0.0;

    auto update = [&](unsigned short test, double value) {

      if (!std::isfinite(value)) {
        finite = false;
        return;
      }

      error[test] = std::max(
          error[test], std::abs(value));
    };

    for (unsigned short k = 0; k < N; ++k) {

      finite = finite &&
          std::isfinite(U[k]) &&
          std::isfinite(jp[k]) &&
          std::isfinite(split[k]);

      for (unsigned short q = 0; q < N; ++q) {

        finite = finite &&
            std::isfinite(P_Tensor[k][q]) &&
            std::isfinite(invP_Tensor[k][q]);
      }
    }

    if (!finite) {
      ++stats.nonfinite;
      ++stats.failed;

      std::cout
          << "[REV29D3D3A_STATE]"
          << " Side=" << (positive ? "i" : "j")
          << " Status=NONFINITE"
          << std::endl;

      return;
    }

    /*--- CH01: unit normal ---*/

    update(0, nx*nx + ny*ny - 1.0);

    /*--- CH02: orthonormal basis ---*/

    update(1, nx*tangent[0] + ny*tangent[1]);

    update(1,
        tangent[0]*tangent[0] +
        tangent[1]*tangent[1] - 1.0);

    /*--- CH03: sound speed from pressure Jacobian ---*/

    double a2_thermo = 0.0;

    for (unsigned short s = 0; s < 3; ++s)
      a2_thermo += U[s]/rho * jp[s];

    a2_thermo += jp[5]*(H-u2) + jp[6]*eve;

    update(2, (a2_thermo-a*a)/(a*a));

    /*--- Conservative-variable scaling ---*/

    const double scale[N] = {
        rho, rho, rho,
        rho*a, rho*a,
        rho*a*a, rho*a*a
    };

    su2double Araw[N][N] = {};
    su2double* Arows[N];

    for (unsigned short k = 0; k < N; ++k)
      Arows[k] = Araw[k];

    GetInviscidProjJac(
        U, V, jp, UnitNormal, 1.0, Arows);

    double A[N][N] = {};
    double P[N][N] = {};
    double Q[N][N] = {};

    double column_scale[N] = {};

    for (unsigned short k = 0; k < N; ++k) {

      for (unsigned short q = 0; q < N; ++q) {

        A[k][q] =
            Araw[k][q]*scale[q]/(scale[k]*a);

        column_scale[q] = std::max(
            column_scale[q],
            std::abs(
                P_Tensor[k][q]/scale[k]));
      }
    }

    for (unsigned short k = 0; k < N; ++k) {

      if (!(column_scale[k] > 0.0) ||
          !std::isfinite(column_scale[k])) {

        ++stats.failed;
        ++stats.nonfinite;
        return;
      }
    }

    for (unsigned short k = 0; k < N; ++k) {

      for (unsigned short q = 0; q < N; ++q) {

        P[k][q] =
            P_Tensor[k][q] /
            (scale[k]*column_scale[q]);

        Q[k][q] =
            invP_Tensor[k][q] *
            scale[q]*column_scale[k];
      }
    }

    /*--- Full characteristic eigenvalues ---*/

    double lambda[N] = {
        un, un, un, un,
        un+a, un-a, un
    };

    double lp[N] = {};
    double lm[N] = {};

    for (unsigned short k = 0; k < N; ++k) {

      lp[k] = std::max(lambda[k], 0.0)/a;
      lm[k] = std::min(lambda[k], 0.0)/a;

      lambda[k] /= a;

      const double expected =
          positive ? lp[k] : lm[k];

      /*--- CH10: actual MSW split eigenvalues ---*/

      update(9, split[k]/a - expected);
    }

    /*--- CH11: projected velocity consistency ---*/

    update(10, (projected_velocity-un)/a);

    for (unsigned short k = 0; k < N; ++k) {

      for (unsigned short q = 0; q < N; ++q) {

        double PQ = 0.0;
        double QP = 0.0;
        double AP = 0.0;
        double PLQ = 0.0;
        double Aplus = 0.0;
        double Aminus = 0.0;

        for (unsigned short j = 0; j < N; ++j) {

          PQ += P[k][j]*Q[j][q];
          QP += Q[k][j]*P[j][q];

          AP += A[k][j]*P[j][q];

          PLQ +=
              P[k][j]*lambda[j]*Q[j][q];

          Aplus +=
              P[k][j]*lp[j]*Q[j][q];

          Aminus +=
              P[k][j]*lm[j]*Q[j][q];
        }

        const double identity =
            k == q ? 1.0 : 0.0;

        /*--- CH04 and CH05: inverse matrices ---*/

        update(3, PQ-identity);
        update(4, QP-identity);

        /*--- CH06: eigenvector equation ---*/

        const double PL = P[k][q]*lambda[q];

        update(5,
            (AP-PL) /
            std::max(1.0,
                std::max(std::abs(AP),
                         std::abs(PL))));

        /*--- CH07: characteristic Jacobian ---*/

        update(6,
            (A[k][q]-PLQ) /
            std::max(1.0,
                std::max(std::abs(A[k][q]),
                         std::abs(PLQ))));

        /*--- CH08: flux splitting, same state ---*/

        update(7,
            (A[k][q]-Aplus-Aminus) /
            std::max(1.0, std::abs(A[k][q])));
      }
    }

    /*--- CH09: physical flux homogeneity ---*/

    su2double physical_flux[N] = {};

    GetInviscidProjFlux(
        U, V, UnitNormal, physical_flux);

    for (unsigned short k = 0; k < N; ++k) {

      double AU = 0.0;

      for (unsigned short q = 0; q < N; ++q)
        AU += A[k][q]*U[q]/scale[q];

      const double F =
          physical_flux[k]/(scale[k]*a);

      update(8,
          (AU-F) /
          std::max(1.0,
              std::max(std::abs(AU),
                       std::abs(F))));
    }




    /*--- REV29D3D3A3: independent energy closure ---*/

    const char* energy_env =
        std::getenv("SU2_REV29D3D3_ENERGY");

    const bool energy_enabled =
        energy_env &&
        std::string(energy_env) == "1";

    if (energy_enabled && finite && error[3] > 1.0e-8) {

      /* Independent thermodynamic object.
       * Serial diagnostic only.
       */

      static std::unique_ptr<CMutationTCLib>
          energy_model;

      if (!energy_model) {

        energy_model.reset(
            new CMutationTCLib(config, nDim));

        std::cout
            << "[REV29D3D3A3_INIT]"
            << " IndependentModel=1"
            << std::endl;
      }

      std::vector<su2double> rs(nSpecies);

      for (unsigned short s = 0; s < nSpecies; ++s)
        rs[s] = U[s];

      energy_model->SetTDStateRhosTTv(
          rs, V[T_INDEX], V[TVE_INDEX]);

      const auto energies_mpp =
          energy_model->ComputeMixtureEnergies();

      if (energies_mpp.size() != 2) {

        SU2_MPI::Error(
            "REV29D3D3A3: expected two energies.",
            CURRENT_FUNCTION);
      }

      /* Conservative specific energies. */

      const long double rho_ld = rho;

      long double kinetic = 0.0L;

      for (unsigned short d = 0; d < nDim; ++d) {

        const long double ud =
            static_cast<long double>(
                U[nSpecies+d]) / rho_ld;

        kinetic += 0.5L*ud*ud;
      }

      const long double eint_u =
          static_cast<long double>(U[5]) /
          rho_ld - kinetic;

      const long double eve_u =
          static_cast<long double>(U[6]) /
          rho_ld;

      const long double etr_u =
          eint_u - eve_u;

      /* Independent Mutation++ energies. */

      const long double eint_mpp =
          energies_mpp[0];

      const long double eve_mpp =
          energies_mpp[1];

      const long double etr_mpp =
          eint_mpp - eve_mpp;

      /* Independent closure residuals. */

      const long double rtr =
          etr_u - etr_mpp;

      const long double rve =
          eve_u - eve_mpp;

      /* Current Mutation++ tolerances. */

      const long double tol_tr =
          1.0e-10L +
          1.0e-10L*std::abs(etr_u);

      const long double tol_ve =
          1.0e-12L +
          1.0e-10L*std::abs(eve_u);

      const long double eta_tr =
          std::abs(rtr)/tol_tr;

      const long double eta_ve =
          std::abs(rve)/tol_ve;

      /* Characteristic sound speed. */

      const long double kappa = jp[5];
      const long double beta  = jp[6];

      long double achar2 = 0.0L;

      for (unsigned short s = 0; s < nSpecies; ++s) {

        achar2 +=
            static_cast<long double>(U[s]) /
            rho_ld *
            static_cast<long double>(jp[s]);
      }

      achar2 +=
          kappa *
          (static_cast<long double>(H) -
           static_cast<long double>(u2));

      achar2 +=
          beta * static_cast<long double>(eve);

      const long double athermo2 =
          static_cast<long double>(a)*a;

      const long double delta_a2 =
          achar2 - athermo2;

      const long double predicted_delta =
          kappa*rtr;

      const long double acoustic_residual =
          delta_a2 - predicted_delta;

      /* Estimate cancellation scale. */

      long double acoustic_scale =
          std::abs(athermo2) +
          std::abs(kappa*static_cast<long double>(H)) +
          std::abs(kappa*static_cast<long double>(u2)) +
          std::abs(beta*static_cast<long double>(eve));

      for (unsigned short s = 0; s < nSpecies; ++s) {

        acoustic_scale +=
            std::abs(
                static_cast<long double>(U[s]) /
                rho_ld *
                static_cast<long double>(jp[s]));
      }

      const long double acoustic_tol =
          1.0e-8L +
          1.0e-13L*acoustic_scale;

      const long double acoustic_normalized =
          std::abs(acoustic_residual) /
          acoustic_tol;

      const bool energy_finite =
          std::isfinite(rtr) &&
          std::isfinite(rve) &&
          std::isfinite(eta_tr) &&
          std::isfinite(eta_ve) &&
          std::isfinite(delta_a2) &&
          std::isfinite(predicted_delta) &&
          std::isfinite(acoustic_normalized);

      std::ostringstream energy_out;

      energy_out << std::setprecision(17)
          << "[REV29D3D3A3_ENERGY]"
          << " Side=" << (positive ? "i" : "j")
          << " Th=" << V[T_INDEX]
          << " Tve=" << V[TVE_INDEX]
          << " Rho=" << rho
          << " EtrU=" << etr_u
          << " EtrMPP=" << etr_mpp
          << " EveU=" << eve_u
          << " EveMPP=" << eve_mpp
          << " Rtr=" << rtr
          << " Rve=" << rve
          << " TolTR=" << tol_tr
          << " TolVE=" << tol_ve
          << " EtaTR=" << eta_tr
          << " EtaVE=" << eta_ve
          << " Kappa=" << kappa
          << " Beta=" << beta
          << " Athermo2=" << athermo2
          << " Achar2=" << achar2
          << " DeltaA2=" << delta_a2
          << " PredictedDelta=" << predicted_delta
          << " AcousticResidual=" << acoustic_residual
          << " AcousticTolerance=" << acoustic_tol
          << " AcousticNormalized="
          << acoustic_normalized
          << " OldPQ=" << error[3]
          << " Finite=" << energy_finite;

      std::cout << energy_out.str()
                << std::endl;
    }

    /*--- REV29D3D3A2: acoustically consistent matrices ---*/

    const char* acoustic_env =
        std::getenv("SU2_REV29D3D3_ACOUSTIC");

    const bool acoustic_enabled =
        acoustic_env &&
        std::string(acoustic_env) == "1";

    if (acoustic_enabled && finite && error[3] > 1.0e-8) {

      /*--- Recompute characteristic sound speed ---*/

      long double a2_char = 0.0L;

      for (unsigned short s = 0; s < 3; ++s) {

        a2_char +=
            static_cast<long double>(U[s]) /
            static_cast<long double>(rho) *
            static_cast<long double>(jp[s]);
      }

      a2_char +=
          static_cast<long double>(jp[5]) *
          (static_cast<long double>(H) -
           static_cast<long double>(u2));

      a2_char +=
          static_cast<long double>(jp[6]) *
          static_cast<long double>(eve);

      if (!(a2_char > 0.0L) ||
          !std::isfinite(a2_char)) {

        std::cout
            << "[REV29D3D3A2_RESULT]"
            << " Side=" << (positive ? "i" : "j")
            << " Status=INVALID_SOUND_SPEED"
            << std::endl;

      } else {

        const double a_star =
            static_cast<double>(std::sqrt(a2_char));

        /*--- Local primitive state ---*/

        std::vector<su2double> Vstar(
            V, V + nPrimVar);

        Vstar[A_INDEX] = a_star;

        /*--- Local characteristic matrices ---*/

        su2double Pstar_raw[N][N] = {};
        su2double Qstar_raw[N][N] = {};

        su2double* Pstar_rows[N];
        su2double* Qstar_rows[N];

        for (unsigned short k = 0; k < N; ++k) {

          Pstar_rows[k] = Pstar_raw[k];
          Qstar_rows[k] = Qstar_raw[k];
        }

        su2double local_l[MAXNDIM] = {};
        su2double local_m[MAXNDIM] = {};

        CreateBasis(UnitNormal, local_l, local_m);

        GetPMatrix(
            U, Vstar.data(), jp,
            UnitNormal, local_l, local_m,
            Pstar_rows);

        GetPMatrix_inv(
            U, Vstar.data(), jp,
            UnitNormal, local_l, local_m,
            Qstar_rows);

        /*--- Use the original conservative scaling ---*/

        long double Ps[N][N] = {};
        long double Qs[N][N] = {};
        long double As[N][N] = {};

        long double cs[N] = {};

        bool star_finite = true;

        for (unsigned short k = 0; k < N; ++k) {

          for (unsigned short q = 0; q < N; ++q) {

            const long double value =
                static_cast<long double>(
                    Pstar_raw[k][q]) / scale[k];

            cs[q] = std::max(
                cs[q], std::abs(value));

            star_finite =
                star_finite &&
                std::isfinite(value) &&
                std::isfinite(Qstar_raw[k][q]);
          }
        }

        for (unsigned short k = 0; k < N; ++k) {

          star_finite =
              star_finite &&
              std::isfinite(cs[k]) &&
              cs[k] > 0.0L;
        }

        if (star_finite) {

          for (unsigned short k = 0; k < N; ++k) {

            for (unsigned short q = 0; q < N; ++q) {

              Ps[k][q] =
                  static_cast<long double>(
                      Pstar_raw[k][q]) /
                  (scale[k]*cs[q]);

              Qs[k][q] =
                  static_cast<long double>(
                      Qstar_raw[k][q]) *
                  scale[q]*cs[k];

              As[k][q] =
                  static_cast<long double>(Araw[k][q]) *
                  scale[q]/(scale[k]*a);
            }
          }
        }

        /*--- Consistent eigenvalues ---*/

        long double ls[N] = {
            un, un, un, un,
            un+a_star, un-a_star, un
        };

        for (unsigned short k = 0; k < N; ++k)
          ls[k] /= a;

        long double errPQ = 0.0L;
        long double errQP = 0.0L;
        long double errAP = 0.0L;
        long double errA  = 0.0L;
        long double errSplit = 0.0L;

        if (star_finite) {

          for (unsigned short k = 0; k < N; ++k) {

            for (unsigned short q = 0; q < N; ++q) {

              long double PQ = 0.0L;
              long double QP = 0.0L;
              long double AP = 0.0L;
              long double PLQ = 0.0L;
              long double Aplus = 0.0L;
              long double Aminus = 0.0L;

              for (unsigned short j = 0; j < N; ++j) {

                PQ += Ps[k][j]*Qs[j][q];

                QP += Qs[k][j]*Ps[j][q];

                AP += As[k][j]*Ps[j][q];

                PLQ +=
                    Ps[k][j]*ls[j]*Qs[j][q];

                Aplus +=
                    Ps[k][j] *
                    std::max(ls[j], 0.0L) *
                    Qs[j][q];

                Aminus +=
                    Ps[k][j] *
                    std::min(ls[j], 0.0L) *
                    Qs[j][q];
              }

              const long double I =
                  k == q ? 1.0L : 0.0L;

              const long double PL =
                  Ps[k][q]*ls[q];

              star_finite =
                  star_finite &&
                  std::isfinite(PQ) &&
                  std::isfinite(QP) &&
                  std::isfinite(AP) &&
                  std::isfinite(PL) &&
                  std::isfinite(PLQ) &&
                  std::isfinite(Aplus) &&
                  std::isfinite(Aminus) &&
                  std::isfinite(As[k][q]);

              errPQ = std::max(
                  errPQ, std::abs(PQ-I));

              errQP = std::max(
                  errQP, std::abs(QP-I));

              errAP = std::max(
                  errAP,
                  std::abs(AP-PL) /
                  std::max(1.0L,
                      std::max(
                          std::abs(AP),
                          std::abs(PL))));

              errA = std::max(
                  errA,
                  std::abs(As[k][q]-PLQ) /
                  std::max(1.0L,
                      std::max(
                          std::abs(As[k][q]),
                          std::abs(PLQ))));

              errSplit = std::max(
                  errSplit,
                  std::abs(
                      As[k][q]-Aplus-Aminus) /
                  std::max(
                      1.0L,
                      std::abs(As[k][q])));
            }
          }
        }

        const bool recovered =
            star_finite &&
            errPQ <= 1.0e-8L &&
            errQP <= 1.0e-8L &&
            errAP <= 1.0e-8L &&
            errA <= 1.0e-8L &&
            errSplit <= 1.0e-8L;

        std::ostringstream acoustic_out;

        acoustic_out << std::setprecision(17)
            << "[REV29D3D3A2_RESULT]"
            << " Side=" << (positive ? "i" : "j")
            << " Th=" << V[nSpecies]
            << " Tve=" << V[nSpecies+1]
            << " Rho=" << rho
            << " Aold=" << a
            << " Astar=" << a_star
            << " DeltaA2="
            << a2_char -
               static_cast<long double>(a)*a
            << " OldPQ=" << error[3]
            << " NewPQ=" << errPQ
            << " NewQP=" << errQP
            << " NewAP=" << errAP
            << " NewA=" << errA
            << " NewSplit=" << errSplit
            << " Finite=" << star_finite
            << " Status="
            << (recovered ? "PASS" : "FAIL");

        std::cout << acoustic_out.str()
                  << std::endl;
      }
    }

    /*--- REV29D3D3A1: characteristic conditioning ---*/

    if (finite && error[3] > 1.0e-8) {

      long double normP = 0.0L;
      long double normQ = 0.0L;

      long double normResidualPQ = 0.0L;
      long double normResidualQP = 0.0L;

      long double maxPQ = 0.0L;
      long double maxQP = 0.0L;

      unsigned short rowPQ = 0;
      unsigned short colPQ = 0;

      unsigned short rowQP = 0;
      unsigned short colQP = 0;

      long double signedPQ = 0.0L;

      for (unsigned short k = 0; k < N; ++k) {

        long double rowP = 0.0L;
        long double rowQ = 0.0L;

        long double rowResidualPQ = 0.0L;
        long double rowResidualQP = 0.0L;

        for (unsigned short q = 0; q < N; ++q) {

          rowP += std::abs(
              static_cast<long double>(P[k][q]));

          rowQ += std::abs(
              static_cast<long double>(Q[k][q]));

          long double pq = 0.0L;
          long double qp = 0.0L;

          for (unsigned short j = 0; j < N; ++j) {

            pq +=
                static_cast<long double>(P[k][j]) *
                static_cast<long double>(Q[j][q]);

            qp +=
                static_cast<long double>(Q[k][j]) *
                static_cast<long double>(P[j][q]);
          }

          const long double identity =
              k == q ? 1.0L : 0.0L;

          const long double rpq = pq - identity;
          const long double rqp = qp - identity;

          rowResidualPQ += std::abs(rpq);
          rowResidualQP += std::abs(rqp);

          if (std::abs(rpq) > maxPQ) {

            maxPQ = std::abs(rpq);

            rowPQ = k;
            colPQ = q;

            signedPQ = rpq;
          }

          if (std::abs(rqp) > maxQP) {

            maxQP = std::abs(rqp);

            rowQP = k;
            colQP = q;
          }
        }

        normP = std::max(normP, rowP);
        normQ = std::max(normQ, rowQ);

        normResidualPQ =
            std::max(normResidualPQ, rowResidualPQ);

        normResidualQP =
            std::max(normResidualQP, rowResidualQP);
      }

      const long double condInf = normP*normQ;

      const long double etaPQ =
          normResidualPQ/condInf;

      const long double etaQP =
          normResidualQP/condInf;

      /*--- Acoustic compatibility ---*/

      const unsigned short IE = nSpecies+nDim;
      const unsigned short IEV = IE+1;

      const long double rhoLD =
          static_cast<long double>(V[RHO_INDEX]);

      const long double kappa =
          static_cast<long double>(jp[IE]);

      const long double beta =
          static_cast<long double>(jp[IEV]);

      const long double H =
          static_cast<long double>(V[H_INDEX]);

      const long double eve =
          static_cast<long double>(U[IEV])/rhoLD;

      long double vel2 = 0.0L;
      long double speciesTerm = 0.0L;

      for (unsigned short d = 0; d < nDim; ++d) {

        const long double vel =
            static_cast<long double>(
                V[VEL_INDEX+d]);

        vel2 += vel*vel;
      }

      for (unsigned short s = 0; s < nSpecies; ++s) {

        const long double Ys =
            static_cast<long double>(
                V[RHOS_INDEX+s])/rhoLD;

        speciesTerm +=
            Ys*static_cast<long double>(jp[s]);
      }

      const long double a2 =
          static_cast<long double>(a)*
          static_cast<long double>(a);

      const long double achar2 =
          speciesTerm +
          kappa*(H-vel2) +
          beta*eve;

      const long double deltaA =
          (achar2-a2)/a2;

      /*--- Predicted energy-species inverse defect ---*/

      long double predicted[N] = {};
      long double maxPrediction = 0.0L;

      for (unsigned short s = 0; s < nSpecies; ++s) {

        predicted[s] =
            static_cast<long double>(scale[s]) /
            static_cast<long double>(scale[IE]) *
            static_cast<long double>(jp[s]) /
            kappa * deltaA;

        maxPrediction = std::max(
            maxPrediction,
            std::abs(predicted[s]));
      }

      const bool predictionApplicable =
          rowPQ == IE && colPQ < nSpecies;

      const long double predictedAtMax =
          predictionApplicable ?
          predicted[colPQ] : 0.0L;

      const long double predictionError =
          predictionApplicable ?
          std::abs(signedPQ-predictedAtMax) /
          std::max(1.0e-30L, maxPQ) : -1.0L;

      std::ostringstream reportA1;

      reportA1 << std::setprecision(18)

          << "[REV29D3D3A1_CONDITION]"

          << " Side=" << (positive ? "i" : "j")

          << " Th=" << V[T_INDEX]
          << " Tve=" << V[TVE_INDEX]

          << " CondInf=" << condInf
          << " NormP=" << normP
          << " NormQ=" << normQ

          << " PQDouble=" << error[3]
          << " PQLongDouble=" << maxPQ

          << " QPDouble=" << error[4]
          << " QPLongDouble=" << maxQP

          << " EtaPQ=" << etaPQ
          << " EtaQP=" << etaQP

          << " RowPQ=" << rowPQ
          << " ColPQ=" << colPQ

          << " RowQP=" << rowQP
          << " ColQP=" << colQP

          << " SignedPQ=" << signedPQ

          << " A2=" << a2
          << " Achar2=" << achar2
          << " DeltaA=" << deltaA

          << " Kappa=" << kappa
          << " Beta=" << beta

          << " ChiAr=" << jp[0]
          << " ChiH2=" << jp[1]
          << " ChiH=" << jp[2]

          << " PredAr=" << predicted[0]
          << " PredH2=" << predicted[1]
          << " PredH=" << predicted[2]

          << " MaxPrediction=" << maxPrediction

          << " PredictionApplicable="
          << predictionApplicable

          << " PredictedAtMax=" << predictedAtMax

          << " PredictionError=" << predictionError;

      std::cout << reportA1.str() << std::endl;
    }

    bool passed = finite;

    for (unsigned short k = 0; k < 11; ++k) {

      stats.maxima[k] =
          std::max(stats.maxima[k], error[k]);

      const double tolerance =
          k <= 1 ? 1.0e-12 : 1.0e-8;

      if (error[k] > tolerance)
        passed = false;
    }

    if (!finite)
      ++stats.nonfinite;

    if (!passed)
      ++stats.failed;

    if (stats.checked <= 4 ||
        (!passed && stats.failed <= 20)) {

      std::ostringstream report;

      report << std::setprecision(16)
          << "[REV29D3D3A_STATE]"
          << " Side=" << (positive ? "i" : "j")
          << " Th=" << V[T_INDEX]
          << " Tve=" << V[TVE_INDEX]
          << " SoundSpeed=" << a
          << " ProjectedVelocity=" << un;

      for (unsigned short k = 0; k < 11; ++k)
        report << " CH" << k+1 << "=" << error[k];

      report << " Status="
          << (passed ? "PASS" : "FAIL");

      std::cout << report.str() << std::endl;
    }
  };

#endif



  /*--- Calculate supporting geometry parameters ---*/
  Area = GeometryToolbox::Norm(nDim, Normal);

  for (auto iDim = 0ul; iDim < nDim; iDim++)
    UnitNormal[iDim] = Normal[iDim]/Area;

  /*--- Initialize flux & Jacobian vectors ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    Fc_i[iVar] = 0.0;
    Fc_j[iVar] = 0.0;
  }
  if (implicit) {
    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      for (auto jVar = 0ul; jVar < nVar; jVar++) {
        Jacobian_i[iVar][jVar] = 0.0;
        Jacobian_j[iVar][jVar] = 0.0;
      }
    }
  }

  /*--- Load variables from nodes i & j ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    rhos_i[iSpecies] = V_i[RHOS_INDEX+iSpecies];
    rhos_j[iSpecies] = V_j[RHOS_INDEX+iSpecies];
  }
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    Velocity_i[iDim] = V_i[VEL_INDEX+iDim];
    Velocity_j[iDim] = V_j[VEL_INDEX+iDim];
  }
  Pressure_i = V_i[P_INDEX];
  Pressure_j = V_j[P_INDEX];

  /*--- Calculate velocity quantities ---*/
  ProjVelocity_i = GeometryToolbox::DotProduct(nDim, Velocity_i, UnitNormal);
  ProjVelocity_j = GeometryToolbox::DotProduct(nDim, Velocity_j, UnitNormal);

  /*--- Calculate the state weighting function ---*/
  const su2double dp = fabs(Pressure_j-Pressure_i) / min(Pressure_j, Pressure_i);
  const su2double w = 0.5 * (1.0/(pow(alpha*dp,2.0) +1.0));
  const su2double onemw = 1.0 - w;

  /*--- Calculate weighted state vector (*) for i & j ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    Ust_i[iVar] = onemw*U_i[iVar] + w*U_j[iVar];
    Ust_j[iVar] = onemw*U_j[iVar] + w*U_i[iVar];
  }
  for (auto iVar = 0ul; iVar < nPrimVar; iVar++) {
    Vst_i[iVar] = onemw*V_i[iVar] + w*V_j[iVar];
    Vst_j[iVar] = onemw*V_j[iVar] + w*V_i[iVar];
  }
  su2double ProjVelst_i = onemw*ProjVelocity_i + w*ProjVelocity_j;
  su2double ProjVelst_j = onemw*ProjVelocity_j + w*ProjVelocity_i;


  /*--- REV20C: Mutation++ pressure derivatives ---*/

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  if (auto* mpp = dynamic_cast<CMutationTCLib*>(fluidmodel)) {

    /*--- REV21A: one independent validation ---*/

    static bool rev21a_done = false;

    if (!REV29BenchmarkMode() && !rev21a_done) {
      rev21a_done = true;
      mpp->ValidatePressureDerivatives_REV21A(config);
    }

    /*--- REV29D3B: optional thermodynamic validation ---*/

    static bool rev29d3b_done = false;

    const char* rev29d3b_env =
        std::getenv("SU2_REV29D3_THERMO");

    if (!REV29BenchmarkMode() &&
        !rev29d3b_done &&
        rev29d3b_env &&
        std::string(rev29d3b_env) == "1") {

      rev29d3b_done = true;

      mpp->ValidateThermoDerivatives_REV29D3B(config);
    }

    /*--- REV23C: consistent intermediate states ---*/

    const bool reconstructed_i =
        mpp->ReconstructMSWState_REV23C(Ust_i, Vst_i);

    const bool reconstructed_j =
        mpp->ReconstructMSWState_REV23C(Ust_j, Vst_j);

    if (reconstructed_i && reconstructed_j) {

      ProjVelst_i = 0.0;
      ProjVelst_j = 0.0;

      for (unsigned short d = 0; d < nDim; ++d) {

        ProjVelst_i +=
            Vst_i[VEL_INDEX+d]*UnitNormal[d];

        ProjVelst_j +=
            Vst_j[VEL_INDEX+d]*UnitNormal[d];
      }
    }

    mpp->ComputedPdU_MPP_Neutral(Vst_i, dPdUst_i);
    mpp->ComputedPdU_MPP_Neutral(Vst_j, dPdUst_j);

    /*--- REV29D3D2A: diagnostic only; OLD remains active ---*/

    if (rev29_compare_model) {

      ++rev29_calls;

      ComparePressureJacobian_REV29D3D2A(
          Vst_i, dPdUst_i, reconstructed_i);

      ComparePressureJacobian_REV29D3D2A(
          Vst_j, dPdUst_j, reconstructed_j);
    }

    /*--- REV29D3D2B: optional active unified Jacobian ---*/

    static const bool rev29_active_new = []() {

      const char* env =
          std::getenv("SU2_REV29D3D2_ACTIVE_NEW");

      return env && std::string(env) == "1";

    }();

    if (rev29_active_new) {

      if (!reconstructed_i || !reconstructed_j) {

        SU2_MPI::Error(
            "REV29D3D2B: invalid reconstructed MSW state.",
            CURRENT_FUNCTION);
      }

      if (nSpecies != 3 || nDim != 2 || nVar != 7) {

        SU2_MPI::Error(
            "REV29D3D2B: unsupported experimental configuration.",
            CURRENT_FUNCTION);
      }

      /*
       * The Mutation++ override currently does not use
       * the species vib-electronic energy argument.
       */

      static const std::vector<su2double> unused_eves;

      mpp->ComputeThermoDerivatives(
          Vst_i,
          unused_eves,
          dPdUst_i,
          dTdUst_i.data(),
          dTvedUst_i.data());

      mpp->ComputeThermoDerivatives(
          Vst_j,
          unused_eves,
          dPdUst_j,
          dTdUst_j.data(),
          dTvedUst_j.data());

      static bool rev29_active_reported = false;

      if (!rev29_active_reported) {

        rev29_active_reported = true;

        std::cout
            << "[REV29D3D2B_ACTIVE]"
            << " Mode=NEW"
            << " nSpecies=" << nSpecies
            << " nDim=" << nDim
            << " nVar=" << nVar
            << std::endl;
      }
    }


  } else

#endif
  {
    const auto eves_st_i =
        fluidmodel->ComputeSpeciesEve(Vst_i[TVE_INDEX]);

    const auto eves_st_j =
        fluidmodel->ComputeSpeciesEve(Vst_j[TVE_INDEX]);

    fluidmodel->ComputedPdU(Vst_i, eves_st_i, dPdUst_i);
    fluidmodel->ComputedPdU(Vst_j, eves_st_j, dPdUst_j);
  }


  /*--- Flow eigenvalues at i (Lambda+) ---*/
  for (auto iVar = 0; iVar < nSpecies+nDim-1; iVar++)
    Lambda_i[iVar]          = 0.5*(ProjVelst_i + sqrt(ProjVelst_i*ProjVelst_i +
                                                      epsilon*epsilon));
  Lambda_i[nSpecies+nDim-1] = 0.5*(ProjVelst_i + Vst_i[A_INDEX] +
                             sqrt((ProjVelst_i + Vst_i[A_INDEX])*
                                  (ProjVelst_i + Vst_i[A_INDEX])+
                                               epsilon*epsilon));
  Lambda_i[nSpecies+nDim]   = 0.5*(ProjVelst_i - Vst_i[A_INDEX] +
                             sqrt((ProjVelst_i - Vst_i[A_INDEX])*
                                  (ProjVelst_i - Vst_i[A_INDEX])+
                                               epsilon*epsilon));
  Lambda_i[nSpecies+nDim+1] = 0.5*(ProjVelst_i + sqrt(ProjVelst_i*ProjVelst_i +
                                                      epsilon*epsilon));

  /*--- Compute projected P, invP, and Lambda ---*/
  su2double l[MAXNDIM], m[MAXNDIM];
  CreateBasis(UnitNormal,l,m);
  GetPMatrix(Ust_i, Vst_i, dPdUst_i, UnitNormal, l, m, P_Tensor);
  GetPMatrix_inv(Ust_i, Vst_i, dPdUst_i, UnitNormal, l, m, invP_Tensor);

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  check_characteristic(
      Ust_i, Vst_i, dPdUst_i,
      l, Lambda_i, ProjVelst_i, true);

#endif


  /*--- REV20A_MSW_CHECK: diagnostic only ---*/
  {
    static unsigned long rev20a_calls = 0;
    ++rev20a_calls;

    if (rev20a_calls <= 5 ||
        rev20a_calls % 1000000 == 0) {

      su2double errP = 0.0;

      for (unsigned long k = 0; k < nVar; ++k) {
        for (unsigned long l = 0; l < nVar; ++l) {

          su2double product = 0.0;

          for (unsigned long m = 0; m < nVar; ++m)
            product += P_Tensor[k][m] *
                       invP_Tensor[m][l];

          const su2double target =
              (k == l) ? 1.0 : 0.0;

          const su2double error =
              fabs(product - target);

          if (error > errP) errP = error;
        }
      }

      const su2double rho = Vst_i[RHO_INDEX];
      const su2double a = Vst_i[A_INDEX];
      const su2double H = Vst_i[H_INDEX];

      const su2double kappa =
          dPdUst_i[nSpecies+nDim];

      const su2double beta =
          dPdUst_i[nSpecies+nDim+1];

      const su2double eve =
          Ust_i[nSpecies+nDim+1]/rho;

      su2double sumYchi = 0.0;
      su2double vel2 = 0.0;

      for (unsigned long k = 0; k < nSpecies; ++k)
        sumYchi += Vst_i[RHOS_INDEX+k]/rho *
                   dPdUst_i[k];

      for (unsigned long k = 0; k < nDim; ++k)
        vel2 += Vst_i[VEL_INDEX+k] *
                Vst_i[VEL_INDEX+k];

      const su2double achar2 =
          sumYchi + kappa*(H-vel2) + beta*eve;

      const su2double errChar =
          (achar2-a*a)/(a*a);

      /*--- REV22A: dimensionless matrix consistency ---*/

      su2double errPscaled = 0.0;

      unsigned long worstRow = 0;
      unsigned long worstCol = 0;

      auto scaleU = [&](unsigned long k) -> su2double {

        if (k < nSpecies)
          return rho;

        if (k < nSpecies+nDim)
          return rho*a;

        return rho*a*a;
      };

      for (unsigned long k = 0; k < nVar; ++k) {
        for (unsigned long q = 0; q < nVar; ++q) {

          su2double product = 0.0;

          for (unsigned long m = 0; m < nVar; ++m)
            product += P_Tensor[k][m] *
                       invP_Tensor[m][q];

          const su2double target =
              (k == q) ? 1.0 : 0.0;

          const su2double scaledError =
              fabs(product-target) *
              scaleU(q)/scaleU(k);

          if (scaledError > errPscaled) {
            errPscaled = scaledError;
            worstRow = k;
            worstCol = q;
          }
        }
      }

      /*--- REV22A: conservative/primitive consistency ---*/

      su2double rhoU = 0.0;

      for (unsigned long s = 0; s < nSpecies; ++s)
        rhoU += Ust_i[s];

      const su2double errRho =
          fabs(rhoU-rho)/rho;

      su2double errMomentum = 0.0;

      for (unsigned long d = 0; d < nDim; ++d) {

        const su2double momentumU =
            Ust_i[nSpecies+d];

        const su2double momentumV =
            rho*Vst_i[VEL_INDEX+d];

        const su2double error =
            fabs(momentumU-momentumV)/(rho*a);

        if (error > errMomentum)
          errMomentum = error;
      }

      const su2double enthalpyU =
          (Ust_i[nSpecies+nDim] +
           Vst_i[P_INDEX])/rho;

      const su2double errH =
          fabs(enthalpyU-H)/(a*a);

      std::cout
          << "[REV22A_CONSISTENCY]"
          << " Call=" << rev20a_calls
          << " ErrorP_raw=" << errP
          << " ErrorP_scaled=" << errPscaled
          << " WorstRow=" << worstRow
          << " WorstCol=" << worstCol
          << " ErrorChar=" << errChar
          << " ErrorRho=" << errRho
          << " ErrorMomentum=" << errMomentum
          << " ErrorH=" << errH
          << " H_U=" << enthalpyU
          << " H_V=" << H
          << std::endl;


      std::cout
          << "[REV20A_MSW_CHECK]"
          << " Call=" << rev20a_calls
          << " T=" << Vst_i[TVE_INDEX-1]
          << " Tve=" << Vst_i[TVE_INDEX]
          << " rho=" << rho
          << " p=" << Vst_i[P_INDEX]
          << " H=" << H
          << " a2=" << a*a
          << " achar2=" << achar2
          << " kappa=" << kappa
          << " beta=" << beta
          << " rhoCvve=" << Vst_i[nSpecies+nDim+7]
          << " ErrorP=" << errP
          << " ErrorChar=" << errChar
          << std::endl;
    }
  }



  /*--- Projected flux (f+) at i ---*/
  su2double Proj_ModJac_Tensor_i;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      Proj_ModJac_Tensor_i = 0.0;

      /*--- Compute Proj_ModJac_Tensor = P x Lambda+ x inverse P ---*/
      for (auto kVar = 0ul; kVar < nVar; kVar++)
        Proj_ModJac_Tensor_i += P_Tensor[iVar][kVar]*Lambda_i[kVar]*invP_Tensor[kVar][jVar];
      Fc_i[iVar] += Proj_ModJac_Tensor_i*U_i[jVar]*Area;
      if (implicit)
        Jacobian_i[iVar][jVar] += Proj_ModJac_Tensor_i*Area;
    }
  }

  /*--- Flow eigenvalues at j (Lambda-) ---*/
  for (auto iVar = 0; iVar < nSpecies+nDim-1; iVar++)
    Lambda_j[iVar]          = 0.5*(ProjVelst_j - sqrt(ProjVelst_j*ProjVelst_j +
                                                      epsilon*epsilon));
  Lambda_j[nSpecies+nDim-1] = 0.5*(ProjVelst_j + Vst_j[A_INDEX] -
                             sqrt((ProjVelst_j + Vst_j[A_INDEX])*
                                  (ProjVelst_j + Vst_j[A_INDEX])+
                                               epsilon*epsilon));
  Lambda_j[nSpecies+nDim]   = 0.5*(ProjVelst_j - Vst_j[A_INDEX] -
                             sqrt((ProjVelst_j - Vst_j[A_INDEX])*
                                  (ProjVelst_j - Vst_j[A_INDEX])+
                                                epsilon*epsilon)                 );
  Lambda_j[nSpecies+nDim+1] = 0.5*(ProjVelst_j - sqrt(ProjVelst_j*ProjVelst_j+
                                                      epsilon*epsilon));

  /*--- Compute projected P, invP, and Lambda ---*/
  CreateBasis(UnitNormal,l,m);
  GetPMatrix(Ust_j, Vst_j, dPdUst_j, UnitNormal, l, m, P_Tensor);
  GetPMatrix_inv(Ust_j, Vst_j, dPdUst_j, UnitNormal, l, m, invP_Tensor);

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  check_characteristic(
      Ust_j, Vst_j, dPdUst_j,
      l, Lambda_j, ProjVelst_j, false);

#endif


  /*--- Projected flux (f-) ---*/
  su2double Proj_ModJac_Tensor_j;
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    for (auto jVar = 0ul; jVar < nVar; jVar++) {
      Proj_ModJac_Tensor_j = 0.0;

      /*--- Compute Proj_ModJac_Tensor = P x Lambda- x inverse P ---*/
      for (auto kVar = 0ul; kVar < nVar; kVar++)
        Proj_ModJac_Tensor_j += P_Tensor[iVar][kVar]*Lambda_j[kVar]*invP_Tensor[kVar][jVar];
      Fc_j[iVar] += Proj_ModJac_Tensor_j*U_j[jVar]*Area;
      if (implicit)
        Jacobian_j[iVar][jVar] += Proj_ModJac_Tensor_j*Area;
    }
  }

  /*--- Flux splitting ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    Flux[iVar] = Fc_i[iVar]+Fc_j[iVar];
  }

  return ResidualType<>(Flux, Jacobian_i, Jacobian_j);
}
