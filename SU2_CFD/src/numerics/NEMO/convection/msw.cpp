
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <sstream>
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

  /*--- Set parameters in the numerical method ---*/
  const su2double epsilon = 0.0;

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
