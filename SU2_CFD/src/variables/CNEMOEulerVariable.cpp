/*!
 * \file CNEMOEulerVariable.cpp
 * \brief Definition of the solution fields.
 * \author C. Garbacz, W. Maier, S.R. Copeland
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

#include "../../include/variables/CNEMOEulerVariable.hpp"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <algorithm>
#include <limits>
#include <vector>
#include <atomic>


CNEMOEulerVariable::CNEMOEulerVariable(su2double val_pressure,
                                       const su2double *val_massfrac,
                                       const su2double *val_mach,
                                       su2double val_temperature,
                                       su2double val_temperature_ve,
                                       unsigned long npoint,
                                       unsigned long ndim,
                                       unsigned long nvar,
                                       unsigned long nvarprim,
                                       unsigned long nvarprimgrad,
                                       const CConfig *config,
                                       CNEMOGas *fluidmodel)
  : CFlowVariable(npoint, ndim, nvar, nvarprim, nvarprimgrad, config),
    indices(ndim, config->GetnSpecies()),
    implicit(config->GetKind_TimeIntScheme_Flow() == EULER_IMPLICIT) {

  unsigned short iDim, iSpecies;

  const bool dual_time = (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST) ||
                         (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND);
  const bool classical_rk4 = (config->GetKind_TimeIntScheme_Flow() == CLASSICAL_RK4_EXPLICIT);

  /*--- Setting variable amounts ---*/

  nSpecies        = config->GetnSpecies();
  RHOS_INDEX      = 0;
  T_INDEX         = nSpecies;
  TVE_INDEX       = nSpecies+1;
  VEL_INDEX       = nSpecies+2;
  P_INDEX         = nSpecies+nDim+2;
  RHO_INDEX       = nSpecies+nDim+3;
  H_INDEX         = nSpecies+nDim+4;
  A_INDEX         = nSpecies+nDim+5;
  RHOCVTR_INDEX   = nSpecies+nDim+6;
  RHOCVVE_INDEX   = nSpecies+nDim+7;
  LAM_VISC_INDEX  = nSpecies+nDim+8;
  EDDY_VISC_INDEX = nSpecies+nDim+9;

  /*--- Set monoatomic flag ---*/
  if (config->GetMonoatomic()) {
    monoatomic = true;
    Tve_Freestream = config->GetTemperature_ve_FreeStream();
  }

  /*--- Size Grad_AuxVar for axiysmmetric ---*/
  if (config->GetAxisymmetric()){
    nAuxVar = 3;
    Grad_AuxVar.resize(nPoint,nAuxVar,nDim,0.0);
    AuxVar.resize(nPoint,nAuxVar) = su2double(0.0);
  }

  /*--- Primitive and secondary variables ---*/
  Primitive_Aux.resize(nPoint,nPrimVar) = su2double(0.0);
  Secondary.resize(nPoint,nPrimVar) = su2double(0.0);

  dPdU.resize(nPoint, nVar)      = su2double(0.0);
  dTdU.resize(nPoint, nVar)      = su2double(0.0);
  dTvedU.resize(nPoint, nVar)    = su2double(0.0);
  Cvves.resize(nPoint, nSpecies) = su2double(0.0);
  eves.resize(nPoint, nSpecies)  = su2double(0.0);
  Gamma.resize(nPoint)           = su2double(0.0);

  /*--- Set mixture state ---*/
  fluidmodel->SetTDStatePTTv(val_pressure, val_massfrac, val_temperature, val_temperature_ve);

  /*--- Compute necessary quantities ---*/
  const su2double rho = fluidmodel->GetDensity();
  const su2double soundspeed = fluidmodel->ComputeSoundSpeed();
  const su2double sqvel = GeometryToolbox::SquaredNorm(nDim, val_mach) * pow(soundspeed,2);
  const auto& energies = fluidmodel->ComputeMixtureEnergies();

  /*--- Loop over all points --*/
  for(unsigned long iPoint = 0; iPoint < nPoint; ++iPoint){

    /*--- Initialize Solution & Solution_Old vectors ---*/
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
      Solution(iPoint,iSpecies)     = rho*val_massfrac[iSpecies];
    for (iDim = 0; iDim < nDim; iDim++)
      Solution(iPoint,nSpecies+iDim)     = rho*val_mach[iDim]*soundspeed;

    Solution(iPoint,nSpecies+nDim)       = rho*(energies[0]+0.5*sqvel);
    Solution(iPoint,nSpecies+nDim+1)     = rho*(energies[1]);
  }

  Solution_Old = Solution;

  if (classical_rk4) Solution_New = Solution;

  /*--- Allocate and initializate solution for dual time strategy ---*/

  if (dual_time) {
    Solution_time_n = Solution;
    Solution_time_n1 = Solution;
  }

}

void CNEMOEulerVariable::SetVelocity2(unsigned long iPoint) {

  unsigned short iDim;

  Velocity2(iPoint) = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    Primitive(iPoint,VEL_INDEX+iDim) = Solution(iPoint,nSpecies+iDim) / Primitive(iPoint,RHO_INDEX);
    Velocity2(iPoint) +=  Solution(iPoint,nSpecies+iDim)*Solution(iPoint,nSpecies+iDim)
        / (Primitive(iPoint,RHO_INDEX)*Primitive(iPoint,RHO_INDEX));
  }
}

bool CNEMOEulerVariable::SetPrimVar(unsigned long iPoint, CFluidModel *FluidModel) {

  unsigned short iVar;

  fluidmodel = static_cast<CNEMOGas*>(FluidModel);

  /*--- Convert conserved to primitive variables ---*/
  bool nonPhys = Cons2PrimVar(Solution[iPoint], Primitive[iPoint],
                              dPdU[iPoint], dTdU[iPoint], dTvedU[iPoint], eves[iPoint], Cvves[iPoint]);

  /*--- Reset solution to previous one, if nonphys ---*/
  if (nonPhys) {
    for (iVar = 0; iVar < nVar; iVar++)
      Solution(iPoint,iVar) = Solution_Old(iPoint,iVar);

    /*--- Recompute Primitive from previous solution ---*/
    Cons2PrimVar(Solution[iPoint], Primitive[iPoint],
                   dPdU[iPoint], dTdU[iPoint], dTvedU[iPoint], eves[iPoint], Cvves[iPoint]);
  }

  /*--- Set additional point quantities ---*/
  Gamma(iPoint) = fluidmodel->ComputeGamma();

  SetVelocity2(iPoint);

  return nonPhys;
}

bool CNEMOEulerVariable::Cons2PrimVar(su2double *U, su2double *V,
                                      su2double *val_dPdU, su2double *val_dTdU,
                                      su2double *val_dTvedU, su2double *val_eves,
                                      su2double *val_Cvves) {

  unsigned short iDim, iSpecies;
  su2double Tmin, Tmax, Tvemin, Tvemax;
  vector<su2double> rhos;

  rhos.resize(nSpecies,0.0);

  /*--- Conserved & primitive vector layout ---*/
  // U:  [rho1, ..., rhoNs, rhou, rhov, rhow, rhoe, rhoeve]^T
  // V: [rho1, ..., rhoNs, T, Tve, u, v, w, P, rho, h, a, rhoCvtr, rhoCvve]^T

  /*--- Set booleans ---*/
  bool nonPhys = false;

  /*--- Set temperature clipping values ---*/
  Tmin   = 50.0; Tmax   = 8E4;
  Tvemin = 50.0; Tvemax = 8E4;

  /*--- Rename variables for convenience ---*/
  su2double rhoE   = U[nSpecies+nDim];     // Density * energy [J/m3]
  su2double rhoEve = U[nSpecies+nDim+1];   // Density * energy_ve [J/m3]

  /*--- Assign species & mixture density ---*/
  // Note: if any species densities are < 0, these values are re-assigned
  //       in the primitive AND conserved vectors to ensure positive density
  V[RHO_INDEX] = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    if (U[iSpecies] < 0.0) {
      U[iSpecies]            = 1E-20;
      V[RHOS_INDEX+iSpecies] = 1E-20;
      rhos[iSpecies]         = 1E-20;
    //nonPhys                = true;
    } else {
      V[RHOS_INDEX+iSpecies] = U[iSpecies];
      rhos[iSpecies]         = U[iSpecies];
    }
    V[RHO_INDEX]            += U[iSpecies];
  }

  // Rename for convenience
  su2double rho = V[RHO_INDEX];

  /*--- Assign velocity^2 ---*/
  su2double sqvel = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    V[VEL_INDEX+iDim] = U[nSpecies+iDim]/V[RHO_INDEX];
    sqvel            += V[VEL_INDEX+iDim]*V[VEL_INDEX+iDim];
  }

  /*--- Assign temperatures ---*/
  const su2double Tve_old = V[TVE_INDEX];
  const auto& T = fluidmodel->ComputeTemperatures(rhos, rhoE, rhoEve, 0.5*rho*sqvel, Tve_old);

  /*--- Temperatures ---*/
  V[T_INDEX]   = T[0];
  V[TVE_INDEX] = T[1];

  // Determine if the temperature lies within the acceptable range
  if (V[T_INDEX] <= Tmin)      { nonPhys = true; return nonPhys;}
  if (V[T_INDEX] >= Tmax) { nonPhys = true; return nonPhys;}
  else if (V[T_INDEX] != V[T_INDEX]){ nonPhys = true; return nonPhys;}

  if (!monoatomic){
    if (V[TVE_INDEX] <= Tvemin)      { nonPhys = true; return nonPhys;}
    if (V[TVE_INDEX] >= Tvemax) { nonPhys = true; return nonPhys;}
    else if (V[TVE_INDEX] != V[TVE_INDEX]){ nonPhys = true; return nonPhys;}
  }
  else {V[TVE_INDEX] = Tve_Freestream;}

  // Determine other properties of the mixture at the current state
  fluidmodel->SetTDStateRhosTTv(rhos, V[T_INDEX], V[TVE_INDEX]);

  const auto& cvves = fluidmodel->ComputeSpeciesCvVibEle(V[TVE_INDEX]);
  vector<su2double> eves  = fluidmodel->ComputeSpeciesEve(V[TVE_INDEX]);

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    val_eves[iSpecies]  = eves[iSpecies];
    val_Cvves[iSpecies] = cvves[iSpecies];
  }

  V[RHOCVTR_INDEX] = fluidmodel->ComputerhoCvtr();
  V[RHOCVVE_INDEX] = fluidmodel->ComputerhoCvve();

  /*--- Pressure ---*/
  V[P_INDEX] = fluidmodel->ComputePressure();

  if (V[P_INDEX] < 0.0) {
    V[P_INDEX] = 1E-20;
    nonPhys = true;
  }

  /*--- Partial derivatives of pressure and temperature ---*/
  if(implicit){

    /*--- REV29D3C2: model-specific thermodynamic Jacobian ---*/

    fluidmodel->ComputeThermoDerivatives(
        V,
        eves,
        val_dPdU,
        val_dTdU,
        val_dTvedU);
  }


  /*--- REV29D3C3A: explicit thermodynamic Jacobian diagnostic ---*/

  const char* rev29_nodal_env =
      std::getenv("SU2_REV29D3C_NODAL");

  if (!implicit && !nonPhys &&
      rev29_nodal_env != nullptr &&
      std::strcmp(rev29_nodal_env, "1") == 0) {

    const unsigned short IE = nSpecies + nDim;
    const unsigned short IVE = IE + 1;

    const su2double nan_value =
        std::numeric_limits<double>::quiet_NaN();

    vector<su2double> jp(nVar, nan_value);
    vector<su2double> jt(nVar, nan_value);
    vector<su2double> jtv(nVar, nan_value);

    fluidmodel->ComputeThermoDerivatives(
        V,
        eves,
        jp.data(),
        jt.data(),
        jtv.data());

    const su2double Ctr = V[RHOCVTR_INDEX];
    const su2double Cve = V[RHOCVVE_INDEX];

    const su2double B = V[P_INDEX] / V[T_INDEX];

    unsigned long nonfinite = 0;
    unsigned long identity_errors = 0;

    for (unsigned short j = 0; j < nVar; ++j) {

      if (!std::isfinite(jp[j]))  ++nonfinite;
      if (!std::isfinite(jt[j]))  ++nonfinite;
      if (!std::isfinite(jtv[j])) ++nonfinite;
    }

    auto close = [](su2double a, su2double b) {

      if (!std::isfinite(a) || !std::isfinite(b))
        return false;

      const su2double scale =
          std::max(std::abs(a), std::abs(b));

      return std::abs(a-b) <=
             1.0e-12 + 1.0e-9*scale;
    };

    const bool valid_cv =
        std::isfinite(Ctr) && Ctr > 0.0 &&
        std::isfinite(Cve) && Cve > 0.0;

    const bool valid_B =
        std::isfinite(B) && B > 0.0;

    if (valid_cv && valid_B) {

      if (!close(jt[IE], 1.0/Ctr))
        ++identity_errors;

      if (!close(jt[IVE], -1.0/Ctr))
        ++identity_errors;

      if (!close(jtv[IVE], 1.0/Cve))
        ++identity_errors;

      if (!close(jp[IE], B/Ctr))
        ++identity_errors;

      if (!close(jp[IVE], -B/Ctr))
        ++identity_errors;

      if (!close(jt[IE] + jt[IVE], 0.0))
        ++identity_errors;

      if (!close(jp[IE] + jp[IVE], 0.0))
        ++identity_errors;

      if (jtv[IE] != 0.0)
        ++identity_errors;

      for (unsigned short d = 0; d < nDim; ++d) {

        const unsigned short j = nSpecies+d;

        if (jtv[j] != 0.0)
          ++identity_errors;

        if (!close(jt[j], -V[VEL_INDEX+d]/Ctr))
          ++identity_errors;

        if (!close(jp[j], B*jt[j]))
          ++identity_errors;
      }
    }

    static std::atomic<unsigned long> evaluations{0};

    const unsigned long count = ++evaluations;

    const bool failed =
        nonfinite != 0 ||
        identity_errors != 0 ||
        !valid_cv ||
        !valid_B;

    if (count <= 10 || failed || count % 10000 == 0) {

      std::cout
          << "[REV29D3C3A_NODAL]"
          << " Evaluation=" << count
          << " Th=" << V[T_INDEX]
          << " Tve=" << V[TVE_INDEX]
          << " Pressure=" << V[P_INDEX]
          << " Ctr=" << Ctr
          << " Cve=" << Cve
          << " B=" << B
          << " dTh_dE=" << jt[IE]
          << " dTh_dEve=" << jt[IVE]
          << " dTve_dEve=" << jtv[IVE]
          << " dp_dE=" << jp[IE]
          << " dp_dEve=" << jp[IVE]
          << " NonFinite=" << nonfinite
          << " InvalidCv=" << !valid_cv
          << " InvalidB=" << !valid_B
          << " IdentityErrors=" << identity_errors
          << " Status=" << (failed ? "FAIL" : "PASS")
          << std::endl;
    }
  }

  /*--- Sound speed ---*/
  V[A_INDEX] = fluidmodel->ComputeSoundSpeed();

  /*--- Enthalpy ---*/
  V[H_INDEX] = (U[nSpecies+nDim] + V[P_INDEX])/V[RHO_INDEX];

  return nonPhys;
}
