/*!
 * \file CMutationTCLib.hpp
 * \brief Defines the class for the link to Mutation++ ThermoChemistry library.
 * \author C. Garbacz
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

#pragma once

#include "CNEMOGas.hpp"

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)
#include "mutation++.h"

/*--- REV30A3B1: thermochemical transfer model ---*/
namespace Mutation {
namespace Transfer {
class MillikanWhite;
}
}


/*!
 * \derived class CMutationTCLib
 * \brief Child class for Mutation++ nonequilibrium gas model.
 * \author:  C. Garbacz
 */
class CMutationTCLib : public CNEMOGas {

private:

  std::unique_ptr<Mutation::Mixture> mix; /*!< \brief Pointer to object Mixture from Mutation++ library. */

  /*--- REV30A3B1: validated neutral Ar-H2-H model ---*/
  bool thermochemicalArH2Supported{false};

  std::unique_ptr<Mutation::Transfer::MillikanWhite>
      thermochemical_mwVT;

  /*--- REV30A3B2: conservative source Jacobian ---*/
  void FillThermochemicalJacobian(
      const su2double* V,
      const su2double* dTdU,
      const su2double* dTvedU,
      su2double** val_jacobian,
      bool chemistry);


  vector<su2double> Cv_ks,                /*!< \brief Species specific heats at constant volume. */
  es,                                     /*!< \brief Species energies. */
  omega_vec;                              /*!< \brief Dummy vector for vibrational energy source term. */

  su2double Tref;                         /*!< \brief Reference temperature. */

public:

  /*!
   * \brief Constructor of the class.
   */
  CMutationTCLib(const CConfig* config, unsigned short val_nDim);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CMutationTCLib(void);

  /*!
   * \brief Set mixture therodynamic state.
   * \param[in] rhos - Species partial densities.
   * \param[in] T    - Translational/Rotational temperature.
   * \param[in] Tve  - Vibrational/Electronic temperature.
   */
  void SetTDStateRhosTTv(vector<su2double>& val_rhos, su2double val_temperature, su2double val_temperature_ve) final;

  /*!
   * \brief Get species T-R specific heats at constant volume.
   */
  vector<su2double>& GetSpeciesCvTraRot() final;

  /*!
   * \brief Compute species V-E specific heats at constant volume.
   */
  vector<su2double>& ComputeSpeciesCvVibEle(su2double val_T) final;

  /*!
   * \brief Compute mixture energies (total internal energy and vibrational energy).
   */
  vector<su2double>& ComputeMixtureEnergies() final;

  /*--- REV23C: consistent MSW intermediate state ---*/
  bool ReconstructMSWState_REV23C(
      const su2double* U,
      su2double* V);

    /*--- REV20C: Mutation++ neutral pressure derivatives ---*/
  void ComputedPdU_MPP_Neutral(
      const su2double* V,
      su2double* val_dPdU);

  /*--- REV29D3C2: Mutation++ thermodynamic Jacobian override ---*/
  void ComputeThermoDerivatives(
      const su2double* V,
      const vector<su2double>& val_eves,
      su2double* val_dPdU,
      su2double* val_dTdU,
      su2double* val_dTvedU) override;

  /*--- REV29D3A: consistent neutral thermodynamic Jacobian ---*/
  void ComputeThermoDerivatives_MPP_Neutral(
      const su2double* V,
      su2double* val_dPdU,
      su2double* val_dTdU,
      su2double* val_dTvedU);

  /*--- REV29D3B: independent thermodynamic Jacobian test ---*/
  void ValidateThermoDerivatives_REV29D3B(
      const CConfig* config);

  /*--- REV21A: independent finite-difference test ---*/
  void ValidatePressureDerivatives_REV21A(
      const CConfig* config);


  /*!
   * \brief Compute vector of species V-E energy.
   */
  vector<su2double>& ComputeSpeciesEve(su2double val_T, bool vibe_only = false) final;

  /*!
   * \brief Compute species net production rates.
   */
  vector<su2double>& ComputeNetProductionRates(bool implicit, const su2double *V, const su2double* eve,
                                               const su2double* cvve, const su2double* dTdU, const su2double* dTvedU,
                                               su2double **val_jacobian) final;

  /*!
   * \brief Compute vibrational energy source term.
   */
  su2double ComputeEveSourceTerm() final;

  /*--- REV30A3B2: vibronic source Jacobian ---*/
  void GetEveSourceTermJacobian(
      const su2double* V,
      const su2double* eve,
      const su2double* cvve,
      const su2double* dTdU,
      const su2double* dTvedU,
      su2double** val_jacobian) override;


  /*!
   * \brief Compute species enthalpies.
   */
  vector<su2double>& ComputeSpeciesEnthalpy(su2double val_T, su2double val_Tve, su2double *val_eves) final;

  /*!
   * \brief Get species diffusion coefficients.
   */
  vector<su2double>& GetDiffusionCoeff() final;

  /*!
   * \brief Get viscosity.
   */
  su2double GetViscosity() final;


  /*!
   * \brief Get T-R and V-E thermal conductivities vector.
   */
  vector<su2double>& GetThermalConductivities() final;

  /*!
   * \brief Compute translational and vibrational temperatures vector.
   */
  vector<su2double>& ComputeTemperatures(vector<su2double>& val_rhos, su2double rhoE, su2double rhoEve, su2double rhoEvel, su2double Tve_old) final;

  /*!
   * \brief Get species molar mass.
   */
  vector<su2double>& GetSpeciesMolarMass() final;

  /*!
   * \brief Get reference temperature.
   */
  vector<su2double>& GetRefTemperature() final;

  /*!
   * \brief Get species formation enthalpy.
   */
  vector<su2double>& GetSpeciesFormationEnthalpy() final;

};
#endif
