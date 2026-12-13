#include <cmath>
#include <iostream>
#include <algorithm>
/*!
 * \file CMutationTCLib.cpp
 * \brief Source of the Mutation++ 2T nonequilibrium gas model.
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

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

#include "../../include/fluid/CMutationTCLib.hpp"

/*--- REV30A3B1: validated thermochemical model ---*/
#include "MillikanWhite.h"

#include "../../include/fluid/MPPArH2ConservativeAdapter.hpp"



CMutationTCLib::CMutationTCLib(const CConfig* config, unsigned short val_nDim): CNEMOGas(config, val_nDim){

  Mutation::MixtureOptions opt(gas_model);
  string transport_model;

  /* Allocating memory*/
  Cv_ks.resize(nEnergyEq*nSpecies,0.0);
  es.resize(nEnergyEq*nSpecies,0.0);
  omega_vec.resize(1,0.0);
  CatRecombTable.resize(nSpecies,2) = 0;

  /*--- Set up inputs to define type of mixture in the Mutation++ library ---*/

  /*--- Define transport model ---*/
  if(Kind_TransCoeffModel == TRANSCOEFFMODEL::WILKE)
    transport_model = "Wilke";
  else if (Kind_TransCoeffModel == TRANSCOEFFMODEL::GUPTAYOS)
    transport_model = "Gupta-Yos";
  else if (Kind_TransCoeffModel == TRANSCOEFFMODEL::CHAPMANN_ENSKOG)
    transport_model = "Chapmann-Enskog_LDLT";

  opt.setStateModel("ChemNonEqTTv");
  if (frozen) opt.setMechanism("none");
  opt.setViscosityAlgorithm(transport_model);
  opt.setThermalConductivityAlgorithm(transport_model);

  /* Initialize mixture object */
  mix.reset(new Mutation::Mixture(opt));

  // x1000 to have Molar Mass in kg/kmol
  for(iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    MolarMass[iSpecies] = 1000* mix->speciesMw(iSpecies);

  if (mix->hasElectrons()) { nHeavy = nSpecies-1; nEl = 1; }
  else { nHeavy = nSpecies; nEl = 0; }

  /*--- REV30A3B1: identify the validated neutral model ---*/

  thermochemicalArH2Supported =
      gas_model == "ArH2_87_13_rev29r2"
      && nDim == 2
      && nSpecies == 3
      && nEnergyEq == 2
      && !ionization
      && nEl == 0
      && mix->nSpecies() == 3
      && mix->nEnergyEqns() == 2
      && mix->speciesName(0) == "Ar"
      && mix->speciesName(1) == "H2"
      && mix->speciesName(2) == "H"
      && mix->nReactions() == (frozen ? 0 : 1);

  if (thermochemicalArH2Supported) {

    thermochemical_mwVT.reset(
        new Mutation::Transfer::MillikanWhite(*mix));

    if (thermochemical_mwVT->nVibrators() != 1
        || (*thermochemical_mwVT)[0].index() != 1) {

      SU2_MPI::Error(
          "REV30A3B1: unexpected Millikan-White model.",
          CURRENT_FUNCTION);
    }
  }


  /*--- Set up catalytic recombination table. ---*/
  // Creation/Destruction (+1/-1), Index of monoatomic reactants
  // Monoatomic species (N,O) recombine into diaatomic (N2, O2) species
  if (gas_model == "N2") {
    CatRecombTable(0,0) =  1; CatRecombTable(0,1) = 1; // N2
    CatRecombTable(1,0) = -1; CatRecombTable(1,1) = 1; // N

  } else if (gas_model == "air_5"){
    CatRecombTable(0,0) = -1; CatRecombTable(0,1) = 0; // N
    CatRecombTable(1,0) = -1; CatRecombTable(1,1) = 1; // O
    CatRecombTable(2,0) =  0; CatRecombTable(2,1) = 4; // NO
    CatRecombTable(3,0) =  1; CatRecombTable(3,1) = 0; // N2
    CatRecombTable(4,0) =  1; CatRecombTable(4,1) = 1; // O2

  } else if (gas_model == "air_6") {
    CatRecombTable(0,0) = -1; CatRecombTable(0,1) = 0; // N
    CatRecombTable(1,0) = -1; CatRecombTable(1,1) = 1; // O
    CatRecombTable(2,0) =  0; CatRecombTable(2,1) = 4; // NO
    CatRecombTable(3,0) =  1; CatRecombTable(3,1) = 0; // N2
    CatRecombTable(4,0) =  1; CatRecombTable(4,1) = 1; // O2
    CatRecombTable(5,0) =  0; CatRecombTable(5,1) = 4; // Ar

  } else {
    if (config->GetCatalytic())
      SU2_MPI::Error("Catalytic wall recombination not implemented for specified Mutation gas model.", CURRENT_FUNCTION);
  }

}

CMutationTCLib::~CMutationTCLib(){}

void CMutationTCLib::SetTDStateRhosTTv(vector<su2double>& val_rhos, su2double val_temperature, su2double val_temperature_ve){

  temperatures[0] = val_temperature;
  temperatures[1] = val_temperature_ve;

  T   = temperatures[0];
  Tve = temperatures[1];

  rhos = val_rhos;

  Density = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    Density += rhos[iSpecies];

  Pressure = ComputePressure();

  mix->setState(rhos.data(), temperatures.data(), 1);

}

vector<su2double>& CMutationTCLib::GetSpeciesMolarMass(){

   for(iSpecies = 0; iSpecies < nSpecies; iSpecies++) MolarMass[iSpecies] = 1000* mix->speciesMw(iSpecies); // x1000 to have Molar Mass in kg/kmol

   return MolarMass;
}

vector<su2double>& CMutationTCLib::GetSpeciesCvTraRot(){

   mix->getCvsMass(Cv_ks.data());

   for(iSpecies = 0; iSpecies < nSpecies; iSpecies++) Cvtrs[iSpecies] = Cv_ks[iSpecies];

   return Cvtrs;
}


vector<su2double>& CMutationTCLib::ComputeSpeciesCvVibEle(su2double val_T){

   mix->getCvsMass(Cv_ks.data());

   for(iSpecies = 0; iSpecies < nSpecies; iSpecies++) Cvves[iSpecies] = Cv_ks[nSpecies+iSpecies];

   return Cvves;
}


/*--- REV20C: thermodynamically consistent neutral dPdU ---*/

void CMutationTCLib::ComputedPdU_MPP_Neutral(
    const su2double* V,
    su2double* val_dPdU) {

  const unsigned short T_INDEX = nSpecies;
  const unsigned short TVE_INDEX = nSpecies + 1;
  const unsigned short VEL_INDEX = nSpecies + 2;

  vector<su2double> local_rhos(nSpecies);

  for (unsigned short s = 0; s < nSpecies; ++s)
    local_rhos[s] = V[s];

  const su2double Th = V[T_INDEX];
  const su2double Tv = V[TVE_INDEX];

  /*--- Synchronize the complete thermodynamic state ---*/

  SetTDStateRhosTTv(local_rhos, Th, Tv);

  /*--- Retain original formulation for ionized mixtures ---*/

  if (ionization || nEl != 0) {
    const auto local_eves = ComputeSpeciesEve(Tv);
    CNEMOGas::ComputedPdU(V, local_eves, val_dPdU);
    return;
  }

  /*--- Obtain energies and heat capacities from Mutation++ ---*/

  mix->getEnergiesMass(es.data());
  mix->getCvsMass(Cv_ks.data());

  su2double B = 0.0;
  su2double C = 0.0;
  su2double vel2 = 0.0;

  for (unsigned short s = 0; s < nSpecies; ++s) {

    const su2double Rs = Ru / MolarMass[s];

    B += local_rhos[s] * Rs;
    C += local_rhos[s] * Cv_ks[s];
  }

  for (unsigned short d = 0; d < nDim; ++d)
    vel2 += V[VEL_INDEX+d] * V[VEL_INDEX+d];

  if (!(C > 0.0))
    SU2_MPI::Error(
        "REV20C: non-positive translational heat capacity.",
        CURRENT_FUNCTION);

  const su2double kappa = B / C;

  /*--- Species density derivatives ---*/

  for (unsigned short s = 0; s < nSpecies; ++s) {

    const su2double Rs = Ru / MolarMass[s];

    const su2double e_tr =
        es[s] - es[nSpecies+s];

    val_dPdU[s] =
        Rs*Th + kappa*(0.5*vel2 - e_tr);
  }

  /*--- Momentum derivatives ---*/

  for (unsigned short d = 0; d < nDim; ++d)
    val_dPdU[nSpecies+d] =
        -kappa*V[VEL_INDEX+d];

  /*--- Total and V-E energy derivatives ---*/

  val_dPdU[nSpecies+nDim] = kappa;

  val_dPdU[nSpecies+nDim+1] = -kappa;
}


/*----------------------------------------------------------*/
/* REV29D3A: Thermodynamically consistent neutral Jacobian   */
/* Mutation++ two-temperature model                         */
/*----------------------------------------------------------*/

/*--- REV29D3C2: dispatch to the validated neutral Jacobian ---*/

void CMutationTCLib::ComputeThermoDerivatives(
    const su2double* V,
    const vector<su2double>& /*val_eves*/,
    su2double* val_dPdU,
    su2double* val_dTdU,
    su2double* val_dTvedU) {

  if (V == nullptr ||
      val_dPdU == nullptr ||
      val_dTdU == nullptr ||
      val_dTvedU == nullptr) {

    SU2_MPI::Error(
        "REV29D3C2: invalid thermodynamic Jacobian arrays.",
        CURRENT_FUNCTION);
  }

  ComputeThermoDerivatives_MPP_Neutral(
      V,
      val_dPdU,
      val_dTdU,
      val_dTvedU);
}


void CMutationTCLib::ComputeThermoDerivatives_MPP_Neutral(
    const su2double* V,
    su2double* val_dPdU,
    su2double* val_dTdU,
    su2double* val_dTvedU) {

  /*--- Conservative and primitive indices ---*/

  const unsigned short IT  = nSpecies;
  const unsigned short ITV = nSpecies + 1;
  const unsigned short IV  = nSpecies + 2;

  const unsigned short IE  = nSpecies + nDim;
  const unsigned short IVE = IE + 1;

  /*--- Supported thermodynamic model ---*/

  if (ionization || nEl != 0 || nEnergyEq != 2) {
    SU2_MPI::Error(
        "REV29D3A: neutral two-temperature mixtures only.",
        CURRENT_FUNCTION);
  }

  /*--- Recover species densities ---*/

  vector<su2double> local_rhos(nSpecies, 0.0);

  su2double rho = 0.0;

  for (unsigned short s = 0; s < nSpecies; ++s) {

    local_rhos[s] = V[s];

    if (!std::isfinite(local_rhos[s]) ||
        local_rhos[s] < 0.0) {

      SU2_MPI::Error(
          "REV29D3A: invalid species density.",
          CURRENT_FUNCTION);
    }

    rho += local_rhos[s];
  }

  const su2double Th = V[IT];
  const su2double Tv = V[ITV];

  if (!std::isfinite(rho) || !(rho > 0.0) ||
      !std::isfinite(Th)  || !(Th > 0.0) ||
      !std::isfinite(Tv)  || !(Tv > 0.0)) {

    SU2_MPI::Error(
        "REV29D3A: invalid thermodynamic state.",
        CURRENT_FUNCTION);
  }

  /*--- Synchronize Mutation++ thermodynamic state ---*/

  SetTDStateRhosTTv(local_rhos, Th, Tv);

  /*--- Retrieve species energies and heat capacities ---*/

  mix->getEnergiesMass(es.data());
  mix->getCvsMass(Cv_ks.data());

  su2double B    = 0.0;
  su2double Ctr  = 0.0;
  su2double Cve  = 0.0;
  su2double vel2 = 0.0;

  /*--- Mixture thermodynamic coefficients ---*/

  for (unsigned short s = 0; s < nSpecies; ++s) {

    const su2double Rs = Ru / MolarMass[s];

    B   += local_rhos[s] * Rs;
    Ctr += local_rhos[s] * Cv_ks[s];
    Cve += local_rhos[s] * Cv_ks[nSpecies+s];
  }

  /*--- Velocity squared ---*/

  for (unsigned short d = 0; d < nDim; ++d) {

    const su2double ud = V[IV+d];

    vel2 += ud*ud;
  }

  /*--- Thermodynamic admissibility ---*/

  if (!std::isfinite(B)    || !(B > 0.0)   ||
      !std::isfinite(Ctr)  || !(Ctr > 0.0) ||
      !std::isfinite(Cve)  || !(Cve > 0.0) ||
      !std::isfinite(vel2)) {

    SU2_MPI::Error(
        "REV29D3A: invalid thermodynamic coefficients.",
        CURRENT_FUNCTION);
  }

  /*--- Species density derivatives ---*/

  for (unsigned short s = 0; s < nSpecies; ++s) {

    const su2double Rs = Ru / MolarMass[s];

    const su2double e_ve = es[nSpecies+s];
    const su2double e_tr = es[s] - e_ve;

    val_dTdU[s] =
        (0.5*vel2 - e_tr) / Ctr;

    val_dTvedU[s] =
        -e_ve / Cve;

    val_dPdU[s] =
        Rs*Th + B*val_dTdU[s];
  }

  /*--- Momentum derivatives ---*/

  for (unsigned short d = 0; d < nDim; ++d) {

    const unsigned short j = nSpecies+d;

    val_dTdU[j] =
        -V[IV+d] / Ctr;

    val_dTvedU[j] = 0.0;

    val_dPdU[j] =
        B*val_dTdU[j];
  }

  /*--- Total energy derivatives ---*/

  val_dTdU[IE]   = 1.0 / Ctr;
  val_dTvedU[IE] = 0.0;
  val_dPdU[IE]   = B / Ctr;

  /*--- Vibrational-electronic energy derivatives ---*/

  val_dTdU[IVE]   = -1.0 / Ctr;
  val_dTvedU[IVE] =  1.0 / Cve;
  val_dPdU[IVE]   = -B / Ctr;

  /*--- Final finite-value verification ---*/

  for (unsigned short j = 0; j < IVE+1; ++j) {

    if (!std::isfinite(val_dPdU[j])   ||
        !std::isfinite(val_dTdU[j])   ||
        !std::isfinite(val_dTvedU[j])) {

      SU2_MPI::Error(
          "REV29D3A: non-finite thermodynamic derivative.",
          CURRENT_FUNCTION);
    }
  }
}


/*--- REV21A: independent finite-difference validation ---*/


/*--- REV29D3B: independent thermodynamic Jacobian test ---*/

void CMutationTCLib::ValidateThermoDerivatives_REV29D3B(
    const CConfig* config) {

  if (ionization || nEl != 0 ||
      nSpecies != 3 || nDim != 2 || nEnergyEq != 2) {
    std::cout << "[REV29D3B_SKIP] Unsupported mixture"
              << std::endl;
    return;
  }

  CMutationTCLib test(config, nDim);

  /*--- REV29D3B3:
    Direct species energy / heat-capacity consistency.
    No conservative-to-primitive energy inversion.
  ---*/

  {
    const su2double states[][2] = {
        {300.0,     300.0},
        {1000.0,   1000.0},
        {3000.0,   3000.0},
        {5000.0,   7000.0},
        {8000.0,  10000.0},
        {12000.0, 15000.0},
        {8000.0,   3000.0},
        {12000.0,  6000.0}
    };

    const su2double factors[] = {
        1.0e-3, 1.0e-4, 1.0e-5
    };

    const char* species_names[] = {
        "Ar", "H2", "H"
    };

    vector<su2double> rs(nSpecies, 0.0);

    rs[0] = 1.35;
    rs[1] = 0.0135;
    rs[2] = 1.0e-6;

    unsigned long count = 0;
    unsigned long invalid = 0;

    const auto old_prec = std::cout.precision();
    std::cout.precision(16);

    auto energiesAt =
        [&](su2double Th, su2double Tv)
        -> vector<su2double> {

      test.SetTDStateRhosTTv(rs, Th, Tv);

      vector<su2double> e(2*nSpecies, 0.0);

      test.mix->getEnergiesMass(e.data());

      return e;
    };

    for (unsigned short c = 0; c < 8; ++c) {

      const su2double Th = states[c][0];
      const su2double Tv = states[c][1];

      test.SetTDStateRhosTTv(rs, Th, Tv);

      vector<su2double> cv(2*nSpecies, 0.0);

      test.mix->getCvsMass(cv.data());

      su2double Ctr = 0.0;
      su2double Cve = 0.0;

      for (unsigned short j = 0;
           j < nSpecies; ++j) {

        Ctr += rs[j]*cv[j];
        Cve += rs[j]*cv[nSpecies+j];
      }

      std::cout
          << "[REV29D3B3_CASE]"
          << " Case=" << c+1
          << " Th=" << Th
          << " Tve=" << Tv
          << " Ctr=" << Ctr
          << " Cve=" << Cve
          << std::endl;

      for (const auto factor : factors) {

        const su2double dh = factor*Th;
        const su2double dv = factor*Tv;

        const auto ehp = energiesAt(Th+dh, Tv);
        const auto ehm = energiesAt(Th-dh, Tv);

        const auto evp = energiesAt(Th, Tv+dv);
        const auto evm = energiesAt(Th, Tv-dv);

        su2double CtrFD = 0.0;
        su2double CveFD = 0.0;

        su2double CrossVE = 0.0;
        su2double CrossTR = 0.0;

        for (unsigned short j = 0;
             j < nSpecies; ++j) {

          const unsigned short v = nSpecies+j;

          const su2double dtr_dTh =
              ((ehp[j]-ehp[v]) -
               (ehm[j]-ehm[v]))/(2.0*dh);

          const su2double dve_dTv =
              (evp[v]-evm[v])/(2.0*dv);

          const su2double dve_dTh =
              (ehp[v]-ehm[v])/(2.0*dh);

          const su2double dtr_dTv =
              ((evp[j]-evp[v]) -
               (evm[j]-evm[v]))/(2.0*dv);

          const su2double a[] = {
              cv[j], cv[v], 0.0, 0.0
          };

          const su2double b[] = {
              dtr_dTh, dve_dTv,
              dve_dTh, dtr_dTv
          };

          const char* quantity[] = {
              "detr_dTh",
              "deve_dTv",
              "deve_dTh",
              "detr_dTv"
          };

          CtrFD += rs[j]*dtr_dTh;
          CveFD += rs[j]*dve_dTv;

          CrossVE += rs[j]*dve_dTh;
          CrossTR += rs[j]*dtr_dTv;

          for (unsigned short k = 0;
               k < 4; ++k) {

            const su2double absErr =
                std::abs(a[k]-b[k]);

            const su2double scale =
                std::max(
                    std::max(
                        std::abs(a[k]),
                        std::abs(b[k])),
                    su2double(1.0e-30));

            const su2double relErr =
                absErr/scale;

            const bool finite =
                std::isfinite(a[k]) &&
                std::isfinite(b[k]) &&
                std::isfinite(relErr);

            ++count;

            if (!finite) ++invalid;

            std::cout
                << "[REV29D3B3_SPECIES]"
                << " Case=" << c+1
                << " Species=" << species_names[j]
                << " Quantity=" << quantity[k]
                << " Factor=" << factor
                << " Analytic=" << a[k]
                << " Numerical=" << b[k]
                << " AbsError=" << absErr
                << " RelError=" << relErr
                << " Finite=" << finite
                << std::endl;
          }
        }

        const su2double relCtr =
            std::abs(Ctr-CtrFD) /
            std::max(
                std::max(
                    std::abs(Ctr),
                    std::abs(CtrFD)),
                su2double(1.0e-30));

        const su2double relCve =
            std::abs(Cve-CveFD) /
            std::max(
                std::max(
                    std::abs(Cve),
                    std::abs(CveFD)),
                su2double(1.0e-30));

        std::cout
            << "[REV29D3B3_MIXTURE]"
            << " Case=" << c+1
            << " Factor=" << factor
            << " Ctr=" << Ctr
            << " CtrFD=" << CtrFD
            << " Cve=" << Cve
            << " CveFD=" << CveFD
            << " RelCtr=" << relCtr
            << " RelCve=" << relCve
            << " CrossVE=" << CrossVE
            << " CrossTR=" << CrossTR
            << std::endl;
      }

      test.SetTDStateRhosTTv(rs, Th, Tv);
    }

    std::cout
        << "[REV29D3B3_COMPLETE]"
        << " Expected=288"
        << " Comparisons=" << count
        << " Invalid=" << invalid
        << std::endl;

    std::cout.precision(old_prec);
  }



  const unsigned short nv = nSpecies+nDim+2;
  const unsigned short iE = nSpecies+nDim;
  const unsigned short iVE = iE+1;

  const su2double cases[][2] = {
      {300.0,     300.0},
      {1000.0,   1000.0},
      {3000.0,   3000.0},
      {5000.0,   7000.0},
      {8000.0,  10000.0},
      {12000.0, 15000.0},
      {8000.0,   3000.0},
      {12000.0,  6000.0}
  };

  /*--- REV29D3B6B1:
    Extended conservative perturbation sweep.
    Diagnostic only.
  ---*/

  const su2double factors[] = {
      5.0e-1, 2.0e-1, 1.0e-1,
      5.0e-2, 1.0e-2,
      1.0e-3, 1.0e-4, 1.0e-5
  };

  const char* names[] = {
      "rho_Ar", "rho_H2", "rho_H",
      "rho_uz", "rho_ur", "rho_E", "rho_Eve"
  };

  const char* quantities[] = {
      "Pressure", "Th", "Tve"
  };

  unsigned long comparisons = 0;
  unsigned long invalid = 0;
  unsigned long skipped = 0;

  const auto old_precision = std::cout.precision();
  std::cout.precision(16);

  for (unsigned short icase = 0; icase < 8; ++icase) {

    const su2double Th = cases[icase][0];
    const su2double Tv = cases[icase][1];

    vector<su2double> rs(nSpecies, 0.0);

    rs[0] = 1.35;
    rs[1] = 0.0135;
    rs[2] = 1.0e-6;

    const su2double rho = rs[0]+rs[1]+rs[2];

    const su2double uz = 10.0;
    const su2double ur = 2.0;

    test.SetTDStateRhosTTv(rs, Th, Tv);

    const auto emix = test.ComputeMixtureEnergies();

    vector<su2double> U(nv, 0.0);
    vector<su2double> V(nSpecies+nDim+8, 0.0);

    vector<su2double> dp(nv, 0.0);
    vector<su2double> dt(nv, 0.0);
    vector<su2double> dtv(nv, 0.0);

    for (unsigned short s = 0; s < nSpecies; ++s) {
      U[s] = rs[s];
      V[s] = rs[s];
    }

    U[nSpecies]   = rho*uz;
    U[nSpecies+1] = rho*ur;

    U[iE] = rho*(emix[0]+0.5*(uz*uz+ur*ur));
    U[iVE] = rho*emix[1];

    V[nSpecies]   = Th;
    V[nSpecies+1] = Tv;
    V[nSpecies+2] = uz;
    V[nSpecies+3] = ur;

    test.ComputeThermoDerivatives_MPP_Neutral(
        V.data(), dp.data(), dt.data(), dtv.data());

    const su2double p0 = test.ComputePressure();

    const su2double Ctr = test.ComputerhoCvtr();
    const su2double Cve = test.ComputerhoCvve();


    /*--- REV29D3B6B2:
      Thermodynamic residual Jacobian validation.
      Direct species energy differences.
      No energy inversion.
    ---*/

    {
      const su2double residual_factors[] = {
          1.0e-3, 1.0e-4, 1.0e-5
      };

      auto directEnergies =
          [&](su2double th, su2double tv)
          -> vector<su2double> {

        test.SetTDStateRhosTTv(rs, th, tv);

        vector<su2double> e(2*nSpecies, 0.0);

        test.mix->getEnergiesMass(e.data());

        return e;
      };

      const auto e0 = directEnergies(Th, Tv);

      su2double Bgas = 0.0;

      for (unsigned short j = 0;
           j < nSpecies; ++j) {

        Bgas += rs[j] *
                (test.Ru/test.MolarMass[j]);
      }

      const su2double vel2 = uz*uz + ur*ur;

      for (const auto f : residual_factors) {

        const su2double dh = f*Th;
        const su2double dv = f*Tv;

        const auto ehp = directEnergies(Th+dh, Tv);
        const auto ehm = directEnergies(Th-dh, Tv);

        const auto evp = directEnergies(Th, Tv+dv);
        const auto evm = directEnergies(Th, Tv-dv);

        su2double CtrFD = 0.0;
        su2double CveFD = 0.0;

        su2double CrossTR = 0.0;
        su2double CrossVE = 0.0;

        for (unsigned short j = 0;
             j < nSpecies; ++j) {

          const unsigned short v = nSpecies+j;

          CtrFD += rs[j] *
              ((ehp[j]-ehp[v]) -
               (ehm[j]-ehm[v]))/(2.0*dh);

          CveFD += rs[j] *
              (evp[v]-evm[v])/(2.0*dv);

          CrossTR += rs[j] *
              ((evp[j]-evp[v]) -
               (evm[j]-evm[v]))/(2.0*dv);

          CrossVE += rs[j] *
              (ehp[v]-ehm[v])/(2.0*dh);
        }

        std::cout
            << "[REV29D3B6B2_COEFF]"
            << " Case=" << icase+1
            << " Factor=" << f
            << " B=" << Bgas
            << " CtrFD=" << CtrFD
            << " CveFD=" << CveFD
            << " CrossTR=" << CrossTR
            << " CrossVE=" << CrossVE
            << std::endl;

        for (unsigned short j = 0;
             j < nv; ++j) {

          su2double Dp  = 0.0;
          su2double Dtr = 0.0;
          su2double Dve = 0.0;

          if (j < nSpecies) {

            const su2double Rs =
                test.Ru/test.MolarMass[j];

            const su2double eve =
                e0[nSpecies+j];

            const su2double etr =
                e0[j]-eve;

            Dp  = -Rs*Th;
            Dtr = etr-0.5*vel2;
            Dve = eve;

          } else if (j < iE) {

            Dtr = U[j]/rho;

          } else if (j == iE) {

            Dtr = -1.0;

          } else if (j == iVE) {

            Dtr = 1.0;
            Dve = -1.0;
          }

          const su2double t0[] = {
              dp[j],
              CtrFD*dt[j],
              CveFD*dtv[j]
          };

          const su2double t1[] = {
              -Bgas*dt[j],
              CrossTR*dtv[j],
              CrossVE*dt[j]
          };

          const su2double d[] = {
              Dp, Dtr, Dve
          };

          const char* residual_names[] = {
              "Pressure", "TR", "VE"
          };

          for (unsigned short k = 0;
               k < 3; ++k) {

            const su2double residual =
                t0[k]+t1[k]+d[k];

            const su2double scale =
                std::abs(t0[k]) +
                std::abs(t1[k]) +
                std::abs(d[k]);

            const su2double normalized =
                std::abs(residual) /
                std::max(scale, su2double(1.0e-300));

            const bool finite =
                std::isfinite(residual) &&
                std::isfinite(normalized) &&
                std::isfinite(scale) &&
                std::isfinite(CtrFD) &&
                std::isfinite(CveFD) &&
                CtrFD > 0.0 &&
                CveFD > 0.0;

            std::cout
                << "[REV29D3B6B2_RESIDUAL]"
                << " Case=" << icase+1
                << " Equation=" << residual_names[k]
                << " Variable=" << names[j]
                << " Factor=" << f
                << " Term0=" << t0[k]
                << " Term1=" << t1[k]
                << " D=" << d[k]
                << " Residual=" << residual
                << " Scale=" << scale
                << " Normalized=" << normalized
                << " Finite=" << finite
                << std::endl;
          }
        }
      }

      /*--- Restore original diagnostic state ---*/

      test.SetTDStateRhosTTv(rs, Th, Tv);
    }

    auto thermoFromU =
        [&](const vector<su2double>& Q)
        -> vector<su2double> {

      vector<su2double> r(nSpecies, 0.0);
      su2double density = 0.0;

      for (unsigned short s = 0; s < nSpecies; ++s) {
        r[s] = Q[s];
        density += r[s];
      }

      su2double momentum2 = 0.0;

      for (unsigned short d = 0; d < nDim; ++d)
        momentum2 += Q[nSpecies+d]*Q[nSpecies+d];

      const su2double kinetic =
          0.5*momentum2/density;

      test.SetTDStateRhosTTv(rs, Th, Tv);

      const auto temps = test.ComputeTemperatures(
          r, Q[iE], Q[iVE], kinetic, Tv);

      test.SetTDStateRhosTTv(
          r, temps[0], temps[1]);

      return {
          test.ComputePressure(),
          temps[0],
          temps[1]
      };
    };

    const auto base = thermoFromU(U);

    std::cout
        << "[REV29D3B_CASE]"
        << " Case=" << icase+1
        << " Th=" << Th
        << " Tve=" << Tv
        << " rho=" << rho
        << " Pressure=" << p0
        << " Ctr=" << Ctr
        << " Cve=" << Cve
        << " rhoE=" << U[iE]
        << " rhoEve=" << U[iVE]
        << " P_reconstructed=" << base[0]
        << " Th_reconstructed=" << base[1]
        << " Tve_reconstructed=" << base[2]
        << std::endl;

    for (unsigned short j = 0; j < nv; ++j) {

      for (const auto factor : factors) {

        su2double scale = fabs(U[j]);

        if (j >= nSpecies && j < iE)
          scale = std::max(scale, rho);

        if (j == iE)
          scale = std::max(scale, fabs(p0));

        const su2double delta = factor*scale;

        if (!(delta > 0.0) ||
            !std::isfinite(delta)) {

          skipped += 3;

          std::cout
              << "[REV29D3B_SKIP]"
              << " Case=" << icase+1
              << " Variable=" << names[j]
              << " Factor=" << factor
              << std::endl;

          continue;
        }

        vector<su2double> Up = U;
        vector<su2double> Um = U;

        Up[j] += delta;
        Um[j] -= delta;

        const auto plus = thermoFromU(Up);
        const auto minus = thermoFromU(Um);

        const su2double analytical[] = {
            dp[j], dt[j], dtv[j]
        };

        for (unsigned short k = 0; k < 3; ++k) {

          const su2double numerical =
              (plus[k]-minus[k])/(2.0*delta);

          const su2double abs_error =
              fabs(numerical-analytical[k]);

          const su2double denominator =
              std::max(
                  std::max(fabs(numerical),
                           fabs(analytical[k])),
                  su2double(1.0e-30));

          const su2double rel_error =
              abs_error/denominator;

          const bool finite =
              std::isfinite(numerical) &&
              std::isfinite(analytical[k]) &&
              std::isfinite(rel_error);

          ++comparisons;

          if (!finite) ++invalid;

          std::cout
              << "[REV29D3B_FD]"
              << " Case=" << icase+1
              << " Quantity=" << quantities[k]
              << " Variable=" << names[j]
              << " Factor=" << factor
              << " Delta=" << delta
              << " Analytic=" << analytical[k]
              << " Numerical=" << numerical
              << " Plus=" << plus[k]
              << " Minus=" << minus[k]
              << " AbsError=" << abs_error
              << " RelError=" << rel_error
              << " Finite=" << finite
              << std::endl;
        }
      }
    }
  }

  std::cout
      << "[REV29D3B_COMPLETE]"
      << " Expected=1344"
      << " Comparisons=" << comparisons
      << " Invalid=" << invalid
      << " Skipped=" << skipped
      << std::endl;

  std::cout.precision(old_precision);
}

void CMutationTCLib::ValidatePressureDerivatives_REV21A(
    const CConfig* config) {

  if (ionization || nEl != 0 ||
      nSpecies != 3 || nDim != 2)
    return;

  /*--- Independent thermodynamic object ---*/

  CMutationTCLib test(config, nDim);

  const unsigned short nv = nSpecies+nDim+2;
  const unsigned short iE = nSpecies+nDim;
  const unsigned short iVE = iE+1;

  const su2double cases[][2] = {
      {300.0,   300.0},
      {1000.0,  1000.0},
      {3000.0,  3000.0},
      {5000.0,  7000.0},
      {8000.0, 10000.0},
      {12000.0, 15000.0}
  };

  const auto old_precision = std::cout.precision();
  std::cout.precision(16);

  for (unsigned short icase = 0; icase < 6; ++icase) {

  const su2double Th = cases[icase][0];
  const su2double Tv = cases[icase][1];

  std::cout
      << "[REV21B_CASE]"
      << " Case=" << icase
      << " Th=" << Th
      << " Tve=" << Tv
      << std::endl;


  vector<su2double> rs(nSpecies, 0.0);

  /*--- Controlled neutral test composition ---*/

  rs[0] = 1.35;
  rs[1] = 0.0135;
  rs[2] = 0.000001;

  const su2double rho = rs[0]+rs[1]+rs[2];

  const su2double uz = 10.0;
  const su2double ur = 2.0;

  test.SetTDStateRhosTTv(rs, Th, Tv);

  const auto emix = test.ComputeMixtureEnergies();

  vector<su2double> U(nv, 0.0);
  vector<su2double> V(nSpecies+nDim+8, 0.0);
  vector<su2double> analytical(nv, 0.0);

  for (unsigned short s = 0; s < nSpecies; ++s) {
    U[s] = rs[s];
    V[s] = rs[s];
  }

  U[nSpecies]   = rho*uz;
  U[nSpecies+1] = rho*ur;

  U[iE] = rho*(emix[0]+0.5*(uz*uz+ur*ur));
  U[iVE] = rho*emix[1];

  V[nSpecies]   = Th;
  V[nSpecies+1] = Tv;
  V[nSpecies+2] = uz;
  V[nSpecies+3] = ur;

  test.ComputedPdU_MPP_Neutral(
      V.data(), analytical.data());

  const su2double p0 = test.ComputePressure();

  /*--- Reconstruct pressure from conservative state ---*/

  auto pressureFromU =
      [&](const vector<su2double>& Q) -> su2double {

    vector<su2double> r(nSpecies, 0.0);

    su2double density = 0.0;

    for (unsigned short s = 0; s < nSpecies; ++s) {
      r[s] = Q[s];
      density += r[s];
    }

    su2double momentum2 = 0.0;

    for (unsigned short d = 0; d < nDim; ++d)
      momentum2 += Q[nSpecies+d]*Q[nSpecies+d];

    const su2double kinetic =
        0.5*momentum2/density;

    /*--- Reset inversion starting state ---*/

    test.SetTDStateRhosTTv(rs, Th, Tv);

    const auto temps = test.ComputeTemperatures(
        r, Q[iE], Q[iVE], kinetic, Tv);

    test.SetTDStateRhosTTv(
        r, temps[0], temps[1]);

    return test.ComputePressure();
  };

  const su2double p_reconstructed = pressureFromU(U);

  std::cout
      << "[REV21A_BASE]"
      << " Th=" << Th
      << " Tve=" << Tv
      << " rho=" << rho
      << " p0=" << p0
      << " p_reconstructed=" << p_reconstructed
      << " rhoE=" << U[iE]
      << " rhoEve=" << U[iVE]
      << std::endl;

  const char* names[] = {
      "rho_Ar", "rho_H2", "rho_H",
      "rho_uz", "rho_ur", "rho_E", "rho_Eve"
  };

  const su2double factors[] = {
      1.0e-3, 1.0e-4, 1.0e-5
  };

  for (unsigned short j = 0; j < nv; ++j) {

    for (const auto factor : factors) {

      su2double scale = fabs(U[j]);

      if (j >= nSpecies && j < iE)
        scale = std::max(scale, rho);

      if (j == iE)
        scale = std::max(scale, p0);

      if (j == iVE)
        scale = fabs(U[j]);

      const su2double delta = factor*scale;

      if (!(delta > 0.0)) {
        std::cout
            << "[REV21A_SKIP]"
            << " Variable=" << names[j]
            << " Reason=zero_perturbation"
            << std::endl;
        continue;
      }

      vector<su2double> Up = U;
      vector<su2double> Um = U;

      Up[j] += delta;
      Um[j] -= delta;

      const su2double pp = pressureFromU(Up);
      const su2double pm = pressureFromU(Um);

      const su2double numerical =
          (pp-pm)/(2.0*delta);

      const su2double abs_error =
          fabs(numerical-analytical[j]);

      const su2double denominator =
          std::max(
              std::max(fabs(numerical),
                       fabs(analytical[j])),
              su2double(1.0e-30));

      const su2double rel_error =
          abs_error/denominator;

      std::cout
          << "[REV21A_FD]"
          << " Variable=" << names[j]
          << " Factor=" << factor
          << " Delta=" << delta
          << " Analytic=" << analytical[j]
          << " Numerical=" << numerical
          << " Pplus=" << pp
          << " Pminus=" << pm
          << " DeltaP=" << pp-pm
          << " AbsError=" << abs_error
          << " RelError=" << rel_error
          << std::endl;
    }
  }

  } // REV21B temperature loop

  std::cout.precision(old_precision);

  std::cout
      << "[REV21B_COMPLETE]"
      << std::endl;
}

vector<su2double>& CMutationTCLib::ComputeMixtureEnergies(){

  SetTDStateRhosTTv(rhos, T, Tve);

  mix->mixtureEnergies(energies.data());

  return energies;
}

vector<su2double>& CMutationTCLib::ComputeSpeciesEve(su2double val_T, bool vibe_only){

  SetTDStateRhosTTv(rhos, T, val_T);

  mix->getEnergiesMass(es.data());

  for(iSpecies = 0; iSpecies < nSpecies; iSpecies++) eves[iSpecies] = es[nSpecies+iSpecies];

  return eves;
}

vector<su2double>& CMutationTCLib::ComputeNetProductionRates(bool implicit, const su2double *V, const su2double* eve,
                                               const su2double* cvve, const su2double* dTdU, const su2double* dTvedU,
                                               su2double **val_jacobian){

  mix->netProductionRates(ws.data());

  /*--- REV30A3B2: chemistry source Jacobian ---*/
  if (implicit) {
    FillThermochemicalJacobian(
        V, dTdU, dTvedU,
        val_jacobian, true);
  }

  return ws;
}

su2double CMutationTCLib::ComputeEveSourceTerm(){

  mix->energyTransferSource(omega_vec.data());

  omega = omega_vec[0];

  return omega;
}

/*--- REV30A3B2: vibronic source Jacobian ---*/

/*--- REV30A3B3: analytical conservative source Jacobian ---*/

void CMutationTCLib::FillThermochemicalJacobian(
    const su2double* V,
    const su2double* dTdU,
    const su2double* dTvedU,
    su2double** val_jacobian,
    bool chemistry)
{
  namespace Kernel = MPPArH2Thermochemical;
  namespace Adapter = MPPArH2ConservativeAdapter;

  /*--- Restrict to the validated neutral 2D model. ---*/

  if (!thermochemicalArH2Supported ||
      !thermochemical_mwVT ||
      !mix ||
      nSpecies != 3 ||
      nDim != 2) {

    SU2_MPI::Error(
        "REV30A3B3: unsupported thermochemical model.",
        CURRENT_FUNCTION);
  }

  /*--- Check input pointers. ---*/

  if (!V || !dTdU || !dTvedU || !val_jacobian) {

    SU2_MPI::Error(
        "REV30A3B3: null Jacobian input.",
        CURRENT_FUNCTION);
  }

  constexpr std::size_t N = 7;

  const bool reactive = !frozen;

  /*--- Check destination rows. ---*/

  if (chemistry) {

    for (std::size_t i = 0; i < 3; ++i) {

      if (!val_jacobian[i]) {

        SU2_MPI::Error(
            "REV30A3B3: null chemistry Jacobian row.",
            CURRENT_FUNCTION);
      }
    }

  } else {

    if (!val_jacobian[N-1]) {

      SU2_MPI::Error(
          "REV30A3B3: null VE Jacobian row.",
          CURRENT_FUNCTION);
    }
  }

  /*--- Construct the primitive thermochemical state. ---*/

  Kernel::State W{};

  for (std::size_t i = 0; i < 3; ++i)
    W[i] = V[i];

  W[3] = V[nSpecies];
  W[4] = V[nSpecies+1];

  for (double value : W) {

    if (!(value > 0.0) ||
        !std::isfinite(value)) {

      SU2_MPI::Error(
          "REV30A3B3: invalid primitive thermochemical state.",
          CURRENT_FUNCTION);
    }
  }

  /*--- Molecular weights in kg/mol. ---*/

  Kernel::Source mw{};

  for (std::size_t i = 0; i < 3; ++i) {

    mw[i] = mix->speciesMw(i);

    if (!(mw[i] > 0.0) ||
        !std::isfinite(mw[i])) {

      SU2_MPI::Error(
          "REV30A3B3: invalid molecular weight.",
          CURRENT_FUNCTION);
    }
  }

  /*--- Copy conservative thermodynamic derivatives. ---*/

  std::array<double,N> dT{};
  std::array<double,N> dTv{};

  for (std::size_t j = 0; j < N; ++j) {

    dT[j] = dTdU[j];
    dTv[j] = dTvedU[j];

    if (!std::isfinite(dT[j]) ||
        !std::isfinite(dTv[j])) {

      SU2_MPI::Error(
          "REV30A3B3: non-finite thermodynamic derivative.",
          CURRENT_FUNCTION);
    }
  }

  try {

    /*--- Analytical primitive source Jacobian. ---*/

    const auto thermo =
        Kernel::analytical_thermochemical_jacobian(
            *mix,
            *thermochemical_mwVT,
            W,
            mw,
            reactive);

    /*--- Conservative chain-rule transformation. ---*/

    const auto result =
        Adapter::transform<N>(
            thermo.jac,
            dT,
            dTv,
            reactive);

    /*--- Transfer only the requested source rows. ---*/

    if (chemistry) {

      for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < N; ++j)
          val_jacobian[i][j] =
              result.chemistry[i][j];

    } else {

      for (std::size_t j = 0; j < N; ++j)
        val_jacobian[N-1][j] =
            result.energyVE[N-1][j];
    }

  } catch (const std::exception& e) {

    SU2_MPI::Error(
        std::string("REV30A3B3: ") + e.what(),
        CURRENT_FUNCTION);
  }
}


void CMutationTCLib::GetEveSourceTermJacobian(
    const su2double* V,
    const su2double* eve,
    const su2double* cvve,
    const su2double* dTdU,
    const su2double* dTvedU,
    su2double** val_jacobian)
{
  FillThermochemicalJacobian(
      V, dTdU, dTvedU,
      val_jacobian, false);
}


vector<su2double>& CMutationTCLib::ComputeSpeciesEnthalpy(su2double val_T, su2double val_Tve, su2double *val_eves){

  mix->getEnthalpiesMass(hs.data());

  return hs;
}

vector<su2double>& CMutationTCLib::GetDiffusionCoeff(){

  mix->averageDiffusionCoeffs(DiffusionCoeff.data());

  return DiffusionCoeff;
}

su2double CMutationTCLib::GetViscosity(){

  Mu = mix->viscosity();

  return Mu;
}

vector<su2double>& CMutationTCLib::GetThermalConductivities(){

  mix->frozenThermalConductivityVector(ThermalConductivities.data());

  return ThermalConductivities;
}


/*--- REV23C: reconstruct primitive variables from Ustar ---*/

bool CMutationTCLib::ReconstructMSWState_REV23C(
    const su2double* U,
    su2double* V) {

  // Restrict this implementation to neutral mixtures.
  if (ionization || nEl != 0)
    return false;

  const unsigned short IT   = nSpecies;
  const unsigned short ITV  = nSpecies + 1;
  const unsigned short IV   = nSpecies + 2;
  const unsigned short IP   = nSpecies + nDim + 2;
  const unsigned short IRHO = IP + 1;
  const unsigned short IH   = IP + 2;
  const unsigned short IA   = IP + 3;
  const unsigned short ICVT = IP + 4;
  const unsigned short ICVV = IP + 5;

  const unsigned short IE   = nSpecies + nDim;
  const unsigned short IEV  = IE + 1;

  vector<su2double> local_rhos(nSpecies, 0.0);

  su2double rho = 0.0;

  for (unsigned short s = 0; s < nSpecies; ++s) {

    if (!std::isfinite(U[s]) || U[s] < 0.0)
      SU2_MPI::Error(
          "REV23C: invalid species density",
          CURRENT_FUNCTION);

    local_rhos[s] = U[s];
    V[s] = U[s];
    rho += U[s];
  }

  if (!(rho > 0.0) || !std::isfinite(rho))
    SU2_MPI::Error(
        "REV23C: invalid mixture density",
        CURRENT_FUNCTION);

  V[IRHO] = rho;

  su2double vel2 = 0.0;

  for (unsigned short d = 0; d < nDim; ++d) {

    V[IV+d] = U[nSpecies+d]/rho;

    vel2 += V[IV+d]*V[IV+d];
  }

  const su2double rhoEvel = 0.5*rho*vel2;

  const su2double Tv_old = V[ITV];

  // Recover both temperatures from conservative energies.

  const auto& temp = ComputeTemperatures(
      local_rhos,
      U[IE],
      U[IEV],
      rhoEvel,
      Tv_old);

  const su2double Th = temp[0];
  const su2double Tv = temp[1];

  if (!std::isfinite(Th) ||
      !std::isfinite(Tv) ||
      Th <= 50.0 || Th >= 8.0E4 ||
      Tv <= 50.0 || Tv >= 8.0E4)

    SU2_MPI::Error(
        "REV23C: invalid reconstructed temperatures",
        CURRENT_FUNCTION);

  V[IT]  = Th;
  V[ITV] = Tv;

  // Synchronize the Mutation++ thermodynamic state.

  SetTDStateRhosTTv(local_rhos, Th, Tv);

  // Evaluate both thermal capacity contributions.

  mix->getCvsMass(Cv_ks.data());

  su2double rhoCvtr = 0.0;
  su2double rhoCvve = 0.0;

  for (unsigned short s = 0; s < nSpecies; ++s) {

    rhoCvtr += local_rhos[s]*Cv_ks[s];

    rhoCvve += local_rhos[s]*Cv_ks[nSpecies+s];
  }

  if (!(rhoCvtr > 0.0) ||
      !(rhoCvve > 0.0) ||
      !std::isfinite(rhoCvtr) ||
      !std::isfinite(rhoCvve))

    SU2_MPI::Error(
        "REV23C: invalid heat capacities",
        CURRENT_FUNCTION);

  V[ICVT] = rhoCvtr;
  V[ICVV] = rhoCvve;

  V[IP] = ComputePressure();

  V[IA] = ComputeSoundSpeed();

  V[IH] = (U[IE] + V[IP])/rho;

  if (!(V[IP] > 0.0) ||
      !(V[IA] > 0.0) ||
      !std::isfinite(V[IP]) ||
      !std::isfinite(V[IA]) ||
      !std::isfinite(V[IH]))

    SU2_MPI::Error(
        "REV23C: invalid reconstructed state",
        CURRENT_FUNCTION);

  return true;
}

vector<su2double>& CMutationTCLib::ComputeTemperatures(vector<su2double>& val_rhos, su2double rhoE, su2double rhoEve, su2double rhoEvel, su2double Tve_old){

  rhos = val_rhos;

  energies[0] = rhoE - rhoEvel;
  energies[1] = rhoEve;

  mix->setState(rhos.data(), energies.data(), 0);

  mix->getTemperatures(temperatures.data());

  T   = temperatures[0];
  Tve = temperatures[1];

  return temperatures;
}

vector<su2double>& CMutationTCLib::GetRefTemperature() {

  Tref = mix->standardStateT();

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) Ref_Temperature[iSpecies] = Tref;

  return Ref_Temperature;
}

vector<su2double>& CMutationTCLib::GetSpeciesFormationEnthalpy() {

   vector<su2double> hf_RT; hf_RT.resize(nSpecies,0.0);

   Tref = mix->standardStateT();

   mix->speciesHOverRT(Tref, Tref, Tref, Tref, Tref, NULL, NULL, NULL, NULL, NULL, hf_RT.data());

   for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) Enthalpy_Formation[iSpecies] = hf_RT[iSpecies]*(RuSI*Tref*1000.0)/MolarMass[iSpecies];

   return Enthalpy_Formation;
}
#endif
