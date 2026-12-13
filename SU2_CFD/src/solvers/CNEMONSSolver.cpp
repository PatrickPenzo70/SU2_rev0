
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>
#include <set>
#include <algorithm>
#include "../../include/fluid/CMutationTCLib.hpp"

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)
#include "../../../PRIMO_TEST/REV30A4/src/validate_runtime.hpp"
#include "../../../PRIMO_TEST/REV30A4B/src/validate_mesh_runtime.hpp"
#endif


#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <vector>
#include <stdexcept>

/*!
 * \file CNEMONSSolver.cpp
 * \brief Headers of the CNEMONSSolver class
 * \author S. R. Copeland, F. Palacios, W. Maier.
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

#include "../../include/solvers/CNEMONSSolver.hpp"
#include "../../include/variables/CNEMONSVariable.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CFVMFlowSolverBase.inl"

/*--- Explicit instantiation of the parent class of CNEMOEulerSolver,
 *    to spread the compilation over two cpp files. ---*/
template class CFVMFlowSolverBase<CNEMOEulerVariable, ENUM_REGIME::COMPRESSIBLE>;

CNEMONSSolver::CNEMONSSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh) :
               CNEMOEulerSolver(geometry, config, iMesh, true) {
  SU2_ZONE_SCOPED

  Viscosity_Inf      = config->GetViscosity_FreeStreamND();
  Prandtl_Lam        = config->GetPrandtl_Lam();
  Prandtl_Turb       = config->GetPrandtl_Turb();

  /*--- Initialize the secondary values for direct derivative approximations ---*/
  switch(config->GetDirectDiff()) {
    case D_VISCOSITY:
      SU2_TYPE::SetDerivative(Viscosity_Inf, 1.0);
      break;
    default:
      /*--- Already done upstream. ---*/
      break;
  }

}

void CNEMONSSolver::Preprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config, unsigned short iMesh,
                              unsigned short iRKStep, unsigned short RunTime_EqSystem, bool Output) {
  SU2_ZONE_SCOPED

  const auto InnerIter = config->GetInnerIter();
  const bool limiter = (config->GetKind_SlopeLimit_Flow() != LIMITER::NONE) && (InnerIter <= config->GetLimiterIter());
  const bool van_albada = config->GetKind_SlopeLimit_Flow() == LIMITER::VAN_ALBADA_EDGE;
  const bool muscl = config->GetMUSCL_Flow() && (iMesh == MESH_0);
  const bool center = config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED;
  const bool wall_functions = config->GetWall_Functions();

  /*--- Common preprocessing steps (implemented by CNEMOEulerSolver) ---*/

  CommonPreprocessing(geometry, solver_container, config, iMesh, iRKStep, RunTime_EqSystem, Output);


  /*--- REV30A4A3B: synthetic runtime validation ---*/

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  const char* rev30_synthetic_env =
      std::getenv("SU2_REV30A4_SYNTHETIC");

  if (rev30_synthetic_env != nullptr &&
      std::strcmp(rev30_synthetic_env, "1") == 0) {

    if (SU2_MPI::GetSize() != 1 ||
        omp_get_max_threads() != 1 ||
        nDim != 2 ||
        nSpecies != 3 ||
        nVar != 7 ||
        config->GetKind_FluidModel() != MUTATIONPP ||
        config->GetKind_TimeIntScheme_Flow() !=
            RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV30A4 diagnostic configuration.",
          CURRENT_FUNCTION);
    }

    static bool rev30_synthetic_done = false;

    if (!rev30_synthetic_done &&
        !Output &&
        iMesh == MESH_0) {

      rev30_synthetic_done = true;

      const char* csv_path =
          std::getenv("SU2_REV30A4_CSV");

      if (csv_path == nullptr ||
          csv_path[0] == '\0') {

        SU2_MPI::Error(
            "Set SU2_REV30A4_CSV before running.",
            CURRENT_FUNCTION);
      }

      const bool reactive =
          !config->GetFrozen();

      std::cout
          << "[REV30A4_RUNTIME_START]"
          << " Mode="
          << (reactive ? "REACTIVE" : "FROZEN")
          << " MPI_Size=" << SU2_MPI::GetSize()
          << " OMP_Threads=" << omp_get_max_threads()
          << " nDim=" << nDim
          << " nSpecies=" << nSpecies
          << " nVar=" << nVar
          << std::endl;

      try {

        CMutationTCLib diagnostic_model(
            config,nDim);

        CNEMOGas& base_model =
            diagnostic_model;

        REV30A4Runtime::Validate(
            base_model,
            reactive,
            csv_path);

      } catch (const std::exception& e) {

        SU2_MPI::Error(
            std::string("REV30A4: ") + e.what(),
            CURRENT_FUNCTION);
      }
    }
  }

#endif


  /*--- REV30A4B: spatial thermochemical validation ---*/

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  const char* rev30_mesh_env =
      std::getenv("SU2_REV30A4B_MESH");

  if (rev30_mesh_env != nullptr &&
      std::strcmp(rev30_mesh_env,"1")==0) {

    if (SU2_MPI::GetSize()!=1 ||
        omp_get_max_threads()!=1 ||
        nDim!=2 ||
        nSpecies!=3 ||
        nVar!=7 ||
        nPoint!=nPointDomain ||
        nPointDomain!=15878 ||
        config->GetKind_FluidModel()!=MUTATIONPP ||
        config->GetKind_TimeIntScheme_Flow()!=
            RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV30A4B configuration.",
          CURRENT_FUNCTION);
    }

    static bool rev30_mesh_done = false;

    if (!rev30_mesh_done &&
        !Output &&
        iMesh==MESH_0) {

      rev30_mesh_done = true;

      const char* csv_path =
          std::getenv("SU2_REV30A4B_CSV");

      if (csv_path==nullptr ||
          csv_path[0]=='\0') {

        SU2_MPI::Error(
            "Set SU2_REV30A4B_CSV.",
            CURRENT_FUNCTION);
      }

      if (ErrorCounter!=0) {

        SU2_MPI::Error(
            "Nonphysical states before REV30A4B.",
            CURRENT_FUNCTION);
      }

      const bool reactive =
          !config->GetFrozen();

      std::cout
          << "[REV30A4B_MESH_START]"
          << " Mode="
          << (reactive?"REACTIVE":"FROZEN")
          << " DomainPoints=" << nPointDomain
          << " InnerIter=" << config->GetInnerIter()
          << " RKStep=" << iRKStep
          << std::endl;

      try {

        std::vector<REV30A4MeshRuntime::MeshState>
            states;

        states.reserve(nPointDomain);

        for (unsigned long iPoint=0;
             iPoint<nPointDomain;++iPoint) {

          REV30A4MeshRuntime::MeshState state{};

          state.pointID =
              geometry->nodes->GetGlobalIndex(iPoint);

          const auto coord =
              geometry->nodes->GetCoord(iPoint);

          state.z = coord[0];
          state.r = coord[1];

          const auto V =
              nodes->GetPrimitive(iPoint);

          const auto U =
              nodes->GetSolution(iPoint);

          for (int s=0;s<3;++s)
            state.W[s] = V[s];

          state.W[3] =
              nodes->GetTemperature(iPoint);

          state.W[4] =
              nodes->GetTemperature_ve(iPoint);

          state.velocity[0] = V[nSpecies+2];
          state.velocity[1] = V[nSpecies+3];

          for (int j=0;j<7;++j)
            state.U[j] = U[j];

          states.push_back(state);
        }

        CMutationTCLib diagnostic_model(
            config,nDim);

        CNEMOGas& base_model =
            diagnostic_model;

        REV30A4MeshRuntime::Validate(
            base_model,
            reactive,
            csv_path,
            states);

      } catch (const std::exception& e) {

        SU2_MPI::Error(
            std::string("REV30A4B: ")+e.what(),
            CURRENT_FUNCTION);
      }
    }
  }

#endif

  /*--- REV29D3C3B: spatial thermodynamic Jacobian diagnostic ---*/

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  const char* rev29_mesh_env =
      std::getenv("SU2_REV29D3C3B_MESH");

  if (rev29_mesh_env != nullptr &&
      std::strcmp(rev29_mesh_env, "1") == 0) {

    /*--- REV29D3C3B2: configured flow time scheme guard ---*/

    std::cout << "[REV29D3C3B2_GUARD]"
              << " MPI_Size=" << SU2_MPI::GetSize()
              << " OMP_MaxThreads=" << omp_get_max_threads()
              << " nDim=" << nDim
              << " nSpecies=" << nSpecies
              << " nVar=" << nVar
              << " nPoint=" << nPoint
              << " nPointDomain=" << nPointDomain
              << " FluidModel="
              << static_cast<int>(config->GetKind_FluidModel())
              << " ExpectedFluidModel="
              << static_cast<int>(MUTATIONPP)
              << " ActiveTimeScheme="
              << static_cast<int>(config->GetKind_TimeIntScheme())
              << " ConfiguredTimeScheme="
              << static_cast<int>(config->GetKind_TimeIntScheme_Flow())
              << " ExpectedTimeScheme="
              << static_cast<int>(RUNGE_KUTTA_EXPLICIT)
              << " Output=" << Output
              << " iMesh=" << iMesh
              << " iRKStep=" << iRKStep
              << " InnerIter=" << config->GetInnerIter()
              << " RuntimeEqSystem=" << RunTime_EqSystem
              << std::endl;

    std::cout << "[REV29D3C3B2_CHECKS]"
              << " MPI_OK=" << (SU2_MPI::GetSize() == 1)
              << " OMP_OK=" << (omp_get_max_threads() == 1)
              << " DIM_OK=" << (nDim == 2)
              << " SPECIES_OK=" << (nSpecies == 3)
              << " NVAR_OK=" << (nVar == 7)
              << " POINTS_OK=" << (nPoint == nPointDomain)
              << " FLUID_OK="
              << (config->GetKind_FluidModel() == MUTATIONPP)
              << " TIME_OK="
              << (config->GetKind_TimeIntScheme_Flow() ==
                  RUNGE_KUTTA_EXPLICIT)
              << std::endl;

    if (SU2_MPI::GetSize() != 1 ||
        omp_get_max_threads() != 1 ||
        nDim != 2 ||
        nSpecies != 3 ||
        nVar != 7 ||
        nPoint != nPointDomain ||
        config->GetKind_FluidModel() != MUTATIONPP ||
        config->GetKind_TimeIntScheme_Flow() != RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV29D3C3B diagnostic configuration.",
          CURRENT_FUNCTION);
    }

    static bool rev29_mesh_done = false;

    if (!rev29_mesh_done && !Output && iMesh == MESH_0) {

      rev29_mesh_done = true;

      const char* csv_path =
          std::getenv("SU2_REV29D3C3B_CSV");

      if (csv_path == nullptr || csv_path[0] == '\0') {

        SU2_MPI::Error(
            "Set SU2_REV29D3C3B_CSV before running.",
            CURRENT_FUNCTION);
      }

      std::ofstream csv(csv_path);

      if (!csv) {

        SU2_MPI::Error(
            "Cannot open REV29D3C3B CSV.",
            CURRENT_FUNCTION);
      }

      csv << std::scientific << std::setprecision(17);

      /*--- Independent thermodynamic model ---*/

      CMutationTCLib diagnostic_model(config, nDim);

      const unsigned short IE = nSpecies + nDim;
      const unsigned short IVE = IE + 1;

      const double nan_value =
          std::numeric_limits<double>::quiet_NaN();

      std::vector<su2double> jp(nVar, nan_value);
      std::vector<su2double> jt(nVar, nan_value);
      std::vector<su2double> jtv(nVar, nan_value);

      std::vector<su2double> rhos(nSpecies, 0.0);

      const char* names[] = {
          "rho_Ar", "rho_H2", "rho_H",
          "rho_uz", "rho_ur", "rho_E", "rho_Eve"
      };

      csv << "PointID,z,r,rho_Ar,rho_H2,rho_H"
          << ",Pressure,Temperature_tr,Temperature_ve"
          << ",RhoCv_tr,RhoCv_ve"
          << ",SensitivityTR,SensitivityVE,Chi";

      for (unsigned short j = 0; j < nVar; ++j)
        csv << ",dp_d" << names[j];

      for (unsigned short j = 0; j < nVar; ++j)
        csv << ",dTh_d" << names[j];

      for (unsigned short j = 0; j < nVar; ++j)
        csv << ",dTve_d" << names[j];

      csv << ",MaxIdentityError,Status\n";

      std::set<unsigned long> unique_ids;

      unsigned long checked = 0;
      unsigned long skipped = 0;
      unsigned long failed = 0;
      unsigned long nonfinite = 0;
      unsigned long invalid_cv = 0;
      unsigned long identity_errors = 0;
      unsigned long derivative_checks = 0;

      double min_ctr = std::numeric_limits<double>::infinity();
      double min_cve = std::numeric_limits<double>::infinity();
      double max_sve = 0.0;
      double max_chi = 0.0;
      double global_max_error = 0.0;

      unsigned long min_ctr_id = 0;
      unsigned long min_cve_id = 0;
      unsigned long max_sve_id = 0;
      unsigned long max_chi_id = 0;

      std::cout << "[REV29D3C3B_START]"
                << " InnerIter=" << config->GetInnerIter()
                << " RKStep=" << iRKStep
                << " Mesh=" << iMesh
                << " ErrorCounter=" << ErrorCounter
                << " DomainPoints=" << nPointDomain
                << std::endl;

      for (unsigned long iPoint = 0;
           iPoint < nPointDomain; ++iPoint) {

        const unsigned long gid =
            geometry->nodes->GetGlobalIndex(iPoint);

        const auto coord =
            geometry->nodes->GetCoord(iPoint);

        const su2double* V =
            nodes->GetPrimitive(iPoint);

        unique_ids.insert(gid);

        const double Th = nodes->GetTemperature(iPoint);
        const double Tv = nodes->GetTemperature_ve(iPoint);
        const double p = nodes->GetPressure(iPoint);

        const double Ctr = nodes->GetRhoCv_tr(iPoint);
        const double Cve = nodes->GetRhoCv_ve(iPoint);

        bool valid =
            std::isfinite(Th) && Th > 0.0 &&
            std::isfinite(Tv) && Tv > 0.0 &&
            std::isfinite(p) && p > 0.0;

        double rho = 0.0;

        for (unsigned short s = 0; s < nSpecies; ++s) {

          rhos[s] = V[s];

          valid = valid &&
              std::isfinite(rhos[s]) &&
              rhos[s] >= 0.0;

          rho += rhos[s];
        }

        valid = valid && std::isfinite(rho) && rho > 0.0;

        for (unsigned short d = 0; d < nDim; ++d)
          valid = valid &&
              std::isfinite(V[nSpecies+2+d]);

        const bool valid_cv =
            std::isfinite(Ctr) && Ctr > 0.0 &&
            std::isfinite(Cve) && Cve > 0.0;

        if (!valid_cv) ++invalid_cv;

        csv << gid
            << "," << coord[0]
            << "," << coord[1];

        for (unsigned short s = 0; s < nSpecies; ++s)
          csv << "," << rhos[s];

        csv << "," << p
            << "," << Th
            << "," << Tv
            << "," << Ctr
            << "," << Cve;

        if (!valid || !valid_cv) {

          ++skipped;

          for (unsigned short j = 0; j < 3+3*nVar+1; ++j)
            csv << "," << nan_value;

          csv << ",SKIP\n";
          continue;
        }

        /*--- Reset diagnostic arrays ---*/

        std::fill(jp.begin(), jp.end(), nan_value);
        std::fill(jt.begin(), jt.end(), nan_value);
        std::fill(jtv.begin(), jtv.end(), nan_value);

        /*--- Synchronize the independent model ---*/

        diagnostic_model.SetTDStateRhosTTv(rhos, Th, Tv);

        const auto eves =
            diagnostic_model.ComputeSpeciesEve(Tv);

        diagnostic_model.ComputeSpeciesCvVibEle(Tv);

        const double Ctr_ref =
            diagnostic_model.ComputerhoCvtr();

        const double Cve_ref =
            diagnostic_model.ComputerhoCvve();

        const double p_ref =
            diagnostic_model.ComputePressure();

        if (!std::isfinite(Ctr_ref) || Ctr_ref <= 0.0 ||
            !std::isfinite(Cve_ref) || Cve_ref <= 0.0 ||
            !std::isfinite(p_ref) || p_ref <= 0.0) {

          ++skipped;
          ++invalid_cv;

          for (unsigned short j = 0; j < 3+3*nVar+1; ++j)
            csv << "," << nan_value;

          csv << ",SKIP_MODEL\n";
          continue;
        }

        /*--- Evaluate all 21 thermodynamic derivatives ---*/

        diagnostic_model.ComputeThermoDerivatives(
            V,
            eves,
            jp.data(),
            jt.data(),
            jtv.data());

        ++checked;

        unsigned long local_nonfinite = 0;
        unsigned long local_errors = 0;

        double max_error = 0.0;

        for (unsigned short j = 0; j < nVar; ++j) {

          derivative_checks += 3;

          if (!std::isfinite(jp[j])) ++local_nonfinite;
          if (!std::isfinite(jt[j])) ++local_nonfinite;
          if (!std::isfinite(jtv[j])) ++local_nonfinite;
        }

        /*--- Normalized algebraic consistency checks ---*/

        auto check = [&](double a, double b) {

          if (!std::isfinite(a) || !std::isfinite(b)) {

            ++local_errors;
            max_error =
                std::numeric_limits<double>::infinity();
            return;
          }

          const double scale =
              std::max(std::abs(a), std::abs(b));

          const double tol =
              1.0e-12 + 1.0e-9*scale;

          const double error =
              std::abs(a-b)/tol;

          max_error = std::max(max_error, error);

          if (error > 1.0)
            ++local_errors;
        };

        const double B = p/Th;

        check(Ctr, Ctr_ref);
        check(Cve, Cve_ref);
        check(p, p_ref);

        check(jt[IE], 1.0/Ctr);
        check(jt[IVE], -1.0/Ctr);
        check(jtv[IVE], 1.0/Cve);

        check(jp[IE], B/Ctr);
        check(jp[IVE], -B/Ctr);

        check(jt[IE]+jt[IVE], 0.0);
        check(jp[IE]+jp[IVE], 0.0);

        check(jtv[IE], 0.0);

        for (unsigned short d = 0; d < nDim; ++d) {

          const unsigned short j = nSpecies+d;

          check(jtv[j], 0.0);

          check(jt[j], -V[nSpecies+2+d]/Ctr);

          check(jp[j], B*jt[j]);
        }

        /*--- Species-density derivative checks ---*/

        const auto molar_mass =
            diagnostic_model.GetSpeciesMolarMass();

        const double Ru =
            1000.0*8.31446261815324;

        /*
         * Recover the effective gas constant using
         * the solver pressure and mixture composition.
         * This avoids introducing a different Ru into
         * the consistency test.
         */

        double sum_rho_over_M = 0.0;

        for (unsigned short s = 0; s < nSpecies; ++s)
          sum_rho_over_M += rhos[s]/molar_mass[s];

        const double Ru_eff = B/sum_rho_over_M;

        for (unsigned short s = 0; s < nSpecies; ++s) {

          const double Rs = Ru_eff/molar_mass[s];

          check(jp[s], Rs*Th+B*jt[s]);
          check(Cve*jtv[s], -eves[s]);
        }

        (void)Ru;

        nonfinite += local_nonfinite;
        identity_errors += local_errors;

        global_max_error =
            std::max(global_max_error, max_error);

        const bool node_failed =
            local_nonfinite != 0 ||
            local_errors != 0;

        if (node_failed) ++failed;

        const double str = 1.0/Ctr;
        const double sve = 1.0/Cve;
        const double chi = Ctr/Cve;

        if (!node_failed) {

          if (Ctr < min_ctr) {
            min_ctr = Ctr;
            min_ctr_id = gid;
          }

          if (Cve < min_cve) {
            min_cve = Cve;
            min_cve_id = gid;
          }

          if (sve > max_sve) {
            max_sve = sve;
            max_sve_id = gid;
          }

          if (chi > max_chi) {
            max_chi = chi;
            max_chi_id = gid;
          }
        }

        csv << "," << str
            << "," << sve
            << "," << chi;

        for (const auto& value : jp)
          csv << "," << value;

        for (const auto& value : jt)
          csv << "," << value;

        for (const auto& value : jtv)
          csv << "," << value;

        csv << "," << max_error
            << "," << (node_failed ? "FAIL" : "PASS")
            << "\n";
      }

      csv.close();

      if (!csv) {

        SU2_MPI::Error(
            "REV29D3C3B CSV write failure.",
            CURRENT_FUNCTION);
      }

      const double coverage =
          nPointDomain > 0 ?
          100.0*checked/nPointDomain : 0.0;

      const bool passed =
          checked == nPointDomain &&
          unique_ids.size() == nPointDomain &&
          skipped == 0 &&
          failed == 0 &&
          nonfinite == 0 &&
          invalid_cv == 0 &&
          identity_errors == 0 &&
          ErrorCounter == 0;

      std::cout << "[REV29D3C3B_SUMMARY]"
                << " MeshPoints=" << nPoint
                << " DomainPoints=" << nPointDomain
                << " UniquePoints=" << unique_ids.size()
                << " CheckedPoints=" << checked
                << " SkippedPoints=" << skipped
                << " FailedPoints=" << failed
                << " DerivativeChecks=" << derivative_checks
                << " NonFiniteDerivatives=" << nonfinite
                << " InvalidHeatCapacities=" << invalid_cv
                << " IdentityErrors=" << identity_errors
                << " MaxIdentityError=" << global_max_error
                << " CoveragePercent=" << coverage
                << " Status=" << (passed ? "PASS" : "FAIL")
                << std::endl;

      std::cout << "[REV29D3C3B_EXTREMA]"
                << " MinCtr=" << min_ctr
                << " MinCtrPointID=" << min_ctr_id
                << " MinCve=" << min_cve
                << " MinCvePointID=" << min_cve_id
                << " MaxSensitivityVE=" << max_sve
                << " MaxSensitivityVEPointID=" << max_sve_id
                << " MaxChi=" << max_chi
                << " MaxChiPointID=" << max_chi_id
                << std::endl;

      std::cout << "[REV29D3C3B_CSV] "
                << csv_path << std::endl;
    }
  }

#endif



  /*--- Compute gradient for MUSCL reconstruction. ---*/

  if (config->GetReconstructionGradientRequired() && muscl && !center) {
    switch (config->GetKind_Gradient_Method_Recon()) {
      case GREEN_GAUSS:
        SetPrimitive_Gradient_GG(geometry, config, true); break;
      case LEAST_SQUARES:
      case WEIGHTED_LEAST_SQUARES:
        SetPrimitive_Gradient_LS(geometry, config, true); break;
      default: break;
    }
  }

  /*--- Compute gradient of the primitive variables ---*/

  if (config->GetKind_Gradient_Method() == GREEN_GAUSS) {
    SetPrimitive_Gradient_GG(geometry, config);
  }
  else if (config->GetKind_Gradient_Method() == WEIGHTED_LEAST_SQUARES) {
    SetPrimitive_Gradient_LS(geometry, config);
  }

  /*--- Compute the limiters ---*/

  if (muscl && !center && limiter && !van_albada && !Output) {
    SetPrimitive_Limiter(geometry, config);
  }

  /*--- Compute vorticity and strain mag. ---*/

  ComputeVorticityAndStrainMag(*config, geometry, iMesh);

  /*--- Compute the TauWall from the wall functions ---*/

  if (wall_functions) {
    SetTau_Wall_WF(geometry, solver_container, config);
  }
}

unsigned long CNEMONSSolver::SetPrimitive_Variables(CSolver **solver_container,CConfig *config, bool Output) {
  SU2_ZONE_SCOPED

  /*--- Number of non-physical points, local to the thread, needs
   *    further reduction if function is called in parallel ---*/
  unsigned long nonPhysicalPoints = 0;

  const TURB_MODEL turb_model = config->GetKind_Turb_Model();
  //const bool tkeNeeded = (turb_model == TURB_MODEL::SST);

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint ++) {

    /*--- Retrieve the value of the kinetic energy (if needed). ---*/

    su2double eddy_visc = 0.0; //su2double turb_ke = 0.0;

    if (turb_model != TURB_MODEL::NONE && solver_container[TURB_SOL] != nullptr) {
      eddy_visc = solver_container[TURB_SOL]->GetNodes()->GetmuT(iPoint);
      //if (tkeNeeded) turb_ke = solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint,0);

      nodes->SetEddyViscosity(iPoint, eddy_visc);
    }

    /*--- Compressible flow, primitive variables. ---*/

    bool nonphysical = nodes->SetPrimVar(iPoint,FluidModel);

    /* Check for non-realizable states for reporting. */

    nonPhysicalPoints += nonphysical;

  }
  END_SU2_OMP_FOR
  return nonPhysicalPoints;
}

void CNEMONSSolver::SetPrimitive_Gradient_GG(CGeometry *geometry, const CConfig *config, bool reconstruction) {
  SU2_ZONE_SCOPED

  auto& gradient = reconstruction ? nodes->GetGradient_Reconstruction() : nodes->GetGradient_Primitive();
  const auto comm = reconstruction? MPI_QUANTITIES::PRIMITIVE_GRAD_REC : MPI_QUANTITIES::PRIMITIVE_GRADIENT;
  const auto commPer = reconstruction? PERIODIC_PRIM_GG_R : PERIODIC_PRIM_GG;

  /*--- Get indices of species & mixture density ---*/
  const unsigned short RHOS_INDEX = nodes->GetRhosIndex();
  const unsigned short RHO_INDEX  = nodes->GetRhoIndex();

  /*--- Modify species density to mass concentration ---*/
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    su2double primitives_aux[MAXNVAR] = {0.0};
    for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
      primitives_aux[iVar] = nodes->GetPrimitive(iPoint, iVar);
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      primitives_aux[RHOS_INDEX+iSpecies] = primitives_aux[RHOS_INDEX+iSpecies]/primitives_aux[RHO_INDEX];
    for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
      nodes->SetPrimitive_Aux(iPoint, iVar, primitives_aux[iVar] );
  }

  const auto& primitives = nodes->GetPrimitive_Aux();

  computeGradientsGreenGauss(this, comm, commPer, *geometry, *config, primitives, 0, nPrimVarGrad, prim_idx.Velocity(), gradient);
}

void CNEMONSSolver::Viscous_Residual(CGeometry *geometry,
                                     CSolver **solver_container,
                                     CNumerics **numerics_container,
                                     CConfig *config, unsigned short iMesh,
                                     unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  CNumerics* numerics = numerics_container[VISC_TERM];

  /*--- REV28E3C: physical viscous diagnostics ---*/

  const bool rev28eEnabled =
      AxisGeoLoaded &&
      std::getenv("SU2_REV28E_VISCOUS") != nullptr;

  if (rev28eEnabled &&
      (implicit ||
       nDim != 2 ||
       !config->GetAxisymmetric() ||
       nSpecies != 3 ||
       SU2_MPI::GetSize() != 1 ||
       omp_get_max_threads() != 1 ||
       nPoint != nPointDomain)) {

    throw std::runtime_error(
        "REV28E3C requires serial explicit "
        "axisymmetric neutral three-species flow");
  }

  std::vector<double> rev28eResidual;
  std::vector<double> rev28eFaceAbs(nVar, 0.0);
  std::vector<double> rev28eFaceMax(nVar, 0.0);

  unsigned long rev28eEdges = 0;

  double rev28eMaxSpeciesSum = 0.0;
  double rev28eMaxSpeciesRelative = 0.0;
  double rev28eSpeciesAbs = 0.0;

  if (rev28eEnabled)
    rev28eResidual.assign(nPoint*nVar, 0.0);

  numerics->SetPhysicalAxisymmetricViscous_REV28E(
      false);


  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); iEdge++) {

    /*--- Points, coordinates and normal vector in edge ---*/
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    numerics->SetCoord(geometry->nodes->GetCoord(iPoint),
                       geometry->nodes->GetCoord(jPoint) );
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Primitive variables, and gradient ---*/
    numerics->SetConservative   (nodes->GetSolution(iPoint),
                                 nodes->GetSolution(jPoint) );
    numerics->SetPrimitive      (nodes->GetPrimitive(iPoint),
                                 nodes->GetPrimitive(jPoint) );
    numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
                                 nodes->GetGradient_Primitive(jPoint) );

    /*--- Pass supplementary information to CNumerics ---*/
    numerics->SetdPdU  (nodes->GetdPdU(iPoint),   nodes->GetdPdU(jPoint));
    numerics->SetdTdU  (nodes->GetdTdU(iPoint),   nodes->GetdTdU(jPoint));
    numerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodes->GetdTvedU(jPoint));
    numerics->SetEve   (nodes->GetEve(iPoint),    nodes->GetEve(jPoint));
    numerics->SetCvve  (nodes->GetCvve(iPoint),   nodes->GetCvve(jPoint));

    /*--- Species diffusion coefficients ---*/
    numerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint),
                                nodes->GetDiffusionCoeff(jPoint) );

    /*--- Laminar viscosity ---*/
    numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint),
                                  nodes->GetLaminarViscosity(jPoint) );

    /*--- Eddy viscosity ---*/
    numerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint),
                               nodes->GetEddyViscosity(jPoint) );

    /*--- Thermal conductivity ---*/
    numerics->SetThermalConductivity(nodes->GetThermalConductivity(iPoint),
                                     nodes->GetThermalConductivity(jPoint));

    /*--- Vib-el. thermal conductivity ---*/
    numerics->SetThermalConductivity_ve(nodes->GetThermalConductivity_ve(iPoint),
                                        nodes->GetThermalConductivity_ve(jPoint) );

    /*--- Compute and update residual ---*/
    auto residual = numerics->ComputeResidual(config);

    /*--- Check for NaNs before applying the residual to the linear system ---*/
    bool err = CNumerics::CheckResidualNaNs(implicit, nVar, residual);

    /*--- Update the residual and Jacobian ---*/
    if (!err) {
      LinSysRes.SubtractBlock(iPoint, residual);
      LinSysRes.AddBlock(jPoint, residual);
      if (implicit) {
        Jacobian.UpdateBlocks(iEdge, iPoint, jPoint, residual.jacobian_i, residual.jacobian_j);
      }
    }


    /*--- REV28E3C physical viscous flux ---*/

    if (rev28eEnabled) {

      if (err)
        throw std::runtime_error(
            "REV28E3C invalid planar flux");

      const auto global_i =
          geometry->nodes->GetGlobalIndex(iPoint);

      const auto global_j =
          geometry->nodes->GetGlobalIndex(jPoint);

      const auto A =
          AxisGeo.GetInternalNormal(
              global_i, global_j);

      su2double NormalAxi[2] = {
          A[0], A[1]
      };

      if (!std::isfinite(A[0]) ||
          !std::isfinite(A[1]) ||
          std::hypot(A[0], A[1]) <= 0.0) {

        throw std::runtime_error(
            "REV28E3C invalid physical normal");
      }

      numerics->SetNormal(NormalAxi);

      numerics->SetPhysicalAxisymmetricViscous_REV28E(
          true);

      auto residualAxi =
          numerics->ComputeResidual(config);

      numerics->SetPhysicalAxisymmetricViscous_REV28E(
          false);

      numerics->SetNormal(
          geometry->edges->GetNormal(iEdge));

      if (CNumerics::CheckResidualNaNs(
              false, nVar, residualAxi)) {

        throw std::runtime_error(
            "REV28E3C invalid physical viscous flux");
      }

      double speciesSum = 0.0;
      double speciesAbs = 0.0;

      for (unsigned short v = 0;
           v < nVar; ++v) {

        const double flux = residualAxi[v];

        if (!std::isfinite(flux))
          throw std::runtime_error(
              "REV28E3C non-finite flux");

        rev28eResidual[iPoint*nVar+v] -= flux;
        rev28eResidual[jPoint*nVar+v] += flux;

        rev28eFaceAbs[v] += std::abs(flux);

        rev28eFaceMax[v] = std::max(
            rev28eFaceMax[v], std::abs(flux));

        if (v < nSpecies) {
          speciesSum += flux;
          speciesAbs += std::abs(flux);
        }
      }

      rev28eMaxSpeciesSum = std::max(
          rev28eMaxSpeciesSum,
          std::abs(speciesSum));

      rev28eSpeciesAbs += speciesAbs;

      if (speciesAbs > 1.0e-20) {

        rev28eMaxSpeciesRelative = std::max(
            rev28eMaxSpeciesRelative,
            std::abs(speciesSum)/speciesAbs);
      }

      ++rev28eEdges;
    }

  } //iEdge


  if (rev28eEnabled) {

    std::cout
        << "[REV28E3C_VISCOUS]"
        << " RK=" << iRKStep
        << " Edges=" << rev28eEdges
        << " Nodes=" << nPoint
        << " Equations=" << nVar
        << std::endl;

    bool passed =
        rev28eEdges == geometry->GetnEdge();

    for (unsigned short v = 0;
         v < nVar; ++v) {

      long double globalSum = 0.0L;
      long double nodalL1 = 0.0L;

      double maxNode = 0.0;

      for (unsigned long i = 0;
           i < nPoint; ++i) {

        const double value =
            rev28eResidual[i*nVar+v];

        globalSum += value;
        nodalL1 += std::abs(value);

        maxNode = std::max(
            maxNode, std::abs(value));
      }

      const double relative =
          rev28eFaceAbs[v] > 0.0
          ? std::abs(
                static_cast<double>(globalSum))
            / rev28eFaceAbs[v]
          : 0.0;

      std::cout
          << "[REV28E3C_EQUATION]"
          << " Var=" << v
          << " GlobalSum=" << globalSum
          << " NodalL1=" << nodalL1
          << " FaceL1=" << rev28eFaceAbs[v]
          << " MaxFace=" << rev28eFaceMax[v]
          << " MaxNode=" << maxNode
          << " RelativeClosure=" << relative
          << std::endl;

      if (!std::isfinite(relative) ||
          relative > 1.0e-12)
        passed = false;
    }

    std::cout
        << "[REV28E3C_SPECIES]"
        << " MaxAbsoluteSum_kg_s="
        << rev28eMaxSpeciesSum
        << " MaxRelativeSum="
        << rev28eMaxSpeciesRelative
        << " SpeciesFaceL1_kg_s="
        << rev28eSpeciesAbs
        << std::endl;

    if (rev28eMaxSpeciesRelative > 1.0e-10)
      passed = false;

    if (!passed)
      throw std::runtime_error(
          "REV28E3C conservation test FAILED");

    std::cout
        << "[REV28E3C] VISCOUS ASSEMBLY PASSED"
        << std::endl;
  }

}

void CNEMONSSolver::BC_HeatFluxNonCatalytic_Wall(CGeometry *geometry,
                                                 CSolver **solver_container,
                                                 CNumerics *conv_numerics,
                                                 CNumerics *sour_numerics,
                                                 CConfig *config,
                                                 unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Local variables ---*/
  const auto Marker_Tag = config->GetMarker_All_TagBound(val_marker);
  su2double Wall_HeatFlux = config->GetWall_HeatFlux(Marker_Tag) / config->GetHeat_Flux_Ref();
  if (config->GetIntegrated_HeatFlux()) {
    Wall_HeatFlux /= geometry->GetSurfaceArea(config, val_marker);
  }
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  /*--- Set "Proportional control" coefficient ---*/
  const su2double pcontrol = 1.0;

  /*--- Get the locations of the primitive variables ---*/
  const unsigned short T_INDEX = nodes->GetTIndex();
  const unsigned short TVE_INDEX = nodes->GetTveIndex();

  /*--- Loop over all of the vertices on this boundary marker ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
    const su2double Area = GeometryToolbox::Norm(nDim, Normal);

    /*--- Initialize the convective & viscous residuals to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar++) {Res_Visc[iVar] = 0.0;}

    /*--- Set the residual on the boundary with the specified heat flux ---*/
    // TODO: Look into this!
    // Note: Contributions from qtr and qve are used for proportional control
    //       to drive the solution toward the specified heatflux more quickly.
    const auto GradV  = nodes->GetGradient_Primitive(iPoint);
    su2double dTdn   = 0.0;
    su2double dTvedn = 0.0;
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      dTdn   += GradV[T_INDEX][iDim]*Normal[iDim];
      dTvedn += GradV[TVE_INDEX][iDim]*Normal[iDim];
    }
    const su2double ktr = nodes->GetThermalConductivity(iPoint);
    const su2double kve = nodes->GetThermalConductivity_ve(iPoint);

    /*--- Compute residual ---*/
    Res_Visc[nSpecies+nDim]   += pcontrol*(ktr*dTdn+kve*dTvedn) +
                                    Wall_HeatFlux*Area;
    Res_Visc[nSpecies+nDim+1] += pcontrol*(kve*dTvedn) +
                                    Wall_HeatFlux*Area;

    /*--- Impose the value of the velocity as a strong boundary
    condition (Dirichlet). Fix the velocity and remove any
    contribution to the residual at this node. ---*/
    su2double zero[MAXNDIM] = {0.0};
    nodes->SetVelocity_Old(iPoint, zero);

    for (auto iDim = 0ul; iDim < nDim; iDim++)
      LinSysRes(iPoint, nSpecies+iDim) = 0.0;
    nodes->SetVel_ResTruncError_Zero(iPoint);

    /*--- Apply viscous residual to the linear system ---*/
    LinSysRes.SubtractBlock(iPoint, Res_Visc);

    if (implicit) {
      /*--- Enforce the no-slip boundary condition in a strong way ---*/
      for (int iVar = nSpecies; iVar < nSpecies+nDim; iVar++) {
        Jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }

  }
  END_SU2_OMP_FOR
}

void CNEMONSSolver::BC_HeatFlux_Wall(CGeometry *geometry,
                                     CSolver **solver_container,
                                     CNumerics *conv_numerics,
                                     CNumerics *sour_numerics,
                                     CConfig *config,
                                     unsigned short val_marker) {
  SU2_ZONE_SCOPED

  bool catalytic = config->GetCatalytic_Wall(val_marker);

  if (catalytic) { BC_HeatFluxCatalytic_Wall(geometry, solver_container, conv_numerics,
                                             sour_numerics, config, val_marker);

  } else { BC_HeatFluxNonCatalytic_Wall(geometry, solver_container, conv_numerics,
                                        sour_numerics, config, val_marker);
  }
}

void CNEMONSSolver::BC_HeatFluxCatalytic_Wall(CGeometry *geometry,
                                              CSolver **solver_container,
                                              CNumerics *conv_numerics,
                                              CNumerics *sour_numerics,
                                              CConfig *config,
                                              unsigned short val_marker) {
  SU2_ZONE_SCOPED

  SU2_MPI::Error("BC_HEATFLUX with catalytic wall: Not operational in NEMO.", CURRENT_FUNCTION);
  //TODO: SCALE WITH EDDY VISC
  /*--- Local variables ---*/
  unsigned long iPoint;
  su2double rho, Ys;
  su2double *Normal, Area;
  su2double *Ds, *dYdn, SdYdn;
  su2double **GradY;

  /*--- Assign booleans ---*/
  bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  bool catalytic = false;

  /*--- Set "Proportional control" coefficient ---*/
  su2double pcontrol = 0.6;

  /*--- Identify the boundary by string name ---*/
  string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  /*--- Get the specified wall heat flux from config ---*/
  su2double Wall_HeatFlux = config->GetWall_HeatFlux(Marker_Tag) / config->GetHeat_Flux_Ref();
  if (config->GetIntegrated_HeatFlux()) {
    Wall_HeatFlux /= geometry->GetSurfaceArea(config, val_marker);
  }

  /*--- Get the locations of the primitive variables ---*/
  const unsigned short T_INDEX    = nodes->GetTIndex();
  const unsigned short TVE_INDEX  = nodes->GetTveIndex();
  const unsigned short RHOS_INDEX = nodes->GetRhosIndex();
  const unsigned short RHO_INDEX  = nodes->GetRhoIndex();

  /*--- Allocate arrays ---*/
  dYdn = new su2double[nSpecies];
  GradY = new su2double*[nSpecies];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    GradY[iSpecies] = new su2double[nDim];

  /*--- Loop over all of the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Compute dual-grid area and boundary normal ---*/
      Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
      Area = GeometryToolbox::Norm(nDim, Normal);

      /*--- Initialize the convective & viscous residuals to zero ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        Res_Visc[iVar] = 0.0;
        Res_Sour[iVar] = 0.0;
      }

      /*--- Assign wall velocity to "Vector" array ---*/
      for (auto iDim = 0ul; iDim < nDim; iDim++) Vector[iDim] = 0.0;

      /*--- Set the residual, truncation error, and velocity value ---*/
      nodes->SetVelocity_Old(iPoint,Vector);
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        LinSysRes(iPoint, nSpecies+iDim) = 0.0;
        nodes->SetVal_ResTruncError_Zero(iPoint,nSpecies+iDim);
      }

      /*--- Get temperature gradient information ---*/
      const auto V = nodes->GetPrimitive(iPoint);
      const auto GradV  = nodes->GetGradient_Primitive(iPoint);
      su2double dTdn   = 0.0;
      su2double dTvedn = 0.0;
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        dTdn   += GradV[T_INDEX][iDim]*Normal[iDim];
        dTvedn += GradV[TVE_INDEX][iDim]*Normal[iDim];
      }

      if (catalytic) {
        SU2_MPI::Error("NEED TO IMPLEMENT CATALYTIC BOUNDARIES IN HEATFLUX!!!",CURRENT_FUNCTION);
      }
      else {

        /*--- Rename for convenience ---*/
        rho = V[RHO_INDEX];
        Ds  = nodes->GetDiffusionCoeff(iPoint);

        /*--- Calculate normal derivative of mass fraction ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          Ys = V[RHOS_INDEX+iSpecies]/rho;
          dYdn[iSpecies] = 0.0;
          for (auto iDim = 0ul; iDim < nDim; iDim++)
            dYdn[iSpecies] += 1.0/rho * (GradV[RHOS_INDEX+iSpecies][iDim] -
                Ys*GradV[RHO_INDEX][iDim])*Normal[iDim];
        }

        /*--- Calculate supplementary quantities ---*/
        SdYdn = 0.0;
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
          SdYdn += rho*Ds[iSpecies]*dYdn[iSpecies];

        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          Ys   = V[RHOS_INDEX+iSpecies]/rho;
          //eves = nodes->CalcEve(config, V[TVE_INDEX], iSpecies);
          //hs   = nodes->CalcHs(config, V[T_INDEX], eves, iSpecies);
          //          Res_Visc[iSpecies] = -rho*Ds[iSpecies]*dYdn[iSpecies] + Ys*SdYdn;
          //          Res_Visc[nSpecies+nDim]   += Res_Visc[iSpecies]*hs;
          //          Res_Visc[nSpecies+nDim+1] += Res_Visc[iSpecies]*eves;
        }
      }

      /*--- Get node thermal conductivity ---*/
      su2double ktr = nodes->GetThermalConductivity(iPoint);
      su2double kve = nodes->GetThermalConductivity_ve(iPoint);

      /*--- Set the residual on the boundary with the specified heat flux ---*/
      // Note: Contributions from qtr and qve are used for proportional control
      //       to drive the solution toward the specified heatflux more quickly.
      Res_Visc[nSpecies+nDim]   += pcontrol*(ktr*dTdn+kve*dTvedn) +
          Wall_HeatFlux*Area;
      Res_Visc[nSpecies+nDim+1] += pcontrol*(kve*dTvedn) +
          Wall_HeatFlux*Area;

      /*--- Viscous contribution to the residual at the wall ---*/
      LinSysRes.SubtractBlock(iPoint, Res_Visc);

      //      /*--- Apply the non-catalytic wall boundary ---*/
      //      // Note: We are re-calculating the chemistry residual and adding it to
      //      //       the linear system to eliminate the contribution from the solution
      //      //       (convention is to subtract sources)
      //      sour_numerics->SetConservative(nodes->GetSolution(),
      //                                     nodes->GetSolution() );
      //      sour_numerics->SetPrimitive   (nodes->GetPrimVar() ,
      //                                     nodes->GetPrimVar()  );
      //      sour_numerics->SetdPdU        (nodes->GetdPdU()    ,
      //                                     nodes->GetdPdU()     );
      //      sour_numerics->SetdTdU        (nodes->GetdTdU()    ,
      //                                     nodes->GetdTdU()     );
      //      sour_numerics->SetdTvedU      (nodes->GetdTvedU()  ,
      //                                     nodes->GetdTvedU()   );
      //      sour_numerics->SetVolume      (geometry->nodes->GetVolume());
      //      sour_numerics->ComputeChemistry(Res_Sour, Jacobian_i, config);
      //      LinSysRes.AddBlock(iPoint, Res_Sour);
      //      if (implicit)
      //        Jacobian.AddBlock2Diag(iPoint, iPoint, Jacobian_i);

      /*--- Only change velocity-rows of the Jacobian (includes 1 in the diagonal)/
       Note that we need to add a contribution for moving walls to the Jacobian. ---*/
      if (implicit) {
        /*--- Enforce the no-slip boundary condition in a strong way ---*/
        for (auto iVar = nSpecies; iVar < nSpecies+nDim; iVar++) {
          Jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }

    }
  }

  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    delete [] GradY[iSpecies];
  delete [] GradY;
  delete [] dYdn;
}

void CNEMONSSolver::BC_Isothermal_Wall(CGeometry *geometry, CSolver **solver_container,
                                       CNumerics *conv_numerics, CNumerics *sour_numerics,
                                       CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  bool catalytic = config->GetCatalytic_Wall(val_marker);

  if (catalytic) { BC_IsothermalCatalytic_Wall(geometry, solver_container, conv_numerics,
                                             sour_numerics, config, val_marker);

  } else { BC_IsothermalNonCatalytic_Wall(geometry, solver_container, conv_numerics,
                                          sour_numerics, config, val_marker);
  }
}

void CNEMONSSolver::BC_IsothermalNonCatalytic_Wall(CGeometry *geometry,
                                                   CSolver **solver_container,
                                                   CNumerics *conv_numerics,
                                                   CNumerics *sour_numerics,
                                                   CConfig *config,
                                                   unsigned short val_marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool ionization = config->GetIonization();
  su2double UnitNormal[MAXNDIM] = {0.0};

  if (ionization) {
    SU2_MPI::Error("NEED TO TAKE A CLOSER LOOK AT THE JACOBIAN W/ IONIZATION",CURRENT_FUNCTION);
  }

  /*--- Define 'proportional control' constant ---*/
  const su2double C = 5;

  /*--- Identify the boundary ---*/
  const auto Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  /*--- Retrieve the specified wall temperature ---*/
  const su2double Twall = config->GetIsothermal_Temperature(Marker_Tag);

  /*--- REV28F4_WALL: physical heat-flux diagnostic ---*/

  const bool rev28f4Enabled =
      AxisGeoLoaded &&
      std::getenv("SU2_REV28F_WALL") != nullptr;

  double rev28f4Area = 0.0;
  double rev28f4Qtr = 0.0;
  double rev28f4Qve = 0.0;
  double rev28f4Qpenalty = 0.0;
  double rev28f4Qtotal = 0.0;
  double rev28f4QveTotal = 0.0;
  double rev28f4Qoriginal = 0.0;
  double rev28f4Qabs = 0.0;
  double rev28f4MinCosine = 1.0;
  double rev28f4MaxError = 0.0;
  double rev28f4MaxT = 0.0;
  double rev28f4MaxTve = 0.0;

  unsigned long rev28f4Vertices = 0;
  unsigned long rev28f4Corners = 0;

  if (rev28f4Enabled &&
      (nDim != 2 ||
       SU2_MPI::GetSize() != 1 ||
       implicit ||
       ionization ||
       config->GetCatalytic_Wall(val_marker))) {

    SU2_MPI::Error(
        "REV28F4 requires serial explicit neutral noncatalytic flow.",
        CURRENT_FUNCTION);
  }

  su2double **Jacobian_i = nullptr;
  if (implicit) {
    Jacobian_i = new su2double* [nVar];
    for (auto iVar = 0ul; iVar < nVar; iVar++)
      Jacobian_i[iVar] = new su2double [nVar] ();
  }

  /*--- Loop over boundary points to calculate energy flux ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
    const su2double Area = GeometryToolbox::Norm(nDim, Normal);
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      UnitNormal[iDim] = Normal[iDim]/Area;

    /*--- Compute closest normal neighbor ---*/
    const auto Point_Normal = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Compute distance between wall & normal neighbor ---*/
    const auto Coord_i = geometry->nodes->GetCoord(iPoint);
    const auto Coord_j = geometry->nodes->GetCoord(Point_Normal);

    const su2double dist_ij = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

    /*--- Store the corrected velocity at the wall which will
     be zero (v = 0), unless there is grid motion (v = u_wall)---*/
    su2double zero[MAXNDIM] = {0.0};
    nodes->SetVelocity_Old(iPoint, zero);

    /*--- Initialize viscous residual to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar ++) {Res_Visc[iVar] = 0.0;}

    for (auto iDim = 0ul; iDim < nDim; iDim++)
      LinSysRes(iPoint, nSpecies+iDim) = 0.0;
    nodes->SetVel_ResTruncError_Zero(iPoint);

    /*--- Calculate the gradient of temperature ---*/
    const su2double Ti   = nodes->GetTemperature(iPoint);
    const su2double Tj   = nodes->GetTemperature(Point_Normal);
    const su2double Tvei = nodes->GetTemperature_ve(iPoint);
    const su2double Tvej = nodes->GetTemperature_ve(Point_Normal);

    /*--- Rename variables for convenience ---*/
    const su2double ktr = nodes->GetThermalConductivity(iPoint);
    const su2double kve = nodes->GetThermalConductivity_ve(iPoint);

    /*--- Apply to the linear system ---*/
    Res_Visc[nSpecies+nDim]   = ((ktr*(Ti-Tj)    + kve*(Tvei-Tvej)) +
                                 (ktr*(Twall-Ti) + kve*(Twall-Tvei))*C)*Area/dist_ij;
    Res_Visc[nSpecies+nDim+1] = (kve*(Tvei-Tvej) + kve*(Twall-Tvei) *C)*Area/dist_ij;

    /*--- REV28F4_WALL: physical wall energy flux ---*/

    if (rev28f4Enabled) {

      const auto globalID =
          geometry->nodes->GetGlobalIndex(iPoint);

      const auto A =
          AxisGeo.GetBoundaryNormal(
              Marker_Tag, globalID);

      const double areaAxi =
          std::hypot(A[0], A[1]);

      if (!(std::isfinite(areaAxi) &&
            Area > 0.0 &&
            dist_ij > 0.0)) {

        SU2_MPI::Error(
            "REV28F4 invalid wall geometry.",
            CURRENT_FUNCTION);
      }

      if (areaAxi > 0.0) {

        const double cosine =
            std::abs(
                A[0]*Normal[0] +
                A[1]*Normal[1])
            / (areaAxi*Area);

        rev28f4MinCosine =
            std::min(rev28f4MinCosine, cosine);

        if (cosine < 1.0-1.0e-10)
          ++rev28f4Corners;
      }

      const double factor =
          areaAxi / dist_ij;

      /*--- Positive heat flux leaves the plasma ---*/

      const double Qtr =
          ktr*(Tj-Ti)*factor;

      const double Qve =
          kve*(Tvej-Tvei)*factor;

      const double Qpenalty =
          C*(ktr*(Ti-Twall) +
             kve*(Tvei-Twall))*factor;

      const double Qtotal =
          Qtr + Qve + Qpenalty;

      const double QveTotal =
          Qve + C*kve*(Tvei-Twall)*factor;

      /*--- Independent reconstruction from SU2 residual ---*/

      const double Qscaled =
          -Res_Visc[nSpecies+nDim]
          *areaAxi/Area;

      const double QveScaled =
          -Res_Visc[nSpecies+nDim+1]
          *areaAxi/Area;

      if (!(std::isfinite(Qtr) &&
            std::isfinite(Qve) &&
            std::isfinite(Qpenalty) &&
            std::isfinite(Qtotal) &&
            std::isfinite(QveTotal) &&
            std::isfinite(Qscaled) &&
            std::isfinite(QveScaled))) {

        SU2_MPI::Error(
            "REV28F4 nonfinite heat flux.",
            CURRENT_FUNCTION);
      }

      const double errorE =
          std::abs(Qtotal-Qscaled) /
          std::max(
              1.0e-12,
              std::abs(Qtr)+
              std::abs(Qve)+
              std::abs(Qpenalty));

      const double errorEve =
          std::abs(QveTotal-QveScaled) /
          std::max(
              1.0e-12,
              std::abs(Qve)+
              std::abs(C*kve*(Tvei-Twall)*factor));

      rev28f4MaxError =
          std::max(
              rev28f4MaxError,
              std::max(errorE,errorEve));

      const double nodalWeight =
          2.0*PI_NUMBER*Coord_i[1];

      rev28f4Qoriginal +=
          -Res_Visc[nSpecies+nDim]*nodalWeight;

      rev28f4Area += areaAxi;
      rev28f4Qtr += Qtr;
      rev28f4Qve += Qve;
      rev28f4Qpenalty += Qpenalty;
      rev28f4Qtotal += Qtotal;
      rev28f4QveTotal += QveTotal;
      rev28f4Qabs += std::abs(Qtotal);

      rev28f4MaxT =
          std::max(rev28f4MaxT,double(Ti));

      rev28f4MaxTve =
          std::max(rev28f4MaxTve,double(Tvei));

      ++rev28f4Vertices;
    }

    /*--- Calculate Jacobian for implicit time stepping ---*/
    if (implicit) {

      /*--- Initialize Jacobian to zero ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++)
        for (auto jVar = 0ul; jVar < nVar; jVar++)
          Jacobian_i[iVar][jVar] = 0.0;

      /*--- Add contributions to the Jacobian from the weak enforcement of the energy equations. ---*/
      const auto dTdU   = nodes->GetdTdU(iPoint);
      const auto dTvedU = nodes->GetdTvedU(iPoint);
      const su2double theta = GeometryToolbox::SquaredNorm(nDim, UnitNormal);

      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        Jacobian_i[nSpecies+nDim][iVar]   = -(ktr*theta/dist_ij*dTdU[iVar] +
                                              kve*theta/dist_ij*dTvedU[iVar])*Area;
        Jacobian_i[nSpecies+nDim+1][iVar] = - kve*theta/dist_ij*dTvedU[iVar]*Area;
      }
    } // implicit

    /*--- Convective and viscous contributions to the residual at the wall ---*/
    LinSysRes.SubtractBlock(iPoint, Res_Visc);

    /*--- Enforce the no-slip boundary condition in a strong way by
     modifying the velocity-rows of the Jacobian (1 on the diagonal).
     And add the contributions to the Jacobian due to energy. ---*/
    if (implicit) {
      Jacobian.SubtractBlock2Diag(iPoint, Jacobian_i);

      for (auto iVar = 1u; iVar <= nDim; iVar++) {
        Jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }
  }
  END_SU2_OMP_FOR

  if (rev28f4Enabled) {

    const double closure =
        std::abs(
            rev28f4Qtotal -
            (rev28f4Qtr +
             rev28f4Qve +
             rev28f4Qpenalty));

    const double relativeClosure =
        closure /
        std::max(1.0e-12,rev28f4Qabs);

    std::cout
        << "[REV28F4_WALL]"
        << " Iter=" << config->GetInnerIter()
        << " Marker=" << Marker_Tag
        << " Vertices=" << rev28f4Vertices
        << " AreaVectorNorm_m2=" << rev28f4Area
        << " Twall_K=" << Twall
        << " MaxTh_K=" << rev28f4MaxT
        << " MaxTve_K=" << rev28f4MaxTve
        << std::endl;

    std::cout
        << "[REV28F4_HEAT]"
        << " Marker=" << Marker_Tag
        << " Qtr_W=" << rev28f4Qtr
        << " Qve_W=" << rev28f4Qve
        << " Qconduction_W="
        << rev28f4Qtr+rev28f4Qve
        << " Qpenalty_W=" << rev28f4Qpenalty
        << " Qtotal_W=" << rev28f4Qtotal
        << " QveTotal_W=" << rev28f4QveTotal
        << " Qoriginal_W=" << rev28f4Qoriginal
        << " Difference_W="
        << rev28f4Qtotal-rev28f4Qoriginal
        << std::endl;

    std::cout
        << "[REV28F4_CHECK]"
        << " Marker=" << Marker_Tag
        << " NonParallelNormals=" << rev28f4Corners
        << " MinNormalCosine=" << rev28f4MinCosine
        << " MaxRelativeError=" << rev28f4MaxError
        << " RelativeClosure=" << relativeClosure
        << std::endl;

    if (!(rev28f4Vertices > 0 &&
          rev28f4Area > 0.0 &&
          rev28f4MaxError < 1.0e-10 &&
          relativeClosure < 1.0e-10)) {

      SU2_MPI::Error(
          "REV28F4 wall validation failed.",
          CURRENT_FUNCTION);
    }

    std::cout
        << "[REV28F4] PHYSICAL WALL PASSED"
        << " Marker=" << Marker_Tag
        << std::endl;
  }

  if (Jacobian_i)
    for (auto iVar = 0ul; iVar < nVar; iVar++)
      delete [] Jacobian_i[iVar];
  delete [] Jacobian_i;

}

void CNEMONSSolver::BC_IsothermalCatalytic_Wall(CGeometry *geometry,
                                                CSolver **solver_container,
                                                CNumerics *conv_numerics,
                                                CNumerics *sour_numerics,
                                                CConfig *config,
                                                unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Call standard isothermal BC to apply no-slip and energy b.c.'s ---*/
  BC_IsothermalNonCatalytic_Wall(geometry, solver_container, conv_numerics,
                                 sour_numerics, config, val_marker);

  /*--- Local variables ---*/
  su2double **GradY, **dVdU;

  /*--- Assign booleans ---*/
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool Supercatalytic_Wall = config->GetSupercatalytic_Wall();

  /*--- Get universal information ---*/
  const su2double RuSI = UNIVERSAL_GAS_CONSTANT;
  const su2double Ru = 1000.0*RuSI;
  const auto& Ms = FluidModel->GetSpeciesMolarMass();

  /*--- Get the locations of the primitive variables ---*/
  const unsigned short RHOS_INDEX  = nodes->GetRhosIndex();
  const unsigned short RHO_INDEX   = nodes->GetRhoIndex();
  const unsigned short T_INDEX     = nodes->GetTIndex();
  const unsigned short TVE_INDEX   = nodes->GetTveIndex();

  /*--- Allocate arrays ---*/
  GradY = new su2double*[nSpecies];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    GradY[iSpecies] = new su2double[nDim];
  dVdU = new su2double*[nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    dVdU[iVar] = new su2double[nVar];

  /*--- Loop over all of the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Compute closest normal neighbor ---*/
      const auto jPoint = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

      /*--- Compute distance between wall & normal neighbor ---*/
      const auto Coord_i = geometry->nodes->GetCoord(iPoint);
      const auto Coord_j = geometry->nodes->GetCoord(jPoint);
      const su2double dij = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

      /*--- Compute dual-grid area and boundary normal ---*/
      const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
      const su2double Area = GeometryToolbox::Norm(nDim, Normal);

      /*--- Initialize the viscous residual to zero ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) Res_Visc[iVar] = 0.0;

      /*--- Get primitive information ---*/
      const auto& Vi = nodes->GetPrimitive(iPoint);
      const auto& Vj = nodes->GetPrimitive(jPoint);
      const auto& Di = nodes->GetDiffusionCoeff(iPoint);
      const auto& eves = nodes->GetEve(iPoint);
      const auto& hs = FluidModel->ComputeSpeciesEnthalpy(Vi[T_INDEX], Vi[TVE_INDEX], eves);
      const su2double rho = Vi[RHO_INDEX];
      const auto& dTdU = nodes->GetdTdU(iPoint);
      const auto& dTvedU = nodes->GetdTvedU(iPoint);

      if (Supercatalytic_Wall) {

        const auto& Yst = config->GetSupercatalytic_Wall_Composition();

        /*--- Calculate supplementary quantities ---*/
        su2double dYdn = 0.0, SdYdn = 0.0;
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          dYdn = (Yst[iSpecies]-Vj[RHOS_INDEX+iSpecies]/Vj[RHO_INDEX])/dij;
          SdYdn += rho*Di[iSpecies]*dYdn;
        }

        /*--- Calculate species residual at wall ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          dYdn = (Yst[iSpecies]-Vj[RHOS_INDEX+iSpecies]/Vj[RHO_INDEX])/dij;
          Res_Visc[iSpecies]  = -(-rho*Di[iSpecies]*dYdn+Yst[iSpecies]*SdYdn)*Area;
        }

        if (implicit) {
          /*--- Initialize the transformation matrix ---*/
          for (auto iVar = 0ul; iVar < nVar; iVar++)
            for (auto jVar = 0ul; jVar < nVar; jVar++) {
              dVdU[iVar][jVar] = 0.0;
              Jacobian_j[iVar][jVar] = 0.0;
              Jacobian_i[iVar][jVar] = 0.0;
            }

          /*--- Populate transformation matrix ---*/
          // dYsdrk
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              dVdU[iSpecies][jSpecies] += -1.0/rho*Yst[iSpecies];
            dVdU[iSpecies][iSpecies] += 1.0/rho;
          }
          for (auto iVar = 0ul; iVar < nVar; iVar++) {
            dVdU[nSpecies+nDim][iVar]   = dTdU[iVar];
            dVdU[nSpecies+nDim+1][iVar] = dTvedU[iVar];
          }

          /*--- Calculate supplementary quantities ---*/
          const auto& Cvtrs = FluidModel->GetSpeciesCvTraRot();
          const auto& Cvve = nodes->GetCvve(iPoint);

          /*--- Take the primitive var. Jacobian & store in Jac. jj ---*/
          // Species mass fraction
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              Jacobian_j[iSpecies][jSpecies] += -Yst[iSpecies]*rho*Di[jSpecies]/dij;
            Jacobian_j[iSpecies][iSpecies] += rho*Di[iSpecies]/dij - SdYdn;
          }

          // Temperature
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
              Jacobian_j[nSpecies+nDim][iSpecies] += Jacobian_j[jSpecies][iSpecies]*hs[iSpecies];
            }
            Jacobian_j[nSpecies+nDim][nSpecies+nDim] += Res_Visc[iSpecies]/Area*(Ru/Ms[iSpecies] +
                                                                                 Cvtrs[iSpecies]  );
            Jacobian_j[nSpecies+nDim][nSpecies+nDim+1] += Res_Visc[iSpecies]/Area*Cvve[iSpecies];
          }

          // Vib.-El. Temperature
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              Jacobian_j[nSpecies+nDim+1][iSpecies] += Jacobian_j[jSpecies][iSpecies]*eves[iSpecies];
            Jacobian_j[nSpecies+nDim+1][nSpecies+nDim+1] += Res_Visc[iSpecies]/Area*Cvve[iSpecies];
          }

          /*--- Multiply by the transformation matrix and store in Jac. ii ---*/
          for (auto iVar = 0ul; iVar < nVar; iVar++)
            for (auto jVar = 0ul; jVar < nVar; jVar++)
              for (auto kVar = 0ul; kVar < nVar; kVar++)
                Jacobian_i[iVar][jVar] += Jacobian_j[iVar][kVar]*dVdU[kVar][jVar]*Area;

          /*--- Apply to the linear system ---*/
          Jacobian.SubtractBlock(iPoint, iPoint, Jacobian_i);
        }

      } else {

        if (implicit) {
          SU2_MPI::Error("Implicit not currently available for partially catalytic wall.",CURRENT_FUNCTION);
        }

        /*--- Identify the boundary ---*/
        string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

        /*--- Get isothermal wall temp ----*/
        const su2double Tw = config->GetIsothermal_Temperature(Marker_Tag);

        /*--- Get wall catalytic efficiency ----*/
        const su2double gam = config->GetCatalytic_Efficiency();

        /*--- Get cataltyic reaction map ---*/
        const auto& RxnTable = FluidModel->GetCatalyticRecombination();

        /*--- Common catalytic flux factor ---*/
        const su2double factor = gam*rho*sqrt(RuSI*Tw/2/PI_NUMBER)*Area;

        /*--- Compute catalytic recombination flux ---*/
        // Ref: 10.2514/6.2022-1636
        // ws = gam_s*Ys*rho_wall*sqrt(Ru*Tw/(2*Pi*M_combine)*Area
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          int Index = SU2_TYPE::Int(RxnTable(iSpecies,1));
          Res_Visc[iSpecies] = RxnTable(iSpecies,0)*factor*Vi[Index]/Vi[RHO_INDEX]*sqrt(1/Ms[Index]);
        }
      }

      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
        Res_Visc[nSpecies+nDim]   += (Res_Visc[iSpecies]*hs[iSpecies])*Area;
        Res_Visc[nSpecies+nDim+1] += (Res_Visc[iSpecies]*eves[iSpecies])*Area;
      }

      /*--- Viscous contribution to the residual at the wall ---*/
      LinSysRes.SubtractBlock(iPoint, Res_Visc);
    }
  }

  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    delete [] GradY[iSpecies];
  delete [] GradY;
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    delete [] dVdU[iVar];
  delete [] dVdU;
}

void CNEMONSSolver::BC_Smoluchowski_Maxwell(CGeometry *geometry,
                                            CSolver **solver_container,
                                            CNumerics *conv_numerics,
                                            CNumerics *visc_numerics,
                                            CConfig *config,
                                            unsigned short val_marker) {
  SU2_ZONE_SCOPED


  const bool ionization = config->GetIonization();

  if (ionization) {
    SU2_MPI::Error("NEED TO TAKE A CLOSER LOOK AT THE JACOBIAN W/ IONIZATION", CURRENT_FUNCTION);
  }

  /*--- Define 'proportional control' constant ---*/
  const su2double C = 1;

  /*---Define under-relaxation factors --- */
  const su2double alpha_V = 0.1;
  const su2double alpha_T = 1.0;

  /*--- Identify the boundary ---*/
  string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  /*--- Retrieve the specified wall temperature and accomodation coefficients---*/
  const su2double Twall = config->GetIsothermal_Temperature(Marker_Tag);
  const su2double TMAC  = 1.0;
  const su2double TAC   = 1.0;

  /*--- Extract necessary indices ---*/
  const unsigned short T_INDEX   = nodes->GetTIndex();
  const unsigned short VEL_INDEX = nodes->GetVelIndex();
  const unsigned short TVE_INDEX = nodes->GetTveIndex();

  /*--- Loop over boundary points to calculate energy flux ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for(auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
    const su2double Area = GeometryToolbox::Norm(nDim, Normal);

    su2double UnitNormal[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      UnitNormal[iDim] = Normal[iDim]/Area;

    /*--- Compute closest normal neighbor ---*/
    const auto jPoint = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Compute distance between wall & normal neighbor ---*/
    const auto Coord_i = geometry->nodes->GetCoord(iPoint);
    const auto Coord_j = geometry->nodes->GetCoord(jPoint);

    const su2double dij = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

    /*--- Calculate Pressure ---*/
    const su2double Pi   = nodes->GetPressure(iPoint);

    /*--- Calculate the gradient of temperature ---*/
    const su2double Ti   = nodes->GetTemperature(iPoint);
    const su2double Tj   = nodes->GetTemperature(jPoint);
    const su2double Tvei = nodes->GetTemperature_ve(iPoint);
    const su2double Tvej = nodes->GetTemperature_ve(jPoint);

    /*--- Rename variables for convenience ---*/
    const su2double ktr  = nodes->GetThermalConductivity(iPoint);
    const su2double kve  = nodes->GetThermalConductivity_ve(iPoint);

    /*--- Retrieve Cv*density ---*/
    const su2double rhoCvtr = nodes->GetRhoCv_tr(iPoint);
    const su2double rhoCvve = nodes->GetRhoCv_ve(iPoint);

    /*--- Retrieve Flow Data ---*/
    const  su2double Viscosity = nodes->GetLaminarViscosity(iPoint);
    const su2double Density   = nodes->GetDensity(iPoint);
    const su2double Gamma     = nodes->GetGamma(iPoint);

    /*--- Retrieve Primitive Gradients ---*/
    const auto Grad_PrimVar = nodes->GetGradient_Primitive(iPoint);

    /*--- Calculate specific gas constant --- */
    const su2double GasConstant = FluidModel->ComputeGasConstant();

    /*--- Calculate temperature gradients normal to surface---*/ //Doubt about minus sign
    const su2double dTn = GeometryToolbox::DotProduct(nDim, Grad_PrimVar[T_INDEX], UnitNormal);
    const su2double dTven = GeometryToolbox::DotProduct(nDim, Grad_PrimVar[TVE_INDEX], UnitNormal);

    /*--- Calculate molecular mean free path ---*/
    const su2double Lambda = Viscosity/Density*sqrt(PI_NUMBER/(2.0*GasConstant*Ti));

    /*--- Calculate Temperature Slip ---*/
    su2double Tslip = ((2.0-TAC)/TAC)*2.0*Gamma/(Gamma+1.0)/Prandtl_Lam*Lambda*dTn+Twall;

    su2double Tslip_ve = Twall;
    if (dTven !=0) Tslip_ve = (Tslip-Twall)*(kve*rhoCvtr/dTn)/(ktr*rhoCvve/dTven)+Twall;

    /*--- Calculate temperature gradients tangent to surface ---*/
    su2double Vector_Tangent_dT[MAXNDIM] = {0.0}, Vector_Tangent_dTve[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      Vector_Tangent_dT[iDim]   = Grad_PrimVar[T_INDEX][iDim] - dTn * UnitNormal[iDim];
      Vector_Tangent_dTve[iDim] = Grad_PrimVar[TVE_INDEX][iDim] - dTven * UnitNormal[iDim];
    }

    /*--- Calculate Heatflux tangent to surface ---*/
    su2double Vector_Tangent_HF[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      Vector_Tangent_HF[iDim] = -ktr*Vector_Tangent_dT[iDim]-kve*Vector_Tangent_dTve[iDim];

    /*--- Initialize viscous residual to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar ++) Res_Visc[iVar] = 0.0;

    /*--- Compute wall shear stress (using the stress tensor) ---*/
    su2double Tau[MAXNDIM][MAXNDIM] = {{0.0}};
    CNumerics::ComputeStressTensor(nDim, Tau, Grad_PrimVar+VEL_INDEX, Viscosity);

    su2double TauTangent[MAXNDIM] = {0.0};
    GeometryToolbox::TangentProjection(nDim,Tau,UnitNormal,TauTangent);

    /*--- Store the Slip Velocity at the wall */
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      Vector[iDim] = Lambda/Viscosity*(2.0-TMAC)/TMAC*(TauTangent[iDim])-3.0/4.0*(Gamma-1.0)/Gamma*Prandtl_Lam/Pi*Vector_Tangent_HF[iDim];

    /*--- Apply under-relaxation ---*/
    Tslip    = (1.0-alpha_T)*nodes->GetTemperature(iPoint)+(alpha_T)*Tslip;
    Tslip_ve = (1.0-alpha_T)*nodes->GetTemperature_ve(iPoint)+(alpha_T)*Tslip_ve;

    for (auto iDim = 0ul; iDim < nDim; iDim++){
      Vector[iDim] = (1.0-alpha_V)*nodes->GetVelocity(iPoint,iDim)+(alpha_V)*Vector[iDim];
    }

    nodes->SetVelocity_Old(iPoint,Vector);

    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      LinSysRes(iPoint, nSpecies+iDim) = 0.0;
      nodes->SetVal_ResTruncError_Zero(iPoint,nSpecies+iDim);
    }

    /*--- Apply to the linear system ---*/
    Res_Visc[nSpecies+nDim]   = ((ktr*(Ti-Tj)    + kve*(Tvei-Tvej)) +
                                 (ktr*(Tslip-Ti) + kve*(Tslip_ve-Tvei))*C)*Area/dij;
    Res_Visc[nSpecies+nDim+1] = (kve*(Tvei-Tvej) + kve*(Tslip_ve-Tvei)*C)*Area/dij;

    LinSysRes.SubtractBlock(iPoint, Res_Visc);
  }
  END_SU2_OMP_FOR
}

void CNEMONSSolver::SetTau_Wall_WF(CGeometry *geometry, CSolver **solver_container, const CConfig *config) {
  SU2_ZONE_SCOPED
    SU2_MPI::Error("Wall Functions not yet operational in NEMO.", CURRENT_FUNCTION);
}

