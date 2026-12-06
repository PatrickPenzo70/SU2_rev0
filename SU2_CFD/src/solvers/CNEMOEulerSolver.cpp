
#include <cstdlib>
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

#include <fstream>
#include "../../include/numerics/NEMO/CAxisymmetricStress.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

/*!
 * \file CNEMOEulerSolver.cpp
 * \brief Headers of the CNEMOEulerSolver class
 * \author S. R. Copeland, F. Palacios, W. Maier, C. Garbacz, J. Needels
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

#include "../../include/solvers/CNEMOEulerSolver.hpp"
#include "../../include/variables/CNEMONSVariable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../include/fluid/CMutationTCLib.hpp"
#include "../../include/fluid/CSU2TCLib.hpp"

namespace {

/*!
 * \brief Smoothed Heaviside step, 0.5*(1 + tanh(s/delta)); a sharp step if delta <= 0.
 */
su2double SmoothStep(su2double s, su2double delta) {
  if (delta > 0.0) return 0.5 * (1.0 + tanh(s / delta));
  return (s >= 0.0) ? 1.0 : 0.0;
}

/*!
 * \brief Shape (unit amplitude) of the arc Joule heat source at a point.
 *
 * Q(x,r) = Q0 * exp(-0.5*((r - y0)/sigma_r)^2)
 *             * 0.5*(1 + tanh((x - x_start)/delta_on))
 *             * exp(-(x - x_start)/L_decay)
 *             * 0.5*(1 - tanh((x - x_end)/delta_off))
 *
 * HEAT_SOURCE_CENTER = (x_start, y0, -), HEAT_SOURCE_AXES = (x_end, sigma_r, L_decay),
 * HEAT_SOURCE_RAMP = (delta_on, delta_off). Zero ramp widths give the old sharp window [x_start, x_end].
 */
su2double ArcHeatSourceShape(const CConfig* config, const su2double* Coord) {
  const su2double* OC      = config->GetHeatSource_Center();
  const su2double* HSParam = config->GetHeatSource_Axes();
  const su2double* Ramp    = config->GetHeatSource_Ramp();

  const su2double x_start = OC[0];
  const su2double y0      = OC[1];
  const su2double x_end   = HSParam[0];
  const su2double sigma_r = HSParam[1];
  const su2double L_decay = HSParam[2];

  const su2double x = Coord[0];
  const su2double y = Coord[1];

  const su2double radial_profile = exp(-0.5 * pow((y - y0) / sigma_r, 2.0));

  const su2double axial_profile = SmoothStep(x - x_start, Ramp[0]) *
                                  exp(-(x - x_start) / L_decay) *
                                  SmoothStep(x_end - x, Ramp[1]);

  return radial_profile * axial_profile;
}

/*!
 * \brief Parameters of the GAUSSIAN_ARC heat source, read from the config (lengths in m).
 */
struct GaussianArcParams {
  su2double x_tip, Ls, n, rp0, Lc, s0, ks, sA, Lw, L, z_end, d_off;
};

GaussianArcParams ReadGaussianArc(const CConfig* config) {
  const auto& st = config->GetHeatSource_ArcStart();   // (L_s, n)
  const auto& pk = config->GetHeatSource_ArcPeak();    // (r_p0, L_c)
  const auto& wd = config->GetHeatSource_ArcWidth();   // (s0, k_s, s_A, L_w)
  const auto& en = config->GetHeatSource_ArcEnd();     // (L, z_end, delta_off)
  return {config->GetHeatSource_Origin(), st[0], st[1], pk[0], pk[1],
          wd[0], wd[1], wd[2], wd[3], en[0], en[1], en[2]};
}

/*!
 * \brief Shape (unit amplitude) of the equivalent Gaussian arc source:
 * q_J/A = f_z(z) * exp(-(r - r_p(z))^2 / (2 s(z)^2)) * 0.5*(1 - tanh((z - z_end)/delta_off)),  z = x - x_tip.
 */
su2double GaussianArcShape(const GaussianArcParams& p, const su2double* Coord) {
  const su2double z = Coord[0] - p.x_tip;
  const su2double r = Coord[1];
  if (z <= 0.0) return 0.0;                       // behind the cathode tip, to avoid unwanted NaNs

  const su2double fz  = 1.0 - exp(-pow(z / p.Ls, p.n));
  const su2double rp  = p.rp0 * exp(-z / p.Lc);
  const su2double zs  = min(z, p.L);              // beyond L keep s = s(L): the exponential would blow up
  const su2double s   = p.s0 + p.ks * zs + p.sA * exp(-(p.L - zs) / p.Lw);
  const su2double cut = SmoothStep(p.z_end - z, p.d_off);

  return fz * exp(-0.5 * pow((r - rp) / s, 2.0)) * cut;
}

/*!
 * \brief Shape of the heat source selected by HEAT_SOURCE_MODEL.
 */
su2double HeatSourceShape(const CConfig* config, const su2double* Coord) {
  switch (config->GetKind_HeatSourceModel()) {
    case HEAT_SOURCE_MODEL::GAUSSIAN_ARC: return GaussianArcShape(ReadGaussianArc(config), Coord);
    case HEAT_SOURCE_MODEL::TANH_DECAY:   return ArcHeatSourceShape(config, Coord);
  }
  return 0.0;
}

}  // namespace


/*--- REV28C_GEOMETRY_MAPPING ---*/

void CNEMOEulerSolver::LoadAxisGeometry_REV28C(
    CGeometry* geometry,
    CConfig* config) {

  const char* directory =
      std::getenv("SU2_REV28C_GEOMETRY");

  if (!directory)
    return;

  if (!config->GetAxisymmetric() ||
      nDim != 2 ||
      SU2_MPI::GetSize() != 1 ||
      MGLevel != 0 ||
      nPoint != nPointDomain ||
      dynamic_grid) {

    throw std::runtime_error(
        "REV28C requires fixed serial 2D "
        "axisymmetric geometry without multigrid");
  }

  AxisGeo.Load(directory);

  if (AxisGeo.GetNumberOfNodes() != nPoint)
    throw std::runtime_error(
        "REV28C node count mismatch");

  if (AxisGeo.GetNumberOfEdges() !=
      geometry->GetnEdge())
    throw std::runtime_error(
        "REV28C edge count mismatch");

  double maxCoordError = 0.0;
  double maxAreaRelativeError = 0.0;

  double totalVolume = 0.0;
  double axisVolume = 0.0;

  unsigned long axisNodes = 0;

  std::set<unsigned long> visitedNodes;

  // -------------------------------------------
  // Node mapping
  // -------------------------------------------

  for (unsigned long iPoint = 0;
       iPoint < nPoint; ++iPoint) {

    const auto id =
        geometry->nodes->GetGlobalIndex(iPoint);

    if (!visitedNodes.insert(id).second)
      throw std::runtime_error(
          "REV28C duplicate global node");

    const auto& data = AxisGeo.GetNode(id);

    const auto coord =
        geometry->nodes->GetCoord(iPoint);

    const double dz = coord[0] - data.z;
    const double dr = coord[1] - data.r;

    const double error =
        std::hypot(dz, dr);

    maxCoordError =
        std::max(maxCoordError, error);

    const double area =
        geometry->nodes->GetVolume(iPoint);

    const double relativeError =
        std::abs(area - data.area2D) /
        data.area2D;

    maxAreaRelativeError =
        std::max(
            maxAreaRelativeError,
            relativeError);

    totalVolume += data.volume;

    if (std::abs(data.r) < 1.0e-12) {

      ++axisNodes;

      axisVolume += data.volume;
    }
  }

  // -------------------------------------------
  // Internal face mapping
  // -------------------------------------------

  unsigned long mappedEdges = 0;
  unsigned long reversedEdges = 0;

  double minNormalCosine = 1.0;

  std::set<CAxisymmetricGeometry::EdgeKey>
      visitedEdges;

  for (unsigned long iEdge = 0;
       iEdge < geometry->GetnEdge();
       ++iEdge) {

    const auto iPoint =
        geometry->edges->GetNode(iEdge, 0);

    const auto jPoint =
        geometry->edges->GetNode(iEdge, 1);

    const auto i =
        geometry->nodes->GetGlobalIndex(iPoint);

    const auto j =
        geometry->nodes->GetGlobalIndex(jPoint);

    if (!visitedEdges.insert(
          {std::min(i,j), std::max(i,j)}
        ).second)
      throw std::runtime_error(
          "REV28C duplicate internal edge");

    const auto A =
        AxisGeo.GetInternalNormal(i,j);

    const auto N =
        geometry->edges->GetNormal(iEdge);

    const double normA =
        std::hypot(A[0], A[1]);

    const double normN =
        std::hypot(
            double(N[0]), double(N[1]));

    if (normA <= 0.0 || normN <= 0.0)
      throw std::runtime_error(
          "REV28C invalid internal normal");

    const double dot =
        A[0]*N[0] + A[1]*N[1];

    const double cosine =
        dot/(normA*normN);

    minNormalCosine =
        std::min(minNormalCosine, cosine);

    if (dot <= 0.0)
      ++reversedEdges;

    ++mappedEdges;
  }

  // -------------------------------------------
  // Boundary marker mapping
  // -------------------------------------------

  unsigned long mappedBoundary = 0;
  unsigned long zeroBoundary = 0;

  std::set<CAxisymmetricGeometry::BoundaryKey>
      visitedBoundary;

  for (unsigned short iMarker = 0;
       iMarker < nMarker;
       ++iMarker) {

    const auto tag =
        config->GetMarker_All_TagBound(iMarker);

    double Az = 0.0;
    double Ar = 0.0;

    for (unsigned long iVertex = 0;
         iVertex < geometry->nVertex[iMarker];
         ++iVertex) {

      const auto iPoint =
          geometry->vertex[iMarker][iVertex]
              ->GetNode();

      const auto id =
          geometry->nodes->GetGlobalIndex(iPoint);

      if (!visitedBoundary.insert(
            {tag,id}).second)
        throw std::runtime_error(
            "REV28C duplicate boundary vertex");

      const auto A =
          AxisGeo.GetBoundaryNormal(tag,id);

      Az += A[0];
      Ar += A[1];

      if (std::hypot(A[0],A[1]) < 1.0e-25)
        ++zeroBoundary;

      ++mappedBoundary;
    }

    std::cout
        << "[REV28C_MARKER]"
        << " Tag=" << tag
        << " Az_m2=" << Az
        << " Ar_m2=" << Ar
        << std::endl;
  }

  const auto closure = AxisGeo.CheckClosure();

  std::cout
      << "[REV28C_MAPPING]"
      << " Nodes=" << nPoint
      << " Edges=" << mappedEdges
      << " BoundaryVertices=" << mappedBoundary
      << " AxisNodes=" << axisNodes
      << " ZeroBoundaryNormals=" << zeroBoundary
      << " ReversedEdges=" << reversedEdges
      << " MinNormalCosine=" << minNormalCosine
      << " MaxCoordError_m=" << maxCoordError
      << " MaxAreaRelativeError="
      << maxAreaRelativeError
      << " TotalVolume_m3=" << totalVolume
      << " AxisVolume_m3=" << axisVolume
      << " ClosureZ_m2=" << closure[0]
      << " ClosureR_m2=" << closure[1]
      << std::endl;

  if (maxCoordError > 1.0e-10 ||
      maxAreaRelativeError > 1.0e-8 ||
      reversedEdges != 0 ||
      mappedBoundary !=
          AxisGeo.GetNumberOfBoundaryNodes() ||
      closure[0] > 1.0e-12 ||
      closure[1] > 1.0e-12) {

    throw std::runtime_error(
        "REV28C geometry mapping FAILED");
  }

  AxisGeoLoaded = true;

  std::cout
      << "[REV28C] GEOMETRY MAPPING PASSED"
      << std::endl;
}

CNEMOEulerSolver::CNEMOEulerSolver(CGeometry *geometry, CConfig *config,
                           unsigned short iMesh, const bool navier_stokes) :
  CFVMFlowSolverBase<CNEMOEulerVariable, ENUM_REGIME::COMPRESSIBLE>(*geometry, *config) {
  SU2_ZONE_SCOPED

  /*--- Based on the navier_stokes boolean, determine if this constructor is
   *    being called by itself, or by its derived class CNEMONSSolver. ---*/
  string description;
  if (navier_stokes) {
    description = "Navier-Stokes";
  }
  else {
    description = "Euler";
  }

  const auto nZone = geometry->GetnZone();
  const bool restart = (config->GetRestart() || config->GetRestart_Flow());
  const auto direct_diff = config->GetDirectDiff();
  const bool dual_time = (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST) ||
                         (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND);
  const bool time_stepping = (config->GetTime_Marching() == TIME_MARCHING::TIME_STEPPING);
  const bool adjoint = config->GetContinuous_Adjoint() || config->GetDiscrete_Adjoint();

  int Unst_RestartIter = 0;

  /*--- A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain ---*/
  dynamic_grid = config->GetDynamic_Grid();

  /*--- Store the multigrid level. ---*/
  MGLevel = iMesh;

  /*--- Check for a restart file to evaluate if there is a change in the AoA
  before non-dimensionalizing ---*/
  if (restart && (iMesh == MESH_0) && nZone <=1 ) {

    /*--- Modify file name for a dual-time unsteady restart ---*/
    if (dual_time) {
      if (adjoint) Unst_RestartIter = SU2_TYPE::Int(config->GetUnst_AdjointIter())-1;
      else if (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST)
        Unst_RestartIter = SU2_TYPE::Int(config->GetRestart_Iter())-1;
      else Unst_RestartIter = SU2_TYPE::Int(config->GetRestart_Iter())-2;
    }

    /*--- Modify file name for a time stepping unsteady restart ---*/
    if (time_stepping) {
      if (adjoint) Unst_RestartIter = SU2_TYPE::Int(config->GetUnst_AdjointIter())-1;
      else Unst_RestartIter = SU2_TYPE::Int(config->GetRestart_Iter())-1;
    }

    string filename_ = "flow";
    filename_ = config->GetFilename(filename_, ".meta", Unst_RestartIter);

    /*--- Read and store the restart metadata ---*/
    Read_SU2_Restart_Metadata(geometry, config, false, filename_);

  }

  /*--- Define geometric constants in the solver structure ---*/
  nSpecies     = config->GetnSpecies();
  nMarker      = config->GetnMarker_All();
  nDim         = geometry->GetnDim();
  nPoint       = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  LoadAxisGeometry_REV28C(geometry, config);


  /*--- Set size of the conserved and primitive vectors ---*/
  //     U: [rho1, ..., rhoNs, rhou, rhov, rhow, rhoe, rhoeve]^T
  //     V: [rho1, ..., rhoNs, T, Tve, u, v, w, P, rho, h, a, rhoCvtr, rhoCvve]^T
  // GradV: [rho1, ..., rhoNs, T, Tve, u, v, w, P, rho, h, a, rhoCvtr, rhoCvve]^T
  // Viscous: append [mu, mu_t]^T
  nVar         = nSpecies + nDim + 2;
  if (navier_stokes) { nPrimVar   = nSpecies + nDim + 10; }
  else {               nPrimVar   = nSpecies +nDim +8;    }
  nPrimVarGrad = nSpecies + nDim + 8;

  /*--- Initialize nVarGrad for deallocation ---*/
  nVarGrad     = nPrimVarGrad;

  /*--- Store the number of vertices on each marker for deallocation ---*/
  nVertex.resize(nMarker);
  for (auto iMarker = 0ul; iMarker < nMarker; iMarker++)
    nVertex[iMarker] = geometry->nVertex[iMarker];

  MassFrac_Inf = config->GetGas_Composition();

  /*--- Perform the non-dimensionalization for the flow equations using the
    specified reference values. ---*/
  SetNondimensionalization(config, iMesh);

  /// TODO: This type of variables will be replaced.

  AllocateTerribleLegacyTemporaryVariables();

  /*--- Allocate base class members. ---*/

  Allocate(*config);

  /*--- Allocate Jacobians for implicit time-stepping ---*/
  if (config->GetKind_TimeIntScheme_Flow() == EULER_IMPLICIT) {

    /*--- Jacobians and vector  structures for implicit computations ---*/
    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (" << description << "). MG level: " << iMesh <<"." << endl;
    Jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config);
  }
  else {
    if (rank == MASTER_NODE)  cout<< "Explicit Scheme. No Jacobian structure (" << description << "). MG level: " << iMesh <<"."<<endl;
  }

  /*--- Read farfield conditions from the config file ---*/
  Mach_Inf            = config->GetMach();
  Density_Inf         = config->GetDensity_FreeStreamND();
  Pressure_Inf        = config->GetPressure_FreeStreamND();
  Velocity_Inf        = config->GetVelocity_FreeStreamND();
  Temperature_Inf     = config->GetTemperature_FreeStreamND();
  Temperature_ve_Inf  = config->GetTemperature_ve_FreeStreamND();

  /*--- Initialize the secondary values for direct derivative approximations ---*/
  switch(direct_diff) {
  case NO_DERIVATIVE:
    /*--- Default ---*/
    break;
  case D_DENSITY:
    SU2_TYPE::SetDerivative(Density_Inf, 1.0);
    break;
  case D_PRESSURE:
    SU2_TYPE::SetDerivative(Pressure_Inf, 1.0);
    break;
  case D_TEMPERATURE:
    SU2_TYPE::SetDerivative(Temperature_Inf, 1.0);
    break;
  case D_MACH: case D_AOA:
  case D_SIDESLIP: case D_REYNOLDS:
  case D_TURB2LAM: case D_DESIGN:
    /*--- Already done in postprocessing of config ---*/
    break;
  default:
    break;
  }

  SetReferenceValues(*config);

  /*--- Vectorize free stream Mach number based on AoA & AoS ---*/
  su2double *Mvec_Inf;
  Mvec_Inf = new su2double[nDim];
  const su2double Alpha = config->GetAoA()*PI_NUMBER/180.0;
  const su2double Beta = config->GetAoS()*PI_NUMBER/180.0;
  if (nDim == 2) {
    Mvec_Inf[0] = cos(Alpha)*Mach_Inf;
    Mvec_Inf[1] = sin(Alpha)*Mach_Inf;
  }
  if (nDim == 3) {
    Mvec_Inf[0] = cos(Alpha)*cos(Beta)*Mach_Inf;
    Mvec_Inf[1] = sin(Beta)*Mach_Inf;
    Mvec_Inf[2] = sin(Alpha)*cos(Beta)*Mach_Inf;
  }

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  if (navier_stokes) {
    nodes      = new CNEMONSVariable    (Pressure_Inf, MassFrac_Inf, Mvec_Inf,
                                         Temperature_Inf, Temperature_ve_Inf,
                                         nPoint, nDim, nVar, nPrimVar, nPrimVarGrad,
                                         config, FluidModel);
    node_infty = new CNEMONSVariable    (Pressure_Inf, MassFrac_Inf, Mvec_Inf,
                                        Temperature_Inf, Temperature_ve_Inf,
                                        1, nDim, nVar, nPrimVar, nPrimVarGrad,
                                        config, FluidModel);
  } else {
    nodes      = new CNEMOEulerVariable(Pressure_Inf, MassFrac_Inf, Mvec_Inf,
                                        Temperature_Inf, Temperature_ve_Inf,
                                        nPoint, nDim, nVar, nPrimVar, nPrimVarGrad,
                                        config, FluidModel);
    node_infty = new CNEMOEulerVariable(Pressure_Inf, MassFrac_Inf, Mvec_Inf,
                                        Temperature_Inf, Temperature_ve_Inf,
                                        1, nDim, nVar, nPrimVar, nPrimVarGrad,
                                        config, FluidModel);
  }
  SetBaseClassPointerToNodes();

  node_infty->SetPrimVar(0, FluidModel);

  /*--- Initial comms. ---*/

  CommunicateInitialState(geometry, config);

  /*--- Add the solver name. ---*/
  SolverName = "NEMO.FLOW";

  /*--- Finally, check that the static arrays will be large enough (keep this
   *    check at the bottom to make sure we consider the "final" values). ---*/
  if((nDim > MAXNDIM) || (nPrimVar > MAXNVAR))
    SU2_MPI::Error("Oops! The CNEMOEulerSolver static array sizes are not large enough.",CURRENT_FUNCTION);

   /*--- Deallocate arrays ---*/
  delete [] Mvec_Inf;

}

CNEMOEulerSolver::~CNEMOEulerSolver() {
  SU2_ZONE_SCOPED

  delete node_infty;
  delete FluidModel;

}

void CNEMOEulerSolver::CommonPreprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config, unsigned short iMesh,
                                           unsigned short iRKStep, unsigned short RunTime_EqSystem, bool Output) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool center = (config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED);
  const bool center_jst = (config->GetKind_Centered_Flow() == CENTERED::JST) && (iMesh == MESH_0);
  const bool center_jst_ke = (config->GetKind_Centered_Flow() == CENTERED::JST_KE) && (iMesh == MESH_0);

  /*--- Set the primitive variables ---*/
  ompMasterAssignBarrier(ErrorCounter,0);
  SU2_OMP_ATOMIC
  ErrorCounter += SetPrimitive_Variables(solver_container, config, Output);

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
  { /*--- Ops that are not OpenMP parallel go in this block. ---*/

    if ((iMesh == MESH_0) && (config->GetComm_Level() == COMM_FULL)) {
      unsigned long tmp = ErrorCounter;
      SU2_MPI::Allreduce(&tmp, &ErrorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      config->SetNonphysical_Points(ErrorCounter);

      if ((rank == MASTER_NODE) && (ErrorCounter != 0))
        cout << "Warning. The initial solution contains "<< ErrorCounter << " points that are not physical." << endl;
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Artificial dissipation ---*/

  if (center && !Output) {
    SetMax_Eigenvalue(geometry, config);
    if (center_jst) SetUndivided_Laplacian(geometry, config);
    if (center_jst || center_jst_ke) SetCentered_Dissipation_Sensor(geometry, config);
  }

  /*--- Set Pressure diffusion sensor ---*/
  if (config->GetKind_Upwind_Flow() == UPWIND::AUSMPLUSM)
    SetPressureDiffusionSensor(geometry, config);

  /*--- Initialize the Jacobian matrix and residual, not needed for the reducer strategy
   *    as we set blocks (including diagonal ones) and completely overwrite. ---*/

  if(!ReducerStrategy && !Output) {
    LinSysRes.SetValZero();
    if (implicit) Jacobian.SetValZero();
  }
}

void CNEMOEulerSolver::Preprocessing(CGeometry *geometry, CSolver **solver_container,
                                     CConfig *config, unsigned short iMesh,
                                     unsigned short iRKStep,
                                     unsigned short RunTime_EqSystem, bool Output) {
  SU2_ZONE_SCOPED
  const unsigned long InnerIter = config->GetInnerIter();
  const bool muscl       = config->GetMUSCL_Flow() && (iMesh == MESH_0);
  const bool limiter     = (config->GetKind_SlopeLimit_Flow() != LIMITER::NONE) && (InnerIter <= config->GetLimiterIter());
  const bool center      = config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED;
  const bool van_albada  = config->GetKind_SlopeLimit_Flow() == LIMITER::VAN_ALBADA_EDGE;

  /*--- Common preprocessing steps ---*/
  CommonPreprocessing(geometry, solver_container, config, iMesh, iRKStep, RunTime_EqSystem, Output);

  /*--- Upwind second order reconstruction ---*/
  if (muscl && !center && !Output) {

    /*--- Calculate the gradients ---*/
    if (config->GetKind_Gradient_Method() == GREEN_GAUSS) {
      SetPrimitive_Gradient_GG(geometry, config, true);
    }
    if (config->GetKind_Gradient_Method() == WEIGHTED_LEAST_SQUARES) {
      SetPrimitive_Gradient_LS(geometry, config, true);
    }

    /*--- Limiter computation ---*/
    if (limiter && !van_albada) {
      SetPrimitive_Limiter(geometry, config);
    }
  }
}

unsigned long CNEMOEulerSolver::SetPrimitive_Variables(CSolver **solver_container, CConfig *config, bool Output) {
  SU2_ZONE_SCOPED

  unsigned long nonPhysicalPoints = 0;
  bool nonphysical = true;

  for (auto iPoint = 0ul; iPoint < nPoint; iPoint ++) {

    /*--- Incompressible flow, primitive variables ---*/

    nonphysical = nodes->SetPrimVar(iPoint,FluidModel);

    /* Check for non-realizable states for reporting. */

    if (nonphysical) nonPhysicalPoints++;

    /*--- Initialize the convective, source and viscous residual vector ---*/

    if (!Output) LinSysRes.SetBlock_Zero(iPoint);

  }

  return nonPhysicalPoints;
}

void CNEMOEulerSolver::SetTime_Step(CGeometry *geometry, CSolver **solver_container, CConfig *config,
                                    unsigned short iMesh, unsigned long Iteration) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator() (const CNEMOEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      return 0.5 * (nodes.GetSoundSpeed(iPoint) + nodes.GetSoundSpeed(jPoint));
    }

    FORCEINLINE su2double operator() (const CNEMOEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetSoundSpeed(iPoint);
    }

  } soundSpeed;

  /*--- Define an object to compute the viscous eigenvalue. ---*/
  struct LambdaVisc {
    FORCEINLINE su2double lambda(su2double lamVisc, su2double eddyVisc, su2double rho, su2double k, su2double cv) const {
      /*--- Determine the viscous spectral radius and apply it to the control volume ---*/
      const su2double Lambda_1 = (4.0/3.0)*(lamVisc + eddyVisc);
      return (Lambda_1 + k/cv)/rho;
    }

    FORCEINLINE su2double operator() (const CNEMOEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      const su2double lamVisc = 0.5*(nodes.GetLaminarViscosity(iPoint) + nodes.GetLaminarViscosity(jPoint));
      const su2double eddyVisc = 0.5*(nodes.GetEddyViscosity(iPoint) + nodes.GetEddyViscosity(jPoint));
      const su2double thermalCond = 0.5*(nodes.GetThermalConductivity(iPoint) + nodes.GetThermalConductivity(jPoint) +
                                   nodes.GetThermalConductivity_ve(iPoint) + nodes.GetThermalConductivity_ve(jPoint));
      const su2double density = 0.5*(nodes.GetDensity(iPoint) + nodes.GetDensity(jPoint));
      const su2double cv = 0.5*(nodes.GetRhoCv_tr(iPoint) + nodes.GetRhoCv_ve(iPoint) +
                          nodes.GetRhoCv_tr(jPoint) + nodes.GetRhoCv_ve(jPoint))/ density;
      return lambda(lamVisc, eddyVisc, density, thermalCond, cv);
    }

    FORCEINLINE su2double operator() (const CNEMOEulerVariable& nodes, unsigned long iPoint) const {
      const su2double lamVisc = nodes.GetLaminarViscosity(iPoint);
      const su2double eddyVisc = nodes.GetEddyViscosity(iPoint);
      const su2double thermalCond = nodes.GetThermalConductivity(iPoint) + nodes.GetThermalConductivity_ve(iPoint);
      const su2double density = nodes.GetDensity(iPoint);
      const su2double cv = (nodes.GetRhoCv_tr(iPoint) + nodes.GetRhoCv_ve(iPoint))/ density;
      return lambda(lamVisc, eddyVisc, density, thermalCond, cv);
    }

  } lambdaVisc;

  /*--- Now instantiate the generic implementation with the two functors above. ---*/

  SetTime_Step_impl(soundSpeed, lambdaVisc, geometry, solver_container, config, iMesh, Iteration);

  /*--- REV28H1B: physical spectral radius diagnostics.
        No changes to the active time step or residual. ---*/

  if (std::getenv("SU2_REV28H_SPECTRAL") != nullptr) {

    if (!AxisGeoLoaded ||
        !config->GetAxisymmetric() ||
        nDim != 2 ||
        dynamic_grid ||
        iMesh != 0 ||
        SU2_MPI::GetSize() != 1 ||
        omp_get_max_threads() != 1 ||
        nPoint != nPointDomain ||
        config->GetKind_TimeIntScheme() != RUNGE_KUTTA_EXPLICIT) {

      SU2_MPI::Error(
          "Invalid REV28H1B configuration",
          CURRENT_FUNCTION);
    }

    const bool viscous = config->GetViscous();

    std::vector<double> invOld(nPointDomain, 0.0);
    std::vector<double> invAxi(nPointDomain, 0.0);

    std::vector<double> viscOld(nPointDomain, 0.0);
    std::vector<double> viscAxi(nPointDomain, 0.0);

    unsigned long edgeCount = 0;
    unsigned long boundaryCount = 0;
    unsigned long axisNodes = 0;

    /*--- Internal faces ---*/

    for (unsigned long iEdge = 0;
         iEdge < geometry->GetnEdge(); ++iEdge) {

      const auto i =
          geometry->edges->GetNode(iEdge, 0);

      const auto j =
          geometry->edges->GetNode(iEdge, 1);

      const auto gi =
          geometry->nodes->GetGlobalIndex(i);

      const auto gj =
          geometry->nodes->GetGlobalIndex(j);

      const auto N =
          geometry->edges->GetNormal(iEdge);

      const auto A =
          AxisGeo.GetInternalNormal(gi, gj);

      const su2double NormalAxi[2] = {
          A[0], A[1]
      };

      const double areaOld2 =
          N[0]*N[0] + N[1]*N[1];

      const double areaAxi2 =
          A[0]*A[0] + A[1]*A[1];

      const double a =
          soundSpeed(*nodes, i, j);

      const double unOld =
          0.5*(nodes->GetProjVel(i,N) +
               nodes->GetProjVel(j,N));

      const double unAxi =
          0.5*(nodes->GetProjVel(i,NormalAxi) +
               nodes->GetProjVel(j,NormalAxi));

      const double lOld =
          std::abs(unOld) +
          a*std::sqrt(areaOld2);

      const double lAxi =
          std::abs(unAxi) +
          a*std::sqrt(areaAxi2);

      invOld[i] += lOld;
      invOld[j] += lOld;

      invAxi[i] += lAxi;
      invAxi[j] += lAxi;

      if (viscous) {

        const double D =
            lambdaVisc(*nodes, i, j);

        viscOld[i] += D*areaOld2;
        viscOld[j] += D*areaOld2;

        viscAxi[i] += D*areaAxi2;
        viscAxi[j] += D*areaAxi2;
      }

      ++edgeCount;
    }

    /*--- Boundary faces:
          preserve the original SU2 marker selection. ---*/

    for (unsigned short m = 0;
         m < geometry->GetnMarker(); ++m) {

      const auto kind =
          config->GetMarker_All_KindBC(m);

      if (kind == INTERNAL_BOUNDARY ||
          kind == SYMMETRY_PLANE ||
          kind == EULER_WALL ||
          kind == NEARFIELD_BOUNDARY ||
          kind == PERIODIC_BOUNDARY)
        continue;

      const auto tag =
          config->GetMarker_All_TagBound(m);

      for (unsigned long v = 0;
           v < geometry->GetnVertex(m); ++v) {

        const auto i =
            geometry->vertex[m][v]->GetNode();

        if (!geometry->nodes->GetDomain(i))
          continue;

        const auto gi =
            geometry->nodes->GetGlobalIndex(i);

        const auto N =
            geometry->vertex[m][v]->GetNormal();

        const auto A =
            AxisGeo.GetBoundaryNormal(tag, gi);

        const su2double NormalAxi[2] = {
            A[0], A[1]
        };

        const double areaOld2 =
            N[0]*N[0] + N[1]*N[1];

        const double areaAxi2 =
            A[0]*A[0] + A[1]*A[1];

        const double a =
            soundSpeed(*nodes, i);

        invOld[i] +=
            std::abs(nodes->GetProjVel(i,N)) +
            a*std::sqrt(areaOld2);

        invAxi[i] +=
            std::abs(
                nodes->GetProjVel(i,NormalAxi)) +
            a*std::sqrt(areaAxi2);

        if (viscous) {

          const double D =
              lambdaVisc(*nodes,i);

          viscOld[i] += D*areaOld2;
          viscAxi[i] += D*areaAxi2;
        }

        ++boundaryCount;
      }
    }

    /*--- Validate original reconstruction and
          physical spectral radii. ---*/

    double maxInvError = 0.0;
    double maxViscError = 0.0;

    double minInvAxi = 1.0e300;
    double maxInvAxi = 0.0;

    double minViscAxi = 1.0e300;
    double maxViscAxi = 0.0;

    double minAxisInv = 1.0e300;
    double maxAxisInv = 0.0;

    for (unsigned long i = 0;
         i < nPointDomain; ++i) {

      const auto gi =
          geometry->nodes->GetGlobalIndex(i);

      const double volume =
          AxisGeo.GetVolume(gi);

      const double radius =
          geometry->nodes->GetCoord(i)[1];

      const double refInv =
          nodes->GetMax_Lambda_Inv(i);

      if (!std::isfinite(volume) ||
          volume <= 0.0 ||
          !std::isfinite(refInv) ||
          refInv <= 0.0 ||
          !std::isfinite(invOld[i]) ||
          !std::isfinite(invAxi[i]) ||
          invAxi[i] <= 0.0) {

        SU2_MPI::Error(
            "Invalid physical inviscid spectral radius",
            CURRENT_FUNCTION);
      }

      const double invError =
          std::abs(invOld[i]-refInv) /
          std::max(std::abs(refInv),1.0e-300);

      maxInvError =
          std::max(maxInvError,invError);

      minInvAxi =
          std::min(minInvAxi,invAxi[i]);

      maxInvAxi =
          std::max(maxInvAxi,invAxi[i]);

      if (std::abs(radius) < 1.0e-14) {

        ++axisNodes;

        minAxisInv =
            std::min(minAxisInv,invAxi[i]);

        maxAxisInv =
            std::max(maxAxisInv,invAxi[i]);
      }

      if (viscous) {

        const double refVisc =
            nodes->GetMax_Lambda_Visc(i);

        if (!std::isfinite(refVisc) ||
            refVisc <= 0.0 ||
            !std::isfinite(viscOld[i]) ||
            !std::isfinite(viscAxi[i]) ||
            viscAxi[i] <= 0.0) {

          SU2_MPI::Error(
              "Invalid physical viscous spectral radius",
              CURRENT_FUNCTION);
        }

        const double viscError =
            std::abs(viscOld[i]-refVisc) /
            std::max(std::abs(refVisc),1.0e-300);

        maxViscError =
            std::max(maxViscError,viscError);

        minViscAxi =
            std::min(minViscAxi,viscAxi[i]);

        maxViscAxi =
            std::max(maxViscAxi,viscAxi[i]);
      }
    }

    std::cout
        << "[REV28H1B_GEOMETRY]"
        << " Nodes=" << nPointDomain
        << " Edges=" << edgeCount
        << " BoundaryVertices=" << boundaryCount
        << " AxisNodes=" << axisNodes
        << std::endl;

    std::cout
        << "[REV28H1B_INVISCID]"
        << " MinLambdaAxi_m3_s=" << minInvAxi
        << " MaxLambdaAxi_m3_s=" << maxInvAxi
        << " MaxOriginalError=" << maxInvError
        << std::endl;

    if (viscous) {

      std::cout
          << "[REV28H1B_VISCOUS]"
          << " MinLambdaAxi_m6_s=" << minViscAxi
          << " MaxLambdaAxi_m6_s=" << maxViscAxi
          << " MaxOriginalError=" << maxViscError
          << std::endl;
    }

    std::cout
        << "[REV28H1B_AXIS]"
        << " Nodes=" << axisNodes
        << " MinLambdaAxi_m3_s=" << minAxisInv
        << " MaxLambdaAxi_m3_s=" << maxAxisInv
        << std::endl;

    if (nPointDomain != 15878 ||
        edgeCount != 46572 ||
        axisNodes != 391 ||
        maxInvError > 1.0e-12 ||
        maxViscError > 1.0e-12) {

      SU2_MPI::Error(
          "REV28H1B validation failed",
          CURRENT_FUNCTION);
    }

    std::cout
        << "[REV28H1B] PHYSICAL SPECTRAL RADIUS PASSED"
        << std::endl;

    /*--- REV28H2A: physical CFL time step.
          Diagnostic only: do not modify active dt. ---*/

    if (std::getenv("SU2_REV28H_CFL") != nullptr) {

      const double Kv = 0.25;
      const double dtMax = config->GetMax_DeltaTime();

      double minOld = 1.0e300;
      double maxOld = 0.0;

      double minAxi = 1.0e300;
      double maxAxi = 0.0;

      double minConv = 1.0e300;
      double maxConv = 0.0;

      double minVisc = 1.0e300;
      double maxVisc = 0.0;

      double minRatio = 1.0e300;
      double maxRatio = 0.0;

      double minAxisDt = 1.0e300;
      double maxAxisDt = 0.0;

      double minAxisRatio = 1.0e300;
      double maxAxisRatio = 0.0;

      double maxOriginalError = 0.0;

      long double sumRatio = 0.0;
      long double sumAxisRatio = 0.0;

      unsigned long countConv = 0;
      unsigned long countVisc = 0;
      unsigned long countCap = 0;

      unsigned long countSmaller = 0;
      unsigned long countLarger = 0;
      unsigned long countEqual = 0;

      unsigned long countAxis = 0;

      unsigned long minDtID = 0;
      unsigned long maxDtID = 0;

      unsigned long minRatioID = 0;
      unsigned long maxRatioID = 0;

      std::ofstream csv(
          "PRIMO_TEST/diagnostics/rev28h2a_cfl.csv");

      if (!csv.is_open()) {

        SU2_MPI::Error(
            "REV28H2A: cannot open CSV",
            CURRENT_FUNCTION);
      }

      csv.precision(17);

      csv << "PointID,z_m,r_m,"
          << "Area2D_m2,VolumeAxi_m3,CFL,"
          << "LambdaConvOld,LambdaConvAxi,"
          << "LambdaViscOld,LambdaViscAxi,"
          << "DtOld_s,DtConvAxi_s,DtViscAxi_s,"
          << "DtAxi_s,Ratio,Limiter\n";

      for (unsigned long i = 0;
           i < nPointDomain; ++i) {

        const auto gid =
            geometry->nodes->GetGlobalIndex(i);

        const double z =
            geometry->nodes->GetCoord(i)[0];

        const double r =
            geometry->nodes->GetCoord(i)[1];

        const double area =
            geometry->nodes->GetVolume(i);

        const double volume =
            AxisGeo.GetVolume(gid);

        const double cfl =
            nodes->GetLocalCFL(i);

        const double dtActive =
            nodes->GetDelta_Time(i);

        if (!(area > 0.0) ||
            !(volume > 0.0) ||
            !(cfl > 0.0) ||
            !(dtActive > 0.0) ||
            !(dtMax > 0.0) ||
            !std::isfinite(dtActive)) {

          SU2_MPI::Error(
              "REV28H2A: invalid input",
              CURRENT_FUNCTION);
        }

        /*--- Original planar formulation ---*/

        const double dtConvOld =
            cfl * area / invOld[i];

        const double dtViscOld =
            viscous
            ? cfl * Kv * area * area / viscOld[i]
            : 1.0e300;

        const double dtOld =
            std::min(
                std::min(dtConvOld,dtViscOld),
                dtMax);

        /*--- Physical axisymmetric formulation ---*/

        const double dtConvAxi =
            cfl * volume / invAxi[i];

        const double dtViscAxi =
            viscous
            ? cfl * Kv * volume * volume / viscAxi[i]
            : 1.0e300;

        const double dtAxi =
            std::min(
                std::min(dtConvAxi,dtViscAxi),
                dtMax);

        const double ratio =
            dtAxi / dtActive;

        if (!std::isfinite(dtOld) ||
            !std::isfinite(dtAxi) ||
            !std::isfinite(dtConvAxi) ||
            !std::isfinite(dtViscAxi) ||
            !std::isfinite(ratio) ||
            dtOld <= 0.0 ||
            dtAxi <= 0.0 ||
            dtConvAxi <= 0.0 ||
            dtViscAxi <= 0.0 ||
            ratio <= 0.0) {

          SU2_MPI::Error(
              "REV28H2A: invalid time step",
              CURRENT_FUNCTION);
        }

        const double originalError =
            std::abs(dtOld-dtActive) /
            std::max(std::abs(dtActive),1.0e-300);

        maxOriginalError =
            std::max(maxOriginalError,originalError);

        /*--- Identify limiting mechanism ---*/

        const char* limiter = "CONVECTIVE";

        if (dtMax <= dtConvAxi &&
            dtMax <= dtViscAxi) {

          limiter = "MAX_DT";
          ++countCap;

        } else if (dtViscAxi < dtConvAxi) {

          limiter = "VISCOUS";
          ++countVisc;

        } else {

          ++countConv;
        }

        minOld = std::min(minOld,dtActive);
        maxOld = std::max(maxOld,dtActive);

        minConv = std::min(minConv,dtConvAxi);
        maxConv = std::max(maxConv,dtConvAxi);

        minVisc = std::min(minVisc,dtViscAxi);
        maxVisc = std::max(maxVisc,dtViscAxi);

        if (dtAxi < minAxi) {
          minAxi = dtAxi;
          minDtID = gid;
        }

        if (dtAxi > maxAxi) {
          maxAxi = dtAxi;
          maxDtID = gid;
        }

        if (ratio < minRatio) {
          minRatio = ratio;
          minRatioID = gid;
        }

        if (ratio > maxRatio) {
          maxRatio = ratio;
          maxRatioID = gid;
        }

        sumRatio += ratio;

        if (ratio < 1.0-1.0e-12)
          ++countSmaller;
        else if (ratio > 1.0+1.0e-12)
          ++countLarger;
        else
          ++countEqual;

        if (std::abs(r) < 1.0e-14) {

          ++countAxis;

          minAxisDt =
              std::min(minAxisDt,dtAxi);

          maxAxisDt =
              std::max(maxAxisDt,dtAxi);

          minAxisRatio =
              std::min(minAxisRatio,ratio);

          maxAxisRatio =
              std::max(maxAxisRatio,ratio);

          sumAxisRatio += ratio;
        }

        csv << gid << ","
            << z << ","
            << r << ","
            << area << ","
            << volume << ","
            << cfl << ","
            << invOld[i] << ","
            << invAxi[i] << ","
            << viscOld[i] << ","
            << viscAxi[i] << ","
            << dtActive << ","
            << dtConvAxi << ","
            << dtViscAxi << ","
            << dtAxi << ","
            << ratio << ","
            << limiter << "\n";
      }

      csv.close();

      if (!csv) {

        SU2_MPI::Error(
            "REV28H2A: CSV writing failed",
            CURRENT_FUNCTION);
      }

      std::cout
          << "[REV28H2A_ORIGINAL]"
          << " MinDt_s=" << minOld
          << " MaxDt_s=" << maxOld
          << " MaxReconstructionError="
          << maxOriginalError
          << std::endl;

      std::cout
          << "[REV28H2A_CONVECTIVE]"
          << " MinDt_s=" << minConv
          << " MaxDt_s=" << maxConv
          << std::endl;

      std::cout
          << "[REV28H2A_VISCOUS]"
          << " MinDt_s=" << minVisc
          << " MaxDt_s=" << maxVisc
          << std::endl;

      std::cout
          << "[REV28H2A_PHYSICAL]"
          << " MinDt_s=" << minAxi
          << " MaxDt_s=" << maxAxi
          << " MinDtPointID=" << minDtID
          << " MaxDtPointID=" << maxDtID
          << std::endl;

      std::cout
          << "[REV28H2A_RATIO]"
          << " Min=" << minRatio
          << " Max=" << maxRatio
          << " Mean=" << sumRatio/nPointDomain
          << " MinPointID=" << minRatioID
          << " MaxPointID=" << maxRatioID
          << " Smaller=" << countSmaller
          << " Larger=" << countLarger
          << " Equal=" << countEqual
          << std::endl;

      std::cout
          << "[REV28H2A_AXIS]"
          << " Nodes=" << countAxis
          << " MinDt_s=" << minAxisDt
          << " MaxDt_s=" << maxAxisDt
          << " MinRatio=" << minAxisRatio
          << " MaxRatio=" << maxAxisRatio
          << " MeanRatio="
          << sumAxisRatio/std::max(countAxis,1ul)
          << std::endl;

      std::cout
          << "[REV28H2A_LIMITER]"
          << " Convective=" << countConv
          << " Viscous=" << countVisc
          << " MaxDt=" << countCap
          << std::endl;

      std::cout
          << "[REV28H2A_SUMMARY]"
          << " Nodes=" << nPointDomain
          << " Kv=" << Kv
          << " MaxDt_s=" << dtMax
          << " MaxOriginalError="
          << maxOriginalError
          << " ActiveDtModified=NO"
          << std::endl;

      if (countAxis != 391 ||
          maxOriginalError > 1.0e-12 ||
          countConv+countVisc+countCap
              != nPointDomain ||
          countSmaller+countLarger+countEqual
              != nPointDomain) {

        SU2_MPI::Error(
            "REV28H2A validation failed",
            CURRENT_FUNCTION);
      }

      std::cout
          << "[REV28H2A] PHYSICAL CFL PASSED"
          << std::endl;
    }


  }



}

void CNEMOEulerSolver::SetMax_Eigenvalue(CGeometry *geometry, CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator() (const CNEMOEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      return 0.5 * (nodes.GetSoundSpeed(iPoint) + nodes.GetSoundSpeed(jPoint));
    }

    FORCEINLINE su2double operator() (const CNEMOEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetSoundSpeed(iPoint);
    }

  } soundSpeed;

  /*--- Instantiate generic implementation. ---*/

  SetMax_Eigenvalue_impl(soundSpeed, geometry, config);

}

void CNEMOEulerSolver::Centered_Residual(CGeometry *geometry, CSolver **solver_container, CNumerics **numerics_container,
                                         CConfig *config, unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numerics_container[CONV_TERM];

  /*--- Set booleans based on config settings ---*/
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); iEdge++) {

    /*--- Points in edge, set normal vectors, and number of neighbors ---*/
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));
    numerics->SetNeighbor(geometry->nodes->GetnNeighbor(iPoint),
                          geometry->nodes->GetnNeighbor(jPoint));

    /*--- Pass conservative & primitive variables w/o reconstruction to CNumerics ---*/
    numerics->SetConservative(nodes->GetSolution(iPoint),  nodes->GetSolution(jPoint));
    numerics->SetPrimitive   (nodes->GetPrimitive(iPoint), nodes->GetPrimitive(jPoint));

    /*--- Pass supplementary information to CNumerics ---*/
    numerics->SetdPdU  ( nodes->GetdPdU(iPoint),   nodes->GetdPdU(jPoint));
    numerics->SetdTdU  ( nodes->GetdTdU(iPoint),   nodes->GetdTdU(jPoint));
    numerics->SetdTvedU( nodes->GetdTvedU(iPoint), nodes->GetdTvedU(jPoint));
    numerics->SetEve   ( nodes->GetEve(iPoint),    nodes->GetEve(jPoint));
    numerics->SetCvve  ( nodes->GetCvve(iPoint),   nodes->GetCvve(jPoint));
    numerics->SetGamma ( nodes->GetGamma(iPoint),  nodes->GetGamma(jPoint));

    /*--- Set the largest convective eigenvalue ---*/
    numerics->SetLambda(nodes->GetLambda(iPoint), nodes->GetLambda(jPoint));

    /*--- Compute residuals, and Jacobians ---*/
    auto residual = numerics->ComputeResidual(config);

    /*--- Check residuals/Jacobians --*/
    bool err = CNumerics::CheckResidualNaNs(implicit, nVar, residual);

    /*--- Update the residual and Jacobian ---*/
    if (!err) {
      LinSysRes.AddBlock(iPoint, residual);
      LinSysRes.SubtractBlock(jPoint, residual);
      if (implicit) {
        Jacobian.UpdateBlocks(iEdge, iPoint, jPoint, residual.jacobian_i, residual.jacobian_j);
      }
    }
  }
}

void CNEMOEulerSolver::Upwind_Residual(CGeometry *geometry, CSolver **solver_container, CNumerics **numerics_container,
                                       CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Set booleans based on config settings ---*/
  const bool implicit         = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool muscl            = (config->GetMUSCL_Flow() && (iMesh == MESH_0));
  const bool limiter          = (config->GetKind_SlopeLimit_Flow() != LIMITER::NONE);
  const bool van_albada       = (config->GetKind_SlopeLimit_Flow() == LIMITER::VAN_ALBADA_EDGE);

  const su2double kappa       = config->GetMUSCL_Kappa_Flow();
  const su2double musclRamp   = config->GetMUSCLRampValue() * config->GetNewtonKrylovRelaxation();

  /*--- Non-physical counter. ---*/
  unsigned long counter_local = 0;
  SU2_OMP_MASTER
  ErrorCounter = 0;
  END_SU2_OMP_MASTER

  /*--- Pick one numerics object per thread. ---*/
  CNumerics* numerics = numerics_container[CONV_TERM];

  /*--- Static arrays for MUSCL reconstructed variables ---*/
  su2double     Primitive_i[MAXNVAR] = {0.0},    Primitive_j[MAXNVAR] = {0.0};
  su2double     Conserved_i[MAXNVAR] = {0.0},    Conserved_j[MAXNVAR] = {0.0};
  su2double          dPdU_i[MAXNVAR] = {0.0},         dPdU_j[MAXNVAR] = {0.0};
  su2double          dTdU_i[MAXNVAR] = {0.0},         dTdU_j[MAXNVAR] = {0.0};
  su2double        dTvedU_i[MAXNVAR] = {0.0},       dTvedU_j[MAXNVAR] = {0.0};
  su2double           Eve_i[MAXNVAR] = {0.0},          Eve_j[MAXNVAR] = {0.0};
  su2double          Cvve_i[MAXNVAR] = {0.0},         Cvve_j[MAXNVAR] = {0.0};
  su2double  Project_Grad_i[MAXNVAR] = {0.0}, Project_Grad_j[MAXNVAR] = {0.0};
  su2double Gamma_i = 0.0, Gamma_j = 0.0;

  /*--- REV17G: weighted internal convection ---*/
  su2double rev17gInternalConv = 0.0;

  /*--- REV27A_FLUX_DECOMPOSITION ---*/

  su2double rev27aCentral = 0.0;
  su2double rev27aDiss = 0.0;
  su2double rev27aDissAbs = 0.0;
  su2double rev27aMaxFace = 0.0;

  constexpr unsigned short rev27aNBins = 24;

  su2double rev27aBinCentral[rev27aNBins] = {};
  su2double rev27aBinDiss[rev27aNBins] = {};
  su2double rev27aBinAbs[rev27aNBins] = {};

  unsigned long rev27aBinCount[rev27aNBins] = {};

  unsigned long rev27aEdges = 0;

  const bool rev27aEnabled =
      !REV29BenchmarkMode() &&
      config->GetAxisymmetric() &&
      config->GetKind_Upwind_Flow() == UPWIND::MSW &&
      !muscl &&
      nDim == 2 &&
      SU2_MPI::GetSize() == 1 &&
      omp_get_max_threads() == 1;


  const bool rev17gSerial =
      !REV29BenchmarkMode() &&
      config->GetAxisymmetric() &&
      SU2_MPI::GetSize() == 1 &&
      omp_get_max_threads() == 1;


  /*--- REV28D_PHYSICAL_FLUX ---*/

  const bool rev28dEnabled =
      !REV29BenchmarkMode() &&
      AxisGeoLoaded &&
      std::getenv("SU2_REV28D_FLUX") != nullptr;

  if (rev28dEnabled &&
      (!rev27aEnabled || implicit ||
       nPoint != nPointDomain)) {

    throw std::runtime_error(
        "REV28D requires serial explicit "
        "first-order axisymmetric MSW");
  }

  std::vector<double> rev28dResidual;

  std::vector<double> rev28dFaceAbs(nVar, 0.0);
  std::vector<double> rev28dFaceMax(nVar, 0.0);

  unsigned long rev28dEdges = 0;

  if (rev28dEnabled) {

    rev28dResidual.assign(
        nPoint*nVar, 0.0);
  }

  /*--- Loop over edges and calculate convective fluxes ---*/
  for(auto iEdge = 0ul; iEdge < geometry->GetnEdge(); iEdge++) {

    /*--- Retrieve node numbers and pass edge normal to CNumerics ---*/
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);

    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    const auto Coord_i = geometry->nodes->GetCoord(iPoint);
    const auto Coord_j = geometry->nodes->GetCoord(jPoint);

    /*--- Get conserved & primitive variables from CVariable ---*/
    auto U_i = nodes->GetSolution(iPoint);   auto U_j = nodes->GetSolution(jPoint);
    auto V_i = nodes->GetPrimitive(iPoint);  auto V_j = nodes->GetPrimitive(jPoint);

    /*--- Set them with or without high order reconstruction using MUSCL strategy. ---*/
    if (!muscl) {

      numerics->SetPrimitive   (V_i, V_j);
      numerics->SetConservative(U_i, U_j);
      numerics->SetdPdU  (nodes->GetdPdU(iPoint),   nodes->GetdPdU(jPoint));
      numerics->SetdTdU  (nodes->GetdTdU(iPoint),   nodes->GetdTdU(jPoint));
      numerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodes->GetdTvedU(jPoint));
      numerics->SetEve   (nodes->GetEve(iPoint),    nodes->GetEve(jPoint));
      numerics->SetCvve  (nodes->GetCvve(iPoint),   nodes->GetCvve(jPoint));
      numerics->SetGamma (nodes->GetGamma(iPoint),  nodes->GetGamma(jPoint));

    } else {

      /*--- High order reconstruction using MUSCL strategy ---*/
      su2double Vector_ij[MAXNDIM] = {0.0};
      GeometryToolbox::Distance(nDim, Coord_j, Coord_i, Vector_ij);

      /*--- Retrieve gradient information ---*/
      auto Gradient_i = nodes->GetGradient_Reconstruction(iPoint);
      auto Gradient_j = nodes->GetGradient_Reconstruction(jPoint);

      /*--- Set and extract limiters ---*/
      su2double *Limiter_i = nullptr, *Limiter_j = nullptr;

      if (limiter && !van_albada){
        Limiter_i = nodes->GetLimiter_Primitive(iPoint);
        Limiter_j = nodes->GetLimiter_Primitive(jPoint);
      }

      su2double lim_i = 2.0;
      su2double lim_j = 2.0;

      for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++) {
        const su2double V_ij = V_j[iVar] - V_i[iVar];

        Project_Grad_i[iVar] = MUSCL_Reconstruction(Gradient_i[iVar], Vector_ij, V_ij, kappa, musclRamp);
        Project_Grad_j[iVar] = MUSCL_Reconstruction(Gradient_j[iVar], Vector_ij, V_ij, kappa, musclRamp);

        if (limiter) {
          if (van_albada) {
            su2double va_lim_i = LimiterHelpers<>::vanAlbadaFunction(Project_Grad_i[iVar], V_ij, EPS);
            su2double va_lim_j = LimiterHelpers<>::vanAlbadaFunction(Project_Grad_j[iVar], V_ij, EPS);
            lim_i = min(lim_i, va_lim_i);
            lim_j = min(lim_j, va_lim_j);
          } else {
            lim_i = min(lim_i, Limiter_i[iVar]);
            lim_j = min(lim_j, Limiter_j[iVar]);
          }
        } else {
          lim_i = lim_j = 1.0;
        }
      }
      su2double lim_ij = min(lim_i, lim_j);

      for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++) {
        Primitive_i[iVar] = V_i[iVar] + 0.5 * lim_ij * Project_Grad_i[iVar];
        Primitive_j[iVar] = V_j[iVar] - 0.5 * lim_ij * Project_Grad_j[iVar];
      }

      /*--- Check for non-physical solutions after reconstruction. If found, use the
       cell-average value of the solution. This is a locally 1st order approximation,
       which is typically only active during the start-up of a calculation. ---*/
      bool chk_err_i = CheckNonPhys(Primitive_i);
      bool chk_err_j = CheckNonPhys(Primitive_j);

      nodes->SetNon_Physical(iPoint, chk_err_i);
      nodes->SetNon_Physical(jPoint, chk_err_j);

      /*--- Get updated state, in case the point recovered after the set. ---*/
      chk_err_i = nodes->GetNon_Physical(iPoint);
      chk_err_j = nodes->GetNon_Physical(jPoint);

      counter_local += chk_err_i + chk_err_j;

      /*--- Compute Secondary variables in a thermaodynamically consistent way. ---*/
      if (!chk_err_i) Gamma_i = ComputeConsistentExtrapolation(GetFluidModel(), nSpecies, Primitive_i, dPdU_i, dTdU_i, dTvedU_i, Eve_i, Cvve_i);
      if (!chk_err_j) Gamma_j = ComputeConsistentExtrapolation(GetFluidModel(), nSpecies, Primitive_j, dPdU_j, dTdU_j, dTvedU_j, Eve_j, Cvve_j);

      /*--- Recompute Conserved variables if Roe or MSW scheme ---*/
      if ((config->GetKind_Upwind_Flow() == UPWIND::ROE) || (config->GetKind_Upwind_Flow() == UPWIND::MSW)){
        if (!chk_err_i) RecomputeConservativeVector(Conserved_i, Primitive_i);
        if (!chk_err_j) RecomputeConservativeVector(Conserved_j, Primitive_j);
      }

      /*--- If non-physical, revert to first order ---*/
      numerics->SetConservative(chk_err_i ? U_i : Conserved_i, chk_err_j ? U_j : Conserved_j);
      numerics->SetPrimitive   (chk_err_i ? V_i : Primitive_i, chk_err_j ? V_j : Primitive_j);
      numerics->SetdPdU  (chk_err_i ? nodes->GetdPdU  (iPoint) : dPdU_i,    chk_err_j ? nodes->GetdPdU  (jPoint) : dPdU_j);
      numerics->SetdTdU  (chk_err_i ? nodes->GetdTdU  (iPoint) : dTdU_i,    chk_err_j ? nodes->GetdTdU  (jPoint) : dTdU_j);
      numerics->SetdTvedU(chk_err_i ? nodes->GetdTvedU(iPoint) : dTvedU_i,  chk_err_j ? nodes->GetdTvedU(jPoint) : dTvedU_j);
      numerics->SetEve   (chk_err_i ? nodes->GetEve   (iPoint) : Eve_i,     chk_err_j ? nodes->GetEve   (jPoint) : Eve_j);
      numerics->SetCvve  (chk_err_i ? nodes->GetCvve  (iPoint) : Cvve_i,    chk_err_j ? nodes->GetCvve  (jPoint) : Cvve_j);
      numerics->SetGamma (chk_err_i ? nodes->GetGamma (iPoint) : Gamma_i,   chk_err_j ? nodes->GetGamma (jPoint) : Gamma_j);

    }
    if (config->GetKind_Upwind_Flow() == UPWIND::AUSMPLUSM)
      numerics->SetSensor (nodes->GetSensor(iPoint), nodes->GetSensor(jPoint));

    /*--- Compute the residual ---*/
    auto residual = numerics->ComputeResidual(config);

    /*--- Check for NaNs before applying the residual to the linear system ---*/
    bool err = CNumerics::CheckResidualNaNs(implicit, nVar, residual);

    /*--- Update the residual and Jacobian ---*/
    if (!err) {
      LinSysRes.AddBlock(iPoint, residual);
      LinSysRes.SubtractBlock(jPoint, residual);

      /*--- REV17G: diagnostic only ---*/
      if (rev17gSerial) {
        su2double massFlux = 0.0;

        for (unsigned short iSpecies = 0;
             iSpecies < nSpecies; ++iSpecies)
          massFlux += residual[iSpecies];

        const su2double wi =
            (iPoint < nPointDomain)
            ? 2.0 * PI_NUMBER * Coord_i[1] : 0.0;

        const su2double wj =
            (jPoint < nPointDomain)
            ? 2.0 * PI_NUMBER * Coord_j[1] : 0.0;

        rev17gInternalConv += (wi - wj) * massFlux;

        if (rev27aEnabled) {

          const auto Normal =
              geometry->edges->GetNormal(iEdge);

          su2double centralFlux = 0.0;

          for (unsigned short d = 0; d < nDim; ++d) {

            centralFlux +=
                0.5 *
                (U_i[nSpecies + d] +
                 U_j[nSpecies + d]) *
                Normal[d];
          }

          const su2double numericalCorrection =
              massFlux - centralFlux;

          const su2double weightedCentral =
              (wi - wj) * centralFlux;

          const su2double weightedDiss =
              (wi - wj) * numericalCorrection;

          rev27aCentral += weightedCentral;
          rev27aDiss += weightedDiss;
          rev27aDissAbs += fabs(weightedDiss);

          if (fabs(weightedDiss) > rev27aMaxFace)
            rev27aMaxFace = fabs(weightedDiss);

          ++rev27aEdges;

          const su2double zMid =
              0.5 * (Coord_i[0] + Coord_j[0]);

          int bin = static_cast<int>(
              zMid / 0.005
          );

          if (bin >= 0 && bin < rev27aNBins) {

            rev27aBinCentral[bin] +=
                weightedCentral;

            rev27aBinDiss[bin] +=
                weightedDiss;

            rev27aBinAbs[bin] +=
                fabs(weightedDiss);

            ++rev27aBinCount[bin];
          }
        }

      }
      if (implicit) {
        Jacobian.UpdateBlocks(iEdge, iPoint, jPoint, residual.jacobian_i, residual.jacobian_j);
      }


      if (rev28dEnabled) {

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

        numerics->SetNormal(NormalAxi);

        /*--- Reset original nodal states ---*/

        numerics->SetPrimitive(V_i, V_j);

        numerics->SetConservative(U_i, U_j);

        numerics->SetdPdU(
            nodes->GetdPdU(iPoint),
            nodes->GetdPdU(jPoint));

        numerics->SetdTdU(
            nodes->GetdTdU(iPoint),
            nodes->GetdTdU(jPoint));

        numerics->SetdTvedU(
            nodes->GetdTvedU(iPoint),
            nodes->GetdTvedU(jPoint));

        numerics->SetEve(
            nodes->GetEve(iPoint),
            nodes->GetEve(jPoint));

        numerics->SetCvve(
            nodes->GetCvve(iPoint),
            nodes->GetCvve(jPoint));

        numerics->SetGamma(
            nodes->GetGamma(iPoint),
            nodes->GetGamma(jPoint));

        auto residualAxi =
            numerics->ComputeResidual(config);

        if (CNumerics::CheckResidualNaNs(
                false, nVar, residualAxi)) {

          throw std::runtime_error(
              "REV28D non-finite physical flux");
        }

        for (unsigned short v = 0;
             v < nVar; ++v) {

          const double flux = residualAxi[v];

          if (!std::isfinite(flux))
            throw std::runtime_error(
                "REV28D invalid physical flux");

          rev28dResidual[iPoint*nVar + v]
              += flux;

          rev28dResidual[jPoint*nVar + v]
              -= flux;

          rev28dFaceAbs[v] += std::abs(flux);

          rev28dFaceMax[v] = std::max(
              rev28dFaceMax[v],
              std::abs(flux));
        }

        ++rev28dEdges;

        /*--- Restore original planar normal ---*/

        numerics->SetNormal(
            geometry->edges->GetNormal(iEdge));
      }

    } else if (rev28dEnabled) {

      throw std::runtime_error(
          "REV28D invalid original planar flux");
    }
  }

  if (rev17gSerial) {
    std::cout << "[REV17G_INTERNAL_CONV]"
              << " Weighted_g_s="
              << 1000.0 * rev17gInternalConv
              << std::endl;
  }

  if (rev27aEnabled) {

    const su2double closure =
        rev17gInternalConv -
        rev27aCentral -
        rev27aDiss;

    std::cout
        << "[REV27A_FLUX_DECOMPOSITION]"
        << " Edges=" << rev27aEdges
        << " MSW_g_s="
        << 1000.0 * rev17gInternalConv
        << " Central_g_s="
        << 1000.0 * rev27aCentral
        << " Diss_g_s="
        << 1000.0 * rev27aDiss
        << " DissAbs_g_s="
        << 1000.0 * rev27aDissAbs
        << " MaxFace_g_s="
        << 1000.0 * rev27aMaxFace
        << " Closure_g_s="
        << 1000.0 * closure
        << std::endl;

    for (unsigned short b = 0;
         b < rev27aNBins; ++b) {

      if (rev27aBinCount[b] == 0)
        continue;

      std::cout
          << "[REV27A_AXIAL_BIN]"
          << " Zmin_mm=" << 5.0 * b
          << " Zmax_mm=" << 5.0 * (b + 1)
          << " Edges=" << rev27aBinCount[b]
          << " Central_g_s="
          << 1000.0 * rev27aBinCentral[b]
          << " Diss_g_s="
          << 1000.0 * rev27aBinDiss[b]
          << " DissAbs_g_s="
          << 1000.0 * rev27aBinAbs[b]
          << std::endl;
    }
  }


  if (rev28dEnabled) {

    if (rev28dEdges != geometry->GetnEdge())
      throw std::runtime_error(
          "REV28D incomplete edge assembly");

    std::cout
        << "[REV28D_PHYSICAL_FLUX]"
        << " Edges=" << rev28dEdges
        << " Nodes=" << nPoint
        << " Equations=" << nVar
        << std::endl;

    for (unsigned short v = 0;
         v < nVar; ++v) {

      long double sum = 0.0L;
      long double absSum = 0.0L;

      double maxNode = 0.0;

      for (unsigned long iPoint = 0;
           iPoint < nPoint; ++iPoint) {

        const double R =
            rev28dResidual[iPoint*nVar + v];

        sum += R;
        absSum += std::abs(R);

        maxNode = std::max(
            maxNode, std::abs(R));
      }

      const double closure = std::abs(
          static_cast<double>(sum));

      const double relativeClosure =
          rev28dFaceAbs[v] > 0.0
          ? closure/rev28dFaceAbs[v]
          : closure;

      std::cout
          << "[REV28D_EQUATION]"
          << " Var=" << v
          << " GlobalSum=" << double(sum)
          << " NodalL1=" << double(absSum)
          << " FaceL1=" << rev28dFaceAbs[v]
          << " MaxFace=" << rev28dFaceMax[v]
          << " MaxNode=" << maxNode
          << " RelativeClosure="
          << relativeClosure
          << std::endl;

      if (relativeClosure > 1.0e-12)
        throw std::runtime_error(
            "REV28D conservation check FAILED");
    }

    std::cout
        << "[REV28D] INTERNAL FLUX ASSEMBLY PASSED"
        << std::endl;
  }

  /*--- Warning message about non-physical reconstructions. ---*/
  if ((iMesh == MESH_0) && (config->GetComm_Level() == COMM_FULL)) {
    /*--- Add counter results for all threads. ---*/
    atomicAdd(counter_local, ErrorCounter);

    /*--- Add counter results for all ranks. ---*/
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    {
      counter_local = ErrorCounter;
      SU2_MPI::Reduce(&counter_local, &ErrorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
      config->SetNonphysical_Reconstr(ErrorCounter);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }
}

su2double CNEMOEulerSolver::ComputeConsistentExtrapolation(CNEMOGas *fluidmodel, unsigned short nSpecies, su2double *V,
                                                           su2double* dPdU, su2double* dTdU, su2double* dTvedU,
                                                           su2double* val_eves, su2double *val_Cvves) {
  SU2_ZONE_SCOPED

  //NOTE: TODO - this doesnt compute Cvves/ dPdU,etc.yet

  /*--- Rename index information ---*/
  const unsigned short T_INDEX   = nSpecies;
  const unsigned short TVE_INDEX = nSpecies+1;

  /*--- Rename density vector ---*/
  vector<su2double> rhos;
  rhos.resize(nSpecies,0.0);
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++ ){
    rhos[iSpecies] = V[iSpecies];
  }

  /*--- Set new fluid state ---*/
  fluidmodel->SetTDStateRhosTTv(rhos, V[T_INDEX], V[TVE_INDEX]);

  /*---Compute the secondary values ---*/
  // This block of code copies a vector to corresponding pointer.
  auto it = val_eves;
  auto& ref = fluidmodel->ComputeSpeciesEve(V[TVE_INDEX]);
  for (const auto& v : ref) {
    *it = v;  ++it;
  }

  const su2double val_gamma = fluidmodel->ComputeGamma();

  return val_gamma;
}

void CNEMOEulerSolver::RecomputeConservativeVector(su2double *U, const su2double *V) const {
  SU2_ZONE_SCOPED

  /*---Useful variables ---*/
  vector<su2double> rhos;
  rhos.resize(nSpecies,0.0);

  /*--- Set Indices ---*/
  //TODO: Move these to a general location
  const unsigned short RHO_INDEX = nodes->GetRhoIndex();
  const unsigned short T_INDEX   = nodes->GetTIndex();
  const unsigned short TVE_INDEX = nodes->GetTveIndex();
  const unsigned short VEL_INDEX = nodes->GetVelIndex();

  /*--- Set densities and mass fraction ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++){
    U[iSpecies]    = V[iSpecies];
    rhos[iSpecies] = V[iSpecies];
  }

  /*--- Set momentum and compute v^2 ---*/
  su2double sqvel = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++){
    U[nSpecies+iDim] = V[RHO_INDEX]*V[VEL_INDEX+iDim];
    sqvel += V[VEL_INDEX+iDim]*V[VEL_INDEX+iDim];
  }

  /*--- Set the fluidmodel and recompute energies ---*/
  FluidModel->SetTDStateRhosTTv( rhos, V[T_INDEX], V[TVE_INDEX]);
  const auto& Energies = FluidModel->ComputeMixtureEnergies();

  /*--- Set conservative energies ---*/
  U[nSpecies+nDim]   = V[RHO_INDEX]*(Energies[0]+0.5*sqvel);
  U[nSpecies+nDim+1] = V[RHO_INDEX]*(Energies[1]);

}

bool CNEMOEulerSolver::CheckNonPhys(const su2double *V) const {
  SU2_ZONE_SCOPED

  /*--- Set booleans ---*/
  bool nonPhys = false;

  /*--- Set Indices ---*/
  //TODO: Move these to a general location
  const unsigned short RHOS_INDEX = nodes->GetRhosIndex();
  const unsigned short T_INDEX    = nodes->GetTIndex();
  const unsigned short TVE_INDEX  = nodes->GetTveIndex();
  const unsigned short P_INDEX    = nodes->GetPIndex();
  const unsigned short A_INDEX    = nodes->GetAIndex();

  /*--- Set temperature clipping values ---*/
  const su2double Tmin   = 50.0; const su2double Tmax   = 8E4;
  const su2double Tvemin = 50.0; const su2double Tvemax = 8E4;

  /*--- Check whether state makes sense ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    if (V[RHOS_INDEX+iSpecies] < 0.0) nonPhys = true;

  if (V[P_INDEX] < 0.0) nonPhys = true;

  if (V[T_INDEX] < Tmin || V[T_INDEX] > Tmax) nonPhys = true;

  if (V[TVE_INDEX] < Tvemin || V[TVE_INDEX] > Tvemax) nonPhys = true;

  if (V[A_INDEX] < 0.0 ) nonPhys = true;

  return nonPhys;

}

void CNEMOEulerSolver::Source_Residual(CGeometry *geometry, CSolver **solver_container, CNumerics **numerics_container, CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Assign booleans ---*/
  bool err        = false;
  const bool implicit   = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool frozen     = config->GetFrozen();
  const bool monoatomic = config->GetMonoatomic();
  const bool axisymm    = config->GetAxisymmetric();
  const bool viscous    = config->GetViscous();
  const bool rans       = (config->GetKind_Turb_Model() != TURB_MODEL::NONE);
  const bool vol_heat = config->GetHeatSource();

  CNumerics* numerics = numerics_container[SOURCE_FIRST_TERM];

  /*--- REV17B: axisymmetric mass diagnostic, serial only. ---*/
  su2double rev17bAxisMassSum = 0.0;
  su2double rev17gAxisSource = 0.0;
  su2double rev17bAxisMassAbs = 0.0;
  unsigned long rev17bAxisNodes = 0;
  unsigned long rev17bOffAxisNodes = 0;


  /*--- REV28G1C_SOURCE: physical geometric source diagnostic ---*/

  const bool rev28g1cEnabled =
      AxisGeoLoaded &&
      std::getenv("SU2_REV28G_SOURCE") != nullptr;

  if (rev28g1cEnabled &&
      (!axisymm || nDim != 2 || implicit || rans ||
       SU2_MPI::GetSize() != 1 ||
       omp_get_max_threads() != 1 ||
       nPoint != nPointDomain)) {

    throw std::runtime_error(
        "REV28G1C requires serial explicit "
        "laminar axisymmetric flow.");
  }

  double rev28gPressureSum = 0.0;
  double rev28gHoopSum = 0.0;
  double rev28gRadialSum = 0.0;
  double rev28gRadialAbs = 0.0;

  double rev28gMaxHoop = 0.0;
  double rev28gMaxChi = 0.0;
  double rev28gMaxSource = 0.0;

  double rev28gAxisSource = 0.0;
  double rev28gAxisMaxHoop = 0.0;
  double rev28gAxisMaxChi = 0.0;
  double rev28gAxisMaxUr = 0.0;

  unsigned long rev28gNodes = 0;
  unsigned long rev28gAxisNodes = 0;

  /*--- Initialize the error counter ---*/
  unsigned long eAxi_local = 0;
  unsigned long eChm_local = 0;
  unsigned long eVib_local = 0;

  /*--- Initialize the source residual to zero ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++) Residual[iVar] = 0.0;

  /*--- Preprocess viscous axisymm variables (if necessary) ---*/
  if (axisymm && viscous) {
    ComputeAxisymmetricAuxGradients(geometry,config);
  }

  /*--- Arc heat source: on the first call check the parameters, set the amplitude
   * (from HEAT_SOURCE_POWER if given) and report the deposited power. ---*/
  if (vol_heat && ArcHeatSourceAmp < 0.0) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    {
      const su2double x_start = config->GetHeatSource_Center()[0];
      const su2double* HSParam = config->GetHeatSource_Axes();
      const su2double* Ramp = config->GetHeatSource_Ramp();
      const auto model = config->GetKind_HeatSourceModel();

      if (model == HEAT_SOURCE_MODEL::TANH_DECAY) {
        if ((HSParam[1] <= 0.0) || (HSParam[2] <= 0.0) || (HSParam[0] <= x_start))
          SU2_MPI::Error("Arc heat source needs sigma_r > 0, L_decay > 0 and x_end > x_start.", CURRENT_FUNCTION);
        if (Ramp[0] >= HSParam[2])
          SU2_MPI::Error("HEAT_SOURCE_RAMP: delta_on must be smaller than L_decay,\n"
                         "otherwise the source does not vanish upstream of x_start.", CURRENT_FUNCTION);
      } else {
        const GaussianArcParams p = ReadGaussianArc(config);
        if ((p.Ls <= 0.0) || (p.n <= 0.0) || (p.Lc <= 0.0) || (p.s0 <= 0.0) || (p.Lw <= 0.0) ||
            (p.L <= 0.0) || (p.d_off <= 0.0) || (p.rp0 < 0.0) || (p.ks < 0.0) || (p.sA < 0.0))
          SU2_MPI::Error("GAUSSIAN_ARC: L_s, n, L_c, s0, L_w, L, delta_off must be > 0 and r_p0, k_s, s_A >= 0.\n"
                         "Check HEAT_SOURCE_ARC_START/PEAK/WIDTH/END in the config file.", CURRENT_FUNCTION);
        if ((p.z_end <= 0.0) || (p.z_end > p.L))
          SU2_MPI::Error("GAUSSIAN_ARC: z_end must satisfy 0 < z_end <= L.", CURRENT_FUNCTION);
      }

      /*--- Integral of the shape: 2*pi*r weight if axisymmetric, per unit depth otherwise. ---*/
      su2double shapeIntegral_local = 0.0, shapeIntegral = 0.0;
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
        const su2double* Coord = geometry->nodes->GetCoord(iPoint);
        const su2double weight = axisymm ? 2.0 * PI_NUMBER * Coord[1] : 1.0;
        shapeIntegral_local += HeatSourceShape(config, Coord) * geometry->nodes->GetVolume(iPoint) * weight;
      }
      SU2_MPI::Allreduce(&shapeIntegral_local, &shapeIntegral, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

      const su2double Power = config->GetHeatSource_Power();
      if ((Power > 0.0) && (shapeIntegral <= 0.0))
        SU2_MPI::Error("Arc heat source does not overlap the mesh, cannot impose HEAT_SOURCE_POWER.", CURRENT_FUNCTION);

      ArcHeatSourceAmp = (Power > 0.0) ? Power / shapeIntegral : config->GetHeatSource_Val();

      /*--- REV28G2_NORMALIZATION:
       * Physical Gaussian integration.
       * Diagnostic only.
       *---*/

      if (std::getenv("SU2_REV28G_HEAT") != nullptr) {

        if (!AxisGeoLoaded ||
            !axisymm ||
            nDim != 2 ||
            implicit ||
            SU2_MPI::GetSize() != 1 ||
            omp_get_max_threads() != 1 ||
            nPoint != nPointDomain ||
            Power <= 0.0) {

          throw std::runtime_error(
              "REV28G2 requires physical geometry, "
              "serial explicit axisymmetric flow "
              "and positive heat source power.");
        }

        long double integralExact = 0.0L;
        long double integralOld = 0.0L;
        long double integralAxis = 0.0L;

        unsigned long axisNodes = 0;
        unsigned long heatedNodes = 0;

        double maxShape = 0.0;

        for (auto iPoint = 0ul;
             iPoint < nPointDomain; ++iPoint) {

          const auto globalID =
              geometry->nodes->GetGlobalIndex(iPoint);

          const auto* Coord =
              geometry->nodes->GetCoord(iPoint);

          const double radius = Coord[1];

          const double G =
              HeatSourceShape(config, Coord);

          const double Vexact =
              AxisGeo.GetVolume(globalID);

          const double Vold =
              2.0 * PI_NUMBER * radius *
              geometry->nodes->GetVolume(iPoint);

          if (!std::isfinite(G) || G < 0.0 ||
              !std::isfinite(Vexact) || Vexact <= 0.0 ||
              !std::isfinite(Vold) || Vold < 0.0) {

            throw std::runtime_error(
                "REV28G2 invalid shape or volume.");
          }

          integralExact +=
              static_cast<long double>(G)*Vexact;

          integralOld +=
              static_cast<long double>(G)*Vold;

          maxShape = std::max(maxShape, G);

          if (G > 0.0)
            ++heatedNodes;

          if (std::abs(radius) < 1.0e-14) {

            ++axisNodes;

            integralAxis +=
                static_cast<long double>(G)*Vexact;
          }
        }

        if (integralExact <= 0.0L ||
            integralOld <= 0.0L ||
            !std::isfinite(integralExact) ||
            !std::isfinite(integralOld)) {

          throw std::runtime_error(
              "REV28G2 invalid effective volume.");
        }

        const double ampExact =
            Power / static_cast<double>(integralExact);

        const double relativeVolumeChange =
            static_cast<double>(
                (integralExact-integralOld)/integralOld);

        const double relativeAmpChange =
            (ampExact-ArcHeatSourceAmp)/ArcHeatSourceAmp;

        const double oldIntegralError =
            std::abs(
                static_cast<double>(integralOld)
                - shapeIntegral)/shapeIntegral;

        long double powerExact = 0.0L;
        long double powerOld = 0.0L;
        long double powerAxis = 0.0L;
        long double powerDifferenceL1 = 0.0L;

        double maxPowerNode = 0.0;
        double maxQ = 0.0;

        for (auto iPoint = 0ul;
             iPoint < nPointDomain; ++iPoint) {

          const auto globalID =
              geometry->nodes->GetGlobalIndex(iPoint);

          const auto* Coord =
              geometry->nodes->GetCoord(iPoint);

          const double G =
              HeatSourceShape(config, Coord);

          const double Vexact =
              AxisGeo.GetVolume(globalID);

          const double Vold =
              2.0 * PI_NUMBER * Coord[1] *
              geometry->nodes->GetVolume(iPoint);

          const double qExact = ampExact * G;

          const double pExact = qExact * Vexact;

          const double pOld =
              ArcHeatSourceAmp * G * Vold;

          if (!std::isfinite(pExact) ||
              !std::isfinite(pOld)) {

            throw std::runtime_error(
                "REV28G2 invalid nodal power.");
          }

          powerExact += pExact;
          powerOld += pOld;

          powerDifferenceL1 +=
              std::abs(pExact-pOld);

          maxPowerNode =
              std::max(maxPowerNode, pExact);

          maxQ = std::max(maxQ, qExact);

          if (std::abs(Coord[1]) < 1.0e-14)
            powerAxis += pExact;
        }

        const double powerError =
            std::abs(
                static_cast<double>(powerExact)-Power
            )/Power;

        const double oldPowerError =
            std::abs(
                static_cast<double>(powerOld)-Power
            )/Power;

        std::cout
            << "[REV28G2_NORMALIZATION]"
            << " Nodes=" << nPointDomain
            << " HeatedNodes=" << heatedNodes
            << " MaxShape=" << maxShape
            << " VeffOld_m3=" << integralOld
            << " VeffExact_m3=" << integralExact
            << " RelativeVolumeChange="
            << relativeVolumeChange
            << " OldIntegralError="
            << oldIntegralError
            << std::endl;

        std::cout
            << "[REV28G2_AMPLITUDE]"
            << " AmpOld_Wm3=" << ArcHeatSourceAmp
            << " AmpExact_Wm3=" << ampExact
            << " RelativeAmpChange="
            << relativeAmpChange
            << " MaxQ_Wm3=" << maxQ
            << std::endl;

        std::cout
            << "[REV28G2_POWER]"
            << " Target_W=" << Power
            << " Old_W=" << powerOld
            << " Exact_W=" << powerExact
            << " RelativeError=" << powerError
            << " OldRelativeError=" << oldPowerError
            << " DifferenceL1_W=" << powerDifferenceL1
            << " MaxNode_W=" << maxPowerNode
            << std::endl;

        std::cout
            << "[REV28G2_AXIS]"
            << " Nodes=" << axisNodes
            << " VeffAxis_m3=" << integralAxis
            << " PowerAxis_W=" << powerAxis
            << " PowerAxis_pct="
            << 100.0L*powerAxis/Power
            << std::endl;

        /*--- Extrapolate normalization to nominal power.
         * No additional simulation is performed.
         *---*/

        for (const double target :
             {1000.0, 5000.0, 10000.0,
              15000.0, 20000.0, 25000.0,
              30000.0, 37000.0}) {

          const double amplitude =
              target/static_cast<double>(integralExact);

          std::cout
              << "[REV28G2_POWER_SCALING]"
              << " Target_W=" << target
              << " Amp_Wm3=" << amplitude
              << " MaxQ_Wm3=" << amplitude*maxShape
              << " Integrated_W="
              << amplitude*integralExact
              << " AxisPower_W="
              << amplitude*integralAxis
              << std::endl;
        }

        if (axisNodes != 391 ||
            heatedNodes == 0 ||
            oldIntegralError > 1.0e-12 ||
            oldPowerError > 1.0e-12 ||
            powerError > 1.0e-12) {

          throw std::runtime_error(
              "REV28G2 normalization failed.");
        }

        std::cout
            << "[REV28G2] PHYSICAL HEAT NORMALIZATION PASSED"
            << std::endl;

        /*
         * ArcHeatSourceAmp remains unchanged.
         * No modification of LinSysRes.
         */
      }



      if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
        if (model == HEAT_SOURCE_MODEL::TANH_DECAY) {
          cout << "### NEMO ARC HEAT SOURCE (tanh ramps) ACTIVE ###\n"
               << "    x_start = " << x_start << " m, x_end = " << HSParam[0] << " m, L_decay = " << HSParam[2]
               << " m, sigma_r = " << HSParam[1] << " m\n"
               << "    delta_on = " << Ramp[0] << " m, delta_off = " << Ramp[1] << " m\n";
        } else {
          const GaussianArcParams p = ReadGaussianArc(config);
          cout << "### NEMO ARC HEAT SOURCE (GAUSSIAN_ARC) ACTIVE ###\n"
               << "    x_tip = " << p.x_tip << " m, L = " << p.L << " m, z_end = " << p.z_end
               << " m, delta_off = " << p.d_off << " m\n"
               << "    L_s = " << p.Ls << " m, n = " << p.n << ", r_p0 = " << p.rp0 << " m, L_c = " << p.Lc << " m\n"
               << "    s0 = " << p.s0 << " m, k_s = " << p.ks << ", s_A = " << p.sA << " m, L_w = " << p.Lw << " m\n";
        }
        cout << "    amplitude = " << ArcHeatSourceAmp << " W/m^3, V_eff = " << shapeIntegral
             << (axisymm ? " m^3" : " m^2") << ", deposited power = "
             << ArcHeatSourceAmp * shapeIntegral << (axisymm ? " W" : " W/m") << endl;
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }


  /*--- REV28G3A: physical VT source diagnostic ---*/

  const bool rev28g3aEnabled =
      AxisGeoLoaded &&
      std::getenv("SU2_REV28G_VT") != nullptr;

  unsigned long rev28g3aNodes = 0;
  unsigned long rev28g3aAxisNodes = 0;
  unsigned long rev28g3aNonzero = 0;

  long double rev28g3aWeighted = 0.0;
  long double rev28g3aExact = 0.0;
  long double rev28g3aAxis = 0.0;
  long double rev28g3aL1 = 0.0;
  long double rev28g3aDifferenceL1 = 0.0;

  double rev28g3aMin = 0.0;
  double rev28g3aMax = 0.0;
  double rev28g3aMaxNode = 0.0;
  double rev28g3aMaxOther = 0.0;
  double rev28g3aMaxScaleError = 0.0;

  if (rev28g3aEnabled) {

    if (!axisymm || implicit || monoatomic ||
        !frozen || nDim != 2 ||
        nSpecies != 3 ||
        nPoint != nPointDomain ||
        config->GetVTTransferResidualLimiting()) {

      SU2_MPI::Error(
          "REV28G3A: unsupported configuration",
          CURRENT_FUNCTION);
    }
  }


  /*--- REV28G3B: independent chemical source test ---*/

#if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)

  static bool rev28g3bDone = false;

  if (std::getenv("SU2_REV28G_CHEM") != nullptr &&
      !rev28g3bDone) {

    if (!AxisGeoLoaded || !axisymm ||
        implicit || !frozen ||
        nDim != 2 || nSpecies != 3 ||
        nPoint != nPointDomain) {

      SU2_MPI::Error(
          "REV28G3B: unsupported configuration",
          CURRENT_FUNCTION);
    }

    /*--- Independent mixture with active chemistry ---*/

    Mutation::MixtureOptions opt("ArH2_87_13");

    opt.setStateModel("ChemNonEqTTv");
    opt.setMechanism("ArH2_neutral_min");

    Mutation::Mixture testMix(opt);

    const double temperaturesTest[6][2] = {
        {300.0,   300.0},
        {1000.0,  1000.0},
        {3000.0,  3000.0},
        {5000.0,  7000.0},
        {8000.0, 10000.0},
        {12000.0,15000.0}
    };

    const double alphas[3] = {
        1.0e-12,
        0.5,
        1.0 - 1.0e-12
    };

    const double Ptest = 101325.0;
    const double Rgas = 8.31446261815324;

    double molarMass[3];

    for (unsigned short k = 0; k < 3; ++k)
      molarMass[k] = testMix.speciesMw(k);

    /*--- Verify species ordering and SI molar masses ---*/

    if (std::abs(molarMass[0] - 0.039948) > 1.0e-4 ||
        std::abs(molarMass[1] - 0.002016) > 1.0e-5 ||
        std::abs(molarMass[2] - 0.001008) > 1.0e-5) {

      SU2_MPI::Error(
          "REV28G3B: unexpected species ordering",
          CURRENT_FUNCTION);
    }

    unsigned long cases = 0;
    unsigned long dissociation = 0;
    unsigned long recombination = 0;
    unsigned long zeroCases = 0;

    double maxMassError = 0.0;
    double maxScaleError = 0.0;
    double maxArError = 0.0;
    double maxIntegratedError = 0.0;

    const auto oldPrecision = cout.precision();
    cout.precision(16);

    for (unsigned short it = 0; it < 6; ++it) {

      double temps[2] = {
          temperaturesTest[it][0],
          temperaturesTest[it][1]
      };

      for (const double alpha : alphas) {

        const double moleAmounts[3] = {
            40.0,
            8.0 * (1.0 - alpha),
            16.0 * alpha
        };

        const double ntotal =
            moleAmounts[0] +
            moleAmounts[1] +
            moleAmounts[2];

        const double concentration =
            Ptest / (Rgas * temps[0]);

        double rhosTest[3];

        for (unsigned short k = 0; k < 3; ++k) {

          rhosTest[k] =
              concentration *
              moleAmounts[k] / ntotal *
              molarMass[k];
        }

        testMix.setState(rhosTest, temps, 1);

        double omega[3] = {0.0, 0.0, 0.0};

        testMix.netProductionRates(omega);

        for (unsigned short k = 0; k < 3; ++k) {

          if (!std::isfinite(omega[k])) {

            SU2_MPI::Error(
                "REV28G3B: non-finite reaction rate",
                CURRENT_FUNCTION);
          }
        }

        const double massSum =
            omega[0] + omega[1] + omega[2];

        const double massL1 =
            std::abs(omega[0]) +
            std::abs(omega[1]) +
            std::abs(omega[2]);

        const double massError =
            std::abs(massSum) /
            std::max(massL1, 1.0e-300);

        const double arError =
            std::abs(omega[0]) /
            std::max(massL1, 1.0e-300);

        maxMassError =
            std::max(maxMassError, massError);

        maxArError =
            std::max(maxArError, arError);

        const char* direction = "ZERO";

        if (omega[1] < 0.0 && omega[2] > 0.0) {

          ++dissociation;
          direction = "DISSOCIATION";

        } else if (omega[1] > 0.0 &&
                   omega[2] < 0.0) {

          ++recombination;
          direction = "RECOMBINATION";

        } else if (massL1 == 0.0) {

          ++zeroCases;

        } else {

          SU2_MPI::Error(
              "REV28G3B: inconsistent reaction signs",
              CURRENT_FUNCTION);
        }

        long double exact[3] = {0.0, 0.0, 0.0};
        long double weighted[3] = {0.0, 0.0, 0.0};
        long double axis[3] = {0.0, 0.0, 0.0};

        unsigned long axisNodes = 0;

        /*--- Integrate controlled uniform state ---*/

        for (unsigned long i = 0;
             i < nPointDomain; ++i) {

          const auto gid =
              geometry->nodes->GetGlobalIndex(i);

          const double area =
              geometry->nodes->GetVolume(i);

          const double volume =
              AxisGeo.GetVolume(gid);

          const double radius =
              geometry->nodes->GetCoord(i)[1];

          if (!(area > 0.0) || !(volume > 0.0) ||
              !std::isfinite(area) ||
              !std::isfinite(volume)) {

            SU2_MPI::Error(
                "REV28G3B: invalid control volume",
                CURRENT_FUNCTION);
          }

          const bool onAxis =
              std::abs(radius) < 1.0e-14;

          if (onAxis) ++axisNodes;

          for (unsigned short k = 0; k < 3; ++k) {

            const double source2D =
                omega[k] * area;

            const double sourceExact =
                omega[k] * volume;

            const double sourceScaled =
                source2D * (volume / area);

            const double sourceWeighted =
                source2D * 2.0 *
                std::acos(-1.0) * radius;

            if (!std::isfinite(sourceExact) ||
                !std::isfinite(sourceScaled) ||
                !std::isfinite(sourceWeighted)) {

              SU2_MPI::Error(
                  "REV28G3B: invalid integrated source",
                  CURRENT_FUNCTION);
            }

            const double ref =
                std::max(
                    std::max(std::abs(sourceExact),
                             std::abs(sourceScaled)),
                    1.0e-300);

            const double scaleError =
                std::abs(sourceExact - sourceScaled)
                / ref;

            maxScaleError =
                std::max(maxScaleError, scaleError);

            exact[k] += sourceExact;
            weighted[k] += sourceWeighted;

            if (onAxis)
              axis[k] += sourceExact;
          }
        }

        const long double integratedL1 =
            std::abs(exact[0]) +
            std::abs(exact[1]) +
            std::abs(exact[2]);

        const double integratedError =
            std::abs(exact[0]+exact[1]+exact[2]) /
            std::max(integratedL1, 1.0e-300L);

        maxIntegratedError =
            std::max(maxIntegratedError,
                     integratedError);

        ++cases;

        cout << "[REV28G3B_CASE]"
             << " Case=" << cases
             << " Th_K=" << temps[0]
             << " Tve_K=" << temps[1]
             << " Alpha=" << alpha
             << " P_Pa=" << Ptest
             << " Direction=" << direction
             << endl;

        cout << "[REV28G3B_RATES]"
             << " Ar_kgm3s=" << omega[0]
             << " H2_kgm3s=" << omega[1]
             << " H_kgm3s=" << omega[2]
             << " MassError=" << massError
             << endl;

        cout << "[REV28G3B_INTEGRATED]"
             << " Ar_kgs=" << exact[0]
             << " H2_kgs=" << exact[1]
             << " H_kgs=" << exact[2]
             << " WeightedH2_kgs=" << weighted[1]
             << " AxisH2_kgs=" << axis[1]
             << " AxisH_kgs=" << axis[2]
             << " AxisNodes=" << axisNodes
             << " MassError=" << integratedError
             << endl;

        if (axisNodes != 391 ||
            massError > 1.0e-12 ||
            arError > 1.0e-12 ||
            integratedError > 1.0e-12) {

          SU2_MPI::Error(
              "REV28G3B: mass conservation failed",
              CURRENT_FUNCTION);
        }
      }
    }

    cout << "[REV28G3B_SUMMARY]"
         << " Cases=" << cases
         << " Dissociation=" << dissociation
         << " Recombination=" << recombination
         << " ZeroCases=" << zeroCases
         << " MaxMassError=" << maxMassError
         << " MaxArError=" << maxArError
         << " MaxScaleError=" << maxScaleError
         << " MaxIntegratedError=" << maxIntegratedError
         << endl;

    cout.precision(oldPrecision);

    if (cases != 18 ||
        dissociation == 0 ||
        recombination == 0 ||
        maxScaleError > 1.0e-12) {

      SU2_MPI::Error(
          "REV28G3B: chemical validation failed",
          CURRENT_FUNCTION);
    }

    rev28g3bDone = true;

    cout << "[REV28G3B] PHYSICAL CHEMISTRY PASSED"
         << endl;
  }

#endif

  AD::StartNoSharedReading();

  /*--- loop over interior points ---*/
  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

    /*--- Set conserved & primitive variables  ---*/
    numerics->SetConservative(nodes->GetSolution(iPoint),  nullptr);
    numerics->SetPrimitive   (nodes->GetPrimitive(iPoint), nullptr);

    /*--- Pass supplementary information to CNumerics ---*/
    numerics->SetdPdU(nodes->GetdPdU(iPoint),     nullptr);
    numerics->SetdTdU(nodes->GetdTdU(iPoint),     nullptr);
    numerics->SetdTvedU(nodes->GetdTvedU(iPoint), nullptr);
    numerics->SetEve(nodes->GetEve(iPoint),       nullptr);
    numerics->SetCvve(nodes->GetCvve(iPoint),     nullptr);

    /*--- Set volume of the dual grid cell ---*/
    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));
    numerics->SetCoord(geometry->nodes->GetCoord(iPoint), nullptr);

    /*--- Compute finite rate chemistry ---*/

    if(!monoatomic){
      if(!frozen){
        /*--- Compute the non-equilibrium chemistry ---*/
        auto residual = numerics->ComputeChemistry(config);

        /*--- Check for errors before applying source to the linear system ---*/
        err = CNumerics::CheckResidualNaNs(implicit, nVar, residual);

        /*--- Apply the chemical sources to the linear system ---*/
        if (!err) {
          LinSysRes.SubtractBlock(iPoint, residual);
          if (implicit)
            Jacobian.SubtractBlock2Diag(iPoint, residual.jacobian_i);
        } else
          eChm_local++;
      }
    }

    /*--- Compute vibrational energy relaxation ---*/
    /// NOTE: Jacobians don't account for relaxation time derivatives

    if (!monoatomic){
      auto residual = numerics->ComputeVibRelaxation(config);

      /*--- Check for errors before applying source to the linear system ---*/
      err = CNumerics::CheckResidualNaNs(implicit, nVar, residual);

      if (rev28g3aEnabled) {

        if (err) {
          SU2_MPI::Error(
              "REV28G3A: invalid original VT residual",
              CURRENT_FUNCTION);
        }

        const auto globalID =
            geometry->nodes->GetGlobalIndex(iPoint);

        const double area2D =
            geometry->nodes->GetVolume(iPoint);

        const double volumeAxi =
            AxisGeo.GetVolume(globalID);

        const double radius =
            geometry->nodes->GetCoord(iPoint)[1];

        const unsigned short iEve =
            nSpecies + nDim + 1;

        if (!(area2D > 0.0) ||
            !(volumeAxi > 0.0) ||
            !std::isfinite(area2D) ||
            !std::isfinite(volumeAxi)) {

          SU2_MPI::Error(
              "REV28G3A: invalid control volume",
              CURRENT_FUNCTION);
        }

        const double oldSource = residual[iEve];

        const double omega =
            oldSource / area2D;

        const double weightedSource =
            oldSource * 2.0 *
            std::acos(-1.0) * radius;

        const double exactSource =
            omega * volumeAxi;

        const double scaledSource =
            oldSource * (volumeAxi / area2D);

        if (!std::isfinite(omega) ||
            !std::isfinite(weightedSource) ||
            !std::isfinite(exactSource) ||
            !std::isfinite(scaledSource)) {

          SU2_MPI::Error(
              "REV28G3A: non-finite VT source",
              CURRENT_FUNCTION);
        }

        const double scaleRef =
            std::max(
                std::max(std::abs(exactSource),
                         std::abs(scaledSource)),
                1.0e-300);

        const double scaleError =
            std::abs(exactSource - scaledSource)
            / scaleRef;

        rev28g3aMaxScaleError =
            std::max(rev28g3aMaxScaleError,
                     scaleError);

        for (unsigned short v = 0; v < nVar; ++v) {

          if (v == iEve) continue;

          const double other = residual[v];

          if (!std::isfinite(other) || other != 0.0) {

            SU2_MPI::Error(
                "REV28G3A: unexpected non-VT source",
                CURRENT_FUNCTION);
          }

          rev28g3aMaxOther =
              std::max(rev28g3aMaxOther,
                       std::abs(other));
        }

        if (rev28g3aNodes == 0) {

          rev28g3aMin = omega;
          rev28g3aMax = omega;

        } else {

          rev28g3aMin =
              std::min(rev28g3aMin, omega);

          rev28g3aMax =
              std::max(rev28g3aMax, omega);
        }

        ++rev28g3aNodes;

        if (omega != 0.0)
          ++rev28g3aNonzero;

        rev28g3aWeighted += weightedSource;
        rev28g3aExact += exactSource;
        rev28g3aL1 += std::abs(exactSource);

        rev28g3aDifferenceL1 +=
            std::abs(exactSource - weightedSource);

        rev28g3aMaxNode =
            std::max(rev28g3aMaxNode,
                     std::abs(exactSource));

        if (std::abs(radius) < 1.0e-14) {

          ++rev28g3aAxisNodes;
          rev28g3aAxis += exactSource;
        }
      }



      /*--- Apply the vibrational relaxation terms to the linear system ---*/
      if (!err) {
        LinSysRes.SubtractBlock(iPoint, residual);
        if (implicit)
          Jacobian.SubtractBlock2Diag(iPoint, residual.jacobian_i);
      } else
        eVib_local++;
    }

    /*--- Compute axisymmetric source terms (if needed) ---*/
    if (axisymm) {

      /*--- If necessary, set variables needed for viscous computation ---*/
      if (viscous) {

        /*--- Set gradient of primitive variables ---*/
        numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint), nullptr);

        /*--- Set gradient of auxillary variables ---*/
        numerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);

        /*--- Set diffusion coefficient ---*/
        numerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint), nullptr);

        /*--- Laminar viscosity ---*/
        numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint), 0.0);

        /*--- Eddy viscosity ---*/
        numerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint), 0.0);

        /*--- Thermal conductivity ---*/
        numerics->SetThermalConductivity(nodes->GetThermalConductivity(iPoint), 0.0);

        /*--- Vib-el. thermal conductivity ---*/
        numerics->SetThermalConductivity_ve(nodes->GetThermalConductivity_ve(iPoint), 0.0);

        /*--- Set turbulence kinetic energy ---*/
        if (rans){
          CVariable* turbNodes = solver_container[TURB_SOL]->GetNodes();
          numerics->SetTurbKineticEnergy(turbNodes->GetSolution(iPoint,0), 0.0);
        }
      }

      auto residual = numerics->ComputeAxisymmetric(config);

      /*--- Check for errors before applying source to the linear system ---*/
      err = CNumerics::CheckResidualNaNs(implicit, nVar, residual);

      /*--- Apply the update to the linear system ---*/
      if (!err) {
        if (!REV29BenchmarkMode() &&
            SU2_MPI::GetSize() == 1 &&
            omp_get_max_threads() == 1) {
          su2double localMass = 0.0;

          for (unsigned short iSpecies = 0;
               iSpecies < nSpecies; ++iSpecies) {
            localMass += residual[iSpecies];
          }

          rev17bAxisMassSum += localMass;
          rev17bAxisMassAbs += fabs(localMass);

          const su2double radius =
              geometry->nodes->GetCoord(iPoint)[1];

          rev17gAxisSource +=
              2.0 * PI_NUMBER * radius * localMass;

          if (fabs(radius) < 1.0e-12)
            ++rev17bAxisNodes;
          else
            ++rev17bOffAxisNodes;
        }

        LinSysRes.AddBlock(iPoint, residual);
        if (implicit)
          Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);
      } else
        eAxi_local++;
    }
    

    /*--- REV28G1C_SOURCE: exact-area radial source ---*/

    if (rev28g1cEnabled) {

      const auto globalID =
          geometry->nodes->GetGlobalIndex(iPoint);

      const su2double Area2D =
          AxisGeo.GetArea2D(globalID);

      const su2double radius =
          geometry->nodes->GetCoord(iPoint)[1];

      const auto* V =
          nodes->GetPrimitive(iPoint);

      const unsigned short iVel = nSpecies + 2;
      const unsigned short iPressure =
          nSpecies + nDim + 2;

      const su2double Pressure = V[iPressure];
      const su2double ur = V[iVel + 1];

      su2double chi = 0.0;
      su2double tauTheta = 0.0;

      if (viscous) {

        const auto& GV =
            nodes->GetGradient_Primitive(iPoint);

        const su2double duz_dz = GV[iVel][0];
        const su2double dur_dr = GV[iVel + 1][1];

        const su2double mu =
            nodes->GetLaminarViscosity(iPoint) +
            nodes->GetEddyViscosity(iPoint);

        if (!std::isfinite(mu) || mu < 0.0) {
          throw std::runtime_error(
              "REV28G1C invalid viscosity.");
        }

        chi = AxisymmetricStress::RadialStrain(
            radius, ur, dur_dr);

        tauTheta = AxisymmetricStress::HoopStress(
            mu, duz_dz, dur_dr, chi);
      }

      const su2double pressureTerm =
          2.0 * PI_NUMBER * Area2D * Pressure;

      const su2double hoopTerm =
          2.0 * PI_NUMBER * Area2D * tauTheta;

      const su2double radialResidual =
          -pressureTerm + hoopTerm;

      if (!std::isfinite(Area2D) ||
          Area2D <= 0.0 ||
          !std::isfinite(radius) ||
          radius < 0.0 ||
          !std::isfinite(Pressure) ||
          Pressure <= 0.0 ||
          !std::isfinite(ur) ||
          !std::isfinite(chi) ||
          !std::isfinite(tauTheta) ||
          !std::isfinite(radialResidual)) {

        throw std::runtime_error(
            "REV28G1C nonphysical geometric source.");
      }

      rev28gPressureSum += pressureTerm;
      rev28gHoopSum += hoopTerm;
      rev28gRadialSum += radialResidual;
      rev28gRadialAbs += std::abs(radialResidual);

      rev28gMaxHoop = std::max(
          rev28gMaxHoop, std::abs(tauTheta));

      rev28gMaxChi = std::max(
          rev28gMaxChi, std::abs(chi));

      rev28gMaxSource = std::max(
          rev28gMaxSource, std::abs(radialResidual));

      ++rev28gNodes;

      if (std::abs(radius) < 1.0e-14) {

        ++rev28gAxisNodes;

        rev28gAxisSource += radialResidual;

        rev28gAxisMaxHoop = std::max(
            rev28gAxisMaxHoop, std::abs(tauTheta));

        rev28gAxisMaxChi = std::max(
            rev28gAxisMaxChi, std::abs(chi));

        rev28gAxisMaxUr = std::max(
            rev28gAxisMaxUr, std::abs(ur));
      }

      /*
       * Diagnostic only.
       *
       * Future active contribution:
       *
       * LinSysRes(iPoint, nSpecies + 1)
       *     += radialResidual;
       *
       * Do not activate until all physical fluxes,
       * volumes and time integration are consistent.
       */
    }

    /*--- Arc Joule heat source, added to the total-energy equation ---*/
    if (vol_heat) {
      const su2double Volume = geometry->nodes->GetVolume(iPoint);
      const su2double Qarc = ArcHeatSourceAmp * HeatSourceShape(config, geometry->nodes->GetCoord(iPoint));

      LinSysRes(iPoint, nSpecies + nDim) -= Qarc * Volume;
    }
    
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  if (rev28g3aEnabled) {

    cout << "[REV28G3A_VT]"
         << " Nodes=" << rev28g3aNodes
         << " AxisNodes=" << rev28g3aAxisNodes
         << " NonzeroNodes=" << rev28g3aNonzero
         << " VTMin_Wm3=" << rev28g3aMin
         << " VTMax_Wm3=" << rev28g3aMax
         << endl;

    cout << "[REV28G3A_POWER]"
         << " Weighted_W=" << rev28g3aWeighted
         << " Exact_W=" << rev28g3aExact
         << " Axis_W=" << rev28g3aAxis
         << " L1_W=" << rev28g3aL1
         << " DifferenceL1_W=" << rev28g3aDifferenceL1
         << " MaxNode_W=" << rev28g3aMaxNode
         << endl;

    cout << "[REV28G3A_CHECK]"
         << " MaxScaleError=" << rev28g3aMaxScaleError
         << " MaxOtherSource=" << rev28g3aMaxOther
         << " TotalEnergySource_W=0"
         << " Limiter=OFF"
         << " Chemistry=FROZEN"
         << endl;

    if (rev28g3aNodes != nPointDomain ||
        rev28g3aMaxScaleError > 1.0e-12 ||
        rev28g3aMaxOther != 0.0) {

      SU2_MPI::Error(
          "REV28G3A: physical VT validation failed",
          CURRENT_FUNCTION);
    }

    cout << "[REV28G3A] PHYSICAL VT SOURCE PASSED"
         << endl;
  }



  /*--- REV17B_AXISYM_MASS: diagnostic only. ---*/
  if (!REV29BenchmarkMode() &&
      axisymm && SU2_MPI::GetSize() == 1 &&
      omp_get_max_threads() == 1) {
    std::cout << "[REV17B_AXISYM_MASS]"
              << " Sum=" << rev17bAxisMassSum
              << " Abs=" << rev17bAxisMassAbs
              << " AxisNodes=" << rev17bAxisNodes
              << " OffAxisNodes=" << rev17bOffAxisNodes
              << std::endl;

    std::cout << "[REV17G_AXISYM_SOURCE]"
              << " Weighted_g_s="
              << 1000.0 * rev17gAxisSource
              << std::endl;
  }


  /*--- REV28G1C_SOURCE: validation summary ---*/

  if (rev28g1cEnabled) {

    const double closure =
        std::abs(
            rev28gRadialSum +
            rev28gPressureSum -
            rev28gHoopSum);

    const double relativeClosure =
        closure / std::max(
            rev28gRadialAbs, 1.0e-30);

    std::cout
        << "[REV28G1C_SOURCE]"
        << " Nodes=" << rev28gNodes
        << " AxisNodes=" << rev28gAxisNodes
        << " PressureSum_N=" << rev28gPressureSum
        << " HoopSum_N=" << rev28gHoopSum
        << " RadialResidual_N=" << rev28gRadialSum
        << " RadialL1_N=" << rev28gRadialAbs
        << " MaxSource_N=" << rev28gMaxSource
        << " RelativeClosure=" << relativeClosure
        << std::endl;

    std::cout
        << "[REV28G1C_STRESS]"
        << " MaxHoop_Pa=" << rev28gMaxHoop
        << " MaxRadialStrain_1s=" << rev28gMaxChi
        << std::endl;

    std::cout
        << "[REV28G1C_AXIS]"
        << " Nodes=" << rev28gAxisNodes
        << " Source_N=" << rev28gAxisSource
        << " MaxHoop_Pa=" << rev28gAxisMaxHoop
        << " MaxRadialStrain_1s=" << rev28gAxisMaxChi
        << " MaxUr_ms=" << rev28gAxisMaxUr
        << std::endl;

    for (unsigned short iVar = 0;
         iVar < nVar; ++iVar) {

      const double value =
          (iVar == nSpecies + 1)
          ? rev28gRadialSum : 0.0;

      std::cout
          << "[REV28G1C_EQUATION]"
          << " Var=" << iVar
          << " GeometricResidual=" << value
          << std::endl;
    }

    if (rev28gNodes != nPointDomain ||
        rev28gAxisNodes == 0 ||
        !std::isfinite(relativeClosure) ||
        relativeClosure > 1.0e-12) {

      throw std::runtime_error(
          "REV28G1C source validation failed.");
    }

    std::cout
        << "[REV28G1C] PHYSICAL GEOMETRIC SOURCE PASSED"
        << std::endl;
  }

  /*--- Checking for NaN ---*/
  unsigned long eAxi_global = eAxi_local;
  unsigned long eChm_global = eChm_local;
  unsigned long eVib_global = eVib_local;

  //THIS IS NO FUN
  if ((eAxi_global != 0) ||
      (eChm_global != 0) ||
      (eVib_global != 0)) {
    cout << "Warning!! Instances of NaN in the following source terms: " << endl;
    cout << "Axisymmetry: " << eAxi_global << endl;
    cout << "Chemical:    " << eChm_global << endl;
    cout << "Vib. Relax:  " << eVib_global << endl;
  }
}

void CNEMOEulerSolver::ExplicitRK_Iteration(CGeometry *geometry, CSolver **solver_container,
                                            CConfig *config, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  /*--- REV17A: diagnostic of assembled species mass residuals.
        Initial serial test; no changes to the numerical solution. ---*/
  if (!REV29BenchmarkMode() &&
      iRKStep == 0 && SU2_MPI::GetSize() == 1) {

    su2double massResidualSum = 0.0;
    su2double massResidualAbs = 0.0;
    su2double massResidualEffectiveSum = 0.0;
    su2double massResidualEffectiveAbs = 0.0;

    for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {

      const su2double* residual = LinSysRes.GetBlock(iPoint);
      const su2double* trunc = nodes->GetResTruncError(iPoint);

      su2double localMassResidual = 0.0;
      su2double localMassResidualEffective = 0.0;

      for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
        localMassResidual += residual[iSpecies];
        localMassResidualEffective += residual[iSpecies] + trunc[iSpecies];
      }

      massResidualSum += localMassResidual;
      massResidualAbs += fabs(localMassResidual);

      massResidualEffectiveSum += localMassResidualEffective;
      massResidualEffectiveAbs += fabs(localMassResidualEffective);
    }

    std::cout
      << "[REV17A_MASS_RESIDUAL]"
      << " Sum=" << massResidualSum
      << " Abs=" << massResidualAbs
      << " EffectiveSum=" << massResidualEffectiveSum
      << " EffectiveAbs=" << massResidualEffectiveAbs
      << std::endl;
  }

  /*--- REV17G: weighted total mass residual ---*/
  if (!REV29BenchmarkMode() &&
      config->GetAxisymmetric() &&
      SU2_MPI::GetSize() == 1 &&
      omp_get_max_threads() == 1) {

    su2double weightedTotal = 0.0;
    su2double weightedAbs = 0.0;
    su2double weightedEffective = 0.0;
    su2double weightedEffectiveAbs = 0.0;

    for (unsigned long iPoint = 0;
         iPoint < nPointDomain; ++iPoint) {

      const su2double* res =
          LinSysRes.GetBlock(iPoint);

      const su2double* trunc =
          nodes->GetResTruncError(iPoint);

      const su2double radius =
          geometry->nodes->GetCoord(iPoint)[1];

      const su2double weight =
          2.0 * PI_NUMBER * radius;

      su2double localMass = 0.0;
      su2double localEffective = 0.0;

      for (unsigned short iSpecies = 0;
           iSpecies < nSpecies; ++iSpecies) {

        localMass += res[iSpecies];
        localEffective +=
            res[iSpecies] + trunc[iSpecies];
      }

      weightedTotal += weight * localMass;
      weightedAbs += fabs(weight * localMass);

      weightedEffective += weight * localEffective;
      weightedEffectiveAbs +=
          fabs(weight * localEffective);
    }

    std::cout << "[REV17G_TOTAL]"
              << " RK=" << iRKStep
              << " Weighted_g_s="
              << 1000.0 * weightedTotal
              << " Abs_g_s="
              << 1000.0 * weightedAbs
              << " Effective_g_s="
              << 1000.0 * weightedEffective
              << " EffectiveAbs_g_s="
              << 1000.0 * weightedEffectiveAbs
              << std::endl;
  }

  Explicit_Iteration<RUNGE_KUTTA_EXPLICIT>(geometry, solver_container, config, iRKStep);
}

void CNEMOEulerSolver::ClassicalRK4_Iteration(CGeometry *geometry, CSolver **solver_container,
                                              CConfig *config, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  Explicit_Iteration<CLASSICAL_RK4_EXPLICIT>(geometry, solver_container, config, iRKStep);
}

void CNEMOEulerSolver::ExplicitEuler_Iteration(CGeometry *geometry, CSolver **solver_container, CConfig *config) {
  SU2_ZONE_SCOPED

  Explicit_Iteration<EULER_EXPLICIT>(geometry, solver_container, config, 0);
}

void CNEMOEulerSolver::PrepareImplicitIteration(CGeometry *geometry, CSolver**, CConfig *config) {
  SU2_ZONE_SCOPED

  struct DummyPrec {
    const bool active = false;
    FORCEINLINE su2double** operator() (const CConfig*, unsigned long, su2double) const { return nullptr; }
  } precond;

  PrepareImplicitIteration_impl(precond, geometry, config);
}

void CNEMOEulerSolver::CompleteImplicitIteration(CGeometry *geometry, CSolver**, CConfig *config) {
  SU2_ZONE_SCOPED

  CompleteImplicitIteration_impl<true>(geometry, config);
}

void CNEMOEulerSolver::ComputeUnderRelaxationFactor(const CConfig *config) {
  SU2_ZONE_SCOPED

  /* Loop over the solution update given by relaxing the linear
   system for this nonlinear iteration. */

  const su2double allowableRatio = config->GetMaxUpdateFractionFlow();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
    su2double localUnderRelaxation = 1.0;

    su2double num = 0.0;
    su2double denom = 0.0;

    for (auto iVar = 0; iVar < nVar; iVar++) {
      /* We impose a limit on the maximum percentage that the
       density (sum of all species) and energy can change over a nonlinear iteration. */

      const unsigned long index = iPoint * nVar + iVar;
      if (iVar < config->GetnSpecies()) {
        num   += fabs(LinSysSol[index]);
        denom += fabs(nodes->GetSolution(iPoint, iVar));

        /*--- If final density/species, compute Under-relaxation ---*/
        if (iVar == (config ->GetnSpecies()-1)){
          su2double ratio = (num/(denom+EPS));
          if (ratio > allowableRatio) {
            localUnderRelaxation = min(allowableRatio / ratio, localUnderRelaxation);
          }
        }

        /*--- Energy ---*/
        if (iVar == (nVar-2)){
          su2double ratio = fabs(LinSysSol[index]) / (fabs(nodes->GetSolution(iPoint, iVar)) + EPS);
          if (ratio > allowableRatio) {
            localUnderRelaxation = min(allowableRatio / ratio, localUnderRelaxation);
          }
        }
      }
    }

    /* Threshold the relaxation factor in the event that there is
     a very small value. This helps avoid catastrophic crashes due
     to non-realizable states by canceling the update. */

    if (localUnderRelaxation < 1e-10) localUnderRelaxation = 0.0;

    /* Store the under-relaxation factor for this point. */

    nodes->SetUnderRelaxation(iPoint, localUnderRelaxation);
  }
  END_SU2_OMP_FOR
}

void CNEMOEulerSolver::SetNondimensionalization(CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  su2double
  Temperature_FreeStream = 0.0, Temperature_ve_FreeStream = 0.0, Mach2Vel_FreeStream         = 0.0,
  ModVel_FreeStream      = 0.0, Energy_FreeStream         = 0.0, ModVel_FreeStreamND         = 0.0,
  Velocity_Reynolds      = 0.0, Omega_FreeStream          = 0.0, Omega_FreeStreamND          = 0.0,
  Viscosity_FreeStream   = 0.0, Density_FreeStream        = 0.0, Pressure_FreeStream         = 0.0,
  Tke_FreeStream         = 0.0, Length_Ref                = 0.0, Density_Ref                 = 0.0,
  Pressure_Ref           = 0.0, Velocity_Ref              = 0.0, Temperature_Ref             = 0.0,
  Temperature_ve_Ref     = 0.0, Time_Ref                  = 0.0, Omega_Ref                   = 0.0,
  Force_Ref              = 0.0, Gas_Constant_Ref          = 0.0, Viscosity_Ref               = 0.0,
  Conductivity_Ref       = 0.0, Energy_Ref                = 0.0, Pressure_FreeStreamND       = 0.0,
  Energy_FreeStreamND    = 0.0, Temperature_FreeStreamND  = 0.0, Temperature_ve_FreeStreamND = 0.0,
  Gas_ConstantND         = 0.0, Viscosity_FreeStreamND    = 0.0, sqvel                       = 0.0,
  Tke_FreeStreamND       = 0.0, Total_UnstTimeND          = 0.0, Delta_UnstTimeND            = 0.0,
  soundspeed             = 0.0, GasConstant_Inf           = 0.0, Froude                      = 0.0,
  Density_FreeStreamND   = 0.0, Heat_Flux_Ref             = 0.0;

  su2double Velocity_FreeStreamND[3] = {0.0, 0.0, 0.0};

  /*--- Local variables ---*/
  const su2double Alpha= config->GetAoA()*PI_NUMBER/180.0;
  const su2double Beta = config->GetAoS()*PI_NUMBER/180.0;
  const su2double Mach = config->GetMach();

  const bool unsteady = (config->GetTime_Marching() != TIME_MARCHING::STEADY);
  const bool viscous  = config->GetViscous();
  const bool gravity  = config->GetGravityForce();
  const bool turbulent = false;
  const bool tkeNeeded = ((turbulent) && (config->GetKind_Turb_Model() == TURB_MODEL::SST));
  const bool reynolds_init = (config->GetKind_InitOption() == REYNOLDS);

  /*--- The dimensional viscosity is needed to determine the free-stream conditions.
        To accomplish this, simply set the non-dimensional coefficients to the
        dimensional ones. This will be overruled later.---*/

  config->SetTemperature_Ref(1.0);
  config->SetViscosity_Ref(1.0);
  config->SetConductivity_Ref(1.0);

  /*--- Instatiate the fluid model ---*/
  switch (config->GetKind_FluidModel()) {
  case MUTATIONPP:
   #if defined(HAVE_MPP) && !defined(CODI_REVERSE_TYPE) && !defined(CODI_FORWARD_TYPE)
     FluidModel = new CMutationTCLib(config, nDim);
   #else
     SU2_MPI::Error(string("Either 1) Mutation++ has not been configured/compiled (add '-Denable-mpp=true' to your meson string) or 2) CODI must be deactivated since it is not compatible with Mutation++."),
     CURRENT_FUNCTION);
   #endif
   break;
  case SU2_NONEQ:
   FluidModel = new CSU2TCLib(config, nDim, viscous);
   break;
  }

  /*--- Compute the Free Stream Pressure, Temperatrue, and Density ---*/
  Pressure_FreeStream        = config->GetPressure_FreeStream();
  Temperature_FreeStream     = config->GetTemperature_FreeStream();
  Temperature_ve_FreeStream  = config->GetTemperature_ve_FreeStream();

  /*---                                     ---*/
  /*--- Compressible non dimensionalization ---*/
  /*---                                     ---*/

  /*--- Set mixture state based on pressure, mass fractions and temperatures ---*/
  FluidModel->SetTDStatePTTv(Pressure_FreeStream, MassFrac_Inf,
                             Temperature_FreeStream, Temperature_ve_FreeStream);

  /*--- Compute Gas Constant ---*/
  GasConstant_Inf = FluidModel->ComputeGasConstant();
  config->SetGas_Constant(GasConstant_Inf);

  /*--- Compute the freestream density, soundspeed ---*/
  Density_FreeStream = FluidModel->GetDensity();
  soundspeed         = FluidModel->ComputeSoundSpeed();
  Gamma              = FluidModel->ComputeGamma();

  /*--- Compute the Free Stream velocity, using the Mach number ---*/
  if (nDim == 2) {
    config->GetVelocity_FreeStream()[0] = cos(Alpha)*Mach*soundspeed;
    config->GetVelocity_FreeStream()[1] = sin(Alpha)*Mach*soundspeed;
  }
  if (nDim == 3) {
    config->GetVelocity_FreeStream()[0] = cos(Alpha)*cos(Beta)*Mach*soundspeed;
    config->GetVelocity_FreeStream()[1] = sin(Beta)*Mach*soundspeed;
    config->GetVelocity_FreeStream()[2] = sin(Alpha)*cos(Beta)*Mach*soundspeed;
  }

  /*--- Compute the modulus of the free stream velocity ---*/
  ModVel_FreeStream = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++){
    ModVel_FreeStream += config->GetVelocity_FreeStream()[iDim]*config->GetVelocity_FreeStream()[iDim];
  }
  sqvel = ModVel_FreeStream;
  ModVel_FreeStream = sqrt(ModVel_FreeStream); config->SetModVel_FreeStream(ModVel_FreeStream);

  /*--- Calculate energies ---*/
  const auto& energies = FluidModel->ComputeMixtureEnergies();

  /*--- Viscous initialization ---*/
  if (viscous) {

    /*--- First, check if there is mesh motion. If yes, use the Mach
         number relative to the body to initialize the flow. ---*/

    if (dynamic_grid) Velocity_Reynolds = config->GetMach_Motion()*Mach2Vel_FreeStream;
    else Velocity_Reynolds = ModVel_FreeStream;

    if (!reynolds_init) {

      /*--- Thermodynamics quantities based initialization ---*/
      Viscosity_FreeStream = FluidModel->GetViscosity();
      Energy_FreeStream    = energies[0] + 0.5*sqvel;

    } else {

      /*--- Reynolds based initialization not present in NEMO ---*/
      SU2_MPI::Error("Only thermodynamics quantities based initialization: set pressure, temperatures and flag INIT_OPTION= TD_CONDITIONS." , CURRENT_FUNCTION);
    }

    config->SetViscosity_FreeStream(Viscosity_FreeStream);

    /*--- Compute Reynolds number ---*/
    const su2double Reynolds = (Density_FreeStream*Velocity_Reynolds*config->GetLength_Reynolds())/Viscosity_FreeStream;
    config->SetReynolds(Reynolds);

    /*--- Turbulence kinetic energy ---*/
    Tke_FreeStream  = 3.0/2.0*(ModVel_FreeStream*ModVel_FreeStream*config->GetTurbulenceIntensity_FreeStream()*config->GetTurbulenceIntensity_FreeStream());

  } else {

    /*--- For inviscid flow, energy is calculated from the specified
       FreeStream quantities using the proper gas law. ---*/
    Energy_FreeStream = energies[0] + 0.5*sqvel;

  }

  config->SetDensity_FreeStream(Density_FreeStream);

  /*-- Compute the freestream energy. ---*/
  if (tkeNeeded) { Energy_FreeStream += Tke_FreeStream; }; config->SetEnergy_FreeStream(Energy_FreeStream);

  /*--- Compute non dimensional quantities. By definition,
     Lref is one because we have converted the grid to meters. ---*/

  if (config->GetRef_NonDim() == DIMENSIONAL) {
    Pressure_Ref       = 1.0;
    Density_Ref        = 1.0;
    Temperature_Ref    = 1.0;
    Temperature_ve_Ref = 1.0;
  }
  else if (config->GetRef_NonDim() == FREESTREAM_PRESS_EQ_ONE) {
    Pressure_Ref       = Pressure_FreeStream;       // Pressure_FreeStream = 1.0
    Density_Ref        = Density_FreeStream;        // Density_FreeStream = 1.0
    Temperature_Ref    = Temperature_FreeStream;    // Temperature_FreeStream = 1.0
    Temperature_ve_Ref = Temperature_ve_FreeStream; // Temperature_ve_FreeStream = 1.0
  }
  else if (config->GetRef_NonDim() == FREESTREAM_VEL_EQ_MACH) {
    Pressure_Ref       = Gamma*Pressure_FreeStream; // Pressure_FreeStream = 1.0/Gamma
    Density_Ref        = Density_FreeStream;        // Density_FreeStream = 1.0
    Temperature_Ref    = Temperature_FreeStream;    // Temp_FreeStream = 1.0
    Temperature_ve_Ref = Temperature_ve_FreeStream; // Temp_ve_FreeStream = 1.0
  }
  else if (config->GetRef_NonDim() == FREESTREAM_VEL_EQ_ONE) {
    Pressure_Ref       = Mach*Mach*Gamma*Pressure_FreeStream; // Pressure_FreeStream = 1.0/(Gamma*(M_inf)^2)
    Density_Ref        = Density_FreeStream;                  // Density_FreeStream = 1.0
    Temperature_Ref    = Temperature_FreeStream;              // Temp_FreeStream = 1.0
    Temperature_ve_Ref = Temperature_ve_FreeStream;           // Temp_ve_FreeStream = 1.0
  }
  config->SetPressure_Ref(Pressure_Ref);
  config->SetDensity_Ref(Density_Ref);
  config->SetTemperature_Ref(Temperature_Ref);
  config->SetTemperature_ve_Ref(Temperature_ve_Ref);

  Length_Ref        = 1.0;                                                         config->SetLength_Ref(Length_Ref);
  Velocity_Ref      = sqrt(config->GetPressure_Ref()/config->GetDensity_Ref());    config->SetVelocity_Ref(Velocity_Ref);
  Time_Ref          = Length_Ref/Velocity_Ref;                                     config->SetTime_Ref(Time_Ref);
  Omega_Ref         = Velocity_Ref/Length_Ref;                                     config->SetOmega_Ref(Omega_Ref);
  Force_Ref         = config->GetDensity_Ref()*Velocity_Ref*Velocity_Ref*Length_Ref*Length_Ref; config->SetForce_Ref(Force_Ref);
  Heat_Flux_Ref     = Density_Ref*Velocity_Ref*Velocity_Ref*Velocity_Ref;           config->SetHeat_Flux_Ref(Heat_Flux_Ref);
  Gas_Constant_Ref  = Velocity_Ref*Velocity_Ref/config->GetTemperature_Ref();      config->SetGas_Constant_Ref(Gas_Constant_Ref);
  Viscosity_Ref     = config->GetDensity_Ref()*Velocity_Ref*Length_Ref;            config->SetViscosity_Ref(Viscosity_Ref);
  Conductivity_Ref  = Viscosity_Ref*Gas_Constant_Ref;                              config->SetConductivity_Ref(Conductivity_Ref);
  Froude            = ModVel_FreeStream/sqrt(STANDARD_GRAVITY*Length_Ref);         config->SetFroude(Froude);

  /*--- Divide by reference values, to compute the non-dimensional free-stream values ---*/

  Pressure_FreeStreamND = Pressure_FreeStream/config->GetPressure_Ref();  config->SetPressure_FreeStreamND(Pressure_FreeStreamND);
  Density_FreeStreamND  = Density_FreeStream/config->GetDensity_Ref();    config->SetDensity_FreeStreamND(Density_FreeStreamND);

  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    Velocity_FreeStreamND[iDim] = config->GetVelocity_FreeStream()[iDim]/Velocity_Ref; config->SetVelocity_FreeStreamND(Velocity_FreeStreamND[iDim], iDim);
  }

  Temperature_FreeStreamND    = Temperature_FreeStream/config->GetTemperature_Ref();       config->SetTemperature_FreeStreamND(Temperature_FreeStreamND);
  Temperature_ve_FreeStreamND = Temperature_ve_FreeStream/config->GetTemperature_ve_Ref(); config->SetTemperature_ve_FreeStreamND(Temperature_ve_FreeStreamND);
  Gas_ConstantND              = config->GetGas_Constant()/Gas_Constant_Ref;                config->SetGas_ConstantND(Gas_ConstantND);

  ModVel_FreeStreamND = 0.0;
  for (auto iDim = 0ul; iDim < nDim; iDim++) ModVel_FreeStreamND += Velocity_FreeStreamND[iDim]*Velocity_FreeStreamND[iDim];
  ModVel_FreeStreamND    = sqrt(ModVel_FreeStreamND); config->SetModVel_FreeStreamND(ModVel_FreeStreamND);

  Viscosity_FreeStreamND = Viscosity_FreeStream / Viscosity_Ref;   config->SetViscosity_FreeStreamND(Viscosity_FreeStreamND);

  Tke_FreeStream  = 3.0/2.0*(ModVel_FreeStream*ModVel_FreeStream*config->GetTurbulenceIntensity_FreeStream()*config->GetTurbulenceIntensity_FreeStream());
  config->SetTke_FreeStream(Tke_FreeStream);

  Tke_FreeStreamND  = 3.0/2.0*(ModVel_FreeStreamND*ModVel_FreeStreamND*config->GetTurbulenceIntensity_FreeStream()*config->GetTurbulenceIntensity_FreeStream());
  config->SetTke_FreeStreamND(Tke_FreeStreamND);

  Omega_FreeStream = Density_FreeStream*Tke_FreeStream/max(Viscosity_FreeStream*config->GetTurb2LamViscRatio_FreeStream(), EPS);
  config->SetOmega_FreeStream(Omega_FreeStream);

  Omega_FreeStreamND = Density_FreeStreamND*Tke_FreeStreamND/max(Viscosity_FreeStreamND*config->GetTurb2LamViscRatio_FreeStream(), EPS);
  config->SetOmega_FreeStreamND(Omega_FreeStreamND);

  /*--- Initialize the dimensionless Fluid Model that will be used to solve the dimensionless problem ---*/

  Energy_FreeStreamND = energies[0] + 0.5 * ModVel_FreeStreamND * ModVel_FreeStreamND;

  if (tkeNeeded) { Energy_FreeStreamND += Tke_FreeStreamND; };  config->SetEnergy_FreeStreamND(Energy_FreeStreamND);

  Energy_Ref = Energy_FreeStream/Energy_FreeStreamND; config->SetEnergy_Ref(Energy_Ref);

  Total_UnstTimeND = config->GetTotal_UnstTime() / Time_Ref;    config->SetTotal_UnstTimeND(Total_UnstTimeND);
  Delta_UnstTimeND = config->GetDelta_UnstTime() / Time_Ref;    config->SetDelta_UnstTimeND(Delta_UnstTimeND);

  /*--- Write output to the console if this is the master node and first domain ---*/

  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {

    cout.precision(6);

    if (viscous) {
      if (reynolds_init){
        cout << "Viscous flow: Computing pressure using the equation of state for multi-species and multi-temperatures" << endl;
        cout << "based on the free-stream temperatures and a density computed" << endl;
        cout << "from the Reynolds number." << endl;
      } else {
        cout << "Viscous flow: Computing density using the equation of state for multi-species and multi-temperatures" << endl;
        cout << "based on the free-stream temperatures and pressure." << endl;
      }
    } else {
      cout << "Inviscid flow: Computing density based on free-stream" << endl;
      cout << "and pressure using the the equation of state for multi-species and multi-temperatures." << endl;
    }

    if (dynamic_grid) cout << "Force coefficients computed using MACH_MOTION." << endl;
    else cout << "Force coefficients computed using free-stream values." << endl;

    stringstream NonDimTableOut, ModelTableOut;
    stringstream Unit;

    cout << endl;
    PrintingToolbox::CTablePrinter ModelTable(&ModelTableOut);
    ModelTableOut <<"-- Models:"<< endl;

    ModelTable.AddColumn("Mixture", 25);
    ModelTable.AddColumn("Fluid Model", 25);
    ModelTable.AddColumn("Transport Model", 25);
    ModelTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
    ModelTable.PrintHeader();

    PrintingToolbox::CTablePrinter NonDimTable(&NonDimTableOut);
    NonDimTable.AddColumn("Name", 22);
    NonDimTable.AddColumn("Dim. value", 14);
    NonDimTable.AddColumn("Ref. value", 14);
    NonDimTable.AddColumn("Unit", 10);
    NonDimTable.AddColumn("Non-dim. value", 14);
    NonDimTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);

    NonDimTableOut <<"-- Fluid properties:"<< endl;

    NonDimTable.PrintHeader();

    if      (config->GetSystemMeasurements() == SI) Unit << "N.m/kg.K";
    else if (config->GetSystemMeasurements() == US) Unit << "lbf.ft/slug.R";
    NonDimTable << "Gas Constant" << config->GetGas_Constant() << config->GetGas_Constant_Ref() << Unit.str() << config->GetGas_ConstantND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "N.m/kg.K";
    else if (config->GetSystemMeasurements() == US) Unit << "lbf.ft/slug.R";
    NonDimTable << "Spec. Heat Ratio" << "-" << "-" << "-" << Gamma;
    Unit.str("");

    ModelTable << config->GetGasModel();

    switch(config->GetKind_FluidModel()){
    case SU2_NONEQ:
      ModelTable << "SU2 NonEq";
      break;
    case MUTATIONPP:
      ModelTable << "Mutation++ NonEq";
      break;
    }

    if (viscous) {

      switch(config->GetKind_TransCoeffModel()){
      case TRANSCOEFFMODEL::SUTHERLAND:
        ModelTable << "Sutherland + WBE";
        NonDimTable.PrintFooter();
        break;

      case TRANSCOEFFMODEL::WILKE:
        ModelTable << "Wilke-Blottner-Eucken";
        NonDimTable.PrintFooter();
        break;

      case TRANSCOEFFMODEL::GUPTAYOS:
        ModelTable << "Gupta-Yos";
        NonDimTable.PrintFooter();
        break;

      case TRANSCOEFFMODEL::CHAPMANN_ENSKOG:
        ModelTable << "CHAPMANN-ENSKOG_LDLT";
        NonDimTable.PrintFooter();
        break;

      default:
        break;
      }
    } else {
      ModelTable << "-" ;
    }

    NonDimTable.PrintFooter();
    NonDimTableOut <<"-- Initial and free-stream conditions:"<< endl;
    NonDimTable.PrintHeader();

    if      (config->GetSystemMeasurements() == SI) Unit << "Pa";
    else if (config->GetSystemMeasurements() == US) Unit << "psf";
    NonDimTable << "Static Pressure" << config->GetPressure_FreeStream() << config->GetPressure_Ref() << Unit.str() << config->GetPressure_FreeStreamND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "kg/m^3";
    else if (config->GetSystemMeasurements() == US) Unit << "slug/ft^3";
    NonDimTable << "Density" << config->GetDensity_FreeStream() << config->GetDensity_Ref() << Unit.str() << config->GetDensity_FreeStreamND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "K";
    else if (config->GetSystemMeasurements() == US) Unit << "R";
    NonDimTable << " T-R Temperature" << config->GetTemperature_FreeStream() << config->GetTemperature_Ref() << Unit.str() << config->GetTemperature_FreeStreamND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "K";
    else if (config->GetSystemMeasurements() == US) Unit << "R";
    NonDimTable << " V-E Temperature" << config->GetTemperature_ve_FreeStream() << config->GetTemperature_ve_Ref() << Unit.str() << config->GetTemperature_ve_FreeStreamND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "m^2/s^2";
    else if (config->GetSystemMeasurements() == US) Unit << "ft^2/s^2";
    NonDimTable << "Total Energy" << config->GetEnergy_FreeStream() << config->GetEnergy_Ref() << Unit.str() << config->GetEnergy_FreeStreamND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "m/s";
    else if (config->GetSystemMeasurements() == US) Unit << "ft/s";
    NonDimTable << "Velocity-X" << config->GetVelocity_FreeStream()[0] << config->GetVelocity_Ref() << Unit.str() << config->GetVelocity_FreeStreamND()[0];
    NonDimTable << "Velocity-Y" << config->GetVelocity_FreeStream()[1] << config->GetVelocity_Ref() << Unit.str() << config->GetVelocity_FreeStreamND()[1];
    if (nDim == 3){
      NonDimTable << "Velocity-Z" << config->GetVelocity_FreeStream()[2] << config->GetVelocity_Ref() << Unit.str() << config->GetVelocity_FreeStreamND()[2];
    }
    NonDimTable << "Velocity Magnitude" << config->GetModVel_FreeStream() << config->GetVelocity_Ref() << Unit.str() << config->GetModVel_FreeStreamND();
    Unit.str("");

    if (viscous){
      NonDimTable.PrintFooter();
      if      (config->GetSystemMeasurements() == SI) Unit << "N.s/m^2";
      else if (config->GetSystemMeasurements() == US) Unit << "lbf.s/ft^2";
      NonDimTable << "Viscosity" << config->GetViscosity_FreeStream() << config->GetViscosity_Ref() << Unit.str() << config->GetViscosity_FreeStreamND();
      Unit.str("");
      if (turbulent){
        if      (config->GetSystemMeasurements() == SI) Unit << "m^2/s^2";
        else if (config->GetSystemMeasurements() == US) Unit << "ft^2/s^2";
        NonDimTable << "Turb. Kin. Energy" << config->GetTke_FreeStream() << config->GetTke_FreeStream()/config->GetTke_FreeStreamND() << Unit.str() << config->GetTke_FreeStreamND();
        Unit.str("");
        if      (config->GetSystemMeasurements() == SI) Unit << "1/s";
        else if (config->GetSystemMeasurements() == US) Unit << "1/s";
        NonDimTable << "Spec. Dissipation" << config->GetOmega_FreeStream() << config->GetOmega_FreeStream()/config->GetOmega_FreeStreamND() << Unit.str() << config->GetOmega_FreeStreamND();
        Unit.str("");
      }
    }

    NonDimTable.PrintFooter();
    NonDimTable << "Mach Number" << "-" << "-" << "-" << config->GetMach();
    if (viscous){
      NonDimTable << "Reynolds Number" << "-" << "-" << "-" << config->GetReynolds();
    }
    if (gravity) {
      NonDimTable << "Froude Number" << "-" << "-" << "-" << Froude;
      NonDimTable << "Wave Length"   << "-" << "-" << "-" << 2.0*PI_NUMBER*Froude*Froude;
    }
    NonDimTable.PrintFooter();
    ModelTable.PrintFooter();

    if (unsteady){
      NonDimTableOut << "-- Unsteady conditions" << endl;
      NonDimTable.PrintHeader();
      NonDimTable << "Total Time" << config->GetMax_Time() << config->GetTime_Ref() << "s" << config->GetMax_Time()/config->GetTime_Ref();
      Unit.str("");
      NonDimTable << "Time Step" << config->GetTime_Step() << config->GetTime_Ref() << "s" << config->GetDelta_UnstTimeND();
      Unit.str("");
      NonDimTable.PrintFooter();
    }

    cout << ModelTableOut.str();
    cout << NonDimTableOut.str();

  }
}

void CNEMOEulerSolver::SetReferenceValues(const CConfig& config) {
  SU2_ZONE_SCOPED

  DynamicPressureRef = 0.5 * Density_Inf * GeometryToolbox::SquaredNorm(nDim, Velocity_Inf);

  if (DynamicPressureRef < EPS) {
    DynamicPressureRef = 1.0;
  }

  AeroCoeffForceRef =  DynamicPressureRef * config.GetRefArea();

}

void CNEMOEulerSolver::BC_Sym_Plane(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                                    CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Allocate the necessary vector structures ---*/
  su2double Normal[MAXNDIM] = {0.0}, UnitNormal[MAXNDIM] = {0.0};

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  /*--- REV28F5_SYMMETRY: physical boundary diagnostic ---*/

  const string rev28f5Marker =
      config->GetMarker_All_TagBound(val_marker);

  const bool rev28f5Enabled =
      AxisGeoLoaded &&
      std::getenv("SU2_REV28F_SYMMETRY") != nullptr &&
      (rev28f5Marker == "SYMMETRY" ||
       rev28f5Marker == "SIDE");

  double rev28f5Area = 0.0;
  double rev28f5Az = 0.0;
  double rev28f5Ar = 0.0;

  double rev28f5ForceZ = 0.0;
  double rev28f5ForceR = 0.0;

  double rev28f5OriginalZ = 0.0;
  double rev28f5OriginalR = 0.0;

  double rev28f5MaxMomentumBefore = 0.0;
  double rev28f5MaxMomentumAfter = 0.0;

  double rev28f5MaxResidualBefore = 0.0;
  double rev28f5MaxResidualAfter = 0.0;

  double rev28f5MinCosine = 1.0;
  double rev28f5MaxPressure = 0.0;
  double rev28f5MinPressure = 1.0e30;

  unsigned long rev28f5Vertices = 0;
  unsigned long rev28f5ZeroAreas = 0;

  if (rev28f5Enabled &&
      (nDim != 2 ||
       SU2_MPI::GetSize() != 1 ||
       implicit ||
       config->GetGrid_Movement())) {

    SU2_MPI::Error(
        "REV28F5 requires serial explicit stationary flow.",
        CURRENT_FUNCTION);
  }

  /*--- Loop over all the vertices on this boundary (val_marker) ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Normal vector for this vertex (negative for outward convention) ---*/
      geometry->vertex[val_marker][iVertex]->GetNormal(Normal);

      /*--- Calculate parameters from the geometry ---*/
      const su2double Area = GeometryToolbox::Norm(nDim, Normal);

      for (auto iDim = 0ul; iDim < nDim; iDim++){
        UnitNormal[iDim] = -Normal[iDim]/Area;
      }

      /*--- Retrieve the pressure on the vertex ---*/
      const su2double P = nodes->GetPressure(iPoint);

      /*--- Apply the flow-tangency b.c. to the convective flux ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        Residual[iSpecies] = 0.0;
      for (auto iDim = 0ul; iDim < nDim; iDim++){
        Residual[nSpecies+iDim] = P * UnitNormal[iDim] * Area;
      }
      Residual[nSpecies+nDim]   = 0.0;
      Residual[nSpecies+nDim+1] = 0.0;

      /*--- Add value to the residual ---*/
      LinSysRes.AddBlock(iPoint, Residual);

      /*--- REV28F5_SYMMETRY: physical pressure flux ---*/

      if (rev28f5Enabled) {

        const auto globalID =
            geometry->nodes->GetGlobalIndex(iPoint);

        const auto A =
            AxisGeo.GetBoundaryNormal(
                rev28f5Marker, globalID);

        const double areaAxi =
            std::hypot(A[0], A[1]);

        if (!(std::isfinite(areaAxi) &&
              std::isfinite(double(P)) &&
              P > 0.0 &&
              Area > 0.0)) {

          SU2_MPI::Error(
              "REV28F5 invalid geometry or pressure.",
              CURRENT_FUNCTION);
        }

        if (areaAxi == 0.0) {

          ++rev28f5ZeroAreas;

        } else {

          const double cosine =
              (A[0]*UnitNormal[0] +
               A[1]*UnitNormal[1]) / areaAxi;

          rev28f5MinCosine =
              std::min(rev28f5MinCosine, cosine);

          if (!(cosine > 1.0-1.0e-10))
            SU2_MPI::Error(
                "REV28F5 inconsistent boundary normal.",
                CURRENT_FUNCTION);
        }

        rev28f5Area += areaAxi;

        rev28f5Az += A[0];
        rev28f5Ar += A[1];

        rev28f5ForceZ += P*A[0];
        rev28f5ForceR += P*A[1];

        const double radius =
            geometry->nodes->GetCoord(iPoint,1);

        const double weight =
            2.0*PI_NUMBER*radius;

        rev28f5OriginalZ +=
            weight*Residual[nSpecies];

        rev28f5OriginalR +=
            weight*Residual[nSpecies+1];

        rev28f5MinPressure =
            std::min(rev28f5MinPressure,double(P));

        rev28f5MaxPressure =
            std::max(rev28f5MaxPressure,double(P));

        ++rev28f5Vertices;
      }


      /*--- Explicitly set the momentum normal to the symmetry plane to zero. Without this the
       * problem is underconstrained (the normal residual vanishes regardless of the normal
       * velocity) and rho*v drifts without bound on the axis in axisymmetric cases.
      */
      su2double* solutionOld = nodes->GetSolution_Old(iPoint);
      su2double vp = 0.0;
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        vp += solutionOld[nSpecies+iDim] * UnitNormal[iDim];
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        solutionOld[nSpecies+iDim] -= vp * UnitNormal[iDim];

      if (rev28f5Enabled) {

        double momentumAfter = 0.0;

        for (auto d = 0ul; d < nDim; ++d)
          momentumAfter +=
              solutionOld[nSpecies+d]*UnitNormal[d];

        rev28f5MaxMomentumBefore =
            std::max(
                rev28f5MaxMomentumBefore,
                std::abs(double(vp)));

        rev28f5MaxMomentumAfter =
            std::max(
                rev28f5MaxMomentumAfter,
                std::abs(momentumAfter));
      }


      /*--- Keep only the tangential part of the momentum residual. ---*/
      su2double normalRes = 0.0;
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        normalRes += LinSysRes(iPoint, nSpecies+iDim) * UnitNormal[iDim];
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        LinSysRes(iPoint, nSpecies+iDim) -= normalRes * UnitNormal[iDim];

      if (rev28f5Enabled) {

        double residualAfter = 0.0;

        for (auto d = 0ul; d < nDim; ++d)
          residualAfter +=
              LinSysRes(iPoint,nSpecies+d)*UnitNormal[d];

        rev28f5MaxResidualBefore =
            std::max(
                rev28f5MaxResidualBefore,
                std::abs(double(normalRes)));

        rev28f5MaxResidualAfter =
            std::max(
                rev28f5MaxResidualAfter,
                std::abs(residualAfter));
      }


      /*--- NOTE: the matching projection of the assembled Jacobian block, J = (I - n n^T) J,
       * is not applied here. It only matters for EULER_IMPLICIT; with an explicit scheme the
       * two corrections above are sufficient. ---
      */

      /*--- If using implicit time-stepping, calculate b.c. contribution to Jacobian ---*/
      if (implicit) {

        /*--- Allocate arrays needed for implicit solver ---*/
        su2double Velocity[MAXNDIM] = {0.0};

        /*--- Get species molar mass ---*/
        auto& Ms = FluidModel->GetSpeciesMolarMass();

        /*--- Initialize Jacobian ---*/
        for (auto iVar = 0ul; iVar < nVar; iVar++)
          for (auto jVar = 0ul; jVar < nVar; jVar++)
            Jacobian_i[iVar][jVar] = 0.0;

        /*--- Calculate state i ---*/
        const su2double rho    = nodes->GetDensity(iPoint);
        const su2double rhoE   = nodes->GetSolution(iPoint,nSpecies+nDim);
        const su2double rhoEve = nodes->GetSolution(iPoint,nSpecies+nDim+1);
        const auto dPdU    = nodes->GetdPdU(iPoint);
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          Velocity[iDim] = nodes->GetVelocity(iPoint,iDim);

        su2double conc = 0.0;
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          const su2double cs = nodes->GetMassFraction(iPoint,iSpecies);
          conc += cs * rho/Ms[iSpecies];

          for (auto iDim = 0ul; iDim < nDim; iDim++) {
            Jacobian_i[nSpecies+iDim][iSpecies] = dPdU[iSpecies] * UnitNormal[iDim];
            Jacobian_i[iSpecies][nSpecies+iDim] = cs * UnitNormal[iDim];
          }
        }

        for (auto iDim = 0ul; iDim < nDim; iDim++) {
          for (auto jDim = 0ul; jDim < nDim; jDim++) {
            Jacobian_i[nSpecies+iDim][nSpecies+jDim] = Velocity[iDim]*UnitNormal[jDim]
                + dPdU[nSpecies+jDim]*UnitNormal[iDim];
          }
          Jacobian_i[nSpecies+iDim][nSpecies+nDim]   = dPdU[nSpecies+nDim]  *UnitNormal[iDim];
          Jacobian_i[nSpecies+iDim][nSpecies+nDim+1] = dPdU[nSpecies+nDim+1]*UnitNormal[iDim];

          Jacobian_i[nSpecies+nDim][nSpecies+iDim]   = (rhoE+P)/rho * UnitNormal[iDim];
          Jacobian_i[nSpecies+nDim+1][nSpecies+iDim] = rhoEve/rho   * UnitNormal[iDim];
        }

        /*--- Integrate over the dual-grid area ---*/
        for (auto iVar = 0ul; iVar < nVar; iVar++)
          for (auto jVar = 0ul; jVar < nVar; jVar++)
            Jacobian_i[iVar][jVar] = Jacobian_i[iVar][jVar] * Area;

        /*--- Apply the contribution to the system ---*/
        Jacobian.AddBlock2Diag(iPoint, Jacobian_i);

      }
    }
  }

  /*--- REV28F5_SYMMETRY: validation summary ---*/

  if (rev28f5Enabled) {

    const bool isAxis =
        rev28f5Marker == "SYMMETRY";

    const double expectedArea =
        isAxis ? 0.0 : 2.2807962665e-3;

    const double areaError =
        std::abs(rev28f5Area-expectedArea);

    const double momentumError =
        rev28f5MaxMomentumAfter /
        std::max(1.0,rev28f5MaxMomentumBefore);

    const double residualError =
        rev28f5MaxResidualAfter /
        std::max(1.0,rev28f5MaxResidualBefore);

    std::cout
        << "[REV28F5_SYMMETRY]"
        << " Iter=" << config->GetInnerIter()
        << " Marker=" << rev28f5Marker
        << " Vertices=" << rev28f5Vertices
        << " ZeroAreas=" << rev28f5ZeroAreas
        << " Area_m2=" << rev28f5Area
        << " Az_m2=" << rev28f5Az
        << " Ar_m2=" << rev28f5Ar
        << " AreaError_m2=" << areaError
        << " MinNormalCosine=" << rev28f5MinCosine
        << std::endl;

    std::cout
        << "[REV28F5_PRESSURE]"
        << " Marker=" << rev28f5Marker
        << " Pmin_Pa=" << rev28f5MinPressure
        << " Pmax_Pa=" << rev28f5MaxPressure
        << " ForceZ_N=" << rev28f5ForceZ
        << " ForceR_N=" << rev28f5ForceR
        << " OriginalZ_N=" << rev28f5OriginalZ
        << " OriginalR_N=" << rev28f5OriginalR
        << " DifferenceZ_N="
        << rev28f5ForceZ-rev28f5OriginalZ
        << " DifferenceR_N="
        << rev28f5ForceR-rev28f5OriginalR
        << std::endl;

    std::cout
        << "[REV28F5_PROJECTION]"
        << " Marker=" << rev28f5Marker
        << " MomentumBefore=" << rev28f5MaxMomentumBefore
        << " MomentumAfter=" << rev28f5MaxMomentumAfter
        << " ResidualBefore=" << rev28f5MaxResidualBefore
        << " ResidualAfter=" << rev28f5MaxResidualAfter
        << " MomentumError=" << momentumError
        << " ResidualError=" << residualError
        << std::endl;

    if (!(rev28f5Vertices > 0 &&
          areaError < 1.0e-12 &&
          momentumError < 1.0e-12 &&
          residualError < 1.0e-12 &&
          std::isfinite(rev28f5ForceZ) &&
          std::isfinite(rev28f5ForceR))) {

      SU2_MPI::Error(
          "REV28F5 symmetry validation failed.",
          CURRENT_FUNCTION);
    }

    if (isAxis &&
        (rev28f5ZeroAreas != rev28f5Vertices ||
         rev28f5ForceZ != 0.0 ||
         rev28f5ForceR != 0.0)) {

      SU2_MPI::Error(
          "REV28F5 nonzero physical axis flux.",
          CURRENT_FUNCTION);
    }

    std::cout
        << "[REV28F5] PHYSICAL SYMMETRY PASSED"
        << " Marker=" << rev28f5Marker
        << std::endl;
  }

}

void CNEMOEulerSolver::BC_Far_Field(CGeometry *geometry,
                                    CSolver **solver_container,
                                    CNumerics *conv_numerics,
                                    CNumerics *visc_numerics, CConfig *config,
                                    unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Allocate arrays ---*/
  su2double Normal[MAXNDIM] = {0.0};

  /*--- Loop over all the vertices on this boundary (val_marker) ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker];
       iVertex++) {
    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Retrieve index of the closest interior node ---*/
      const auto Point_Normal = geometry->vertex[val_marker][iVertex]
              ->GetNormal_Neighbor(); // only used for implicit

      /*--- Pass boundary node normal to CNumerics ---*/
      geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        Normal[iDim] = -Normal[iDim];
      conv_numerics->SetNormal(Normal);

      /*--- Pass conserved & primitive variables to CNumerics ---*/
      conv_numerics->SetConservative(nodes->GetSolution(iPoint),
                                     node_infty->GetSolution(0));
      conv_numerics->SetPrimitive(nodes->GetPrimitive(iPoint),
                                  node_infty->GetPrimitive(0));

      /*--- Pass supplementary information to CNumerics ---*/
      conv_numerics->SetdPdU  (nodes->GetdPdU(iPoint),   node_infty->GetdPdU(0));
      conv_numerics->SetdTdU  (nodes->GetdTdU(iPoint),   node_infty->GetdTdU(0));
      conv_numerics->SetdTvedU(nodes->GetdTvedU(iPoint), node_infty->GetdTvedU(0));
      conv_numerics->SetEve   (nodes->GetEve(iPoint),    node_infty->GetEve(0));
      conv_numerics->SetCvve  (nodes->GetCvve(iPoint),   node_infty->GetCvve(0));
      conv_numerics->SetGamma (nodes->GetGamma(iPoint),  node_infty->GetGamma(0));
      if(config->GetKind_Upwind_Flow() == UPWIND::AUSMPLUSM)
        conv_numerics->SetSensor (nodes->GetSensor(iPoint), nodes->GetSensor(iPoint));

      /*--- Compute the convective residual (and Jacobian) ---*/
      // Note: This uses the specified boundary num. method specified in
      // driver_structure.cpp
      auto residual = conv_numerics->ComputeResidual(config);

      /*--- Apply contribution to the linear system ---*/
      LinSysRes.AddBlock(iPoint, residual);

      const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
      if (implicit)
        Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

      /*--- Viscous contribution ---*/
      const bool viscous = config->GetViscous();
      if (viscous) {
        su2double Coord_Reflected[MAXNDIM];
        GeometryToolbox::PointPointReflect(
            nDim, geometry->nodes->GetCoord(Point_Normal),
            geometry->nodes->GetCoord(iPoint), Coord_Reflected);
        visc_numerics->SetCoord(geometry->nodes->GetCoord(iPoint),
                                Coord_Reflected);
        visc_numerics->SetNormal(Normal);

        /*--- Primitive variables, and gradient ---*/
        visc_numerics->SetConservative(nodes->GetSolution(iPoint),
                                       node_infty->GetSolution(0));
        visc_numerics->SetPrimitive(nodes->GetPrimitive(iPoint),
                                    node_infty->GetPrimitive(0));
        visc_numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
                                          node_infty->GetGradient_Primitive(0));

        /*--- Pass supplementary information to CNumerics ---*/
        visc_numerics->SetdPdU(nodes->GetdPdU(iPoint), node_infty->GetdPdU(0));
        visc_numerics->SetdTdU(nodes->GetdTdU(iPoint), node_infty->GetdTdU(0));
        visc_numerics->SetdTvedU(nodes->GetdTvedU(iPoint),
                                 node_infty->GetdTvedU(0));
        visc_numerics->SetEve(nodes->GetEve(iPoint), node_infty->GetEve(0));
        visc_numerics->SetCvve(nodes->GetCvve(iPoint), node_infty->GetCvve(0));

        /*--- Species diffusion coefficients ---*/
        visc_numerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint),
                                         nodes->GetDiffusionCoeff(iPoint));

        /*--- Laminar viscosity ---*/
        visc_numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint),
                                           nodes->GetLaminarViscosity(iPoint));

        /*--- Eddy viscosity ---*/
        visc_numerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint),
                                        nodes->GetEddyViscosity(iPoint));

        /*--- Thermal conductivity ---*/
        visc_numerics->SetThermalConductivity(
            nodes->GetThermalConductivity(iPoint),
            nodes->GetThermalConductivity(iPoint));

        /*--- Vib-el. thermal conductivity ---*/
        visc_numerics->SetThermalConductivity_ve(
            nodes->GetThermalConductivity_ve(iPoint),
            nodes->GetThermalConductivity_ve(iPoint));

        /*--- Compute and update residual ---*/
        auto residual = visc_numerics->ComputeResidual(config);

        LinSysRes.SubtractBlock(iPoint, residual);
        if (implicit) {
          Jacobian.SubtractBlock2Diag(iPoint, residual.jacobian_i);
        }
      }
    }
  }
}

void CNEMOEulerSolver::BC_Inlet(CGeometry *geometry, CSolver **solver_container,
                                CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED
  SU2_MPI::Error("BC_INLET: Not operational in NEMO.", CURRENT_FUNCTION);

  unsigned short RHO_INDEX, nSpecies;

  su2double  T_Total, P_Total, Velocity[3], Velocity2, H_Total, Temperature, Riemann,
  Pressure, Density, Energy, Mach2, SoundSpeed2, SoundSpeed_Total2, Vel_Mag,
  alpha, aa, bb, cc, dd, Area, UnitNormal[3] = {0.0};

  su2double Flow_Dir[MAXNDIM] = {};
  bool implicit             = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  bool dynamic_grid         = config->GetGrid_Movement();
  su2double Two_Gamma_M1    = 2.0/Gamma_Minus_One;
  su2double Gas_Constant    = config->GetGas_ConstantND();
  INLET_TYPE Kind_Inlet     = config->GetKind_Inlet();

  auto *U_domain = new su2double[nVar];      auto *U_inlet = new su2double[nVar];
  auto *V_domain = new su2double[nPrimVar];  auto *V_inlet = new su2double[nPrimVar];
  auto *Normal   = new su2double[nDim];

  nSpecies = config->GetnSpecies();
  auto *Spec_Density = new su2double[nSpecies];
  for (auto iSpecies = 0ul; iSpecies<nSpecies; iSpecies++)
    Spec_Density[iSpecies] = 0.0;               /*--- To avoid a compiler warning. ---*/

  RHO_INDEX = nodes->GetRhoIndex();

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Normal vector for this vertex (negate for outward convention) ---*/
      geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
      for (auto iDim = 0ul; iDim < nDim; iDim++) Normal[iDim] = -Normal[iDim];
      conv_numerics->SetNormal(Normal);

      Area = GeometryToolbox::Norm(nDim, Normal);

      for (auto iDim = 0ul; iDim < nDim; iDim++)
        UnitNormal[iDim] = Normal[iDim]/Area;

      /*--- Retrieve solution at this boundary node ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++)     U_domain[iVar] = nodes->GetSolution(iPoint, iVar);
      for (auto iVar = 0ul; iVar < nPrimVar; iVar++) V_domain[iVar] = nodes->GetPrimitive(iPoint,iVar);

      const su2double* dir = Inlet_FlowDir[val_marker][iVertex];
      const su2double mag = GeometryToolbox::Norm(nDim, dir);
      if (config->GetInletUseNormal()) {
        for (auto iDim = 0u; iDim < nDim; iDim++)
          Flow_Dir[iDim] = -UnitNormal[iDim];
      } else {
        for (auto iDim = 0u; iDim < nDim; iDim++)
          Flow_Dir[iDim] = dir[iDim]/mag;
      }

      /*--- Build the fictitious intlet state based on characteristics ---*/

      /*--- Subsonic inflow: there is one outgoing characteristic (u-c),
       therefore we can specify all but one state variable at the inlet.
       The outgoing Riemann invariant provides the final piece of info.
       Adapted from an original implementation in the Stanford University
       multi-block (SUmb) solver in the routine bcSubsonicInflow.f90
       written by Edwin van der Weide, last modified 04-20-2009. ---*/

      switch (Kind_Inlet) {

      /*--- Total properties have been specified at the inlet. ---*/
      case INLET_TYPE::TOTAL_CONDITIONS:

        /*--- Retrieve the specified total conditions for this inlet. ---*/
        P_Total  = Inlet_Ptotal[val_marker][iVertex];
        T_Total  = Inlet_Ttotal[val_marker][iVertex];

        /*--- Non-dim. the inputs if necessary. ---*/
        P_Total /= config->GetPressure_Ref();
        T_Total /= config->GetTemperature_Ref();

        /*--- Store primitives and set some variables for clarity. ---*/
        Density = V_domain[RHO_INDEX];
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          Velocity[iDim] = U_domain[nSpecies+iDim]/Density;

        Velocity2   = GeometryToolbox::SquaredNorm(nDim, Velocity);
        Energy      = U_domain[nVar-2]/Density;
        Pressure    = Gamma_Minus_One*Density*(Energy-0.5*Velocity2);
        H_Total     = (Gamma*Gas_Constant/Gamma_Minus_One)*T_Total;
        SoundSpeed2 = Gamma*Pressure/Density;

        /*--- Compute the acoustic Riemann invariant that is extrapolated
           from the domain interior. ---*/
        Riemann   = 2.0*sqrt(SoundSpeed2)/Gamma_Minus_One;
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          Riemann += Velocity[iDim]*UnitNormal[iDim];

        /*--- Total speed of sound ---*/
        SoundSpeed_Total2 = Gamma_Minus_One*(H_Total - (Energy + Pressure/Density)+0.5*Velocity2) + SoundSpeed2;

        /*--- Dot product of normal and flow direction. This should
           be negative due to outward facing boundary normal convention. ---*/
        alpha = GeometryToolbox::DotProduct(nDim, UnitNormal, Flow_Dir);

        /*--- Coefficients in the quadratic equation for the velocity ---*/
        aa =  1.0 + 0.5*Gamma_Minus_One*alpha*alpha;
        bb = -1.0*Gamma_Minus_One*alpha*Riemann;
        cc =  0.5*Gamma_Minus_One*Riemann*Riemann
            -2.0*SoundSpeed_Total2/Gamma_Minus_One;

        /*--- Solve quadratic equation for velocity magnitude. Value must
           be positive, so the choice of root is clear. ---*/
        dd = bb*bb - 4.0*aa*cc;
        dd = sqrt(max(0.0,dd));
        Vel_Mag   = (-bb + dd)/(2.0*aa);
        Vel_Mag   = max(0.0,Vel_Mag);
        Velocity2 = Vel_Mag*Vel_Mag;

        /*--- Compute speed of sound from total speed of sound eqn. ---*/
        SoundSpeed2 = SoundSpeed_Total2 - 0.5*Gamma_Minus_One*Velocity2;

        /*--- Mach squared (cut between 0-1), use to adapt velocity ---*/
        Mach2 = Velocity2/SoundSpeed2;
        Mach2 = min(1.0,Mach2);
        Velocity2   = Mach2*SoundSpeed2;
        Vel_Mag     = sqrt(Velocity2);
        SoundSpeed2 = SoundSpeed_Total2 - 0.5*Gamma_Minus_One*Velocity2;

        /*--- Compute new velocity vector at the inlet ---*/
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          Velocity[iDim] = Vel_Mag*Flow_Dir[iDim];

        /*--- Static temperature from the speed of sound relation ---*/
        Temperature = SoundSpeed2/(Gamma*Gas_Constant);
        //NEED TVE AS WELL

        /*--- Static pressure using isentropic relation at a point ---*/
        Pressure = P_Total*pow((Temperature/T_Total),Gamma/Gamma_Minus_One);

        /*--- Density at the inlet from the gas law ---*/
        Density = Pressure/(Gas_Constant*Temperature);
        //NEED SPECIES DENSITIES

        /*--- Using pressure, density, & velocity, compute the energy ---*/
        Energy = Pressure/(Density*Gamma_Minus_One)+0.5*Velocity2;
        //NEED EVE AS WELL

        /*--- Conservative variables, using the derived quantities ---*/
        for (auto iSpecies = 0ul; iSpecies<nSpecies; iSpecies++)
          U_inlet[iSpecies] = Spec_Density[iSpecies];
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          U_inlet[nSpecies+iDim] = Velocity[iDim]*Density;
        U_inlet[nVar-2] = Energy*Density;
        //U_inlet[nVar-1]=Eve

        /*--- Primitive variables, using the derived quantities ---*/
        for (auto iSpecies = 0ul; iSpecies<nSpecies; iSpecies++)
          V_inlet[iSpecies] = Spec_Density[iSpecies];
        V_inlet[nSpecies] = Temperature;
        //V_inlet[nSpecies+1] = Tve
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          V_inlet[nSpecies+2] = Velocity[iDim];
        V_inlet[nSpecies+nDim+2] = Pressure;
        V_inlet[RHO_INDEX] = Density;
        //V_inlet[H_INDEX] = H;
        //V_inlet[A_INDEX] = A;
        //V_inlet[RHO_CVTR_INDEX] = rcvtr;
        //V_inlet[RHO_CVVE_INDEX] = rcvve;

        break;

      /*--- Mass flow has been specified at the inlet. ---*/
      case INLET_TYPE::MASS_FLOW:

        /*--- Retrieve the specified mass flow for the inlet. ---*/
        Vel_Mag  = Inlet_Ptotal[val_marker][iVertex];
        Density  = Inlet_Ttotal[val_marker][iVertex];

        /*--- Non-dim. the inputs if necessary. ---*/
        Density /= config->GetDensity_Ref();
        Vel_Mag /= config->GetVelocity_Ref();

        /*--- Get primitives from current inlet state. ---*/
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          Velocity[iDim] = nodes->GetVelocity(iPoint, iDim);
        Pressure    = nodes->GetPressure(iPoint);
        SoundSpeed2 = Gamma*Pressure/U_domain[0];

        /*--- Compute the acoustic Riemann invariant that is extrapolated
           from the domain interior. ---*/
        Riemann = Two_Gamma_M1*sqrt(SoundSpeed2);
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          Riemann += Velocity[iDim]*UnitNormal[iDim];

        /*--- Speed of sound squared for fictitious inlet state ---*/
        SoundSpeed2 = Riemann;
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          SoundSpeed2 -= Vel_Mag*Flow_Dir[iDim]*UnitNormal[iDim];

        SoundSpeed2 = max(0.0,0.5*Gamma_Minus_One*SoundSpeed2);
        SoundSpeed2 = SoundSpeed2*SoundSpeed2;

        /*--- Pressure for the fictitious inlet state ---*/
        Pressure = SoundSpeed2*Density/Gamma;

        /*--- Energy for the fictitious inlet state ---*/
        Energy = Pressure/(Density*Gamma_Minus_One)+0.5*Vel_Mag*Vel_Mag;

        /*--- Conservative variables, using the derived quantities ---*/
        U_inlet[0] = Density;
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          U_inlet[iDim+1] = Vel_Mag*Flow_Dir[iDim]*Density;
        U_inlet[nDim+1] = Energy*Density;

        /*--- Primitive variables, using the derived quantities ---*/
        V_inlet[0] = Pressure / ( Gas_Constant * Density);
        for (auto iDim = 0ul; iDim < nDim; iDim++)
          V_inlet[iDim+1] = Vel_Mag*Flow_Dir[iDim];
        V_inlet[nDim+1] = Pressure;
        V_inlet[nDim+2] = Density;

        break;

      default:
        SU2_MPI::Error("Unsupported INLET_TYPE.", CURRENT_FUNCTION);
        break;
      }

      /*--- Set various quantities in the solver class ---*/
      conv_numerics->SetConservative(U_domain, U_inlet);

      if (dynamic_grid)
        conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/
      auto residual = conv_numerics->ComputeResidual(config);

      LinSysRes.AddBlock(iPoint, residual);

      /*--- Jacobian contribution for implicit integration ---*/
      if (implicit) Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

//      /*--- Viscous contribution ---*/
//      if (viscous) {

//        /*--- Set the normal vector and the coordinates ---*/
//        visc_numerics->SetNormal(Normal);
//        su2double Coord_Reflected[MAXNDIM];
//        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
//                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
//        visc_numerics->SetCoord(geometry->nodes->GetCoord(), Coord_Reflected);

//        /*--- Primitive variables, and gradient ---*/
//        visc_numerics->SetPrimitive(V_domain, V_inlet);
//        visc_numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(), nodes->GetGradient_Primitive());

//        /*--- Laminar viscosity ---*/
//        visc_numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(), nodes->GetLaminarViscosity());

//        /*--- Compute and update residual ---*/
//        visc_numerics->ComputeResidual(Residual, Jacobian_i, Jacobian_j, config);
//        LinSysRes.SubtractBlock(iPoint, Residual);

//        /*--- Jacobian contribution for implicit integration ---*/
//        if (implicit)
//          Jacobian.SubtractBlock(iPoint, iPoint, Jacobian_i);
//      }
    }
  }

  /*--- Free locally allocated memory ---*/
  delete [] U_domain;
  delete [] U_inlet;
  delete [] V_domain;
  delete [] V_inlet;
  delete [] Normal;
  delete [] Spec_Density;
}

void CNEMOEulerSolver::BC_Outlet(CGeometry *geometry, CSolver **solver_container,
                                 CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  su2double UnitNormal[MAXNDIM] = {0.0};
  vector<su2double> rhos;
  rhos.resize(nSpecies,0.0);

  string Marker_Tag = config->GetMarker_All_TagBound(val_marker);
  const bool dynamic_grid = config->GetGrid_Movement();
  const bool gravity = config->GetGravityForce();
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  su2double *U_domain;
  auto *U_outlet = new su2double[nVar];
  su2double *V_domain, *V_outlet;
  auto *Normal   = new su2double[nDim];
  auto *Ys       = new su2double[nSpecies];

  const unsigned short T_INDEX       = nodes->GetTIndex();
  const unsigned short TVE_INDEX     = nodes->GetTveIndex();
  const unsigned short VEL_INDEX     = nodes->GetVelIndex();
  const unsigned short P_INDEX       = nodes->GetPIndex();
  const unsigned short RHO_INDEX     = nodes->GetRhoIndex();
  const unsigned short H_INDEX       = nodes->GetHIndex();
  const unsigned short A_INDEX       = nodes->GetAIndex();
  const unsigned short RHOCVTR_INDEX = nodes->GetRhoCvtrIndex();
  const unsigned short RHOCVVE_INDEX = nodes->GetRhoCvveIndex();


  /*--- OUTLET_MASS_FLOW_DIAGNOSTIC ---*/
  /*--- REV28F3_OUTLET: physical boundary diagnostic ---*/

  /*--- REV29D3B5C1B: boundary diagnostics ---*/
  const bool boundaryDiagnostics = !REV29BenchmarkMode();

  const bool rev28f3Enabled =
      boundaryDiagnostics &&
      AxisGeoLoaded &&
      std::getenv("SU2_REV28F_OUTLET") != nullptr &&
      Marker_Tag == "OUTFLOW";

  std::vector<double> rev28f3Flux(nVar, 0.0);

  double rev28f3Area = 0.0;
  double rev28f3Nodal = 0.0;
  double rev28f3Outflow = 0.0;
  double rev28f3Backflow = 0.0;
  double rev28f3BackflowArea = 0.0;
  double rev28f3NodalBackflowArea = 0.0;
  double rev28f3EosArea = 0.0;
  double rev28f3EosMax = 0.0;
  double rev28f3MinCosine = 1.0;
  double rev28f3MaxScalingError = 0.0;

  unsigned long rev28f3Vertices = 0;

  if (rev28f3Enabled &&
      (nDim != 2 ||
       SU2_MPI::GetSize() != 1 ||
       dynamic_grid ||
       implicit ||
       config->GetKind_Upwind_Flow() != UPWIND::MSW)) {

    SU2_MPI::Error(
        "REV28F3 requires serial explicit stationary MSW.",
        CURRENT_FUNCTION);
  }

  su2double massFlowNumericalOutlet = 0.0;
  su2double massFlowNodalOutlet = 0.0;

  /*--- REV17F: unweighted 2D outlet mass residual ---*/
  su2double rev17fOutlet2D = 0.0;

  /*--- OUTLET_ADVANCED_DIAGNOSTIC_REV16B ---*/

  su2double pressureMin = 1.0e30;
  su2double pressureMax = -1.0e30;

  su2double machNormalMin = 1.0e30;
  su2double machNormalMax = -1.0e30;

  su2double eosErrorMax = 0.0;
  su2double eosErrorAreaSum = 0.0;
  su2double eosAreaSum = 0.0;

  su2double outletAreaSum = 0.0;
  su2double backflowAreaSum = 0.0;

  su2double backflowMass = 0.0;
  su2double outflowMass = 0.0;

  su2double localEosError = 0.0;
  bool localEosChecked = false;

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Allocate the value at the outlet ---*/
    V_outlet = GetCharacPrimVar(val_marker, iVertex);

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Normal vector for this vertex (negate for outward convention) ---*/
      geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
      for (auto iDim = 0ul; iDim < nDim; iDim++) Normal[iDim] = -Normal[iDim];
      conv_numerics->SetNormal(Normal);

      const su2double Area = GeometryToolbox::Norm(nDim, Normal);

      for (auto iDim = 0ul; iDim < nDim; iDim++)
        UnitNormal[iDim] = Normal[iDim]/Area;

      /*--- Current solution at this boundary node ---*/
      localEosError = 0.0;
      localEosChecked = false;

      U_domain = nodes->GetSolution(iPoint);
      V_domain = nodes->GetPrimitive(iPoint);

      /*--- Initialize solution at outlet ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++)     U_outlet[iVar] = 0.0;
      for (auto iVar = 0ul; iVar < nPrimVar; iVar++) V_outlet[iVar] = 0.0;

      /*--- Build the fictitious intlet state based on characteristics ---*/

      /*--- Compute Gamma using domain state ---*/
      Gamma = nodes->GetGamma(iPoint);
      Gamma_Minus_One = Gamma - 1.0;

      /*--- Retrieve the specified back pressure for this outlet. ---*/
      su2double P_Exit;
      if (gravity) P_Exit = config->GetOutlet_Pressure(Marker_Tag) - geometry->nodes->GetCoord(iPoint, nDim-1)*STANDARD_GRAVITY;
      else         P_Exit = config->GetOutlet_Pressure(Marker_Tag);

      /*--- Non-dim. the inputs if necessary. ---*/
      P_Exit = P_Exit/config->GetPressure_Ref();

      /*--- Check whether the flow is supersonic at the exit. The type
       of boundary update depends on this. ---*/
      su2double Density = V_domain[RHO_INDEX];
      su2double Velocity2 = 0.0;
      su2double Vn = 0.0;
      su2double Velocity[MAXNDIM] = {0.0};
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        Velocity[iDim] = V_domain[VEL_INDEX+iDim];
        Velocity2 += Velocity[iDim]*Velocity[iDim];
        Vn += Velocity[iDim]*UnitNormal[iDim];
      }
      su2double Temperature = V_domain[T_INDEX];
      su2double Tve         = V_domain[TVE_INDEX];
      su2double Pressure    = V_domain[P_INDEX];
      su2double SoundSpeed  = V_domain[A_INDEX];
      su2double Mach_Exit = sqrt(Velocity2)/SoundSpeed;

      const su2double machNormal = Vn / SoundSpeed;

      if (boundaryDiagnostics) {
        if (Pressure < pressureMin)
          pressureMin = Pressure;

        if (Pressure > pressureMax)
          pressureMax = Pressure;

        if (machNormal < machNormalMin)
          machNormalMin = machNormal;

        if (machNormal > machNormalMax)
          machNormalMax = machNormal;

      }

      /*--- Compute Species Concentrations ---*/
      for (auto iSpecies = 0ul; iSpecies<nSpecies;iSpecies++){
        Ys[iSpecies] = V_domain[iSpecies]/Density;
      }

      /*--- Recompute boundary state depending Mach number ---*/
      if (machNormal >= 1.0) {

        /*--- Supersonic exit flow: there are no incoming characteristics,
         so no boundary condition is necessary. Set outlet state to current
         state so that upwinding handles the direction of propagation. ---*/
        for (auto iVar = 0ul; iVar < nVar; iVar++)     U_outlet[iVar] = U_domain[iVar];
        for (auto iVar = 0ul; iVar < nPrimVar; iVar++) V_outlet[iVar] = V_domain[iVar];

      } else {

        /*--- Subsonic exit flow: there is one incoming characteristic,
         therefore one variable can be specified (back pressure) and is used
         to update the conservative variables. Compute the entropy and the
         acoustic Riemann variable. These invariants, as well as the
         tangential velocity components, are extrapolated. The Temperatures
         (T and Tve) and species concentraition are also assumed to be extrapolated.
         ---*/

        /*--- REV24A: linear acoustic outlet ---*/

        const su2double Vn_Exit =
            Vn + (Pressure - P_Exit)
            / (Density * SoundSpeed);

        /*--- Consistent thermodynamic boundary state ---*/

        FluidModel->SetTDStatePTTv(
            P_Exit,
            Ys,
            Temperature,
            Tve);

        /*--- Neutral ideal-mixture EOS at fixed T and Ys ---*/

        Density = Density * P_Exit / Pressure;

        Pressure = P_Exit;

        SoundSpeed = FluidModel->ComputeSoundSpeed();

        Velocity2  = 0.0;
        for (auto iDim = 0ul; iDim < nDim; iDim++) {
          Velocity[iDim] = Velocity[iDim] + (Vn_Exit-Vn)*UnitNormal[iDim];
          Velocity2 += Velocity[iDim]*Velocity[iDim];
        }

        /*--- Primitive variables, using the derived quantities ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies ++) {
          V_outlet[iSpecies] = Ys[iSpecies]*Density;
          rhos[iSpecies] = V_outlet[iSpecies];
        }

        V_outlet[T_INDEX] = V_domain[T_INDEX];
        V_outlet[TVE_INDEX] = V_domain[TVE_INDEX];

        for (auto iDim = 0ul; iDim < nDim; iDim++){
          V_outlet[VEL_INDEX+iDim] = Velocity[iDim];
        }

        V_outlet[P_INDEX]     = Pressure;
        V_outlet[RHO_INDEX]   = Density;
        V_outlet[A_INDEX]     = SoundSpeed;

        /*--- Set mixture state and compute quantities ---*/
        FluidModel->SetTDStateRhosTTv(rhos, Temperature, Tve);

        /*--- REV24A: EOS-consistent pressure and sound speed ---*/

        V_outlet[A_INDEX] =
            FluidModel->ComputeSoundSpeed();



        /*--- Diagnostic: thermodynamic consistency at subsonic outlet ---*/
          const su2double P_EOS = FluidModel->ComputePressure();

          const su2double RelativePressureError =
            fabs(P_EOS - P_Exit) / P_Exit;

        localEosError = RelativePressureError;
        localEosChecked = true;

        if (localEosError > eosErrorMax)
          eosErrorMax = localEosError;

        if (boundaryDiagnostics &&
            config->GetInnerIter() < 5 &&
               iVertex == 0 &&
               rank == MASTER_NODE) {
            cout << "[OUTLET_EOS_CHECK] "
       << "Iter = " << config->GetInnerIter()
       << " P_exit = " << P_Exit
       << " P_EOS = " << P_EOS
       << " RelativeError = " << RelativePressureError
       << endl;
       }

        V_outlet[RHOCVTR_INDEX] = FluidModel->ComputerhoCvtr();
        V_outlet[RHOCVVE_INDEX] = FluidModel->ComputerhoCvve();

        const auto& energies = FluidModel->ComputeMixtureEnergies();

        /*--- Conservative variables, using the derived quantities ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies ++){
          U_outlet[iSpecies] = V_outlet[iSpecies];
        }

        for (auto iDim = 0ul; iDim < nDim; iDim++)
          U_outlet[nSpecies+iDim] = Velocity[iDim]*Density;

        U_outlet[nVar-2] = (energies[0] + 0.5*Velocity2) * Density;
        U_outlet[nVar-1] = energies[1] * Density;

      }

      /*--- Setting Last remaining variables ---*/
      V_outlet[H_INDEX]= (U_outlet[nVar-2]+Pressure)/Density;

      /*--- Set various quantities in the solver class ---*/
      conv_numerics->SetConservative(U_domain, U_outlet);
      conv_numerics->SetPrimitive(V_domain,V_outlet);

      if (dynamic_grid)
        conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(iPoint));

      /*--- Passing supplementary information to CNumerics ---*/
      conv_numerics->SetdPdU  (nodes->GetdPdU(iPoint),   node_infty->GetdPdU(0));
      conv_numerics->SetdTdU  (nodes->GetdTdU(iPoint),   node_infty->GetdTdU(0));
      conv_numerics->SetdTvedU(nodes->GetdTvedU(iPoint), node_infty->GetdTvedU(0));
      conv_numerics->SetEve   (nodes->GetEve(iPoint),    node_infty->GetEve(0));
      conv_numerics->SetCvve  (nodes->GetCvve(iPoint),   node_infty->GetCvve(0));
      conv_numerics->SetGamma (nodes->GetGamma(iPoint),  node_infty->GetGamma(0));
      if(config->GetKind_Upwind_Flow() == UPWIND::AUSMPLUSM)
        conv_numerics->SetSensor (nodes->GetSensor(iPoint), nodes->GetSensor(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/
      auto residual = conv_numerics->ComputeResidual(config);
      LinSysRes.AddBlock(iPoint, residual);

      if (boundaryDiagnostics) {
        /*--- OUTLET_MASS_FLOW_DIAGNOSTIC: convective flux ---*/

        const su2double radius =
            geometry->nodes->GetCoord(iPoint, 1);

        su2double axiFactor = 1.0;

        if (config->GetAxisymmetric()) {

          if (radius > EPS) {
            axiFactor = 2.0 * PI_NUMBER * radius;
          } else {
            axiFactor = 0.0;

            for (const auto jPoint :
                 geometry->nodes->GetPoints(iPoint)) {

              if (geometry->nodes->GetVertex(jPoint, val_marker) >= 0) {
                axiFactor =
                    PI_NUMBER * geometry->nodes->GetCoord(jPoint, 1);
                break;
              }
            }
          }
        }

        const su2double physicalArea = axiFactor * Area;

        outletAreaSum += physicalArea;

        if (Vn < 0.0)
          backflowAreaSum += physicalArea;

        if (localEosChecked) {
          eosErrorAreaSum += localEosError * physicalArea;
          eosAreaSum += physicalArea;
        }

        su2double massFluxNumerical = 0.0;

        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
          massFluxNumerical += residual[iSpecies];
          rev17fOutlet2D += massFluxNumerical;

        massFlowNumericalOutlet +=
            axiFactor * massFluxNumerical;

        const su2double localMassFlow =
            axiFactor * massFluxNumerical;

        if (localMassFlow < 0.0)
          backflowMass -= localMassFlow;
        else
          outflowMass += localMassFlow;

        su2double nodalNormalVelocity = 0.0;

        for (auto iDim = 0ul; iDim < nDim; iDim++)
          nodalNormalVelocity +=
              nodes->GetVelocity(iPoint, iDim) * Normal[iDim];

        massFlowNodalOutlet +=
            axiFactor * nodes->GetDensity(iPoint)
            * nodalNormalVelocity;


      }

      /*--- Jacobian contribution for implicit integration ---*/
      if (implicit)
        Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

      /*--- REV28F3_OUTLET: exact physical convective flux ---*/

      if (rev28f3Enabled) {

        const auto globalID =
            geometry->nodes->GetGlobalIndex(iPoint);

        const auto A =
            AxisGeo.GetBoundaryNormal(
                Marker_Tag, globalID);

        su2double NormalAxi[2] = {A[0], A[1]};

        const double areaAxi =
            std::hypot(A[0], A[1]);

        if (!(areaAxi > 0.0 && Area > 0.0))
          SU2_MPI::Error(
              "REV28F3 invalid outlet area.",
              CURRENT_FUNCTION);

        const double cosine =
            (A[0]*Normal[0] + A[1]*Normal[1])
            / (areaAxi*Area);

        rev28f3MinCosine =
            std::min(rev28f3MinCosine, cosine);

        if (!(cosine > 1.0-1.0e-12))
          SU2_MPI::Error(
              "REV28F3 outlet normals not parallel.",
              CURRENT_FUNCTION);

        /*--- Save original flux before second evaluation ---*/

        std::vector<double> originalFlux(nVar, 0.0);

        for (unsigned short v = 0; v < nVar; ++v)
          originalFlux[v] = residual[v];

        /*--- Evaluate MSW on exact physical surface ---*/

        conv_numerics->SetNormal(NormalAxi);

        conv_numerics->SetConservative(
            U_domain, U_outlet);

        conv_numerics->SetPrimitive(
            V_domain, V_outlet);

        conv_numerics->SetdPdU(
            nodes->GetdPdU(iPoint),
            node_infty->GetdPdU(0));

        conv_numerics->SetdTdU(
            nodes->GetdTdU(iPoint),
            node_infty->GetdTdU(0));

        conv_numerics->SetdTvedU(
            nodes->GetdTvedU(iPoint),
            node_infty->GetdTvedU(0));

        conv_numerics->SetEve(
            nodes->GetEve(iPoint),
            node_infty->GetEve(0));

        conv_numerics->SetCvve(
            nodes->GetCvve(iPoint),
            node_infty->GetCvve(0));

        conv_numerics->SetGamma(
            nodes->GetGamma(iPoint),
            node_infty->GetGamma(0));

        auto physicalResidual =
            conv_numerics->ComputeResidual(config);

        double physicalMass = 0.0;

        const double areaRatio = areaAxi / Area;

        for (unsigned short v = 0; v < nVar; ++v) {

          const double flux = physicalResidual[v];

          if (!std::isfinite(flux))
            SU2_MPI::Error(
                "REV28F3 nonfinite physical flux.",
                CURRENT_FUNCTION);

          rev28f3Flux[v] += flux;

          if (v < nSpecies)
            physicalMass += flux;

          const double expected =
              originalFlux[v] * areaRatio;

          const double denominator =
              std::max(
                  1.0e-12,
                  std::max(
                      std::abs(flux),
                      std::abs(expected)));

          const double scalingError =
              std::abs(flux-expected)/denominator;

          rev28f3MaxScalingError =
              std::max(
                  rev28f3MaxScalingError,
                  scalingError);
        }

        /*--- Restore original planar normal ---*/

        conv_numerics->SetNormal(Normal);

        double nodalMass = 0.0;

        for (unsigned short d = 0; d < nDim; ++d)
          nodalMass +=
              V_domain[RHO_INDEX] *
              V_domain[VEL_INDEX+d] *
              A[d];

        rev28f3Nodal += nodalMass;

        if (nodalMass < 0.0)
          rev28f3NodalBackflowArea += areaAxi;

        if (physicalMass < 0.0) {

          rev28f3Backflow -= physicalMass;
          rev28f3BackflowArea += areaAxi;

        } else {

          rev28f3Outflow += physicalMass;
        }

        if (localEosChecked) {

          rev28f3EosArea += areaAxi;

          rev28f3EosMax =
              std::max(
                  rev28f3EosMax,
                  double(localEosError));
        }

        rev28f3Area += areaAxi;

        ++rev28f3Vertices;
      }

      /*--- Viscous contribution ---*/
//      if (viscous) {

//        /*--- Set the normal vector and the coordinates ---*/
//        visc_numerics->SetNormal(Normal);
//        su2double Coord_Reflected[MAXNDIM];
//        GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
//                                                 geometry->nodes->GetCoord(iPoint), Coord_Reflected);
//        visc_numerics->SetCoord(geometry->nodes->GetCoord(), Coord_Reflected);

//        /*--- Primitive variables, and gradient ---*/
//        visc_numerics->SetPrimitive(V_domain, V_outlet);
//        visc_numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(), nodes->GetGradient_Primitive());

//        /*--- Conservative variables, and gradient ---*/
//        visc_numerics->SetConservative(U_domain, U_outlet);

//        /*--- Pass supplementary information to CNumerics ---*/
//        visc_numerics->SetdPdU(nodes->GetdPdU(), node_infty->GetdPdU());
//        visc_numerics->SetdTdU(nodes->GetdTdU(), node_infty->GetdTdU());
//        visc_numerics->SetdTvedU(nodes->GetdTvedU(), node_infty->GetdTvedU());

//        /*--- Species diffusion coefficients ---*/
//        visc_numerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(),
//                                         node_infty->GetDiffusionCoeff() );

//        /*--- Laminar viscosity ---*/
//        visc_numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(),
//                                           node_infty->GetLaminarViscosity() );

//        /*--- Thermal conductivity ---*/
//        visc_numerics->SetThermalConductivity(nodes->GetThermalConductivity(),
//                                              node_infty->GetThermalConductivity());

//        /*--- Vib-el. thermal conductivity ---*/
//        visc_numerics->SetThermalConductivity_ve(nodes->GetThermalConductivity_ve(),
//                                                 node_infty->GetThermalConductivity_ve() );

//        /*--- Laminar viscosity ---*/
//        visc_numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(), nodes->GetLaminarViscosity());

//        /*--- Compute and update residual ---*/
//        visc_numerics->ComputeResidual(Residual, Jacobian_i, Jacobian_j, config);
//        LinSysRes.SubtractBlock(iPoint, Residual);

//        /*--- Jacobian contribution for implicit integration ---*/
//        if (implicit)
//          Jacobian.SubtractBlock2Diag(iPoint, residual.jacobian_i);
//      }
    }
  }


  /*--- OUTLET_MASS_FLOW_DIAGNOSTIC: serial test ---*/

  const su2double massFlowScale =
      config->GetDensity_Ref() *
      config->GetVelocity_Ref() * 1000.0;

  if (boundaryDiagnostics) {
  /*--- OUTLET_MASS_FLOW_DIAGNOSTIC ---*/
      std::cout
        << "[OUTLET_MASS_FLOW_DIAGNOSTIC]"
        << " Marker=" << Marker_Tag
        << " Nodal=" << massFlowNodalOutlet * massFlowScale
        << " MSW=" << massFlowNumericalOutlet * massFlowScale
        << " [g/s]" << std::endl;

    /*--- REV17F: unweighted outlet contribution ---*/
      if (config->GetInnerIter() % 100 == 0 &&
          SU2_MPI::GetSize() == 1) {

      std::cout
          << "[REV17F_OUTLET_2D]"
          << " Iter=" << config->GetInnerIter()
          << " Sum=" << rev17fOutlet2D
          << std::endl;
      }
    /*--- Print REV16B diagnostics: serial test ---*/

    if (config->GetInnerIter() % 100 == 0 &&
        rank == MASTER_NODE &&
        outletAreaSum > 0.0) {

      const su2double eosMean =
          eosAreaSum > 0.0
          ? eosErrorAreaSum / eosAreaSum
          : 0.0;

      const su2double backflowAreaPct =
          100.0 * backflowAreaSum / outletAreaSum;

      const su2double eosCheckedAreaPct =
          100.0 * eosAreaSum / outletAreaSum;

      std::cout
          << "[OUTLET_ADVANCED_REV16B]"
          << " Iter=" << config->GetInnerIter()
          << " Marker=" << Marker_Tag
          << " P_internal_min="
          << pressureMin * config->GetPressure_Ref()
          << " P_internal_max="
          << pressureMax * config->GetPressure_Ref()
          << " EOS_error_max_pct=" << 100.0 * eosErrorMax
          << " EOS_error_mean_pct=" << 100.0 * eosMean
          << " EOS_checked_area_pct=" << eosCheckedAreaPct
          << " Mach_normal_min=" << machNormalMin
          << " Mach_normal_max=" << machNormalMax
          << " Backflow_area_pct=" << backflowAreaPct
          << " Backflow_mass_gs="
          << backflowMass * massFlowScale
          << " Outflow_mass_gs="
          << outflowMass * massFlowScale
          << std::endl;
    }

  }

  if (rev28f3Enabled) {

    double mass = 0.0;

    for (unsigned short v = 0; v < nSpecies; ++v)
      mass += rev28f3Flux[v];

    const double scale = massFlowScale;

    const double expectedArea =
        PI_NUMBER * 0.011 * 0.011;

    const double areaError =
        std::abs(rev28f3Area-expectedArea)
        / expectedArea;

    const double massClosure =
        std::abs(
            mass -
            (rev28f3Outflow-rev28f3Backflow));

    std::cout
        << "[REV28F3_OUTLET]"
        << " Iter=" << config->GetInnerIter()
        << " Vertices=" << rev28f3Vertices
        << " Area_m2=" << rev28f3Area
        << " AreaRelativeError=" << areaError
        << " NodalExact_gs=" << rev28f3Nodal*scale
        << " MSWOriginal_gs="
        << massFlowNumericalOutlet*scale
        << " MSWExact_gs=" << mass*scale
        << " Difference_gs="
        << (mass-massFlowNumericalOutlet)*scale
        << " MinNormalCosine=" << rev28f3MinCosine
        << " MaxScalingError="
        << rev28f3MaxScalingError
        << std::endl;

    std::cout
        << "[REV28F3_BACKFLOW]"
        << " Outflow_gs=" << rev28f3Outflow*scale
        << " Backflow_gs=" << rev28f3Backflow*scale
        << " NumericalBackflowArea_pct="
        << 100.0*rev28f3BackflowArea/rev28f3Area
        << " NodalBackflowArea_pct="
        << 100.0*rev28f3NodalBackflowArea/rev28f3Area
        << " MassClosure_gs=" << massClosure*scale
        << std::endl;

    std::cout
        << "[REV28F3_EOS]"
        << " MaxRelativeError=" << rev28f3EosMax
        << " CheckedArea_pct="
        << 100.0*rev28f3EosArea/rev28f3Area
        << std::endl;

    for (unsigned short v = 0; v < nVar; ++v)
      std::cout
          << "[REV28F3_EQUATION]"
          << " Var=" << v
          << " OutwardFlux=" << rev28f3Flux[v]
          << std::endl;

    if (!(areaError < 1.0e-10 &&
          rev28f3Vertices == 23 &&
          massClosure < 1.0e-12 &&
          rev28f3EosMax < 1.0e-10))
      SU2_MPI::Error(
          "REV28F3 physical outlet validation failed.",
          CURRENT_FUNCTION);

    std::cout
        << "[REV28F3] PHYSICAL OUTLET PASSED"
        << std::endl;
  }

  /*--- Free locally allocated memory ---*/
  delete [] U_outlet;
  delete [] Normal;
  delete [] Ys;

}

void CNEMOEulerSolver::BC_Supersonic_Inlet(
    CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
    CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Supersonic inlet flow: there are no outgoing characteristics,
   so all flow variables can be imposed at the inlet.
   First, retrieve the specified values for the primitive variables. ---*/

  const string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  const su2double Temperature = config->GetInlet_Temperature(Marker_Tag);
  const su2double Pressure = config->GetInlet_Pressure(Marker_Tag);
  const su2double *Velocity = config->GetInlet_Velocity(Marker_Tag);
  const su2double *Mass_Frac = config->GetInlet_MassFrac();
  su2double Temperature_ve = config->GetInlet_Temperature_ve();

  /*--- If no Tve value specified (left as 0 K default), set to Ttr value ---*/
  if (Temperature_ve == 0.0) {
    Temperature_ve = Temperature;
  }

  /*--- Set mixture state ---*/
  FluidModel->SetTDStatePTTv(Pressure, Mass_Frac, Temperature, Temperature_ve);

  /*--- Compute Ma vector for flow direction ---*/
  const su2double soundspeed = FluidModel->ComputeSoundSpeed();

  su2double Mvec[MAXNDIM] = {0.0};

  for (auto iDim = 0ul; iDim < nDim; iDim++)
    Mvec[iDim] = Velocity[iDim] / soundspeed;

  /*--- Allocate inlet node to compute gradients for numerics ---*/
  CNEMOEulerVariable node_inlet(Pressure, Mass_Frac, Mvec, Temperature,
                                Temperature_ve, 1, nDim, nVar, nPrimVar,
                                nPrimVarGrad, config, FluidModel);
  node_inlet.SetPrimVar(0, FluidModel);


  /*--- REV24B: reference mass-flow density ---*/

  const su2double rev24bRhoRef =
      node_inlet.GetDensity(0);

  /*--- REV28F2_INLET: physical boundary diagnostic ---*/

  /*--- REV29D3B5C1B: boundary diagnostics ---*/
  const bool boundaryDiagnostics = !REV29BenchmarkMode();

  const bool rev28f2Enabled =
      boundaryDiagnostics &&
      AxisGeoLoaded &&
      std::getenv("SU2_REV28F_INLET") != nullptr &&
      Marker_Tag == "INFLOW";

  std::vector<double> rev28f2Flux(nVar, 0.0);

  double rev28f2Target = 0.0;
  double rev28f2Area = 0.0;
  double rev28f2MaxError = 0.0;
  double rev28f2MinCosine = 1.0;

  unsigned long rev28f2Vertices = 0;

  if (rev28f2Enabled &&
      (nDim != 2 ||
       SU2_MPI::GetSize() != 1 ||
       config->GetGrid_Movement() ||
       config->GetKind_TimeIntScheme() == EULER_IMPLICIT ||
       config->GetKind_Upwind_Flow() != UPWIND::MSW)) {

    SU2_MPI::Error(
        "REV28F2 requires serial explicit stationary MSW.",
        CURRENT_FUNCTION);
  }

  su2double rev24bMaxError = 0.0;
  su2double rev24bMaxScale = 0.0;

  su2double Normal[MAXNDIM] = {0.0};

  /*--- MASS_FLOW_DIAGNOSTIC: inlet mass flow ---*/
  su2double massFlowNumerical = 0.0;
  su2double massFlowNodal = 0.0;
  su2double massFlowPrescribed = 0.0;

  /*--- REV17F: unweighted 2D inlet mass residual ---*/
  su2double rev17fInlet2D = 0.0;

  /*--- INLET_STATE_DIAGNOSTIC ---*/
  su2double inletAreaSum = 0.0;
  su2double pressureAreaSum = 0.0;
  su2double densityAreaSum = 0.0;
  su2double velocityAreaSum = 0.0;
  /*--- INLET_THERMAL_DIAGNOSTIC ---*/
  su2double temperatureAreaSum = 0.0;
  su2double temperatureVeAreaSum = 0.0;
  su2double soundSpeedAreaSum = 0.0;
  su2double machAreaSum = 0.0;




  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker];
       iVertex++) {
    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint))
      continue;

    /*--- Index of the closest interior node ---*/
    const auto Point_Normal =
        geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Normal vector for this vertex (negate for outward convention) ---*/
    geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      Normal[iDim] = -Normal[iDim];

    /*--- SUBSONIC_MASS_FLOW_REV16 ---*/

    const bool subsonicPrototype =
        (Marker_Tag == "INFLOW");

    const su2double boundaryPressure =
        subsonicPrototype
        ? nodes->GetPressure(iPoint)
        : Pressure;

    FluidModel->SetTDStatePTTv(
        boundaryPressure,
        Mass_Frac,
        Temperature,
        Temperature_ve);

    const su2double boundarySoundSpeed =
        FluidModel->ComputeSoundSpeed();

    su2double boundaryMach[MAXNDIM] = {0.0};

    const su2double velocityScale =
        subsonicPrototype
        ? Pressure / boundaryPressure
        : 1.0;

    for (auto iDim = 0ul; iDim < nDim; iDim++)
      boundaryMach[iDim] =
          Velocity[iDim] * velocityScale
          / boundarySoundSpeed;


    /*--- REV24B_MASS_FLOW_ROOT ---*/

    su2double rev24bTargetFlux = 0.0;

    for (unsigned short d = 0; d < nDim; ++d)
      rev24bTargetFlux +=
          rev24bRhoRef * Velocity[d] * Normal[d];

    if (subsonicPrototype) {

      if (config->GetKind_TimeIntScheme() == EULER_IMPLICIT)
        SU2_MPI::Error(
            "REV24B requires explicit integration.",
            CURRENT_FUNCTION);

      if (config->GetGrid_Movement())
        SU2_MPI::Error(
            "REV24B requires a stationary grid.",
            CURRENT_FUNCTION);

      if (rev24bTargetFlux >= 0.0)
        SU2_MPI::Error(
            "Invalid REV24B inlet target flux.",
            CURRENT_FUNCTION);

      auto evaluateFlux = [&](su2double scale) {

        su2double trialMach[MAXNDIM] = {0.0};

        for (unsigned short d = 0; d < nDim; ++d)
          trialMach[d] = scale * boundaryMach[d];

        CNEMOEulerVariable trial(
            boundaryPressure,
            Mass_Frac,
            trialMach,
            Temperature,
            Temperature_ve,
            1, nDim, nVar, nPrimVar,
            nPrimVarGrad, config, FluidModel);

        if (trial.SetPrimVar(0, FluidModel))
          SU2_MPI::Error(
              "Nonphysical REV24B trial state.",
              CURRENT_FUNCTION);

        conv_numerics->SetNormal(Normal);

        conv_numerics->SetConservative(
            nodes->GetSolution(iPoint),
            trial.GetSolution(0));

        conv_numerics->SetPrimitive(
            nodes->GetPrimitive(iPoint),
            trial.GetPrimitive(0));

        conv_numerics->SetdPdU(
            nodes->GetdPdU(iPoint),
            trial.GetdPdU(0));

        conv_numerics->SetdTdU(
            nodes->GetdTdU(iPoint),
            trial.GetdTdU(0));

        conv_numerics->SetdTvedU(
            nodes->GetdTvedU(iPoint),
            trial.GetdTvedU(0));

        conv_numerics->SetEve(
            nodes->GetEve(iPoint),
            trial.GetEve(0));

        conv_numerics->SetCvve(
            nodes->GetCvve(iPoint),
            trial.GetCvve(0));

        auto trialResidual =
            conv_numerics->ComputeResidual(config);

        su2double flux = 0.0;

        for (unsigned short s = 0; s < nSpecies; ++s)
          flux += trialResidual[s];

        return flux - rev24bTargetFlux;
      };

      su2double mach2 = 0.0;

      for (unsigned short d = 0; d < nDim; ++d)
        mach2 += boundaryMach[d]*boundaryMach[d];

      const su2double mach0 = sqrt(mach2);

      if (!(mach0 > 0.0 && mach0 < 0.8))
        SU2_MPI::Error(
            "Invalid REV24B reference Mach.",
            CURRENT_FUNCTION);

      const su2double maxScale = 0.8/mach0;

      su2double lo = 0.0;
      su2double hi = min(su2double(2.0), maxScale);

      su2double flo = evaluateFlux(lo);
      su2double fhi = evaluateFlux(hi);

      while (flo*fhi > 0.0 && hi < maxScale) {
        hi = min(2.0*hi, maxScale);
        fhi = evaluateFlux(hi);
      }

      if (!(flo*fhi <= 0.0))
        SU2_MPI::Error(
            "REV24B mass-flow root not bracketed.",
            CURRENT_FUNCTION);

      const su2double tolerance =
          1.0E-6 * fabs(rev24bTargetFlux);

      su2double scale = 1.0;
      su2double error = 0.0;

      for (unsigned short k = 0; k < 40; ++k) {

        scale = 0.5*(lo + hi);
        error = evaluateFlux(scale);

        if (fabs(error) <= tolerance)
          break;

        if (flo*error <= 0.0) {
          hi = scale;
          fhi = error;
        } else {
          lo = scale;
          flo = error;
        }
      }

      if (!(fabs(error) <= tolerance))
        SU2_MPI::Error(
            "REV24B mass-flow root did not converge.",
            CURRENT_FUNCTION);

      for (unsigned short d = 0; d < nDim; ++d)
        boundaryMach[d] *= scale;

      rev24bMaxScale = max(rev24bMaxScale, scale);
    }

    CNEMOEulerVariable node_inlet(
        boundaryPressure,
        Mass_Frac,
        boundaryMach,
        Temperature,
        Temperature_ve,
        1, nDim, nVar, nPrimVar,
        nPrimVarGrad, config, FluidModel);

    if (node_inlet.SetPrimVar(0, FluidModel))
      SU2_MPI::Error(
          "Nonphysical REV16 inlet state.",
          CURRENT_FUNCTION);

    /*--- Set various quantities in the solver class ---*/
    conv_numerics->SetNormal(Normal);
    conv_numerics->SetConservative(nodes->GetSolution(iPoint),
                                   node_inlet.GetSolution(0));
    conv_numerics->SetPrimitive(nodes->GetPrimitive(iPoint),
                                node_inlet.GetPrimitive(0));

    /*--- Pass supplementary info to CNumerics ---*/
    conv_numerics->SetdPdU(nodes->GetdPdU(iPoint), node_inlet.GetdPdU(0));
    conv_numerics->SetdTdU(nodes->GetdTdU(iPoint), node_inlet.GetdTdU(0));
    conv_numerics->SetdTvedU(nodes->GetdTvedU(iPoint), node_inlet.GetdTvedU(0));
    conv_numerics->SetEve(nodes->GetEve(iPoint), node_inlet.GetEve(0));
    conv_numerics->SetCvve(nodes->GetCvve(iPoint), node_inlet.GetCvve(0));

    const bool dynamic_grid = config->GetGrid_Movement();
    if (dynamic_grid)
      conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint),
                                geometry->nodes->GetGridVel(iPoint));

    /*--- Compute the residual using an upwind scheme ---*/
    auto residual = conv_numerics->ComputeResidual(config);
    LinSysRes.AddBlock(iPoint, residual);

    if (boundaryDiagnostics) {
      /*--- MASS_FLOW_DIAGNOSTIC: convective species flux ---*/

      const su2double radius =
          geometry->nodes->GetCoord(iPoint, 1);

      const su2double axiFactor =
          config->GetAxisymmetric()
          ? 2.0 * PI_NUMBER * radius : 1.0;

      /*--- Area-weighted inlet state ---*/
      const su2double faceArea =
          GeometryToolbox::Norm(nDim, Normal);
      const su2double physicalArea = axiFactor * faceArea;

      inletAreaSum += physicalArea;
      pressureAreaSum += nodes->GetPressure(iPoint) * physicalArea;
      densityAreaSum += nodes->GetDensity(iPoint) * physicalArea;
      velocityAreaSum += nodes->GetVelocity(iPoint, 0) * physicalArea;

      const su2double soundSpeed =
          nodes->GetSoundSpeed(iPoint);

      temperatureAreaSum +=
          nodes->GetTemperature(iPoint) * physicalArea;

      temperatureVeAreaSum +=
          nodes->GetTemperature_ve(iPoint) * physicalArea;

      soundSpeedAreaSum += soundSpeed * physicalArea;

      if (soundSpeed > 0.0) {
        machAreaSum +=
            nodes->GetVelocity(iPoint, 0) / soundSpeed * physicalArea;
      }


    }

    su2double massFlux = 0.0;

    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      massFlux += residual[iSpecies];


    if (subsonicPrototype) {

      const su2double relativeError =
          fabs(massFlux-rev24bTargetFlux) /
          fabs(rev24bTargetFlux);

      rev24bMaxError =
          max(rev24bMaxError, relativeError);

      if (!(relativeError <= 1.0E-5))
        SU2_MPI::Error(
            "REV24B final mass-flow mismatch.",
            CURRENT_FUNCTION);
    }

    if (boundaryDiagnostics) {
      /*--- REV17F: same sign as LinSysRes.AddBlock ---*/
      const su2double diagnosticRadius =
          geometry->nodes->GetCoord(iPoint, 1);

      const su2double axiFactor =
          config->GetAxisymmetric()
          ? 2.0 * PI_NUMBER * diagnosticRadius : 1.0;
      rev17fInlet2D += massFlux;

      massFlowNumerical -= axiFactor * massFlux;

      su2double nodalNormalVelocity = 0.0;
      su2double prescribedNormalVelocity = 0.0;

      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        nodalNormalVelocity +=
            nodes->GetVelocity(iPoint, iDim) * Normal[iDim];

        prescribedNormalVelocity +=
            node_inlet.GetVelocity(0, iDim) * Normal[iDim];
      }

      massFlowNodal -= axiFactor *
          nodes->GetDensity(iPoint) * nodalNormalVelocity;

      if (subsonicPrototype)
        massFlowPrescribed -=
            axiFactor * rev24bTargetFlux;
      else
        massFlowPrescribed -= axiFactor *
            node_inlet.GetDensity(0) *
            prescribedNormalVelocity;


    }

    /*--- Jacobian contribution for implicit integration ---*/
    const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
    if (implicit)
      Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

    /*--- REV28F2_INLET: exact physical convective flux ---*/

    if (rev28f2Enabled) {

      const auto globalID =
          geometry->nodes->GetGlobalIndex(iPoint);

      const auto A =
          AxisGeo.GetBoundaryNormal(
              Marker_Tag, globalID);

      su2double NormalAxi[2] = {A[0], A[1]};

      const double areaAxi =
          std::hypot(A[0], A[1]);

      const double area2D =
          GeometryToolbox::Norm(nDim, Normal);

      if (!(areaAxi > 0.0 && area2D > 0.0))
        SU2_MPI::Error(
            "REV28F2 invalid inlet area.",
            CURRENT_FUNCTION);

      const double cosine =
          (A[0]*Normal[0] + A[1]*Normal[1])
          / (areaAxi*area2D);

      rev28f2MinCosine =
          std::min(rev28f2MinCosine, cosine);

      if (!(cosine > 1.0-1.0e-12))
        SU2_MPI::Error(
            "REV28F2 inlet normals not parallel.",
            CURRENT_FUNCTION);

      conv_numerics->SetNormal(NormalAxi);

      conv_numerics->SetConservative(
          nodes->GetSolution(iPoint),
          node_inlet.GetSolution(0));

      conv_numerics->SetPrimitive(
          nodes->GetPrimitive(iPoint),
          node_inlet.GetPrimitive(0));

      conv_numerics->SetdPdU(
          nodes->GetdPdU(iPoint),
          node_inlet.GetdPdU(0));

      conv_numerics->SetdTdU(
          nodes->GetdTdU(iPoint),
          node_inlet.GetdTdU(0));

      conv_numerics->SetdTvedU(
          nodes->GetdTvedU(iPoint),
          node_inlet.GetdTvedU(0));

      conv_numerics->SetEve(
          nodes->GetEve(iPoint),
          node_inlet.GetEve(0));

      conv_numerics->SetCvve(
          nodes->GetCvve(iPoint),
          node_inlet.GetCvve(0));

      auto physicalResidual =
          conv_numerics->ComputeResidual(config);

      double physicalMass = 0.0;
      double targetMass = 0.0;

      for (unsigned short d = 0; d < nDim; ++d)
        targetMass +=
            rev24bRhoRef * Velocity[d] * NormalAxi[d];

      for (unsigned short v = 0; v < nVar; ++v) {

        const double flux = physicalResidual[v];

        if (!std::isfinite(flux))
          SU2_MPI::Error(
              "REV28F2 nonfinite physical flux.",
              CURRENT_FUNCTION);

        rev28f2Flux[v] += flux;

        if (v < nSpecies)
          physicalMass += flux;
      }

      conv_numerics->SetNormal(Normal);

      if (!(targetMass < 0.0))
        SU2_MPI::Error(
            "REV28F2 invalid physical target.",
            CURRENT_FUNCTION);

      const double relativeError =
          std::abs(physicalMass-targetMass)
          / std::abs(targetMass);

      rev28f2MaxError =
          std::max(rev28f2MaxError, relativeError);

      rev28f2Target += targetMass;
      rev28f2Area += areaAxi;
      ++rev28f2Vertices;

      if (!(relativeError <= 1.0e-5))
        SU2_MPI::Error(
            "REV28F2 physical mass-flow mismatch.",
            CURRENT_FUNCTION);
    }

    /*--- Viscous contribution ---*/
    const bool viscous = config->GetViscous();
    if (viscous) {

      /*--- Set the normal vector and the coordinates ---*/
      su2double Coord_Reflected[MAXNDIM];
      GeometryToolbox::PointPointReflect(
          nDim, geometry->nodes->GetCoord(Point_Normal),
          geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      visc_numerics->SetCoord(geometry->nodes->GetCoord(iPoint),
                              Coord_Reflected);
      visc_numerics->SetNormal(Normal);

      /*--- Primitive variables, and gradient ---*/
      visc_numerics->SetConservative(nodes->GetSolution(iPoint),
                                     node_inlet.GetSolution(0));
      visc_numerics->SetPrimitive(nodes->GetPrimitive(iPoint),
                                  node_inlet.GetPrimitive(0));
      visc_numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
                                        node_inlet.GetGradient_Primitive(0));

      /*--- Pass supplementary information to CNumerics ---*/
      visc_numerics->SetdPdU(nodes->GetdPdU(iPoint), node_inlet.GetdPdU(0));
      visc_numerics->SetdTdU(nodes->GetdTdU(iPoint), node_inlet.GetdTdU(0));
      visc_numerics->SetdTvedU(nodes->GetdTvedU(iPoint),
                               node_inlet.GetdTvedU(0));
      visc_numerics->SetEve(nodes->GetEve(iPoint), node_inlet.GetEve(0));
      visc_numerics->SetCvve(nodes->GetCvve(iPoint), node_inlet.GetCvve(0));

      /*--- Species diffusion coefficients ---*/
      visc_numerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint),
                                       nodes->GetDiffusionCoeff(iPoint));
      /*--- Laminar viscosity ---*/
      visc_numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint),
                                         nodes->GetLaminarViscosity(iPoint));
      /*--- Eddy viscosity ---*/
      visc_numerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint),
                                      nodes->GetEddyViscosity(iPoint));
      /*--- Thermal conductivity ---*/
      visc_numerics->SetThermalConductivity(
          nodes->GetThermalConductivity(iPoint),
          nodes->GetThermalConductivity(iPoint));
      /*--- Vib-el. thermal conductivity ---*/
      visc_numerics->SetThermalConductivity_ve(
          nodes->GetThermalConductivity_ve(iPoint),
          nodes->GetThermalConductivity_ve(iPoint));

      /*--- Compute and update residual ---*/
      auto residual = visc_numerics->ComputeResidual(config);
      LinSysRes.SubtractBlock(iPoint, residual);

      /*--- Jacobian contribution for implicit integration ---*/
      if (implicit)
        Jacobian.SubtractBlock2Diag(iPoint, residual.jacobian_i);
    }
  }

  if (rev28f2Enabled) {

    double mass = 0.0;

    for (unsigned short v = 0; v < nSpecies; ++v)
      mass += rev28f2Flux[v];

    const double scale =
        config->GetDensity_Ref() *
        config->GetVelocity_Ref() * 1000.0;

    std::cout
        << "[REV28F2_INLET]"
        << " Iter=" << config->GetInnerIter()
        << " Vertices=" << rev28f2Vertices
        << " Area_m2=" << rev28f2Area
        << " Target_gs=" << -rev28f2Target*scale
        << " Numerical_gs=" << -mass*scale
        << " MaxRelativeError=" << rev28f2MaxError
        << " MinNormalCosine=" << rev28f2MinCosine
        << std::endl;

    for (unsigned short v = 0; v < nVar; ++v)
      std::cout
          << "[REV28F2_EQUATION]"
          << " Var=" << v
          << " OutwardFlux=" << rev28f2Flux[v]
          << std::endl;

    std::cout
        << "[REV28F2] PHYSICAL INLET PASSED"
        << std::endl;
  }

  if (boundaryDiagnostics) {
    /*--- REV17F: print unweighted inlet contribution ---*/
    if (config->GetInnerIter() % 100 == 0 &&
       SU2_MPI::GetSize() == 1) {
       std::cout << "[REV17F_INLET_2D]"
                 << " Iter=" << config->GetInnerIter()
                 << " Sum=" << rev17fInlet2D
                 << std::endl;
    }


    if (Marker_Tag == "INFLOW") {
      std::cout
          << "[REV24B_MASS_FLOW]"
          << " Iter=" << config->GetInnerIter()
          << " MaxRelativeError=" << rev24bMaxError
          << " MaxVelocityScale=" << rev24bMaxScale
          << std::endl;
    }

    /*--- MASS_FLOW_DIAGNOSTIC: serial test ---*/

    const su2double massFlowScale =
        config->GetDensity_Ref() *
        config->GetVelocity_Ref() * 1000.0;

    std::cout
        << "[MASS_FLOW_DIAGNOSTIC]"
        << " Marker=" << Marker_Tag
        << " Prescribed=" << massFlowPrescribed * massFlowScale
        << " Nodal=" << massFlowNodal * massFlowScale
        << " MSW=" << massFlowNumerical * massFlowScale
        << " [g/s]" << std::endl;

    if (inletAreaSum > 0.0) {
      std::cout
          << "[INLET_STATE_DIAGNOSTIC]"
          << " Marker=" << Marker_Tag
          << " P_internal=" << pressureAreaSum/inletAreaSum
          << " Rho_internal=" << densityAreaSum/inletAreaSum
          << " Ux_internal=" << velocityAreaSum/inletAreaSum
          << " P_prescribed=" << Pressure
          << " Rho_prescribed=" << node_inlet.GetDensity(0)
          << " Ux_prescribed=" << node_inlet.GetVelocity(0, 0)
          << " Th_internal=" << temperatureAreaSum/inletAreaSum
          << " Tve_internal=" << temperatureVeAreaSum/inletAreaSum
          << " SoundSpeed_internal=" << soundSpeedAreaSum/inletAreaSum
          << " MachX_internal=" << machAreaSum/inletAreaSum
          << " Th_prescribed=" << Temperature
          << " Tve_prescribed=" << Temperature_ve
          << std::endl;
    }


  }

}

void CNEMOEulerSolver::BC_Supersonic_Outlet(
    CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
    CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Supersonic outlet flow: there are no ingoing characteristics,
   so all flow variables can should be interpolated from the domain. ---*/

  su2double Normal[MAXNDIM] = {0.0};

  const string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  /*--- Loop over all the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker];
       iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint))
      continue;

    /*--- Normal vector for this vertex (negate for outward convention) ---*/
    geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      Normal[iDim] = -Normal[iDim];

    /*--- Set various quantities in the solver class, outlet properties are
     * equal to domain properties ---*/
    conv_numerics->SetNormal(Normal);
    conv_numerics->SetPrimitive(nodes->GetPrimitive(iPoint),
                                nodes->GetPrimitive(iPoint));
    conv_numerics->SetConservative(nodes->GetSolution(iPoint),
                                   nodes->GetSolution(iPoint));

    /*--- Pass supplementary information to CNumerics ---*/
    conv_numerics->SetdPdU(nodes->GetdPdU(iPoint), nodes->GetdPdU(iPoint));
    conv_numerics->SetdTdU(nodes->GetdTdU(iPoint), nodes->GetdTdU(iPoint));
    conv_numerics->SetdTvedU(nodes->GetdTvedU(iPoint),
                             nodes->GetdTvedU(iPoint));
    conv_numerics->SetEve(nodes->GetEve(iPoint), nodes->GetEve(iPoint));
    conv_numerics->SetCvve(nodes->GetCvve(iPoint), nodes->GetCvve(iPoint));
    conv_numerics->SetGamma(nodes->GetGamma(iPoint), nodes->GetGamma(iPoint));

    const bool dynamic_grid = config->GetGrid_Movement();
    if (dynamic_grid)
      conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint),
                                geometry->nodes->GetGridVel(iPoint));

    /*--- Compute the residual using an upwind scheme ---*/
    auto residual = conv_numerics->ComputeResidual(config);
    LinSysRes.AddBlock(iPoint, residual);

    /*--- Jacobian contribution for implicit integration ---*/
    const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
    if (implicit)
      Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);
  }
}

void CNEMOEulerSolver::SetPressureDiffusionSensor(CGeometry *geometry, CConfig *config) {
  SU2_ZONE_SCOPED

  const auto P_INDEX = nodes->GetPIndex();

  for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

    su2double Sensor = 1.0;

    for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {
      const su2double P_k = nodes->GetPrimitive(jPoint, P_INDEX) / nodes->GetPrimitive(iPoint, P_INDEX);
      Sensor = min(Sensor, min(P_k, 1.0/P_k));
    }

    nodes->SetSensor(iPoint,Sensor);
  }

  /*--- MPI parallelization ---*/

  InitiateComms(geometry, config, MPI_QUANTITIES::SENSOR);
  CompleteComms(geometry, config, MPI_QUANTITIES::SENSOR);

}
