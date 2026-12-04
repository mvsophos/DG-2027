#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <petscksp.h>
#include "io.hpp"
#include "mesh.hpp"
#include "ns_solver.hpp"

namespace {

std::string MeshNameWithoutExtension(const char* meshFilename) {
  std::string name(meshFilename);

  size_t slash = name.find_last_of('/');
  if (slash != std::string::npos)
    name = name.substr(slash + 1);

  size_t dot = name.find_last_of('.');
  if (dot != std::string::npos)
    name = name.substr(0, dot);

  return name;
}

std::string EnsureTrailingSlash(std::string directory) {
  if (directory.empty() || directory.back() != '/')
    directory += '/';

  return directory;
}

void PrintBoundarySummary(const Mesh& mesh, const BoundaryConditions& bc) {
  int walls = 0;
  int inlets = 0;
  int outlets = 0;

  for (const Edge& edge : mesh.Edges()) {
    if (edge.cells[1] != nullptr)
      continue;

    switch (bc.Classify(mesh, edge)) {
      case BoundaryType::Wall:
        walls++;
        break;
      case BoundaryType::Inlet:
        inlets++;
        break;
      case BoundaryType::Outlet:
        outlets++;
        break;
    }
  }

  std::cout << "Boundary edges: walls = " << walls
            << ", inlets = " << inlets
            << ", outlets = " << outlets << std::endl;
}

}  // namespace

int main(int argc, char* argv[]) {
  // Отключаем gl-плагин hwloc, который виснет на X11 внутри PetscInitialize.
#ifdef DG_2D_HWLOC_COMPONENTS
  setenv("HWLOC_COMPONENTS", DG_2D_HWLOC_COMPONENTS, 0);
#endif

  PetscInitialize(&argc, &argv, nullptr, nullptr);

  const char* meshFilename = (argc > 1) ? argv[1] : "mesh-2d.msh";

  std::cout << "Loading mesh..." << std::endl;

  auto itStart = std::chrono::steady_clock::now();

  Mesh mesh(meshFilename);

  auto itFinish = std::chrono::steady_clock::now();

  std::cout << "Loaded mesh with " << mesh.Cells().size() << " cells. ("
            << std::chrono::duration_cast<std::chrono::milliseconds>(itFinish - itStart).count() / 1000.0
            << " s)" << std::endl;

  NsOptions options;

  if (argc > 2)
    options.tau = std::atof(argv[2]);

  if (argc > 3)
    options.timeTotal = std::atof(argv[3]);

  if (argc > 4)
    options.viscosity = std::atof(argv[4]);

  if (argc > 5) {
    options.penalty = std::atof(argv[5]);
    options.pressurePenalty = options.penalty;
  }

  if (argc > 6)
    options.upwind = std::atof(argv[6]);

  if (argc > 7)
    options.bodyForce = Vector(std::atof(argv[7]), options.bodyForce.Y());

  if (argc > 8)
    options.bodyForce = Vector(options.bodyForce.X(), std::atof(argv[8]));

  BoundaryConditions boundaryConditions;

  if (argc > 10)
    boundaryConditions.inletVelocity =
        Vector(std::atof(argv[10]), boundaryConditions.inletVelocity.Y());

  if (argc > 11)
    boundaryConditions.inletVelocity =
        Vector(boundaryConditions.inletVelocity.X(), std::atof(argv[11]));

  if (argc > 12)
    options.pressurePenalty = std::atof(argv[12]);

  PrintBoundarySummary(mesh, boundaryConditions);

  std::string outputDirectory = (argc > 9)
      ? argv[9]
      : "vtk/" + MeshNameWithoutExtension(meshFilename) + "-ns/";

  outputDirectory = EnsureTrailingSlash(outputDirectory);

  std::filesystem::create_directories(outputDirectory);

  std::cout << "Writing output to '" << outputDirectory << "'" << std::endl;

  std::cout << "Parameters: tau = " << options.tau
            << ", T = " << options.timeTotal
            << ", nu = " << options.viscosity
            << ", momentum_penalty = " << options.penalty
            << ", pressure_penalty = " << options.pressurePenalty
            << ", upwind = " << options.upwind
            << ", f = (" << options.bodyForce.X() << ", "
            << options.bodyForce.Y() << ")"
            << ", inlet = (" << boundaryConditions.inletVelocity.X() << ", "
            << boundaryConditions.inletVelocity.Y() << ")" << std::endl;

  NavierStokesSolver solver(mesh, options, boundaryConditions);

  itStart = std::chrono::steady_clock::now();

  int iterations = 0;
  int outputIt = 0;

  for (double t = 0; t < options.timeTotal; t += options.tau) {
    solver.MakeStep(t);

    if (iterations % options.outputDataFrequency == 0) {
      char buffer[256];

      std::snprintf(buffer, sizeof(buffer), "%sit_%05d.vtk",
          outputDirectory.c_str(), outputIt);

      WriteBinaryCellVtkFlow(mesh, solver.VelocityX(), solver.VelocityY(),
          solver.PressureCellAverages(), "Incompressible DG P1 velocity, P2 pressure", t, buffer);

      outputIt++;
    }

    if (iterations % options.outputStateFrequency == 0) {
      auto finish = std::chrono::steady_clock::now();

      std::cout << "Time " << t << " of " << options.timeTotal
                << std::setprecision(2)
                << " (" << std::chrono::duration_cast<std::chrono::milliseconds>(finish - itStart).count() / 1000.0
                << "s)"
                << " max|u| = " << solver.MaxVelocityMagnitude()
                << " div* = " << solver.PredictedMaxDivergence()
                << " div = " << solver.MaxDivergence()
                << " weak_div* = " << solver.PredictedWeakDivergence()
                << " weak_div = " << solver.MaxWeakDivergence()
                << " rel_div = " << solver.RelativeDivergenceL2()
                << " wall_normal = " << solver.MaxWallNormalVelocity()
                << " wall_slip = " << solver.MaxWallTangentialVelocity()
                << " max|p| = " << solver.MaxPressure()
                << " mom its = " << solver.LastMomentumIterations()
                << " p its = " << solver.LastPressureIterations()
                << std::setprecision(6) << std::endl;
    }

    iterations++;
  }

  {
    char buffer[256];

    std::snprintf(buffer, sizeof(buffer), "%sit_final.vtk", outputDirectory.c_str());

    WriteBinaryCellVtkFlow(mesh, solver.VelocityX(), solver.VelocityY(),
        solver.PressureCellAverages(), "Incompressible DG P1 velocity, P2 pressure final", options.timeTotal, buffer);
  }

  double minUx = 0;
  double maxUx = 0;
  double minUy = 0;
  double maxUy = 0;

  {
    bool first = true;

    for (const auto& cellValues : solver.VelocityX()) {
      for (double value : cellValues) {
        if (first) {
          minUx = maxUx = value;
          first = false;
        }

        minUx = std::min(minUx, value);
        maxUx = std::max(maxUx, value);
      }
    }

    first = true;

    for (const auto& cellValues : solver.VelocityY()) {
      for (double value : cellValues) {
        if (first) {
          minUy = maxUy = value;
          first = false;
        }

        minUy = std::min(minUy, value);
        maxUy = std::max(maxUy, value);
      }
    }
  }

  std::cout << "Final: max|u| = " << solver.MaxVelocityMagnitude()
            << ", max|div u| = " << solver.MaxDivergence()
            << ", max|div_weak u| = " << solver.MaxWeakDivergence()
            << ", rel_div = " << solver.RelativeDivergenceL2()
            << ", wall_normal = " << solver.MaxWallNormalVelocity()
            << ", wall_slip = " << solver.MaxWallTangentialVelocity()
            << ", max|p| = " << solver.MaxPressure() << std::endl;

  std::cout << "Velocity range: ux in [" << minUx << ", " << maxUx
            << "], uy in [" << minUy << ", " << maxUy << "]" << std::endl;

  solver.Destroy();
  PetscFinalize();

  return 0;
}
