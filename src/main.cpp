#include <chrono>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <petscksp.h>
#include "mesh.hpp"
#include "io.hpp"
#include "solver.hpp"

// Возвращает имя файла без каталога и расширения: "path/mesh-2d-fine.msh" -> "mesh-2d-fine".
static std::string MeshNameWithoutExtension(const char* meshFilename) {
  std::string name(meshFilename);

  size_t slash = name.find_last_of('/');
  if (slash != std::string::npos)
    name = name.substr(slash + 1);

  size_t dot = name.find_last_of('.');
  if (dot != std::string::npos)
    name = name.substr(0, dot);

  return name;
}

// Гарантирует завершающий слэш: "vtk" -> "vtk/".
static std::string EnsureTrailingSlash(std::string directory) {
  if (directory.empty() || directory.back() != '/')
    directory += '/';

  return directory;
}

int main(int argc, char* argv[]) {
  // Отключаем gl-плагин hwloc, который виснет на X11 внутри PetscInitialize.
  // overwrite=0: если пользователь сам задал HWLOC_COMPONENTS — не трогаем.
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

  double timeTotal = 1.0;
  double tau = 1e-3;
  int outputDataFrequency = 10;
  int outputStateFrequency = 10;

  Solver solver(mesh);

  solver.ApplyInitialConditions();

  if (argc > 2)
    tau = std::atof(argv[2]);

  if (argc > 3)
    timeTotal = std::atof(argv[3]);

  if (argc > 4)
    solver.advectionEnabled = (std::atoi(argv[4]) != 0);

  if (argc > 5)
    solver.diffusionCoefficient = std::atof(argv[5]);

  if (argc > 6)
    solver.penaltyCoefficient = std::atof(argv[6]);

  if (argc > 7)
    solver.upwindCoefficient = std::atof(argv[7]);

  if (argc > 8)
    solver.dirichletValue = std::atof(argv[8]);

  // Каталог для записи результатов.
  // 9-й аргумент задаёт его вручную; иначе — подкаталог по имени файла сетки:
  // mesh-2d-fine.msh -> vtk/mesh-2d-fine/.
  std::string outputDirectory = (argc > 9) ? argv[9] : "vtk/" + MeshNameWithoutExtension(meshFilename) + "/";

  outputDirectory = EnsureTrailingSlash(outputDirectory);

  std::filesystem::create_directories(outputDirectory);

  std::cout << "Writing output to '" << outputDirectory << "'" << std::endl;

  itStart = std::chrono::steady_clock::now();

  int iterations = 0;
  int outputIt = 0;

  for (double t = 0; t < timeTotal; t += tau) {
    solver.MakeStep(tau, t);

    for (Cell& cell : mesh.Cells()) {
      for (int k = 0; k < 3; k++)
        cell.uPrev[k] = cell.u[k];
    }

    if (iterations % outputDataFrequency == 0) {
      char buffer[256];

      std::snprintf(buffer, sizeof(buffer), "%sit_%05d.vtk", outputDirectory.c_str(), outputIt);

      WriteBinaryCellVtk(mesh, "DG P1 solver", t, buffer);

      outputIt++;
    }

    if (iterations % outputStateFrequency == 0) {
      auto finish = std::chrono::steady_clock::now();

      std::cout << "Time " << t << " of " << timeTotal
                << std::setprecision(2)
                << " (" << std::chrono::duration_cast<std::chrono::milliseconds>(finish - itStart).count() / 1000.0
                << "s)" << std::setprecision(6) << std::endl;

      itStart = finish;
    }

    iterations++;
  }

  WriteBinaryCellVtk(mesh, "DG P1 final", timeTotal,
      (outputDirectory + "it_final.vtk").c_str());

  const JumpStats jumpStats = ComputeJumpStats(mesh, solver.dirichletValue);

  std::cout << "Solution discontinuity: max jump = " << jumpStats.maxJump
            << ", L2 = " << jumpStats.l2Jump
            << ", relative = " << jumpStats.relativeJump * 100.0 << "%"
            << " (max |u| = " << jumpStats.maxAbsU << ")" << std::endl;

  std::cout << "Dirichlet BC residual (max |u - g|): "
            << jumpStats.dirichletResidual << std::endl;

  PetscFinalize();

  return 0;
}

