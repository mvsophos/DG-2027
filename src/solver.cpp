#include <chrono>
#include <cmath>
#include <iostream>
#include <unordered_set>
#include <petscksp.h>
#include "solver.hpp"

Vector Solver::Velocity(const Vector& pos, double t) const {
  return Vector(1.0, 0.0);
}

void Solver::ApplyInitialConditions() {
  for (Cell& cell : mesh.Cells()) {
    for (int k = 0; k < 3; k++) {
      cell.u[k] = 0;
      cell.uPrev[k] = 0;
    }
  }
}

void Solver::BuildSystem(Mat& mat, Vec& rhs, double tau, double t) {
  constexpr int dofsPerCell = 3;

#pragma omp parallel for
  for (size_t cellNum = 0; cellNum < mesh.Cells().size(); cellNum++) {
    Cell& cell = mesh.Cells().at(cellNum);

    PetscInt rows[dofsPerCell];
    PetscInt ownCols[dofsPerCell];

    for (int k = 0; k < dofsPerCell; k++) {
      rows[k] = cell.id * dofsPerCell + k;
      ownCols[k] = rows[k];
    }

    // Массовая часть: (1/tau) * Integral( Phi_i Phi_j ).
    for (int i = 0; i < dofsPerCell; i++) {
      for (int j = 0; j < dofsPerCell; j++) {
        double mass = cell.Integrate([&cell, i, j](const Vector& pos) {
          return cell.Phi(i, pos) * cell.Phi(j, pos);
        });

        MatSetValue(mat, rows[i], ownCols[j], mass / tau, ADD_VALUES);
      }
    }

    // Правая часть от предыдущего шага по времени: (1/tau) * M * uPrev.
    for (int i = 0; i < dofsPerCell; i++) {
      PetscScalar massPrev = 0;

      for (int j = 0; j < dofsPerCell; j++) {
        massPrev += cell.Integrate([&cell, i, j](const Vector& pos) {
          return cell.Phi(i, pos) * cell.Phi(j, pos);
        }) * cell.uPrev[j];
      }

      PetscScalar massRhs = massPrev / tau;

      VecSetValues(rhs, 1, &rows[i], &massRhs, ADD_VALUES);
    }

    // Объёмный член переноса в консервативной форме u_t + div(V u).
    // После ячеечного интегрирования по частям:
    //   Integral_K div(V u_h) Phi_i = -Integral_K u_h (V . grad Phi_i)
    //                                 + Integral_dK u_h (V . n) Phi_i dS.
    // Первое слагаемое собирается здесь, второе (граничное) заменяется
    // численным потоком Лакса-Фридрихса в блоке граней ниже. Поэтому при
    // div(V) != 0 никакой дополнительной диагональной поправки не нужно:
    // она появилась бы только при ИПЧ неконсервативной формы u_t + V.grad u.
    if (advectionEnabled) {
      for (int i = 0; i < dofsPerCell; i++) {
        for (int j = 0; j < dofsPerCell; j++) {
          double value = cell.Integrate([&cell, i, j, t, this](const Vector& pos) {
            Vector velocity = Velocity(pos, t);
            Vector gradient = cell.Grad(i);

            return cell.Phi(j, pos) * (velocity * gradient);
          });

          MatSetValue(mat, rows[i], ownCols[j], -value, ADD_VALUES);
        }
      }
    }

    // Объёмная диффузия: kappa * Integral( grad(Phi_i) . grad(Phi_j) ).
    for (int i = 0; i < dofsPerCell; i++) {
      for (int j = 0; j < dofsPerCell; j++) {
        double value = diffusionCoefficient *
            (cell.Grad(i) * cell.Grad(j)) * cell.area;

        MatSetValue(mat, rows[i], ownCols[j], value, ADD_VALUES);
      }
    }

    // Граничные члены: численные потоки на гранях ячейки.
    for (int edgeIndex = 0; edgeIndex < cell.neighboursCount; edgeIndex++) {
      Edge* edge = cell.edges[edgeIndex];

      const Vector& outwardNormal = cell.normals[edgeIndex];

      bool dirichletFace = edge->HasTag(mesh, "Dirichlet");
      bool neumannFace = edge->HasTag(mesh, "Neumann");

      Cell* neighbor = (edge->cells[0] == &cell) ? edge->cells[1] : edge->cells[0];

      // Узлы квадратуры Симпсона на ребре.
      const Vector& a = edge->points[0]->pos;
      const Vector& b = edge->points[1]->pos;
      Vector mid = 0.5 * (a + b);

      const Vector simpsonNodes[3] = { a, mid, b };
      const double simpsonWeights[3] = { 1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0 };

      double phiOwn[3][3];
      double phiOther[3][3];
      double integralOwn[3];
      double integralOther[3];

      for (int i = 0; i < dofsPerCell; i++) {
        integralOwn[i] = 0;
        integralOther[i] = 0;

        for (int node = 0; node < 3; node++) {
          phiOwn[node][i] = cell.Phi(i, simpsonNodes[node]);

          if (neighbor) {
            phiOther[node][i] = neighbor->Phi(i, simpsonNodes[node]);
          }

          integralOwn[i] += simpsonWeights[node] * phiOwn[node][i] * edge->length;

          if (neighbor) {
            integralOther[i] += simpsonWeights[node] * phiOther[node][i] * edge->length;
          }
        }
      }

      for (int i = 0; i < dofsPerCell; i++) {
        for (int j = 0; j < dofsPerCell; j++) {
          double ssOwn = 0;
          double ssOwnOther = 0;

          for (int node = 0; node < 3; node++) {
            ssOwn += simpsonWeights[node] * phiOwn[node][i] * phiOwn[node][j] * edge->length;
            ssOwnOther += simpsonWeights[node] * phiOwn[node][i] * phiOther[node][j] * edge->length;
          }

          if (dirichletFace) {
            double penalty = penaltyCoefficient * diffusionCoefficient *
                edge->length / (2.0 * cell.area);

            double characteristicValue = diffusionCoefficient * (cell.Grad(i) * outwardNormal) * edge->length +
                                         penalty * integralOwn[i];

            if (j == 0) {
              // Слабое задание Дирихле (метод Ницше): g-часть уходит в правую часть.
              PetscScalar dirichletRhs = dirichletValue * characteristicValue;

              VecSetValues(rhs, 1, &rows[i], &dirichletRhs, ADD_VALUES);

              // Адвекция на Дирихле-грани: inflow задается значением dirichletValue.
              if (advectionEnabled) {
                double normalVelocity = Velocity(edge->center, t) * outwardNormal;

                if (normalVelocity < 0) {
                  PetscScalar inflowRhs =
                      -dirichletValue * normalVelocity * integralOwn[i];

                  VecSetValues(rhs, 1, &rows[i], &inflowRhs, ADD_VALUES);
                }
              }
            }

            double value = -diffusionCoefficient * (cell.Grad(j) * outwardNormal) * integralOwn[i] +
                           diffusionCoefficient * (cell.Grad(i) * outwardNormal) * integralOwn[j] +
                           penalty * ssOwn;

            if (advectionEnabled) {
              double normalVelocity = Velocity(edge->center, t) * outwardNormal;

              if (normalVelocity >= 0)
                value += normalVelocity * ssOwn;
            }

            MatSetValue(mat, rows[i], ownCols[j], value, ADD_VALUES);

          } else if (neumannFace) {
            if (advectionEnabled) {
              double normalVelocity = Velocity(edge->center, t) * outwardNormal;

              MatSetValue(mat, rows[i], ownCols[j], normalVelocity * ssOwn, ADD_VALUES);
            }

          } else if (neighbor) {
            // Внутренняя грань.
            PetscInt neighborCols[dofsPerCell];

            for (int k = 0; k < dofsPerCell; k++)
              neighborCols[k] = neighbor->id * dofsPerCell + k;

            double penalty = penaltyCoefficient * diffusionCoefficient *
                edge->length / 4.0 *
                (1.0 / cell.area + 1.0 / neighbor->area);

            double dOwnN[dofsPerCell];
            double dOtherN[dofsPerCell];

            for (int k = 0; k < dofsPerCell; k++) {
              dOwnN[k] = cell.Grad(k) * outwardNormal;
              dOtherN[k] = neighbor->Grad(k) * outwardNormal;
            }

            double ownValue = -0.5 * diffusionCoefficient * dOwnN[j] * integralOwn[i] -
                              0.5 * diffusionCoefficient * dOwnN[i] * integralOwn[j] +
                              penalty * ssOwn;

            double otherValue = -0.5 * diffusionCoefficient * dOtherN[j] * integralOwn[i] +
                                0.5 * diffusionCoefficient * dOwnN[i] * integralOther[j] -
                                penalty * ssOwnOther;

            // Поток Лакса-Фридрихса для адвекции.
            if (advectionEnabled) {
              double normalVelocity = Velocity(edge->center, t) * outwardNormal;
              double alpha = upwindCoefficient * std::fabs(normalVelocity);

              ownValue += 0.5 * (normalVelocity + alpha) * ssOwn;
              otherValue += 0.5 * (normalVelocity - alpha) * ssOwnOther;
            }

            MatSetValue(mat, rows[i], ownCols[j], ownValue, ADD_VALUES);
            MatSetValue(mat, rows[i], neighborCols[j], otherValue, ADD_VALUES);
          }
        }
      }
    }
  }

  MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY);

  VecAssemblyBegin(rhs);
  VecAssemblyEnd(rhs);
}

void Solver::MakeStep(double tau, double t) {
  Mat mat;
  Vec rhs;
  Vec x;
  KSP ksp;
  PC pc;

  size_t maxNonzeros = 0;

  for (Cell& cell : mesh.Cells()) {
    std::unordered_set<Cell*> distinctCells { &cell };

    for (int k = 0; k < cell.neighboursCount; k++) {
      if (cell.cells[k])
        distinctCells.insert(cell.cells[k]);
    }

    maxNonzeros = std::max(maxNonzeros, 3 * distinctCells.size());
  }

  size_t dofsCount = mesh.Cells().size() * 3;

  MatCreateSeqAIJ(PETSC_COMM_SELF, dofsCount, dofsCount, maxNonzeros, NULL, &mat);
  VecCreateSeq(PETSC_COMM_SELF, dofsCount, &rhs);

  PetscInt its = 0;

  auto matrixBegin = std::chrono::steady_clock::now();

  BuildSystem(mat, rhs, tau, t);

  auto matrixEnd = std::chrono::steady_clock::now();

  std::cout << "Matrix build time: "
            << std::chrono::duration_cast<std::chrono::milliseconds>(matrixEnd - matrixBegin).count() / 1000.0
            << " sec" << std::endl;

  VecCreateSeq(PETSC_COMM_SELF, dofsCount, &x);

  KSPCreate(PETSC_COMM_SELF, &ksp);

  KSPSetOperators(ksp, mat, mat);
  KSPSetType(ksp, KSPBCGS);

  KSPGetPC(ksp, &pc);
  PCSetType(pc, PCILU);
  PCFactorSetLevels(pc, 1);

  KSPSetTolerances(ksp, 1e-10, 1e-50, 1e5, 1e4);

  auto solutionBegin = std::chrono::steady_clock::now();

  KSPSolve(ksp, rhs, x);

  auto solutionEnd = std::chrono::steady_clock::now();

  std::cout << "System solution time: "
            << std::chrono::duration_cast<std::chrono::milliseconds>(solutionEnd - solutionBegin).count() / 1000.0
            << " sec" << std::endl;

  Vec r;
  VecCreateSeq(PETSC_COMM_SELF, dofsCount, &r);

  MatMult(mat, x, r);

  PetscReal norm = 0;
  VecAXPY(r, -1.0, rhs);
  VecNorm(r, NORM_2, &norm);
  VecDestroy(&r);

  KSPGetIterationNumber(ksp, &its);

  KSPConvergedReason reason;
  KSPGetConvergedReason(ksp, &reason);

  std::cout << "System Its = " << its << " Norm = "
            << std::scientific << norm << std::fixed << std::endl;

  std::cout << "Converged Reason: " << reason << std::endl;

  if (reason < 0) {
    std::cout << "Solver diverged!" << std::endl;
    std::exit(1);
  }

  for (Cell& cell : mesh.Cells()) {
    for (int k = 0; k < 3; k++) {
      PetscInt index = cell.id * 3 + k;
      PetscScalar value;

      VecGetValues(x, 1, &index, &value);

      cell.u[k] = value;
    }
  }

  KSPDestroy(&ksp);
  VecDestroy(&rhs);
  VecDestroy(&x);

  MatDestroy(&mat);
}

JumpStats ComputeJumpStats(const Mesh& mesh, double dirichletValue) {
  JumpStats stats;

  double l2JumpSquared = 0;

  // След решения ячейки на грани: u_h(x) = sum_k u_k * Phi_k(x).
  auto cellValue = [](const Cell& cell, const Vector& pos) {
    double value = 0;

    for (int k = 0; k < 3; k++)
      value += cell.u[k] * cell.Phi(k, pos);

    return value;
  };

  // Масштаб решения: max |u_k| по всем степеням свободы. Для P1-базиса
  // Phi_k равен 1 в вершине k ячейки и 0 в двух других, так что u_k -
  // это значение в вершинах ячеек.
  for (const Cell& cell : mesh.Cells()) {
    for (int k = 0; k < 3; k++)
      stats.maxAbsU = std::max(stats.maxAbsU, std::fabs(cell.u[k]));
  }

  for (const Edge& edge : mesh.Edges()) {
    const Vector& a = edge.points[0]->pos;
    const Vector& b = edge.points[1]->pos;
    Vector mid = 0.5 * (a + b);

    // У граничных кромок ячейка лежит в cells[0], cells[1] == nullptr.
    const Cell* own = edge.cells[0];
    const Cell* other = edge.cells[1];

    if (own != nullptr && other != nullptr) {
      // Внутренняя грань: разность следов двух ячеек.
      const double jumpA = cellValue(*own, a) - cellValue(*other, a);
      const double jumpM = cellValue(*own, mid) - cellValue(*other, mid);
      const double jumpB = cellValue(*own, b) - cellValue(*other, b);

      stats.maxJump = std::max(stats.maxJump, std::fabs(jumpA));
      stats.maxJump = std::max(stats.maxJump, std::fabs(jumpB));

      // L2-норма скачков: квадратура Симпсона по грани.
      l2JumpSquared += edge.length / 6.0 *
          (jumpA * jumpA + 4.0 * jumpM * jumpM + jumpB * jumpB);

    } else if (own != nullptr && edge.HasTag(mesh, "Dirichlet")) {
      // Невязка слабого ГУ: |u - g| на концах грани.
      const double gA = cellValue(*own, a) - dirichletValue;
      const double gB = cellValue(*own, b) - dirichletValue;

      stats.dirichletResidual = std::max(stats.dirichletResidual, std::fabs(gA));
      stats.dirichletResidual = std::max(stats.dirichletResidual, std::fabs(gB));
    }
  }

  stats.l2Jump = std::sqrt(l2JumpSquared);
  stats.relativeJump = (stats.maxAbsU > 0) ? stats.maxJump / stats.maxAbsU : 0.0;

  return stats;
}

