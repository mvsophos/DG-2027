#include <algorithm>
#include <cmath>
#include <iostream>
#include <unordered_set>
#include <petscksp.h>
#include "ns_solver.hpp"

namespace {

constexpr int kDofsPerCell = 3;
constexpr int kPressureDofsPerCell = 6;

// Узлы и веса квадратуры Симпсона на ребре.
const double kSimpsonWeights[3] = { 1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0 };

// 4-точечная квадратура Гаусса-Лежандра на [-1, 1] (точна до 7-й степени).
// Нужна для граневых членов P2-давления: произведение следов P2*P2 имеет
// степень 4 вдоль ребра, квадратуры Симпсона (3-я степень) недостаточно.
const double kGaussNodes[4] = {
  -0.8611363115940526, -0.3399810435848563,
   0.3399810435848563,  0.8611363115940526
};

const double kGaussWeights[4] = {
  0.3478548451374538, 0.6521451548625461,
  0.6521451548625461, 0.3478548451374538
};

// Базис P2 на треугольнике: 3 вершины + 3 середины рёбер.
// lambda_k = cell.Phi(k, pos) — обычные P1-функции, поэтому отдельная
// геометрия не нужна.
double P2Phi(int index, const Cell& cell, const Vector& pos) {
  const double l0 = cell.Phi(0, pos);
  const double l1 = cell.Phi(1, pos);
  const double l2 = cell.Phi(2, pos);

  switch (index) {
    case 0: return l0 * (2.0 * l0 - 1.0);
    case 1: return l1 * (2.0 * l1 - 1.0);
    case 2: return l2 * (2.0 * l2 - 1.0);
    case 3: return 4.0 * l0 * l1;
    case 4: return 4.0 * l1 * l2;
    default: return 4.0 * l2 * l0;
  }
}

Vector P2Grad(int index, const Cell& cell, const Vector& pos) {
  const double l0 = cell.Phi(0, pos);
  const double l1 = cell.Phi(1, pos);
  const double l2 = cell.Phi(2, pos);

  const Vector g0 = cell.Grad(0);
  const Vector g1 = cell.Grad(1);
  const Vector g2 = cell.Grad(2);

  switch (index) {
    case 0: return (4.0 * l0 - 1.0) * g0;
    case 1: return (4.0 * l1 - 1.0) * g1;
    case 2: return (4.0 * l2 - 1.0) * g2;
    case 3: return 4.0 * (l0 * g1 + l1 * g0);
    case 4: return 4.0 * (l1 * g2 + l2 * g1);
    default: return 4.0 * (l2 * g0 + l0 * g2);
  }
}

// Квадратура по ячейке, точная для многочленов 2-й степени:
// середины трёх рёбер, вес area/3.
template<typename Function>
double IntegrateCellDegree2(const Cell& cell, Function function) {
  const Vector m01 = 0.5 * (cell.points[0]->pos + cell.points[1]->pos);
  const Vector m12 = 0.5 * (cell.points[1]->pos + cell.points[2]->pos);
  const Vector m20 = 0.5 * (cell.points[2]->pos + cell.points[0]->pos);

  return cell.area / 3.0 * (function(m01) + function(m12) + function(m20));
}

// Среднее по ячейке значение P2-давления: вершинные функции интегрируются
// в ноль, каждая рёберная — в area/3. Поэтому среднее равно среднему трёх
// рёберных коэффициентов.
double P2CellAverage(const std::array<double, 6>& values) {
  return (values[3] + values[4] + values[5]) / 3.0;
}

// Оценка числа ненулевых на строку: dofsPerCell * (своя ячейка + соседи).
size_t EstimateNonzerosPerRow(const Mesh& mesh, int dofsPerCell) {
  size_t maxNonzeros = 0;

  for (const Cell& cell : mesh.Cells()) {
    std::unordered_set<const Cell*> distinctCells { &cell };

    for (int k = 0; k < cell.neighboursCount; k++) {
      if (cell.cells[k] != nullptr)
        distinctCells.insert(cell.cells[k]);
    }

    maxNonzeros = std::max(maxNonzeros,
        static_cast<size_t>(dofsPerCell) * distinctCells.size());
  }

  return maxNonzeros;
}

void ConfigureKsp(KSP ksp, Mat mat, int iluLevels) {
  PC pc;

  KSPSetOperators(ksp, mat, mat);
  KSPSetType(ksp, KSPBCGS);

  KSPGetPC(ksp, &pc);
  PCSetType(pc, PCILU);
  PCFactorSetLevels(pc, iluLevels);

  KSPSetTolerances(ksp, 1e-10, 1e-50, 1e5, 1e4);
}

}  // namespace

BoundaryType BoundaryConditions::Classify(const Mesh& mesh, const Edge& edge) const {
  // Явные имена имеют приоритет; старые имена сеток поддерживаются как
  // синонимы, чтобы существующие .msh работали без перегенерации.
  if (edge.HasTag(mesh, inletTag) || edge.HasTag(mesh, "Inlet"))
    return BoundaryType::Inlet;

  if (edge.HasTag(mesh, outletTag) || edge.HasTag(mesh, "Outlet"))
    return BoundaryType::Outlet;

  if (edge.HasTag(mesh, wallTag) || edge.HasTag(mesh, "Wall"))
    return BoundaryType::Wall;

  // Неизвестный тег на границе трактуем как стенку - это безопасный
  // вариант: не даёт течению «просочиться» через неописанную границу.
  return BoundaryType::Wall;
}

NavierStokesSolver::NavierStokesSolver(Mesh& mesh, const NsOptions& options,
    const BoundaryConditions& boundaryConditions) :
  mesh(mesh),
  options(options),
  boundaryConditions(boundaryConditions) {
  const size_t cellsCount = mesh.Cells().size();

  ux.resize(cellsCount);
  uy.resize(cellsCount);
  uxPrev.resize(cellsCount);
  uyPrev.resize(cellsCount);
  pressure.resize(cellsCount);

  ApplyInitialConditions();
  BuildPressureSystem();
}

NavierStokesSolver::~NavierStokesSolver() {
  Destroy();
}

void NavierStokesSolver::Destroy() {
  if (pressureKsp != nullptr)
    KSPDestroy(&pressureKsp);

  if (pressureMatrix != nullptr)
    MatDestroy(&pressureMatrix);

  if (pressureRhs != nullptr)
    VecDestroy(&pressureRhs);

  if (pressureSolution != nullptr)
    VecDestroy(&pressureSolution);
}

void NavierStokesSolver::ApplyInitialConditions() {
  for (size_t cellId = 0; cellId < mesh.Cells().size(); cellId++) {
    for (int k = 0; k < kDofsPerCell; k++) {
      ux[cellId][k] = 0;
      uy[cellId][k] = 0;
      uxPrev[cellId][k] = 0;
      uyPrev[cellId][k] = 0;
    }

    for (int k = 0; k < kPressureDofsPerCell; k++)
      pressure[cellId][k] = 0;
  }
}

Vector NavierStokesSolver::PreviousVelocityAt(const Cell& cell,
    const Vector& pos) const {
  double x = 0;
  double y = 0;

  for (int k = 0; k < kDofsPerCell; k++) {
    const double phi = cell.Phi(k, pos);

    x += uxPrev[cell.id][k] * phi;
    y += uyPrev[cell.id][k] * phi;
  }

  return Vector(x, y);
}

Vector NavierStokesSolver::CurrentVelocityAt(const Cell& cell,
    const Vector& pos) const {
  double x = 0;
  double y = 0;

  for (int k = 0; k < kDofsPerCell; k++) {
    const double phi = cell.Phi(k, pos);

    x += ux[cell.id][k] * phi;
    y += uy[cell.id][k] * phi;
  }

  return Vector(x, y);
}

void NavierStokesSolver::BuildMomentumMatrix(Mat mat) {
  const double nu = options.viscosity;

#pragma omp parallel for
  for (size_t cellNum = 0; cellNum < mesh.Cells().size(); cellNum++) {
    Cell& cell = mesh.Cells().at(cellNum);

    PetscInt rows[kDofsPerCell];
    PetscInt ownCols[kDofsPerCell];

    for (int k = 0; k < kDofsPerCell; k++) {
      rows[k] = static_cast<PetscInt>(cell.id * kDofsPerCell + k);
      ownCols[k] = rows[k];
    }

    // Масса: (1/tau) * Integral( Phi_i Phi_j ).
    for (int i = 0; i < kDofsPerCell; i++) {
      for (int j = 0; j < kDofsPerCell; j++) {
        double mass = cell.Integrate([&cell, i, j](const Vector& pos) {
          return cell.Phi(i, pos) * cell.Phi(j, pos);
        });

        MatSetValue(mat, rows[i], ownCols[j], mass / options.tau, ADD_VALUES);
      }
    }

    // Объёмная адвекция: - Integral( Phi_j (u_prev . grad Phi_i) ).
    for (int i = 0; i < kDofsPerCell; i++) {
      for (int j = 0; j < kDofsPerCell; j++) {
        double value = cell.Integrate([&cell, i, j, this](const Vector& pos) {
          Vector velocity = PreviousVelocityAt(cell, pos);
          Vector gradient = cell.Grad(i);

          return cell.Phi(j, pos) * (velocity * gradient);
        });

        MatSetValue(mat, rows[i], ownCols[j], -value, ADD_VALUES);
      }
    }

    // Объёмная вязкость: nu * Integral( grad Phi_i . grad Phi_j ).
    for (int i = 0; i < kDofsPerCell; i++) {
      for (int j = 0; j < kDofsPerCell; j++) {
        double value = nu * (cell.Grad(i) * cell.Grad(j)) * cell.area;

        MatSetValue(mat, rows[i], ownCols[j], value, ADD_VALUES);
      }
    }

    // Граневые члены.
    for (int edgeIndex = 0; edgeIndex < cell.neighboursCount; edgeIndex++) {
      Edge* edge = cell.edges[edgeIndex];

      const Vector& outwardNormal = cell.normals[edgeIndex];

      Cell* neighbor = (edge->cells[0] == &cell) ? edge->cells[1] : edge->cells[0];

      const Vector& a = edge->points[0]->pos;
      const Vector& b = edge->points[1]->pos;
      Vector mid = 0.5 * (a + b);

      const Vector simpsonNodes[3] = { a, mid, b };

      double phiOwn[3][kDofsPerCell];
      double phiOther[3][kDofsPerCell];
      double integralOwn[kDofsPerCell];
      double integralOther[kDofsPerCell];

      for (int i = 0; i < kDofsPerCell; i++) {
        integralOwn[i] = 0;
        integralOther[i] = 0;

        for (int node = 0; node < 3; node++) {
          phiOwn[node][i] = cell.Phi(i, simpsonNodes[node]);

          if (neighbor != nullptr)
            phiOther[node][i] = neighbor->Phi(i, simpsonNodes[node]);

          integralOwn[i] += kSimpsonWeights[node] * phiOwn[node][i] * edge->length;

          if (neighbor != nullptr) {
            integralOther[i] += kSimpsonWeights[node] * phiOther[node][i] * edge->length;
          }
        }
      }

      const Vector ownVelocity = PreviousVelocityAt(cell, edge->center);

      double lambda = ownVelocity * outwardNormal;

      if (neighbor != nullptr) {
        const Vector otherVelocity = PreviousVelocityAt(*neighbor, edge->center);

        lambda = 0.5 * (ownVelocity + otherVelocity) * outwardNormal;
      } else {
        const BoundaryType boundaryType = boundaryConditions.Classify(mesh, *edge);

        if (boundaryType == BoundaryType::Wall)
          lambda = 0.0;
        else if (boundaryType == BoundaryType::Inlet)
          lambda = boundaryConditions.inletVelocity * outwardNormal;
      }

      const double alpha = options.upwind * std::fabs(lambda);

      for (int i = 0; i < kDofsPerCell; i++) {
        for (int j = 0; j < kDofsPerCell; j++) {
          double ssOwn = 0;
          double ssOwnOther = 0;

          for (int node = 0; node < 3; node++) {
            ssOwn += kSimpsonWeights[node] * phiOwn[node][i] * phiOwn[node][j] * edge->length;

            if (neighbor != nullptr) {
              ssOwnOther += kSimpsonWeights[node] * phiOwn[node][i] * phiOther[node][j] * edge->length;
            }
          }

          if (neighbor != nullptr) {
            // Внутренняя грань: SIPG для вязкости + поток Лакса-Фридрихса.
            double dOwnN[kDofsPerCell];
            double dOtherN[kDofsPerCell];

            for (int k = 0; k < kDofsPerCell; k++) {
              dOwnN[k] = cell.Grad(k) * outwardNormal;
              dOtherN[k] = neighbor->Grad(k) * outwardNormal;
            }

            const double penalty = options.penalty * nu * edge->length / 4.0 *
                (1.0 / cell.area + 1.0 / neighbor->area);

            double ownValue = -0.5 * nu * dOwnN[j] * integralOwn[i] -
                              0.5 * nu * dOwnN[i] * integralOwn[j] +
                              penalty * ssOwn;

            double otherValue = -0.5 * nu * dOtherN[j] * integralOwn[i] +
                                0.5 * nu * dOwnN[i] * integralOther[j] -
                                penalty * ssOwnOther;

            ownValue += 0.5 * (lambda + alpha) * ssOwn;
            otherValue += 0.5 * (lambda - alpha) * ssOwnOther;

            MatSetValue(mat, rows[i], ownCols[j], ownValue, ADD_VALUES);
            MatSetValue(mat, rows[i],
                static_cast<PetscInt>(neighbor->id * kDofsPerCell + j),
                otherValue, ADD_VALUES);

            continue;
          }

          const BoundaryType boundaryType = boundaryConditions.Classify(mesh, *edge);

          if (boundaryType == BoundaryType::Outlet) {
            if (lambda >= 0)
              MatSetValue(mat, rows[i], ownCols[j], lambda * ssOwn, ADD_VALUES);

            continue;
          }

          // Стенка или вход: слабое Дирихле u = 0 / u = u_in.
          const double penalty = options.penalty * nu * edge->length / (2.0 * cell.area);

          double value = -nu * (cell.Grad(j) * outwardNormal) * integralOwn[i] -
                         nu * (cell.Grad(i) * outwardNormal) * integralOwn[j] +
                         penalty * ssOwn;

          // На оттоке через границу берём внутренний след; на притоке
          // значение уходит в правую часть (см. BuildMomentumRhs).
          if (lambda >= 0)
            value += lambda * ssOwn;

          MatSetValue(mat, rows[i], ownCols[j], value, ADD_VALUES);
        }
      }
    }
  }

  MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY);
}

void NavierStokesSolver::BuildMomentumRhs(Vec rhs, int component) {
  const std::vector<std::array<double, 3>>& previous =
      (component == 0) ? uxPrev : uyPrev;

  const double bodyForceComponent =
      (component == 0) ? options.bodyForce.X() : options.bodyForce.Y();

  const double inletValue =
      (component == 0) ? boundaryConditions.inletVelocity.X()
                       : boundaryConditions.inletVelocity.Y();

  for (size_t cellNum = 0; cellNum < mesh.Cells().size(); cellNum++) {
    Cell& cell = mesh.Cells().at(cellNum);

    PetscInt rows[kDofsPerCell];

    for (int k = 0; k < kDofsPerCell; k++)
      rows[k] = static_cast<PetscInt>(cell.id * kDofsPerCell + k);

    // Масса с прошлого шага + объёмная сила.
    for (int i = 0; i < kDofsPerCell; i++) {
      PetscScalar massPrev = 0;

      for (int j = 0; j < kDofsPerCell; j++) {
        massPrev += cell.Integrate([&cell, i, j](const Vector& pos) {
          return cell.Phi(i, pos) * cell.Phi(j, pos);
        }) * previous[cell.id][j];
      }

      PetscScalar value = massPrev / options.tau + bodyForceComponent * cell.area / 3.0;

      VecSetValues(rhs, 1, &rows[i], &value, ADD_VALUES);
    }

    if (inletValue == 0.0)
      continue;

    // Слагаемые от заданной скорости на входе.
    for (int edgeIndex = 0; edgeIndex < cell.neighboursCount; edgeIndex++) {
      Edge* edge = cell.edges[edgeIndex];

      Cell* neighbor = (edge->cells[0] == &cell) ? edge->cells[1] : edge->cells[0];

      if (neighbor != nullptr)
        continue;

      if (boundaryConditions.Classify(mesh, *edge) != BoundaryType::Inlet)
        continue;

      const Vector& outwardNormal = cell.normals[edgeIndex];

      const Vector& a = edge->points[0]->pos;
      const Vector& b = edge->points[1]->pos;
      Vector mid = 0.5 * (a + b);

      const Vector simpsonNodes[3] = { a, mid, b };

      double integralOwn[kDofsPerCell];

      for (int i = 0; i < kDofsPerCell; i++) {
        integralOwn[i] = 0;

        for (int node = 0; node < 3; node++) {
          integralOwn[i] += kSimpsonWeights[node] *
              cell.Phi(i, simpsonNodes[node]) * edge->length;
        }
      }

      const double penalty = options.penalty * options.viscosity *
          edge->length / (2.0 * cell.area);

      const double lambda = boundaryConditions.inletVelocity * outwardNormal;

      // Вклад слабого Дирихле в правую часть.
      for (int i = 0; i < kDofsPerCell; i++) {
        const double characteristicValue =
            -options.viscosity * (cell.Grad(i) * outwardNormal) * edge->length +
            penalty * integralOwn[i];

        PetscScalar value = inletValue * characteristicValue;

        VecSetValues(rhs, 1, &rows[i], &value, ADD_VALUES);
      }

      // Приток: -g * lambda * Integral(Phi_i).
      if (lambda < 0) {
        for (int i = 0; i < kDofsPerCell; i++) {
          PetscScalar value = -inletValue * lambda * integralOwn[i];

          VecSetValues(rhs, 1, &rows[i], &value, ADD_VALUES);
        }
      }
    }
  }

  VecAssemblyBegin(rhs);
  VecAssemblyEnd(rhs);
}

void NavierStokesSolver::BuildPressureSystem() {
  const size_t dofsCount = mesh.Cells().size() * kPressureDofsPerCell;

  MatCreateSeqAIJ(PETSC_COMM_SELF, dofsCount, dofsCount,
      EstimateNonzerosPerRow(mesh, kPressureDofsPerCell), NULL, &pressureMatrix);

  bool hasOutlet = false;

  for (const Edge& edge : mesh.Edges()) {
    if (edge.cells[1] == nullptr &&
        boundaryConditions.Classify(mesh, edge) == BoundaryType::Outlet) {
      hasOutlet = true;
      break;
    }
  }

  pinPressure = !hasOutlet;

#pragma omp parallel for
  for (size_t cellNum = 0; cellNum < mesh.Cells().size(); cellNum++) {
    Cell& cell = mesh.Cells().at(cellNum);

    PetscInt rows[kPressureDofsPerCell];
    PetscInt ownCols[kPressureDofsPerCell];

    for (int k = 0; k < kPressureDofsPerCell; k++) {
      rows[k] = static_cast<PetscInt>(cell.id * kPressureDofsPerCell + k);
      ownCols[k] = rows[k];
    }

    // Объёмная часть SIPG: Integral_K grad(N_i) . grad(N_j).
    // Градиенты P2-базиса линейны, произведение — степень 2.
    for (int i = 0; i < kPressureDofsPerCell; i++) {
      for (int j = 0; j < kPressureDofsPerCell; j++) {
        const double value = IntegrateCellDegree2(cell,
            [&cell, i, j](const Vector& pos) {
              return P2Grad(i, cell, pos) * P2Grad(j, cell, pos);
            });

        MatSetValue(pressureMatrix, rows[i], ownCols[j], value, ADD_VALUES);
      }
    }

    for (int edgeIndex = 0; edgeIndex < cell.neighboursCount; edgeIndex++) {
      Edge* edge = cell.edges[edgeIndex];

      const Vector& outwardNormal = cell.normals[edgeIndex];

      Cell* neighbor = (edge->cells[0] == &cell) ? edge->cells[1] : edge->cells[0];

      // Квадратура Гаусса по ребру: собираем следы базиса, их нормальные
      // производные и интегралы, входящие в SIPG.
      double ssOwn[kPressureDofsPerCell][kPressureDofsPerCell] = {};
      double ssOwnOther[kPressureDofsPerCell][kPressureDofsPerCell] = {};

      // gOwn[i][j]      = Integral_e (grad N_j^own . n) N_i^own,
      // gOther[i][j]    = Integral_e (grad N_j^other . n) N_i^own,
      // gOwnOther[i][j] = Integral_e (grad N_i^own . n) N_j^other.
      double gOwn[kPressureDofsPerCell][kPressureDofsPerCell] = {};
      double gOther[kPressureDofsPerCell][kPressureDofsPerCell] = {};
      double gOwnOther[kPressureDofsPerCell][kPressureDofsPerCell] = {};

      const Vector& a = edge->points[0]->pos;
      const Vector& b = edge->points[1]->pos;
      const Vector mid = 0.5 * (a + b);
      const Vector half = 0.5 * (b - a);

      for (int q = 0; q < 4; q++) {
        const Vector pos = mid + kGaussNodes[q] * half;
        const double w = 0.5 * edge->length * kGaussWeights[q];

        double phiOwn[kPressureDofsPerCell];
        double phiOther[kPressureDofsPerCell];
        double dnOwn[kPressureDofsPerCell];
        double dnOther[kPressureDofsPerCell];

        for (int i = 0; i < kPressureDofsPerCell; i++) {
          phiOwn[i] = P2Phi(i, cell, pos);
          dnOwn[i] = P2Grad(i, cell, pos) * outwardNormal;

          if (neighbor != nullptr) {
            phiOther[i] = P2Phi(i, *neighbor, pos);
            dnOther[i] = P2Grad(i, *neighbor, pos) * outwardNormal;
          } else {
            phiOther[i] = 0;
            dnOther[i] = 0;
          }
        }

        for (int i = 0; i < kPressureDofsPerCell; i++) {
          for (int j = 0; j < kPressureDofsPerCell; j++) {
            ssOwn[i][j] += w * phiOwn[i] * phiOwn[j];

            if (neighbor != nullptr) {
              ssOwnOther[i][j] += w * phiOwn[i] * phiOther[j];
              gOwn[i][j] += w * dnOwn[j] * phiOwn[i];
              gOther[i][j] += w * dnOther[j] * phiOwn[i];
              gOwnOther[i][j] += w * dnOwn[i] * phiOther[j];
            }
          }
        }
      }

      for (int i = 0; i < kPressureDofsPerCell; i++) {
        for (int j = 0; j < kPressureDofsPerCell; j++) {
          if (neighbor != nullptr) {
            const double penalty = options.pressurePenalty *
                edge->length / 4.0 *
                (1.0 / cell.area + 1.0 / neighbor->area);

            const double ownValue = -0.5 * gOwn[i][j] - 0.5 * gOwn[j][i] +
                                    penalty * ssOwn[i][j];

            const double otherValue = -0.5 * gOther[i][j] +
                                      0.5 * gOwnOther[i][j] -
                                      penalty * ssOwnOther[i][j];

            MatSetValue(pressureMatrix, rows[i], ownCols[j], ownValue, ADD_VALUES);
            MatSetValue(pressureMatrix, rows[i],
                static_cast<PetscInt>(neighbor->id * kPressureDofsPerCell + j),
                otherValue, ADD_VALUES);

            continue;
          }

          if (boundaryConditions.Classify(mesh, *edge) != BoundaryType::Outlet)
            continue;

          // Выход: слабое Дирихле p = 0.
          const double penalty = options.pressurePenalty *
              edge->length / (2.0 * cell.area);

          const double value = -gOwn[i][j] - gOwn[j][i] + penalty * ssOwn[i][j];

          MatSetValue(pressureMatrix, rows[i], ownCols[j], value, ADD_VALUES);
        }
      }
    }
  }

  MatAssemblyBegin(pressureMatrix, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(pressureMatrix, MAT_FINAL_ASSEMBLY);

  if (pinPressure) {
    // Все границы непроницаемы: давление определено с точностью до
    // константы. Фиксируем одну степень свободы.
    pressurePinDof = 0;

    MatZeroRows(pressureMatrix, 1, &pressurePinDof, 1.0, NULL, NULL);
  }

  MatCreateVecs(pressureMatrix, &pressureRhs, &pressureSolution);

  KSPCreate(PETSC_COMM_SELF, &pressureKsp);
  ConfigureKsp(pressureKsp, pressureMatrix, 1);
}

double NavierStokesSolver::BoundaryNormalFlux(const Cell& cell, const Edge& edge,
    const Vector& outwardNormal, const Vector& pos) const {
  switch (boundaryConditions.Classify(mesh, edge)) {
    case BoundaryType::Wall:
      return 0.0;
    case BoundaryType::Inlet:
      return boundaryConditions.inletVelocity * outwardNormal;
    case BoundaryType::Outlet:
    default:
      return CurrentVelocityAt(cell, pos) * outwardNormal;
  }
}

double NavierStokesSolver::WeakDivergenceResidual(const Cell& cell, int k) const {
  // Объёмная часть: Integral_K u . grad(Phi_k).
  const double volume = cell.Integrate([&cell, k, this](const Vector& pos) {
    return CurrentVelocityAt(cell, pos) * cell.Grad(k);
  });

  // Граневая часть: Integral_dK (u . n) Phi_k. На внутренних гранях
  // берём центральный поток, на граничных — поток из ГУ.
  double edgeIntegral = 0;

  for (int edgeIndex = 0; edgeIndex < cell.neighboursCount; edgeIndex++) {
    Edge* edge = cell.edges[edgeIndex];

    const Vector& outwardNormal = cell.normals[edgeIndex];

    Cell* neighbor = (edge->cells[0] == &cell) ? edge->cells[1] : edge->cells[0];

    const Vector& a = edge->points[0]->pos;
    const Vector& b = edge->points[1]->pos;
    const Vector mid = 0.5 * (a + b);

    const Vector simpsonNodes[3] = { a, mid, b };

    for (int node = 0; node < 3; node++) {
      const Vector& pos = simpsonNodes[node];

      double flux = 0;

      if (neighbor != nullptr) {
        const double ownFlux = CurrentVelocityAt(cell, pos) * outwardNormal;
        const double otherFlux = CurrentVelocityAt(*neighbor, pos) * outwardNormal;

        flux = 0.5 * (ownFlux + otherFlux);
      } else {
        flux = BoundaryNormalFlux(cell, *edge, outwardNormal, pos);
      }

      edgeIntegral += kSimpsonWeights[node] * flux *
          cell.Phi(k, pos) * edge->length;
    }
  }

  return edgeIntegral - volume;
}

double NavierStokesSolver::WeakDivergenceResidualP2(const Cell& cell, int k) const {
  // Объёмная часть: Integral_K u . grad(q_k), q_k — P2-функция.
  const double volume = IntegrateCellDegree2(cell,
      [&cell, k, this](const Vector& pos) {
        return CurrentVelocityAt(cell, pos) * P2Grad(k, cell, pos);
      });

  // Граневая часть: след q_k квадратичен, поток u.n линеен, произведение —
  // степень 3; квадратуры Симпсона достаточно.
  double edgeIntegral = 0;

  for (int edgeIndex = 0; edgeIndex < cell.neighboursCount; edgeIndex++) {
    Edge* edge = cell.edges[edgeIndex];

    const Vector& outwardNormal = cell.normals[edgeIndex];

    Cell* neighbor = (edge->cells[0] == &cell) ? edge->cells[1] : edge->cells[0];

    const Vector& a = edge->points[0]->pos;
    const Vector& b = edge->points[1]->pos;
    const Vector mid = 0.5 * (a + b);

    const Vector simpsonNodes[3] = { a, mid, b };

    for (int node = 0; node < 3; node++) {
      const Vector& pos = simpsonNodes[node];

      double flux = 0;

      if (neighbor != nullptr) {
        const double ownFlux = CurrentVelocityAt(cell, pos) * outwardNormal;
        const double otherFlux = CurrentVelocityAt(*neighbor, pos) * outwardNormal;

        flux = 0.5 * (ownFlux + otherFlux);
      } else {
        flux = BoundaryNormalFlux(cell, *edge, outwardNormal, pos);
      }

      edgeIntegral += kSimpsonWeights[node] * flux *
          P2Phi(k, cell, pos) * edge->length;
    }
  }

  return edgeIntegral - volume;
}

void NavierStokesSolver::BuildPressureRhs(Vec rhs) {
  VecZeroEntries(rhs);

  for (const Cell& cell : mesh.Cells()) {
    for (int k = 0; k < kPressureDofsPerCell; k++) {
      // Уравнение: SIPG(-Laplacian) p = -(1/tau) * D(u*, q_k).
      const double value = -WeakDivergenceResidualP2(cell, k) / options.tau;

      PetscInt row = static_cast<PetscInt>(cell.id * kPressureDofsPerCell + k);

      VecSetValues(rhs, 1, &row, &value, ADD_VALUES);
    }
  }

  if (pinPressure)
    VecSetValue(rhs, pressurePinDof, 0.0, INSERT_VALUES);

  VecAssemblyBegin(rhs);
  VecAssemblyEnd(rhs);
}

void NavierStokesSolver::CorrectVelocity(Vec pressureSolutionVec) {
  const PetscScalar* p = nullptr;

  VecGetArrayRead(pressureSolutionVec, &p);

  for (Cell& cell : mesh.Cells()) {
    double values[kPressureDofsPerCell];

    for (int k = 0; k < kPressureDofsPerCell; k++) {
      values[k] = p[cell.id * kPressureDofsPerCell + k];
      pressure[cell.id][k] = values[k];
    }

    // P1-коэффициенты скорости — это значения в вершинах. Градиент P2-
    // давления линеен, поэтому вычитаем tau*grad(p) в каждой вершине.
    for (int vertex = 0; vertex < kDofsPerCell; vertex++) {
      const Vector& pos = cell.points[vertex]->pos;

      Vector gradient(0.0, 0.0);

      for (int k = 0; k < kPressureDofsPerCell; k++)
        gradient += values[k] * P2Grad(k, cell, pos);

      ux[cell.id][vertex] -= options.tau * gradient.X();
      uy[cell.id][vertex] -= options.tau * gradient.Y();
    }
  }

  VecRestoreArrayRead(pressureSolutionVec, &p);
}

void NavierStokesSolver::CopyCurrentToPrevious() {
  uxPrev = ux;
  uyPrev = uy;
}

void NavierStokesSolver::MakeStep(double t) {
  (void)t;

  const size_t dofsCount = mesh.Cells().size() * kDofsPerCell;

  Mat mat;
  Vec rhsX;
  Vec rhsY;
  Vec solX;
  Vec solY;
  KSP ksp;

  MatCreateSeqAIJ(PETSC_COMM_SELF, dofsCount, dofsCount,
      EstimateNonzerosPerRow(mesh, kDofsPerCell), NULL, &mat);

  VecCreateSeq(PETSC_COMM_SELF, dofsCount, &rhsX);
  VecCreateSeq(PETSC_COMM_SELF, dofsCount, &rhsY);
  VecCreateSeq(PETSC_COMM_SELF, dofsCount, &solX);
  VecCreateSeq(PETSC_COMM_SELF, dofsCount, &solY);

  BuildMomentumMatrix(mat);
  BuildMomentumRhs(rhsX, 0);
  BuildMomentumRhs(rhsY, 1);

  KSPCreate(PETSC_COMM_SELF, &ksp);
  ConfigureKsp(ksp, mat, 1);

  KSPConvergedReason reason;

  KSPSolve(ksp, rhsX, solX);
  KSPGetConvergedReason(ksp, &reason);

  if (reason < 0) {
    std::cerr << "Momentum solver (x) diverged! Reason: " << reason << std::endl;
    std::exit(1);
  }

  PetscInt its = 0;
  KSPGetIterationNumber(ksp, &its);
  lastMomentumIterations = static_cast<int>(its);

  KSPSolve(ksp, rhsY, solY);
  KSPGetConvergedReason(ksp, &reason);

  if (reason < 0) {
    std::cerr << "Momentum solver (y) diverged! Reason: " << reason << std::endl;
    std::exit(1);
  }

  KSPGetIterationNumber(ksp, &its);
  lastMomentumIterations = std::max(lastMomentumIterations, static_cast<int>(its));

  const PetscScalar* xValues = nullptr;
  const PetscScalar* yValues = nullptr;

  VecGetArrayRead(solX, &xValues);
  VecGetArrayRead(solY, &yValues);

  for (const Cell& cell : mesh.Cells()) {
    for (int k = 0; k < kDofsPerCell; k++) {
      ux[cell.id][k] = xValues[cell.id * kDofsPerCell + k];
      uy[cell.id][k] = yValues[cell.id * kDofsPerCell + k];
    }
  }

  VecRestoreArrayRead(solX, &xValues);
  VecRestoreArrayRead(solY, &yValues);

  predictedWeakDivergence = MaxWeakDivergence();
  predictedMaxDivergence = MaxDivergence();

  BuildPressureRhs(pressureRhs);

  KSPSolve(pressureKsp, pressureRhs, pressureSolution);
  KSPGetConvergedReason(pressureKsp, &reason);

  if (reason < 0) {
    std::cerr << "Pressure solver diverged! Reason: " << reason << std::endl;
    std::exit(1);
  }

  KSPGetIterationNumber(pressureKsp, &its);
  lastPressureIterations = static_cast<int>(its);

  CorrectVelocity(pressureSolution);
  CopyCurrentToPrevious();

  KSPDestroy(&ksp);
  VecDestroy(&rhsX);
  VecDestroy(&rhsY);
  VecDestroy(&solX);
  VecDestroy(&solY);
  MatDestroy(&mat);
}

double NavierStokesSolver::MaxVelocityMagnitude() const {
  double maxVelocity = 0;

  for (const Cell& cell : mesh.Cells()) {
    for (int k = 0; k < kDofsPerCell; k++) {
      const double magnitude = std::hypot(ux[cell.id][k], uy[cell.id][k]);

      maxVelocity = std::max(maxVelocity, magnitude);
    }
  }

  return maxVelocity;
}

double NavierStokesSolver::MaxDivergence() const {
  double maxDivergence = 0;

  for (const Cell& cell : mesh.Cells()) {
    double divergence = 0;

    for (int k = 0; k < kDofsPerCell; k++) {
      const Vector gradient = cell.Grad(k);

      divergence += ux[cell.id][k] * gradient.X() + uy[cell.id][k] * gradient.Y();
    }

    maxDivergence = std::max(maxDivergence, std::fabs(divergence));
  }

  return maxDivergence;
}

double NavierStokesSolver::MaxWeakDivergence() const {
  double maxResidual = 0;

  for (const Cell& cell : mesh.Cells()) {
    for (int k = 0; k < kDofsPerCell; k++) {
      const double residual = std::fabs(WeakDivergenceResidual(cell, k)) / cell.area;

      maxResidual = std::max(maxResidual, residual);
    }
  }

  return maxResidual;
}

std::vector<double> NavierStokesSolver::PressureCellAverages() const {
  std::vector<double> averages(mesh.Cells().size());

  for (const Cell& cell : mesh.Cells())
    averages[cell.id] = P2CellAverage(pressure[cell.id]);

  return averages;
}

double NavierStokesSolver::MaxPressure() const {
  double maxPressure = 0;

  for (const Cell& cell : mesh.Cells()) {
    maxPressure = std::max(maxPressure, std::fabs(P2CellAverage(pressure[cell.id])));
  }

  return maxPressure;
}

double NavierStokesSolver::MaxWallNormalVelocity() const {
  double maxVelocity = 0;

  for (const Edge& edge : mesh.Edges()) {
    if (edge.cells[1] != nullptr)
      continue;

    if (boundaryConditions.Classify(mesh, edge) != BoundaryType::Wall)
      continue;

    const Cell& cell = *edge.cells[0];
    const int edgeIndex = cell.EdgeIndex(&edge);
    const Vector& normal = cell.normals[edgeIndex];

    for (int p = 0; p < 2; p++) {
      for (int k = 0; k < kDofsPerCell; k++) {
        if (cell.points[k] != edge.points[p])
          continue;

        const Vector velocity(ux[cell.id][k], uy[cell.id][k]);

        maxVelocity = std::max(maxVelocity, std::fabs(velocity * normal));
      }
    }
  }

  return maxVelocity;
}

double NavierStokesSolver::MaxWallTangentialVelocity() const {
  double maxVelocity = 0;

  for (const Edge& edge : mesh.Edges()) {
    if (edge.cells[1] != nullptr)
      continue;

    if (boundaryConditions.Classify(mesh, edge) != BoundaryType::Wall)
      continue;

    const Cell& cell = *edge.cells[0];
    const int edgeIndex = cell.EdgeIndex(&edge);
    const Vector& normal = cell.normals[edgeIndex];
    const Vector tangent(-normal.Y(), normal.X());

    for (int p = 0; p < 2; p++) {
      for (int k = 0; k < kDofsPerCell; k++) {
        if (cell.points[k] != edge.points[p])
          continue;

        const Vector velocity(ux[cell.id][k], uy[cell.id][k]);

        maxVelocity = std::max(maxVelocity, std::fabs(velocity * tangent));
      }
    }
  }

  return maxVelocity;
}

double NavierStokesSolver::RelativeDivergenceL2() const {
  double divergenceSquared = 0;
  double velocitySquared = 0;

  for (const Cell& cell : mesh.Cells()) {
    double divergence = 0;

    for (int k = 0; k < kDofsPerCell; k++) {
      const Vector gradient = cell.Grad(k);

      divergence += ux[cell.id][k] * gradient.X() + uy[cell.id][k] * gradient.Y();
    }

    divergenceSquared += cell.area * divergence * divergence;
    velocitySquared += cell.Integrate([&cell, this](const Vector& pos) {
      const Vector velocity = CurrentVelocityAt(cell, pos);

      return velocity * velocity;
    });
  }

  if (velocitySquared == 0)
    return 0;

  return std::sqrt(divergenceSquared / velocitySquared);
}
