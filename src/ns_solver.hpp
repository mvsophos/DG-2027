#ifndef INCLUDE_NS_SOLVER_HPP_
#define INCLUDE_NS_SOLVER_HPP_

#include <array>
#include <string>
#include <vector>
#include <petscksp.h>
#include "mesh.hpp"
#include "vector.hpp"

// Тип граничного условия, который определяется по тегу ребра в сетке.
enum class BoundaryType {
  Wall,    // стенка: u = 0 (no-slip), для давления - однородный Нейман
  Inlet,   // вход: заданная скорость, для давления - однородный Нейман
  Outlet   // выход: свободное истечение, для давления p = 0
};

// Соответствие тегов Gmsh и типов ГУ. По умолчанию используются теги
// текущих сеток: "Dirichlet" - стенка, "Neumann" - выход. Чтобы задать
// другой тип границы, достаточно назвать физическую группу в .geo как
// "Wall", "Inlet" или "Outlet" (или поменять строки ниже).
struct BoundaryConditions {
  std::string wallTag = "Dirichlet";
  std::string inletTag = "Inlet";
  std::string outletTag = "Neumann";

  // Скорость на входе (для тега "Inlet"). Меняется в одном месте.
  Vector inletVelocity = Vector(1.0, 0.0);

  BoundaryType Classify(const Mesh& mesh, const Edge& edge) const;
};

// Параметры расчёта. Все выводятся в аргументы командной строки.
struct NsOptions {
  double tau = 1e-3;
  double timeTotal = 1.0;
  double viscosity = 0.01;
  double penalty = 10.0;
  double pressurePenalty = 10.0;
  double upwind = 1.0;

  // Объёмная сила f в уравнении импульса (постоянная).
  Vector bodyForce = Vector(0.0, 0.0);

  int outputDataFrequency = 10;
  int outputStateFrequency = 10;
};

// Несжимаемые уравнения Навье-Стокса, метод проекции (Chorin):
//
//   u_t + div(u (x) u) = -grad p + nu * Laplacian u + f,
//   div u = 0.
//
// Шаг 1: предиктор u* из линейного уравнения (адвекция линеаризована
//        по скорости с прошлого шага, вязкость неявная).
// Шаг 2: уравнение Пуассона для давления по невязке div u*.
// Шаг 3: коррекция u = u* - tau * grad p.
//
// Компоненты скорости решаются в отдельных системах 3N x 3N с одной и
// той же матрицей: уравнение для u_x и u_y отличается только правой
// частью. Давление - отдельная система 6N x 6N: давление P2 (6 dof на
// ячейку). Это принципиально: у P1-скорости div u постоянна на ячейке,
// и поправка -tau*grad(p) при P1-давлении (постоянный вектор на ячейке)
// не может изменить эту дивергенцию. У P2-давления Laplacian - константа
// на ячейке, поэтому коррекция реально гасит div u.
class NavierStokesSolver {
 public:
  NavierStokesSolver(Mesh& mesh, const NsOptions& options,
      const BoundaryConditions& boundaryConditions);

  ~NavierStokesSolver();

  // Освобождает PETSc-объекты. Вызывается деструктором; отдельный метод
  // нужен, чтобы уничтожить их до PetscFinalize().
  void Destroy();

  NavierStokesSolver(const NavierStokesSolver&) = delete;
  NavierStokesSolver& operator=(const NavierStokesSolver&) = delete;

  void ApplyInitialConditions();

  void MakeStep(double t);

  const std::vector<std::array<double, 3>>& VelocityX() const { return ux; }
  const std::vector<std::array<double, 3>>& VelocityY() const { return uy; }
  const std::vector<std::array<double, 6>>& Pressure() const { return pressure; }

  // Среднее по ячейке значение давления (для VTK).
  std::vector<double> PressureCellAverages() const;

  // Диагностика последнего шага.
  double MaxVelocityMagnitude() const;
  double MaxDivergence() const;
  double MaxWeakDivergence() const;
  double MaxPressure() const;
  double MaxWallNormalVelocity() const;
  double MaxWallTangentialVelocity() const;
  double RelativeDivergenceL2() const;

  int LastMomentumIterations() const { return lastMomentumIterations; }
  int LastPressureIterations() const { return lastPressureIterations; }

  // Слабая дивергенция предиктора u* (до коррекции давлением).
  double PredictedWeakDivergence() const { return predictedWeakDivergence; }

  // Поячеечная дивергенция предиктора u* (до коррекции давлением).
  double PredictedMaxDivergence() const { return predictedMaxDivergence; }

 private:
  // Матрица предиктора: масса + адвекция + вязкость + граневые члены.
  // Одинакова для обеих компонент скорости.
  void BuildMomentumMatrix(Mat mat);

  // Правая часть предиктора для компоненты component (0 = x, 1 = y).
  void BuildMomentumRhs(Vec rhs, int component);

  // Постоянная матрица и KSP для уравнения Пуассона по давлению.
  void BuildPressureSystem();

  void BuildPressureRhs(Vec rhs);

  // u <- u* - tau * grad(p).
  void CorrectVelocity(Vec pressureSolution);

  // Слабая дивергенция: D(u, Phi_k) = Integral_dK (u.n) Phi_k
  //                                   - Integral_K u.grad Phi_k.
  // Для гладкого поля это Integral_K (div u) Phi_k. Версия с P1-тестом
  // используется только для диагностики.
  double WeakDivergenceResidual(const Cell& cell, int k) const;

  // Та же слабая дивергенция, но с P2-тестовой функцией k (k = 0..5).
  // Именно она входит в правую часть уравнения давления.
  double WeakDivergenceResidualP2(const Cell& cell, int k) const;

  // Поток u.n через граничное ребро: на стенке 0, на входе заданная
  // скорость, на выходе - след своей ячейки (свободное истечение).
  double BoundaryNormalFlux(const Cell& cell, const Edge& edge,
      const Vector& outwardNormal, const Vector& pos) const;

  // Скорость ячейки в точке (по коэффициентам с прошлого шага).
  Vector PreviousVelocityAt(const Cell& cell, const Vector& pos) const;

  // Скорость ячейки в точке по текущим (предикторным) коэффициентам.
  Vector CurrentVelocityAt(const Cell& cell, const Vector& pos) const;

  void CopyCurrentToPrevious();

 private:
  Mesh& mesh;
  NsOptions options;
  BoundaryConditions boundaryConditions;

  // Коэффициенты P1: по 3 на ячейку для каждой компоненты.
  std::vector<std::array<double, 3>> ux;
  std::vector<std::array<double, 3>> uy;
  std::vector<std::array<double, 3>> uxPrev;
  std::vector<std::array<double, 3>> uyPrev;

  // Давление P2: 6 коэффициентов на ячейку (3 вершины + 3 середины рёбер).
  std::vector<std::array<double, 6>> pressure;

  Mat pressureMatrix = nullptr;
  KSP pressureKsp = nullptr;
  Vec pressureRhs = nullptr;
  Vec pressureSolution = nullptr;

  bool pinPressure = false;
  PetscInt pressurePinDof = 0;

  int lastMomentumIterations = 0;
  int lastPressureIterations = 0;
  double predictedWeakDivergence = 0;
  double predictedMaxDivergence = 0;
};

#endif  // INCLUDE_NS_SOLVER_HPP_
