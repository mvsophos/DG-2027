#ifndef INCLUDE_SOLVER_HPP_
#define INCLUDE_SOLVER_HPP_

#include <petscksp.h>
#include "mesh.hpp"
#include "vector.hpp"

class Solver {
 public:
  explicit Solver(Mesh& mesh) :
    mesh(mesh)
  { }

  void ApplyInitialConditions();

  void MakeStep(double tau, double t);

  // Поле скорости. Дефолт - константа; чтобы задать своё поле,
  // достаточно переписать тело этой функции.
  Vector Velocity(const Vector& pos, double t) const;

  bool advectionEnabled = true;
  double diffusionCoefficient = 1.0;
  double penaltyCoefficient = 10.0;
  double dirichletValue = 5.0;
  double upwindCoefficient = 1.0;

 private:
  void BuildSystem(Mat& mat, Vec& rhs, double tau, double t);

  Mesh& mesh;
};

// Метрики разрывности полученного решения. Решение в ДГ разрывно между
// ячейками по определению метода, так что это характеристика решения,
// а не ошибка: малые скачки - признак сходимости.
struct JumpStats {
  // Максимальный |[u]| на концах внутренних граней. Разность следов двух
  // линейных полиномов вдоль ребра линейна, поэтому концов достаточно.
  double maxJump = 0;

  // sqrt( sum_f Integral_f [u]^2 ds ) - интегральная (энергетическая)
  // мера несогласованности, та самая, что штрафуется в матрице.
  double l2Jump = 0;

  // max |u_k| по всем степеням свободы - масштаб решения.
  double maxAbsU = 0;

  // maxJump / maxAbsU - безразмерная относительная разрывность.
  double relativeJump = 0;

  // Максимальная |u - g| на Дирихле-гранях: невязка слабого ГУ.
  double dirichletResidual = 0;
};

// Чистая функция: только читает сетку и считает, ничего не печатает
// и не изменяет. dirichletValue передаётся параметром, чтобы функция
// не зависела от состояния солвера.
JumpStats ComputeJumpStats(const Mesh& mesh, double dirichletValue);

#endif  // INCLUDE_SOLVER_HPP_
