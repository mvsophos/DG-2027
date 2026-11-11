#ifndef INCLUDE_SOLVER_HPP_
#define INCLUDE_SOLVER_HPP_

#include <mesh.hpp>
#include <petscksp.h>
#include <vector.hpp>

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

#endif  // INCLUDE_SOLVER_HPP_
