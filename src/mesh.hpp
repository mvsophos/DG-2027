#ifndef INCLUDE_MESH_HPP_
#define INCLUDE_MESH_HPP_

#include <array>
#include <tuple>
#include <string>
#include <unordered_set>
#include <unordered_map>
#include <vector>
#include "vector.hpp"

double Det2(double a, double b, double c, double d);

Vector GetOuterNormal(const Vector& a, const Vector& b,
                      const Vector& inner);

class Edge;
class Mesh;
struct Cell;

struct Point {
  size_t id;
  Vector pos;

  Point() :
    id(0)
  { }
};

class Edge {
 public:
  size_t id;

  Point* points[2];

  Cell* cells[2];

  Vector center;
  double length;

  Edge() :
    id(0),
    length(0) {
    points[0] = points[1] = nullptr;
    cells[0] = cells[1] = nullptr;
  }

  bool HasTag(const Mesh& mesh, const std::string& name) const;

  // Интеграл по ребру, квадратура Симпсона (точная для полиномов до 3-й степени).
  template<typename Function>
  double Integrate(Function function) const {
    const Vector& a = points[0]->pos;
    const Vector& b = points[1]->pos;

    Vector mid = 0.5 * (a + b);

    return length / 6.0 * (function(a) + 4.0 * function(mid) + function(b));
  }
};

struct Cell {
  static const int neighboursCount = 3;

  size_t id;
  Vector center;

  Point* points[3];

  Cell* cells[3];

  Edge* edges[3];

  Vector normals[3];

  double jacobian;
  double area;

  // Локальный P1 базис ячейки: Phi_k(x, y) = basis[k][0]*x + basis[k][1]*y + basis[k][2].
  double basis[3][3];

  // Степени свободы ячейки: 3 коэффициента при локальных базисных функциях.
  // Плюс глобальные номера степеней свободы: dof = id * 3 + k.
  double u[3];
  double uPrev[3];

  Cell(size_t cellId, Point* p1, Point* p2, Point* p3);

  double Phi(int pointIndex, const Vector& pos) const {
    return basis[pointIndex][0] * pos.X() +
           basis[pointIndex][1] * pos.Y() + basis[pointIndex][2];
  }

  Vector Grad(int pointIndex) const {
    return Vector(basis[pointIndex][0], basis[pointIndex][1]);
  }

  int EdgeIndex(const Edge* edge) const {
    for (int k = 0; k < neighboursCount; k++) {
      if (edges[k] == edge)
        return k;
    }

    return -1;
  }

  // Интеграл по ячейке: составная квадратура по средней точке на четырёх
  // под-треугольниках (точная для многочленов до 2-й степени).
  template<typename Function>
  double Integrate(Function function) const {
    Vector m01 = 0.5 * (points[0]->pos + points[1]->pos);
    Vector m12 = 0.5 * (points[1]->pos + points[2]->pos);
    Vector m02 = 0.5 * (points[0]->pos + points[2]->pos);

    Vector c0 = (points[0]->pos + m01 + m02) / 3;
    Vector c1 = (points[1]->pos + m12 + m01) / 3;
    Vector c2 = (points[2]->pos + m02 + m12) / 3;
    Vector c3 = (m01 + m12 + m02) / 3;

    return area / 4.0 * (function(c0) + function(c1) + function(c2) + function(c3));
  }

  bool HasTag(const Mesh& mesh, const std::string& name) const;
  bool HasBoundary(const Mesh& mesh, const std::string& name) const;
};

class Mesh {
 public:
  explicit Mesh(const std::string& meshPath);

  Mesh(const Mesh& other) = delete;
  Mesh& operator=(const Mesh& other) = delete;

  const std::vector<Cell>& Cells() const { return cells; }
  std::vector<Cell>& Cells() { return cells; }

  const std::vector<Edge>& Edges() const { return edges; }
  std::vector<Edge>& Edges() { return edges; }

  const std::vector<Point>& Points() const { return points; }

  const std::unordered_map<std::string, int>& NameToPhysicalTag() const { return nameToPhysicalTag; }
  const std::unordered_map<int, std::unordered_set<size_t>>& PhysicalTagToEdgesIds() const { return physicalTagToEdgesIds; }
  const std::unordered_map<int, std::unordered_set<size_t>>& PhysicalTagToCellsIds() const { return physicalTagToCellsIds; }

  struct EdgeHasher {
    size_t operator()(const std::tuple<size_t, size_t>& data) const {
      auto [p1, p2] = data;

      return p1 + 3628799 * p2;
    }
  };

 private:
  int LoadGmshData(const std::string& filename,
      std::unordered_map<int, std::unordered_set<std::tuple<size_t, size_t>, EdgeHasher>>& physicalTagToEdges);

  void InitNeighboursAndEdges(const std::unordered_map<int, std::unordered_set<std::tuple<size_t, size_t>, EdgeHasher>>& physicalTagToEdges);

  std::tuple<size_t, size_t> MakeEdge(size_t p1, size_t p2) {
    if (p1 > p2)
      std::swap(p1, p2);

    return std::make_tuple(p1, p2);
  }

 private:
  std::vector<Cell> cells;
  std::vector<Edge> edges;
  std::vector<Point> points;

  std::unordered_map<std::string, int> nameToPhysicalTag;
  std::unordered_map<int, std::string> physicalTagToName;
  std::unordered_map<int, std::unordered_set<size_t>> physicalTagToEdgesIds;
  std::unordered_map<int, std::unordered_set<size_t>> physicalTagToCellsIds;
};

#endif  // INCLUDE_MESH_HPP_
