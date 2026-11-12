#ifndef INCLUDE_VECTOR_HPP_
#define INCLUDE_VECTOR_HPP_

#include <cmath>
#include <cassert>
#include <ostream>

class Vector {
 private:
  double vec[2];

 public:
  Vector() :
    vec{0.0, 0.0}
  { }

  Vector(double nx, double ny) :
    vec{nx, ny}
  { }

  Vector operator+(const Vector& v) const {
    return Vector(vec[0] + v.vec[0], vec[1] + v.vec[1]);
  }

  Vector operator-(const Vector& v) const {
    return Vector(vec[0] - v.vec[0], vec[1] - v.vec[1]);
  }

  Vector operator-() const {
    return Vector(-vec[0], -vec[1]);
  }

  Vector& operator+=(const Vector& v) {
    vec[0] += v.vec[0];
    vec[1] += v.vec[1];
    return *this;
  }

  Vector& operator-=(const Vector& v) {
    vec[0] -= v.vec[0];
    vec[1] -= v.vec[1];
    return *this;
  }

  double operator*(const Vector& v) const {
    return vec[0] * v.vec[0] + vec[1] * v.vec[1];
  }

  Vector& operator*=(double a) {
    vec[0] *= a;
    vec[1] *= a;
    return *this;
  }

  Vector& operator/=(double a) {
    vec[0] /= a;
    vec[1] /= a;
    return *this;
  }

  double Length() const {
    return std::sqrt(vec[0] * vec[0] + vec[1] * vec[1]);
  }

  double Square() const {
    return vec[0] * vec[0] + vec[1] * vec[1];
  }

  double operator()(int i) const {
    assert(i >= 0 && i < 2);
    return vec[i];
  }

  double& operator()(int i) {
    assert(i >= 0 && i < 2);
    return vec[i];
  }

  double X() const { return vec[0]; }
  double& X() { return vec[0]; }

  double Y() const { return vec[1]; }
  double& Y() { return vec[1]; }

  friend std::ostream& operator<<(std::ostream& stream, const Vector& v);
};

inline Vector operator*(const Vector& v, double a) {
  return Vector(a * v.X(), a * v.Y());
}

inline Vector operator*(double a, const Vector& v) {
  return Vector(a * v.X(), a * v.Y());
}

inline Vector operator/(const Vector& v, double a) {
  return Vector(v.X() / a, v.Y() / a);
}

inline std::ostream& operator<<(std::ostream& stream, const Vector& v) {
  stream << "(" << v.X() << ", " << v.Y() << ")";
  return stream;
}

#endif  // INCLUDE_VECTOR_HPP_
