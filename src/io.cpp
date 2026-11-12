#include <cstdio>
#include <cstring>
#include <cstdint>
#include <cinttypes>
#include <iostream>
#include "mesh.hpp"
#include "io.hpp"

enum vtk_cell_type {
  vertex = 1,
  poly_vertex,
  line,
  poly_line,
  triangle
};

template<typename T>
static T ToNetworkByteOrder(T number) {
  char* source = reinterpret_cast<char*>(&number);
  char reversed[sizeof(T)];

  for (std::size_t i = 0; i < sizeof(T); i++)
    reversed[i] = source[sizeof(T) - i - 1];

  T result;
  std::memcpy(&result, reversed, sizeof(T));

  return result;
}

void WriteBinaryCellVtk(const Mesh& mesh, const char* comment, double time,
    const char* filename) {
  std::FILE* file = std::fopen(filename, "wb");

  if (file == nullptr) {
    std::cerr << "Failed writing output! Can not open file '" << filename
              << "'!" << std::endl;
    return;
  }

  std::fprintf(file, "# vtk DataFile Version 2.0\n%s\nBINARY\n"
                     "DATASET UNSTRUCTURED_GRID\n", comment);

  {
    char buffer[128];

    std::sprintf(buffer, "FIELD data 1\nTime 1 1 double\n");
    std::fwrite(buffer, sizeof(char), std::strlen(buffer), file);

    double timeValue = ToNetworkByteOrder<double>(time);
    std::fwrite(&timeValue, sizeof(double), 1, file);

    std::sprintf(buffer, "\n\nPOINTS %" PRIuPTR " float\n", mesh.Points().size());
    std::fwrite(buffer, sizeof(char), std::strlen(buffer), file);

    for (auto& point : mesh.Points()) {
      float values[3] = { ToNetworkByteOrder<float>(point.pos.X()),
                          ToNetworkByteOrder<float>(point.pos.Y()), 0 };

      std::fwrite(values, sizeof(float), 3, file);
    }

    std::sprintf(buffer, "\n\nCELLS %" PRIuPTR " %" PRIuPTR "\n",
                 mesh.Cells().size(), 4 * mesh.Cells().size());
    std::fwrite(buffer, sizeof(char), std::strlen(buffer), file);

    for (auto& cell : mesh.Cells()) {
      int data[4] = { ToNetworkByteOrder<int>(3) };

      for (int k = 0; k < 3; k++)
        data[k + 1] = ToNetworkByteOrder<int>(static_cast<int>(cell.points[k]->id));

      std::fwrite(data, sizeof(int), 4, file);
    }

    std::sprintf(buffer, "\n\nCELL_TYPES %" PRIuPTR "\n", mesh.Cells().size());
    std::fwrite(buffer, sizeof(char), std::strlen(buffer), file);

    for (size_t k = 0; k < mesh.Cells().size(); k++) {
      int type = ToNetworkByteOrder<int>(triangle);
      std::fwrite(&type, sizeof(int), 1, file);
    }

    std::sprintf(buffer, "\n\nCELL_DATA %" PRIuPTR "\n"
                         "SCALARS density float 1\n"
                         "LOOKUP_TABLE default\n", mesh.Cells().size());
    std::fwrite(buffer, sizeof(char), std::strlen(buffer), file);

    /* Среднеячечное решение: для P1 коэффициентов это среднее
     * трёх коэффициентов при локальных базисных функциях. */
    for (auto& cell : mesh.Cells()) {
      float density = ToNetworkByteOrder<float>(
          static_cast<float>((cell.u[0] + cell.u[1] + cell.u[2]) / 3.0));

      std::fwrite(&density, sizeof(float), 1, file);
    }

    std::sprintf(buffer, "\n");
    std::fwrite(buffer, sizeof(char), std::strlen(buffer), file);
  }

  std::fclose(file);
}

