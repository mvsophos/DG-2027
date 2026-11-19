#ifndef INCLUDE_IO_HPP_
#define INCLUDE_IO_HPP_

#include <array>
#include <vector>

class Mesh;

void WriteBinaryCellVtk(const Mesh& mesh, const char* comment, double time,
    const char* filename);

// Поля несжимаемого течения: скорость (две компоненты P1) и давление.
// Давление передаётся уже осреднённым по ячейке (одно число на ячейку),
// чтобы IO не зависел от порядка базисных функций давления.
// В VTK пишутся давление, модуль скорости и вектор скорости.
void WriteBinaryCellVtkFlow(const Mesh& mesh,
    const std::vector<std::array<double, 3>>& velocityX,
    const std::vector<std::array<double, 3>>& velocityY,
    const std::vector<double>& pressure,
    const char* comment, double time, const char* filename);

#endif  // INCLUDE_IO_HPP_
