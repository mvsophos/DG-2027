#ifndef INCLUDE_IO_HPP_
#define INCLUDE_IO_HPP_

class Mesh;

void WriteBinaryCellVtk(const Mesh& mesh, const char* comment, double time,
    const char* filename);

#endif  // INCLUDE_IO_HPP_
