#include <cassert>
#include <chrono>
#include <fstream>
#include <iostream>
#include <istream>
#include <string>
#include <mesh.hpp>

enum GmshElementType {
  Line = 1,
  Triangle = 2,
  Vertex = 15
};

double Det2(double a, double b, double c, double d) {
  return a * d - b * c;
}

Vector GetOuterNormal(const Vector& a, const Vector& b,
                      const Vector& inner) {
  Vector v = b - a;

  Vector norm(v.Y(), -v.X());
  norm /= norm.Length();

  if (norm * (a - inner) < 0)
    norm = -norm;

  assert(std::fabs(norm * (a - b)) < 1e-10);
  assert(norm * (a - inner) > 0);

  return norm;
}

bool Edge::HasTag(const Mesh& mesh, const std::string& name) const {
  auto tagIt = mesh.NameToPhysicalTag().find(name);

  if (tagIt == mesh.NameToPhysicalTag().end())
    return false;

  auto idsIt = mesh.PhysicalTagToEdgesIds().find(tagIt->second);

  if (idsIt == mesh.PhysicalTagToEdgesIds().end())
    return false;

  return idsIt->second.find(id) != idsIt->second.end();
}

bool Cell::HasTag(const Mesh& mesh, const std::string& name) const {
  auto tagIt = mesh.NameToPhysicalTag().find(name);

  if (tagIt == mesh.NameToPhysicalTag().end())
    return false;

  auto idsIt = mesh.PhysicalTagToCellsIds().find(tagIt->second);

  if (idsIt == mesh.PhysicalTagToCellsIds().end())
    return false;

  return idsIt->second.find(id) != idsIt->second.end();
}

bool Cell::HasBoundary(const Mesh& mesh, const std::string& name) const {
  for (int k = 0; k < neighboursCount; k++) {
    if (edges[k]->HasTag(mesh, name))
      return true;
  }

  return false;
}

Cell::Cell(size_t cellId, Point* point1, Point* point2, Point* point3) {
  id = cellId;

  points[0] = point1;
  points[1] = point2;
  points[2] = point3;

  center = (point1->pos + point2->pos + point3->pos) / 3;

  Vector side1 = point2->pos - point1->pos;
  Vector side2 = point3->pos - point1->pos;

  jacobian = Det2(side1.X(), side2.X(), side1.Y(), side2.Y());
  area = std::fabs(jacobian) / 2;

  for (int k = 0; k < neighboursCount; k++) {
    cells[k] = nullptr;
    edges[k] = nullptr;

    u[k] = 0;
    uPrev[k] = 0;
  }

  // Локальный базис: Phi_k = 1 в points[k], 0 в остальных вершинах.
  for (int k = 0; k < neighboursCount; k++) {
    const Vector& p1 = points[k]->pos;
    const Vector& p2 = points[(k + 1) % neighboursCount]->pos;
    const Vector& p3 = points[(k + 2) % neighboursCount]->pos;

    double c0 = p2.Y() - p3.Y();
    double c1 = p3.X() - p2.X();
    double c2 = p3.X() * (p3.Y() - p2.Y()) + p3.Y() * (p2.X() - p3.X());

    double multiplier = 1.0 / (c0 * p1.X() + c1 * p1.Y() + c2);

    basis[k][0] = c0 * multiplier;
    basis[k][1] = c1 * multiplier;
    basis[k][2] = c2 * multiplier;
  }

  for (int k = 0; k < neighboursCount; k++) {
    const Vector& p2 = points[(k + 1) % neighboursCount]->pos;
    const Vector& p3 = points[(k + 2) % neighboursCount]->pos;

    normals[k] = GetOuterNormal(p2, p3, center);
  }
}

Mesh::Mesh(const std::string& meshPath) {
  std::unordered_map<int, std::unordered_set<std::tuple<size_t, size_t>, EdgeHasher>> physicalTagToEdges;

  if (LoadGmshData(meshPath, physicalTagToEdges) < 0)
    throw std::runtime_error("Can't load mesh!");

  auto start = std::chrono::steady_clock::now();

  InitNeighboursAndEdges(physicalTagToEdges);

  auto finish = std::chrono::steady_clock::now();

  std::cerr << "Initialized " << points.size() << " points and " << cells.size()
            << " triangles (" << std::chrono::duration_cast<std::chrono::milliseconds>(
               finish - start).count() / 1000.0 << "s)" << std::endl;
}

int Mesh::LoadGmshData(const std::string& filename,
    std::unordered_map<int, std::unordered_set<std::tuple<size_t, size_t>, EdgeHasher>>& physicalTagToEdges) {
  std::ifstream file(filename);

  if (!file.is_open()) {
    std::cerr << "Can't open mesh file '" << filename << "'!" << std::endl;
    return -1;
  }

  auto start = std::chrono::steady_clock::now();

  std::vector<Vector> nodes;
  std::unordered_map<int, std::vector<int>> curveEntityTagToPhysicalTags;
  std::unordered_map<int, std::vector<int>> surfaceEntityTagToPhysicalTags;

  bool nodesLoaded = false;
  bool elementsLoaded = false;

  std::string token;

  try {
    while (!nodesLoaded || !elementsLoaded) {
      if (!(file >> token))
        break;

      if (token == "$PhysicalNames") {
        size_t numPhysicalNames;

        file >> numPhysicalNames;

        for (size_t k = 0; k < numPhysicalNames; k++) {
          int dimension;
          int physicalTag;
          std::string name;

          file >> dimension >> physicalTag;

          file >> name;
          name = name.substr(1, name.length() - 2);

          nameToPhysicalTag[name] = physicalTag;
          physicalTagToName[physicalTag] = name;
        }
      }

      if (token == "$Entities") {
        size_t numPoints, numCurves, numSurfaces, numVolumes;

        file >> numPoints >> numCurves >> numSurfaces >> numVolumes;

        for (size_t k = 0; k < numPoints; k++) {
          int pointTag;
          double x, y, z;
          size_t numPhysicalTags;

          file >> pointTag >> x >> y >> z >> numPhysicalTags;

          for (size_t p = 0; p < numPhysicalTags; p++) {
            int physicalTag;

            file >> physicalTag;
          }
        }

        for (size_t k = 0; k < numCurves; k++) {
          int curveTag;
          double minX, minY, minZ, maxX, maxY, maxZ;
          size_t numPhysicalTags;

          file >> curveTag >> minX >> minY >> minZ >> maxX >> maxY >> maxZ >> numPhysicalTags;

          for (size_t p = 0; p < numPhysicalTags; p++) {
            int physicalTag;

            file >> physicalTag;

            curveEntityTagToPhysicalTags[curveTag].push_back(physicalTag);
          }

          size_t numBoundingPoints;

          file >> numBoundingPoints;

          for (size_t p = 0; p < numBoundingPoints; p++) {
            int boundPointTag;

            file >> boundPointTag;
          }
        }

        for (size_t k = 0; k < numSurfaces; k++) {
          int surfaceTag;
          double minX, minY, minZ, maxX, maxY, maxZ;
          size_t numPhysicalTags;

          file >> surfaceTag >> minX >> minY >> minZ >> maxX >> maxY >> maxZ >> numPhysicalTags;

          for (size_t p = 0; p < numPhysicalTags; p++) {
            int physicalTag;

            file >> physicalTag;

            surfaceEntityTagToPhysicalTags[surfaceTag].push_back(physicalTag);
          }

          size_t numBoundingCurves;

          file >> numBoundingCurves;

          for (size_t p = 0; p < numBoundingCurves; p++) {
            int boundCurveTag;

            file >> boundCurveTag;
          }
        }

        for (size_t k = 0; k < numVolumes; k++) {
          int volumeTag;
          double minX, minY, minZ, maxX, maxY, maxZ;
          size_t numPhysicalTags;

          file >> volumeTag >> minX >> minY >> minZ >> maxX >> maxY >> maxZ >> numPhysicalTags;

          for (size_t p = 0; p < numPhysicalTags; p++) {
            int physicalTag;

            file >> physicalTag;
          }

          size_t numBoundingSurfaces;

          file >> numBoundingSurfaces;

          for (size_t p = 0; p < numBoundingSurfaces; p++) {
            int boundSurfaceTag;

            file >> boundSurfaceTag;
          }
        }
      }

      if (token == "$Nodes") {
        size_t numEntityBlocks, numNodes, minNodeTag, maxNodeTag;

        file >> numEntityBlocks >> numNodes >> minNodeTag >> maxNodeTag;

        nodes.resize(numNodes);

        for (size_t block = 0; block < numEntityBlocks; block++) {
          int entityDim, entityTag, parametric;
          size_t numNodesInBlock;

          file >> entityDim >> entityTag >> parametric >> numNodesInBlock;

          std::vector<size_t> nodeTags(numNodesInBlock);

          for (size_t node = 0; node < numNodesInBlock; node++) {
            size_t nodeTag;

            file >> nodeTag;
            nodeTags[node] = nodeTag;
          }

          for (size_t node = 0; node < numNodesInBlock; node++) {
            Vector pos;
            double z;

            file >> pos.X() >> pos.Y() >> z;

            nodes[nodeTags[node] - 1] = pos;
          }
        }

        nodesLoaded = true;
      }

      if (token == "$Elements") {
        size_t numEntityBlocks, numElements, minElementTag, maxElementTag;

        file >> numEntityBlocks >> numElements >> minElementTag >> maxElementTag;

        std::vector<std::array<size_t, 3>> triangles;
        std::unordered_map<int, std::unordered_set<std::tuple<size_t, size_t>, EdgeHasher>> entityTagToEdges;

        size_t numTriangles = 0;

        for (size_t block = 0; block < numEntityBlocks; block++) {
          int entityDim, entityTag, elementType;
          size_t numElementsInBlock;

          file >> entityDim >> entityTag >> elementType >> numElementsInBlock;

          for (size_t element = 0; element < numElementsInBlock; element++) {
            size_t elementTag;

            file >> elementTag;

            if (elementType == GmshElementType::Triangle) {
              std::array<size_t, 3> pts;

              for (size_t& p : pts) {
                file >> p;
                p = p - 1;
              }

              triangles.push_back(pts);

              if (surfaceEntityTagToPhysicalTags.find(entityTag) != surfaceEntityTagToPhysicalTags.end()) {
                for (int physicalTag : surfaceEntityTagToPhysicalTags.at(entityTag))
                  physicalTagToCellsIds[physicalTag].insert(numTriangles);
              }

              numTriangles++;

            } else if (elementType == GmshElementType::Line) {
              std::array<size_t, 2> pts;

              for (size_t& p : pts) {
                file >> p;
                p = p - 1;
              }

              entityTagToEdges[entityTag].insert(MakeEdge(pts[0], pts[1]));

            } else if (elementType != GmshElementType::Vertex) {
              std::cerr << "Mesh loader: unsupported element type " << elementType << std::endl;
              return -2;
            }
          }
        }

        std::cout << "Loaded " << numTriangles << " triangles!" << std::endl;

        if (numTriangles == 0) {
          std::cerr << "Loaded 0 triangles!" << std::endl;
          return -3;
        }

        for (auto& [entityTag, edges] : entityTagToEdges) {
          if (curveEntityTagToPhysicalTags.find(entityTag) == curveEntityTagToPhysicalTags.end())
            continue;

          for (int physicalTag : curveEntityTagToPhysicalTags.at(entityTag)) {
            for (auto& edge : edges)
              physicalTagToEdges[physicalTag].insert(edge);
          }
        }

        points.resize(nodes.size());

        for (size_t k = 0; k < nodes.size(); k++) {
          points[k].id = k;
          points[k].pos = nodes[k];
        }

        cells.reserve(numTriangles);

        for (size_t k = 0; k < numTriangles; k++) {
          auto [p1, p2, p3] = triangles[k];

          cells.emplace_back(k, &points[p1], &points[p2], &points[p3]);
        }

        elementsLoaded = true;
      }
    }
  } catch (std::exception& exception) {
    std::cerr << "Can not read gmsh file! Received an exception (" << exception.what() << ")!" << std::endl;
    return -4;
  }

  auto finish = std::chrono::steady_clock::now();

  std::cerr << "Loaded " << points.size() << " points and " << cells.size()
            << " triangles (" << std::chrono::duration_cast<std::chrono::milliseconds>(
               finish - start).count() / 1000.0 << "s)" << std::endl;

  if (!nodesLoaded || !elementsLoaded)
    return -5;

  return 0;
}

void Mesh::InitNeighboursAndEdges(
    const std::unordered_map<int, std::unordered_set<std::tuple<size_t, size_t>, EdgeHasher>>& physicalTagToEdges) {
  std::unordered_map<std::tuple<size_t, size_t>, size_t, EdgeHasher> edgeToIndex;

  for (Cell& cell : cells) {
    for (int k = 0; k < cell.neighboursCount; k++) {
      auto edgeKey = MakeEdge(cell.points[(k + 1) % cell.neighboursCount]->id,
                              cell.points[(k + 2) % cell.neighboursCount]->id);

      if (edgeToIndex.find(edgeKey) == edgeToIndex.end())
        edgeToIndex[edgeKey] = edgeToIndex.size();
    }
  }

  edges.resize(edgeToIndex.size());

  for (auto& [edgeKey, id] : edgeToIndex) {
    auto [p1, p2] = edgeKey;

    edges[id].id = id;
    edges[id].points[0] = &points[p1];
    edges[id].points[1] = &points[p2];

    edges[id].center = 0.5 * (edges[id].points[0]->pos + edges[id].points[1]->pos);
    edges[id].length = (edges[id].points[1]->pos - edges[id].points[0]->pos).Length();
  }

  for (Cell& cell : cells) {
    for (int k = 0; k < cell.neighboursCount; k++) {
      auto edgeKey = MakeEdge(cell.points[(k + 1) % cell.neighboursCount]->id,
                              cell.points[(k + 2) % cell.neighboursCount]->id);

      size_t edgeIndex = edgeToIndex.at(edgeKey);

      cell.edges[k] = &edges[edgeIndex];

      if (edges[edgeIndex].cells[0] == nullptr) {
        edges[edgeIndex].cells[0] = &cell;
      } else {
        edges[edgeIndex].cells[1] = &cell;
      }
    }
  }

  for (Cell& cell : cells) {
    for (int k = 0; k < cell.neighboursCount; k++) {
      Edge* edge = cell.edges[k];

      cell.cells[k] = (edge->cells[0] == &cell) ? edge->cells[1] : edge->cells[0];
    }
  }

  for (auto& [physicalTag, edgeKeys] : physicalTagToEdges) {
    for (auto& edgeKey : edgeKeys) {
      size_t edgeIndex = edgeToIndex.at(edgeKey);

      physicalTagToEdgesIds[physicalTag].insert(edgeIndex);
    }
  }
}

