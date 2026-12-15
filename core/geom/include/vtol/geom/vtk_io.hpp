// Запись полей в формате VTK XML для ParaView и окна VTK в GUI:
//   FieldMesh -> .vtu (UnstructuredGrid), Polyline -> .vtp (PolyData), серия -> .pvd.
// Формат ASCII (читается глазами и diff-ом; для больших сеток можно включить base64 — binary=true).
#pragma once
#include <string>
#include <utility>
#include <vector>

#include "vtol/geom/mesh.hpp"
#include "vtol/results.hpp"

namespace vtol::geom {

void writeVtu(const FieldMesh& f, const std::string& path, bool binary = false);
void writeVtp(const std::vector<Polyline>& lines, const std::string& path);
// Коллекция: (файл относительно .pvd, время/номер шага).
void writePvd(const std::vector<std::pair<std::string, double>>& datasets, const std::string& path);

// SurfaceMesh -> FieldMesh (полигоны, cellScalar "group" — номер группы).
FieldMesh toFieldMesh(const SurfaceMesh& m, const std::string& name);
// VolumeMesh (Gmsh) -> FieldMesh для визуализации (берутся элементы максимальной размерности).
FieldMesh toFieldMesh(const VolumeMesh& m, const std::string& name);

// Чтение .vtu, записанного writeVtu (ASCII), — для тестов и повторного открытия результатов.
FieldMesh readVtu(const std::string& path);

}  // namespace vtol::geom
