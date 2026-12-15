// Импорт/экспорт STL (двоичный и ASCII). Inventor и слайсеры пишут двоичный.
// STL не хранит единиц: StlReadOptions::scale переводит в метры (мм -> 0.001).
// unitsAuto: если габарит > 20 «единиц», считаем, что это мм (аппарат не бывает 20 м).
#pragma once
#include <string>

#include "vtol/geom/mesh.hpp"

namespace vtol::geom {

struct StlReadOptions {
    double scale = 1.0;           // множитель к координатам файла
    bool unitsAuto = true;        // если true и габарит > 20 — scale = 0.001 (мм)
    double mergeTolerance = -1;   // < 0: 1e-6 от габарита; 0 — не склеивать узлы
    std::string group = "stl";    // имя группы граней
};

struct StlInfo {
    bool binary = false;
    std::string header;           // 80 байт заголовка или имя solid
    size_t triangles = 0;
    size_t nodesBeforeMerge = 0;
    double appliedScale = 1.0;
    SurfaceMesh::Topology topology;
};

SurfaceMesh readStl(const std::string& path, const StlReadOptions& opt = {}, StlInfo* info = nullptr);
// Записать двоичный STL (quad разбиваются на треугольники). scale — множитель при записи.
void writeStl(const SurfaceMesh& m, const std::string& path, double scale = 1.0,
              const std::string& header = "vtol-solver");

}  // namespace vtol::geom
