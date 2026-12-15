// Сетки ядра.
//  * SurfaceMesh — поверхностная сетка из треугольников и четырёхугольников с метками групп
//    (крыло, гондола, ...). Её дают STL-импорт и генераторы поверхности крыла/лопасти;
//    её берут 3D панельный метод, визуализация (VTU) и экспорт в Gmsh для объёмной сетки CFD.
//  * VortexLattice — решётка панелей для VLM/LLT: углы, точка 1/4 (присоединённый вихрь),
//    контрольная точка 3/4, нормаль, принадлежность полосе по размаху (для нагрузок).
//  * VolumeMesh — объёмная/2D сетка из Gmsh (.msh v4 ASCII): узлы, элементы, физические группы.
#pragma once
#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "vtol/geom/vec.hpp"

namespace vtol::geom {

struct BoundingBox {
    Vec3 min{1e300, 1e300, 1e300}, max{-1e300, -1e300, -1e300};
    void add(const Vec3& p);
    Vec3 size() const { return max - min; }
    Vec3 center() const { return (min + max) * 0.5; }
    bool valid() const { return max.x >= min.x; }
};

struct SurfaceMesh {
    std::vector<Vec3> nodes;
    // Грань: 3 или 4 индекса узлов (quad: c[3] >= 0, tri: c[3] == -1). Обход — нормаль наружу.
    struct Face {
        std::array<int32_t, 4> n{-1, -1, -1, -1};
        int32_t group = 0;
        bool isQuad() const { return n[3] >= 0; }
        int count() const { return isQuad() ? 4 : 3; }
    };
    std::vector<Face> faces;
    std::vector<std::string> groupNames{"default"};

    int addGroup(const std::string& name);
    int addNode(const Vec3& p) { nodes.push_back(p); return int(nodes.size()) - 1; }
    void addTri(int a, int b, int c, int g = 0) { faces.push_back({{a, b, c, -1}, g}); }
    void addQuad(int a, int b, int c, int d, int g = 0) { faces.push_back({{a, b, c, d}, g}); }
    void append(const SurfaceMesh& other);  // группы объединяются по имени

    Vec3 faceCentroid(size_t f) const;
    Vec3 faceNormal(size_t f) const;  // единичная
    double faceArea(size_t f) const;
    double totalArea() const;
    // Объём по теореме Гаусса (имеет смысл для замкнутой поверхности; знак < 0 — нормали внутрь).
    double signedVolume() const;
    BoundingBox bounds() const;

    void transform(const Transform& T);
    void scale(double s);
    // Склеить совпадающие узлы (STL хранит каждый треугольник отдельно). tol — абсолютный.
    size_t mergeNodes(double tol);
    // Удалить вырожденные грани (площадь < areaTol).
    size_t removeDegenerate(double areaTol = 0);
    // Проверка замкнутости: число рёбер, принадлежащих не ровно двум граням.
    struct Topology { size_t boundaryEdges = 0, nonManifoldEdges = 0, edges = 0; bool closed() const { return boundaryEdges == 0 && nonManifoldEdges == 0; } };
    Topology topology() const;
    // Разбить четырёхугольники на треугольники (для STL и Gmsh).
    SurfaceMesh triangulated() const;
};

struct LatticePanel {
    std::array<Vec3, 4> corners;  // LE-внутр., LE-внешн., TE-внешн., TE-внутр. (по хорде вниз)
    // Присоединённый вихрь на 1/4 панели. A→B ВСЕГДА направлен к +y (у вертикальной поверхности
    // без зеркала — к +z): на правой половине A — внутренний конец, на левой — внешний.
    // Γ > 0 даёт силу по normal.
    Vec3 vortexA, vortexB;
    Vec3 control;                 // контрольная точка на 3/4 панели
    Vec3 normal;                  // единичная, «вверх» для крыла
    double area = 0;
    int strip = 0;                // номер полосы по размаху в пределах поверхности
    int chordIndex = 0;           // 0 — у передней кромки
    int surface = 0;              // индекс несущей поверхности
    bool trailingEdge = false;    // последняя по хорде — от неё сходит след
    int control_surface = -1;     // первый руль, покрывающий панель (индекс в списке поверхности), или -1
    double eta = 0;               // доля полуразмаха центра панели (0 — корень, 1 — конец)
    double xc = 0;                // доля хорды центра панели
};

struct LatticeStrip {
    Vec3 le, te;                  // середина полосы
    double chord = 0, width = 0;  // ширина вдоль размаха
    double yCenter = 0;           // координата по размаху (вдоль оси панели) для графиков
    int surface = 0;
    std::string airfoil;          // ключ профиля в проекте для вязкой поправки
    double twistDeg = 0;
};

struct VortexLattice {
    std::vector<LatticePanel> panels;
    std::vector<LatticeStrip> strips;
    std::vector<std::string> surfaceNames;
    double referenceArea() const;  // сумма площадей панелей в проекции (без вычета)
    // Для визуализации: превратить решётку в SurfaceMesh (каждая панель — quad).
    SurfaceMesh toSurfaceMesh() const;
};

struct VolumeMesh {
    // Типы элементов Gmsh: 1 отрезок, 2 треугольник, 3 четырёхугольник, 4 тетраэдр,
    // 5 гексаэдр, 6 призма, 7 пирамида, 15 точка.
    struct Element {
        int type = 0;
        int entityTag = 0;
        int dim = 0;
        std::vector<int64_t> nodes;  // индексы в nodes (0-based, после перенумерации)
    };
    std::vector<Vec3> nodes;
    std::vector<Element> elements;
    std::map<std::pair<int, int>, std::string> physicalNames;   // (dim, tag) -> имя
    std::map<std::pair<int, int>, std::vector<int>> entityPhysicals;  // (dim, entity) -> физ. теги
    int dimension() const;  // макс. размерность элементов
    size_t countOfDim(int dim) const;
};

}  // namespace vtol::geom
