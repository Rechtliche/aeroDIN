// vtol/physics/panel3d.hpp — 3D-панельный метод для тел (фюзеляж, гондолы): второй шаг CFD.
//
// Метод: невязкое несжимаемое течение, постоянные источники на плоских четырёхугольных панелях
// (Хесс–Смит, без подъёмной силы: тела без циркуляции). Условие непротекания в центре каждой панели.
// Влияние панели — интеграл ∫ (P − Q)/(4π|P − Q|³) dA: вдали точечный источник, вблизи панель
// рекурсивно делится на 4 до размера, малого против расстояния. Собственная нормальная скорость σ/2.
// Тела строятся из сечений проекта (Body::stations, форма сечения), с крышками у торцов.
// Файл сетки (STL/STEP через Gmsh) — задел: BodyPanelMesh можно заполнить из любой сетки.
#pragma once
#include <array>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/results.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

// Сетка поверхности одного тела: узлы и четырёхугольники (треугольник — повтор последнего узла),
// обход против часовой при взгляде снаружи (нормаль наружу).
struct BodyPanelMesh {
    std::string id;
    std::vector<Vec3> points;
    std::vector<std::array<int, 4>> quads;
};

struct BodyMeshOptions {
    int nAround = 20;   // панелей по окружности сечения
    int nAxial = 36;    // панелей по длине самого длинного тела (у других — пропорционально, не меньше 6)
};

// Сетки всех тел проекта в осях геометрии (м) с учётом поворота гондол и зеркала mirrorY.
std::vector<BodyPanelMesh> bodyPanelMeshes(const Aircraft& ac, const FlightCondition& fc, const BodyMeshOptions& o = {});

struct Panel3DResult {
    std::vector<double> sigma;    // интенсивность источников, доли V∞
    std::vector<Vec3> velocity;   // скорость в центре панели, доли V∞
    std::vector<double> cp;       // 1 − |V|²
    std::vector<int> body;        // номер сетки для панели
    double sourceSum = 0;         // Σσ·A / Σ|σ|·A (у замкнутого тела → 0)
    Vec3 forceCoef;               // −Σ Cp·n·A / Σ A (у замкнутого тела → 0, парадокс Даламбера)
};

// Решение для набегающего потока vInf (единичный или любой; результат в долях |vInf|).
Panel3DResult solveSourcePanels(const std::vector<BodyPanelMesh>& meshes, const Vec3& vInf);

// Геометрия панели: центр, единичная нормаль, площадь.
void quadGeometry(const BodyPanelMesh& m, std::size_t q, Vec3& center, Vec3& normal, double& area);

// Решатель "panel3d" (ISolver): поля Cp по телам "panel3d:<id>".
void registerPanel3D(SolverRegistry& reg);

}  // namespace vtol::physics
