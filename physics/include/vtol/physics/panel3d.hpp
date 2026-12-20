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
#include <utility>
#include <vector>

#include "vtol/geometry.hpp"
#include "vtol/results.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

// Сетка поверхности одного тела: узлы и четырёхугольники (треугольник — повтор последнего узла),
// обход против часовой при взгляде снаружи (нормаль наружу).
// Полоса следа у задней кромки: панели верха и низа у ЗК (номера четырёхугольников этой сетки) и узлы ЗК a → b.
// След — плоская панель-диполь от ЗК по потоку, μ_w = μ_верх − μ_низ (условие Кутты).
struct WakeStrip {
    int upper = -1, lower = -1;
    int a = -1, b = -1;
};

struct BodyPanelMesh {
    std::string id;
    std::vector<Vec3> points;
    std::vector<std::array<int, 4>> quads;
    std::vector<WakeStrip> wake;   // пусто у тел; у несущих поверхностей — по полосе размаха
    std::vector<int> spanStrip;    // несущие поверхности: номер полосы размаха для каждой панели (−1 — торец)
    std::string attachedTo;        // корень обрезан по поверхности этого тела (крыло сквозь фюзеляж)
    std::vector<int> rootRing;     // узлы обрезанного корня (открытый край на теле)
    std::vector<std::string> pierced;   // тела, сквозь которые проходит крыло (станции по границам пересечения)
    bool thin = false;                  // тонкая поверхность: условие непротекания, след от ЗК (lower = −1)
    bool piercedAtTE = false;           // такое тело доходит до задней кромки (стык не поддерживается)
    std::vector<std::pair<std::string, double>> tailLimit;   // (id сетки тела, x, до которого надо укоротить его хвост)
};

struct BodyMeshOptions {
    int nAround = 20;   // панелей по окружности сечения
    int nAxial = 36;    // панелей по длине самого длинного тела (у других — пропорционально, не меньше 6)
};

// Сетки всех тел проекта в осях геометрии (м) с учётом поворота гондол и зеркала mirrorY.
std::vector<BodyPanelMesh> bodyPanelMeshes(const Aircraft& ac, const FlightCondition& fc, const BodyMeshOptions& o = {});

struct WingMeshOptions {
    int nChord = 16;    // панелей по хорде на каждой стороне профиля
    int nSpan = 12;     // панелей по размаху на половину поверхности
    std::vector<std::string> thin;   // id поверхностей, считаемых тонкими (кольца диполей на средней линии)
};

// Сетки несущих поверхностей (толстые профили сечений, крышки законцовок, полосы следа). Поверхность
// с mirrorY и корнем на плоскости симметрии — одна сетка на обе половины (без крышки у корня).
// bodies — сетки тел: корень поверхности внутри тела обрезается точно по его поверхности (без крышки), след
// начинается от поверхности тела.
std::vector<BodyPanelMesh> surfacePanelMeshes(const Aircraft& ac, const FlightCondition& fc, const WingMeshOptions& o = {},
                                              const std::vector<BodyPanelMesh>* bodies = nullptr);

struct Panel3DResult {
    std::vector<double> sigma;    // интенсивность источников, доли V∞
    std::vector<Vec3> velocity;   // скорость в центре панели, доли V∞
    std::vector<double> cp;       // 1 − |V|² (у тонкой поверхности — перепад верх − низ)
    std::vector<Vec3> panelForce; // сила панели тонкой поверхности / q (Жуковский на рёбрах колец), м²
    std::vector<int> body;        // номер сетки для панели
    double sourceSum = 0;         // Σσ·A / Σ|σ|·A (у замкнутого тела → 0)
    Vec3 forceCoef;               // −Σ Cp·n·A / Σ A (у замкнутого тела → 0, парадокс Даламбера)
    std::vector<double> mu;       // интенсивность диполей (Дирихле), доли V∞·м
    std::vector<double> wakeMu;   // по полосам следа всех сеток подряд: циркуляция Γ = μ_w, доли V∞·м
    std::vector<Vec3> force;      // по сеткам: −Σ Cp·n·A, м² (умножить на q — сила, Н); без торцов законцовок
    int wakeTrimmed = 0;          // полос следа, оборванных внутри другой части
    std::vector<std::string> wakeHitIds;   // сетки, в которые попадает или вплотную к которым проходит след
    int wakeBridges = 0;          // перемычек следа за телом между корнями половин крыла
    int wakeNear = 0;             // полос следа вплотную к другой части (результат ненадёжен)
};

// Метод Дирихле (Морино): источники σ = −n·V∞ и диполи μ на всех панелях, диполи следа, φ = 0 внутри тел.
// Скорость на поверхности: V∞ (касательная) + ∇μ (МНК по соседним панелям; через ЗК не связаны).
// Пересечения частей: панели, центр которых внутри другой замкнутой сетки (корень крыла в фюзеляже,
// мотор в гондоле), убираются вместе с их полосами следа; внутренности частей при этом сливаются (φ = 0).
// Крыло с attachedTo уже обрезано по своему телу: его панели не проверяются против этого тела, а панели тела
// под корнем крыла (стык) убираются и считаются отдельно в junction — это не ошибка модели.
std::vector<BodyPanelMesh> trimIntersections(const std::vector<BodyPanelMesh>& meshes, std::size_t* removed = nullptr,
                                             std::size_t* junction = nullptr);

// wakeDir — направление следа (нулевой вектор — по потоку vInf).
Panel3DResult solveDirichletPanels(const std::vector<BodyPanelMesh>& meshes, const Vec3& vInf, double wakeLength = 0,
                                   const Vec3& wakeDir = {});

// Решение для набегающего потока vInf (единичный или любой; результат в долях |vInf|).
Panel3DResult solveSourcePanels(const std::vector<BodyPanelMesh>& meshes, const Vec3& vInf);

// Геометрия панели: центр, единичная нормаль, площадь.
void quadGeometry(const BodyPanelMesh& m, std::size_t q, Vec3& center, Vec3& normal, double& area);

// Решатель "panel3d" (ISolver): поля Cp по телам "panel3d:<id>".
void registerPanel3D(SolverRegistry& reg);

}  // namespace vtol::physics
