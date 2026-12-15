// Дискретизация несущих поверхностей (vtol::LiftingSurface) в вихревую решётку для VLM/LLT
// и в поверхностную сетку обшивки (для 3D панельного метода и визуализации).
//
// Соглашения (важно для решателей):
//  * Сечения задают переднюю кромку; хорда поворачивается на incidenceDeg вокруг оси,
//    лежащей в плоскости y-z вдоль сегмента (у V-оперения — вдоль панели), + носок вверх.
//  * Половина mirrorY строится зеркально (y -> -y), панели левой половины идут после правой.
//  * Присоединённый вихрь A->B у всех панелей направлен в сторону +y (для вертикальной
//    поверхности без зеркала — в сторону +z), поэтому Γ > 0 даёт подъёмную силу по нормали.
//  * Нормаль панели: для правой половины cross(хорда, размах наружу), у V-оперения это
//    «вверх-внутрь»; левая половина — зеркальная.
//  * Руль: δ > 0 — задняя кромка вниз (для V-оперения — к нормали с обратным знаком),
//    δ_прав = gainSym·u_sym + gainAnti·u_anti, δ_лев = gainSym·u_sym − gainAnti·u_anti.
//    Команды из FlightCondition::controlsDeg: "<имя>_sym", "<имя>_anti"; просто "<имя>" —
//    это u_sym, если gainSym != 0, иначе u_anti (так "aileron" = дифференциальный элерон).
#pragma once
#include <map>
#include <string>
#include <vector>

#include "vtol/geom/mesh.hpp"
#include "vtol/condition.hpp"
#include "vtol/geometry.hpp"

namespace vtol::geom {

enum class Spacing { Uniform, Cosine, Sine /* сгущение к концу */ };

struct LatticeOptions {
    int nChord = 8;                 // панелей по хорде
    int nSpan = 20;                 // панелей по размаху на ОДНУ половину (делятся по сегментам по длине)
    Spacing chordSpacing = Spacing::Cosine;
    Spacing spanSpacing = Spacing::Cosine;
    bool hingeBreak = true;         // узел по хорде точно на оси руля
};

// Одна поверхность. surfaceIndex записывается в LatticePanel::surface.
VortexLattice buildLattice(const LiftingSurface& s, const LatticeOptions& opt = {}, int surfaceIndex = 0);
// Все поверхности аппарата в одну решётку (surface = индекс в ac.surfaces).
VortexLattice buildLattice(const Aircraft& ac, const LatticeOptions& opt = {});

// Решётка в рабочей точке: позы поворотных поверхностей (TiltJoint) и отклонения рулей.
// deflectionsDeg (если не null) получает δ по панелям.
VortexLattice buildLattice(const Aircraft& ac, const FlightCondition& fc, const LatticeOptions& opt = {},
                           std::vector<double>* deflectionsDeg = nullptr);

// Отклонения рулей (градусы) для каждой панели: нормаль поворачивается вокруг оси шарнира.
// Возвращает массив δ (град) по панелям, 0 — для панелей без руля.
std::vector<double> applyControls(VortexLattice& lat, const Aircraft& ac,
                                  const std::map<std::string, double>& controlsDeg);
// Команда руля (см. соглашения выше).
double controlDeflectionDeg(const ControlSurface& c, const std::map<std::string, double>& controlsDeg,
                            bool leftHalf);

// Обшивка: лофт профилей сечений. nChordPts — точек по контуру профиля (на сторону),
// nSpan — сечений на половину. Концы закрываются плоской крышкой. Группа = s.id.
SurfaceMesh buildSurfaceSkin(const LiftingSurface& s, int nChordPts = 40, int nSpan = 30,
                             const std::string& airfoilDir = "");
// Тело по станциям BodyStation. Форма сечения по Body::shape: Octagon — 8 точек со скосами 45°,
// Ellipse/SuperEllipse/Revolution — nAround точек. Между станциями — quads. Группа = b.id.
// Поза тела (tilt/tiltWithRotor) здесь не применяется — см. buildAircraftSkin.
SurfaceMesh buildBodySkin(const Body& b, int nAround = 24);
// Все поверхности и тела аппарата в рабочей точке (позы применены). Для визуализации и 3D панелей.
SurfaceMesh buildAircraftSkin(const Aircraft& ac, const FlightCondition& fc, int nChordPts = 30, int nSpan = 20);

// Длины сегментов по размаху и относительная координата eta (0 у корня, 1 на конце).
struct SpanParam {
    std::vector<double> segLength;  // длина сегмента в плоскости y-z
    double total = 0;
};
SpanParam spanParam(const LiftingSurface& s);

}  // namespace vtol::geom
