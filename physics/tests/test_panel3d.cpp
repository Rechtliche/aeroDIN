// 3D-панельный метод для тел (solveSourcePanels, решатель panel3d) против точных решений:
//  1) сфера: Cp = 1 − 9/4·sin²θ;
//  2) вытянутый эллипсоид вращения 6:1, поток вдоль оси и под углом 10° — решение Лэмба
//     (скорость на поверхности = проекция на касательную плоскость вектора (k_x·V_x, k_y·V_y, k_z·V_z),
//     k = 2/(2 − α₀) вдоль оси и 2/(2 − β₀) поперёк);
//  3) сходимость по сетке, Σσ·A → 0 и сила → 0 (замкнутое тело, парадокс Даламбера);
//  4) решатель panel3d на проекте tilt-tri: поля по телам, торможение у носа, наружные нормали.
#include <algorithm>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "support/solver_registry.hpp"
#include "vtol/physics/panel3d.hpp"
#include "vtol/physics/util.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {

// эллипсоид вращения: полуось a вдоль x (центр x = a), b поперёк
Aircraft spheroid(double a, double b, int nStations = 400) {
    Aircraft ac;
    Body bd;
    bd.id = "spheroid";
    bd.shape = SectionShape::Revolution;
    for (int i = 0; i <= nStations; ++i) {
        const double x = a * (1 - std::cos(kPi * i / nStations));
        const double r = b * std::sqrt(std::max(0.0, 1 - std::pow((x - a) / a, 2)));
        BodyStation s;
        s.x = x; s.halfWidth = r; s.zTop = r; s.zBottom = -r;
        bd.stations.push_back(s);
    }
    ac.bodies.push_back(bd);
    return ac;
}

struct Err { double maxTri = 0, maxCp = 0, rmsCp = 0, sigmaSum = 0, force = 0; std::size_t n = 0; };

Err spheroidCase(double a, double b, double alphaDeg, int nAround, int nAxial) {
    Aircraft ac = spheroid(a, b);
    FlightCondition fc;
    BodyMeshOptions mo;
    mo.nAround = nAround;
    mo.nAxial = nAxial;
    auto meshes = bodyPanelMeshes(ac, fc, mo);
    const double al = deg2rad(alphaDeg);
    const Vec3 vInf{std::cos(al), 0, std::sin(al)};
    Panel3DResult r = solveSourcePanels(meshes, vInf);
    double kx = 1.5, kz = 1.5;
    if (a > b * (1 + 1e-9)) {
        const double e = std::sqrt(1 - b * b / (a * a));
        const double L = std::log((1 + e) / (1 - e));
        const double a0 = 2 * (1 - e * e) / (e * e * e) * (0.5 * L - e);
        const double b0 = 1 / (e * e) - (1 - e * e) / (2 * e * e * e) * L;
        kx = 2 / (2 - a0);
        kz = 2 / (2 - b0);
    }
    const Vec3 U{kx * vInf.x, 0, kz * vInf.z};
    Err out;
    double s2 = 0;
    for (std::size_t q = 0; q < meshes[0].quads.size(); ++q) {
        Vec3 c, nrm;
        double area;
        quadGeometry(meshes[0], q, c, nrm, area);
        const Vec3 ne = Vec3{(c.x - a) / (a * a), c.y / (b * b), c.z / (b * b)}.normalized();
        const Vec3 Ut = U - ne * U.dot(ne);
        const double cpx = 1 - Ut.dot(Ut);
        const double e = std::abs(r.cp[q] - cpx);
        // треугольники веера у полюса (носок и корма) — отдельно: там Cp меняется поперёк узкой панели быстрее всего
        if (meshes[0].quads[q][2] == meshes[0].quads[q][3]) out.maxTri = std::max(out.maxTri, e);
        else out.maxCp = std::max(out.maxCp, e);
        s2 += e * e;
    }
    out.n = r.cp.size();
    out.rmsCp = std::sqrt(s2 / double(out.n));
    out.sigmaSum = std::abs(r.sourceSum);
    out.force = r.forceCoef.norm();
    return out;
}

void sphere() {
    VT_SECTION("Сфера: Cp = 1 − 9/4 sin²θ");
    const Err e16 = spheroidCase(1, 1, 0, 16, 16);
    const Err e24 = spheroidCase(1, 1, 0, 24, 24);
    const Err e32 = spheroidCase(1, 1, 0, 32, 32);
    char nm[160];
    std::snprintf(nm, sizeof nm, "сфера 24×24 (%zu пан.): max|ΔCp| (четырёхугольники / веер у полюса)", e24.n);
    T::within(nm, e24.maxCp, 0, 0.01);
    T::within("сфера 24×24: max|ΔCp| веера у полюса", e24.maxTri, 0, 0.03);
    std::snprintf(nm, sizeof nm, "сфера 32×32 (%zu пан.): max|ΔCp|", e32.n);
    T::within(nm, e32.maxCp, 0, 0.01);
    std::snprintf(nm, sizeof nm, "сфера: СКО ΔCp 16→24→32: %.4f→%.4f→%.4f убывает", e16.rmsCp, e24.rmsCp, e32.rmsCp);
    T::truth(nm, e24.rmsCp < e16.rmsCp && e32.rmsCp < e24.rmsCp);
    T::within("сфера 32×32: СКО ΔCp", e32.rmsCp, 0, 0.005);
    T::within("сфера 32×32: |Σσ·A| / Σ|σ|·A (замкнутое тело)", e32.sigmaSum, 0, 0.01);
    T::within("сфера 32×32: |сила| / (q·S) (Даламбер)", e32.force, 0, 0.01);
    const Err ea = spheroidCase(1, 1, 30, 32, 32);
    // наибольшая ошибка — второе кольцо у полюса (сгущение к торцам даёт там узкие трапеции); убывает с сеткой
    T::within("сфера 32×32, поток под 30°: max|ΔCp| четырёхугольников", ea.maxCp, 0, 0.015);
    const Err eb = spheroidCase(1, 1, 30, 48, 48);
    std::snprintf(nm, sizeof nm, "сфера 48×48, поток под 30°: max|ΔCp| четырёхугольников ≤ 0.8 × 32×32 (%.4f)", ea.maxCp);
    T::within(nm, eb.maxCp, 0, 0.8 * ea.maxCp);
    T::within("сфера 32×32, поток под 30°: max|ΔCp| веера у полюса", ea.maxTri, 0, 0.03);
    T::within("сфера 32×32, поток под 30°: СКО ΔCp", ea.rmsCp, 0, 0.005);
}

void ellipsoid() {
    VT_SECTION("Эллипсоид вращения 6:1 (Лэмб)");
    for (double al : {0.0, 10.0}) {
        const Err e = spheroidCase(3, 0.5, al, 24, 48);
        char nm[160];
        std::snprintf(nm, sizeof nm, "эллипсоид 6:1, α %g°, 24×48: max|ΔCp| четырёхугольников", al);
        T::within(nm, e.maxCp, 0, 0.02);
        std::snprintf(nm, sizeof nm, "эллипсоид 6:1, α %g°, 24×48: max|ΔCp| веера у полюса", al);
        T::within(nm, e.maxTri, 0, 0.04);
        std::snprintf(nm, sizeof nm, "эллипсоид 6:1, α %g°, 24×48: СКО ΔCp", al);
        T::within(nm, e.rmsCp, 0, 0.01);
        std::snprintf(nm, sizeof nm, "эллипсоид 6:1, α %g°: |сила| / (q·S)", al);
        T::within(nm, e.force, 0, 0.01);
    }
}

void project() {
    VT_SECTION("Решатель panel3d: tilt-tri ред. 7.4");
    const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    FlightCondition fc;
    fc.airspeed = 20;
    fc.alphaDeg = 4;
    PointResult pr = T::run("panel3d", ac, fc, {});
    T::truth("panel3d tilt-tri: статус Ok", pr.status == Status::Ok);
    std::size_t nb = 0;
    for (const auto& b : ac.bodies) nb += b.mirrorY ? 2 : 1;
    std::size_t nf = 0;
    double cpMax = -1e9;
    bool sizes = true;
    for (const auto& f : pr.fields) {
        if (f.name.rfind("panel3d:", 0) != 0) continue;
        ++nf;
        const auto& c = f.cellScalars.at("Cp");
        sizes = sizes && c.size() == f.cells.size() && f.pointScalars.at("Cp").size() == f.points.size();
        for (double v : c) cpMax = std::max(cpMax, v);
    }
    T::near("panel3d tilt-tri: полей по числу тел (с зеркалом)", double(nf), double(nb), 0);
    T::truth("panel3d tilt-tri: Cp по ячейкам и узлам", sizes);
    T::within("panel3d tilt-tri: max Cp (торможение у носа, ≤ 1)", cpMax, 0.8, 1.0001);
    T::within("panel3d tilt-tri: |Σσ·A| / Σ|σ|·A", std::abs(T::scalar(pr, "panel3d_source_sum")), 0, 0.02);
    // второй аппарат: тело без проекта (эллипсоид) через решатель; без тел — InvalidInput
    PointResult ps = T::run("panel3d", spheroid(1, 0.25, 60), fc, {{"nAround", "16"}, {"nAxial", "24"}});
    T::truth("panel3d эллипсоид 4:1: статус Ok", ps.status == Status::Ok);
    T::near("panel3d эллипсоид 4:1: панелей 16×24", T::scalar(ps, "panel3d_panels"), 16 * 24, 0);
    PointResult pq = T::run("panel3d", T::quadX(), fc, {});
    T::truth("panel3d квадрокоптер без тел: InvalidInput", pq.status == Status::InvalidInput);
}

}  // namespace

int main() {
    try {
        sphere();
        ellipsoid();
        project();
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_panel3d");
}
