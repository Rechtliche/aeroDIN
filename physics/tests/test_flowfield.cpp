// Поле невязкого течения вокруг профиля (PanelAirfoil::flowField, решатель panel2d, опция field)
// против независимых эталонов:
//  1) профиль Жуковского — точное поле скорости и Cp вне контура (конформное отображение);
//  2) теорема Жуковского — циркуляция по внешней окружности сетки, CL = 2Γ/(V∞·c);
//  3) внутри контура вихревой слой даёт нулевую полную скорость (проверка знаков индукции);
//  4) сетка O-типа без перехлёста ячеек; линии тока не входят в профиль;
//  5) решатель panel2d: поле в метрах по хорде сечения проекта (tilt-tri) и на втором профиле.
#include <algorithm>
#include <complex>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "support/solver_registry.hpp"
#include "vtol/physics/airfoil2d.hpp"

using namespace vtol;
using namespace vtol::physics;
using cd_t = std::complex<double>;
namespace T = vtol::test;

namespace {

// Жуковский: z = ζ + 1/ζ, окружность с центром μ = (−eps, delta) через ζ = 1 (как в test_airfoil).
struct Joukowski {
    double eps, delta, a, beta;
    cd_t zLE;
    double chord = 0, phi = 0;
    Joukowski(double e, double d) : eps(e), delta(d) {
        a = std::abs(cd_t(1 + eps, -delta));
        beta = std::asin(delta / a);
        double best = 0;
        for (int i = 0; i < 20000; ++i) {
            const cd_t z = map(2 * kPi * i / 20000.0);
            const double dd = std::abs(z - cd_t(2, 0));
            if (dd > best) { best = dd; zLE = z; }
        }
        chord = best;
        phi = std::atan2(-zLE.imag(), 2 - zLE.real());
    }
    cd_t mu() const { return {-eps, delta}; }
    cd_t map(double th) const { const cd_t z = mu() + a * std::exp(cd_t(0, th)); return z + 1.0 / z; }
    Pt2 toChord(cd_t z) const { z = (z - zLE) * std::exp(cd_t(0, -phi)) / chord; return {z.real(), z.imag()}; }
    cd_t fromChord(Pt2 p) const { return cd_t(p.x, p.y) * chord * std::exp(cd_t(0, phi)) + zLE; }
    std::vector<Pt2> selig(int n) const {
        std::vector<Pt2> p;
        for (int i = 0; i <= n; ++i) p.push_back(toChord(map(-beta + 2 * kPi * i / n)));
        return p;
    }
    double clExact(double alpha) const { return 8 * kPi * a * std::sin(alpha + phi + beta) / chord; }
    // точная скорость (доли V∞) в осях хорды в точке p вне профиля; α — к хорде
    Pt2 velocity(Pt2 p, double alpha) const {
        const cd_t z = fromChord(p);
        const cd_t sq = std::sqrt(z * z - 4.0);
        cd_t zeta = 0.5 * (z + sq);
        if (std::abs(zeta - mu()) < a) zeta = 0.5 * (z - sq);  // корень вне окружности
        const double ax = alpha + phi;
        const double G = 4 * kPi * a * std::sin(ax + beta);
        const cd_t W = std::exp(cd_t(0, -ax)) - a * a * std::exp(cd_t(0, ax)) / ((zeta - mu()) * (zeta - mu())) +
                       cd_t(0, G / (2 * kPi)) / (zeta - mu());
        const cd_t w = W / (1.0 - 1.0 / (zeta * zeta));    // u − iv в плоскости z
        const cd_t vc = std::conj(w) * std::exp(cd_t(0, -phi));  // вектор скорости в осях хорды
        return {vc.real(), vc.imag()};
    }
};

double distToContour(const std::vector<Pt2>& c, Pt2 p) {
    double d = 1e9;
    for (std::size_t i = 0; i + 1 < c.size(); ++i) {
        const double ex = c[i + 1].x - c[i].x, ey = c[i + 1].y - c[i].y;
        const double t = std::clamp(((p.x - c[i].x) * ex + (p.y - c[i].y) * ey) / std::max(ex * ex + ey * ey, 1e-30), 0.0, 1.0);
        d = std::min(d, std::hypot(p.x - c[i].x - t * ex, p.y - c[i].y - t * ey));
    }
    return d;
}

void joukowskiField(double eps, double delta, double alphaDeg, int nPan) {
    Joukowski J(eps, delta);
    const std::vector<Pt2> pts = repanelAirfoil(J.selig(4000), nPan);
    const std::vector<Pt2> exact = J.selig(20000);
    PanelAirfoil pa(pts);
    const double al = deg2rad(alphaDeg);
    const FlowField2D f = pa.flowField(al);
    char nm[200];
    // 1) поле вне контура: по зонам расстояния от контура
    double eFar = 0, eMid = 0, cpFar = 0, cpMid = 0;
    int nFar = 0, nMid = 0;
    for (std::size_t q = 0; q < f.pts.size(); ++q) {
        const double d = distToContour(exact, f.pts[q]);
        if (d < 0.01) continue;   // ближе 1 % хорды — погрешность дискретизации контура (см. Cp на контуре в test_airfoil)
        const Pt2 ve = J.velocity(f.pts[q], al);
        const double e = std::hypot(f.vel[q].x - ve.x, f.vel[q].y - ve.y);
        const double ecp = std::abs(f.cp[q] - (1 - ve.x * ve.x - ve.y * ve.y));
        if (d >= 0.05) { eFar = std::max(eFar, e); cpFar = std::max(cpFar, ecp); ++nFar; }
        else { eMid = std::max(eMid, e); cpMid = std::max(cpMid, ecp); ++nMid; }
    }
    std::snprintf(nm, sizeof nm, "Жуковский %.2f/%.2f α=%g° %d пан.: max|ΔV|/V∞, d ≥ 0.05c (%d т.)", eps, delta, alphaDeg, nPan, nFar);
    T::within(nm, eFar, 0.0, 0.01);
    std::snprintf(nm, sizeof nm, "Жуковский %.2f/%.2f α=%g° %d пан.: max|ΔCp|, d ≥ 0.05c", eps, delta, alphaDeg, nPan);
    T::within(nm, cpFar, 0.0, 0.01);
    std::snprintf(nm, sizeof nm, "Жуковский %.2f/%.2f α=%g° %d пан.: max|ΔV|/V∞, 0.01c ≤ d < 0.05c (%d т.)", eps, delta, alphaDeg, nPan, nMid);
    T::within(nm, eMid, 0.0, 0.03);
    std::snprintf(nm, sizeof nm, "Жуковский %.2f/%.2f α=%g° %d пан.: max|ΔCp|, 0.01c ≤ d < 0.05c", eps, delta, alphaDeg, nPan);
    T::within(nm, cpMid, 0.0, 0.03);

    // 2) циркуляция по внешнему кольцу (обход по часовой, как контур) → CL = 2Γ
    double G = 0;
    const int na = f.nAround, j = f.nRings;
    for (int i = 0; i + 1 < na; ++i) {
        const auto& a = f.pts[std::size_t(j * na + i)];
        const auto& b = f.pts[std::size_t(j * na + i + 1)];
        const auto& va = f.vel[std::size_t(j * na + i)];
        const auto& vb = f.vel[std::size_t(j * na + i + 1)];
        G += 0.5 * ((va.x + vb.x) * (b.x - a.x) + (va.y + vb.y) * (b.y - a.y));
    }
    std::snprintf(nm, sizeof nm, "Жуковский %.2f/%.2f α=%g° %d пан.: CL = 2Γ по окружности поля", eps, delta, alphaDeg, nPan);
    if (std::abs(J.clExact(al)) < 1e-6) T::near(nm, 2 * G, 0.0, 2e-3);
    else T::rel(nm, 2 * G, J.clExact(al), 0.02);

    // 2б) линии тока: те же затравки, интегрирование по точному полю мелким шагом (RK4, 0.002c) до выхода из области;
    //     сравнивается точка выхода (обе линии обрываются на окружности радиуса 1 от середины хорды)
    double worstEnd = 0;
    int nCmp = 0;
    for (const auto& l : f.streamlines) {
        if (std::hypot(l.back().x - 0.5, l.back().y) < 0.99) continue;   // линия торможения у носка — без сравнения
        Pt2 p = l.front();
        auto dirx = [&](Pt2 q) { const Pt2 v = J.velocity(q, al); const double sp = std::hypot(v.x, v.y); return Pt2{v.x / sp, v.y / sp}; };
        const double hh = 0.002;
        for (int st = 0; st < 5000 && std::hypot(p.x - 0.5, p.y) <= 1.0; ++st) {
            const Pt2 k1 = dirx(p), k2 = dirx({p.x + 0.5 * hh * k1.x, p.y + 0.5 * hh * k1.y});
            const Pt2 k3 = dirx({p.x + 0.5 * hh * k2.x, p.y + 0.5 * hh * k2.y}), k4 = dirx({p.x + hh * k3.x, p.y + hh * k3.y});
            p = {p.x + hh / 6 * (k1.x + 2 * k2.x + 2 * k3.x + k4.x), p.y + hh / 6 * (k1.y + 2 * k2.y + 2 * k3.y + k4.y)};
        }
        // точки выхода на окружности: расстояние по дуге ~ разность углов
        const double a1 = std::atan2(p.y, p.x - 0.5), a2 = std::atan2(l.back().y, l.back().x - 0.5);
        worstEnd = std::max(worstEnd, std::abs(a1 - a2));
        ++nCmp;
    }
    std::snprintf(nm, sizeof nm, "Жуковский %.2f/%.2f α=%g°: выход линий тока (%d) против точного поля, хорд", eps, delta, alphaDeg, nCmp);
    T::within(nm, worstEnd, 0.0, 0.01);

    // 3) внутри профиля полная скорость ≈ 0 (вихревой слой экранирует внутреннюю область)
    double vin = 0;
    int nin = 0;
    for (double x = 0.1; x <= 0.9; x += 0.05)
        for (double y = -0.2; y <= 0.2; y += 0.002)
            if (pa.inside(x, y) && distToContour(exact, {x, y}) > 0.01) {
                const Pt2 v = pa.velocityAt(pa.inviscidGamma(al), al, x, y);
                vin = std::max(vin, std::hypot(v.x, v.y));
                ++nin;
            }
    std::snprintf(nm, sizeof nm, "Жуковский %.2f/%.2f α=%g°: max|V|/V∞ внутри профиля (%d т.)", eps, delta, alphaDeg, nin);
    T::within(nm, vin, 0.0, 0.01);
}

// сетка: все ячейки одной ориентации (без перехлёста), линии тока вне профиля
void gridAndStreamlines(const std::string& name, double alphaDeg) {
    const std::vector<Pt2> pts = nacaCoordinates(name, 160);
    PanelAirfoil pa(pts);
    const FlowField2D f = pa.flowField(deg2rad(alphaDeg));
    const int na = f.nAround;
    int pos = 0, neg = 0, degen = 0;
    for (int j = 0; j < f.nRings; ++j)
        for (int i = 0; i + 1 < na; ++i) {
            const Pt2 p[4] = {f.pts[std::size_t(j * na + i)], f.pts[std::size_t(j * na + i + 1)],
                              f.pts[std::size_t((j + 1) * na + i + 1)], f.pts[std::size_t((j + 1) * na + i)]};
            // каждая из двух половин четырёхугольника — своей ориентации
            for (int t = 0; t < 2; ++t) {
                const Pt2& A = p[0];
                const Pt2& B = p[1 + t];
                const Pt2& C = p[2 + t];
                const double s = (B.x - A.x) * (C.y - A.y) - (B.y - A.y) * (C.x - A.x);
                if (std::abs(s) < 1e-14) ++degen;
                else if (s > 0) ++pos;
                else ++neg;
            }
        }
    char nm[160];
    std::snprintf(nm, sizeof nm, "%s α=%g°: сетка без перехлёста (треугольников другой ориентации)", name.c_str(), alphaDeg);
    T::near(nm, std::min(pos, neg), 0, 0);
    int inside = 0, total = 0, reachedOut = 0;
    for (const auto& l : f.streamlines) {
        for (const auto& p : l) { ++total; if (pa.inside(p.x, p.y)) ++inside; }
        if (std::hypot(l.back().x - 0.5, l.back().y) > 0.99) ++reachedOut;
    }
    std::snprintf(nm, sizeof nm, "%s α=%g°: точек линий тока внутри профиля (из %d)", name.c_str(), alphaDeg, total);
    T::near(nm, inside, 0, 0);
    std::snprintf(nm, sizeof nm, "%s α=%g°: линий тока, дошедших до выхода (из %zu)", name.c_str(), alphaDeg, f.streamlines.size());
    T::within(nm, reachedOut, double(f.streamlines.size()) - 1, double(f.streamlines.size()));
}

// решатель panel2d: опция field, масштаб по хорде, согласованность с Cp контура
void solverOutput() {
    using vtol::test::run;
    const Aircraft ac = vtol::test::aircraftFromJson(vtol::test::loadJson(vtol::test::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    FlightCondition fc;
    fc.airspeed = 20;
    fc.alphaDeg = 4;
    const LiftingSurface& s = ac.surfaces.front();
    const double chord = s.sections.front().chord;
    PointResult pr = run("panel2d", ac, fc, {{"surface", s.id}, {"section", "0"}});
    const FieldMesh* fl = nullptr;
    for (const auto& f : pr.fields) if (f.name == "flow_field") fl = &f;
    T::truth("panel2d (tilt-tri, " + s.id + "): поле flow_field есть", fl != nullptr);
    if (!fl) return;
    double x0 = 1e9, x1 = -1e9, ymax = 0;
    for (const auto& p : fl->points) { x0 = std::min(x0, p.x); x1 = std::max(x1, p.x); ymax = std::max(ymax, std::abs(p.y)); }
    T::rel("panel2d tilt-tri: ширина области поля = 2·R·c, м", x1 - x0, 2 * 1.0 * chord, 1e-3);
    T::near("panel2d tilt-tri: поле в плоскости y = 0", ymax, 0, 1e-12);
    bool okIdx = true;
    for (const auto& c : fl->cells)
        for (int k : c) okIdx = okIdx && k >= 0 && k < int(fl->points.size());
    T::truth("panel2d tilt-tri: индексы ячеек в пределах", okIdx && !fl->cells.empty());
    T::truth("panel2d tilt-tri: Cp, V/V∞ по числу точек",
             fl->pointScalars.at("Cp").size() == fl->points.size() && fl->pointScalars.at("V/V∞").size() == fl->points.size() &&
                 fl->pointVectors.at("V/V∞").size() == fl->points.size());
    int nl = 0;
    for (const auto& l : pr.lines) if (l.name == "streamline" && l.scalar.size() == l.points.size()) ++nl;
    T::within("panel2d tilt-tri: линий тока", nl, 10, 17);
    // невязкий расчёт: Cp поля на контуре = Cp контура (одно решение)
    PointResult pi = run("panel2d", ac, fc, {{"surface", s.id}, {"section", "0"}, {"viscous", "0"}});
    double cpmin = 1e9, cpminField = 1e9;
    for (const auto& p : pi.polars.front().cp) cpmin = std::min(cpmin, p);
    for (const auto& f : pi.fields)
        if (f.name == "flow_field") for (double c : f.pointScalars.at("Cp")) cpminField = std::min(cpminField, c);
    T::near("panel2d tilt-tri невязкий: min Cp поля ≈ min Cp контура", cpminField, cpmin, 0.05 * std::abs(cpmin));
    // второй профиль, без проекта; field = 0 — поля нет
    Aircraft empty;
    PointResult p2 = run("panel2d", empty, fc, {{"airfoil", "NACA 0012"}, {"field", "0"}});
    bool none = true;
    for (const auto& f : p2.fields) none = none && f.name != "flow_field";
    T::truth("panel2d NACA 0012, field=0: поля нет, линий тока нет", none && p2.lines.empty());
    PointResult p3 = run("panel2d", empty, fc, {{"airfoil", "NACA 0012"}, {"fieldRadius", "2"}});
    for (const auto& f : p3.fields)
        if (f.name == "flow_field") {
            double a0 = 1e9, a1 = -1e9;
            for (const auto& p : f.points) { a0 = std::min(a0, p.x); a1 = std::max(a1, p.x); }
            T::rel("panel2d NACA 0012, fieldRadius=2: ширина области 4 хорды", a1 - a0, 4.0, 1e-3);
        }
}

}  // namespace

int main() {
    try {
        VT_SECTION("Поле течения: профиль Жуковского (точное решение)");
        joukowskiField(0.10, 0.00, 0.0, 160);
        joukowskiField(0.10, 0.00, 6.0, 160);
        joukowskiField(0.08, 0.08, 5.0, 160);
        joukowskiField(0.10, 0.10, 8.0, 160);
        VT_SECTION("Сетка и линии тока");
        gridAndStreamlines("NACA 4412", 4);
        gridAndStreamlines("NACA 0012", 10);
        gridAndStreamlines("NACA 23012", -4);
        VT_SECTION("Решатель panel2d: поле течения");
        solverOutput();
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_flowfield");
}
