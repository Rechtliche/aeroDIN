// 3D-панельный метод для тел (solveSourcePanels, решатель panel3d) против точных решений:
//  1) сфера: Cp = 1 − 9/4·sin²θ;
//  2) вытянутый эллипсоид вращения 6:1, поток вдоль оси и под углом 10° — решение Лэмба
//     (скорость на поверхности = проекция на касательную плоскость вектора (k_x·V_x, k_y·V_y, k_z·V_z),
//     k = 2/(2 − α₀) вдоль оси и 2/(2 − β₀) поперёк);
//  3) сходимость по сетке, Σσ·A → 0 и сила → 0 (замкнутое тело, парадокс Даламбера);
//  4) решатель panel3d на проекте tilt-tri: поля по телам, торможение у носа, наружные нормали.
#include <algorithm>
#include <tuple>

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

// метод Дирихле (источники + диполи) на той же сфере
void sphereDirichlet() {
    VT_SECTION("Сфера, метод Дирихле (источники + диполи)");
    Aircraft ac = spheroid(1, 1);
    FlightCondition fc;
    BodyMeshOptions mo;
    mo.nAround = 32;
    mo.nAxial = 32;
    auto meshes = bodyPanelMeshes(ac, fc, mo);
    for (double al : {0.0, 30.0}) {
        const Vec3 vInf{std::cos(deg2rad(al)), 0, std::sin(deg2rad(al))};
        Panel3DResult r = solveDirichletPanels(meshes, vInf);
        double mq = 0, mt = 0, s2 = 0;
        for (std::size_t q = 0; q < meshes[0].quads.size(); ++q) {
            Vec3 c, nrm;
            double area;
            quadGeometry(meshes[0], q, c, nrm, area);
            const Vec3 ne = Vec3{c.x - 1, c.y, c.z}.normalized();
            const Vec3 U = vInf * 1.5, Ut = U - ne * U.dot(ne);
            const double e = std::abs(r.cp[q] - (1 - Ut.dot(Ut)));
            if (meshes[0].quads[q][2] == meshes[0].quads[q][3]) mt = std::max(mt, e); else mq = std::max(mq, e);
            s2 += e * e;
        }
        char nm[160];
        std::snprintf(nm, sizeof nm, "сфера Дирихле 32×32, α %g°: max|ΔCp| четырёхугольников", al);
        T::within(nm, mq, 0, 0.03);
        std::snprintf(nm, sizeof nm, "сфера Дирихле 32×32, α %g°: СКО ΔCp", al);
        T::within(nm, std::sqrt(s2 / double(r.cp.size())), 0, 0.01);
        std::snprintf(nm, sizeof nm, "сфера Дирихле 32×32, α %g°: max|ΔCp| веера у полюса", al);
        T::within(nm, mt, 0, 0.03);
    }
}

Aircraft rectWing(double span, double chord, const std::string& af) {
    Aircraft ac;
    LiftingSurface s;
    s.id = "wing";
    s.mirrorY = true;
    WingSection a, b;
    a.leadingEdge = {0, 0, 0}; a.chord = chord; a.airfoil.name = af;
    b.leadingEdge = {0, span / 2, 0}; b.chord = chord; b.airfoil.name = af;
    s.sections = {a, b};
    ac.surfaces.push_back(s);
    ac.refArea = span * chord; ac.refChord = chord; ac.refSpan = span;
    return ac;
}

void wing() {
    VT_SECTION("Прямоугольное крыло λ 8, NACA 0012: подъёмная сила");
    const Aircraft ac = rectWing(8, 1, "NACA 0012");
    FlightCondition fc;
    WingMeshOptions wo;
    auto cl3 = [&](double alDeg, double* clG) {
        auto meshes = surfacePanelMeshes(ac, fc, wo);
        const double al = deg2rad(alDeg);
        Panel3DResult r = solveDirichletPanels(meshes, {std::cos(al), 0, std::sin(al)});
        Vec3 F;
        for (const auto& f : r.force) F += f;
        // циркуляция по следу: CL_Γ = 2 Σ Γ Δy / (V S)
        double g = 0;
        std::size_t w = 0;
        for (const auto& m : meshes)
            for (const auto& s : m.wake) { g += r.wakeMu[w++] * (m.points[std::size_t(s.b)].y - m.points[std::size_t(s.a)].y); }
        if (clG) *clG = 2 * std::abs(g) / ac.refArea * (alDeg >= 0 ? 1 : -1);
        return F.dot({-std::sin(al), 0, std::cos(al)}) / ac.refArea;
    };
    double g0 = 0, g4 = 0;
    const double c0 = cl3(0, &g0), c4 = cl3(4, &g4);
    T::near("крыло α 0°: CL (симметричный профиль)", c0, 0, 2e-3);
    PointResult v = T::run("vlm", ac, [&] { FlightCondition f; f.airspeed = 20; f.alphaDeg = 4; return f; }(),
                           {{"viscous", "0"}, {"bodies", "0"}, {"nSpanWing", "40"}, {"nChord", "8"}});
    const double clv = v.coeffs.CL;
    Aircraft none;
    PointResult p2 = T::run("panel2d", none, [&] { FlightCondition f; f.airspeed = 20; f.alphaDeg = 4; return f; }(),
                            {{"airfoil", "NACA 0012"}, {"viscous", "0"}, {"field", "0"}, {"panels", "200"}});
    const double k2 = p2.coeffs.CL / (2 * kPi * deg2rad(4));   // поправка толщины в 2D
    char nm[200];
    std::snprintf(nm, sizeof nm, "крыло α 4°: CL панелей / CL VLM (%.4f / %.4f) против толщины 2D Cl/(2πα) = %.4f", c4, clv, k2);
    T::rel(nm, c4 / clv, k2, 0.03);
    std::snprintf(nm, sizeof nm, "крыло α 4°: CL по давлению / CL по циркуляции следа (%.4f)", g4);
    T::rel(nm, c4, g4, 0.03);
    // через решатель: CL тот же, Cm относительно передней кромки ≈ −CL/4 (фокус у четверти хорды)
    FlightCondition f4;
    f4.airspeed = 20;
    f4.alphaDeg = 4;
    PointResult ps = T::run("panel3d", ac, f4, {});
    T::rel("крыло, решатель panel3d: CL = CL прямого расчёта", ps.coeffs.CL, c4, 1e-6);
    T::near("крыло, решатель panel3d: Cm(ПК) / CL = −1/4", ps.coeffs.Cm / ps.coeffs.CL, -0.25, 0.02);
    T::near("крыло, решатель panel3d: Cl, Cn, CY при β = 0", std::abs(ps.coeffs.Cl) + std::abs(ps.coeffs.Cn) + std::abs(ps.coeffs.CY), 0, 1e-6);
}

// крыло с V 44° (как V-оперение) и крыло + горизонтальное оперение вне следа: против невязкого VLM с поправкой толщины 2D
double thickness2D(const std::string& af) {
    Aircraft none;
    FlightCondition f;
    f.airspeed = 20;
    f.alphaDeg = 4;
    PointResult p = T::run("panel2d", none, f, {{"airfoil", af}, {"viscous", "0"}, {"field", "0"}, {"panels", "200"}});
    return p.coeffs.CL / (2 * kPi * deg2rad(4));
}
void configurations() {
    VT_SECTION("Крыло V 44° и крыло + оперение: против VLM × толщина 2D");
    FlightCondition f4, fm;
    f4.airspeed = fm.airspeed = 20;
    f4.alphaDeg = 4;
    fm.alphaDeg = -4;
    {
        Aircraft ac;
        LiftingSurface s;
        s.id = "v";
        WingSection a, b;
        a.chord = b.chord = 1;
        a.airfoil.name = b.airfoil.name = "NACA 0010";
        b.leadingEdge = {0, 3 * std::cos(deg2rad(44)), 3 * std::sin(deg2rad(44))};
        s.sections = {a, b};
        ac.surfaces = {s};
        ac.refArea = 6; ac.refChord = 1; ac.refSpan = 6;
        const double k = thickness2D("NACA 0010");
        const double p = T::run("panel3d", ac, f4, {}).coeffs.CL - T::run("panel3d", ac, fm, {}).coeffs.CL;
        const double v = T::run("vlm", ac, f4, {{"viscous", "0"}}).coeffs.CL - T::run("vlm", ac, fm, {{"viscous", "0"}}).coeffs.CL;
        char nm[160];
        std::snprintf(nm, sizeof nm, "крыло V 44°, λ 6, NACA 0010: CLα панелей / CLα VLM против 2D %.4f", k);
        T::rel(nm, p / v, k, 0.03);
        // корень с зазором 9 мм (как у V-оперения tilt-tri) сшивается: тот же результат
        Aircraft g = ac;
        g.surfaces[0].sections[0].leadingEdge.y = 0.009;
        g.surfaces[0].sections[1].leadingEdge.y += 0.009;
        const double pg = T::run("panel3d", g, f4, {}).coeffs.CL - T::run("panel3d", g, fm, {}).coeffs.CL;
        T::rel("крыло V 44°, корень в 9 мм от плоскости: CLα как без зазора", pg, p, 0.02);
    }
    {
        Aircraft ac;
        for (auto [id, x, z, span, c] : {std::tuple{"wing", 0.0, 0.0, 8.0, 1.0}, std::tuple{"tail", 4.0, 0.6, 3.0, 0.6}}) {
            LiftingSurface s;
            s.id = id;
            WingSection a, b;
            a.leadingEdge = {x, 0, z};
            a.chord = c;
            a.airfoil.name = "NACA 0012";
            b = a;
            b.leadingEdge.y = span / 2;
            s.sections = {a, b};
            ac.surfaces.push_back(s);
        }
        ac.refArea = 8; ac.refChord = 1; ac.refSpan = 8;
        const PointResult p = T::run("panel3d", ac, f4, {}), v = T::run("vlm", ac, f4, {{"viscous", "0"}});
        const double k = thickness2D("NACA 0012");
        T::truth("крыло + оперение на 0.6 c выше: статус Ok, след не задевает", p.status == Status::Ok && T::scalar(p, "panel3d_wake_near") == 0);
        T::rel("крыло + оперение: CL панелей / CL VLM против 2D", p.coeffs.CL / v.coeffs.CL, k, 0.03);
        T::rel("крыло + оперение: Cm(ПК крыла) панелей / Cm VLM против 2D", p.coeffs.Cm / v.coeffs.Cm, k, 0.05);
    }
    {
        // крыло λ 8 сквозь фюзеляж-эллипсоид (длина 4, радиус 0,3 = 0,075 размаха): корень обрезается по поверхности.
        // Теория крыло–фюзеляж (Шлихтинг, Multhopp): при d/b 0,075 подъёмная сила почти та же, что у крыла
        // без фюзеляжа (K_W+B ≈ 1 − 0,1…+0,02). До обрезки было −14 % и не сходилось при сгущении.
        Aircraft ac;
        LiftingSurface s;
        s.id = "wing";
        s.mirrorY = true;
        WingSection a, b;
        a.leadingEdge = {1.0, 0, 0};
        a.chord = 1;
        a.airfoil.name = "NACA 0012";
        b = a;
        b.leadingEdge.y = 4;
        s.sections = {a, b};
        ac.surfaces = {s};
        Body bd;
        bd.id = "fus";
        bd.shape = SectionShape::Revolution;
        for (int i = 0; i <= 60; ++i) {
            const double x = 4 * (1 - std::cos(kPi * i / 60)) / 2;
            const double r = 0.3 * std::sqrt(std::max(0.0, 1 - std::pow(x / 2 - 1, 2)));
            BodyStation st;
            st.x = x;
            st.halfWidth = st.zTop = r;
            st.zBottom = -r;
            bd.stations.push_back(st);
        }
        bd.origin = {-0.5, 0, 0};
        ac.bodies = {bd};
        ac.refArea = 8; ac.refChord = 1; ac.refSpan = 8;
        const PointResult wb = T::run("panel3d", ac, f4, {});
        const PointResult w = T::run("panel3d", ac, f4, {{"bodies", "0"}});
        const PointResult wf = T::run("panel3d", ac, f4, {{"nSpan", "18"}, {"nAround", "28"}, {"nAxial", "48"}});
        T::truth("крыло сквозь фюзеляж: статус Ok, пересечений нет, след чист",
                 wb.status == Status::Ok && T::scalar(wb, "panel3d_removed_inside") == 0 && T::scalar(wb, "panel3d_wake_near") == 0);
        T::truth("крыло сквозь фюзеляж: панели тела под корнем убраны как стык", T::scalar(wb, "panel3d_junction_removed") > 0);
        T::within("крыло сквозь фюзеляж: CL(крыло+тело) / CL(крыло)", wb.coeffs.CL / w.coeffs.CL, 0.94, 1.02);
        const PointResult wff = T::run("panel3d", ac, f4, {{"bodies", "0"}, {"nSpan", "18"}});
        // сгущение (nSpan 18, 28×48 по телу): отношение остаётся в полосе теории, сдвиг 1,3 %
        T::within("крыло сквозь фюзеляж, сетка гуще: CL(крыло+тело) / CL(крыло)", wf.coeffs.CL / wff.coeffs.CL, 0.94, 1.02);
        T::rel("крыло сквозь фюзеляж: отношение при сгущении сетки", wf.coeffs.CL / wff.coeffs.CL, wb.coeffs.CL / w.coeffs.CL, 0.02);
    }
    {
        // мотогондола-эллипсоид (радиус 0,15 хорды) на полуразмахе 2 проходит сквозь крыло λ 8: станции крыла ставятся
        // по границам гондолы. Тонкое тело почти не меняет подъёмную силу (d/b 0,04): CL ≈ CL крыла без гондолы.
        // Гондола, выходящая за ЗК, — стык по ЗК не поддерживается: отказ без чисел
        auto wingNacelle = [](double len) {
            Aircraft ac;
            LiftingSurface s;
            s.id = "wing";
            s.mirrorY = true;
            WingSection a, b;
            a.chord = 1;
            a.airfoil.name = "NACA 0012";
            b = a;
            b.leadingEdge.y = 4;
            s.sections = {a, b};
            ac.surfaces = {s};
            Body bd;
            bd.id = "nac";
            bd.mirrorY = true;
            bd.shape = SectionShape::Revolution;
            for (int i = 0; i <= 40; ++i) {
                const double x = len * (1 - std::cos(kPi * i / 40)) / 2;
                const double r = 0.15 * std::sqrt(std::max(0.0, 1 - std::pow(2 * x / len - 1, 2)));
                BodyStation st;
                st.x = x;
                st.halfWidth = st.zTop = r;
                st.zBottom = -r;
                bd.stations.push_back(st);
            }
            bd.origin = {-0.5, 2, 0};
            ac.bodies = {bd};
            ac.refArea = 8; ac.refChord = 1; ac.refSpan = 8;
            return ac;
        };
        const Aircraft ac = wingNacelle(1.3);   // гондола от −0,5 до 0,8 хорды
        const PointResult p = T::run("panel3d", ac, f4, {}), w = T::run("panel3d", ac, f4, {{"bodies", "0"}});
        const PointResult pf = T::run("panel3d", ac, f4, {{"nSpan", "18"}, {"nAround", "28"}, {"nAxial", "48"}}),
                          wf = T::run("panel3d", ac, f4, {{"bodies", "0"}, {"nSpan", "18"}});
        T::truth("гондола сквозь крыло: статус Ok, пересечений и следа у частей нет, стык построен",
                 p.status == Status::Ok && T::scalar(p, "panel3d_removed_inside") == 0 && T::scalar(p, "panel3d_wake_near") == 0 &&
                     T::scalar(p, "panel3d_junction_removed") > 0);
        T::within("гондола сквозь крыло: CL(крыло+гондолы) / CL(крыло)", p.coeffs.CL / w.coeffs.CL, 0.97, 1.03);
        T::within("гондола сквозь крыло, сетка гуще: CL(крыло+гондолы) / CL(крыло)", pf.coeffs.CL / wf.coeffs.CL, 0.97, 1.03);
        const PointResult pl = T::run("panel3d", wingNacelle(1.7), f4, {});   // до 1,2 хорды: за ЗК
        T::truth("гондола за задней кромкой: NotConverged, коэффициентов нет",
                 pl.status == Status::NotConverged && pl.coeffs.filled == 0 && T::scalar(pl, "panel3d_pierced_at_te") > 0);
    }
    {
        // тонкая поверхность (кольца диполей на средней линии) = VLM: крыло λ 8
        Aircraft ac;
        LiftingSurface s;
        s.id = "wing";
        s.mirrorY = true;
        WingSection a, b;
        a.chord = 1;
        a.airfoil.name = "NACA 0012";
        b = a;
        b.leadingEdge.y = 4;
        s.sections = {a, b};
        ac.surfaces = {s};
        ac.refArea = 8; ac.refChord = 1; ac.refSpan = 8;
        const PointResult p = T::run("panel3d", ac, f4, {{"thin", "wing"}, {"nSpan", "24"}}), v = T::run("vlm", ac, f4, {{"viscous", "0"}});
        T::rel("тонкое крыло λ 8: CL против VLM", p.coeffs.CL, v.coeffs.CL, 0.03);
        T::rel("тонкое крыло λ 8: CD (индуктивное) против VLM", p.coeffs.CD, v.coeffs.CD, 0.06);
        T::rel("тонкое крыло λ 8: Cm против VLM", p.coeffs.Cm, v.coeffs.Cm, 0.05);
        // толстое крыло + тонкое оперение прямо в его следе (след проходит сквозь оперение): вклад оперения как в VLM
        Aircraft t = ac;
        LiftingSurface h = s;
        h.id = "tail";
        h.sections[0].leadingEdge = {4, 0, 0.24};
        h.sections[0].chord = h.sections[1].chord = 0.6;
        h.sections[1].leadingEdge = {4, 1.5, 0.24};
        t.surfaces.push_back(h);
        const PointResult pt = T::run("panel3d", t, f4, {}), pw = T::run("panel3d", ac, f4, {});
        const PointResult vt = T::run("vlm", t, f4, {{"viscous", "0"}});
        T::truth("крыло + оперение в следе: thin=auto делает оперение тонким, Ok",
                 pt.status == Status::Ok && T::scalar(pt, "panel3d_thin_auto") == 1);
        T::rel("крыло + оперение в следе: вклад оперения в CL против VLM", pt.coeffs.CL - pw.coeffs.CL, vt.coeffs.CL - v.coeffs.CL, 0.03);
        T::rel("крыло + оперение в следе: вклад оперения в Cm против VLM", pt.coeffs.Cm - pw.coeffs.Cm, vt.coeffs.Cm - v.coeffs.Cm, 0.03);
        T::truth("крыло + оперение в следе, thin=none: отказ", T::run("panel3d", t, f4, {{"thin", "none"}}).status == Status::NotConverged);
    }
}

void project() {
    VT_SECTION("Решатель panel3d: tilt-tri ред. 7.4");
    const Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    FlightCondition fc;
    fc.airspeed = 20;
    fc.alphaDeg = 4;
    PointResult pr = T::run("panel3d", ac, fc, {{"wings", "0"}});
    T::truth("panel3d tilt-tri, только тела: статус Ok", pr.status == Status::Ok);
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
    T::truth("panel3d квадрокоптер без тел и крыльев: InvalidInput", pq.status == Status::InvalidInput);
    // крыло + фюзеляж: корень обрезан по фюзеляжу, статус Ok; CL против VLM (без толщины и фюзеляжа) — согласие ±10 %
    {
        Aircraft a = ac;
        a.surfaces.resize(1);
        a.bodies.resize(1);
        const PointResult p = T::run("panel3d", a, fc, {}), v = T::run("vlm", a, fc, {{"viscous", "0"}});
        T::truth("panel3d tilt-tri, крыло + фюзеляж: статус Ok, стык построен",
                 p.status == Status::Ok && T::scalar(p, "panel3d_junction_removed") > 0);
        T::rel("panel3d tilt-tri, крыло + фюзеляж: CL против VLM", p.coeffs.CL, v.coeffs.CL, 0.10);
    }
    // крыло + фюзеляж + гондолы: хвосты гондол кончаются в 2 мм за ЗК — стык вдоль тонкой ЗК метод не держит (без
    // упрощения на густой сетке CL −7000). Хвост укорачивается до 10 % хорды перед ЗК: сетка сходится, CL почти как
    // у крыла с фюзеляжем (тонкие гондолы)
    {
        Aircraft a = ac;
        a.surfaces.resize(1);
        a.bodies.resize(2);
        Aircraft af = a;
        af.bodies.resize(1);
        const PointResult p = T::run("panel3d", a, fc, {}), w = T::run("panel3d", af, fc, {});
        const PointResult pf2 = T::run("panel3d", a, fc, {{"nSpan", "18"}, {"nAround", "28"}, {"nAxial", "48"}});
        bool warn = false;
        for (const auto& m : p.messages) warn = warn || (m.level == Message::Level::Warning && m.text.find("укорочен") != std::string::npos);
        T::truth("panel3d tilt-tri, крыло + фюзеляж + гондолы: Ok, хвост гондол укорочен с предупреждением",
                 p.status == Status::Ok && T::scalar(p, "panel3d_tail_shortened") == 1 && warn);
        T::within("panel3d tilt-tri, крыло + фюзеляж + гондолы: CL / CL(крыло + фюзеляж)", p.coeffs.CL / w.coeffs.CL, 0.95, 1.0);
        T::rel("panel3d tilt-tri, крыло + фюзеляж + гондолы: CL при сгущении сетки", pf2.coeffs.CL, p.coeffs.CL, 0.02);
        T::truth("panel3d tilt-tri, гондолы без упрощения (shortenTail=0): NotConverged",
                 T::run("panel3d", a, fc, {{"shortenTail", "0"}}).status == Status::NotConverged);
    }
    // полная модель: след корня крыла проходит в 2 см под корнем V-оперения. thin=auto: V-оперение считается тонким
    // (кольца диполей, след проходит сквозь него), подъёмная сила крыла переходит через фюзеляж (перемычка следа).
    // Сверка — сходимость по сетке и согласие с VLM (±10 %: VLM без толщины, его CLα V-оперения ниже оценки Хелмбольда)
    {
        PointResult p4 = T::run("panel3d", ac, fc, {}), v4 = T::run("vlm", ac, fc, {{"viscous", "0"}});
        bool info = false;
        for (const auto& m : p4.messages) info = info || m.text.find("vtail считается тонкой") != std::string::npos;
        T::truth("panel3d tilt-tri целиком: Ok, V-оперение тонкое (auto), перемычка следа за фюзеляжем",
                 p4.status == Status::Ok && T::scalar(p4, "panel3d_thin_auto") == 1 && T::scalar(p4, "panel3d_wake_bridges") == 1 && info);
        T::rel("panel3d tilt-tri целиком, α 4°: CL против VLM", p4.coeffs.CL, v4.coeffs.CL, 0.10);
        const PointResult p4f = T::run("panel3d", ac, fc, {{"nSpan", "15"}, {"nAround", "24"}, {"nAxial", "42"}});
        T::rel("panel3d tilt-tri целиком, α 4°: CL при сгущении сетки", p4f.coeffs.CL, p4.coeffs.CL, 0.02);
        T::near("panel3d tilt-tri целиком, α 4°: Cm при сгущении сетки", p4f.coeffs.Cm, p4.coeffs.Cm, 0.015);
        FlightCondition f8 = fc;
        f8.alphaDeg = 8;
        FlightCondition fm = fc;
        fm.alphaDeg = -2;
        const PointResult p8 = T::run("panel3d", ac, f8, {}), pm = T::run("panel3d", ac, fm, {});
        T::truth("panel3d tilt-tri целиком, α 8° и −2°: Ok", p8.status == Status::Ok && pm.status == Status::Ok);
        T::truth("panel3d tilt-tri целиком: Cmα < 0 (статически устойчив)", p8.coeffs.Cm < p4.coeffs.Cm && p4.coeffs.Cm < pm.coeffs.Cm);
        // без тонких поверхностей — прежний отказ
        PointResult pf = T::run("panel3d", ac, fc, {{"thin", "none"}});
        bool err = false;
        for (const auto& m : pf.messages) err = err || m.level == Message::Level::Error;
        T::truth("panel3d tilt-tri, thin=none: NotConverged (след крыла у V-оперения), коэффициентов нет",
                 pf.status == Status::NotConverged && err && pf.coeffs.filled == 0);
        PointResult pw = T::run("panel3d", ac, fc, {{"bodies", "0"}, {"thin", "none"}});
        T::truth("panel3d tilt-tri, только крылья, thin=none: след у корня V-оперения найден",
                 T::scalar(pw, "panel3d_wake_near") > 0 && pw.status == Status::NotConverged);
    }
    T::truth("panel3d tilt-tri, крыло отдельно: Ok", [&] {
        Aircraft w = ac;
        w.bodies.clear();
        w.surfaces.resize(1);
        return T::run("panel3d", w, fc, {}).status == Status::Ok;
    }());
}

}  // namespace

int main() {
    try {
        sphere();
        ellipsoid();
        sphereDirichlet();
        wing();
        configurations();
        project();
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_panel3d");
}
