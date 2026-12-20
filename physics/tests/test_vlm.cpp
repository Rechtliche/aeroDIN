// Крыло (VLM) против независимых решений.
//  1) Эллиптическое крыло: CLα по Гельмбольду (λ любые) и по несущей линии (большие λ); e = 1 по Треффцу.
//  2) Прямоугольное крыло: несущая линия Глауэрта (ряд Фурье, решается здесь же) при больших λ.
//  3) Сходимость по сетке, симметрия, знак элерона, влияние земли (Визельсбергер).
//  4) Стык поверхностей: киль на плите → предел отражения, крыло из двух поверхностей = одна.
//  5) Эффективность щитка CLδ/CLα против τ тонкого профиля (Глауэрт); узел панели на оси руля.
#include <tuple>
#include <vector>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/polardb.hpp"
#include "vtol/physics/vlm.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

// ControlSurface по полям (контракт может пополняться полями)
ControlSurface makeControl(const std::string& name, double hinge, double e0, double e1, double gSym, double gAnti) {
    ControlSurface c;
    c.name = name;
    c.hingeChordFrac = hinge;
    c.etaStart = e0;
    c.etaEnd = e1;
    c.minDeg = -25;
    c.maxDeg = 25;
    c.gainSym = gSym;
    c.gainAnti = gAnti;
    return c;
}

namespace {
Aircraft wing(double span, double c0, bool elliptic, int nSec = 41) {
    Aircraft ac;
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    for (int i = 0; i < nSec; ++i) {
        const double eta = elliptic ? std::sin(0.5 * kPi * i / (nSec - 1)) : static_cast<double>(i) / (nSec - 1);
        double c = elliptic ? c0 * std::sqrt(std::max(0.0, 1 - eta * eta)) : c0;
        if (elliptic && i == nSec - 1) c = 1e-4 * c0;
        WingSection s;
        s.leadingEdge = {0.25 * (c0 - c), eta * span / 2, 0};  // прямая линия четвертей хорд
        s.chord = c;
        s.airfoil.name = "NACA 0012";
        w.sections.push_back(s);
        if (!elliptic && nSec > 2 && i == 0) { /* прямоугольник: достаточно двух сечений */ }
    }
    if (!elliptic) { w.sections = {w.sections.front(), w.sections.back()}; }
    ac.surfaces.push_back(w);
    ac.refSpan = span;
    ac.refArea = elliptic ? kPi * span * c0 / 4 : span * c0;
    ac.refChord = ac.refArea / span;
    ac.refPoint = {0.25 * c0, 0, 0};
    return ac;
}


// Трапециевидное крыло: прямая линия четвертей хорд, без стреловидности и V, плоское (NACA 0012)
Aircraft taperedWing(double AR, double taper) {
    const double b = 2.0, S = b * b / AR, cr = 2 * S / (b * (1 + taper)), ct = taper * cr;
    Aircraft ac;
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    WingSection r, t;
    r.leadingEdge = {0, 0, 0};
    r.chord = cr;
    r.airfoil.name = "NACA 0012";
    t.leadingEdge = {0.25 * (cr - ct), b / 2, 0};
    t.chord = ct;
    t.airfoil.name = "NACA 0012";
    w.sections = {r, t};
    ac.surfaces.push_back(w);
    ac.refSpan = b;
    ac.refArea = S;
    ac.refChord = S / b;
    ac.refPoint = {0.25 * cr, 0, 0};
    return ac;
}

struct Res { Coefficients c; double CDi = 0; };
Res run(const Aircraft& ac, double alphaDeg, VlmOptions vo, double betaDeg = 0,
        const std::map<std::string, double>& ctl = {}) {
    vo.bodies = false;
    VlmModel m(ac, vo);
    const double V = 20, rho = 1.225, q = 0.5 * rho * V * V;
    const double a = deg2rad(alphaDeg), b = deg2rad(betaDeg);
    OnsetField on{freestreamDir(a, b) * V, {0, 0, 0}, ac.refPoint, {}};
    VlmSolution s = m.solve(on, m.controlsFrom(ctl), rho, 1.8e-5, 340, false);
    Res r;
    Wrench w = s.total;
    w.ref = ac.refPoint;
    r.c = coefficientsFrom(w, a, b, q, ac.refArea, ac.refChord, ac.refSpan);
    r.CDi = s.DiOverQ_trefftz / ac.refArea;
    return r;
}

// Несущая линия Глауэрта для прямоугольного крыла: Γ = 2bV Σ A_n sin nθ, n нечётные
double glauertRect(double AR, double a0 = 2 * kPi, int N = 60) {
    std::vector<std::vector<double>> M(N, std::vector<double>(N + 1));
    const double mu = a0 / (4 * AR);  // a0·c/(4b) при c = b/AR
    for (int i = 0; i < N; ++i) {
        const double th = 0.5 * kPi * (i + 1) / N;  // половина размаха (симметрия)
        for (int j = 0; j < N; ++j) {
            const int n = 2 * j + 1;
            M[i][j] = std::sin(n * th) * (mu * n + std::sin(th));
        }
        M[i][N] = mu * std::sin(th);  // α = 1 рад
    }
    for (int k = 0; k < N; ++k) {  // Гаусс
        int p = k;
        for (int i = k + 1; i < N; ++i) if (std::abs(M[i][k]) > std::abs(M[p][k])) p = i;
        std::swap(M[k], M[p]);
        for (int i = k + 1; i < N; ++i) {
            const double f = M[i][k] / M[k][k];
            for (int j = k; j <= N; ++j) M[i][j] -= f * M[k][j];
        }
    }
    std::vector<double> A(N);
    for (int k = N; k-- > 0;) {
        double s = M[k][N];
        for (int j = k + 1; j < N; ++j) s -= M[k][j] * A[j];
        A[k] = s / M[k][k];
    }
    return kPi * AR * A[0];
}
}  // namespace

int main() {
    VlmOptions vo;
    vo.nSpanWing = 30;
    vo.nChord = 8;

    VT_SECTION("Эллиптическое крыло");
    for (double AR : {4.0, 8.0, 12.0, 20.0}) {
        const double b = 3.0, c0 = 4 * b / (kPi * AR);
        Aircraft ac = wing(b, c0, true);
        Res r0 = run(ac, 0, vo), r4 = run(ac, 4, vo);
        const double CLa = (r4.c.CL - r0.c.CL) / deg2rad(4);
        const double helm = 2 * kPi * AR / (2 + std::sqrt(AR * AR + 4));
        const double llt = 2 * kPi / (1 + 2 / AR);
        const std::string t = "эллипт. λ=" + std::to_string(static_cast<int>(AR)) + ": ";
        // Гельмбольд — приближение теории несущей поверхности (у круглого крыла +2 % к точному решению):
        // ±2 % при λ ≥ 12, ±3 % при λ = 8, ±5 % при λ = 4
        T::rel(t + "CLα / Гельмбольд", CLa, helm, AR >= 12 ? 0.02 : (AR >= 8 ? 0.03 : 0.05));
        if (AR >= 12) T::rel(t + "CLα / несущая линия", CLa, llt, AR >= 20 ? 0.02 : 0.03);
        const double e = r4.c.CL * r4.c.CL / (kPi * AR * r4.CDi);
        // плоское крыло: e ≤ 1 в теории; дискретизация даёт до +2 %
        T::within(t + "e по Треффцу", e, 0.98, 1.03);
        T::near(t + "CL(α=0) плоской пластины", r0.c.CL, 0, 1e-9);
    }

    VT_SECTION("Нормаль панели = нормаль трёхмерной средней поверхности (аналитика)");
    {
        // Стреловидное сужающееся крыло, сечения повёрнуты вокруг носка (как geom::buildLattice).
        // Средняя поверхность M(y, ξ) = (x_le(y) + ξ c(y), y, c(y) z_c(ξ)) при установке 0;
        // ∂M/∂ξ × ∂M/∂y ∥ (−z_c', z_c'·(x_le' + ξ c') − c' z_c, 1).
        // Плоская пластина с установкой i: плоскость z = −(x − x_le(y)) tg i, нормаль ∥ (tg i, −x_le' tg i, 1).
        auto make = [](const char* af, double incDeg) {
            Aircraft ac;
            LiftingSurface w;
            w.id = "wing";
            w.role = SurfaceRole::Wing;
            WingSection r, t;
            r.leadingEdge = {0, 0, 0};
            r.chord = 1.0;
            t.leadingEdge = {0.4, 2.0, 0};
            t.chord = 0.4;
            r.airfoil.name = t.airfoil.name = af;
            r.incidenceDeg = t.incidenceDeg = incDeg;
            w.sections = {r, t};
            ac.surfaces.push_back(w);
            ac.refSpan = 4;
            ac.refArea = 2.8;
            ac.refChord = 0.7;
            ac.refPoint = {0.25, 0, 0};
            return ac;
        };
        const double xle1 = 0.2, c1 = -0.3;  // x_le', c' по размаху
        VlmOptions v = vo;
        v.bodies = false;
        v.nSpanWing = 10;
        v.nChord = 6;
        for (int cas = 0; cas < 2; ++cas) {
            const double inc = cas == 0 ? 5.0 : 0.0;
            const Aircraft ac = make(cas == 0 ? "NACA 0012" : "NACA 4412", inc);
            VlmModel m(ac, v);
            Airfoil a4412;
            a4412.name = "NACA 4412";
            const CamberLine cl = camberLine(airfoilCoordinates(a4412, 160));
            double errR = 0, errMirror = 0;
            for (const auto& st : m.strips()) {
                for (std::size_t j = 0; j < st.panels.size(); ++j) {
                    const VlmPanel& p = m.panels()[st.panels[j]];
                    const int nc = static_cast<int>(st.panels.size());
                    const double x0 = 0.5 * (1 - std::cos(kPi * j / nc)), x1 = 0.5 * (1 - std::cos(kPi * (j + 1) / nc));
                    const double xi = x0 + 0.75 * (x1 - x0);
                    Vec3 ref;
                    if (cas == 0) {
                        const double tg = std::tan(deg2rad(inc));
                        ref = Vec3{tg, -xle1 * tg, 1}.normalized();
                    } else {
                        const double zc = interp1(cl.x, cl.z, xi), dz = cl.slopeAt(xi);
                        ref = Vec3{-dz, dz * (xle1 + xi * c1) - c1 * zc, 1}.normalized();
                    }
                    if (st.side < 0) ref.y = -ref.y;
                    errR = std::max(errR, (p.nBase - ref).norm());
                    // зеркальная панель
                    for (const auto& s2 : m.strips())
                        if (s2.side == -st.side && std::abs(s2.spanCoord - st.spanCoord) < 1e-12) {
                            Vec3 nm = m.panels()[s2.panels[j]].nBase;
                            nm.y = -nm.y;
                            errMirror = std::max(errMirror, (nm - p.nBase).norm());
                        }
                }
            }
            const std::string t = cas == 0 ? "пластина, установка 5°: " : "NACA 4412, сужение и стреловидность: ";
            T::near(t + "max |n − n_аналит|", errR, 0, 1e-6);
            T::near(t + "max |n_лев − зеркало n_прав|", errMirror, 0, 1e-12);
        }
    }

    VT_SECTION("Круглое крыло: точное решение теории несущей поверхности");
    {
        // Kinner (1937), Jordan (AIAA J. 11, 1973): круглое крыло λ = 4/π, CLα = 1.790 1/рад
        const double b = 2.0, c0 = 2.0;
        Aircraft ac = wing(b, c0, true, 81);
        for (auto& s : ac.surfaces[0].sections) s.leadingEdge.x = 0.5 * (c0 - s.chord);  // круг: носок по окружности
        ac.refArea = kPi;
        ac.refChord = kPi / 2;
        for (int ns : {15, 30}) {
            VlmOptions v = vo;
            v.nSpanWing = ns;
            const double CLa = (run(ac, 2, v).c.CL - run(ac, 0, v).c.CL) / deg2rad(2);
            T::rel("круглое крыло, " + std::to_string(ns) + " полос: CLα / 1.790", CLa, 1.790, 0.005);
        }
    }

    VT_SECTION("Прямоугольное крыло: Глауэрт");
    std::vector<double> dev;
    for (double AR : {8.0, 12.0, 20.0}) {
        const double b = 3.0, c = b / AR;
        Aircraft ac = wing(b, c, false);
        Res r4 = run(ac, 4, vo), r0 = run(ac, 0, vo);
        const double CLa = (r4.c.CL - r0.c.CL) / deg2rad(4);
        const double g = glauertRect(AR);
        // Несущая линия у прямоугольного крыла завышает CLα (законцовка с конечной хордой): VLM ниже LLT,
        // разница убывает с ростом λ (λ=8: −5.4 %, 12: −3.6 %, 20: −2.0 %; сетка сошлась уже при 10 полосах).
        const std::string t = "прямоуг. λ=" + std::to_string(static_cast<int>(AR)) + ": ";
        T::within(t + "CLα / Глауэрт", CLa / g, AR >= 20 ? 0.975 : (AR >= 12 ? 0.96 : 0.94), 1.0);
        dev.push_back(1 - CLa / g);
    }
    T::truth("прямоуг.: отклонение от несущей линии убывает с ростом λ", dev[0] > dev[1] && dev[1] > dev[2]);
    {
        // 2D-предел: λ = 400, прямоугольное крыло → 2π с поправкой несущей линии
        Aircraft ac = wing(3.0, 3.0 / 400, false);
        const double CLa = (run(ac, 4, vo).c.CL - run(ac, 0, vo).c.CL) / deg2rad(4);
        T::rel("λ=400: CLα / (2π/(1+2/λ))", CLa, 2 * kPi / (1 + 2.0 / 400), 0.01);
    }

    VT_SECTION("Сходимость, симметрия, рули");
    {
        Aircraft ac = wing(3.0, 0.3, false);
        VlmOptions a = vo, bq = vo;
        a.nSpanWing = 20; a.nChord = 6;
        bq.nSpanWing = 40; bq.nChord = 12;
        const double c1 = run(ac, 4, a).c.CL, c2 = run(ac, 4, bq).c.CL;
        T::rel("сетка 20×6 → 40×12: CL(4°)", c1, c2, 0.01);
        Res s = run(ac, 5, vo);
        T::near("β = 0: CY", s.c.CY, 0, 1e-9);
        T::near("β = 0: Cl", s.c.Cl, 0, 1e-9);
        T::near("β = 0: Cn", s.c.Cn, 0, 1e-9);
        // элерон: правый ЗК вниз (anti > 0) — правая половина несёт больше, крен влево: Cl < 0 (знаки AVL)
        Aircraft ae = ac;
        ae.surfaces[0].controls.push_back(makeControl("aileron", 0.75, 0.5, 1.0, 0, 1));
        Res d = run(ae, 2, vo, 0, {{"aileron", 5.0}});
        T::truth("элерон +5° (правый ЗК вниз): Cl < 0", d.c.Cl < 0);
        Res d0 = run(ae, 2, vo);
        // поворот нормалей нелинеен (cos δ): малый симметричный остаток допустим
        T::near("элерон антисимметричен: ΔCL", d.c.CL - d0.c.CL, 0, 1e-3);
        // руль высоты как симметричный щиток: ЗК вниз — CL растёт, Cm (вокруг 1/4 САХ) отрицателен
        Aircraft af = ac;
        af.surfaces[0].controls.push_back(makeControl("flap", 0.75, 0.0, 1.0, 1, 0));
        Res f = run(af, 2, vo, 0, {{"flap", 5.0}});
        T::truth("щиток +5°: CL растёт", f.c.CL > d0.c.CL);
        T::truth("щиток +5°: Cm пикирующий", f.c.Cm < d0.c.Cm);
    }

    VT_SECTION("Глубокий срыв: точное решение по геометрическому углу, плавный переход 30…40°");
    {
        // прямоугольное крыло λ 6 (NACA 0012) в однородном потоке, вязкий расчёт, α 18…50°
        Aircraft ac = wing(3.0, 0.5, false, 2);
        ac.refArea = 1.5;
        ac.refChord = 0.5;
        ac.refSpan = 3.0;
        VlmOptions o = vo;
        o.nSpanWing = 16;
        o.nChord = 4;
        o.bodies = false;
        VlmModel m(ac, o);
        const double V = 20, rho = 1.225, q = 0.5 * rho * V * V;
        std::vector<double> cl;
        int itMax40 = 0, uncDeep = 0;
        double clMid40 = 0;
        for (int a = 18; a <= 50; ++a) {
            OnsetField on{freestreamDir(deg2rad(a), 0) * V, {0, 0, 0}, ac.refPoint, {}};
            const VlmSolution sl = m.solve(on, m.controlsFrom({}), rho, 1.8e-5, 340, true);
            Wrench w = sl.total;
            w.ref = ac.refPoint;
            cl.push_back(coefficientsFrom(w, deg2rad(a), 0, q, ac.refArea, ac.refChord, ac.refSpan).CL);
            if (a >= 41) { itMax40 = std::max(itMax40, sl.iterations); uncDeep += sl.unconvergedStrips; }
            if (a == 45) clMid40 = sl.stripCl[sl.stripCl.size() / 4];
        }
        double d2 = 0, d2deep = 0;
        int aWorst = 0;
        for (std::size_t i = 23; i + 1 < cl.size(); ++i) d2deep = std::max(d2deep, std::abs(cl[i + 1] - 2 * cl[i] + cl[i - 1]));
        for (std::size_t i = 1; i + 1 < cl.size(); ++i) std::printf("%s%.3f", i == 1 ? "     CL(19…49°): " : " ", cl[i]);
        std::printf("\n");
        // 25…49°: переход 30…40° и глубокий срыв (до 24° — обычный срыв по поляре, там излом от самой поляры)
        for (std::size_t i = 7; i + 1 < cl.size(); ++i) {
            const double d = std::abs(cl[i + 1] - 2 * cl[i] + cl[i - 1]);
            if (d > d2) { d2 = d; aWorst = 18 + static_cast<int>(i); }
        }
        std::printf("     наиб. |Δ²CL| %.4f при %d°\n", d2, aWorst);
        T::truth("α ≥ 41°: одна итерация (все полосы заданы точно)", itMax40 == 1);
        T::near("α ≥ 41°: несошедшихся полос", uncDeep, 0, 0);
        double gl, gd, gm;
        PolarDB::instance().eval(ac.surfaces[0].sections[0].airfoil, rho * V * 0.5 / 1.8e-5, V / 340, deg2rad(45), gl, gd, gm);
        T::near("α 45°: Cl полосы = поляра при геометрическом угле", clMid40, gl, 1e-9);
        T::near("α 41…49° (точное решение): наиб. |Δ²CL| на шаге 1°", d2deep, 0, 0.003);
        // до 40° полосы итерируются (вес w < 1): остаток зигзага ~0.01 по CL от допуска итераций, как и раньше
        // (на прежнем коде |Δ²CL| 0.012 на 25…43°)
        T::near("α 25…49°: наиб. |Δ²CL| на шаге 1° (с переходом)", d2, 0, 0.015);
    }

    VT_SECTION("Стык поверхностей: киль на плите (торцевой эффект), разрезанное крыло");
    {
        // Киль (хорда 0.15, высота 0.2, λ 1.33) корнем на горизонтальной плите в её плоскости симметрии.
        // Предел бесконечной плиты — метод отражения: киль вдвое большей высоты, сила на половину.
        // До исправления ядро вихрей между поверхностями (0.05 хорды плиты) снимало торцевой эффект:
        // плита 6×4 давала CYβ ×1.02 вместо ×1.54, а у плиты с хордой киля ответ зависел от сетки.
        auto sec = [](double x, double z, double c) {
            WingSection w;
            w.leadingEdge = {x, 0, z};
            w.chord = c;
            w.airfoil.name = "NACA 0012";
            return w;
        };
        const double c = 0.15, h = 0.2;
        LiftingSurface fin;
        fin.id = "fin";
        fin.role = SurfaceRole::VerticalTail;
        fin.mirrorY = false;
        fin.sections = {sec(0, 0, c), sec(0, h, c)};
        auto cy = [&](std::vector<LiftingSurface> ss, int nc, int nsp) {
            Aircraft a;
            a.surfaces = std::move(ss);
            a.refArea = c * h; a.refChord = c; a.refSpan = h; a.refPoint = {0, 0, 0};
            VlmOptions o = vo;
            o.nChord = nc; o.nSpanWing = nsp; o.nSpanOther = nsp;
            return run(a, 0, o, 2).c.CY;
        };
        auto plate = [&](double pc, double pb) {
            LiftingSurface p;
            p.id = "plate";
            p.role = SurfaceRole::HorizontalTail;
            WingSection r = sec(0, 0, pc), t = sec(0, 0, pc);
            t.leadingEdge.y = pb;
            p.sections = {r, t};
            return p;
        };
        const double iso = cy({fin}, 16, 16);
        LiftingSurface f2 = fin;
        f2.sections = {sec(0, -h, c), sec(0, h, c)};
        const double image = cy({f2}, 16, 32) / 2 / iso;
        double prev = 0;
        bool grow = true;
        int k = 0;
        for (auto [pc, pb, nc] : {std::tuple{3.0, 2.0, 16}, std::tuple{6.0, 4.0, 32}, std::tuple{10.0, 6.0, 48}}) {
            const double r = cy({plate(pc, pb), fin}, nc, nc == 48 ? 24 : 16) / iso;
            char nm[96];
            std::snprintf(nm, sizeof nm, "киль на плите %.0f×%.0f м: CYβ / CYβ без плиты", pc, 2 * pb);
            T::within(nm, r, 1.45, image * 1.005);
            grow = grow && r > prev;
            prev = r;
            if (++k == 3) T::rel("киль на плите 10×12 м: CYβ / предел отражения", r, image, 0.03);
        }
        T::truth("с ростом плиты торцевой эффект растёт к пределу отражения", grow);
        // плита с хордой киля: сходимость по полосам (было ×1.13 при 8 и ×1.20 при 32 полосах)
        const double r8 = cy({plate(c, 1.0), fin}, 8, 8), r32 = cy({plate(c, 1.0), fin}, 8, 32);
        T::rel("киль на плите с хордой киля: CYβ 8 полос / 32 полосы", r8, r32, 0.005);
        // Разрезанное крыло: то же прямоугольное крыло (λ 10) одной поверхностью и двумя (корень 0…0.6 м,
        // консоль 0.6…1.5 м) — сила одна и та же. Узлы разреза совпадают, ядра на стыке нет.
        Aircraft one = wing(3.0, 0.3, false);
        Aircraft two = one;
        LiftingSurface inner = one.surfaces[0], outer = one.surfaces[0];
        inner.sections[1].leadingEdge.y = 0.6;
        outer.id = "outer";
        outer.sections[0].leadingEdge.y = 0.6;
        two.surfaces = {inner, outer};
        VlmOptions o = vo;
        o.nChord = 8; o.nSpanWing = 24; o.nSpanOther = 36;
        VlmOptions o1 = o;
        o1.nSpanWing = 60;
        const Res r1 = run(one, 4, o1), r2 = run(two, 4, o);
        T::rel("крыло из двух поверхностей: CL(4°) / одна поверхность", r2.c.CL, r1.c.CL, 0.003);
        T::rel("крыло из двух поверхностей: CDi(4°) / одна поверхность", r2.CDi, r1.CDi, 0.01);
    }

    VT_SECTION("Эффективность руля против тонкого профиля (узел панели на оси руля)");
    {
        // Щиток на весь размах сдвигает угол нулевой подъёмной силы на τ·δ во всех сечениях, поэтому
        // в теории несущей линии CLδ/CLα = τ ровно; тонкий профиль (Глауэрт):
        // τ = 1 − (θ_h − sin θ_h)/π, cos θ_h = 1 − 2 x_h. У прямоугольного крыла λ = 20 несущая поверхность
        // отличается от несущей линии на доли процента (сетка 32 панели: h 0.7 +0.27 %, h 0.8 +0.20 %).
        // Без узла на оси (до исправления) панель отклонялась целиком или нет: при 4 панелях −39 % (h 0.7),
        // при 8 панелях −21 % (h 0.8), и ошибка не убывала с сеткой.
        for (double h : {0.7, 0.75, 0.8}) {
            Aircraft af = wing(20.0, 1.0, false);
            af.surfaces[0].controls.push_back(makeControl("flap", h, 0.0, 1.0, 1, 0));
            const double th = std::acos(1 - 2 * h), tau = 1 - (th - std::sin(th)) / kPi;
            double prevDev = 1e9;
            bool mono = true;
            for (int nc : {4, 8, 16}) {
                VlmOptions o = vo;
                o.nSpanWing = 20;
                o.nChord = nc;
                const double CLa = (run(af, 1, o).c.CL - run(af, -1, o).c.CL) / deg2rad(2);
                const double CLd = (run(af, 0, o, 0, {{"flap", 1.0}}).c.CL - run(af, 0, o, 0, {{"flap", -1.0}}).c.CL) / deg2rad(2);
                char nm[96];
                std::snprintf(nm, sizeof nm, "λ 20, ось %.2f, %2d панелей: (CLδ/CLα) / τ", h, nc);
                T::rel(nm, CLd / CLa, tau, nc == 4 ? 0.12 : (nc == 8 ? 0.06 : 0.02));
                const double dev = std::abs(CLd / CLa / tau - 1);
                mono = mono && dev < prevDev;
                prevDev = dev;
            }
            char nm[96];
            std::snprintf(nm, sizeof nm, "ось %.2f: ошибка CLδ убывает с сеткой 4 → 8 → 16", h);
            T::truth(nm, mono);
        }
        // Элерон на части размаха (η 0.62…0.93): полоса входила в руль целиком или нет — Clδ скакал с сеткой
        // (λ 8, 8×N: N = 8 +18 %, 16 −6 %, 20 −11 % к N = 90). С узлами на краях руля — сходится.
        {
            Aircraft aa = wing(8.0, 1.0, false);
            aa.surfaces[0].controls.push_back(makeControl("ail", 0.75, 0.62, 0.93, 0, 1));
            auto cld = [&](int nsp, int nc) {
                VlmOptions o = vo;
                o.nSpanWing = nsp;
                o.nChord = nc;
                return (run(aa, 0, o, 0, {{"ail", 1.0}}).c.Cl - run(aa, 0, o, 0, {{"ail", -1.0}}).c.Cl) / deg2rad(2);
            };
            const double ref = cld(90, 8);
            for (int nsp : {8, 12, 16, 20, 30}) {
                char nm[96];
                std::snprintf(nm, sizeof nm, "элерон λ 8, %2d полос: Clδ / (90 полос)", nsp);
                T::rel(nm, cld(nsp, 8), ref, 0.03);
            }
            // Несущая линия (ряд Фурье по всему размаху, ступенька угла τ·δ на элеронах; сошлась ±0.5 %):
            // λ 20, η 0.62…0.93: Cl/α_элерона = −0.598 1/рад. Несущая поверхность ниже: −2 % по CLα у
            // прямоугольного крыла λ 20 и потери у краёв руля (хорда 1 при размахе руля 3.1).
            Aircraft a20 = wing(20.0, 1.0, false);
            a20.surfaces[0].controls.push_back(makeControl("ail", 0.75, 0.62, 0.93, 0, 1));
            VlmOptions o = vo;
            o.nSpanWing = 40;
            o.nChord = 16;
            const double c20 = (run(a20, 0, o, 0, {{"ail", 1.0}}).c.Cl - run(a20, 0, o, 0, {{"ail", -1.0}}).c.Cl) / deg2rad(2);
            const double th = std::acos(1 - 2 * 0.75), tau = 1 - (th - std::sin(th)) / kPi;
            T::within("элерон λ 20: Clδ / несущая линия (−0.598·τ)", c20 / (-0.598 * tau), 0.92, 1.0);
        }
        // узлы по хорде: число панелей, узел точно на оси, без рулей — прежнее косинусное разбиение
        std::vector<ControlSurface> cs{makeControl("a", 0.8, 0, 1, 1, 0), makeControl("b", 0.65, 0, 1, 1, 0)};
        const auto u = vlmChordNodes(cs, 8, true);
        T::near("узлы с двумя осями: число панелей", double(u.size()) - 1, 8, 0);
        double d65 = 1, d80 = 1, mono = 1;
        for (std::size_t i = 0; i < u.size(); ++i) {
            d65 = std::min(d65, std::abs(u[i] - 0.65));
            d80 = std::min(d80, std::abs(u[i] - 0.8));
            if (i > 0 && !(u[i] > u[i - 1])) mono = 0;
        }
        T::near("узел на оси 0.65", d65, 0, 1e-15);
        T::near("узел на оси 0.80", d80, 0, 1e-15);
        T::truth("узлы возрастают, 0 и 1 на концах", mono == 1 && u.front() == 0 && u.back() == 1);
        const auto u0 = vlmChordNodes({}, 8, true);
        double e0 = 0;
        for (int j = 0; j <= 8; ++j) e0 = std::max(e0, std::abs(u0[j] - 0.5 * (1 - std::cos(kPi * j / 8))));
        T::near("без рулей: косинусное разбиение", e0, 0, 1e-15);
        const auto u1 = vlmChordNodes(cs, 1, true);
        T::truth("1 панель (Вайсингер): без узлов на осях", u1.size() == 2);
    }

    VT_SECTION("Влияние земли (метод зеркальных вихрей) против Визельсбергера");
    {
        // Визельсбергер (NACA TM 77, 1922): доля уменьшения индуктивного сопротивления
        // σ = (1 − 1.32 h/b) / (1.05 + 7.4 h/b), 0.033 < h/b < 0.25; φ = 1 − σ (при том же CL)
        const double b = 3.0, AR = 10, c = b / AR;
        Aircraft ac = wing(b, c, false);
        VlmOptions g = vo;
        Res free = run(ac, 4, vo);
        const double kFree = free.CDi / (free.c.CL * free.c.CL);
        for (double hb : {0.1, 0.2}) {
            g.groundZ = -hb * b;
            Res r = run(ac, 4, g);
            const double phi = 1 - (1 - 1.32 * hb) / (1.05 + 7.4 * hb);
            const double ratio = (r.CDi / (r.c.CL * r.c.CL)) / kFree;
            const std::string t = "h/b=" + std::to_string(hb).substr(0, 3) + ": ";
            T::rel(t + "CDi/CL² у земли / свободный — Визельсбергер", ratio, phi, 0.10);
            T::truth(t + "CL у земли больше", r.c.CL > free.c.CL);
        }
        g.groundZ = -0.4 * b;
        Res r = run(ac, 4, g);
        T::within("h/b=0.4: CDi/CL² у земли / свободный (слабое влияние)", (r.CDi / (r.c.CL * r.c.CL)) / kFree, 0.8, 1.0);
    }

    VT_SECTION("Теория несущей поверхности: tests/benchmarks/lifting_surface.json (независимый VLM интеграции)");
    {
        const std::string path = std::string(VTOL_DATA_DIR) + "/../tests/benchmarks/lifting_surface.json";
        T::Json bj;
        bool ok = true;
        try { bj = T::loadJson(path); } catch (const std::exception& e) { ok = false; std::printf("FAIL | %s\n", e.what()); }
        T::truth("эталон lifting_surface.json прочитан", ok);
        const double tolDef = bj["tolerance"]["CLalpha_rel_default_grid"].num(0.03);
        const double tolConv = bj["tolerance"]["CLalpha_rel_converged"].num(0.01);
        auto slope = [&](const Aircraft& ac, int ns, int nc) {
            VlmOptions v = vo;
            v.nSpanWing = ns;
            v.nChord = nc;
            return run(ac, 4, v).c.CL / deg2rad(4);  // плоское крыло: CL(0) = 0
        };
        for (const auto& c : bj["cases"].a) {
            const std::string pf = c["planform"].str();
            const double AR = c["AR"].num();
            const Aircraft ac = pf == "elliptic" ? wing(3.0, 4 * 3.0 / (kPi * AR), true) : taperedWing(AR, c["taper"].num(1));
            char nm[200];
            for (int llt = 0; llt < 2; ++llt) {
                const double ref = llt ? c["CLalpha_Weissinger_perRad"].num() : c["CLalpha_perRad"].num();
                const int nc = llt ? 1 : 8;
                const char* who = llt ? "llt (Вайсингер)" : "vlm";
                const double a30 = slope(ac, 30, nc), a60 = slope(ac, 60, nc), a120 = slope(ac, llt ? 120 : 100, nc);
                std::snprintf(nm, sizeof nm, "%s %s λ%g: CLα, сетка по умолчанию (30×%d)", who, pf.c_str(), AR, nc);
                T::rel(nm, a30, ref, tolDef);
                std::snprintf(nm, sizeof nm, "%s %s λ%g: CLα, сошедшаяся сетка (%d×%d)", who, pf.c_str(), AR, llt ? 120 : 100, nc);
                T::rel(nm, a120, ref, tolConv);
                // убывание ошибки при удвоении nSpan (или уже на уровне погрешности эталона)
                const double e30 = std::abs(a30 / ref - 1), e60 = std::abs(a60 / ref - 1), e120 = std::abs(a120 / ref - 1);
                const double floor = c["uncertainty_perRad"].num(0.015) / ref;
                std::snprintf(nm, sizeof nm, "%s %s λ%g: ошибка 30→60→100(120) полос %.4f→%.4f→%.4f убывает или ≤ погрешности эталона %.4f",
                              who, pf.c_str(), AR, e30, e60, e120, floor);
                T::truth(nm, (e60 <= e30 || e60 <= floor) && (e120 <= e60 || e120 <= floor));
            }
        }
    }
    return T::finish("test_vlm");
}
