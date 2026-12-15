// Крыло (VLM) против независимых решений.
//  1) Эллиптическое крыло: CLα по Гельмбольду (λ любые) и по несущей линии (большие λ); e = 1 по Треффцу.
//  2) Прямоугольное крыло: несущая линия Глауэрта (ряд Фурье, решается здесь же) при больших λ.
//  3) Сходимость по сетке, симметрия, знак элерона, влияние земли (Визельсбергер).
#include <vector>

#include "support/check.hpp"
#include "support/project_json.hpp"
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
    VT_SECTION("Нормали плоского крыла с сужением и кривизной: без y-составляющей (как AVL, ось — размах в y–z)");
    {
        // раньше нормаль поворачивалась вокруг скошенного присоединённого вихря: у стреловидных по панели
        // отрезков (сужение) появлялась y-составляющая, и скольжение ложно меняло Γ (Clβ крыла −0,0002 при AVL +0,0075)
        Aircraft ac = taperedWing(8, 0.5);
        for (auto& sec : ac.surfaces[0].sections) { sec.airfoil.name = "NACA 4412"; sec.incidenceDeg = 2; }
        VlmModel m(ac, vo);
        double nyMax = 0;
        for (const auto& p : m.panels()) nyMax = std::max(nyMax, std::abs(p.nBase.y));
        T::near("max |n_y| по панелям (кривизна + установка 2°)", nyMax, 0, 1e-12);
    }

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
