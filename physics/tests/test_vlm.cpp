// Крыло (VLM) против независимых решений.
//  1) Эллиптическое крыло: CLα по Гельмбольду (λ любые) и по несущей линии (большие λ); e = 1 по Треффцу.
//  2) Прямоугольное крыло: несущая линия Глауэрта (ряд Фурье, решается здесь же) при больших λ.
//  3) Сходимость по сетке, симметрия, знак элерона, влияние земли (Визельсбергер).
#include <vector>

#include "support/check.hpp"
#include "vtol/physics/vlm.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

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
        T::rel(t + "CLα / Гельмбольд", CLa, helm, 0.02);
        if (AR >= 12) T::rel(t + "CLα / несущая линия", CLa, llt, AR >= 20 ? 0.02 : 0.03);
        const double e = r4.c.CL * r4.c.CL / (kPi * AR * r4.CDi);
        // плоское крыло: e ≤ 1 в теории; дискретизация даёт до +2 %
        T::within(t + "e по Треффцу", e, 0.98, 1.03);
        T::near(t + "CL(α=0) плоской пластины", r0.c.CL, 0, 1e-9);
    }

    VT_SECTION("Прямоугольное крыло: Глауэрт");
    for (double AR : {8.0, 12.0, 20.0}) {
        const double b = 3.0, c = b / AR;
        Aircraft ac = wing(b, c, false);
        Res r4 = run(ac, 4, vo), r0 = run(ac, 0, vo);
        const double CLa = (r4.c.CL - r0.c.CL) / deg2rad(4);
        const double g = glauertRect(AR);
        // несущая линия завышает CLα при малых λ (нет эффекта конечной хорды): допуск 4 % / 3 % / 2 %
        T::rel("прямоуг. λ=" + std::to_string(static_cast<int>(AR)) + ": CLα / Глауэрт", CLa, g,
               AR >= 20 ? 0.02 : (AR >= 12 ? 0.03 : 0.04));
        T::truth("прямоуг. λ=" + std::to_string(static_cast<int>(AR)) + ": CLα VLM ≤ несущей линии", CLa <= g * 1.005);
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
        ae.surfaces[0].controls.push_back({"aileron", 0.75, 0.5, 1.0, -25, 25, 0, 1});
        Res d = run(ae, 2, vo, 0, {{"aileron", 5.0}});
        T::truth("элерон +5° (правый ЗК вниз): Cl < 0", d.c.Cl < 0);
        Res d0 = run(ae, 2, vo);
        // поворот нормалей нелинеен (cos δ): малый симметричный остаток допустим
        T::near("элерон антисимметричен: ΔCL", d.c.CL - d0.c.CL, 0, 1e-3);
        // руль высоты как симметричный щиток: ЗК вниз — CL растёт, Cm (вокруг 1/4 САХ) отрицателен
        Aircraft af = ac;
        af.surfaces[0].controls.push_back({"flap", 0.75, 0.0, 1.0, -25, 25, 1, 0});
        Res f = run(af, 2, vo, 0, {{"flap", 5.0}});
        T::truth("щиток +5°: CL растёт", f.c.CL > d0.c.CL);
        T::truth("щиток +5°: Cm пикирующий", f.c.Cm < d0.c.Cm);
    }

    VT_SECTION("Влияние земли (метод зеркальных вихрей) против Визельсбергера");
    {
        const double b = 3.0, AR = 10, c = b / AR;
        Aircraft ac = wing(b, c, false);
        VlmOptions g = vo;
        Res free = run(ac, 4, vo);
        for (double hb : {0.1, 0.2, 0.4}) {
            g.groundZ = -hb * b;
            Res r = run(ac, 4, g);
            const double x = 16 * hb, phi = x * x / (1 + x * x);
            const double ratio = (r.CDi / (r.c.CL * r.c.CL)) / (free.CDi / (free.c.CL * free.c.CL));
            T::rel("h/b=" + std::to_string(hb).substr(0, 3) + ": CDi/CL² отн. свободного / Визельсбергер", ratio, phi, 0.12);
            T::truth("h/b=" + std::to_string(hb).substr(0, 3) + ": CL у земли больше", r.c.CL > free.c.CL);
        }
    }
    return T::finish("test_vlm");
}
