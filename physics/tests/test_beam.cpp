// test_beam.cpp — собственные значения (eigen) и балочная модель (beam) против точных решений:
//  1) Якоби, обобщённая задача с вырожденной M, QR Фрэнсиса: известные корни многочлена, невязка ‖Ax − λx‖;
//  2) однородная консоль: частоты изгиба (βL)² √(EI/mL⁴), βL = 1.8751, 4.6941, 7.8548; кручения (2k−1)π/2·√(GJ/I L²);
//  3) статика: P·L³/3EI, q·L⁴/8EI, T·L/GJ; реакции заделки = интегрирование loads (та же нагрузка);
//  4) крыло Goland (EI 9.77e6, GJ 0.99e6, m 35.71 кг/м, I_EA 8.64 кг·м, ось 33 %, ЦТ 43 %): связанные частоты
//     изгиб–кручение против точного решения ОДУ (матричная экспонента, независимо от МКЭ), ω₁ — 7.66 Гц (Savino);
//  5) сечения: труба Ø25×1.5 при M 230 Н·м — σ 374.8 МПа (лист прочности пользователя), обшивка NACA 0012 —
//     площадь по интегралу толщины, Бредт для круга (J = 2πR³t) и прямоугольной трубы.
#include <cmath>
#include <complex>
#include <map>
#include <random>

#include "support/check.hpp"
#include "vtol/physics/beam.hpp"
#include "vtol/physics/eigen.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {
constexpr double kPi = 3.14159265358979323846;

// Прямая консоль вдоль +y длиной L, nStrip полос, хорда c, упругая ось на xea хорды, нормаль +z.
LoadsHalf straightHalf(double L, int nStrip, double c, double xea) {
    LoadsHalf h;
    h.key = "w";
    h.surfaceId = "w";
    for (int i = 0; i < nStrip; ++i) {
        LoadStrip s;
        s.width = L / nStrip;
        s.s = (i + 0.5) * s.width;
        s.chord = c;
        s.eSpan = {0, 1, 0};
        s.eNormal = {0, 0, 1};
        s.eChord = {1, 0, 0};
        s.axisPoint = {xea * c, s.s, 0};
        s.forcePoint = {0.25 * c, s.s, 0};
        h.strips.push_back(s);
    }
    h.rootPoint = {xea * c, 0, 0};
    return h;
}

LiftingSurface explicitSurface(double L, double c, double EI, double GJ, double m, double xcCg, double Icg, double xea) {
    LiftingSurface S;
    S.id = "w";
    WingSection a, b;
    a.leadingEdge = {0, 0, 0};
    a.chord = c;
    a.airfoil.name = "NACA 0012";
    b.leadingEdge = {0, L, 0};
    b.chord = c;
    b.airfoil.name = "NACA 0012";
    S.sections = {a, b};
    SurfaceStructure st;
    StructuralMember mb;
    mb.name = "beam";
    mb.kind = StructuralMember::Kind::Explicit;
    mb.sStart = 0;
    mb.sEnd = L;
    mb.EI = EI;
    mb.EIchord = 10 * EI;
    mb.GJ = GJ;
    mb.massPerLength = m;
    mb.inertiaPerLength = Icg;
    mb.xc = xcCg;
    st.members = {mb};
    st.elasticAxisXc = xea;
    st.massFromMembers = true;
    S.structure = st;
    return S;
}

void testEigen() {
    VT_SECTION("Собственные значения: Якоби, обобщённая задача, QR Фрэнсиса");
    {
        Matrix A(3, 3);
        const double v[3][3] = {{4, 1, 2}, {1, 3, 0}, {2, 0, 5}};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) A(i, j) = v[i][j];
        Matrix V;
        auto lam = symmetricEigen(A, V);
        // след и определитель: Σλ = 12, Πλ = det = 4·15 − 1·5 + 2·(−6) = 43
        T::near("Якоби: Σλ = след 12", lam[0] + lam[1] + lam[2], 12, 1e-12);
        T::near("Якоби: Πλ = det 43", lam[0] * lam[1] * lam[2], 43, 1e-10);
        double res = 0;
        for (int k = 0; k < 3; ++k)
            for (int i = 0; i < 3; ++i) {
                double s = 0;
                for (int j = 0; j < 3; ++j) s += A(i, j) * V(j, k);
                res = std::max(res, std::fabs(s - lam[k] * V(i, k)));
            }
        T::near("Якоби: невязка ‖Av − λv‖", res, 0, 1e-12);
    }
    {
        // K = diag(4, 9, 1), M = diag(1, 1, 0): ω² = 4, 9; третья DOF без массы отброшена
        Matrix K(3, 3), M(3, 3);
        K(0, 0) = 4;
        K(1, 1) = 9;
        K(2, 2) = 1;
        M(0, 0) = 1;
        M(1, 1) = 1;
        std::vector<double> w2;
        Matrix X;
        generalizedSymmetricEigen(K, M, w2, X);
        T::near("обобщённая: число конечных ω² при M без массы в DOF 3", static_cast<double>(w2.size()), 2, 0);
        T::near("обобщённая: ω²₁ = 4", w2.at(0), 4, 1e-12);
        T::near("обобщённая: ω²₂ = 9", w2.at(1), 9, 1e-12);
    }
    {
        // сопровождающая матрица (x − 1)(x − 2)(x² + 1)(x + 3) = x⁵ + 0x⁴ − 6x³ + 6x² − 7x + 6... считаем коэффициенты
        std::vector<std::complex<double>> roots = {1.0, 2.0, {0, 1}, {0, -1}, -3.0};
        std::vector<std::complex<double>> c{1.0};
        for (auto r : roots) {
            std::vector<std::complex<double>> n(c.size() + 1, 0.0);
            for (std::size_t i = 0; i < c.size(); ++i) {
                n[i] += c[i];
                n[i + 1] -= r * c[i];
            }
            c = n;
        }
        const std::size_t n = roots.size();
        Matrix A(n, n);
        for (std::size_t j = 0; j < n; ++j) A(0, j) = -c[j + 1].real();
        for (std::size_t i = 1; i < n; ++i) A(i, i - 1) = 1;
        std::vector<cplx> lam;
        T::truth("QR: сошёлся", realEigenvalues(A, lam));
        double worst = 0;
        for (auto r : roots) {
            double best = 1e9;
            for (auto l : lam) best = std::min(best, std::abs(l - r));
            worst = std::max(worst, best);
        }
        T::near("QR: корни (x−1)(x−2)(x²+1)(x+3)", worst, 0, 1e-10);
    }
    {
        // случайная 24×24: каждое λ — с вектором, ‖Ax − λx‖ мала
        std::mt19937 rng(7);
        std::uniform_real_distribution<double> U(-1, 1);
        const std::size_t n = 24;
        Matrix A(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) = U(rng);
        std::vector<cplx> lam;
        T::truth("QR 24×24: сошёлся", realEigenvalues(A, lam));
        double tr = 0, sl = 0, worst = 0;
        for (std::size_t i = 0; i < n; ++i) tr += A(i, i);
        for (auto l : lam) {
            sl += l.real();
            auto x = eigenvectorFor(A, l);
            double r = 0;
            for (std::size_t i = 0; i < n; ++i) {
                cplx s = 0;
                for (std::size_t j = 0; j < n; ++j) s += A(i, j) * x[j];
                r += std::norm(s - l * x[i]);
            }
            worst = std::max(worst, std::sqrt(r));
        }
        T::near("QR 24×24: Σλ = след", sl, tr, 1e-10);
        T::near("QR 24×24: max ‖Ax − λx‖ (обратная итерация)", worst, 0, 1e-8);
    }
}

void testUniformCantilever() {
    VT_SECTION("Однородная консоль: частоты и статика против точных формул");
    const double L = 2.0, c = 0.3, EI = 400, GJ = 150, m = 0.8, Icg = 0.004;
    LoadsHalf h = straightHalf(L, 20, c, 0.3);
    // ЦТ на оси (xcCg = xea) — изгиб и кручение не связаны
    LiftingSurface S = explicitSurface(L, c, EI, GJ, m, 0.3, Icg, 0.3);
    BeamHalf b = buildBeam(h, S, {});
    auto modes = beamModes(b, 8);
    const double beta[3] = {1.875104068711961, 4.694091132974175, 7.854757438237613};
    int ib = 0, it = 0;
    for (const auto& md : modes) {
        if (md.torsionEnergyFraction < 0.5 && ib < 3) {
            const double ref = beta[ib] * beta[ib] * std::sqrt(EI / (m * std::pow(L, 4)));
            T::rel("изгиб, тон " + std::to_string(ib + 1) + " (20 элементов)", md.omega, ref, ib == 0 ? 1e-6 : ib == 1 ? 5e-5 : 3e-4);
            ++ib;
        } else if (md.torsionEnergyFraction > 0.5 && it < 2) {
            const double ref = (2 * it + 1) * kPi / 2 * std::sqrt(GJ / (Icg * L * L));
            T::rel("кручение, тон " + std::to_string(it + 1) + " (линейный элемент, 20)", md.omega, ref, it == 0 ? 2e-3 : 1e-2);
            ++it;
        }
    }
    T::truth("найдены 3 тона изгиба и 2 кручения", ib == 3 && it == 2);
    // статика: сила P на конце по +z в оси; равномерная q; момент T на конце
    {
        const double P = 10;
        LoadsHalf hl = h;
        PointLoad pl;
        pl.s = L;
        pl.point = {0.3 * c, L, 0};
        pl.force = {0, 0, P};
        hl.loads = {pl};
        BeamStatic st = beamStatic(b, hl);
        T::rel("прогиб конца от силы P: P·L³/3EI", st.tipW, P * std::pow(L, 3) / (3 * EI), 1e-10);
        T::rel("реакция заделки: изгиб P·L (знак loads)", st.rootBending, P * L, 1e-10);
        T::rel("реакция заделки: перерезывающая P", st.rootShear, P, 1e-10);
    }
    {
        const double q = 5;
        LoadsHalf hl = h;
        for (auto& s : hl.strips) {
            s.force = {0, 0, q * s.width};
            s.forcePoint = s.axisPoint;
        }
        BeamStatic st = beamStatic(b, hl);
        // полоса = сила в середине полосы → для 20 полос малая ошибка дискретизации нагрузки
        T::rel("прогиб конца от равномерной q: q·L⁴/8EI", st.tipW, q * std::pow(L, 4) / (8 * EI), 2e-3);
        HalfLoads il = integrateHalf(hl.strips, {}, h.rootPoint);
        T::rel("реакция заделки = корневой изгиб loads", st.rootBending, il.rootBending, 1e-10);
        T::near("кручение от силы на оси = 0", st.tipPhiDeg, 0, 1e-12);
    }
    {
        const double Tq = 3;
        LoadsHalf hl = h;
        PointLoad pl;
        pl.s = L;
        pl.point = {0.3 * c, L, 0};
        pl.moment = {0, Tq, 0};  // + к кабрированию у правой половины (вокруг +y)
        hl.loads = {pl};
        BeamStatic st = beamStatic(b, hl);
        T::rel("закрутка конца от момента T: T·L/GJ", st.phi.back(), Tq * L / GJ, 1e-10);
        T::rel("реакция заделки: кручение T (знак loads)", st.rootTorsion, Tq, 1e-10);
        // сила впереди оси на d вызывает кабрирование F·d
        LoadsHalf h2 = h;
        PointLoad p2;
        p2.s = L;
        p2.point = {0.3 * c - 0.05, L, 0};
        p2.force = {0, 0, 4};
        h2.loads = {p2};
        BeamStatic s2 = beamStatic(b, h2);
        T::rel("сила 4 Н на 0.05 м впереди оси: закрутка 0.2·L/GJ", s2.phi.back(), 0.2 * L / GJ, 1e-10);
        HalfLoads il = integrateHalf({}, h2.loads, h.rootPoint);
        (void)il;
    }
    // левая половина (eSpan = −y): те же числа
    {
        LoadsHalf hl = h;
        hl.key = "w:left";
        hl.side = -1;
        for (auto& s : hl.strips) {
            s.eSpan = {0, -1, 0};
            s.axisPoint.y = -s.axisPoint.y;
            s.forcePoint.y = -s.forcePoint.y;
        }
        BeamHalf bl = buildBeam(hl, S, {});
        auto ml = beamModes(bl, 1);
        T::rel("левая половина: тот же первый тон", ml.at(0).omega, modes.at(0).omega, 1e-12);
        PointLoad pl;
        pl.s = L;
        pl.point = {0.3 * c - 0.05, -L, 0};
        pl.force = {0, 0, 4};
        hl.loads = {pl};
        BeamStatic st = beamStatic(bl, hl);
        T::rel("левая половина: сила впереди оси — закрутка того же знака (кабрирование)", st.phi.back(), 0.2 * L / GJ, 1e-10);
    }
    // точечная масса на конце: ω₁ по Рэлею–Ритцу с точной формой — сверка с табличным решением
    // (масса M = m·L: λ⁴ корень 1 + cos λ ch λ + μλ(cos λ sh λ − sin λ ch λ) = 0, μ = 1 → λ = 1.24792)
    {
        LoadsHalf hl = h;
        LoadsMass lm;
        lm.mass = m * L;
        lm.point = {0.3 * c, L, 0};
        lm.s = L;
        hl.masses = {lm};
        BeamHalf bm = buildBeam(hl, S, {});
        auto mm = beamModes(bm, 1);
        // корень уравнения при μ = 1 — бисекцией здесь же
        auto f = [](double x) {
            return 1 + std::cos(x) * std::cosh(x) + x * (std::cos(x) * std::sinh(x) - std::sin(x) * std::cosh(x));
        };
        double a = 1.0, bb = 1.6;
        for (int i = 0; i < 200; ++i) {
            const double mid = 0.5 * (a + bb);
            (f(a) * f(mid) <= 0 ? bb : a) = mid;
        }
        const double lam = 0.5 * (a + bb);
        T::near("корень уравнения консоли с массой на конце (μ = 1)", lam, 1.24792, 5e-5);
        T::rel("консоль + масса m·L на конце: ω₁ = λ²√(EI/mL⁴)", mm.at(0).omega, lam * lam * std::sqrt(EI / (m * std::pow(L, 4))), 1e-5);
    }
}

// Точное решение связанной задачи изгиб–кручение однородной консоли (Goland 1945): y' = A·y,
// y = [w, w', w'', w''', φ, φ'], заделка w = w' = φ = 0, свободный конец w'' = w''' = φ' = 0.
double golandDet(double omega, double L, double EI, double GJ, double m, double xa, double Iea) {
    double A[6][6] = {};
    A[0][1] = A[1][2] = A[2][3] = 1;
    A[3][0] = m * omega * omega / EI;
    A[3][4] = -m * omega * omega * xa / EI;
    A[4][5] = 1;
    A[5][4] = -Iea * omega * omega / GJ;
    A[5][0] = m * xa * omega * omega / GJ;
    // expm(A·L): масштабирование и возведение в квадрат, ряд Тейлора 30 членов
    int sq = 0;
    double nrm = 0;
    for (auto& r : A)
        for (double v : r) nrm = std::max(nrm, std::fabs(v) * L);
    while (nrm > 0.5) { nrm /= 2; ++sq; }
    double B[6][6], E[6][6] = {}, Tm[6][6] = {};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) B[i][j] = A[i][j] * L / std::pow(2.0, sq);
    for (int i = 0; i < 6; ++i) E[i][i] = Tm[i][i] = 1;
    for (int k = 1; k <= 30; ++k) {
        double N[6][6] = {};
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
                for (int l = 0; l < 6; ++l) N[i][j] += Tm[i][l] * B[l][j] / k;
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) { Tm[i][j] = N[i][j]; E[i][j] += N[i][j]; }
    }
    for (int s = 0; s < sq; ++s) {
        double N[6][6] = {};
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
                for (int l = 0; l < 6; ++l) N[i][j] += E[i][l] * E[l][j];
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) E[i][j] = N[i][j];
    }
    const int rows[3] = {2, 3, 5}, cols[3] = {2, 3, 5};
    double D[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) D[i][j] = E[rows[i]][cols[j]];
    return D[0][0] * (D[1][1] * D[2][2] - D[1][2] * D[2][1]) - D[0][1] * (D[1][0] * D[2][2] - D[1][2] * D[2][0]) +
           D[0][2] * (D[1][0] * D[2][1] - D[1][1] * D[2][0]);
}

void testGoland() {
    VT_SECTION("Крыло Goland: связанные частоты МКЭ против точного решения ОДУ");
    const double L = 6.096, c = 1.8288, EI = 9.77e6, GJ = 0.99e6, m = 35.71, Iea = 8.64;
    const double xa = (0.43 - 0.33) * c;
    const double Icg = Iea - m * xa * xa;
    std::vector<double> exact;
    double prev = golandDet(1.0, L, EI, GJ, m, xa, Iea), wPrev = 1.0;
    for (double w = 1.25; w < 400 && exact.size() < 4; w += 0.25) {
        const double d = golandDet(w, L, EI, GJ, m, xa, Iea);
        if (d * prev < 0) {
            double a = wPrev, b = w, fa = prev;
            for (int i = 0; i < 80; ++i) {
                const double mid = 0.5 * (a + b), fm = golandDet(mid, L, EI, GJ, m, xa, Iea);
                if (fa * fm <= 0) b = mid;
                else { a = mid; fa = fm; }
            }
            exact.push_back(0.5 * (a + b));
        }
        prev = d;
        wPrev = w;
    }
    std::printf("Goland, точные ω: ");
    for (double w : exact) std::printf("%.3f ", w);
    std::printf("рад/с\n");
    T::truth("точное решение: найдено ≥ 3 корней", exact.size() >= 3);
    // опубликованное: первый тон 7.66 Гц = 48.13 рад/с (Savino et al., по arXiv 2611.12599, табл. Goland)
    if (!exact.empty()) T::rel("точное ω₁ против опубликованного 7.66 Гц", exact[0] / (2 * kPi), 7.66, 3e-3);
    T::truth("ω₁ связанный < несвязанного изгиба 3.516·√(EI/mL⁴) (ЦТ за осью)",
             !exact.empty() && exact[0] < 1.875104068711961 * 1.875104068711961 * std::sqrt(EI / (m * std::pow(L, 4))));
    LoadsHalf h = straightHalf(L, 24, c, 0.33);
    LiftingSurface S = explicitSurface(L, c, EI, GJ, m, 0.43, Icg, 0.33);
    BeamHalf b = buildBeam(h, S, {});
    auto modes = beamModes(b, 4);
    T::rel("масса половины в модели = m·L", b.massTotal, m * L, 1e-12);
    for (std::size_t k = 0; k < 3 && k < exact.size(); ++k)
        T::rel("Goland МКЭ 24 эл.: ω" + std::to_string(k + 1) + " = точное", modes.at(k).omega, exact[k], k < 2 ? 2e-3 : 5e-3);
}

void testSections() {
    VT_SECTION("Сечения: труба, обшивка (Бредт), прямоугольная труба");
    std::vector<StructuralMaterial> mats(1);
    mats[0].id = "cf";
    mats[0].E = 100e9;
    mats[0].G = 5e9;
    mats[0].density = 1550;
    Airfoil af;
    af.name = "NACA 0012";
    StructuralMember t;
    t.kind = StructuralMember::Kind::Tube;
    t.material = "cf";
    t.outerDiameter = 0.025;
    t.wall = 0.0015;
    MemberSection ms = memberSection(t, mats, 0.3, af);
    const double I = kPi / 64 * (std::pow(0.025, 4) - std::pow(0.022, 4));
    T::rel("труба Ø25×1.5: I = π(D⁴−d⁴)/64", ms.EI / 100e9, I, 1e-12);
    // лист прочности: σ = M·r/I при M 230 Н·м — 374.8 МПа
    T::rel("труба Ø25×1.5, M 230 Н·м: σ = E·κ·r (лист прочности 374.8 МПа)", 100e9 * (230 / ms.EI) * ms.zMax / 1e6, 374.8, 1e-3);
    T::rel("труба: GJ = G·2I", ms.GJ, 5e9 * 2 * I, 1e-12);
    // обшивка — весь контур NACA 0012 (замкнутая кромка, −0.1036x⁴): площадь = 2·5t·∫(0.2969√x − 0.126x − 0.3516x²
    // + 0.2843x³ − 0.1036x⁴)dx = 10t·0.068088 = 0.081706·c² при t = 0.12
    StructuralMember sk;
    sk.kind = StructuralMember::Kind::Skin;
    sk.material = "cf";
    sk.wall = 0.001;
    sk.xcFront = 0;
    sk.xcRear = 1;
    const double c = 0.4;
    MemberSection ss = memberSection(sk, mats, c, af);
    // Бредт: J = 4A²t/s → A = √(J·s/(4t)); s = area/t
    const double Sper = ss.area / sk.wall, A = std::sqrt(ss.GJ / 5e9 * Sper / (4 * sk.wall));
    const double aRef = 10 * 0.12 * (0.2969 * 2 / 3 - 0.126 / 2 - 0.3516 / 3 + 0.2843 / 4 - 0.1036 / 5);
    T::rel("обшивка NACA 0012: площадь контура (интеграл толщины)", A / (c * c), aRef, 3e-3);
    {
        // длина обвода по формуле NACA 0012 (замкнутая кромка), 20000 точек на сторону с косинусным шагом
        double per = 0, xp = 0, yp = 0;
        for (int i = 1; i <= 20000; ++i) {
            const double x = 0.5 * (1 - std::cos(kPi * i / 20000.0));
            const double y = 5 * 0.12 * (0.2969 * std::sqrt(x) - 0.126 * x - 0.3516 * x * x + 0.2843 * x * x * x - 0.1036 * x * x * x * x);
            per += std::hypot(x - xp, y - yp);
            xp = x;
            yp = y;
        }
        T::rel("обшивка NACA 0012: длина обвода (по формуле профиля)", Sper / c, 2 * per, 3e-3);
    }
    // прямоугольная труба 20×10×1 мм: Бредт J = 4·(19·9)²·1/(2·(19+9)) мм⁴
    StructuralMember rt;
    rt.kind = StructuralMember::Kind::RectTube;
    rt.material = "cf";
    rt.width = 0.020;
    rt.height = 0.010;
    rt.wall = 0.001;
    MemberSection rs = memberSection(rt, mats, c, af);
    T::rel("прямоугольная труба 20×10×1: J по Бредту", rs.GJ / 5e9, 4 * std::pow(19e-3 * 9e-3, 2) * 1e-3 / (2 * (28e-3)), 1e-12);
    T::rel("прямоугольная труба: I = (wh³ − wᵢhᵢ³)/12", rs.EI / 100e9, (0.02 * 1e-6 - 0.018 * 512e-9) / 12, 1e-12);
    // нет материала — понятная ошибка
    StructuralMember bad = t;
    bad.material = "steel";
    bool threw = false;
    try { memberSection(bad, mats, c, af); } catch (const std::exception&) { threw = true; }
    T::truth("нет материала — исключение с текстом", threw);
}
}  // namespace

int main() {
    testEigen();
    testUniformCantilever();
    testGoland();
    testSections();
    return T::finish("test_beam");
}
