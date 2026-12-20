
// Профиль 2D: невязкий панельный метод и вязкая модель против независимых эталонов.
//  1) Профиль Жуковского — точное решение (CL и Cp).
//  2) Теория тонкого профиля — α0 и Cm c/4 средних линий NACA 4-цифровых (интеграл считается здесь же).
//  3) XFOIL 6.99 — вязкие поляры NACA 4412 / 0012, Re 2e5…3e6 (tests/ref/xfoil).
//  4) Внешние поляры: база берёт загруженные данные вместо расчёта.
#include <algorithm>
#include <complex>
#include <map>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/polardb.hpp"

using namespace vtol;
using namespace vtol::physics;
using cd_t = std::complex<double>;
namespace T = vtol::test;

namespace {

// Жуковский: z = ζ + 1/ζ, окружность с центром μ = (−eps, delta), проходящая через ζ = 1.
struct Joukowski {
    double eps, delta, a, beta;
    double xLE = 0, yLE = 0, chord = 0, phi = 0;  // хорда и её наклон к оси x
    Joukowski(double e, double d) : eps(e), delta(d) {
        a = std::abs(cd_t(1 + eps, -delta));
        beta = std::asin(delta / a);
        // носок — самая дальняя от ЗК (x = 2) точка контура
        double best = 0;
        for (int i = 0; i < 20000; ++i) {
            cd_t z = map(kPi * 2 * i / 20000.0);
            double d2 = std::abs(z - cd_t(2, 0));
            if (d2 > best) { best = d2; xLE = z.real(); yLE = z.imag(); }
        }
        chord = best;
        phi = std::atan2(0 - yLE, 2 - xLE);
    }
    cd_t zeta(double th) const { return cd_t(-eps, delta) + a * std::exp(cd_t(0, th)); }
    cd_t map(double th) const { cd_t z = zeta(th); return z + 1.0 / z; }
    // в осях хорды: носок (0,0), ЗК (1,0)
    Pt2 chordFrame(double th) const {
        cd_t z = map(th) - cd_t(xLE, yLE);
        z *= std::exp(cd_t(0, -phi)) / chord;
        return {z.real(), z.imag()};
    }
    // α — угол атаки к хорде; поток к оси x под углом α + φ
    double clExact(double alpha) const { return 8 * kPi * a * std::sin(alpha + phi + beta) / chord; }
    double cpExact(double th, double alpha) const {
        const double ax = alpha + phi;
        const cd_t z = zeta(th), m(-eps, delta);
        const double G = 4 * kPi * a * std::sin(ax + beta);
        const cd_t W = std::exp(cd_t(0, -ax)) - a * a * std::exp(cd_t(0, ax)) / ((z - m) * (z - m)) +
                       cd_t(0, G / (2 * kPi)) / (z - m);
        const cd_t dz = 1.0 - 1.0 / (z * z);
        return 1 - std::norm(W / dz);
    }
    // контур Selig: от ЗК по верху к носку и по низу назад (θ: −β → вокруг)
    std::vector<Pt2> selig(int n) const {
        std::vector<Pt2> p;
        const double th0 = -beta;  // ζ = 1 (ЗК)
        for (int i = 0; i <= n; ++i) {
            // сгущение у носка и ЗК: равномерно по θ даёт сгущение у обеих кромок
            const double th = th0 + 2 * kPi * i / n;
            p.push_back(chordFrame(th));
        }
        return p;
    }
};

// worst: max |ΔCp| / допуск; допуск max(0.02, 3 % |Cp|), без 5 % хорды у ЗК и 0.5 % у носка.
// peak: |Cp_min(панели) − Cp_min(точно)| — ошибка пика разрежения у носка (без отбора точек).
struct JoukErr { double worst = 0, peak = 0; };
JoukErr joukowskiCase(double eps, double delta, double alphaDeg, int nPan, bool report) {
    Joukowski J(eps, delta);
    // плотный точный контур → перестроение, как для контура из файла пользователя
    std::vector<Pt2> pts = repanelAirfoil(J.selig(4000), nPan);
    PanelAirfoil pa(pts);
    const double al = deg2rad(alphaDeg);
    Airfoil2DPoint r = pa.solveInviscid(al);
    char nm[160];
    std::snprintf(nm, sizeof nm, "Жуковский eps=%.2f δ=%.2f α=%g°, %d панелей: CL", eps, delta, alphaDeg, nPan);
    const double clx = J.clExact(al);
    if (report) {
        if (std::abs(clx) < 1e-6) T::near(nm, r.cl, clx, 1e-3);
        else T::rel(nm, r.cl, clx, 0.02);
    }
    // Cp: в каждой контрольной точке — точное Cp ближайшей точки контура; допуск 0.02 или 2 % |Cp|
    std::vector<double> th, xs, ys;
    for (int i = 0; i < 40000; ++i) {
        double t = -J.beta + 2 * kPi * (i + 0.5) / 40000;
        Pt2 q = J.chordFrame(t);
        th.push_back(t); xs.push_back(q.x); ys.push_back(q.y);
    }
    double worst = 0, worstCp = 0, worstX = 0;
    for (std::size_t k = 0; k < r.x.size(); ++k) {
        // у ЗК точное Cp особое (острая кромка); у самого носка (x < 0.005: точка торможения и пик разрежения) Cp меняется на ~1 при сдвиге
        // вдоль дуги на 1e-3 c — сравнение «ближайшей точки» там некорректно
        if (r.x[k] > 0.95 || r.x[k] < 0.005) continue;
        std::size_t best = 0; double bd = 1e9;
        for (std::size_t i = 0; i < th.size(); ++i) {
            double d = std::hypot(xs[i] - r.x[k], ys[i] - r.y[k]);
            if (d < bd) { bd = d; best = i; }
        }
        const double ex = J.cpExact(th[best], al);
        const double e = std::abs(r.cp[k] - ex) / std::max(0.02, 0.03 * std::abs(ex));  // доля допуска
        if (e > worst) { worst = e; worstCp = r.cp[k] - ex; worstX = r.x[k]; }
    }
    std::snprintf(nm, sizeof nm, "Жуковский eps=%.2f δ=%.2f α=%g°, %d пан.: max|ΔCp|/допуск (x=%.3f, ΔCp=%+.3f)", eps,
                  delta, alphaDeg, nPan, worstX, worstCp);
    if (report && nPan >= 400) T::within(nm, worst, 0.0, 1.0);
    double cpMinNum = 1e9, cpMinEx = 1e9;
    for (double c : r.cp) cpMinNum = std::min(cpMinNum, c);
    for (double t : th) cpMinEx = std::min(cpMinEx, J.cpExact(t, al));
    JoukErr out;
    out.worst = worst;
    out.peak = std::abs(cpMinNum - cpMinEx);
    return out;
}

void joukowski(double eps, double delta, double alphaDeg) {
    // сходимость по сетке: ошибка Cp у носка уменьшается при сгущении, CL в допуске уже при 160 панелях
    const JoukErr e160 = joukowskiCase(eps, delta, alphaDeg, 160, true);  // CL; Cp у носка при 160 пан. ~±10 %
    const JoukErr e400 = joukowskiCase(eps, delta, alphaDeg, 400, true);
    const JoukErr e800 = joukowskiCase(eps, delta, alphaDeg, 800, true);
    char nm[200];
    std::snprintf(nm, sizeof nm, "Жуковский eps=%.2f δ=%.2f α=%g°: ошибка пика Cp 160→400→800 пан. %.4f→%.4f→%.4f убывает",
                  eps, delta, alphaDeg, e160.peak, e400.peak, e800.peak);
    // убывание; если ошибка уже на уровне 1e-3 (точность отсчёта пика), дальнейшее убывание не требуется
    T::truth(nm, (e400.peak < e160.peak || e160.peak < 1e-3) && (e800.peak < e400.peak || e400.peak < 1e-3));
    std::snprintf(nm, sizeof nm, "Жуковский eps=%.2f δ=%.2f α=%g°, 800 пан.: max|ΔCp|/допуск ≤ 400 пан. + 0.05", eps, delta,
                  alphaDeg);
    T::truth(nm, e800.worst <= e400.worst + 0.05);
}

// Тонкий профиль: интегралы по средней линии NACA mpxx (независимо от кода airfoil2d)
void thinAirfoil(const std::string& name, double m, double p) {
    const int N = 4000;
    double I0 = 0, A1 = 0, A2 = 0;
    for (int i = 0; i < N; ++i) {
        const double th = kPi * (i + 0.5) / N, x = 0.5 * (1 - std::cos(th));
        double dz = 0;
        if (m > 0) dz = x < p ? 2 * m / (p * p) * (p - x) : 2 * m / ((1 - p) * (1 - p)) * (p - x);
        I0 += dz * (std::cos(th) - 1) * kPi / N;
        A1 += 2 / kPi * dz * std::cos(th) * kPi / N;
        A2 += 2 / kPi * dz * std::cos(2 * th) * kPi / N;
    }
    const double a0 = -I0 / kPi, cm = kPi / 4 * (A2 - A1);
    PanelAirfoil pa(nacaCoordinates(name, 200));
    Airfoil2DPoint r0 = pa.solveInviscid(0), r2 = pa.solveInviscid(deg2rad(2));
    const double slope = (r2.cl - r0.cl) / deg2rad(2);
    const double a0p = -r0.cl / slope;
    T::near(name + ": α0, град (тонкий профиль)", rad2deg(a0p), rad2deg(a0), 0.3);
    T::near(name + ": Cm c/4 (тонкий профиль)", r0.cm, cm, 0.01);
}

struct Pol { std::map<int, std::array<double, 3>> pts; };
Pol readPol(const std::string& file) {
    MeasuredPolar m = parseXfoilPolar(T::readFile(file));
    Pol p;
    for (const auto& r : m.rows) p.pts[static_cast<int>(std::lround(r[0]))] = {r[1], r[2], r[3]};
    return p;
}

struct XfoilTol { double clMean, clMax, cdMeanRel, cmMean, clmaxAbs; bool stallKnownLow; double ratioLo, ratioHi; };

void xfoilCase(const std::string& af, const std::string& reTag, double Re, const XfoilTol& tol) {
    const std::string file = std::string(VTOL_PHYSICS_REF_DIR) + "/xfoil/naca" + af + "_" + reTag + ".pol";
    Pol x = readPol(file);
    PanelAirfoil pa(nacaCoordinates("NACA " + af, 160));
    ViscousOptions o;
    o.Re = Re;
    double sCl = 0, mCl = 0, sCd = 0, sCm = 0; int n = 0;
    double clmaxO = -9, clmaxX = -9; int aO = 0, aX = 0;
    for (int a = -4; a <= 20; ++a) {
        auto it = x.pts.find(a);
        if (it == x.pts.end()) continue;
        Airfoil2DPoint r = pa.solve(deg2rad(a), o);
        const auto& v = it->second;
        if (r.cl > clmaxO) { clmaxO = r.cl; aO = a; }
        if (v[0] > clmaxX) { clmaxX = v[0]; aX = a; }
        if (a <= 8) {
            sCl += std::abs(r.cl - v[0]); mCl = std::max(mCl, std::abs(r.cl - v[0]));
            sCd += std::abs(r.cd - v[1]) / v[1]; sCm += std::abs(r.cm - v[2]); ++n;
        }
    }
    const std::string h = "NACA " + af + " Re " + reTag + " vs XFOIL: ";
    T::near(h + "среднее |ΔCl|, α −4…8°", sCl / n, 0, tol.clMean);
    T::near(h + "max |ΔCl|, α −4…8°", mCl, 0, tol.clMax);
    T::near(h + "среднее |ΔCd|/Cd, α −4…8°", sCd / n, 0, tol.cdMeanRel);
    T::near(h + "среднее |ΔCm|, α −4…8°", sCm / n, 0, tol.cmMean);
    if (!tol.stallKnownLow) {
        T::near(h + "Cl max", clmaxO, clmaxX, tol.clmaxAbs);
        T::near(h + "α(Cl max), град", aO, aX, 2.0);
    } else {
        // известное ограничение модели (см. README): Cl max занижен; проверяем, что не хуже заявленного
        T::within(h + "Cl max / XFOIL (известное занижение)", clmaxO / clmaxX, tol.ratioLo, tol.ratioHi);
    }
}

// Толстые профили: отношение Cl наш / XFOIL, среднее по α 2…8° (известное завышение — фиксируем границы).
double thickClRatio(const std::string& af, const std::string& reTag, double Re) {
    Pol x = readPol(std::string(VTOL_PHYSICS_REF_DIR) + "/xfoil/naca" + af + "_" + reTag + ".pol");
    PanelAirfoil pa(nacaCoordinates("NACA " + af, 160));
    ViscousOptions o;
    o.Re = Re;
    double sum = 0;
    int n = 0;
    for (int a = 2; a <= 8; ++a) {
        auto it = x.pts.find(a);
        if (it == x.pts.end()) continue;
        sum += pa.solve(deg2rad(a), o).cl / it->second[0];
        ++n;
    }
    return n ? sum / n : std::nan("");
}

// То же для Cd, среднее по α 0…8° (занижение Cd толстых сечений — главная ошибка на малых Re).
double thickCdRatio(const std::string& af, const std::string& reTag, double Re) {
    Pol x = readPol(std::string(VTOL_PHYSICS_REF_DIR) + "/xfoil/naca" + af + "_" + reTag + ".pol");
    PanelAirfoil pa(nacaCoordinates("NACA " + af, 160));
    ViscousOptions o;
    o.Re = Re;
    double sum = 0;
    int n = 0;
    for (int a = 0; a <= 8; ++a) {
        auto it = x.pts.find(a);
        if (it == x.pts.end()) continue;
        sum += pa.solve(deg2rad(a), o).cd / it->second[1];
        ++n;
    }
    return n ? sum / n : std::nan("");
}

}  // namespace

int main() {
    try {
        VT_SECTION("Профиль Жуковского (точное решение)");
        joukowski(0.10, 0.00, 0.0);
        joukowski(0.10, 0.00, 6.0);
        joukowski(0.08, 0.08, 0.0);
        joukowski(0.08, 0.08, 5.0);
        joukowski(0.10, 0.10, 8.0);  // как в tests/benchmarks/joukowski.json (μ = −0.1 + 0.1i)

        VT_SECTION("Теория тонкого профиля");
        thinAirfoil("NACA 0012", 0, 0.4);
        thinAirfoil("NACA 2412", 0.02, 0.4);
        thinAirfoil("NACA 4412", 0.04, 0.4);
        thinAirfoil("NACA 6409", 0.06, 0.4);

        VT_SECTION("XFOIL 6.99, nCrit 9");
        xfoilCase("4412", "3e6", 3e6, {0.04, 0.07, 0.20, 0.02, 0.10, false, 0, 0});
        xfoilCase("4412", "1e6", 1e6, {0.04, 0.07, 0.20, 0.02, 0.10, false, 0, 0});
        xfoilCase("4412", "4e5", 4e5, {0.04, 0.07, 0.25, 0.02, 0.10, false, 0, 0});
        xfoilCase("4412", "2e5", 2e5, {0.04, 0.10, 0.35, 0.035, 0, true, 0.80, 0.95});  // ламинарные пузыри: см. README
        xfoilCase("0012", "3e6", 3e6, {0.04, 0.07, 0.20, 0.02, 0, true, 0.78, 0.92});
        xfoilCase("0012", "1e6", 1e6, {0.04, 0.07, 0.20, 0.02, 0, true, 0.78, 0.92});

        // Вне калибровки модель НЕ проходит допуски CONTRIBUTING по срыву: Cl max занижен на 10–30 %, α срыва
        // раньше на 1–4°, Cd на 10–22 % выше/ниже. Здесь фиксируется фактическое поведение (не подгоночный допуск):
        // линейный участок, и что модель консервативна — Cl max и α срыва не выше XFOIL. Для расчёта аппарата
        // нужны внешние поляры XFOIL (Airfoil.polars), см. README «Ограничения» и data/polars.
        VT_SECTION("XFOIL 6.99 вне калибровки: фактическое поведение встроенной модели (ограничение)");
        xfoilCase("2412", "3e5", 3e5, {0.04, 0.07, 0.12, 0.02, 0, true, 0.80, 0.92});
        xfoilCase("2412", "2e5", 2e5, {0.04, 0.09, 0.12, 0.02, 0, true, 0.75, 0.88});
        xfoilCase("23012", "3e5", 3e5, {0.04, 0.07, 0.20, 0.02, 0, true, 0.68, 0.80});
        xfoilCase("23012", "2e5", 2e5, {0.06, 0.11, 0.20, 0.02, 0, true, 0.66, 0.77});
        xfoilCase("0009", "3e5", 3e5, {0.04, 0.07, 0.22, 0.02, 0, true, 0.82, 0.92});
        xfoilCase("0009", "2e5", 2e5, {0.05, 0.09, 0.25, 0.02, 0, true, 0.80, 0.90});

        VT_SECTION("Толстые профили против XFOIL (известное ограничение: Cl завышен, Cd занижен)");
        {
            T::near("t/c NACA 0012", airfoilThickness(Airfoil{"NACA 0012", {}, {}}), 0.12, 0.002);
            T::near("t/c NACA 4424", airfoilThickness(Airfoil{"NACA 4424", {}, {}}), 0.24, 0.003);
            // границы: нынешнее значение ± 0.03 (сдвиг в любую сторону — пересмотреть README и порог предупреждения)
            struct C { const char* af; const char* re; double Re, lo, hi; };
            const C cases[] = {{"0012", "1e6", 1e6, 1.025, 1.085},
                               {"0018", "1e6", 1e6, 1.087, 1.147},
                               {"0018", "3e5", 3e5, 0.997, 1.057},
                               {"0024", "1e6", 1e6, 1.148, 1.208},
                               {"0024", "3e5", 3e5, 1.110, 1.170},
                               {"4412", "1e6", 1e6, 1.005, 1.065},
                               {"4418", "1e6", 1e6, 1.051, 1.111},
                               {"4418", "3e5", 3e5, 0.979, 1.039},
                               {"4424", "1e6", 1e6, 1.212, 1.272},
                               {"4424", "3e5", 3e5, 1.065, 1.125}};
            for (const auto& c : cases)
                T::within(std::string("NACA ") + c.af + " Re " + c.re + ": Cl наш / XFOIL, α 2…8°", thickClRatio(c.af, c.re, c.Re), c.lo, c.hi);
            // Cd: занижен у толстых сечений, сильнее при малом Re (сопротивление давления почти не растёт с толщиной)
            const std::map<std::string, double> cdNow{{"0012 1e6", 1.031}, {"0018 1e6", 0.930}, {"0018 3e5", 0.765},
                                                      {"0024 1e6", 0.713}, {"0024 3e5", 0.584}, {"4412 1e6", 1.037},
                                                      {"4418 1e6", 0.842}, {"4418 3e5", 0.739}, {"4424 1e6", 0.647},
                                                      {"4424 3e5", 0.551}};
            for (const auto& c : cases) {
                const double r0 = cdNow.at(std::string(c.af) + " " + c.re);
                T::within(std::string("NACA ") + c.af + " Re " + c.re + ": Cd наш / XFOIL, α 0…8°", thickCdRatio(c.af, c.re, c.Re),
                          r0 - 0.04, r0 + 0.04);
            }
            // предупреждение для толстых сечений без внешних поляр
            auto warns = [](const std::string& afName) {
                Aircraft ac;
                ac.refArea = 1;
                ac.refChord = 0.5;
                ac.refSpan = 2;
                LiftingSurface w;
                w.id = "wing";
                w.role = SurfaceRole::Wing;
                WingSection a;
                a.chord = 0.5;
                a.airfoil.name = afName;
                WingSection b = a;
                b.leadingEdge = {0, 1, 0};
                w.sections = {a, b};
                ac.surfaces.push_back(w);
                FlightCondition fc;
                fc.airspeed = 20;
                fc.alphaDeg = 4;
                EvalOptions eo;
                eo.rotors = false;
                eo.vlm.nSpanWing = 8;
                const AircraftEval ev = evaluateAircraft(ac, fc, eo);
                for (const auto& m : ev.pr.messages)
                    if (m.text.find("толстые профили") != std::string::npos) return true;
                return false;
            };
            T::truth("крыло NACA 4424 без поляр: предупреждение", warns("NACA 4424"));
            T::truth("крыло NACA 4412: без предупреждения", !warns("NACA 4412"));
        }

        VT_SECTION("Внешние поляры в базе");
        {
            PolarDB& db = PolarDB::instance();
            const std::string dir = std::string(VTOL_PHYSICS_REF_DIR) + "/xfoil/";
            MeasuredPolar m1 = parseXfoilPolar(T::readFile(dir + "naca4412_1e6.pol"));
            MeasuredPolar m4 = parseXfoilPolar(T::readFile(dir + "naca4412_4e5.pol"));
            T::near("разбор .pol: Re", m1.Re, 1e6, 1);
            T::near("разбор .pol: nCrit", m1.nCrit, 9, 1e-9);
            T::truth("разбор .pol: источник XFOIL 6.99", m1.source == "XFOIL 6.99");
            T::truth("разбор .pol: строки по возрастанию α", std::is_sorted(m1.rows.begin(), m1.rows.end(),
                     [](const auto& x, const auto& y) { return x[0] < y[0]; }));
            auto rowAt = [](const MeasuredPolar& m, double a) {
                for (const auto& r : m.rows) if (std::abs(r[0] - a) < 1e-6) return r;
                throw std::runtime_error("нет строки α");
            };
            Airfoil af; af.name = "NACA 4412";
            af.polars.push_back(m1);
            double cl, cd, cm;
            db.eval(af, 1.6e6, 0, deg2rad(5), cl, cd, cm);  // выше единственного Re — берётся он же
            T::near("одна поляра: Cl(5°) = XFOIL", cl, rowAt(m1, 5)[1], 1e-4);
            T::near("одна поляра: Cd(5°) = XFOIL", cd, rowAt(m1, 5)[2], 1e-6);
            db.eval(af, 1.6e6, 0, deg2rad(40), cl, cd, cm);
            T::within("вне данных по α — экстраполяция Виттерна: Cd(40°)", cd, 0.4, 1.0);
            T::truth("сообщение об источнике поляры", polarSourceNote(af, 1e6).find("XFOIL 6.99") != std::string::npos);
            // две поляры: узел сетки 8e5 лежит между 4e5 и 1e6, вес по log Re
            af.polars.push_back(m4);
            const double w = std::log(8e5 / 4e5) / std::log(1e6 / 4e5);
            auto t8 = db.table(af, 8e5);
            t8->eval(deg2rad(5), cl, cd, cm);
            const auto r1 = rowAt(m1, 5), r4 = rowAt(m4, 5);
            T::near("две поляры: Cl(5°) по log Re", cl, r4[1] + w * (r1[1] - r4[1]), 1e-4);
            T::near("две поляры: Cd(5°) по log Re", cd, r4[2] + w * (r1[2] - r4[2]), 1e-6);
            T::near("две поляры: Cm(5°) по log Re", cm, r4[3] + w * (r1[3] - r4[3]), 1e-4);
            Airfoil bare; bare.name = "NACA 4412";
            db.eval(bare, 1.6e6, 0, deg2rad(5), cl, cd, cm);
            T::truth("без поляр — расчёт airfoil2d (кэш не путает)", std::abs(cl - rowAt(m1, 5)[1]) > 1e-3);
            T::truth("без поляр — сообщения нет", polarSourceNote(bare, 1e6).empty());
            // сжимаемость: внешняя поляра, снятая при M 0.3, при расчёте на M 0.3 берётся как есть,
            // при M 0 — пересчитывается обратно (×β(0.3)); airfoil2d (M 0) при M 0.3 — ÷β(0.3)
            {
                Airfoil am; am.name = "NACA 4412";
                MeasuredPolar mm = m1;
                mm.Mach = 0.3;
                am.polars.push_back(mm);
                double c0, c3, dd, mmm;
                db.eval(am, 1.6e6, 0.3, deg2rad(5), c3, dd, mmm);
                T::near("поляра M 0.3 при расчёте M 0.3: Cl без поправки", c3, rowAt(m1, 5)[1], 1e-4);
                db.eval(am, 1.6e6, 0.0, deg2rad(5), c0, dd, mmm);
                T::near("поляра M 0.3 при расчёте M 0: Cl·β(0.3)", c0, rowAt(m1, 5)[1] * std::sqrt(1 - 0.09), 1e-4);
                double cb0, cb3;
                db.eval(bare, 1.6e6, 0.0, deg2rad(5), cb0, dd, mmm);
                db.eval(bare, 1.6e6, 0.3, deg2rad(5), cb3, dd, mmm);
                T::near("airfoil2d: Cl(M 0.3) = Cl(M 0)/β(0.3)", cb3, cb0 / std::sqrt(1 - 0.09), 1e-9);
            }
        }
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_airfoil");
}
