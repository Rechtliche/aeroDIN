// Шаг 8 CFD: двумерные уравнения Навье–Стокса (solveLidDrivenCavity) против независимого эталона —
// каверна с подвижной крышкой, Ghia, Ghia, Shin 1982 (J. Comput. Phys. 48, 387–411), сетка 129×129,
// многосеточный метод для ψ–ω. Проверяются:
//  1) профиль u(y) на вертикальной осевой x = 0,5 (таблица I Ghia) при Re 100, 400, 1000;
//  2) сходимость по сетке: при Re 1000 ошибка на сетке 96 меньше, чем на 64;
//  3) несжимаемость после проекции (div u на уровне ошибок округления) и установление;
//  4) минимум функции тока и центр главного вихря (таблица Ghia).
// Цилиндр (solveCylinderFlow), установившееся обтекание при Re 20 и 40, против опубликованных расчётов и опытов:
//  5) Re 40 — эталонное решение Bouchon, Dubois, James (arXiv 1310.6641; r∞ = 40 D): Cd 1.49, L/D 2.24,
//     отрыв 126.4° от передней точки (53.6° от задней), центр вихря (0.71, 0.59) D; разброс 17 работ из их
//     табл. 1: Cd 1.48–1.62, L/D 2.13–2.35;
//  6) Re 20 — разброс работ (arXiv 1803.09380, 1901.08766): Cd 2.09–2.23 в ограниченных областях (стеснение
//     увеличивает Cd; у нас граница в 50 D), L/D 0.92–0.95 (без 1.016 у Hu), отрыв 42.8–44.2°;
//  7) сходимость по сетке, H = p + V²/2 = const в безвихревом набегающем потоке (проверка поля давления);
//  8) решатель ns2d через реестр: поле, линии тока не входят в цилиндр, отказы вне области применимости.
#include <algorithm>
#include <cmath>

#include "support/check.hpp"
#include "support/solver_registry.hpp"
#include "vtol/physics/ns2d.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {

// Ghia 1982, табл. I: u на x = 0,5 (точки сетки 129, без стенок)
const std::vector<double> kY = {0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5000,
                                0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547};
const std::vector<double> kU100 = {0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581,
                                   -0.21090, -0.15662, -0.10150, -0.06434, -0.04775, -0.04192, -0.03717};
const std::vector<double> kU400 = {0.75837, 0.68439, 0.61756, 0.55892, 0.29093, 0.16256, 0.02135, -0.11477,
                                   -0.17119, -0.32726, -0.24299, -0.14612, -0.10338, -0.09266, -0.08186};
const std::vector<double> kU1000 = {0.65928, 0.57492, 0.51117, 0.46604, 0.33304, 0.18719, 0.05702, -0.06080,
                                    -0.10648, -0.27805, -0.38289, -0.29730, -0.22220, -0.20196, -0.18109};

struct Ghia {
    double re;
    const std::vector<double>* u;
    double psiMin, vx, vy;  // главный вихрь (Ghia, табл. III)
};
const Ghia kG100{100, &kU100, -0.103423, 0.6172, 0.7344};
const Ghia kG400{400, &kU400, -0.113909, 0.5547, 0.6055};
const Ghia kG1000{1000, &kU1000, -0.117929, 0.5313, 0.5625};

double maxDev(const Cavity2DResult& r, const Ghia& g) {
    double m = 0;
    for (std::size_t i = 0; i < kY.size(); ++i)
        m = std::max(m, std::abs(interp1(r.y, r.uCenter, kY[i]) - (*g.u)[i]));
    return m;
}

Cavity2DResult cavity(const Ghia& g, int n, double uTol, double psiTol) {
    Cavity2DOptions o;
    o.n = n;
    o.re = g.re;
    o.tol = 1e-5;
    const Cavity2DResult r = solveLidDrivenCavity(o);
    char tag[64];
    std::snprintf(tag, sizeof tag, "Re %g, сетка %d: ", g.re, n);
    const std::string t(tag);
    T::truth(t + "установилось (max|du/dt| < 1e-5)", r.converged);
    T::within(t + "max|div u|·h после проекции", r.divMax, 0, 1e-12);
    T::near(t + "u(y) на x = 0,5, макс. отличие от Ghia", maxDev(r, g), 0, uTol);
    T::near(t + "u на крышке (граничное условие)", r.uCenter.back(), 1.0, 1e-12);
    T::rel(t + "ψ_min главного вихря", r.psiMin, g.psiMin, psiTol);
    const double h = 1.0 / n;
    T::near(t + "x центра вихря", r.vortexX, g.vx, 1.5 * h);
    T::near(t + "y центра вихря", r.vortexY, g.vy, 1.5 * h);
    return r;
}

Cylinder2DResult cylinder(double re, int n, double rOut) {
    Cylinder2DOptions o;
    o.re = re;
    o.nTheta = n;
    o.rOut = rOut;
    const Cylinder2DResult r = solveCylinderFlow(o);
    char tag[96];
    std::snprintf(tag, sizeof tag, "цилиндр Re %g, сетка %d, граница %g a: ", re, n, rOut);
    T::truth(std::string(tag) + "установилось", r.converged);
    return r;
}

void cylinderChecks() {
    // Re 40, граница как у эталона Bouchon et al. (40 D = 80 радиусов)
    const Cylinder2DResult a = cylinder(40, 128, 80);
    T::rel("Re 40: Cd (Bouchon et al., r∞ = 40 D)", a.cd, 1.49, 0.03);
    T::within("Re 40: Cd в разбросе работ", a.cd, 1.48, 1.62);
    T::rel("Re 40: длина следа L/D (Bouchon et al.)", a.wakeLength, 2.24, 0.04);
    T::within("Re 40: L/D в разбросе работ", a.wakeLength, 2.13, 2.35);
    T::near("Re 40: угол отрыва от задней точки, °", a.separationDeg, 180 - 126.4, 1.0);
    T::near("Re 40: центр вихря a/D (от кормы)", a.vortexA, 0.71, 0.04);
    T::near("Re 40: расстояние между центрами b/D", a.vortexB, 0.59, 0.03);
    T::within("Re 40: доля трения в Cd", a.cdFriction / a.cd, 0.25, 0.45);
    // Re 20, граница 50 D
    const Cylinder2DResult b = cylinder(20, 128, 100);
    T::within("Re 20: Cd (2.09–2.23 в ограниченных областях; бесконечная ≈ 2.0–2.05)", b.cd, 1.98, 2.23);
    T::within("Re 20: длина следа L/D", b.wakeLength, 0.88, 0.96);
    T::within("Re 20: угол отрыва от задней точки, °", b.separationDeg, 42.8, 44.2);
    // сходимость по сетке: 64 → 128 при Re 40
    const Cylinder2DResult c = cylinder(40, 64, 80);
    T::rel("Re 40: Cd на сетке 64 против 128", c.cd, a.cd, 0.015);
    T::rel("Re 40: L/D на сетке 64 против 128", c.wakeLength, a.wakeLength, 0.06);
    T::truth("Re 40: L/D растёт к эталону со сгущением (64 → 128)", std::abs(a.wakeLength - 2.24) < std::abs(c.wakeLength - 2.24));
    // при Re 5 зоны отрыва нет (появляется при Re ≈ 6)
    const Cylinder2DResult d = cylinder(5, 64, 80);
    T::near("Re 5: зоны возвратного течения нет (L/D = 0)", d.wakeLength, 0, 1e-12);
}

void solverChecks() {
    Aircraft empty;
    FlightCondition fc;
    fc.airspeed = 10;
    const PointResult p = vtol::test::run("ns2d", empty, fc, {{"case", "cylinder"}, {"Re", "40"}, {"size", "0.1"}, {"n", "128"}});
    T::truth("ns2d цилиндр: статус Ok", p.status == Status::Ok);
    T::truth("ns2d цилиндр: CD заполнен", p.coeffs.has(Coefficients::kCD));
    const FieldMesh* f = nullptr;
    for (const auto& m : p.fields)
        if (m.name == "ns2d_flow") f = &m;
    T::truth("ns2d цилиндр: поле ns2d_flow", f != nullptr);
    if (f) {
        // набегающий поток безвихревой: H = Cp/2 + V²/2 = 1/2, т.е. Cp + V² = 1 на дальней границе поля спереди
        // (Cp поля — от стенки по ξ; на стенке — от бесконечности по оси и по окружности: проверка всей цепочки)
        const auto& cp = f->pointScalars.at("Cp");
        const auto& vm = f->pointScalars.at("V/V∞");
        double worst = 0, rmin = 1e9;
        for (std::size_t q = 0; q < f->points.size(); ++q) {
            const double x = f->points[q].x, z = f->points[q].z, r = std::hypot(x, z);
            rmin = std::min(rmin, r);
            if (r > 0.4 && x < -0.3) worst = std::max(worst, std::abs(cp[q] + vm[q] * vm[q] - 1));
        }
        T::near("ns2d цилиндр: Cp + V² − 1 перед цилиндром на 4…5 D (безвихревой поток)", worst, 0, 0.01);   // сетка 64: 0.018
        T::rel("ns2d цилиндр: поле начинается на поверхности (r = D/2)", rmin, 0.05, 1e-9);
    }
    double inside = 1e9;
    int nl = 0;
    for (const auto& l : p.lines)
        if (l.name == "streamline") {
            ++nl;
            for (const auto& q : l.points) inside = std::min(inside, std::hypot(q.x, q.z));
        }
    T::truth("ns2d цилиндр: линии тока есть (≥ 18)", nl >= 18);
    T::within("ns2d цилиндр: линии тока не входят в цилиндр (мин. r, м)", inside, 0.05 * 0.999, 1.0);
    // Re по скорости режима: ρ·V·D/μ
    const PointResult q = vtol::test::run("ns2d", empty, fc, {{"case", "cylinder"}, {"Re", ""}, {"size", "0.00005"}, {"n", "64"}});
    T::truth("ns2d: Re по скорости и size — статус Ok", q.status == Status::Ok);
    T::rel("ns2d: Re по скорости и size", q.scalars.at("Re"), fc.atm.rho * 10 * 0.00005 / fc.atm.mu, 1e-12);
    const PointResult e = vtol::test::run("ns2d", empty, fc, {{"case", "cylinder"}, {"Re", "1000"}});
    T::truth("ns2d: цилиндр при Re 1000 — отказ (течение нестационарное)", e.status == Status::Error);
    const PointResult cv = vtol::test::run("ns2d", empty, fc, {{"case", "cavity"}, {"Re", "100"}, {"n", "32"}});
    T::truth("ns2d каверна: статус Ok", cv.status == Status::Ok);
    T::truth("ns2d каверна: поле и линии тока", !cv.fields.empty() && !cv.lines.empty());
    const PointResult bad = vtol::test::run("ns2d", empty, fc, {{"case", "sphere"}});
    T::truth("ns2d: неизвестная задача — отказ", bad.status == Status::Error);
}

}  // namespace

int main() {
    try {
        VT_SECTION("Каверна с крышкой: Ghia, Ghia, Shin 1982");
        cavity(kG100, 64, 0.006, 0.01);
        cavity(kG400, 64, 0.010, 0.03);
        const Cavity2DResult a = cavity(kG1000, 64, 0.025, 0.05);
        const Cavity2DResult b = cavity(kG1000, 96, 0.010, 0.02);
        VT_SECTION("Сходимость по сетке (Re 1000)");
        T::truth("ошибка u на сетке 96 меньше, чем на 64, не менее чем вдвое", maxDev(b, kG1000) < 0.5 * maxDev(a, kG1000));
        T::truth("ψ_min на сетке 96 ближе к Ghia, чем на 64",
                 std::abs(b.psiMin - kG1000.psiMin) < std::abs(a.psiMin - kG1000.psiMin));
        VT_SECTION("Цилиндр: установившееся обтекание, Re 5, 20, 40");
        cylinderChecks();
        VT_SECTION("Решатель ns2d");
        solverChecks();
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_ns2d");
}
