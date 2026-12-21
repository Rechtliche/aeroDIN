// Шаг 8 CFD: двумерные уравнения Навье–Стокса (solveLidDrivenCavity) против независимого эталона —
// каверна с подвижной крышкой, Ghia, Ghia, Shin 1982 (J. Comput. Phys. 48, 387–411), сетка 129×129,
// многосеточный метод для ψ–ω. Проверяются:
//  1) профиль u(y) на вертикальной осевой x = 0,5 (таблица I Ghia) при Re 100, 400, 1000;
//  2) сходимость по сетке: при Re 1000 ошибка на сетке 96 меньше, чем на 64;
//  3) несжимаемость после проекции (div u на уровне ошибок округления) и установление;
//  4) минимум функции тока и центр главного вихря (таблица Ghia).
#include <algorithm>
#include <cmath>

#include "support/check.hpp"
#include "vtol/physics/ns2d.hpp"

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
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_ns2d");
}
