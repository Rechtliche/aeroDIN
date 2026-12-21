// Установившееся обтекание кругового цилиндра: уравнения Навье–Стокса в переменных ψ–ω на
// логарифмически-полярной сетке. См. vtol/physics/ns2d.hpp (solveCylinderFlow).
//
// Уравнения (r = e^ξ, длина — радиус a, скорость — U, Re = U·2a/ν):
//   ψ_ξξ + ψ_θθ = −e^{2ξ}·ω,    ω_ξξ + ω_θθ = (Re/2)·(ψ_θ·ω_ξ − ψ_ξ·ω_θ),
//   u_r = e^{−ξ}·ψ_θ, u_θ = −e^{−ξ}·ψ_ξ, ω = (∇×u)_z.
// Силы: Cd = (4/Re)·∫₀^π (ω_ξ − ω)·sinθ dθ на стенке (давление: ∂p/∂θ = ν·∂ω/∂r; трение: τ = μ·ω).
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "vtol/physics/ns2d.hpp"

namespace vtol::physics {

namespace {

constexpr double kPiCyl = 3.14159265358979323846;

// прогонка: a — под диагональю, b — диагональ, c — над, d — правая часть (затирается решением)
void thomas(std::vector<double>& a, std::vector<double>& b, std::vector<double>& c, std::vector<double>& d, int n) {
    for (int i = 1; i < n; ++i) {
        const double m = a[std::size_t(i)] / b[std::size_t(i - 1)];
        b[std::size_t(i)] -= m * c[std::size_t(i - 1)];
        d[std::size_t(i)] -= m * d[std::size_t(i - 1)];
    }
    d[std::size_t(n - 1)] /= b[std::size_t(n - 1)];
    for (int i = n - 2; i >= 0; --i)
        d[std::size_t(i)] = (d[std::size_t(i)] - c[std::size_t(i)] * d[std::size_t(i + 1)]) / b[std::size_t(i)];
}

}  // namespace

Cylinder2DResult solveCylinderFlow(const Cylinder2DOptions& o) {
    if (o.re <= 0 || o.nTheta < 16 || o.rOut < 5) throw std::invalid_argument("solveCylinderFlow: re > 0, nTheta ≥ 16, rOut ≥ 5");
    const int nj = o.nTheta;                       // j = 0..nj, θ_j = j·k
    const double k = kPiCyl / nj;
    const int ni = std::max(8, static_cast<int>(std::ceil(std::log(o.rOut) / k)));  // i = 0..ni
    const double h = std::log(o.rOut) / ni;
    const double R = 0.5 * o.re;
    const int W = nj + 1;
    auto at = [W](int i, int j) { return static_cast<std::size_t>(i * W + j); };
    const std::size_t N = static_cast<std::size_t>((ni + 1) * W);

    std::vector<double> psi(N, 0.0), om(N, 0.0), e2(static_cast<std::size_t>(ni + 1));
    for (int i = 0; i <= ni; ++i) e2[std::size_t(i)] = std::exp(2 * i * h);
    const double rMax = std::exp(ni * h);
    // начальное приближение — потенциальное обтекание ψ = (r − 1/r)·sinθ, ω = 0
    for (int i = 0; i <= ni; ++i) {
        const double r = std::exp(i * h);
        for (int j = 0; j <= nj; ++j) psi[at(i, j)] = (r - 1 / r) * std::sin(j * k);
    }
    for (int j = 0; j <= nj; ++j) psi[at(ni, j)] = rMax * std::sin(j * k);

    // синус-преобразование по θ (ортонормированное, симметричное): S[m][j] = √(2/nj)·sin(π·m·j/nj), m, j = 1..nj−1
    const int nm = nj - 1;
    std::vector<double> S(static_cast<std::size_t>(nm * nm)), lam(static_cast<std::size_t>(nm));
    for (int m = 1; m <= nm; ++m) {
        for (int j = 1; j <= nm; ++j) S[std::size_t((m - 1) * nm + (j - 1))] = std::sqrt(2.0 / nj) * std::sin(kPiCyl * m * j / nj);
        lam[std::size_t(m - 1)] = (2 * std::cos(kPiCyl * m / nj) - 2) / (k * k);
    }
    std::vector<double> hat(static_cast<std::size_t>((ni + 1) * nm));
    const std::size_t sni1 = static_cast<std::size_t>(ni + 1);
    std::vector<double> ta(sni1), tb(sni1), tc(sni1), td(sni1);
    auto solvePsi = [&] {
        // f = −e^{2ξ}ω во внутренних узлах; граничные значения ψ при i = ni входят через правую часть
        for (int i = 0; i <= ni; ++i)
            for (int m = 0; m < nm; ++m) {
                double s = 0;
                const double* sm = &S[std::size_t(m * nm)];
                for (int j = 1; j <= nm; ++j) {
                    const double v = (i == 0 || i == ni) ? psi[at(i, j)] : -e2[std::size_t(i)] * om[at(i, j)];
                    s += sm[j - 1] * v;
                }
                hat[std::size_t(i * nm + m)] = s;
            }
        const int n = ni - 1;
        for (int m = 0; m < nm; ++m) {
            for (int q = 0; q < n; ++q) {
                const int i = q + 1;
                ta[std::size_t(q)] = 1 / (h * h);
                tc[std::size_t(q)] = 1 / (h * h);
                tb[std::size_t(q)] = -2 / (h * h) + lam[std::size_t(m)];
                td[std::size_t(q)] = hat[std::size_t(i * nm + m)];
            }
            td[0] -= hat[std::size_t(0 * nm + m)] / (h * h);
            td[std::size_t(n - 1)] -= hat[std::size_t(ni * nm + m)] / (h * h);
            thomas(ta, tb, tc, td, n);
            for (int q = 0; q < n; ++q) hat[std::size_t((q + 1) * nm + m)] = td[std::size_t(q)];
        }
        for (int i = 1; i < ni; ++i)
            for (int j = 1; j <= nm; ++j) {
                double s = 0;
                for (int m = 0; m < nm; ++m) s += S[std::size_t(m * nm + (j - 1))] * hat[std::size_t(i * nm + m)];
                psi[at(i, j)] = s;
            }
    };

    // ω с нечётным продолжением через оси симметрии (ω(−θ) = −ω(θ)) — для шаблонов 2-го порядка у оси
    auto omg = [&](int i, int j) {
        if (j < 0) return -om[at(i, -j)];
        if (j > nj) return -om[at(i, 2 * nj - j)];
        return om[at(i, j)];
    };
    // конвективный член a·∂ω/∂ξ + b·∂ω/∂θ: противопоточный 2-го порядка (цель) минус 1-го (неявная часть)
    auto convCorr = [&](int i, int j, double a, double b) {
        const double w = om[at(i, j)];
        double cx = 0, cy = 0;
        if (a > 0 && i >= 2) cx = a * ((3 * w - 4 * om[at(i - 1, j)] + om[at(i - 2, j)]) / (2 * h) - (w - om[at(i - 1, j)]) / h);
        else if (a > 0) cx = a * ((om[at(i + 1, j)] - om[at(i - 1, j)]) / (2 * h) - (w - om[at(i - 1, j)]) / h);
        else if (a < 0 && i + 2 <= ni) cx = a * ((-3 * w + 4 * om[at(i + 1, j)] - om[at(i + 2, j)]) / (2 * h) - (om[at(i + 1, j)] - w) / h);
        if (b > 0) cy = b * ((3 * w - 4 * omg(i, j - 1) + omg(i, j - 2)) / (2 * k) - (w - omg(i, j - 1)) / k);
        else if (b < 0) cy = b * ((-3 * w + 4 * omg(i, j + 1) - omg(i, j + 2)) / (2 * k) - (omg(i, j + 1) - w) / k);
        return cx + cy;
    };
    auto outflow = [&](int j) { return std::cos(j * k) > 0; };   // u_r > 0 на внешней границе

    Cylinder2DResult res;
    res.nTheta = nj;
    res.nXi = ni;
    const std::size_t sni = static_cast<std::size_t>(ni);
    std::vector<double> la(sni), lb(sni), lc(sni), ld(sni);
    const double beta = 0.1;   // релаксация вихря на стенке
    const double alw = 0.5;    // релаксация ω во внутренних узлах
    for (int it = 1; it <= o.maxIter; ++it) {
        // поправку 2-го порядка вводим постепенно (за 1000 итераций): с полной сразу итерации расходятся
        const double dcw = std::min(1.0, it / 1000.0);
        solvePsi();
        // вихрь на стенке (Йенсен): ω₀ = −(8ψ₁ − ψ₂)/(2h²), т.к. ψ₀ = ψ_ξ(0) = 0 и ψ_θθ = 0
        double dmax = 0, wmax = 1e-30;
        for (int j = 1; j < nj; ++j) {
            const double w = -(8 * psi[at(1, j)] - psi[at(2, j)]) / (2 * h * h);
            const double nw = om[at(0, j)] + beta * (w - om[at(0, j)]);
            dmax = std::max(dmax, std::abs(nw - om[at(0, j)]));
            om[at(0, j)] = nw;
        }
        // построчная релаксация ω по линиям j = const (прогонка по ξ), туда и обратно по θ
        for (int pass = 0; pass < 2; ++pass)
            for (int jj = 1; jj < nj; ++jj) {
                const int j = pass == 0 ? jj : nj - jj;
                const int n = ni - 1;
                for (int q = 0; q < n; ++q) {
                    const int i = q + 1;
                    const double a = (psi[at(i, j + 1)] - psi[at(i, j - 1)]) / (2 * k);
                    const double b = -(psi[at(i + 1, j)] - psi[at(i - 1, j)]) / (2 * h);
                    const double ap = std::max(a, 0.0), am = std::min(a, 0.0), bp = std::max(b, 0.0), bm = std::min(b, 0.0);
                    la[std::size_t(q)] = 1 / (h * h) + R * ap / h;
                    lc[std::size_t(q)] = 1 / (h * h) - R * am / h;
                    lb[std::size_t(q)] = -2 / (h * h) - 2 / (k * k) - R * (ap - am) / h - R * (bp - bm) / k;
                    ld[std::size_t(q)] = -(1 / (k * k) + R * bp / k) * om[at(i, j - 1)] - (1 / (k * k) - R * bm / k) * om[at(i, j + 1)] +
                                         dcw * R * convCorr(i, j, a, b);
                }
                ld[0] -= la[0] * om[at(0, j)];
                la[0] = 0;
                if (outflow(j)) lb[std::size_t(n - 1)] += lc[std::size_t(n - 1)];   // ω(ni) = ω(ni − 1)
                // иначе ω(ni) = 0: вклад нулевой
                lc[std::size_t(n - 1)] = 0;
                thomas(la, lb, lc, ld, n);
                for (int q = 0; q < n; ++q) {
                    const std::size_t s = at(q + 1, j);
                    const double nv = om[s] + alw * (ld[std::size_t(q)] - om[s]);
                    dmax = std::max(dmax, std::abs(nv - om[s]));
                    om[s] = nv;
                }
                om[at(ni, j)] = outflow(j) ? om[at(ni - 1, j)] : 0.0;
            }
        bool finite = true;
        for (std::size_t s = 0; s < N; ++s) {
            finite = finite && std::isfinite(om[s]);
            wmax = std::max(wmax, std::abs(om[s]));
        }
        res.iterations = it;
        res.residual = dmax / wmax;
        if (!finite || !std::isfinite(res.residual)) {
            res.residual = std::numeric_limits<double>::infinity();
            break;
        }
        if (it > 1000 && res.residual < o.tol) {
            res.converged = true;
            break;
        }
    }
    solvePsi();

    // поверхность: ω, ∂ω/∂ξ, давление (∂Cp/∂θ = (4/Re)·∂ω/∂ξ), силы
    const double nu2 = 4.0 / o.re;   // 2ν (ν = 2/Re в единицах a, U)
    res.theta.resize(std::size_t(nj + 1));
    res.omegaWall.resize(std::size_t(nj + 1));
    res.cpWall.resize(std::size_t(nj + 1));
    std::vector<double> wxi(std::size_t(nj + 1));
    for (int j = 0; j <= nj; ++j) {
        res.theta[std::size_t(j)] = j * k;
        res.omegaWall[std::size_t(j)] = om[at(0, j)];
        wxi[std::size_t(j)] = (-3 * om[at(0, j)] + 4 * om[at(1, j)] - om[at(2, j)]) / (2 * h);
    }
    double cdp = 0, cdf = 0;
    for (int j = 0; j < nj; ++j) {
        const double s0 = std::sin(j * k), s1 = std::sin((j + 1) * k);
        cdp += 0.5 * k * (wxi[std::size_t(j)] * s0 + wxi[std::size_t(j + 1)] * s1);
        cdf -= 0.5 * k * (om[at(0, j)] * s0 + om[at(0, j + 1)] * s1);
    }
    res.cdPressure = nu2 * cdp;
    res.cdFriction = nu2 * cdf;
    res.cd = res.cdPressure + res.cdFriction;
    // передняя критическая точка: Cp = 1 + (4/Re)·∫ ∂ω/∂θ dξ вдоль оси θ = π (ω нечётна: ∂ω/∂θ = −ω(θ_{nj−1})/k)
    double ax = 0;
    for (int i = 0; i < ni; ++i) {
        const double g0 = -om[at(i, nj - 1)] / k, g1 = -om[at(i + 1, nj - 1)] / k;
        ax += 0.5 * h * (g0 + g1);
    }
    res.cpFront = 1 + nu2 * ax;
    res.cpWall[std::size_t(nj)] = res.cpFront;
    for (int j = nj - 1; j >= 0; --j)
        res.cpWall[std::size_t(j)] = res.cpWall[std::size_t(j + 1)] - nu2 * 0.5 * k * (wxi[std::size_t(j)] + wxi[std::size_t(j + 1)]);
    res.cpBase = res.cpWall[0];

    // отрыв: первая смена знака ω на стенке от задней критической точки
    for (int j = 1; j < nj; ++j) {
        const double w0 = om[at(0, j)], w1 = om[at(0, j + 1)];
        if (j == 1 && w0 <= 0) break;   // нет возвратного течения
        if (w0 > 0 && w1 <= 0) {
            res.separationDeg = (j + w0 / (w0 - w1)) * k * 180 / kPiCyl;
            break;
        }
    }
    // длина следа: u_r на оси θ = 0 меняет знак (ψ нечётна: ψ_θ ≈ ψ(θ₁)/k)
    for (int i = 1; i < ni; ++i) {
        const double u0 = psi[at(i, 1)], u1 = psi[at(i + 1, 1)];
        if (i == 1 && u0 >= 0) break;
        if (u0 < 0 && u1 >= 0) {
            const double xs = (i + u0 / (u0 - u1)) * h;
            res.wakeLength = (std::exp(xs) - 1) / 2;
            break;
        }
    }
    // центр вихря: минимум ψ (уточнение параболой по ξ и θ)
    std::size_t best = 0;
    for (int i = 1; i < ni; ++i)
        for (int j = 1; j < nj; ++j)
            if (psi[at(i, j)] < psi[best]) best = at(i, j);
    if (psi[best] < 0) {
        const int bi = static_cast<int>(best) / W, bj = static_cast<int>(best) % W;
        auto vertex = [](double fm, double f0, double fp) {
            const double d = fm - 2 * f0 + fp;
            return d > 0 ? 0.5 * (fm - fp) / d : 0.0;
        };
        const double xi = (bi + vertex(psi[at(bi - 1, bj)], psi[best], psi[at(bi + 1, bj)])) * h;
        const double th = (bj + vertex(psi[at(bi, bj - 1)], psi[best], psi[at(bi, bj + 1)])) * k;
        const double r = std::exp(xi);
        res.vortexA = (r * std::cos(th) - 1) / 2;
        res.vortexB = r * std::sin(th);   // расстояние между центрами 2y, в D = 2a → y
    }
    res.xi.resize(std::size_t(ni + 1));
    for (int i = 0; i <= ni; ++i) res.xi[std::size_t(i)] = i * h;
    res.psi = std::move(psi);
    res.omega = std::move(om);
    return res;
}

}  // namespace vtol::physics
