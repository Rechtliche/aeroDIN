// Двумерные уравнения Навье–Стокса (несжимаемые, ламинарные) на разнесённой сетке MAC, метод проекции.
// См. vtol/physics/ns2d.hpp.
#include "vtol/physics/ns2d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vtol::physics {

namespace {

constexpr double kPiNs = 3.14159265358979323846;

// Пуассон ∇²φ = r в квадрате N×N ячеек, ∂φ/∂n = 0 на стенках, φ — в центрах ячеек.
// По x — ортонормированное косинус-преобразование (собственные векторы оператора с отражением у стенки),
// по y для каждой гармоники — прогонка. Гармоника k = 0 вырождена (φ до константы): φ̂(0) = 0.
class NeumannPoisson {
public:
    explicit NeumannPoisson(int n) : n_(n), c_(static_cast<std::size_t>(n * n)), lam_(static_cast<std::size_t>(n)) {
        for (int k = 0; k < n; ++k) {
            const double s = k == 0 ? std::sqrt(1.0 / n) : std::sqrt(2.0 / n);
            for (int i = 0; i < n; ++i) c_[std::size_t(k * n + i)] = s * std::cos(kPiNs * k * (i + 0.5) / n);
            lam_[std::size_t(k)] = 2 * std::cos(kPiNs * k / n) - 2;   // ×1/h²
        }
    }
    // r[i + n·j] (i по x, j по y) → φ; h — шаг
    void solve(std::vector<double>& r, double h) const {
        const int n = n_;
        const std::size_t sn = static_cast<std::size_t>(n);
        std::vector<double> t(r.size()), a(sn), b(sn), cc(sn), d(sn);
        // прямое преобразование по x: t[k + n·j] = Σ_i C[k][i]·r[i + n·j]
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                double s = 0;
                const double* ck = &c_[std::size_t(k * n)];
                const double* rj = &r[std::size_t(j * n)];
                for (int i = 0; i < n; ++i) s += ck[i] * rj[i];
                t[std::size_t(k + n * j)] = s * h * h;
            }
        // по y: φ̂_{j−1} + (λ_k − 2)·φ̂_j + φ̂_{j+1} = h²·r̂_j, у стенок отражение (диагональ +1)
        for (int k = 0; k < n; ++k) {
            const double lk = lam_[std::size_t(k)];
            for (int j = 0; j < n; ++j) {
                a[std::size_t(j)] = j > 0 ? 1.0 : 0.0;
                cc[std::size_t(j)] = j + 1 < n ? 1.0 : 0.0;
                b[std::size_t(j)] = lk - 2 + (j == 0 ? 1 : 0) + (j + 1 == n ? 1 : 0);
                d[std::size_t(j)] = t[std::size_t(k + n * j)];
            }
            if (k == 0) {   // φ̂(0) = 0 вместо первого уравнения (система совместна, ранг n − 1)
                b[0] = 1;
                cc[0] = 0;
                d[0] = 0;
            }
            for (int j = 1; j < n; ++j) {   // прогонка
                const double m = a[std::size_t(j)] / b[std::size_t(j - 1)];
                b[std::size_t(j)] -= m * cc[std::size_t(j - 1)];
                d[std::size_t(j)] -= m * d[std::size_t(j - 1)];
            }
            d[std::size_t(n - 1)] /= b[std::size_t(n - 1)];
            for (int j = n - 2; j >= 0; --j)
                d[std::size_t(j)] = (d[std::size_t(j)] - cc[std::size_t(j)] * d[std::size_t(j + 1)]) / b[std::size_t(j)];
            for (int j = 0; j < n; ++j) t[std::size_t(k + n * j)] = d[std::size_t(j)];
        }
        // обратное: r[i + n·j] = Σ_k C[k][i]·t[k + n·j]
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                double s = 0;
                for (int k = 0; k < n; ++k) s += c_[std::size_t(k * n + i)] * t[std::size_t(k + n * j)];
                r[std::size_t(i + n * j)] = s;
            }
    }

private:
    int n_;
    std::vector<double> c_, lam_;
};

}  // namespace

double interp1(const std::vector<double>& xs, const std::vector<double>& ys, double x) {
    if (xs.empty()) return 0;
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back()) return ys.back();
    const auto it = std::upper_bound(xs.begin(), xs.end(), x);
    const std::size_t k = static_cast<std::size_t>(it - xs.begin());
    const double t = (x - xs[k - 1]) / (xs[k] - xs[k - 1]);
    return ys[k - 1] + (ys[k] - ys[k - 1]) * t;
}

Cavity2DResult solveLidDrivenCavity(const Cavity2DOptions& o) {
    const int N = o.n;
    if (N < 8 || N % 2 != 0) throw std::invalid_argument("ns2d: n должно быть чётным и не меньше 8");
    if (!(o.re > 0)) throw std::invalid_argument("ns2d: Re должно быть > 0");
    const double h = 1.0 / N, nu = 1.0 / o.re;
    const double dt = o.cfl * std::min(h, 0.25 * h * h * o.re);
    // u(i, j): i = 0…N — вертикальные грани x = i·h; j = 0…N+1 — ряды ячеек y = (j − ½)·h (0 и N+1 — фиктивные)
    // v(i, j): i = 0…N+1 — столбцы ячеек x = (i − ½)·h (0 и N+1 — фиктивные); j = 0…N — горизонтальные грани y = j·h
    const int nuX = N + 1, nuY = N + 2, nvX = N + 2, nvY = N + 1;
    std::vector<double> u(std::size_t(nuX * nuY), 0.0), v(std::size_t(nvX * nvY), 0.0);
    auto U = [&](int i, int j) -> double& { return u[std::size_t(i + nuX * j)]; };
    auto V = [&](int i, int j) -> double& { return v[std::size_t(i + nvX * j)]; };
    std::vector<double> hu(u.size(), 0.0), hv(v.size(), 0.0), hu0(u.size(), 0.0), hv0(v.size(), 0.0);
    auto ghosts = [&] {
        for (int i = 0; i <= N; ++i) {
            U(i, 0) = -U(i, 1);              // дно: u = 0
            U(i, N + 1) = 2.0 - U(i, N);     // крышка: u = 1
        }
        for (int j = 0; j <= N; ++j) {
            V(0, j) = -V(1, j);              // боковые стенки: v = 0
            V(N + 1, j) = -V(N, j);
        }
    };
    NeumannPoisson poisson(N);
    std::vector<double> rhs(std::size_t(N * N));
    Cavity2DResult res;
    res.n = N;
    ghosts();
    for (int step = 0; step < o.maxSteps; ++step) {
        // конвекция −(∂uu/∂x + ∂uv/∂y) и вязкость ν∇²u (консервативная центральная форма Harlow–Welch)
        for (int j = 1; j <= N; ++j)
            for (int i = 1; i < N; ++i) {
                const double ue = 0.5 * (U(i, j) + U(i + 1, j)), uw = 0.5 * (U(i - 1, j) + U(i, j));
                const double un = 0.5 * (U(i, j) + U(i, j + 1)), us = 0.5 * (U(i, j - 1) + U(i, j));
                const double vn = 0.5 * (V(i, j) + V(i + 1, j)), vs = 0.5 * (V(i, j - 1) + V(i + 1, j - 1));
                const double conv = (ue * ue - uw * uw + un * vn - us * vs) / h;
                const double lap = (U(i + 1, j) + U(i - 1, j) + U(i, j + 1) + U(i, j - 1) - 4 * U(i, j)) / (h * h);
                hu[std::size_t(i + nuX * j)] = -conv + nu * lap;
            }
        for (int j = 1; j < N; ++j)
            for (int i = 1; i <= N; ++i) {
                const double ue = 0.5 * (U(i, j) + U(i, j + 1)), uw = 0.5 * (U(i - 1, j) + U(i - 1, j + 1));
                const double ve = 0.5 * (V(i, j) + V(i + 1, j)), vw = 0.5 * (V(i - 1, j) + V(i, j));
                const double vn = 0.5 * (V(i, j) + V(i, j + 1)), vs = 0.5 * (V(i, j - 1) + V(i, j));
                const double conv = (ue * ve - uw * vw + vn * vn - vs * vs) / h;
                const double lap = (V(i + 1, j) + V(i - 1, j) + V(i, j + 1) + V(i, j - 1) - 4 * V(i, j)) / (h * h);
                hv[std::size_t(i + nvX * j)] = -conv + nu * lap;
            }
        // Адамс–Башфорт 2 (первый шаг — Эйлер)
        const double a1 = step == 0 ? 1.0 : 1.5, a0 = step == 0 ? 0.0 : -0.5;
        std::vector<double> uOld = u, vOld = v;
        for (int j = 1; j <= N; ++j)
            for (int i = 1; i < N; ++i) {
                const std::size_t q = std::size_t(i + nuX * j);
                u[q] += dt * (a1 * hu[q] + a0 * hu0[q]);
            }
        for (int j = 1; j < N; ++j)
            for (int i = 1; i <= N; ++i) {
                const std::size_t q = std::size_t(i + nvX * j);
                v[q] += dt * (a1 * hv[q] + a0 * hv0[q]);
            }
        std::swap(hu, hu0);
        std::swap(hv, hv0);
        // проекция: ∇²φ = div u*/dt, u = u* − dt·∇φ
        for (int j = 1; j <= N; ++j)
            for (int i = 1; i <= N; ++i)
                rhs[std::size_t((i - 1) + N * (j - 1))] = (U(i, j) - U(i - 1, j) + V(i, j) - V(i, j - 1)) / (h * dt);
        poisson.solve(rhs, h);
        auto phi = [&](int i, int j) { return rhs[std::size_t((i - 1) + N * (j - 1))]; };
        for (int j = 1; j <= N; ++j)
            for (int i = 1; i < N; ++i) U(i, j) -= dt * (phi(i + 1, j) - phi(i, j)) / h;
        for (int j = 1; j < N; ++j)
            for (int i = 1; i <= N; ++i) V(i, j) -= dt * (phi(i, j + 1) - phi(i, j)) / h;
        ghosts();
        double r = 0;
        for (std::size_t q = 0; q < u.size(); ++q) r = std::max(r, std::abs(u[q] - uOld[q]));
        for (std::size_t q = 0; q < v.size(); ++q) r = std::max(r, std::abs(v[q] - vOld[q]));
        r /= dt;
        res.steps = step + 1;
        res.residual = r;
        if (!std::isfinite(r)) break;
        if (r < o.tol && step > 10) {
            res.converged = true;
            break;
        }
    }
    double dmax = 0;
    for (int j = 1; j <= N; ++j)
        for (int i = 1; i <= N; ++i) dmax = std::max(dmax, std::abs(U(i, j) - U(i - 1, j) + V(i, j) - V(i, j - 1)));
    res.divMax = dmax;
    // осевые линии: u на грани i = N/2 (x = 0,5) по рядам ячеек + стенки; v на грани j = N/2 (y = 0,5)
    res.y.push_back(0);
    res.uCenter.push_back(0);
    for (int j = 1; j <= N; ++j) {
        res.y.push_back((j - 0.5) * h);
        res.uCenter.push_back(U(N / 2, j));
    }
    res.y.push_back(1);
    res.uCenter.push_back(1);
    res.x.push_back(0);
    res.vCenter.push_back(0);
    for (int i = 1; i <= N; ++i) {
        res.x.push_back((i - 0.5) * h);
        res.vCenter.push_back(V(i, N / 2));
    }
    res.x.push_back(1);
    res.vCenter.push_back(0);
    // функция тока в узлах: ψ(x_i, y_j) = ∫₀^y u dy по грани i
    res.psiMin = 0;
    for (int i = 1; i < N; ++i) {
        double psi = 0;
        for (int j = 1; j <= N; ++j) {
            psi += U(i, j) * h;
            if (psi < res.psiMin) {
                res.psiMin = psi;
                res.vortexX = i * h;
                res.vortexY = j * h;
            }
        }
    }
    // поле в узлах сетки (для 3D-полей): u, v — средние по соседним граням (стенки — через фиктивные ячейки), ψ = ∫u dy
    ghosts();
    const int M = N + 1;
    res.nodeU.assign(std::size_t(M * M), 0.0);
    res.nodeV.assign(std::size_t(M * M), 0.0);
    res.nodePsi.assign(std::size_t(M * M), 0.0);
    for (int j = 0; j <= N; ++j)
        for (int i = 0; i <= N; ++i) {
            const std::size_t q = std::size_t(i + M * j);
            res.nodeU[q] = (j == N && i > 0 && i < N) ? 1.0 : 0.5 * (U(i, j) + U(i, j + 1));
            res.nodeV[q] = 0.5 * (V(i, j) + V(i + 1, j));
            if (j > 0) res.nodePsi[q] = res.nodePsi[std::size_t(i + M * (j - 1))] + U(i, j) * h;
        }
    return res;
}

}  // namespace vtol::physics
