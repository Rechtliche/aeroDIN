// Поле невязкого течения вокруг профиля: скорость и Cp вне контура, сетка O-типа, линии тока.
// Скорость в точке — набегающий поток плюс индукция панелей с линейным вихрем (Kuethe–Chow):
// те же коэффициенты, что в матрице влияния (airfoil2d.cpp), с направлением θ_i = 0, то есть
// касательная составляющая даёт u, нормальная — v.
#include <algorithm>
#include <cmath>

#include "vtol/physics/airfoil2d.hpp"

namespace vtol::physics {

Pt2 PanelAirfoil::velocityAt(const std::vector<double>& g, double alpha, double x, double y) const {
    double u = std::cos(alpha), v = std::sin(alpha);
    for (std::size_t j = 0; j < n_; ++j) {
        // далеко от панели (≥ 10 длин) — точечный вихрь Γ = 2π·½(g_j + g_{j+1})·S в середине панели:
        // поправка линейного распределения ~ (S/d)/6 от вклада панели, то есть < 2 % вклада и ≪ 1e-3 V∞ в сумме
        const double rx = x - xc_[j], ry = y - yc_[j];
        const double r2 = rx * rx + ry * ry;
        if (r2 > 100 * S_[j] * S_[j]) {
            const double G = 0.5 * (g[j] + g[j + 1]) * S_[j] / r2;
            u += G * ry;
            v -= G * rx;
            continue;
        }
        const double ct = std::cos(th_[j]), st = std::sin(th_[j]);
        const double c2 = std::cos(2 * th_[j]), s2 = std::sin(2 * th_[j]);
        const double dx = x - X_[j], dy = y - Y_[j];
        const double A = -dx * ct - dy * st;
        const double B = dx * dx + dy * dy;
        if (B < 1e-24) continue;  // в самом узле (на контуре); поле там берётся с контура
        const double C = -st;     // sin(θ_i − θ_j) при θ_i = 0
        const double D = ct;      // cos(θ_i − θ_j)
        const double E = dx * st - dy * ct;
        const double arg = 1 + S_[j] * (S_[j] + 2 * A) / B;
        if (arg <= 1e-300) continue;  // на самой панели
        const double F = std::log(arg);
        const double G = std::atan2(E * S_[j], B + A * S_[j]);
        const double P = -dx * s2 + dy * c2;  // dx·sin(θ_i − 2θ_j) + dy·cos(θ_i − 2θ_j)
        const double Q = dx * c2 + dy * s2;   // dx·cos(θ_i − 2θ_j) − dy·sin(θ_i − 2θ_j)
        const double cn2 = D + 0.5 * Q * F / S_[j] - (A * C + D * E) * G / S_[j];
        const double cn1 = 0.5 * D * F + C * G - cn2;
        const double ct2 = C + 0.5 * P * F / S_[j] + (A * D - C * E) * G / S_[j];
        const double ct1 = 0.5 * C * F - D * G - ct2;
        u += ct1 * g[j] + ct2 * g[j + 1];
        v += cn1 * g[j] + cn2 * g[j + 1];
    }
    return {u, v};
}

bool PanelAirfoil::inside(double x, double y) const {
    bool in = false;
    const std::size_t m = X_.size();
    for (std::size_t i = 0, k = m - 1; i < m; k = i++) {
        if ((Y_[i] > y) != (Y_[k] > y) && x < (X_[k] - X_[i]) * (y - Y_[i]) / (Y_[k] - Y_[i]) + X_[i]) in = !in;
    }
    return in;
}

FlowField2D PanelAirfoil::flowField(double alpha, const FlowFieldOptions& o) const {
    FlowField2D f;
    const std::vector<double> g = inviscidGamma(alpha);
    std::vector<double> vt, cps;
    double cl = 0, cm = 0;
    loads(g, alpha, vt, cl, cm, cps);

    const int na = static_cast<int>(n_) + 1;
    const int nr = std::max(2, o.rings);
    const double R = std::max(0.6, o.radius);
    const double k = std::max(0.1, o.stretch);
    const Pt2 c0{0.5, 0.0};
    f.nAround = na;
    f.nRings = nr;
    f.closedTE = std::hypot(X_[0] - X_[n_], Y_[0] - Y_[n_]) < 1e-9;

    // Узел контура → точка окружности: низ (ЗК → носок) на нижнюю половину, верх на верхнюю,
    // по доле длины дуги (тот же порядок обхода по часовой — линии сетки не пересекаются).
    std::vector<double> s(static_cast<std::size_t>(na), 0.0);
    for (std::size_t i = 1; i < s.size(); ++i) s[i] = s[i - 1] + S_[i - 1];
    std::size_t kLE = 0;
    for (std::size_t i = 1; i < X_.size(); ++i)
        if (X_[i] < X_[kLE]) kLE = i;
    const double sLE = std::max(s[kLE], 1e-12), sT = s.back();
    std::vector<Pt2> outer(static_cast<std::size_t>(na));
    for (std::size_t i = 0; i < outer.size(); ++i) {
        const double phi = i <= kLE ? -kPi * s[i] / sLE : -kPi - kPi * (s[i] - sLE) / std::max(sT - sLE, 1e-12);
        outer[i] = {c0.x + R * std::cos(phi), c0.y + R * std::sin(phi)};
    }

    f.pts.resize(static_cast<std::size_t>(na * (nr + 1)));
    f.vel.resize(f.pts.size());
    f.cp.resize(f.pts.size());
    for (int j = 0; j <= nr; ++j) {
        const double t = static_cast<double>(j) / nr;
        const double w = (std::exp(k * t) - 1) / (std::exp(k) - 1);
        for (int i = 0; i < na; ++i) {
            const std::size_t q = static_cast<std::size_t>(j * na + i);
            const std::size_t ii = static_cast<std::size_t>(i);
            Pt2 p{X_[ii] + w * (outer[ii].x - X_[ii]), Y_[ii] + w * (outer[ii].y - Y_[ii])};
            Pt2 V;
            if (j == 0) {
                // на контуре — скорость панельного решения (та же, что даёт Cp профиля): среднее соседних панелей
                double vx = 0, vy = 0;
                int m = 0;
                for (std::size_t pnl : {ii - 1, ii})
                    if (pnl < n_) { vx += vt[pnl] * std::cos(th_[pnl]); vy += vt[pnl] * std::sin(th_[pnl]); ++m; }
                V = {vx / m, vy / m};
            } else {
                V = velocityAt(g, alpha, p.x, p.y);
            }
            f.pts[q] = p;
            f.vel[q] = V;
            f.cp[q] = 1 - (V.x * V.x + V.y * V.y);
        }
    }

    // Линии тока: затравки на входной половине окружности, равномерно поперёк потока.
    const int ns = std::max(0, o.streamlines);
    const double h = std::max(1e-4, o.streamStep);
    const Pt2 d{std::cos(alpha), std::sin(alpha)}, nrm{-std::sin(alpha), std::cos(alpha)};
    const double etaMax = std::min(0.9 * R, 0.5);
    auto dir = [&](const Pt2& p, double& speed) {
        Pt2 V = velocityAt(g, alpha, p.x, p.y);
        speed = std::hypot(V.x, V.y);
        return speed > 1e-12 ? Pt2{V.x / speed, V.y / speed} : Pt2{0, 0};
    };
    const int maxSteps = static_cast<int>(6 * R / h) + 10;
    for (int l = 0; l < ns; ++l) {
        const double eta = ns == 1 ? 0.0 : -etaMax + 2 * etaMax * l / (ns - 1);
        const double back = std::sqrt(std::max(R * R - eta * eta, 0.0)) * 0.999;
        Pt2 p{c0.x - back * d.x + eta * nrm.x, c0.y - back * d.y + eta * nrm.y};
        std::vector<Pt2> line;
        std::vector<double> lcp;
        for (int st = 0; st < maxSteps; ++st) {
            double sp = 0;
            const Pt2 k1 = dir(p, sp);
            line.push_back(p);
            lcp.push_back(1 - sp * sp);
            if (sp < 0.02) break;  // точка торможения
            if (st > 0 && std::hypot(p.x - c0.x, p.y - c0.y) > R) break;  // вышла из области
            double s2 = 0, s3 = 0, s4 = 0;
            const Pt2 k2 = dir({p.x + 0.5 * h * k1.x, p.y + 0.5 * h * k1.y}, s2);
            const Pt2 k3 = dir({p.x + 0.5 * h * k2.x, p.y + 0.5 * h * k2.y}, s3);
            const Pt2 k4 = dir({p.x + h * k3.x, p.y + h * k3.y}, s4);
            const Pt2 pn{p.x + h / 6 * (k1.x + 2 * k2.x + 2 * k3.x + k4.x), p.y + h / 6 * (k1.y + 2 * k2.y + 2 * k3.y + k4.y)};
            if (inside(pn.x, pn.y)) break;
            p = pn;
        }
        if (line.size() >= 2) { f.streamlines.push_back(std::move(line)); f.streamCp.push_back(std::move(lcp)); }
    }
    return f;
}

}  // namespace vtol::physics
