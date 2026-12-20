// Флаттер (p-k, Теодорсен в полосах) и дивергенция половины поверхности. Метод — в flutter.hpp.
#include "vtol/physics/flutter.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace vtol::physics {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kGamma = 0.57721566490153286061;
}  // namespace

void besselJY01(double x, double& J0, double& J1, double& Y0, double& Y1) {
    if (!(x > 0)) {
        J0 = 1;
        J1 = 0;
        Y0 = Y1 = -std::numeric_limits<double>::infinity();
        return;
    }
    if (x <= 12) {
        // ряды A&S 9.1.10, 9.1.11 (n = 0, 1)
        const double z = -x * x / 4;
        double t0 = 1, t1 = 1;       // (−x²/4)^m/(m!)², (−x²/4)^m/(m!(m+1)!)
        double s0 = 0, s1 = 0, sy0 = 0, sy1 = 0, H = 0;   // H = H_m
        for (int m = 0; m < 200; ++m) {
            if (m > 0) {
                t0 *= z / (static_cast<double>(m) * m);
                t1 *= z / (static_cast<double>(m) * (m + 1));
                H += 1.0 / m;
            }
            s0 += t0;
            s1 += t1;
            sy0 += H * t0;
            sy1 += (-2 * kGamma + 2 * H + 1.0 / (m + 1)) * t1;  // ψ(m+1) + ψ(m+2) = −2γ + H_m + H_{m+1}
            if (m > 5 && std::fabs(t0) < 1e-18 * std::fabs(s0) && std::fabs(t1) < 1e-18 * std::max(std::fabs(s1), 1e-300)) break;
        }
        J0 = s0;
        J1 = 0.5 * x * s1;
        Y0 = 2 / kPi * (std::log(x / 2) + kGamma) * J0 - 2 / kPi * sy0;
        Y1 = 2 / kPi * std::log(x / 2) * J1 - 2 / (kPi * x) - 1 / kPi * (x / 2) * sy1;
        return;
    }
    // асимптотика Ганкеля A&S 9.2.5–9.2.10
    auto pq = [&](double nu, double& P, double& Q) {
        const double mu = 4 * nu * nu;
        P = 1;
        Q = 0;
        double a = 1, prev = 1e300;
        for (int k = 1; k <= 40; ++k) {
            a *= (mu - (2.0 * k - 1) * (2.0 * k - 1)) / (k * 8.0 * x);
            if (std::fabs(a) > prev) break;   // асимптотический ряд начал расти
            prev = std::fabs(a);
            const int sgn = ((k / 2) % 2 == 0) ? 1 : -1;
            if (k % 2 == 0) P += sgn * a;
            else Q += ((((k - 1) / 2) % 2 == 0) ? 1 : -1) * a;
        }
    };
    const double amp = std::sqrt(2 / (kPi * x));
    double P, Q;
    pq(0, P, Q);
    double chi = x - kPi / 4;
    J0 = amp * (P * std::cos(chi) - Q * std::sin(chi));
    Y0 = amp * (P * std::sin(chi) + Q * std::cos(chi));
    pq(1, P, Q);
    chi = x - 3 * kPi / 4;
    J1 = amp * (P * std::cos(chi) - Q * std::sin(chi));
    Y1 = amp * (P * std::sin(chi) + Q * std::cos(chi));
}

cplx theodorsenC(double k) {
    if (!(k > 1e-12)) return {1, 0};
    double J0, J1, Y0, Y1;
    besselJY01(k, J0, J1, Y0, Y1);
    const cplx H0(J0, -Y0), H1(J1, -Y1);   // H⁽²⁾ = J − iY
    return H1 / (H1 + cplx(0, 1) * H0);
}

std::vector<AeroStrip> aeroStrips(const BeamHalf& b, const std::vector<double>& f) {
    std::vector<AeroStrip> out;
    for (std::size_t i = 0; i < b.strips.size(); ++i) {
        const LoadStrip& l = b.strips[i];
        AeroStrip a;
        a.s = l.s;
        a.width = l.width;
        a.chord = l.chord;
        a.a = 2 * b.xea - 1;
        a.f = i < f.size() ? f[i] : 1.0;
        double xi = 0;
        b.locate(l.axisPoint, a.elem, xi);
        beamInterpolation(b, a.elem, xi, a.T);
        out.push_back(a);
    }
    return out;
}

namespace {
// Модальные прогиб и закрутка в середине каждой полосы: W[i][k], P[i][k].
void modalAtStrips(const std::vector<AeroStrip>& st, const std::vector<BeamMode>& modes, std::vector<std::vector<double>>& W,
                   std::vector<std::vector<double>>& P) {
    W.assign(st.size(), std::vector<double>(modes.size(), 0));
    P = W;
    for (std::size_t i = 0; i < st.size(); ++i)
        for (std::size_t k = 0; k < modes.size(); ++k)
            for (int a = 0; a < 6; ++a) {
                const int d = beamDof(st[i].elem, a);
                if (d < 0) continue;
                W[i][k] += st[i].T[0][a] * modes[k].q[static_cast<std::size_t>(d)];
                P[i][k] += st[i].T[2][a] * modes[k].q[static_cast<std::size_t>(d)];
            }
}

// Q = Φᵀ·A(ω, U)·Φ, N×N, по строкам.
std::vector<cplx> modalAero(const std::vector<AeroStrip>& st, const std::vector<std::vector<double>>& W,
                            const std::vector<std::vector<double>>& P, std::size_t N, double rho, double U, double omega) {
    std::vector<cplx> Q(N * N, 0.0);
    const cplx I(0, 1);
    for (std::size_t i = 0; i < st.size(); ++i) {
        const AeroStrip& s = st[i];
        const double b = 0.5 * s.chord, a = s.a, w = omega;
        const cplx C = theodorsenC(w * b / U) * s.f;
        const cplx Lw = kPi * rho * b * b * w * w - 2 * kPi * rho * U * b * C * I * w;
        const cplx Lp = kPi * rho * b * b * (I * w * U + w * w * b * a) + 2 * kPi * rho * U * b * C * (U + I * w * b * (0.5 - a));
        const cplx Mw = kPi * rho * b * b * b * a * w * w - 2 * kPi * rho * U * b * b * (a + 0.5) * C * I * w;
        const cplx Mp = kPi * rho * b * b * (-I * w * U * b * (0.5 - a) + w * w * b * b * (0.125 + a * a)) +
                        2 * kPi * rho * U * b * b * (a + 0.5) * C * (U + I * w * b * (0.5 - a));
        for (std::size_t k = 0; k < N; ++k)
            for (std::size_t l = 0; l < N; ++l)
                Q[k * N + l] += s.width * (W[i][k] * (Lw * W[i][l] + Lp * P[i][l]) + P[i][k] * (Mw * W[i][l] + Mp * P[i][l]));
    }
    return Q;
}

struct PkSolver {
    const std::vector<AeroStrip>& st;
    const std::vector<BeamMode>& modes;
    std::vector<std::vector<double>> W, P;
    double rho, g, wFloor;
    std::size_t N;

    PkSolver(const std::vector<AeroStrip>& s, const std::vector<BeamMode>& m, double r, double gs)
        : st(s), modes(m), rho(r), g(gs), N(m.size()) {
        modalAtStrips(st, modes, W, P);
        wFloor = 1e-3 * (modes.empty() ? 1.0 : modes.front().omega);
    }
    std::vector<cplx> roots(double U, double w) const {
        const std::vector<cplx> Q = modalAero(st, W, P, N, rho, U, w);
        Matrix A(2 * N, 2 * N);
        for (std::size_t k = 0; k < N; ++k) {
            A(k, N + k) = 1;
            const double lam = modes[k].omega * modes[k].omega;
            for (std::size_t l = 0; l < N; ++l) {
                const double kr = (k == l ? lam : 0.0);
                A(N + k, l) = -(kr - Q[k * N + l].real());
                A(N + k, N + l) = (Q[k * N + l].imag() - g * kr) / w;
            }
        }
        std::vector<cplx> lam;
        realEigenvalues(A, lam);
        return lam;
    }
    // Корень ветви при скорости U, начиная с оценки p0. ok = false, если итерация по ω не сошлась.
    cplx track(double U, cplx p0, bool& ok) const {
        double w = std::max(std::fabs(p0.imag()), wFloor);
        cplx best = p0, target = p0;
        ok = false;
        for (int it = 0; it < 80; ++it) {
            const std::vector<cplx> r = roots(U, w);
            double dmin = 1e300;
            for (const cplx& z : r) {
                if (z.imag() < -1e-12 * std::max(1.0, std::abs(z))) continue;
                const double d = std::abs(z - target);
                if (d < dmin) { dmin = d; best = z; }
            }
            const double wNew = std::max(std::fabs(best.imag()), wFloor);
            target = best;
            if (std::fabs(wNew - w) <= 1e-9 * std::max(w, 1.0)) { ok = true; break; }
            // сильно задемпфированная ветвь (ζ > 0,2) может колебаться между двумя близкими корнями: для поиска
            // флаттера это не важно, точность по ω 0,1 % считается сходимостью
            const double zeta = -best.real() / std::max(std::abs(best), 1e-300);
            if (it >= 40 && zeta > 0.2 && std::fabs(wNew - w) <= 1e-3 * std::max(w, 1.0)) { ok = true; break; }
            w = it < 40 ? wNew : 0.5 * (w + wNew);
        }
        return best;
    }
};
}  // namespace

double divergenceSpeed(const BeamHalf& b, const std::vector<AeroStrip>& st, double rho, double* qOut) {
    const std::size_t n = b.ndof();
    Matrix A0(n, n);
    for (const AeroStrip& s : st) {
        const double bb = 0.5 * s.chord;
        const double Lp = s.width * 4 * kPi * bb * s.f, Mp = s.width * 4 * kPi * bb * bb * (s.a + 0.5) * s.f;  // на q
        for (int r = 0; r < 6; ++r) {
            const int dr = beamDof(s.elem, r);
            if (dr < 0) continue;
            for (int c = 0; c < 6; ++c) {
                const int dc = beamDof(s.elem, c);
                if (dc < 0) continue;
                A0(static_cast<std::size_t>(dr), static_cast<std::size_t>(dc)) +=
                    s.T[0][r] * Lp * s.T[2][c] + s.T[2][r] * Mp * s.T[2][c];
            }
        }
    }
    LU lu(b.K);
    Matrix B(n, n);
    std::vector<double> col(n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) col[i] = A0(i, j);
        const std::vector<double> x = lu.solve(col);
        for (std::size_t i = 0; i < n; ++i) B(i, j) = x[i];
    }
    std::vector<cplx> lam;
    realEigenvalues(B, lam);
    double lmax = 0;
    for (const cplx& l : lam)
        if (std::fabs(l.imag()) <= 1e-8 * std::max(std::abs(l), 1e-300)) lmax = std::max(lmax, l.real());
    if (!(lmax > 0)) {
        if (qOut) *qOut = std::nan("");
        return std::nan("");
    }
    const double q = 1 / lmax;
    if (qOut) *qOut = q;
    return std::sqrt(2 * q / rho);
}

FlutterResult flutterAnalysis(const BeamHalf& b, const std::vector<AeroStrip>& st, const FlutterOptions& opt) {
    FlutterResult r;
    r.modes = beamModes(b, std::max(1, opt.nModes));
    const double vMax = opt.vMax, vMin = opt.vMin > 0 ? opt.vMin : 0.02 * vMax;
    const double dV = opt.vStep > 0 ? opt.vStep : (vMax - vMin) / 300;
    PkSolver pk(st, r.modes, opt.rho, opt.structuralDamping);
    double bMean = 0, wsum = 0;
    for (const auto& s : st) {
        bMean += 0.5 * s.chord * s.width;
        wsum += s.width;
    }
    bMean = wsum > 0 ? bMean / wsum : 0;
    r.Vf = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < r.modes.size(); ++j) {
        FlutterBranch br;
        br.mode = static_cast<int>(j);
        cplx p(0, r.modes[j].omega);
        double Uprev = 0;
        cplx pPrev = p;
        for (double U = vMin; U <= vMax + 1e-9 * vMax; U += dV) {
            bool ok = true;
            p = pk.track(U, p, ok);
            r.converged = r.converged && ok;
            br.U.push_back(U);
            br.omega.push_back(std::fabs(p.imag()));
            br.zeta.push_back(-p.real() / std::max(std::abs(p), 1e-300));
            if (Uprev > 0 && pPrev.real() < 0 && p.real() >= 0 && std::fabs(p.imag()) > 5 * pk.wFloor && Uprev < r.Vf) {
                double lo = Uprev, hi = U;
                cplx plo = pPrev, phi = p;
                for (int it = 0; it < 50 && hi - lo > 1e-6 * hi; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    bool okm = true;
                    const cplx pm = pk.track(mid, plo, okm);
                    if (pm.real() < 0) { lo = mid; plo = pm; }
                    else { hi = mid; phi = pm; }
                }
                // линейная интерполяция Re p = 0 внутри последнего отрезка
                const double t = plo.real() / (plo.real() - phi.real());
                const double Vf = lo + t * (hi - lo);
                if (Vf < r.Vf) {
                    r.flutter = true;
                    r.Vf = Vf;
                    r.omegaF = std::fabs(plo.imag()) + t * (std::fabs(phi.imag()) - std::fabs(plo.imag()));
                    r.kF = r.omegaF * bMean / Vf;
                    r.modeF = static_cast<int>(j);
                }
            }
            Uprev = U;
            pPrev = p;
        }
        r.branches.push_back(std::move(br));
    }
    if (!r.flutter) r.Vf = 0;
    double q = 0;
    const double vd = divergenceSpeed(b, st, opt.rho, &q);
    if (std::isfinite(vd)) {
        r.divergence = true;
        r.Vdiv = vd;
        r.qDiv = q;
    }
    if (!r.converged) r.note = "p-k: итерация по частоте не сошлась в части точек (ветви сливаются или корень вещественный)";
    return r;
}

}  // namespace vtol::physics
