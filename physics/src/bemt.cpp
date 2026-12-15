#include "vtol/physics/bemt.hpp"

#include <algorithm>
#include <cmath>

#include "vtol/physics/polardb.hpp"
#include "vtol/physics/util.hpp"

namespace vtol::physics {

BladeGeom makeBlade(const Rotor& rotor, int nStations) {
    BladeGeom b;
    b.R = rotor.diameter / 2;
    b.B = std::max(1, rotor.blades);
    b.Rhub = 0.12 * b.R;
    const double pitch = rotor.pitchInch * 0.0254;
    Airfoil def;
    def.name = "NACA 4410";
    if (!rotor.blade.empty()) {
        b.Rhub = rotor.blade.front().rR * b.R;
        // равномерно по r между заданными станциями
        std::vector<double> rr, cc, tw;
        for (auto& s : rotor.blade) { rr.push_back(s.rR); cc.push_back(s.chordR); tw.push_back(s.twistDeg); }
        for (int i = 0; i < nStations; ++i) {
            double x = rr.front() + (rr.back() - rr.front()) * (i + 0.5) / nStations;
            b.r.push_back(x * b.R);
            b.chord.push_back(interp1(rr, cc, x) * b.R);
            b.beta.push_back(deg2rad(interp1(rr, tw, x)));
            Airfoil af = def;
            for (auto& s : rotor.blade)
                if (s.rR <= x && !s.airfoil.empty()) af.name = s.airfoil;
            b.airfoil.push_back(af);
        }
        return b;
    }
    for (int i = 0; i < nStations; ++i) {
        // сгущение к концу лопасти
        double t = (i + 0.5) / nStations;
        double x = 0.12 + 0.88 * std::sin(0.5 * kPi * t);
        double cR = x < 0.25 ? 0.08 + 0.03 * (x - 0.12) / 0.13 : 0.11 - 0.06 * std::pow((x - 0.25) / 0.75, 1.3);
        // калибровка по стендовым данным Hobbywing V6215 + 22.1×7.4 (46 В): хорда ×1,5, установка +1°
        // даёт тягу в пределах ±4 % на 2900…7200 об/мин (см. tests, README)
        cR *= 1.5;
        b.r.push_back(x * b.R);
        b.chord.push_back(cR * b.R);
        b.beta.push_back(std::atan(pitch / (2 * kPi * x * b.R)) + deg2rad(1.0));
        b.airfoil.push_back(def);
    }
    return b;
}

namespace {

double prandtl(int B, double r, double R, double Rhub, double phi) {
    const double s = std::max(std::abs(std::sin(phi)), 1e-3);
    const double ft = B * (R - r) / (2 * r * s);
    const double fh = B * (r - Rhub) / (2 * r * s);
    const double Ft = 2 / kPi * std::acos(std::clamp(std::exp(-ft), 0.0, 1.0));
    const double Fh = 2 / kPi * std::acos(std::clamp(std::exp(-fh), 0.0, 1.0));
    return std::max(Ft * Fh, 0.02);
}

}  // namespace

BemtResult solveBemt(const BladeGeom& b, double omega, const DiskInflow& in, int /*spin*/, const BemtOptions& o) {
    BemtResult res;
    const std::size_t n = b.r.size();
    if (n < 2 || omega <= 0) return res;
    std::vector<double> dr(n);
    for (std::size_t i = 0; i < n; ++i) {
        double lo = i == 0 ? b.Rhub : 0.5 * (b.r[i - 1] + b.r[i]);
        double hi = i + 1 == n ? b.R : 0.5 * (b.r[i] + b.r[i + 1]);
        dr[i] = hi - lo;
    }
    const int nPsi = in.Vp > 1e-3 ? std::max(4, o.nPsi) : 1;
    auto& db = PolarDB::instance();
    std::vector<double> vi(n, 0.0), vt(n, 0.0), dT(n), dFt(n), dMx(n), dMy(n), dH(n), dY(n), phi(n), alf(n), Re(n);
    const double A = kPi * b.R * b.R;
    // начальная оценка средней индуктивной скорости для перекоса
    double viMean = 0;
    for (int outer = 0; outer < (o.swirl ? 4 : 2); ++outer) {
        const double chi = std::atan2(in.Vp, std::max(in.Va + viMean, 1e-3));
        const double kx = std::tan(0.5 * std::min(chi, deg2rad(85.0)));
        for (std::size_t i = 0; i < n; ++i) {
            const double r = b.r[i], c = b.chord[i];
            // лопастные нагрузки при данной v_i (среднее по азимуту)
            auto blade = [&](double v, double& t, double& ft, double& mx, double& my, double& h, double& y,
                             double& phiMean, double& aMean, double& reMean) {
                t = ft = mx = my = h = y = phiMean = aMean = reMean = 0;
                for (int k = 0; k < nPsi; ++k) {
                    const double psi = 2 * kPi * (k + 0.5) / nPsi;
                    const double Ut = omega * r + in.Vp * std::sin(psi) - vt[i];
                    const double Up = in.Va + v * (1 + kx * (r / b.R) * std::cos(psi));
                    const double W2 = Ut * Ut + Up * Up, W = std::sqrt(W2);
                    const double ph = std::atan2(Up, Ut);
                    const double al = b.beta[i] - ph;
                    const double re = o.rho * W * c / o.mu;
                    double cl, cd, cm;
                    db.eval(b.airfoil[i], re, W / o.a, al, cl, cd, cm);
                    const double q = 0.5 * o.rho * W2;
                    const double cn = cl * std::cos(ph) - cd * std::sin(ph);
                    const double ct = cl * std::sin(ph) + cd * std::cos(ph);
                    const double tt = b.B * q * c * cn, ff = b.B * q * c * ct;
                    t += tt; ft += ff;
                    if (nPsi > 1) {  // осевой поток (nPsi = 1): нагрузка осесимметрична, H = Y = 0, моментов на втулке нет
                        mx += tt * r * std::sin(psi);
                        my += -tt * r * std::cos(psi);
                        h += ff * std::sin(psi);
                        y += -ff * std::cos(psi);
                    }
                    phiMean += ph; aMean += al; reMean += re;
                }
                t /= nPsi; ft /= nPsi; mx /= nPsi; my /= nPsi; h /= nPsi; y /= nPsi;
                phiMean /= nPsi; aMean /= nPsi; reMean /= nPsi;
            };
            auto resid = [&](double v) {
                double t, ft, mx, my, h, y, ph, al, re;
                blade(v, t, ft, mx, my, h, y, ph, al, re);
                const double phi0 = std::atan2(in.Va + v, omega * r);
                const double F = o.tipLoss ? prandtl(b.B, r, b.R, b.Rhub, phi0) : 1.0;
                const double U = std::sqrt(in.Vp * in.Vp + (in.Va + v) * (in.Va + v));
                return 4 * kPi * r * o.rho * F * v * U - t;
            };
            // скобка корня
            double lo = in.Va > 0 ? -0.9 * in.Va : 0.0, hi = 0.5 * omega * r + 1.0;
            double glo = resid(lo), ghi = resid(hi);
            if (glo > 0 && in.Va > 0) { lo = -0.99 * in.Va; glo = resid(lo); }
            double v = 0;
            if (glo * ghi > 0) {
                v = std::abs(glo) < std::abs(ghi) ? lo : hi;
                res.converged = false;
            } else {
                for (int it = 0; it < 48; ++it) {
                    double mid = 0.5 * (lo + hi), gm = resid(mid);
                    if ((gm < 0) == (glo < 0)) { lo = mid; glo = gm; } else { hi = mid; }
                    if (hi - lo < 1e-5) break;
                }
                v = 0.5 * (lo + hi);
            }
            vi[i] = v;
            double t, ft, mx, my, h, y, ph, al, re;
            blade(v, t, ft, mx, my, h, y, ph, al, re);
            dT[i] = t; dFt[i] = ft; dMx[i] = mx; dMy[i] = my; dH[i] = h; dY[i] = y;
            phi[i] = ph; alf[i] = al; Re[i] = re;
            if (o.swirl) {
                const double phi0 = std::atan2(in.Va + v, omega * r);
                const double F = o.tipLoss ? prandtl(b.B, r, b.R, b.Rhub, phi0) : 1.0;
                const double U = std::max(std::sqrt(in.Vp * in.Vp + (in.Va + v) * (in.Va + v)), 0.1);
                vt[i] = std::clamp(ft / (4 * kPi * r * o.rho * U * F), 0.0, 0.3 * omega * r);
            }
        }
        double sumT = 0, sumA = 0;
        for (std::size_t i = 0; i < n; ++i) { sumT += vi[i] * 2 * kPi * b.r[i] * dr[i]; sumA += 2 * kPi * b.r[i] * dr[i]; }
        viMean = sumT / std::max(sumA, 1e-9);
    }
    for (std::size_t i = 0; i < n; ++i) {
        res.T += dT[i] * dr[i];
        res.Q += dFt[i] * b.r[i] * dr[i];
        res.Mx += dMx[i] * dr[i];
        res.My += dMy[i] * dr[i];
        res.H += dH[i] * dr[i];
        res.Y += dY[i] * dr[i];
        res.rR.push_back(b.r[i] / b.R);
        res.dTdr.push_back(dT[i]);
        res.dQdr.push_back(dFt[i] * b.r[i]);
        res.vi.push_back(vi[i]);
        res.vt.push_back(vt[i]);
        res.phiDeg.push_back(rad2deg(phi[i]));
        res.alphaDeg.push_back(rad2deg(alf[i]));
        res.Re.push_back(Re[i]);
    }
    res.viMean = viMean;
    res.P = res.Q * omega;
    const double nrev = omega / (2 * kPi), D = 2 * b.R;
    res.CT = res.T / (o.rho * nrev * nrev * std::pow(D, 4));
    res.CP = res.P / (o.rho * nrev * nrev * nrev * std::pow(D, 5));
    res.J = in.Va / (nrev * D);
    res.eta = res.P > 0 ? res.T * in.Va / res.P : 0;
    res.FM = (res.P > 0 && res.T > 0) ? std::pow(res.T, 1.5) / (std::sqrt(2 * o.rho * A) * res.P) : 0;
    res.tipMach = std::sqrt(std::pow(omega * b.R + in.Vp, 2) + in.Va * in.Va) / o.a;
    if (in.Va < 0) {
        const double vh = std::sqrt(std::max(res.T, 0.0) / (2 * o.rho * A));
        if (-in.Va < 2 * vh) res.warning = "режим кольцевого вихря: теория импульсов неточна";
    }
    if (!res.converged && res.warning.empty()) res.warning = "BEMT: на части радиусов корень не найден";
    return res;
}

double omegaForThrust(const BladeGeom& b, double thrust, const DiskInflow& in, int spin, const BemtOptions& o,
                      double omegaMax) {
    if (thrust <= 0) return 0;
    BemtOptions oo = o;
    oo.swirl = false;  // быстрый подбор без закрутки, уточнение — снаружи
    double lo = 1.0, hi = omegaMax;
    if (solveBemt(b, hi, in, spin, oo).T < thrust) return 0;
    for (int it = 0; it < 30; ++it) {
        double mid = 0.5 * (lo + hi);
        if (solveBemt(b, mid, in, spin, oo).T < thrust) lo = mid; else hi = mid;
        if (hi - lo < 0.2) break;
    }
    // уточнение с полной моделью (секущие)
    double w0 = 0.5 * (lo + hi), t0 = solveBemt(b, w0, in, spin, o).T - thrust;
    double w1 = w0 * 1.02, t1 = solveBemt(b, w1, in, spin, o).T - thrust;
    for (int it = 0; it < 6 && std::abs(t1) > 1e-3 * thrust; ++it) {
        double w2 = w1 - t1 * (w1 - w0) / (t1 - t0);
        w0 = w1; t0 = t1; w1 = std::clamp(w2, 1.0, omegaMax);
        t1 = solveBemt(b, w1, in, spin, o).T - thrust;
    }
    return w1;
}

RotorPose rotorPose(const Rotor& r, double tiltDeg) {
    const Vec3 k = r.tiltAxis.normalized();
    const double a = deg2rad(tiltDeg);
    RotorPose p;
    p.hub = r.tiltPivot + rotate(r.hub - r.tiltPivot, k, a);
    p.axis = rotate(r.thrustAxisCruise.normalized(), k, a).normalized();
    return p;
}

RotorResult rotorLoads(const Rotor& rotor, const BladeGeom& b, double tiltDeg, double omega, const Vec3& airVel,
                       const Vec3& ref, const BemtOptions& o, BemtResult* raw, Vec3* xhOut) {
    const RotorPose pose = rotorPose(rotor, tiltDeg);
    const Vec3 nAx = pose.axis;
    DiskInflow in;
    in.Va = -airVel.dot(nAx);
    Vec3 vp = airVel - nAx * airVel.dot(nAx);
    in.Vp = vp.norm();
    Vec3 xh = in.Vp > 1e-6 ? vp / in.Vp : (std::abs(nAx.z) < 0.9 ? Vec3{0, 0, 1} : Vec3{1, 0, 0});
    xh = (xh - nAx * xh.dot(nAx)).normalized();
    const Vec3 yh = nAx.cross(xh);
    if (xhOut) *xhOut = xh;
    BemtResult br = solveBemt(b, omega, in, rotor.spin, o);
    // расчёт выполнен для вращения вокруг +n; spin = +1 по контракту — вращение вокруг −n (зеркало по y_h)
    const double m = rotor.spin > 0 ? -1.0 : 1.0;
    const Vec3 F = nAx * br.T + xh * br.H + yh * (m * br.Y);
    const Vec3 Mhub = xh * (m * br.Mx) + yh * br.My + nAx * (-m * br.Q);
    RotorResult rr;
    rr.rotorId = rotor.id;
    rr.rpm = omega * 60 / (2 * kPi);
    rr.thrust = br.T; rr.torque = br.Q; rr.power = br.P;
    rr.CT = br.CT; rr.CP = br.CP; rr.efficiency = br.eta; rr.advanceRatio = br.J;
    rr.figureOfMerit = br.FM; rr.tipMach = br.tipMach;
    rr.hubLoads.force = F;
    rr.hubLoads.ref = ref;
    rr.hubLoads.moment = Mhub + (pose.hub - ref).cross(F);
    rr.rR = br.rR; rr.dTdr = br.dTdr; rr.dQdr = br.dQdr; rr.inflowAngleDeg = br.phiDeg; rr.alphaDeg = br.alphaDeg;
    rr.Re = br.Re;
    rr.slipstreamVelocity = in.Va + 2 * br.viMean;
    if (raw) *raw = br;
    return rr;
}

}  // namespace vtol::physics
