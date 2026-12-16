#include "vtol/physics/sim6dof.hpp"

#include <algorithm>
#include <cmath>

#include "vtol/physics/util.hpp"

namespace vtol::physics {

namespace {
constexpr double kG = 9.80665;
using Quat = std::array<double, 4>;

// оси геометрии (x назад, y вправо, z вверх) → связанные (X вперёд, Y вправо, Z вниз): поворот на 180° вокруг y
Vec3 geomToBody(const Vec3& v) { return {-v.x, v.y, -v.z}; }

Mat3 inertiaToBody(const Mat3& J) {
    const double s[3] = {-1, 1, -1};
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[i][j] = s[i] * s[j] * J[i][j];
    return r;
}

Vec3 mul(const Mat3& A, const Vec3& v) {
    return {A[0][0] * v.x + A[0][1] * v.y + A[0][2] * v.z, A[1][0] * v.x + A[1][1] * v.y + A[1][2] * v.z,
            A[2][0] * v.x + A[2][1] * v.y + A[2][2] * v.z};
}

// решение A·x = b (3×3, Крамер)
Vec3 solve3(const Mat3& A, const Vec3& b) {
    auto det = [](const Mat3& M) {
        return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
               M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    };
    const double d = det(A);
    Vec3 x;
    for (int c = 0; c < 3; ++c) {
        Mat3 M = A;
        for (int r = 0; r < 3; ++r) M[r][c] = r == 0 ? b.x : (r == 1 ? b.y : b.z);
        (c == 0 ? x.x : (c == 1 ? x.y : x.z)) = det(M) / d;
    }
    return x;
}

// R(q): тело → NED
Mat3 dcm(const Quat& q) {
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    return Mat3{{{1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)},
                 {2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)},
                 {2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)}}};
}
Vec3 mulT(const Mat3& A, const Vec3& v) {
    return {A[0][0] * v.x + A[1][0] * v.y + A[2][0] * v.z, A[0][1] * v.x + A[1][1] * v.y + A[2][1] * v.z,
            A[0][2] * v.x + A[1][2] * v.y + A[2][2] * v.z};
}

double slopeChannel(const std::vector<std::pair<double, double>>& c, double t) {
    if (c.size() < 2 || t < c.front().first || t >= c.back().first) return 0;
    for (std::size_t i = 1; i < c.size(); ++i)
        if (t < c[i].first) return (c[i].second - c[i - 1].second) / std::max(c[i].first - c[i - 1].first, 1e-12);
    return 0;
}

double lerpChannel(const std::vector<std::pair<double, double>>& c, double t, bool step) {
    if (c.empty()) return 0;
    if (t <= c.front().first) return c.front().second;
    if (t >= c.back().first) return c.back().second;
    for (std::size_t i = 1; i < c.size(); ++i)
        if (t < c[i].first) {
            if (step) return c[i - 1].second;
            const double f = (t - c[i - 1].first) / std::max(c[i].first - c[i - 1].first, 1e-12);
            return c[i - 1].second + f * (c[i].second - c[i - 1].second);
        }
    return c.back().second;
}

struct Masses {
    double m = 0;
    Vec3 cg;
    Mat3 Ib{};
};

Masses massesAt(const Aircraft& ac, const FlightCondition& fc, const SimOptions& opt) {
    Masses r;
    if (!ac.masses.empty()) {
        const MassProperties mp = computeMassProperties(ac, fc);
        r.m = mp.mass;
        r.cg = mp.cg;
        r.Ib = inertiaToBody(mp.inertia);
    }
    if (r.m <= 0) {
        r.m = opt.massOverride;
        r.cg = ac.refPoint;
        r.Ib = inertiaToBody(opt.inertiaOverride);
    }
    return r;
}

FlightCondition conditionFor(const SimState& s, const SimInputs& in, const FlightCondition& base, const SimOptions& opt,
                             const Mat3& R) {
    FlightCondition fc = base;
    const Vec3 vAir = s.vBody - mulT(R, opt.windNED);  // скорость относительно воздуха, связанные оси
    const double V = vAir.norm();
    fc.airspeed = V;
    fc.alphaDeg = V > 1e-9 ? rad2deg(std::atan2(vAir.z, vAir.x)) : 0.0;
    fc.betaDeg = V > 1e-9 ? rad2deg(std::asin(std::clamp(vAir.y / V, -1.0, 1.0))) : 0.0;
    fc.windSpeed = 0;
    fc.omega = s.omegaBody;
    const double h = opt.altitude0 - s.posNED.z;
    fc.altitude = base.altitude + (h - opt.altitude0);
    fc.heightAboveGround = opt.groundEffect ? std::max(h, 0.0) : -1.0;
    for (const auto& [k, v] : in.controlsDeg) fc.controlsDeg[k] = v;
    for (const auto& [k, v] : in.rotors) fc.rotors[k] = v;
    return fc;
}
}  // namespace

SimInputs InputSchedule::at(double t, const SimInputs& base) const {
    SimInputs in = base;
    for (const auto& [key, c] : channels) {
        const auto p = key.find(':');
        const std::string kind = p == std::string::npos ? key : key.substr(0, p);
        const std::string id = p == std::string::npos ? "" : key.substr(p + 1);
        if (kind == "ctl") in.controlsDeg[id] = lerpChannel(c, t, false);
        else if (kind == "rpm") {
            in.rotors[id].rpm = lerpChannel(c, t, false);
            in.rotors[id].thrustN = 0;
            in.rpmRate[id] = slopeChannel(c, t);
        } else if (kind == "tilt") {
            in.rotors[id].tiltDeg = lerpChannel(c, t, false);
            in.tiltRateDegS[id] = slopeChannel(c, t);
        }
        else if (kind == "on") in.rotors[id].enabled = lerpChannel(c, t, true) > 0.5;
        else if (kind == "fx") in.extraForceBody.x = lerpChannel(c, t, false);
        else if (kind == "fz") in.extraForceBody.z = lerpChannel(c, t, false);
    }
    return in;
}

std::array<double, 4> quatFromEuler(double phi, double theta, double psi) {
    const double cp = std::cos(phi / 2), sp = std::sin(phi / 2), ct = std::cos(theta / 2), st = std::sin(theta / 2),
                 cs = std::cos(psi / 2), ss = std::sin(psi / 2);
    return {cp * ct * cs + sp * st * ss, sp * ct * cs - cp * st * ss, cp * st * cs + sp * ct * ss, cp * ct * ss - sp * st * cs};
}

Vec3 eulerFromQuat(const std::array<double, 4>& q) {
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    return {std::atan2(2 * (w * x + y * z), 1 - 2 * (x * x + y * y)), std::asin(std::clamp(2 * (w * y - z * x), -1.0, 1.0)),
            std::atan2(2 * (w * z + x * y), 1 - 2 * (y * y + z * z))};
}

SimState stateFromTrim(const FlightCondition& fc, double alphaDeg) {
    SimState s;
    const double a = deg2rad(alphaDeg);
    s.vBody = {fc.airspeed * std::cos(a), 0, fc.airspeed * std::sin(a)};
    s.quat = quatFromEuler(0, a, 0);
    return s;
}

SimInputs inputsFromTrim(const FlightCondition& fc, const TrimResult& tr) {
    SimInputs in;
    in.controlsDeg = fc.controlsDeg;
    for (const auto& [k, v] : tr.controlsDeg) in.controlsDeg[k] = v;
    in.rotors = fc.rotors;
    for (const auto& [k, v] : tr.rpm) {
        in.rotors[k].rpm = v;
        in.rotors[k].thrustN = 0;
    }
    return in;
}

std::array<double, 13> stateDerivative(const Aircraft& acIn, const SimState& s, const SimInputs& in, const FlightCondition& base,
                                       const SimOptions& opt, SimSample* sample) {
    const Mat3 R = dcm(s.quat);
    const FlightCondition fc = conditionFor(s, in, base, opt, R);
    const Masses ms = massesAt(acIn, fc, opt);
    Vec3 F = in.extraForceBody, M = in.extraMomentBody;
    double pe = 0;
    std::map<std::string, double> rpm;
    const bool anyAero = (opt.eval.surfaces && !acIn.surfaces.empty()) || (opt.eval.rotors && !acIn.rotors.empty());
    if (anyAero) {
        Aircraft ac = acIn;
        ac.refPoint = ms.cg;
        EvalOptions eo = opt.eval;
        eo.refMode = "ref";
        eo.fields = false;
        eo.jointQuantDeg = opt.jointQuantDeg;
        const AircraftEval ev = evaluateAircraft(ac, fc, eo);
        F += geomToBody(ev.aero.force);
        M += geomToBody(ev.aero.moment);
        pe = ev.electricPower;
        for (const auto& re : ev.rotors) rpm[re.id] = re.omega * 60 / (2 * kPi);
    }
    // гироскопика роторов: h и ḣ в связанных осях
    Vec3 hB, hdB;
    for (const auto& r : acIn.rotors) {
        if (r.inertiaKgM2 <= 0) continue;
        auto it = fc.rotors.find(r.id);
        const RotorState st = it == fc.rotors.end() ? RotorState{} : it->second;
        if (!st.enabled) continue;
        double om = st.rpm * 2 * kPi / 60;
        if (om <= 0) {
            auto ir = rpm.find(r.id);
            om = ir == rpm.end() ? 0.0 : ir->second * 2 * kPi / 60;
        }
        if (om <= 0) continue;
        const double tilt = rotorTilt(r, fc);
        const Vec3 n = rotorPose(r, tilt).axis;
        const Vec3 dir = n * (-static_cast<double>(r.spin));  // вектор угловой скорости ротора / Ω
        hB += geomToBody(dir * (r.inertiaKgM2 * om));
        auto tr = in.tiltRateDegS.find(r.id);
        auto rr = in.rpmRate.find(r.id);
        double tiltRate = tr == in.tiltRateDegS.end() ? 0.0 : deg2rad(tr->second);
        {
            // на упоре гондола стоит: команда за пределами хода не вращает ось
            const double lo = std::min(r.tiltMinDeg, r.tiltMaxDeg), hi = std::max(r.tiltMinDeg, r.tiltMaxDeg);
            const double cmd = st.tiltDeg;
            if ((cmd <= lo && tiltRate < 0) || (cmd >= hi && tiltRate > 0) || cmd < lo || cmd > hi) tiltRate = 0;
        }
        const double omRate = rr == in.rpmRate.end() ? 0.0 : rr->second * 2 * kPi / 60;
        Vec3 dn;
        if (tiltRate != 0) dn = r.tiltAxis.normalized().cross(n) * (-static_cast<double>(r.spin));  // ∂n/∂θ = k × n
        hdB += geomToBody((dir * omRate + dn * (om * tiltRate)) * r.inertiaKgM2);
    }
    const Vec3 v = s.vBody, w = s.omegaBody;
    const Vec3 gB = mulT(R, Vec3{0, 0, kG});
    const Vec3 vd = F / ms.m + gB - w.cross(v);
    const Vec3 wd = solve3(ms.Ib, M - w.cross(mul(ms.Ib, w) + hB) - hdB);
    const Vec3 rd = mul(R, v);
    const auto& q = s.quat;
    const double qd0 = 0.5 * (-q[1] * w.x - q[2] * w.y - q[3] * w.z), qd1 = 0.5 * (q[0] * w.x + q[2] * w.z - q[3] * w.y),
                 qd2 = 0.5 * (q[0] * w.y + q[3] * w.x - q[1] * w.z), qd3 = 0.5 * (q[0] * w.z + q[1] * w.y - q[2] * w.x);
    if (sample) {
        sample->t = s.t;
        sample->s = s;
        sample->airspeed = fc.airspeed;
        sample->alphaDeg = fc.alphaDeg;
        sample->betaDeg = fc.betaDeg;
        const Vec3 e = eulerFromQuat(s.quat);
        sample->phiDeg = rad2deg(e.x);
        sample->thetaDeg = rad2deg(e.y);
        sample->psiDeg = rad2deg(e.z);
        sample->height = opt.altitude0 - s.posNED.z;
        sample->forceBody = F;
        sample->momentBody = M;
        sample->rotorMomentumBody = hB;
        sample->electricPower = pe;
        sample->mass = ms.m;
        sample->rpm = rpm;
        for (const auto& r : acIn.rotors) sample->tiltDeg[r.id] = rotorTilt(r, fc);
        sample->controlsDeg = fc.controlsDeg;
    }
    return {vd.x, vd.y, vd.z, wd.x, wd.y, wd.z, rd.x, rd.y, rd.z, qd0, qd1, qd2, qd3};
}

namespace {
SimState advance(const SimState& s, const std::array<double, 13>& d, double h) {
    SimState r = s;
    r.t = s.t + h;
    r.vBody = s.vBody + Vec3{d[0], d[1], d[2]} * h;
    r.omegaBody = s.omegaBody + Vec3{d[3], d[4], d[5]} * h;
    r.posNED = s.posNED + Vec3{d[6], d[7], d[8]} * h;
    for (int i = 0; i < 4; ++i) r.quat[i] = s.quat[i] + d[9 + i] * h;
    return r;
}
void normalize(Quat& q) {
    const double n = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    for (double& x : q) x /= n;
}
}  // namespace

SimResult simulate6dof(const Aircraft& ac, const FlightCondition& base, const SimState& s0, const SimInputs& in0,
                       const InputSchedule* schedule, const SimController* controller, const SimOptions& opt) {
    SimResult res;
    if (opt.dt <= 0 || opt.tEnd <= 0) { res.note = "dt и tEnd должны быть > 0"; return res; }
    {
        const Masses ms = massesAt(ac, base, opt);
        if (ms.m <= 0) { res.note = "нет масс: задайте aircraft.masses или massOverride"; return res; }
        if (ms.Ib[0][0] <= 0 || ms.Ib[1][1] <= 0 || ms.Ib[2][2] <= 0) {
            res.note = "моменты инерции не заданы (нужны распределённые массы или inertiaOverride)";
            return res;
        }
    }
    SimState s = s0;
    const int nSteps = static_cast<int>(std::ceil(opt.tEnd / opt.dt - 1e-9));
    const int every = std::max(1, opt.outputEvery);
    for (int k = 0; k <= nSteps; ++k) {
        SimInputs in = schedule ? schedule->at(s.t, in0) : in0;
        if (controller) (*controller)(s, in);
        SimSample smp;
        const auto k1 = stateDerivative(ac, s, in, base, opt, &smp);
        ++res.evaluations;
        if (k % every == 0 || k == nSteps) res.samples.push_back(smp);
        bool bad = !std::isfinite(smp.airspeed);
        for (double x : k1) bad = bad || !std::isfinite(x);
        if (bad) { res.note = "решение разошлось при t = " + std::to_string(s.t) + " с"; return res; }
        if (opt.stopAtGround && smp.height < 0 && k > 0) {
            res.hitGround = true;
            res.ok = true;
            res.note = "земля при t = " + std::to_string(s.t) + " с";
            return res;
        }
        if (k == nSteps) break;
        const double h = std::min(opt.dt, opt.tEnd - s.t);
        const auto k2 = stateDerivative(ac, advance(s, k1, h / 2), in, base, opt);
        const auto k3 = stateDerivative(ac, advance(s, k2, h / 2), in, base, opt);
        const auto k4 = stateDerivative(ac, advance(s, k3, h), in, base, opt);
        res.evaluations += 3;
        std::array<double, 13> d;
        for (int i = 0; i < 13; ++i) d[i] = (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) / 6;
        s = advance(s, d, h);
        normalize(s.quat);
    }
    res.ok = true;
    return res;
}

}  // namespace vtol::physics
