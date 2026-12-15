#include "vtol/physics/trim.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>

#include "vtol/physics/wing_geometry.hpp"

namespace vtol::physics {

namespace {

struct Var {
    enum Kind { Alpha, Control, Rotor } kind;
    std::string key;     // ключ руля или id ротора
    double scale;        // типичная величина (рад или рад/с)
    double lo, hi;
};

}  // namespace

TrimResult trimAircraft(const Aircraft& acIn, const FlightCondition& fc0, const EvalOptions& eo0, const TrimOptions& to) {
    TrimResult tr;
    // массы и ЦТ (с учётом наклона роторов и шасси в этой точке)
    MassProperties mp;
    if (!acIn.masses.empty()) mp = computeMassProperties(acIn, fc0);
    if (mp.mass <= 0) { mp.mass = to.massOverride; mp.cg = acIn.refPoint; }
    tr.mass = mp;
    if (mp.mass <= 0) { tr.note = "нет масс: задайте aircraft.masses или опцию mass"; return tr; }
    Aircraft ac = acIn;
    ac.refPoint = mp.cg;
    EvalOptions eo = eo0;
    eo.refMode = "ref";
    eo.rotors = true;
    const double g = 9.80665, W = mp.mass * g;
    const MacInfo mac = meanAerodynamicChord(ac);
    const double cref = ac.refChord > 0 ? ac.refChord : std::max(mac.mac, 0.1);
    // неизвестные
    std::vector<Var> vars;
    vars.push_back({Var::Alpha, "", deg2rad(5), deg2rad(to.alphaMinDeg), deg2rad(to.alphaMaxDeg)});
    for (const auto& s : ac.surfaces)
        for (const auto& c : s.controls)
            for (int kind = 0; kind < 2; ++kind) {
                if ((kind == 0 && c.gainSym == 0) || (kind == 1 && c.gainAnti == 0)) continue;
                if (kind == 1 && !to.full6) continue;
                const std::string key = c.name + (kind == 0 ? "_sym" : "_anti");
                if (!to.freeControls.empty() &&
                    std::find(to.freeControls.begin(), to.freeControls.end(), key) == to.freeControls.end() &&
                    std::find(to.freeControls.begin(), to.freeControls.end(), c.name) == to.freeControls.end())
                    continue;
                bool dup = false;
                for (auto& v : vars) dup |= v.key == key;
                if (!dup) vars.push_back({Var::Control, key, deg2rad(10), deg2rad(c.minDeg), deg2rad(c.maxDeg)});
            }
    std::map<std::string, double> omegaMax;
    for (const auto& r : ac.rotors) {
        auto it = fc0.rotors.find(r.id);
        const RotorState st = it == fc0.rotors.end() ? RotorState{} : it->second;
        if (!st.enabled || st.rpm > 0) continue;
        const double wm = rotorOmegaMax(ac, r, fc0.atm.a);
        omegaMax[r.id] = wm;
        vars.push_back({Var::Rotor, r.id, 0.5 * wm, 0.0, wm});
    }
    const std::size_t nv = vars.size();
    const std::size_t ne = to.full6 ? 6 : 3;
    // начальное приближение
    std::vector<double> x(nv, 0.0);
    x[0] = clampd(deg2rad(fc0.alphaDeg), vars[0].lo, vars[0].hi);
    {
        const double V = airVelocity(fc0).norm();
        const double q = 0.5 * fc0.atm.rho * V * V;
        const double S = ac.refArea > 0 ? ac.refArea : mac.area;
        const double liftShare = std::clamp(q * S * 0.6 / W, 0.0, 1.0);  // грубо: CL ≈ 0,6
        double sumAz = 0, sumAx = 0;
        for (std::size_t i = 0; i < nv; ++i)
            if (vars[i].kind == Var::Rotor)
                for (const auto& r : ac.rotors)
                    if (r.id == vars[i].key) {
                        const Vec3 a = rotorPose(r, rotorTilt(r, fc0)).axis;
                        sumAz += std::max(a.z, 0.0); sumAx += std::max(-a.x, 0.0);
                    }
        for (std::size_t i = 0; i < nv; ++i) {
            if (vars[i].kind == Var::Control) {
                auto it = fc0.controlsDeg.find(vars[i].key);
                x[i] = it == fc0.controlsDeg.end() ? 0.0 : deg2rad(it->second);
            }
            if (vars[i].kind != Var::Rotor) continue;
            for (const auto& r : ac.rotors) {
                if (r.id != vars[i].key) continue;
                const Vec3 a = rotorPose(r, rotorTilt(r, fc0)).axis;
                double T = 0;
                if (sumAz > 0) T += W * (1 - liftShare) * std::max(a.z, 0.0) / sumAz;
                if (sumAx > 0) T += (q * S * 0.04) * std::max(-a.x, 0.0) / sumAx;
                T = std::max(T, 2.0);
                BladeGeom b = makeBlade(r, eo.bemt);
                BemtOptions bo = eo.bemt;
                bo.rho = fc0.atm.rho; bo.mu = fc0.atm.mu; bo.a = fc0.atm.a;
                const Vec3 va = airVelocity(fc0);
                DiskInflow in;
                in.Va = -va.dot(a);
                in.Vp = (va - a * va.dot(a)).norm();
                double w = omegaForThrust(b, T, in, r.spin, bo, vars[i].hi);
                x[i] = w > 0 ? w : 0.6 * vars[i].hi;
            }
        }
    }
    auto build = [&](const std::vector<double>& xv, FlightCondition& f, std::map<std::string, double>& om) {
        f = fc0;
        f.alphaDeg = rad2deg(xv[0]);
        om.clear();
        for (std::size_t i = 1; i < nv; ++i) {
            if (vars[i].kind == Var::Control) {
                const std::string base = vars[i].key.substr(0, vars[i].key.rfind('_'));
                f.controlsDeg.erase(base);
                f.controlsDeg[vars[i].key] = rad2deg(xv[i]);
            } else {
                om[vars[i].key] = xv[i];
                f.rotors[vars[i].key].rpm = xv[i] * 60 / (2 * kPi);
                f.rotors[vars[i].key].thrustN = 0;
            }
        }
    };
    auto residual = [&](const std::vector<double>& xv, AircraftEval* keep) {
        FlightCondition f;
        std::map<std::string, double> om;
        build(xv, f, om);
        AircraftEval e = evaluateAircraft(ac, f, eo, &om);
        const Vec3 Wv = weightVector(mp.mass, xv[0], 0.0);
        const Vec3 F = e.aero.force + Wv, M = e.aero.moment;
        std::vector<double> r;
        r.push_back(F.x / W);
        r.push_back(F.z / W);
        r.push_back(M.y / (W * cref));
        if (to.full6) { r.push_back(F.y / W); r.push_back(M.x / (W * cref)); r.push_back(M.z / (W * cref)); }
        if (keep) *keep = std::move(e);
        return r;
    };
    auto norm2 = [](const std::vector<double>& v) { double s = 0; for (double a : v) s += a * a; return std::sqrt(s); };
    std::vector<double> r = residual(x, nullptr);
    double rn = norm2(r);
    for (int it = 0; it < to.maxIter; ++it) {
        // якобиан в масштабированных переменных
        std::vector<std::vector<double>> J(ne, std::vector<double>(nv, 0.0));
        for (std::size_t j = 0; j < nv; ++j) {
            std::vector<double> xp = x;
            double h = vars[j].kind == Var::Rotor ? 0.01 * std::max(x[j], 0.2 * vars[j].scale) : deg2rad(0.3);
            if (xp[j] + h > vars[j].hi) h = -h;
            xp[j] += h;
            std::vector<double> rp = residual(xp, nullptr);
            for (std::size_t i = 0; i < ne; ++i) J[i][j] = (rp[i] - r[i]) / h * vars[j].scale;
        }
        // шаг минимальной нормы: Δz = −Jᵀ (J Jᵀ + λI)⁻¹ r
        std::vector<std::vector<double>> JJt(ne, std::vector<double>(ne, 0.0));
        for (std::size_t a = 0; a < ne; ++a)
            for (std::size_t b = 0; b < ne; ++b)
                for (std::size_t j = 0; j < nv; ++j) JJt[a][b] += J[a][j] * J[b][j];
        for (std::size_t a = 0; a < ne; ++a) JJt[a][a] += 1e-8 + 1e-6 * JJt[a][a];
        std::vector<double> y = r;
        if (!solveSmall(JJt, y)) { tr.note = "вырожденный якобиан: не хватает органов управления"; break; }
        std::vector<double> dz(nv, 0.0);
        for (std::size_t j = 0; j < nv; ++j)
            for (std::size_t a = 0; a < ne; ++a) dz[j] -= J[a][j] * y[a];
        double step = 1.0;
        bool improved = false;
        for (int ls = 0; ls < 6; ++ls) {
            std::vector<double> xn = x;
            for (std::size_t j = 0; j < nv; ++j) xn[j] = clampd(x[j] + step * dz[j] * vars[j].scale, vars[j].lo, vars[j].hi);
            std::vector<double> rnv = residual(xn, nullptr);
            const double nn = norm2(rnv);
            if (nn < rn) { x = xn; r = rnv; rn = nn; improved = true; break; }
            step *= 0.5;
        }
        // допуск: абсолютный из опций, но не больше 0.2 % веса (лёгкий аппарат: тяга ~ 5 % веса, иначе
        // невязка по продольной силе сравнима с сопротивлением)
        const double tf = std::min(to.tolForce, 2e-3 * W), tm = std::min(to.tolMoment, 2e-3 * W * cref);
        bool ok = std::abs(r[0]) * W < tf && std::abs(r[1]) * W < tf && std::abs(r[2]) * W * cref < tm;
        if (to.full6) ok = ok && std::abs(r[3]) * W < tf && std::abs(r[4]) * W * cref < tm && std::abs(r[5]) * W * cref < tm;
        if (ok) { tr.converged = true; break; }
        if (!improved) { tr.note = "балансировка остановилась: нет улучшения (ограничения органов управления?)"; break; }
    }
    residual(x, &tr.eval);
    tr.residual = r;
    // в размерных единицах: силы, Н (0 Fx, 1 Fz, 3 Fy); моменты, Н·м (2 My, 4 Mx, 5 Mz)
    for (std::size_t i = 0; i < tr.residual.size(); ++i) tr.residual[i] *= (i == 2 || i >= 4) ? W * cref : W;
    tr.alphaDeg = rad2deg(x[0]);
    bool atBound = false;
    for (std::size_t j = 0; j < nv; ++j) {
        if (vars[j].kind == Var::Control) tr.controlsDeg[vars[j].key] = rad2deg(x[j]);
        if (vars[j].kind == Var::Rotor) tr.rpm[vars[j].key] = x[j] * 60 / (2 * kPi);
        const double span = vars[j].hi - vars[j].lo;
        if (j > 0 && (x[j] >= vars[j].hi - 1e-4 * span || (vars[j].kind == Var::Control && x[j] <= vars[j].lo + 1e-4 * span)))
            atBound = true;
    }
    tr.feasible = tr.converged && !atBound;
    if (tr.converged && atBound) tr.note = "баланс найден на упоре органа управления или на максимуме оборотов";
    return tr;
}

namespace {
double powerOf(const TrimResult& t) {
    auto it = t.eval.pr.scalars.find("power_electric_W");
    return it == t.eval.pr.scalars.end() ? -1 : it->second;
}
}  // namespace

RotorSetTrim trimWithRotorSet(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& eo, const TrimOptions& to,
                              const std::string& spec) {
    // свободные роторы: включены и без заданных оборотов
    std::vector<const Rotor*> freeR;
    for (const auto& r : ac.rotors) {
        auto it = fc.rotors.find(r.id);
        const RotorState st = it == fc.rotors.end() ? RotorState{} : it->second;
        if (st.enabled && st.rpm <= 0) freeR.push_back(&r);
    }
    auto withSet = [&](const std::vector<std::string>& on) {
        FlightCondition f = fc;
        for (const Rotor* r : freeR)
            if (std::find(on.begin(), on.end(), r->id) == on.end()) f.rotors[r->id].enabled = false;
        return f;
    };
    std::vector<std::string> all;
    for (const Rotor* r : freeR) all.push_back(r->id);
    RotorSetTrim out;
    auto runSet = [&](const std::vector<std::string>& on) {
        RotorSetTrim t;
        t.fc = withSet(on);
        t.trim = trimAircraft(ac, t.fc, eo, to);
        t.used = on;
        t.powerChosen = powerOf(t.trim);
        return t;
    };
    std::string sp = spec.empty() ? "all" : spec;
    if (sp != "all" && sp != "auto") {  // явный список
        std::vector<std::string> on;
        std::stringstream ss(sp);
        for (std::string id; std::getline(ss, id, ',');) {
            id.erase(0, id.find_first_not_of(' '));
            id.erase(id.find_last_not_of(' ') + 1);
            if (std::find(all.begin(), all.end(), id) == all.end())
                throw std::runtime_error("rotorSet: ротор '" + id + "' не найден среди включённых без заданных оборотов");
            on.push_back(id);
        }
        out = runSet(on);
        out.tried = 1;
        return out;
    }
    out = runSet(all);
    out.tried = 1;
    if (out.trim.feasible) out.powerAll = out.powerChosen;
    if (sp == "all" || airVelocity(fc).norm() < 5.0) return out;
    // зеркальные пары — один «узел» перебора
    std::vector<std::vector<std::string>> units;
    std::vector<bool> taken(freeR.size(), false);
    for (std::size_t i = 0; i < freeR.size(); ++i) {
        if (taken[i]) continue;
        taken[i] = true;
        std::vector<std::string> u{freeR[i]->id};
        for (std::size_t j = i + 1; j < freeR.size(); ++j) {
            const Vec3 a = freeR[i]->hub, b = freeR[j]->hub;
            if (!taken[j] && std::abs(a.x - b.x) < 1e-3 && std::abs(a.z - b.z) < 1e-3 && std::abs(a.y + b.y) < 1e-3 &&
                std::abs(a.y) > 1e-3) {
                u.push_back(freeR[j]->id);
                taken[j] = true;
            }
        }
        units.push_back(u);
    }
    if (units.size() < 2 || units.size() > 5) return out;  // > 5 узлов: 31+ балансировок — только all
    RotorSetTrim best = out;
    const unsigned full = (1u << units.size()) - 1;
    for (unsigned mask = 1; mask < full; ++mask) {
        std::vector<std::string> on;
        for (std::size_t k = 0; k < units.size(); ++k)
            if (mask & (1u << k)) on.insert(on.end(), units[k].begin(), units[k].end());
        RotorSetTrim t = runSet(on);
        ++out.tried;
        if (!t.trim.feasible || t.powerChosen < 0) continue;
        if (!best.trim.feasible || best.powerChosen < 0 || t.powerChosen < best.powerChosen) best = t;
    }
    best.tried = out.tried;
    best.powerAll = out.powerAll;
    return best;
}

}  // namespace vtol::physics
