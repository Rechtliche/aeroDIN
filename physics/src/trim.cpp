#include "vtol/physics/trim.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>

#include "vtol/physics/wing_geometry.hpp"

namespace vtol::physics {

namespace {

struct Var {
    enum Kind { Alpha, Control, Rotor, Gamma, Bank } kind;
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
        double wlo = 0.0;
        // MinPower: обороты не ниже тех, при которых тяга ≈ 0 в набегающем потоке — ветвь авторотации
        // (тормозящий винт) исключена границей, иначе спуск застревает в ней: по оборотам |T| там сначала растёт
        // (16 м/с: задний винт −3.9 Н, локальный минимум 597 Вт при глобальном 578 Вт)
        if (to.allocation == TrimOptions::Allocation::MinPower) {
            const Vec3 a = rotorPose(r, rotorTilt(r, fc0)).axis;
            const Vec3 va = airVelocity(fc0);
            DiskInflow in;
            in.Va = -va.dot(a);
            in.Vp = (va - a * va.dot(a)).norm();
            if (in.Va > 1.0) {
                BladeGeom b = makeBlade(r, eo.bemt);
                BemtOptions bo = eo.bemt;
                bo.rho = fc0.atm.rho; bo.mu = fc0.atm.mu; bo.a = fc0.atm.a;
                const double w0 = omegaForThrust(b, 1e-3 * W, in, r.spin, bo, wm);
                if (w0 > 0 && w0 < 0.95 * wm) wlo = w0;
            }
        }
        vars.push_back({Var::Rotor, r.id, 0.5 * wm, wlo, wm});
    }
    std::size_t gammaIdx = 0;  // 0 — γ не неизвестная
    if (to.freeGamma) {
        gammaIdx = vars.size();
        vars.push_back({Var::Gamma, "", deg2rad(5), deg2rad(to.gammaMinDeg), deg2rad(to.gammaMaxDeg)});
    }
    std::size_t bankIdx = 0;  // 0 — крен не неизвестная
    if (to.freeBank && to.full6) {
        bankIdx = vars.size();
        vars.push_back({Var::Bank, "", deg2rad(5), -deg2rad(to.bankMaxDeg), deg2rad(to.bankMaxDeg)});
    }
    const std::size_t nv = vars.size();
    const std::size_t ne = to.full6 ? 6 : 3;
    // начальное приближение
    std::vector<double> x(nv, 0.0);
    x[0] = clampd(deg2rad(fc0.alphaDeg), vars[0].lo, vars[0].hi);
    if (gammaIdx) x[gammaIdx] = clampd(deg2rad(to.gammaDeg), vars[gammaIdx].lo, vars[gammaIdx].hi);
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
                x[i] = std::max(w > 0 ? w : 0.6 * vars[i].hi, vars[i].lo);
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
            } else if (vars[i].kind == Var::Rotor) {
                om[vars[i].key] = xv[i];
                f.rotors[vars[i].key].rpm = xv[i] * 60 / (2 * kPi);
                f.rotors[vars[i].key].thrustN = 0;
            }
        }
    };
    // цель распределения: P_эл/(W·1 м/с) + штраф за тягу < 0 у работающего ротора (авторотация не режим)
    double lastObjective = 0;
    auto objectiveOf = [&](const AircraftEval& e) {
        double P = e.electricPower > 0 ? e.electricPower : e.shaftPower;
        double pen = 0;
        for (const auto& re : e.rotors)
            if (re.active && re.result.thrust < 0) pen += (re.result.thrust / W) * (re.result.thrust / W);
        return P / W + 1e5 * pen;
    };
    auto residual = [&](const std::vector<double>& xv, AircraftEval* keep) {
        FlightCondition f;
        std::map<std::string, double> om;
        build(xv, f, om);
        AircraftEval e = evaluateAircraft(ac, f, eo, &om);
        lastObjective = objectiveOf(e);
        const Vec3 Wv = weightVector(mp.mass, xv[0] + (gammaIdx ? xv[gammaIdx] : deg2rad(to.gammaDeg)), bankIdx ? xv[bankIdx] : 0.0);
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
    const double tf = std::min(to.tolForce, 2e-3 * W), tm = std::min(to.tolMoment, 2e-3 * W * cref);
    double tolScale = 1.0;  // при распределении по мощности — строже: иначе спуск «съедает» допуск по Fx
    auto balanced = [&](const std::vector<double>& rv) {
        const double f1 = tf * tolScale, m1 = tm * tolScale;
        bool ok = std::abs(rv[0]) * W < f1 && std::abs(rv[1]) * W < f1 && std::abs(rv[2]) * W * cref < m1;
        if (to.full6) ok = ok && std::abs(rv[3]) * W < f1 && std::abs(rv[4]) * W * cref < m1 && std::abs(rv[5]) * W * cref < m1;
        return ok;
    };
    // якобиан невязки (и градиент цели) в масштабированных переменных
    auto jacobian = [&](const std::vector<double>& xv, const std::vector<double>& rv, double f0,
                        std::vector<std::vector<double>>& J, std::vector<double>* grad) {
        J.assign(ne, std::vector<double>(nv, 0.0));
        if (grad) grad->assign(nv, 0.0);
        for (std::size_t j = 0; j < nv; ++j) {
            std::vector<double> xp = xv;
            double h = vars[j].kind == Var::Rotor ? 0.01 * std::max(xv[j], 0.2 * vars[j].scale) : deg2rad(0.3);
            if (xp[j] + h > vars[j].hi) h = -h;
            xp[j] += h;
            std::vector<double> rp = residual(xp, nullptr);
            for (std::size_t i = 0; i < ne; ++i) J[i][j] = (rp[i] - rv[i]) / h * vars[j].scale;
            if (grad) (*grad)[j] = (lastObjective - f0) / h * vars[j].scale;
        }
    };
    // (J Jᵀ)⁻¹ J v — для шага минимальной нормы и проекции на касательное к многообразию баланса
    auto solveJJt = [&](const std::vector<std::vector<double>>& J, std::vector<double>& y) {
        std::vector<std::vector<double>> JJt(ne, std::vector<double>(ne, 0.0));
        for (std::size_t a2 = 0; a2 < ne; ++a2)
            for (std::size_t b2 = 0; b2 < ne; ++b2)
                for (std::size_t j = 0; j < nv; ++j) JJt[a2][b2] += J[a2][j] * J[b2][j];
        for (std::size_t a2 = 0; a2 < ne; ++a2) JJt[a2][a2] += 1e-8 + 1e-6 * JJt[a2][a2];
        return solveSmall(JJt, y);
    };
    // Гаусс–Ньютон с шагом минимальной нормы: Δz = −Jᵀ (J Jᵀ + λI)⁻¹ r
    auto newton = [&](std::vector<double>& xv, std::vector<double>& rv, int maxIt, std::string* note) {
        double rn = norm2(rv);
        for (int it = 0; it < maxIt; ++it) {
            if (balanced(rv)) return true;
            std::vector<std::vector<double>> J;
            jacobian(xv, rv, 0, J, nullptr);
            std::vector<double> y = rv;
            if (!solveJJt(J, y)) { if (note) *note = "вырожденный якобиан: не хватает органов управления"; return false; }
            std::vector<double> dz(nv, 0.0);
            for (std::size_t j = 0; j < nv; ++j)
                for (std::size_t a2 = 0; a2 < ne; ++a2) dz[j] -= J[a2][j] * y[a2];
            double step = 1.0;
            bool improved = false;
            for (int ls = 0; ls < 6; ++ls) {
                std::vector<double> xn = xv;
                for (std::size_t j = 0; j < nv; ++j) xn[j] = clampd(xv[j] + step * dz[j] * vars[j].scale, vars[j].lo, vars[j].hi);
                std::vector<double> rnv = residual(xn, nullptr);
                const double nn = norm2(rnv);
                if (nn < rn) { xv = xn; rv = rnv; rn = nn; improved = true; break; }
                step *= 0.5;
            }
            if (!improved) {
                if (note) *note = "балансировка остановилась: нет улучшения (ограничения органов управления?)";
                return balanced(rv);
            }
        }
        return balanced(rv);
    };
    std::vector<double> r = residual(x, nullptr);
    tr.converged = newton(x, r, to.maxIter, &tr.note);
    if (tr.converged) tr.note.clear();
    // Распределение лишних неизвестных (роторов больше, чем уравнений): шаг минимальной нормы даёт одно из
    // многих решений, и какое — зависит от начального приближения (tilt-tri на 20 м/с: задний винт то 1.4 Н,
    // то −1.6 Н). allocation = MinPower: по многообразию баланса спуск к минимуму P_эл с тягой работающих
    // роторов ≥ 0 — градиент цели, спроектированный на ядро J, затем возврат на баланс шагами Ньютона.
    // при свободном γ цель «минимум мощности» уводила бы в крутое снижение — распределение не делается
    if (tr.converged && to.allocation == TrimOptions::Allocation::MinPower && nv > ne && !gammaIdx) {
        // точки сравниваются на одном и том же балансе: невязка ≤ 5 % допуска (Fx 0.3 Н ≈ 5 Вт при 16 м/с)
        tolScale = 0.05;
        std::vector<double> xt = x, rt = r;
        const bool strict = newton(xt, rt, 8, nullptr);
        if (strict) { x = xt; r = rt; }
        else tr.note = "распределение по мощности пропущено: строгий баланс (5 % допуска) не достигнут";
        if (strict) residual(x, nullptr);
        double f = lastObjective;
        const double fTol = std::max(to.allocTolRel * f, to.allocTolRel * 500 / W);  // остановка спуска (TrimOptions::allocTolRel)
        // В продольной задаче боковые уравнения не решаются: зеркальные роторы (ступицы симметричны по y)
        // меняются только вместе, иначе минимум мощности «найдёт» несимметричную тягу с креном и рысканием.
        std::vector<std::pair<std::size_t, std::size_t>> mirrorPairs;
        if (!to.full6)
            for (std::size_t i = 0; i < nv; ++i)
                for (std::size_t j = i + 1; j < nv; ++j) {
                    if (vars[i].kind != Var::Rotor || vars[j].kind != Var::Rotor) continue;
                    const Rotor *ri = nullptr, *rj = nullptr;
                    for (const auto& rr : ac.rotors) { if (rr.id == vars[i].key) ri = &rr; if (rr.id == vars[j].key) rj = &rr; }
                    if (!ri || !rj) continue;
                    const Vec3 a = ri->hub, b = rj->hub;
                    if (std::abs(a.x - b.x) < 1e-3 && std::abs(a.z - b.z) < 1e-3 && std::abs(a.y + b.y) < 1e-3 && std::abs(a.y) > 1e-3)
                        mirrorPairs.push_back({i, j});
                }
        double alpha = 0.05;
        for (int it = 0; strict && it < to.allocIter; ++it) {
            std::vector<std::vector<double>> J;
            std::vector<double> gr;
            jacobian(x, r, f, J, &gr);
            // переменные на упоре, куда тянет градиент, — вне шага
            std::vector<char> fixedVar(nv, 0);
            for (std::size_t j = 0; j < nv; ++j) {
                const double span = vars[j].hi - vars[j].lo;
                if ((x[j] <= vars[j].lo + 1e-6 * span && gr[j] > 0) || (x[j] >= vars[j].hi - 1e-6 * span && gr[j] < 0)) fixedVar[j] = 1;
            }
            for (std::size_t i = 0; i < ne; ++i)
                for (std::size_t j = 0; j < nv; ++j) if (fixedVar[j]) J[i][j] = 0;
            for (std::size_t j = 0; j < nv; ++j) if (fixedVar[j]) gr[j] = 0;
            for (const auto& [i1, i2] : mirrorPairs) {  // общий градиент пары
                const double gm = 0.5 * (gr[i1] + gr[i2]);
                gr[i1] = gr[i2] = gm;
            }
            std::vector<double> y(ne, 0.0);
            for (std::size_t i = 0; i < ne; ++i)
                for (std::size_t j = 0; j < nv; ++j) y[i] += J[i][j] * gr[j];
            if (!solveJJt(J, y)) break;
            std::vector<double> d(nv, 0.0);
            double dmax = 0;
            for (std::size_t j = 0; j < nv; ++j) {
                double pj = gr[j];
                for (std::size_t i = 0; i < ne; ++i) pj -= J[i][j] * y[i];
                d[j] = fixedVar[j] ? 0.0 : -pj;
            }
            for (const auto& [i1, i2] : mirrorPairs) {
                const double dm = 0.5 * (d[i1] + d[i2]);
                d[i1] = d[i2] = dm;
            }
            for (std::size_t j = 0; j < nv; ++j) dmax = std::max(dmax, std::abs(d[j]));
            if (dmax < 1e-12) break;
            bool accepted = false;
            for (int ls = 0; ls < 5 && !accepted; ++ls, alpha *= 0.5) {
                std::vector<double> xn = x;
                for (std::size_t j = 0; j < nv; ++j)
                    xn[j] = clampd(x[j] + alpha * d[j] / dmax * vars[j].scale, vars[j].lo, vars[j].hi);
                std::vector<double> rn2 = residual(xn, nullptr);
                if (!newton(xn, rn2, 4, nullptr)) continue;
                residual(xn, nullptr);
                const double fn = lastObjective;
                if (fn < f - fTol) { x = xn; r = rn2; f = fn; accepted = true; }
            }
            if (!accepted) break;
            alpha = std::min(0.2, alpha * 4);  // удачный шаг — следующий смелее
        }
        tolScale = 1.0;
    }
    residual(x, &tr.eval);
    tr.residual = r;
    // в размерных единицах: силы, Н (0 Fx, 1 Fz, 3 Fy); моменты, Н·м (2 My, 4 Mx, 5 Mz)
    for (std::size_t i = 0; i < tr.residual.size(); ++i) tr.residual[i] *= (i == 2 || i >= 4) ? W * cref : W;
    tr.alphaDeg = rad2deg(x[0]);
    tr.gammaDeg = gammaIdx ? rad2deg(x[gammaIdx]) : to.gammaDeg;
    tr.bankDeg = bankIdx ? rad2deg(x[bankIdx]) : 0.0;
    bool atBound = false;
    for (std::size_t j = 0; j < nv; ++j) {
        if (vars[j].kind == Var::Control) tr.controlsDeg[vars[j].key] = rad2deg(x[j]);
        if (vars[j].kind == Var::Rotor) tr.rpm[vars[j].key] = x[j] * 60 / (2 * kPi);
        const double span = vars[j].hi - vars[j].lo;
        if (j > 0 && (x[j] >= vars[j].hi - 1e-4 * span || ((vars[j].kind == Var::Control || vars[j].kind == Var::Gamma || vars[j].kind == Var::Bank) && x[j] <= vars[j].lo + 1e-4 * span)))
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
