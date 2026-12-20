#include "vtol/physics/aero_eval.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/polardb.hpp"
#include "vtol/physics/wing_geometry.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

EvalOptions evalOptionsFrom(const std::map<std::string, std::string>& o, const std::string& solverId) {
    EvalOptions e;
    e.vlm.nSpanWing = static_cast<int>(optNum(o, "nSpanWing", e.vlm.nSpanWing));
    e.vlm.nSpanOther = static_cast<int>(optNum(o, "nSpanOther", e.vlm.nSpanOther));
    e.vlm.nChord = static_cast<int>(optNum(o, "nChord", solverId == "llt" ? 1 : e.vlm.nChord));
    if (solverId == "llt") e.vlm.nChord = 1;
    e.vlm.bodies = optNum(o, "bodies", 1) != 0;
    e.vlm.coreFraction = optNum(o, "vortexCore", e.vlm.coreFraction);
    {
        // нормаль панели: surface (по умолчанию) | avl (как EC×EB в AVL, для сверки) | spanyz
        const std::string nm = optStr(o, "vlmNormal", "surface");
        e.vlm.normalModel = nm == "avl"      ? VlmOptions::NormalModel::SweptAxis
                            : nm == "spanyz" ? VlmOptions::NormalModel::SpanYZ
                                             : VlmOptions::NormalModel::Surface;
    }
    e.viscous = optNum(o, "viscous", 1) != 0;
    e.fields = optNum(o, "fields", 1) != 0;
    e.groundEffect = optNum(o, "groundEffect", 1) != 0;
    e.dragAreaExtra = optNum(o, "dragAreaExtra_m2", 0);
    e.refMode = optStr(o, "ref", "ref");
    e.bemt.nPsi = static_cast<int>(optNum(o, "nPsi", e.bemt.nPsi));
    e.bemt.driveEfficiency = optNum(o, "driveEfficiency", e.bemt.driveEfficiency);
    e.bemt.bladeChordScale = optNum(o, "bladeChordScale", e.bemt.bladeChordScale);
    e.bemt.bladeCdScale = optNum(o, "bladeCdScale", e.bemt.bladeCdScale);
    e.drive = optStr(o, "drive", "auto");
    e.stoppedRotorCd = optNum(o, "stoppedRotorCd", e.stoppedRotorCd);
    e.electric.escEfficiency = optNum(o, "escEfficiency", e.electric.escEfficiency);
    e.electric.soc = optNum(o, "soc", e.electric.soc);
    e.electric.maxDuty = optNum(o, "maxDuty", e.electric.maxDuty);
    e.electric.batteryMaxCurrent = optNum(o, "batteryMaxCurrent", e.electric.batteryMaxCurrent);
    e.electric.extraCurrent = optNum(o, "extraCurrent_A", e.electric.extraCurrent);
    e.rotors = solverId == "bemt" || solverId == "coupled" || solverId == "trim";
    e.surfaces = solverId != "bemt";
    e.slipstream = (solverId == "coupled" || solverId == "trim") && optNum(o, "slipstream", 1) != 0;
    if (solverId == "bemt") e.fields = false;
    return e;
}

Vec3 airVelocity(const FlightCondition& fc) {
    Vec3 v = freestreamDir(deg2rad(fc.alphaDeg), deg2rad(fc.betaDeg)) * fc.airspeed;
    if (fc.windSpeed != 0) {  // 0° — встречный (воздух идёт к хвосту), 90° — справа
        const double w = deg2rad(fc.windDirDeg);
        v += Vec3{std::cos(w), -std::sin(w), 0} * fc.windSpeed;
    }
    return v;
}

Vec3 momentRef(const Aircraft& ac, const FlightCondition& fc, const std::string& mode) {
    if (mode == "cg" && !ac.masses.empty()) return computeMassProperties(ac, fc).cg;
    return ac.refPoint;
}

double rotorTilt(const Rotor& r, const FlightCondition& fc) {
    auto it = fc.rotors.find(r.id);
    const double lo = std::min(r.tiltMinDeg, r.tiltMaxDeg), hi = std::max(r.tiltMinDeg, r.tiltMaxDeg);
    // то же правило, что geom::rotorTiltDeg ядра (гондолы, массы rotor:<id>): нет состояния — 0°, затем ход
    return clampd(it == fc.rotors.end() ? 0.0 : it->second.tiltDeg, lo, hi);
}

std::map<std::string, double> jointAngles(const Aircraft& ac, const FlightCondition& fc) {
    std::map<std::string, double> j;
    for (const auto& b : ac.bodies) {
        if (b.tilt) {
            auto it = fc.controlsDeg.find(b.tilt->controlName);
            j[b.tilt->controlName] = it == fc.controlsDeg.end() ? 0.0 : it->second;
        }
        if (!b.tiltWithRotor.empty())
            for (const auto& r : ac.rotors)
                if (r.id == b.tiltWithRotor) j["rotor:" + r.id] = rotorTilt(r, fc);
    }
    return j;
}

double rotorOmegaMax(const Aircraft& ac, const Rotor& r, double a) {
    double wTip = 0.7 * a / std::max(r.diameter / 2, 1e-3);
    for (const auto& m : ac.motors)
        if (m.id == r.motorId && m.kv > 0 && !ac.batteries.empty()) {
            const double U = ac.batteries.front().maxVoltage > 0 ? ac.batteries.front().maxVoltage
                                                                  : ac.batteries.front().nominalVoltage;
            if (U > 0) return std::min(wTip, m.kv * U * 0.9 * 2 * kPi / 60);
        }
    return wTip;
}

Vec3 weightVector(double mass, double theta, double phi) {
    const double g = 9.80665;
    return Vec3{std::sin(theta), std::sin(phi) * std::cos(theta), -std::cos(phi) * std::cos(theta)} * (mass * g);
}

AircraftEval evaluateAircraft(const Aircraft& acIn, const FlightCondition& fc, const EvalOptions& opt,
                              const std::map<std::string, double>* omegaOverride) {
    AircraftEval ev;
    ev.pr.condition = fc;
    const Aircraft ac = applySurfaceTilts(acIn, fc.controlsDeg);
    const double rho = fc.atm.rho, mu = fc.atm.mu, aS = fc.atm.a;
    const Vec3 vAir = airVelocity(fc);
    ev.V = vAir.norm();
    ev.q = 0.5 * rho * ev.V * ev.V;
    ev.ref = momentRef(acIn, fc, opt.refMode);
    if (opt.viscous) {
        // толстые сечения без внешних поляр: airfoil2d завышает Cl (см. kAirfoil2dThickLimit)
        std::map<std::string, double> thick;
        for (const auto& s : ac.surfaces)
            for (const auto& sec : s.sections)
                if (sec.airfoil.polars.empty()) {
                    const double t = airfoilThickness(sec.airfoil);
                    if (t > kAirfoil2dThickLimit) thick[sec.airfoil.name.empty() ? "контур " + s.id : sec.airfoil.name] = t;
                }
        if (opt.rotors)
            for (const auto& r : ac.rotors)
                for (const auto& b : r.blade)
                    if (!b.airfoil.empty()) {
                        Airfoil a;
                        a.name = b.airfoil;
                        const double t = airfoilThickness(a);
                        if (t > kAirfoil2dThickLimit) thick[b.airfoil] = t;
                    }
        if (!thick.empty()) {
            std::string list;
            for (const auto& [n, t] : thick)
                list += (list.empty() ? "" : ", ") + n + " (t/c " + std::to_string(static_cast<int>(std::lround(100 * t))) + " %)";
            ev.pr.messages.push_back(makeMessage(
                Message::Level::Warning,
                "толстые профили без внешних поляр: " + list +
                    ". Встроенный расчёт профиля против XFOIL: Cd занижен (t/c 18 %: −16…−26 %, 24 %: −29…−45 %; при Re ≈ 3·10⁵ "
                    "ошибка Cd больше, чем Cl), Cl завышен (t/c 18 %: до +10 %, 24 %: до +26 % при Re 1e6). "
                    "Задайте поляры XFOIL или продувки (Airfoil.polars)"));
        }
    }
    const Vec3 Om = omegaToGeom(fc.omega);
    OnsetField on;
    on.vInf = vAir;
    on.omegaGeom = Om;
    on.ref = ev.ref;
    Wrench total;
    total.ref = ev.ref;
    // ---------------- роторы
    if (opt.rotors) {
        // землю для роторов: коэффициент Чизмена–Беннета для дисков, смотрящих вниз
        for (const Rotor& r : ac.rotors) {
            RotorEval re;
            re.id = r.id;
            auto it = fc.rotors.find(r.id);
            const RotorState st = it == fc.rotors.end() ? RotorState{} : it->second;
            re.tiltDeg = rotorTilt(r, fc);
            re.pose = rotorPose(r, re.tiltDeg);
            if (!st.enabled) { ev.rotors.push_back(re); continue; }
            double w = st.rpm * 2 * kPi / 60;
            if (omegaOverride) {
                auto o2 = omegaOverride->find(r.id);
                if (o2 != omegaOverride->end()) w = o2->second;
            }
            re.omega = w;
            re.active = w > 0 || st.thrustN > 0;
            ev.rotors.push_back(re);
        }
        // два прохода: вход каждого ротора учитывает струи остальных (соосные, тандем)
        for (int pass = 0; pass < 2; ++pass) {
            for (std::size_t i = 0; i < ev.rotors.size(); ++i) {
                RotorEval& re = ev.rotors[i];
                const Rotor& r = ac.rotors[i];
                if (!re.active) continue;
                Vec3 va = vAir - Om.cross(re.pose.hub - ev.ref);
                for (std::size_t j = 0; j < ev.rotors.size(); ++j)
                    if (j != i && ev.rotors[j].active && pass > 0) va += ev.rotors[j].slip.velocityAt(re.pose.hub);
                BladeGeom b = makeBlade(r, opt.bemt);
                auto it = fc.rotors.find(r.id);
                const RotorState st = it == fc.rotors.end() ? RotorState{} : it->second;
                if (r.variablePitch && st.collectiveDeg != 0)
                    for (auto& x : b.beta) x += deg2rad(st.collectiveDeg);
                BemtOptions bo = opt.bemt;
                bo.rho = rho; bo.mu = mu; bo.a = aS;
                if (r.ducted) bo.tipLoss = false;
                if (re.omega <= 0 && st.thrustN > 0 && pass == 0) {
                    DiskInflow in;
                    in.Va = -va.dot(re.pose.axis);
                    in.Vp = (va - re.pose.axis * va.dot(re.pose.axis)).norm();
                    re.omega = omegaForThrust(b, st.thrustN, in, r.spin, bo, rotorOmegaMax(ac, r, aS) * 1.5);
                    if (re.omega <= 0) {
                        ev.pr.messages.push_back(makeMessage(Message::Level::Warning, "ротор " + r.id + ": тяга " +
                                                  std::to_string(st.thrustN) + " Н недостижима"));
                        re.active = false;
                        continue;
                    }
                }
                Vec3 xh;
                re.result = rotorLoads(r, b, re.tiltDeg, re.omega, va, ev.ref, bo, &re.raw, &xh);
                // влияние земли на тягу (Cheeseman–Bennett), если ось смотрит вверх
                if (opt.groundEffect && fc.heightAboveGround >= 0 && re.pose.axis.z > 0.5) {
                    const double zg = std::max(re.pose.hub.z - (ev.ref.z - fc.heightAboveGround), 0.3 * b.R);
                    const double k = 1.0 / (1.0 - std::pow(b.R / (4 * zg), 2));
                    re.result.thrust *= k;
                    re.result.hubLoads.force = re.result.hubLoads.force * k;
                    re.result.hubLoads.moment = re.result.hubLoads.moment * k;
                }
                if (!re.raw.warning.empty())
                    ev.pr.messages.push_back(makeMessage(Message::Level::Warning, "ротор " + r.id + ": " + re.raw.warning));
                if (r.ducted && pass == 0)
                    ev.pr.messages.push_back(makeMessage(Message::Level::Info, "ротор " + r.id +
                                              ": импеллер считается без концевых потерь, тяга кольца не учитывается"));
                // струя
                Slipstream& s = re.slip;
                s.hub = re.pose.hub;
                s.axis = re.pose.axis;
                s.R = b.R;
                s.spin = r.spin;
                s.throughFlow = std::max(-va.dot(re.pose.axis) + re.raw.viMean, 0.1);
                s.rR = re.raw.rR;
                s.vi = re.raw.vi;
                s.vt = re.raw.vt;
                s.wakeDir = (va + re.pose.axis * (-re.raw.viMean)).normalized();
                if (s.wakeDir.norm() < 0.5) s.wakeDir = re.pose.axis * -1.0;
                re.electricPower = re.result.power / std::max(opt.bemt.driveEfficiency, 0.05);
            }
        }
        // привод: модель мотор + регулятор + батарея (electric) или постоянный КПД
        {
            int nActive = 0;
            for (const auto& re : ev.rotors) nActive += re.active ? 1 : 0;
            bool usedEta = false, usedModel = false;
            for (auto& re : ev.rotors) {
                if (!re.active) continue;
                const Rotor* rp = nullptr;
                for (const auto& r : ac.rotors) if (r.id == re.id) rp = &r;
                const Motor* mp = nullptr;
                if (rp) for (const auto& m : ac.motors) if (m.id == rp->motorId) mp = &m;
                const bool haveModel = mp && mp->kv > 0 && !ac.batteries.empty();
                const bool want = opt.drive == "electric" ||
                                  (opt.drive == "auto" && haveModel && (mp->r0 > 0 || mp->i0 > 0));
                if (want && haveModel) {
                    // допущение: все включённые моторы на одной батарее и нагружены одинаково для просадки
                    re.electric = electricPoint(*mp, ac.batteries.front(), re.omega, std::max(re.result.torque, 0.0),
                                                std::max(nActive, 1), opt.electric);
                    re.electricModel = true;
                    re.electricPower = re.electric.powerElectric;
                    usedModel = true;
                    const std::string k = "rotor_" + re.id + "_";
                    ev.pr.scalars[k + "current_A"] = re.electric.current;
                    ev.pr.scalars[k + "eta_motor"] = re.electric.efficiencyMotor;
                    ev.pr.scalars[k + "rpm_max_under_load"] = re.electric.omegaMaxUnderLoad * 60 / (2 * kPi);
                    if (!re.electric.ok)
                        ev.pr.messages.push_back(makeMessage(Message::Level::Warning, "ротор " + re.id + ": " + re.electric.note));
                    ev.pr.scalars["battery_voltage_V"] = re.electric.voltageBattery;
                    ev.pr.scalars["battery_current_A"] = re.electric.currentBatteryTotal;
                } else {
                    usedEta = true;
                }
            }
            if (usedEta && usedModel)
                ev.pr.messages.push_back(makeMessage(Message::Level::Info, "привод: часть роторов по модели electric, часть по КПД"));
            else if (usedEta && nActive > 0)
                ev.pr.messages.push_back(makeMessage(Message::Level::Info,
                    "привод: постоянный КПД " + std::to_string(opt.bemt.driveEfficiency).substr(0, 4) +
                    " (у мотора нет R0/I0 или нет батареи; модель electric — опция drive=electric)"));
        }
        {
            std::string gen;
            for (std::size_t i = 0; i < ev.rotors.size(); ++i)
                if (ev.rotors[i].active && ac.rotors[i].blade.empty()) gen += (gen.empty() ? "" : ", ") + ac.rotors[i].id;
            if (!gen.empty())
                ev.pr.messages.push_back(makeMessage(Message::Level::Info,
                    "лопасть сгенерирована по диаметру и шагу (" + gen + "), калибровка по одному винту MV 22.1×7.4 "
                    "(+0,8°, Cd ×2); для других винтов погрешность CT/CP не установлена (UIUC APC 10×4.7: CT −17…−23 %, "
                    "CP −33…−38 %). Задайте Rotor::blade для точного расчёта"));
        }
        // остановленные винты: сопротивление лопастей (не тяга; входит в airframe_*)
        if (ev.V > 0.5) {
            for (std::size_t i = 0; i < ev.rotors.size(); ++i) {
                const RotorEval& re = ev.rotors[i];
                if (re.active) continue;
                const Rotor& r = ac.rotors[i];
                const BladeGeom bg = makeBlade(r, opt.bemt, 24);
                // площадь лопастей и её «осевая» часть: нормаль к лопасти отклонена от оси на угол установки β,
                // нормальная сила плоской пластины ≈ Cd·sin(90° − β) → осевая составляющая ∝ Cd·cos²β
                double S = 0, Sax = 0;
                for (std::size_t k = 0; k < bg.r.size(); ++k) {
                    const double lo = k == 0 ? bg.Rhub : 0.5 * (bg.r[k - 1] + bg.r[k]);
                    const double hi = k + 1 == bg.r.size() ? bg.R : 0.5 * (bg.r[k] + bg.r[k + 1]);
                    const double dS = bg.chord[k] * (hi - lo);
                    S += dS;
                    Sax += dS * std::pow(std::cos(bg.beta[k]), 2);
                }
                S *= bg.B;
                Sax *= bg.B;
                const double c = std::abs(re.pose.axis.normalized().dot(vAir / ev.V));
                const double D = ev.q * (opt.stoppedRotorCd * Sax * c + 0.05 * S * (1 - c));
                Wrench w;
                w.ref = ev.ref;
                w.force = vAir / ev.V * D;  // по потоку
                w.moment = (re.pose.hub - ev.ref).cross(w.force);
                total.force += w.force;
                total.moment += w.moment;
                ev.pr.byComponent["rotor_stopped:" + r.id] = w;
                ev.pr.scalars["rotor_" + r.id + "_stopped_drag_N"] = D;
            }
        }
        for (auto& re : ev.rotors) {
            if (!re.active) continue;
            total.force += re.result.hubLoads.force;
            total.moment += re.result.hubLoads.moment;
            ev.pr.byComponent["rotor:" + re.id] = re.result.hubLoads;
            ev.pr.rotors.push_back(re.result);
            ev.shaftPower += re.result.power;
            ev.electricPower += re.electricPower;
            if (opt.slipstream) on.slips.push_back(re.slip);
        }
        ev.pr.scalars["power_shaft_W"] = ev.shaftPower;
        ev.pr.scalars["power_electric_W"] = ev.electricPower;
    }
    // ---------------- поверхности и тела
    if (opt.surfaces && !ac.surfaces.empty() && (ev.V > 0.05 || !on.slips.empty())) {
        VlmOptions vo = opt.vlm;
        vo.jointDeg = jointAngles(acIn, fc);
        if (opt.jointQuantDeg > 0)
            for (auto& [k, v] : vo.jointDeg) v = opt.jointQuantDeg * std::round(v / opt.jointQuantDeg);
        if (opt.groundEffect && fc.heightAboveGround >= 0) vo.groundZ = ev.ref.z - fc.heightAboveGround;
        auto mdl = vlmModelFor(ac, vo);
        const VlmControls ctl = mdl->controlsFrom(fc.controlsDeg);
        ev.vlm = mdl->solve(on, ctl, rho, mu, aS, opt.viscous && (ev.V > 0.5 || !on.slips.empty()));
        if (!ev.vlm.converged)
            ev.pr.messages.push_back(makeMessage(Message::Level::Warning,
                                      "вязкая поправка VLM не сошлась (срыв?), невязка Cl " +
                                          std::to_string(ev.vlm.maxResidualCl)));
        if (ev.vlm.stalledStrips > 0)
            ev.pr.messages.push_back(makeMessage(
                Message::Level::Info, "VLM: " + std::to_string(ev.vlm.stalledStrips) +
                                          " полос за срывом (|α| > 25°): нагрузка по поляре ±180°; при геометрическом угле местного потока > 40° — "
                                          "по поляре от этого угла без собственной индукции полосы (решение точное), 30…40° — плавный переход; "
                                          "невязка " + std::to_string(ev.vlm.maxResidualClStalled)));
        ev.pr.scalars["vlm_unconverged_strips"] = ev.vlm.unconvergedStrips;
        // и при общей несходимости: число несошедшихся полос — отдельный признак (раньше терялся, если
        // итерации не сошлись и по мягкому критерию — так было на MSVC в висении tilt-tri)
        if (ev.vlm.unconvergedStrips > 0)
            ev.pr.messages.push_back(makeMessage(
                Message::Level::Warning,
                "VLM: " + std::to_string(ev.vlm.unconvergedStrips) +
                    " полос не сошлись (невязка Cl, взвешенная долей наибольшего скоростного напора q/q_max: до срыва " + std::to_string(ev.vlm.maxResidualCl) + " при цели 0.002, за срывом " +
                    std::to_string(ev.vlm.maxResidualClStalled) +
                    " при цели 0.02): решение там неединственно, силы поверхностей могут меняться скачком при малом "
                    "изменении входа (висение и переход в струе; производные и чувствительности по таким точкам шумят)"));
        for (const auto& [id, w] : ev.vlm.byComponent) ev.pr.byComponent[id] = w;
        total.force += ev.vlm.total.force;
        total.moment += ev.vlm.total.moment;
        // профильное сопротивление тел и прочих частей
        if (ev.V > 0.05) {
            const double dq = (opt.viscous ? mdl->bodyDragArea(ev.V, rho, mu) : 0.0) + opt.dragAreaExtra;
            const Vec3 D = vAir.normalized() * (ev.q * dq);
            total.force += D;
            Wrench wb;
            wb.force = D;
            wb.ref = ev.ref;
            ev.pr.byComponent["parasite"] = wb;
            ev.pr.scalars["dragArea_parasite_m2"] = dq;
        }
        // распределения по размаху
        std::map<std::string, SpanLoad> sl;
        const auto& strips = mdl->strips();
        for (std::size_t i = 0; i < strips.size(); ++i) {
            const VlmStrip& st = strips[i];
            SpanLoad& L = sl[st.surfaceId + (st.side > 0 ? "" : ":left")];
            L.surfaceId = st.surfaceId + (st.side > 0 ? "" : ":left");
            L.y.push_back(st.spanCoord * st.side);
            L.chord.push_back(st.chord);
            L.cl.push_back(ev.vlm.stripCl[i]);
            L.cd.push_back(ev.vlm.stripCd[i]);
            L.cm.push_back(ev.vlm.stripCm[i]);
            L.Re.push_back(ev.vlm.stripRe[i]);
            double G = 0;
            for (int p : st.panels) G += ev.vlm.gamma[p];
            L.circulation.push_back(G);
        }
        for (auto& [k, L] : sl) ev.pr.spanLoads.push_back(L);
        // какие внешние поляры взяты (контракт v0.5): по профилю, при среднем Re его полос
        if (opt.viscous && !ev.vlm.stripRe.empty()) {
            std::map<std::string, std::pair<const Airfoil*, std::pair<double, int>>> used;
            for (std::size_t i = 0; i < strips.size() && i < ev.vlm.stripRe.size(); ++i) {
                if (strips[i].airfoil.polars.empty()) continue;
                auto& u = used[airfoilKey(strips[i].airfoil)];
                u.first = &strips[i].airfoil;
                u.second.first += ev.vlm.stripRe[i];
                u.second.second += 1;
            }
            for (const auto& [key, u] : used) {
                const std::string note = polarSourceNote(*u.first, u.second.first / u.second.second);
                if (!note.empty()) ev.pr.messages.push_back(makeMessage(Message::Level::Info, note));
            }
        }
        if (opt.fields) {
            ev.pr.fields.push_back(mdl->surfaceField(ev.vlm, on, rho));
            for (auto& pl : mdl->wakeLines(2.0 * std::max(ac.refSpan, 1.0))) ev.pr.lines.push_back(pl);
        }
        ev.pr.scalars["CDi_trefftz"] = ac.refArea > 0 ? ev.vlm.DiOverQ_trefftz / ac.refArea : 0;
        ev.pr.scalars["vlm_iterations"] = ev.vlm.iterations;
        // местный срыв: доля полос с cl ≥ 0.97·cl_max сечения (в поступательном полёте)
        if (opt.viscous && ev.V > 0.5) {
            double worst = 0;
            std::string where;
            for (std::size_t i = 0; i < strips.size(); ++i) {
                const double clMax = PolarDB::instance().clMaxAt(strips[i].airfoil, ev.vlm.stripRe[i]);
                const double r = clMax > 0 ? ev.vlm.stripCl[i] / clMax : 0;
                if (r > worst) { worst = r; where = "surface:" + strips[i].surfaceId; }
            }
            ev.pr.scalars["strip_cl_over_clmax_max"] = worst;
            if (worst > 0.97) {
                DesignFinding f;
                f.severity = DesignFinding::Severity::Warning;
                f.code = "local_stall";
                f.category = "performance";
                f.where = where;
                f.value = worst;
                f.threshold = 0.97;
                f.text = "Местный Cl сечения достигает Cl max профиля: начало срыва на поверхности";
                f.suggestion = "увеличить площадь или скорость, добавить крутку на конце, проверить установку";
                ev.pr.findings.push_back(f);
            }
        }
    }
    ev.aero = total;
    ev.pr.total = total;
    const MacInfo mac = meanAerodynamicChord(ac);
    const double S = ac.refArea > 0 ? ac.refArea : mac.area;
    const double c = ac.refChord > 0 ? ac.refChord : mac.mac;
    const double b = ac.refSpan > 0 ? ac.refSpan : mac.span;
    if (ev.q > 0 && S > 0) {
        // coeffs — полные силы аппарата вместе с винтами (то, что уравновешивает балансировка);
        // планер без винтов — скаляры airframe_* (в переходе CD с тягой бывает < 0, CD планера — нет)
        ev.pr.coeffs = coefficientsFrom(total, deg2rad(fc.alphaDeg), deg2rad(fc.betaDeg), ev.q, S, c, b);
        Wrench airframe = total;
        bool anyRotor = false;
        for (const auto& re : ev.rotors)
            if (re.active) {
                airframe.force -= re.result.hubLoads.force;
                airframe.moment -= re.result.hubLoads.moment;
                anyRotor = true;
            }
        const Coefficients af = anyRotor ? coefficientsFrom(airframe, deg2rad(fc.alphaDeg), deg2rad(fc.betaDeg), ev.q, S, c, b)
                                         : ev.pr.coeffs;
        if (anyRotor) {
            ev.pr.scalars["airframe_CL"] = af.CL;
            ev.pr.scalars["airframe_CD"] = af.CD;
            ev.pr.scalars["airframe_CY"] = af.CY;
            ev.pr.scalars["airframe_Cl"] = af.Cl;
            ev.pr.scalars["airframe_Cm"] = af.Cm;
            ev.pr.scalars["airframe_Cn"] = af.Cn;
        }
        auto it = ev.pr.scalars.find("CDi_trefftz");
        if (it != ev.pr.scalars.end()) {  // поверхности считались: есть индуктивное и профильное (планера)
            ev.pr.coeffs.CDi = it->second;
            ev.pr.coeffs.CDp = af.CD - ev.pr.coeffs.CDi;
            ev.pr.coeffs.set(Coefficients::kCDi);
            ev.pr.coeffs.set(Coefficients::kCDp);
        }
    }
    return ev;
}

}  // namespace vtol::physics
