// StubEngine.cpp — см. StubEngine.h. Формулы здесь — только чтобы GUI было что показать.
#include "stub/StubEngine.h"

#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <map>
#include <mutex>
#include <stdexcept>
#include <thread>

#include "ContractInit.h"
#include "MeshBuilder.h"

#ifndef VTOL_GUI_HAVE_CORE
namespace vtol {
// В сборке без ядра определение даёт заглушка (в сборке с ядром его даёт core).
Atmosphere Atmosphere::isa(double h) {
    Atmosphere a;
    const double T = 288.15 - 0.0065 * h;
    const double p = 101325.0 * std::pow(T / 288.15, 5.2559);
    a.rho = p / (287.05 * T);
    a.a = std::sqrt(1.4 * 287.05 * T);
    a.mu = 1.458e-6 * std::pow(T, 1.5) / (T + 110.4);
    return a;
}
}  // namespace vtol
#endif

namespace vtol::gui {
namespace {

// ---------- JSON <-> структуры (подмножество формата v0.1) ----------
QString qs(const std::string& s) { return QString::fromStdString(s); }
std::string ss(const QJsonValue& v) { return v.toString().toStdString(); }
Vec3 vec(const QJsonValue& v) {
    auto a = v.toArray();
    return a.size() == 3 ? Vec3{a[0].toDouble(), a[1].toDouble(), a[2].toDouble()} : Vec3{};
}
QJsonArray jvec(const Vec3& v) { return {v.x, v.y, v.z}; }

// Перечисления — строками как в C++ (docs/data-format.md).
template <class E, size_t N>
E enumFrom(const QJsonValue& v, const std::pair<E, const char*> (&names)[N], E def) {
    for (auto& [e, n] : names) if (v.toString() == n) return e;
    return def;
}
template <class E, size_t N>
QString enumTo(E e, const std::pair<E, const char*> (&names)[N]) {
    for (auto& [x, n] : names) if (x == e) return n;
    return names[0].second;
}
const std::pair<SurfaceRole, const char*> kSurfRoles[] = {
    {SurfaceRole::Other, "Other"}, {SurfaceRole::Wing, "Wing"}, {SurfaceRole::HorizontalTail, "HorizontalTail"},
    {SurfaceRole::VerticalTail, "VerticalTail"}, {SurfaceRole::VTail, "VTail"}, {SurfaceRole::Canard, "Canard"},
    {SurfaceRole::Fin, "Fin"}, {SurfaceRole::Winglet, "Winglet"}};
const std::pair<RotorRole, const char*> kRotorRoles[] = {
    {RotorRole::Other, "Other"}, {RotorRole::Lift, "Lift"}, {RotorRole::Cruise, "Cruise"},
    {RotorRole::LiftAndCruise, "LiftAndCruise"}, {RotorRole::Tail, "Tail"}};
const std::pair<SectionShape, const char*> kShapes[] = {
    {SectionShape::Octagon, "Octagon"}, {SectionShape::Ellipse, "Ellipse"},
    {SectionShape::SuperEllipse, "SuperEllipse"}, {SectionShape::Revolution, "Revolution"}};

std::optional<TiltJoint> tiltFrom(const QJsonValue& v) {
    if (!v.isObject()) return std::nullopt;
    auto o = v.toObject();
    TiltJoint t;
    t.pivot = vec(o["pivot"]);
    if (o.contains("axis")) t.axis = vec(o["axis"]);
    t.minDeg = o["minDeg"].toDouble(0);
    t.maxDeg = o["maxDeg"].toDouble(90);
    t.controlName = o["controlName"].toString().toStdString();
    return t;
}
QJsonObject tiltTo(const TiltJoint& t) {
    return {{"pivot", jvec(t.pivot)}, {"axis", jvec(t.axis)}, {"minDeg", t.minDeg}, {"maxDeg", t.maxDeg},
            {"controlName", QString::fromStdString(t.controlName)}};
}

Airfoil airfoilFrom(const QJsonObject& o, const QDir& base) {
    Airfoil af;
    af.name = ss(o["name"]);
    for (auto p : o["xy"].toArray()) af.xy.push_back({p.toArray()[0].toDouble(), p.toArray()[1].toDouble()});
    if (o.contains("file")) {  // .dat Selig: первая строка — имя
        QFile f(base.filePath(o["file"].toString()));
        if (f.open(QIODevice::ReadOnly | QIODevice::Text)) {
            bool first = true;
            while (!f.atEnd()) {
                auto parts = QString::fromUtf8(f.readLine()).simplified().split(' ');
                bool okx = false, oky = false;
                double x = parts.value(0).toDouble(&okx), y = parts.value(1).toDouble(&oky);
                if (okx && oky) af.xy.push_back({x, y});
                else if (first && af.name.empty()) af.name = parts.join(' ').toStdString();
                first = false;
            }
        }
    }
    return af;
}
QJsonObject airfoilTo(const Airfoil& af) {
    QJsonObject o{{"name", qs(af.name)}};
    if (!af.xy.empty()) {
        QJsonArray xy;
        for (auto& p : af.xy) xy.append(QJsonArray{p[0], p[1]});
        o["xy"] = xy;
    }
    return o;
}

Aircraft aircraftFrom(const QJsonObject& a, const QDir& base) {
    Aircraft ac;
    ac.name = ss(a["name"]);
    ac.revision = ss(a["revision"]);
    ac.configuration = ss(a["configuration"]);
    ac.refArea = a["refArea"].toDouble();
    ac.refChord = a["refChord"].toDouble();
    ac.refSpan = a["refSpan"].toDouble();
    ac.refPoint = vec(a["refPoint"]);
    for (auto sv : a["surfaces"].toArray()) {
        auto so = sv.toObject();
        LiftingSurface s;
        s.id = ss(so["id"]);
        s.mirrorY = so["mirrorY"].toBool(true);
        s.role = enumFrom(so["role"], kSurfRoles, SurfaceRole::Other);
        s.tilt = tiltFrom(so["tilt"]);
        s.roughnessKs = so["roughnessKs"].toDouble();
        if (so.contains("forcedTransitionXc")) s.forcedTransitionXc = so["forcedTransitionXc"].toDouble();
        for (auto xv : so["sections"].toArray()) {
            auto xo = xv.toObject();
            WingSection w;
            w.leadingEdge = vec(xo["leadingEdge"]);
            w.chord = xo["chord"].toDouble();
            w.incidenceDeg = xo["incidenceDeg"].toDouble();
            w.airfoil = airfoilFrom(xo["airfoil"].toObject(), base);
            s.sections.push_back(w);
        }
        for (auto cv : so["controls"].toArray()) {
            auto co = cv.toObject();
            ControlSurface c;
            c.name = ss(co["name"]);
            c.hingeChordFrac = co["hingeChordFrac"].toDouble(0.75);
            c.etaStart = co["etaStart"].toDouble();
            c.etaEnd = co["etaEnd"].toDouble(1);
            c.minDeg = co["minDeg"].toDouble(-25);
            c.maxDeg = co["maxDeg"].toDouble(25);
            c.gainSym = co["gainSym"].toDouble(1);
            c.gainAnti = co["gainAnti"].toDouble();
            s.controls.push_back(c);
        }
        ac.surfaces.push_back(s);
    }
    for (auto bv : a["bodies"].toArray()) {
        auto bo = bv.toObject();
        Body b;
        b.id = ss(bo["id"]);
        b.origin = vec(bo["origin"]);
        b.mirrorY = bo["mirrorY"].toBool();
        b.meshFile = ss(bo["meshFile"]);
        b.shape = enumFrom(bo["shape"], kShapes, SectionShape::Octagon);
        b.superEllipseExponent = bo["superEllipseExponent"].toDouble(2.5);
        b.tilt = tiltFrom(bo["tilt"]);
        b.tiltWithRotor = ss(bo["tiltWithRotor"]);
        for (auto tv : bo["stations"].toArray()) {
            auto t = tv.toObject();
            b.stations.push_back(station(t["x"].toDouble(), t["halfWidth"].toDouble(), t["zTop"].toDouble(),
                                         t["zBottom"].toDouble(), t["chamfer"].toDouble()));
        }
        ac.bodies.push_back(b);
    }
    for (auto rv : a["rotors"].toArray()) {
        auto ro = rv.toObject();
        Rotor r;
        r.id = ss(ro["id"]);
        r.role = enumFrom(ro["role"], kRotorRoles, RotorRole::Other);
        r.ducted = ro["ducted"].toBool();
        r.ductChord = ro["ductChord"].toDouble();
        r.variablePitch = ro["variablePitch"].toBool();
        r.coaxialWith = ss(ro["coaxialWith"]);
        r.hub = vec(ro["hub"]);
        if (ro.contains("thrustAxisCruise")) r.thrustAxisCruise = vec(ro["thrustAxisCruise"]);
        r.tiltPivot = ro.contains("tiltPivot") ? vec(ro["tiltPivot"]) : r.hub;
        if (ro.contains("tiltAxis")) r.tiltAxis = vec(ro["tiltAxis"]);
        r.tiltMinDeg = ro["tiltMinDeg"].toDouble(0);
        r.tiltMaxDeg = ro["tiltMaxDeg"].toDouble(90);
        r.diameter = ro["diameter"].toDouble();
        r.blades = ro["blades"].toInt(2);
        r.spin = ro["spin"].toInt(1);
        r.pitchInch = ro["pitchInch"].toDouble();
        r.motorId = ss(ro["motorId"]);
        for (auto bv : ro["blade"].toArray()) {
            auto bo = bv.toObject();
            BladeStation st;
            st.rR = bo["rR"].toDouble();
            st.chordR = bo["chordR"].toDouble();
            st.twistDeg = bo["twistDeg"].toDouble();
            st.airfoil = ss(bo["airfoil"]);
            r.blade.push_back(st);
        }
        ac.rotors.push_back(r);
    }
    for (auto mv : a["motors"].toArray()) {
        auto mo = mv.toObject();
        Motor m;
        m.id = ss(mo["id"]);
        m.kv = mo["kv"].toDouble();
        m.r0 = mo["r0"].toDouble();
        m.i0 = mo["i0"].toDouble();
        m.maxCurrent = mo["maxCurrent"].toDouble();
        m.mass = mo["mass"].toDouble();
        ac.motors.push_back(m);
    }
    for (auto bv : a["batteries"].toArray()) {
        auto bo = bv.toObject();
        Battery b;
        b.id = ss(bo["id"]);
        b.nominalVoltage = bo["nominalVoltage"].toDouble();
        b.maxVoltage = bo["maxVoltage"].toDouble();
        b.minVoltage = bo["minVoltage"].toDouble();
        b.energyWh = bo["energyWh"].toDouble();
        b.internalResistance = bo["internalResistance"].toDouble();
        ac.batteries.push_back(b);
    }
    for (auto mv : a["masses"].toArray()) {
        auto mo = mv.toObject();
        MassItem m;
        m.name = ss(mo["name"]);
        m.mass = mo["mass"].toDouble();
        m.count = mo["count"].toInt(1);
        m.position = vec(mo["position"]);
        m.group = ss(mo["group"]);
        m.attachedTo = ss(mo["attachedTo"]);
        ac.masses.push_back(m);
    }
    return ac;
}

QJsonObject aircraftTo(const Aircraft& ac) {
    QJsonObject a{{"name", qs(ac.name)}, {"revision", qs(ac.revision)}, {"configuration", qs(ac.configuration)}, {"refArea", ac.refArea},
                  {"refChord", ac.refChord}, {"refSpan", ac.refSpan}, {"refPoint", jvec(ac.refPoint)}};
    QJsonArray surfaces;
    for (auto& s : ac.surfaces) {
        QJsonArray secs, ctr;
        for (auto& w : s.sections)
            secs.append(QJsonObject{{"leadingEdge", jvec(w.leadingEdge)}, {"chord", w.chord},
                                    {"incidenceDeg", w.incidenceDeg}, {"airfoil", airfoilTo(w.airfoil)}});
        for (auto& c : s.controls)
            ctr.append(QJsonObject{{"name", qs(c.name)}, {"hingeChordFrac", c.hingeChordFrac}, {"etaStart", c.etaStart},
                                   {"etaEnd", c.etaEnd}, {"minDeg", c.minDeg}, {"maxDeg", c.maxDeg},
                                   {"gainSym", c.gainSym}, {"gainAnti", c.gainAnti}});
        QJsonObject so{{"id", qs(s.id)}, {"mirrorY", s.mirrorY}, {"roughnessKs", s.roughnessKs},
                       {"sections", secs}, {"controls", ctr}};
        if (s.forcedTransitionXc) so["forcedTransitionXc"] = *s.forcedTransitionXc;
        so["role"] = enumTo(s.role, kSurfRoles);
        if (s.tilt) so["tilt"] = tiltTo(*s.tilt);
        surfaces.append(so);
    }
    a["surfaces"] = surfaces;
    QJsonArray bodies;
    for (auto& b : ac.bodies) {
        QJsonArray st;
        for (auto& t : b.stations)
            st.append(QJsonObject{{"x", t.x}, {"halfWidth", t.halfWidth}, {"zTop", t.zTop}, {"zBottom", t.zBottom}, {"chamfer", t.chamfer}});
        QJsonObject bo{{"id", qs(b.id)}, {"origin", jvec(b.origin)}, {"mirrorY", b.mirrorY}, {"meshFile", qs(b.meshFile)},
                       {"shape", enumTo(b.shape, kShapes)}, {"superEllipseExponent", b.superEllipseExponent},
                       {"tiltWithRotor", qs(b.tiltWithRotor)}, {"stations", st}};
        if (b.tilt) bo["tilt"] = tiltTo(*b.tilt);
        bodies.append(bo);
    }
    a["bodies"] = bodies;
    QJsonArray rotors;
    for (auto& r : ac.rotors) {
        QJsonObject ro{{"id", qs(r.id)}, {"hub", jvec(r.hub)}, {"thrustAxisCruise", jvec(r.thrustAxisCruise)},
                       {"tiltPivot", jvec(r.tiltPivot)}, {"tiltAxis", jvec(r.tiltAxis)}, {"tiltMinDeg", r.tiltMinDeg},
                       {"tiltMaxDeg", r.tiltMaxDeg}, {"diameter", r.diameter}, {"blades", r.blades}, {"spin", r.spin},
                       {"pitchInch", r.pitchInch}, {"motorId", qs(r.motorId)}, {"role", enumTo(r.role, kRotorRoles)},
                       {"ducted", r.ducted}, {"ductChord", r.ductChord}, {"variablePitch", r.variablePitch},
                       {"coaxialWith", qs(r.coaxialWith)}};
        if (!r.blade.empty()) {
            QJsonArray bl;
            for (auto& b : r.blade) bl.append(QJsonObject{{"rR", b.rR}, {"chordR", b.chordR}, {"twistDeg", b.twistDeg}, {"airfoil", qs(b.airfoil)}});
            ro["blade"] = bl;
        }
        rotors.append(ro);
    }
    a["rotors"] = rotors;
    QJsonArray motors, batteries, masses;
    for (auto& m : ac.motors)
        motors.append(QJsonObject{{"id", qs(m.id)}, {"kv", m.kv}, {"r0", m.r0}, {"i0", m.i0}, {"maxCurrent", m.maxCurrent}, {"mass", m.mass}});
    for (auto& b : ac.batteries)
        batteries.append(QJsonObject{{"id", qs(b.id)}, {"nominalVoltage", b.nominalVoltage}, {"maxVoltage", b.maxVoltage},
                                     {"minVoltage", b.minVoltage}, {"energyWh", b.energyWh}, {"internalResistance", b.internalResistance}});
    for (auto& m : ac.masses)
        masses.append(QJsonObject{{"name", qs(m.name)}, {"mass", m.mass}, {"count", m.count}, {"position", jvec(m.position)},
                                  {"group", qs(m.group)}, {"attachedTo", qs(m.attachedTo)}});
    a["motors"] = motors;
    a["batteries"] = batteries;
    a["masses"] = masses;
    return a;
}

const std::pair<const char*, Sweep::Param> kParams[] = {
    {"alpha", Sweep::Param::Alpha}, {"beta", Sweep::Param::Beta}, {"airspeed", Sweep::Param::Airspeed},
    {"tilt", Sweep::Param::Tilt}, {"rpm", Sweep::Param::Rpm}, {"control", Sweep::Param::Control},
    {"heightAboveGround", Sweep::Param::HeightAboveGround}, {"altitude", Sweep::Param::Altitude},
    {"geometry", Sweep::Param::Geometry}};

RunCase caseFrom(const QJsonObject& o) {
    RunCase rc;
    rc.id = ss(o["id"]);
    rc.solverId = ss(o["solverId"]);
    rc.trim = o["trim"].toBool();
    auto b = o["base"].toObject();
    auto& fc = rc.base;
    fc.label = ss(b["label"]);
    fc.airspeed = b["airspeed"].toDouble();
    fc.alphaDeg = b["alphaDeg"].toDouble();
    fc.betaDeg = b["betaDeg"].toDouble();
    fc.omega = vec(b["omega"]);
    fc.altitude = b["altitude"].toDouble();
    fc.atm = Atmosphere::isa(fc.altitude);
    fc.heightAboveGround = b["heightAboveGround"].toDouble(-1);
    fc.windSpeed = b["windSpeed"].toDouble();
    fc.windDirDeg = b["windDirDeg"].toDouble();
    auto ctr = b["controlsDeg"].toObject();
    for (auto it = ctr.begin(); it != ctr.end(); ++it) fc.controlsDeg[it.key().toStdString()] = it.value().toDouble();
    auto rot = b["rotors"].toObject();
    for (auto it = rot.begin(); it != rot.end(); ++it) {
        auto r = it.value().toObject();
        fc.rotors[it.key().toStdString()] = {r["tiltDeg"].toDouble(), r["rpm"].toDouble(), r["thrustN"].toDouble(),
                                             r["collectiveDeg"].toDouble(), r["enabled"].toBool(true)};
    }
    for (auto sv : o["sweeps"].toArray()) {
        auto so = sv.toObject();
        Sweep s;
        for (auto& [n, p] : kParams) if (so["param"].toString() == n) s.param = p;
        s.target = ss(so["target"]);
        s.from = so["from"].toDouble();
        s.to = so["to"].toDouble();
        s.step = so["step"].toDouble(1);
        rc.sweeps.push_back(s);
    }
    auto op = o["options"].toObject();
    for (auto it = op.begin(); it != op.end(); ++it) rc.options[it.key().toStdString()] = it.value().toVariant().toString().toStdString();
    return rc;
}

QJsonObject caseTo(const RunCase& rc) {
    const auto& fc = rc.base;
    QJsonObject ctr, rot, op;
    for (auto& [k, v] : fc.controlsDeg) ctr[qs(k)] = v;
    for (auto& [k, r] : fc.rotors)
        rot[qs(k)] = QJsonObject{{"tiltDeg", r.tiltDeg}, {"rpm", r.rpm}, {"thrustN", r.thrustN},
                                 {"collectiveDeg", r.collectiveDeg}, {"enabled", r.enabled}};
    for (auto& [k, v] : rc.options) op[qs(k)] = qs(v);
    QJsonObject b{{"label", qs(fc.label)}, {"airspeed", fc.airspeed}, {"alphaDeg", fc.alphaDeg}, {"betaDeg", fc.betaDeg},
                  {"omega", jvec(fc.omega)}, {"altitude", fc.altitude}, {"heightAboveGround", fc.heightAboveGround},
                  {"windSpeed", fc.windSpeed}, {"windDirDeg", fc.windDirDeg}, {"controlsDeg", ctr}, {"rotors", rot}};
    QJsonArray sw;
    for (auto& s : rc.sweeps) {
        QString pn = "alpha";
        for (auto& [n, p] : kParams) if (p == s.param) pn = n;
        sw.append(QJsonObject{{"param", pn}, {"target", qs(s.target)}, {"from", s.from}, {"to", s.to}, {"step", s.step}});
    }
    return {{"id", qs(rc.id)}, {"solverId", qs(rc.solverId)}, {"base", b}, {"sweeps", sw}, {"options", op}, {"trim", rc.trim}};
}

// ---------- «Физика» заглушки ----------
double opt(const std::map<std::string, std::string>& o, const std::string& k, double def) {
    auto it = o.find(k);
    if (it == o.end() || it->second.empty()) return def;
    try { return std::stod(it->second); } catch (...) { return def; }
}

double camberAlphaL0Deg(const std::string& name) {
    std::string d;
    for (char c : name) if (std::isdigit(static_cast<unsigned char>(c))) d += c;
    return d.size() == 4 ? -(d[0] - '0') * 1.0 : 0.0;  // NACA 4412 → −4°
}

PolarPoint airfoilPoint(const std::string& name, double alphaDeg, double Re) {
    const double a0 = 2 * kPi * 0.95, aL0 = camberAlphaL0Deg(name);
    const double clmax = 1.2 + 0.25 * std::log10(std::max(Re, 5e4) / 1e5);
    double cl = a0 * deg2rad(alphaDeg - aL0);
    double stall = 0;
    if (cl > clmax) { stall = cl - clmax; cl = clmax - 0.6 * stall * stall / (stall + 0.3); }
    if (cl < -clmax * 0.8) { stall = -clmax * 0.8 - cl; cl = -clmax * 0.8 + 0.5 * stall * stall / (stall + 0.3); }
    const double cd = 0.0074 * std::pow(1e6 / std::max(Re, 5e4), 0.2) + 0.006 * cl * cl + 0.08 * stall * stall;
    PolarPoint p;
    p.alphaDeg = alphaDeg;
    p.cl = cl;
    p.cd = cd;
    p.cm = aL0 * 0.025 - 0.02 * stall;
    p.xtrTop = std::clamp(0.6 - 0.04 * alphaDeg, 0.02, 1.0);
    p.xtrBot = std::clamp(0.7 + 0.03 * alphaDeg, 0.05, 1.0);
    return p;
}

// Cp заглушки: тонкий профиль + толщина.
double stubCp(double x, bool upper, double cl) {
    x = std::clamp(x, 1e-3, 1.0);
    const double load = 0.5 * cl * std::sqrt((1 - x) / (x + 0.01));
    const double thick = 0.35 * std::sin(kPi * std::sqrt(x));
    return std::max(-6.0, upper ? -load - thick : load * 0.6 - thick * 0.5);
}

void rotorPoint(const Rotor& r, const RotorState& st, const FlightCondition& fc, RotorResult& rr) {
    const double rho = fc.atm.rho, D = r.diameter, A = kPi * D * D / 4;
    rr.rotorId = r.id;
    if (!st.enabled || D <= 0) return;
    Vec3 hub, ax;
    rotorPose(r, std::clamp(st.tiltDeg, std::min(r.tiltMinDeg, r.tiltMaxDeg), std::max(r.tiltMinDeg, r.tiltMaxDeg)), hub, ax);
    const double Vax = fc.airspeed * std::max(0.0, -ax.x);  // составляющая набегающего потока вдоль оси
    auto ct = [](double J) { return std::max(0.0, 0.11 * (1 - J / 0.8)); };
    auto cp = [](double J) { return 0.048 * (1 - 0.25 * J); };
    double n = st.rpm / 60;
    if (n <= 0 && st.thrustN > 0) {  // подбор оборотов под тягу
        n = 50;
        for (int it = 0; it < 60; ++it) {
            double J = Vax / (n * D);
            double T = ct(J) * rho * n * n * std::pow(D, 4);
            n *= std::pow(st.thrustN / std::max(T, 1e-6), 0.35);
        }
    }
    if (n <= 0) n = 80;
    const double J = Vax / (n * D);
    rr.rpm = n * 60;
    rr.CT = ct(J);
    rr.CP = cp(J);
    rr.thrust = rr.CT * rho * n * n * std::pow(D, 4);
    rr.power = rr.CP * rho * n * n * n * std::pow(D, 5);
    rr.torque = rr.power / (2 * kPi * n);
    rr.advanceRatio = J;
    rr.efficiency = rr.power > 0 ? rr.thrust * Vax / rr.power : 0;
    rr.figureOfMerit = rr.power > 0 ? std::pow(rr.thrust, 1.5) / (rr.power * std::sqrt(2 * rho * A)) : 0;
    rr.tipMach = std::hypot(kPi * n * D, fc.airspeed) / fc.atm.a;
    rr.slipstreamVelocity = std::sqrt(Vax * Vax + 2 * rr.thrust / (rho * A));
    rr.hubLoads = {ax * rr.thrust, ax * (-r.spin * rr.torque), hub};
    double sum = 0;
    for (int i = 0; i < 20; ++i) {
        double x = 0.15 + 0.85 * i / 19.0;
        rr.rR.push_back(x);
        double w = x * x * std::sqrt(std::max(0.0, 1 - x * x * x));
        rr.dTdr.push_back(w);
        rr.dQdr.push_back(w * x);
        rr.inflowAngleDeg.push_back(rad2deg(std::atan((Vax + 0.5 * rr.slipstreamVelocity) / (kPi * n * D * x))));
        rr.alphaDeg.push_back(4 + 3 * (1 - x));
        rr.Re.push_back(fc.atm.rho * kPi * n * D * x * 0.08 * D / 2 / fc.atm.mu);
        sum += w;
    }
    const double dr = 0.85 * D / 2 / 19.0;
    for (size_t i = 0; i < rr.dTdr.size(); ++i) {
        rr.dTdr[i] *= rr.thrust / (sum * dr);
        rr.dQdr[i] *= rr.torque / (sum * dr);
    }
}

PointResult solveStub(const Aircraft& ac, const FlightCondition& fc, const RunCase& rc) {
    PointResult pr;
    pr.condition = fc;
    pr.messages.push_back(message(Message::Level::Warning, "Заглушка GUI: значения не физические, только для проверки интерфейса"));
    const bool wantWing = rc.solverId != "bemt";
    const bool wantRotors = rc.solverId == "bemt" || rc.solverId == "coupled" || rc.solverId == "trim";
    const double V = fc.airspeed, q = 0.5 * fc.atm.rho * V * V;
    const double S = ac.refArea > 0 ? ac.refArea : 1, b = ac.refSpan > 0 ? ac.refSpan : 1, c = ac.refChord > 0 ? ac.refChord : 1;
    const double AR = b * b / S, e = 0.9;
    const LiftingSurface* wing = ac.surfaces.empty() ? nullptr : &ac.surfaces.front();
    const double inc = wing && !wing->sections.empty() ? wing->sections.front().incidenceDeg : 0;
    const std::string afName = wing && !wing->sections.empty() ? wing->sections.front().airfoil.name : "NACA 0012";
    const double a = deg2rad(fc.alphaDeg), beta = deg2rad(fc.betaDeg);

    if (wantWing) {
        if (V <= 0.1) {
            pr.messages.push_back(message(Message::Level::Info, "V∞ = 0: аэродинамические коэффициенты крыла не определены"));
        } else {
            const double a0 = 2 * kPi * 0.95, CLa = a0 / (1 + a0 / (kPi * AR));
            const double ae = a + deg2rad(inc - camberAlphaL0Deg(afName));
            double CL = CLa * ae;
            const double CLmax = 1.24;
            double over = 0;
            if (CL > CLmax) { over = CL - CLmax; CL = CLmax - 0.8 * over * over / (over + 0.15); }
            auto ail = fc.controlsDeg.count("aileron") ? fc.controlsDeg.at("aileron") : 0.0;
            auto rv = fc.controlsDeg.count("ruddervator_sym") ? fc.controlsDeg.at("ruddervator_sym") : 0.0;
            auto& k = pr.coeffs;
            k.CL = CL;
            k.CDi = CL * CL / (kPi * AR * e);
            k.CDp = 0.018 + 0.006 * CL * CL + 0.3 * over * over;
            k.CD = k.CDi + k.CDp;
            k.CY = -0.25 * beta;
            k.Cl = -0.06 * beta + 0.0045 * ail - 0.4 * fc.omega.x * b / (2 * V);
            k.Cm = 0.06 - 0.124 * CLa * ae - 0.012 * rv - 12 * fc.omega.y * c / (2 * V);
            k.Cn = 0.05 * beta - 0.0006 * ail - 0.1 * fc.omega.z * b / (2 * V);
            k.filled = 0xFF;  // v0.4: все восемь коэффициентов посчитаны
            Vec3 d{std::cos(a), 0, std::sin(a)}, l{-std::sin(a), 0, std::cos(a)};
            pr.total.ref = ac.refPoint;
            pr.total.force = (d * k.CD + l * k.CL + Vec3{0, k.CY, 0}) * (q * S);
            pr.total.moment = Vec3{k.Cl * b, k.Cm * c, k.Cn * b} * (q * S);
            pr.byComponent["wing"] = wrench(pr.total.force * 0.9, pr.total.moment * 0.3, ac.refPoint);
            pr.byComponent["vtail"] = wrench(pr.total.force * 0.06, pr.total.moment * 0.7, ac.refPoint);
            pr.byComponent["fuselage"] = wrench(pr.total.force * 0.04, {}, ac.refPoint);
            pr.scalars["L/D"] = k.CD > 0 ? k.CL / k.CD : 0;
            if (opt(rc.options, "derivatives", 0) > 0) {
                StabilityDerivatives sd;
                sd.CLa = CLa;
                sd.Cma = -0.124 * CLa;
                sd.CYb = -0.25; sd.Clb = -0.06; sd.Cnb = 0.05;
                sd.CLq = 6; sd.Cmq = -12; sd.Clp = -0.4; sd.Cnr = -0.1; sd.Clr = 0.08; sd.Cnp = -0.03;
                sd.neutralPointX = ac.refPoint.x + 0.124 * c;
                sd.staticMarginMac = 0.124;
                pr.derivatives = sd;
            }
            // Распределение по размаху (Шренк) для каждой поверхности.
            for (const auto& s : ac.surfaces) {
                if (s.sections.size() < 2) continue;
                SpanLoad sl;
                sl.surfaceId = s.id;
                const double semi = (s.sections.back().leadingEdge - s.sections.front().leadingEdge).norm();
                const double CLs = s.id == ac.surfaces.front().id ? CL : 0.05 * CL - 0.01 * rv;
                const double c0 = s.sections.front().chord, c1 = s.sections.back().chord;
                const double area = (c0 + c1) / 2 * semi;
                const int N = 30;
                for (int i = 0; i <= N; ++i) {
                    double eta = double(i) / N, y = eta * semi, ch = c0 + (c1 - c0) * eta;
                    double ell = 4 * area / (kPi * semi) * std::sqrt(std::max(0.0, 1 - eta * eta));
                    double cl = ch > 0 ? CLs * 0.5 * (ch + ell) / ch : 0;
                    sl.y.push_back(y); sl.chord.push_back(ch); sl.cl.push_back(cl);
                    sl.cd.push_back(0.009 + 0.006 * cl * cl); sl.cm.push_back(-0.1);
                    sl.Re.push_back(fc.atm.rho * V * ch / fc.atm.mu);
                    sl.circulation.push_back(0.5 * V * ch * cl);
                }
                const size_t n = sl.y.size();
                sl.shear.assign(n, 0); sl.bendingMoment.assign(n, 0); sl.torsion.assign(n, 0);
                for (size_t i = n - 1; i-- > 0;) {
                    double dy = sl.y[i + 1] - sl.y[i];
                    double w = q * 0.5 * (sl.chord[i] * sl.cl[i] + sl.chord[i + 1] * sl.cl[i + 1]);
                    sl.shear[i] = sl.shear[i + 1] + w * dy;
                    sl.bendingMoment[i] = sl.bendingMoment[i + 1] + 0.5 * (sl.shear[i] + sl.shear[i + 1]) * dy;
                    sl.torsion[i] = sl.torsion[i + 1] + q * sl.chord[i] * sl.chord[i] * sl.cm[i] * dy;
                }
                pr.spanLoads.push_back(sl);
            }
            // Поля Cp на поверхностях и след за концами крыла.
            for (const auto& s : ac.surfaces) {
                FieldMesh fm = surfaceMesh(s);
                const SpanLoad* sl = nullptr;
                for (auto& x : pr.spanLoads) if (x.surfaceId == s.id) sl = &x;
                auto& cp = fm.pointScalars["Cp"];
                const auto& xc = fm.pointScalars["x/c"];
                const auto& up = fm.pointScalars["upper"];
                const auto& eta = fm.pointScalars["eta"];
                for (size_t i = 0; i < fm.points.size(); ++i) {
                    double cl = sl ? sl->cl[std::min(sl->cl.size() - 1, size_t(eta[i] * (sl->cl.size() - 1) + 0.5))] : 0;
                    cp.push_back(stubCp(xc[i], up[i] > 0.5, cl));
                }
                fm.name = s.id + "_surface";
                pr.fields.push_back(std::move(fm));
                if (&s == &ac.surfaces.front() && !s.sections.empty()) {
                    const auto& tip = s.sections.back();
                    for (double sy : {1.0, -1.0}) {
                        Polyline pl;
                        pl.name = sy > 0 ? "wake_tip_r" : "wake_tip_l";
                        Vec3 p0 = tip.leadingEdge + Vec3{tip.chord, 0, 0};
                        p0.y *= sy;
                        for (int i = 0; i <= 40; ++i) {
                            double x = 2.5 * i / 40.0, ang = 6.0 * x;
                            double r = 0.02 + 0.03 * std::sqrt(x);
                            pl.points.push_back(p0 + Vec3{x, sy * (-0.06 * x / (1 + x)) + r * std::cos(ang) * sy,
                                                          -0.05 * CL * x + r * std::sin(ang)});
                            pl.scalar.push_back(x);
                        }
                        pr.lines.push_back(pl);
                    }
                }
            }
        }
    }
    if (wantRotors) {
        double ptot = 0;
        for (const auto& r : ac.rotors) {
            RotorState st;
            if (auto it = fc.rotors.find(r.id); it != fc.rotors.end()) st = it->second;
            RotorResult rr;
            rotorPoint(r, st, fc, rr);
            ptot += rr.power;
            pr.total.force += rr.hubLoads.force;
            pr.byComponent["rotor:" + r.id] = rr.hubLoads;
            FieldMesh disc = rotorDisc(r, st.tiltDeg);
            auto& s = disc.pointScalars["dT/dr"];
            for (double x : disc.pointScalars["r/R"]) s.push_back(rr.thrust * x * x * std::sqrt(std::max(0.0, 1 - x * x * x)));
            pr.fields.push_back(std::move(disc));
            pr.rotors.push_back(std::move(rr));
        }
        pr.scalars["power_total_W"] = ptot;
    }
    pr.status = Status::Ok;
    return pr;
}

std::vector<FlightCondition> expand(const RunCase& rc) {
    std::vector<FlightCondition> out{rc.base};
    for (const auto& sw : rc.sweeps) {
        std::vector<FlightCondition> next;
        const double step = std::abs(sw.step) > 1e-12 ? std::abs(sw.step) * (sw.to >= sw.from ? 1 : -1) : 1;
        const int n = std::max(0, int(std::floor((sw.to - sw.from) / step + 1e-9))) + 1;
        for (const auto& base : out)
            for (int i = 0; i < std::min(n, 2000); ++i) {
                FlightCondition fc = base;
                const double v = sw.from + i * step;
                switch (sw.param) {
                    case Sweep::Param::Alpha: fc.alphaDeg = v; break;
                    case Sweep::Param::Beta: fc.betaDeg = v; break;
                    case Sweep::Param::Airspeed: fc.airspeed = v; break;
                    case Sweep::Param::HeightAboveGround: fc.heightAboveGround = v; break;
                    case Sweep::Param::Altitude: fc.altitude = v; fc.atm = Atmosphere::isa(v); break;
                    case Sweep::Param::Geometry: break;  // заглушка геометрию не меняет: точка считается как есть
                    case Sweep::Param::Control: fc.controlsDeg[sw.target] = v; break;
                    case Sweep::Param::Tilt:
                    case Sweep::Param::Rpm:
                        for (auto& [id, st] : fc.rotors)
                            if (sw.target.empty() || sw.target == id) (sw.param == Sweep::Param::Tilt ? st.tiltDeg : st.rpm) = v;
                        break;
                }
                next.push_back(fc);
            }
        out = std::move(next);
    }
    return out;
}

// ---------- Движок ----------
class StubEngine final : public IEngine {
public:
    ~StubEngine() override {
        for (auto& [id, j] : jobs_) j->cancel = true;
        for (auto& [id, j] : jobs_) if (j->th.joinable()) j->th.join();
    }

    Project loadProject(const std::string& path) override {
        QFile f(QString::fromStdString(path));
        if (!f.open(QIODevice::ReadOnly)) throw std::runtime_error("Не открыть файл проекта: " + path);
        QJsonParseError err;
        auto doc = QJsonDocument::fromJson(f.readAll(), &err);
        if (doc.isNull()) throw std::runtime_error("Ошибка JSON: " + err.errorString().toStdString());
        auto root = doc.object();
        if (root["format"].toString() != "vtol-project") throw std::runtime_error("Это не файл проекта vtol-project");
        Project p;
        p.path = path;
        p.aircraft = aircraftFrom(root["aircraft"].toObject(), QFileInfo(f).dir());
        for (auto c : root["cases"].toArray()) p.cases.push_back(caseFrom(c.toObject()));
        std::lock_guard lk(m_);
        extra_[path] = root;  // сохранить неизвестные ключи (reference, assumptions)
        return p;
    }

    void saveProject(const Project& p, const std::string& path) override {
        QJsonObject root;
        {
            std::lock_guard lk(m_);
            if (extra_.count(p.path)) root = extra_[p.path];
        }
        root["format"] = "vtol-project";
        root["formatVersion"] = "0.2";
        root["units"] = QJsonObject{{"length", "m"}, {"mass", "kg"}, {"angle", "deg"}};
        root["aircraft"] = aircraftTo(p.aircraft);
        QJsonArray cases;
        for (auto& c : p.cases) cases.append(caseTo(c));
        root["cases"] = cases;
        QFile f(QString::fromStdString(path));
        if (!f.open(QIODevice::WriteOnly | QIODevice::Truncate)) throw std::runtime_error("Не записать файл: " + path);
        f.write(QJsonDocument(root).toJson(QJsonDocument::Indented));
        std::lock_guard lk(m_);
        extra_[path] = root;
    }

    Aircraft importGeometry(const std::string& path) override {
        QString p = QString::fromStdString(path);
        if (p.endsWith(".json", Qt::CaseInsensitive)) return loadProject(path).aircraft;
        if (p.endsWith(".stl", Qt::CaseInsensitive)) {
            Aircraft ac;
            Body b;
            b.id = QFileInfo(p).completeBaseName().toStdString();
            b.meshFile = path;
            ac.bodies.push_back(b);
            return ac;
        }
        throw std::runtime_error("Заглушка умеет импортировать только .stl и .json (импорт .avl — в ядре)");
    }

    std::vector<std::string> validate(const Aircraft& ac) const override {
        std::vector<std::string> out;
        if (ac.refArea <= 0) out.push_back("Не задана опорная площадь S");
        if (ac.refChord <= 0) out.push_back("Не задана САХ");
        if (ac.surfaces.empty()) out.push_back("Нет несущих поверхностей");
        for (auto& s : ac.surfaces) {
            if (s.sections.size() < 2) out.push_back("Поверхность «" + s.id + "»: меньше двух сечений");
            for (auto& w : s.sections) if (w.chord <= 0) out.push_back("Поверхность «" + s.id + "»: хорда ≤ 0");
        }
        for (auto& r : ac.rotors) if (r.diameter <= 0) out.push_back("Винт «" + r.id + "»: диаметр ≤ 0");
        return out;
    }

    std::vector<SolverInfo> solvers() const override {
        auto O = [](std::string key, std::string label, std::string def, std::string hint) {
            SolverInfo::Option o;
            o.key = std::move(key); o.label = std::move(label); o.defaultValue = std::move(def); o.hint = std::move(hint);
            return o;
        };
        auto S = [](std::string id, std::string name, std::string method, unsigned caps, std::vector<SolverInfo::Option> opts) {
            SolverInfo si;
            si.id = std::move(id); si.displayName = std::move(name); si.method = std::move(method);
            si.capabilities = caps; si.version = "stub"; si.options = std::move(opts);
            return si;
        };
        return {
            S("panel2d", "Профиль 2D (панельный + ПС)", "заглушка: тонкий профиль + эмпирика", CapAirfoil2D | CapViscous,
              {O("airfoil", "Профиль", "NACA 4412", "имя NACA"), O("surface", "Поверхность", "", "id, вместо airfoil"),
               O("section", "Сечение", "0", "индекс"), O("Re", "Re", "300000", ""), O("Mach", "Mach", "0", ""),
               O("nCrit", "N крит.", "9", "e^N"), O("viscous", "Вязкость", "1", "0/1")}),
            S("llt", "Несущая линия (LLT)", "заглушка", CapSurface3D | CapViscous | CapLoads, {}),
            S("vlm", "Вихревая решётка (VLM)", "заглушка", CapSurface3D | CapDerivatives | CapFieldOutput | CapLoads,
              {O("derivatives", "Производные устойчивости", "1", "1 = считать"), O("nChord", "Панелей по хорде", "8", ""),
               O("nSpanWing", "Панелей по размаху крыла", "24", "")}),
            S("bemt", "Винт (BEMT)", "заглушка: импульсная теория", CapRotor, {O("nPsi", "Азимутальных шагов", "24", "")}),
            S("coupled", "Винт + крыло (обдув)", "заглушка", CapSurface3D | CapRotor | CapInteraction | CapFieldOutput | CapLoads, {}),
        };
    }

    MassProperties massProperties(const Aircraft& ac, const FlightCondition&) const override {
        MassProperties mp;
        Vec3 m1;
        for (auto& m : ac.masses) {
            double mm = m.mass * m.count;
            mp.mass += mm;
            m1 += m.position * mm;
            mp.massByGroup[m.group.empty() ? "прочее" : m.group] += mm;
        }
        if (mp.mass > 0) mp.cg = m1 * (1.0 / mp.mass);
        if (!ac.surfaces.empty() && !ac.surfaces[0].sections.empty() && ac.refChord > 0)
            mp.cgPercentMac = 100 * (mp.cg.x - ac.surfaces[0].sections[0].leadingEdge.x - 0.02) / ac.refChord;
        return mp;
    }

    JobId run(const Aircraft& ac, const RunCase& rc, JobEvents ev) override {
        std::lock_guard lk(m_);
        // Убрать завершённые задания (поток уже вышел — join мгновенный).
        for (auto it = jobs_.begin(); it != jobs_.end();) {
            if (it->second->done) { if (it->second->th.joinable()) it->second->th.join(); it = jobs_.erase(it); }
            else ++it;
        }
        const JobId id = ++lastId_;
        auto job = std::make_unique<Job>();
        Job* j = job.get();
        j->th = std::thread([this, ac, rc, ev, j, id] {
            CaseResult res = compute(ac, rc, &ev, &j->cancel, id);
            if (ev.onFinished) ev.onFinished(id, res);
            j->done = true;
        });
        jobs_[id] = std::move(job);
        return id;
    }
    void cancel(JobId id) override {
        std::lock_guard lk(m_);
        if (auto it = jobs_.find(id); it != jobs_.end()) it->second->cancel = true;
    }
    CaseResult runBlocking(const Aircraft& ac, const RunCase& rc) override {
        std::atomic<bool> c{false};
        return compute(ac, rc, nullptr, &c, 0);
    }

    void exportCsv(const CaseResult& r, const std::string& path) const override {
        std::ofstream f(path);
        if (!f) throw std::runtime_error("Не записать " + path);
        f << "alpha_deg,beta_deg,V_mps,CL,CD,CY,Cl,Cm,Cn,CDi,CDp,Fx_N,Fy_N,Fz_N,Mx_Nm,My_Nm,Mz_Nm\n";
        for (auto& p : r.points) {
            auto& k = p.coeffs;
            f << p.condition.alphaDeg << ',' << p.condition.betaDeg << ',' << p.condition.airspeed << ',' << k.CL << ','
              << k.CD << ',' << k.CY << ',' << k.Cl << ',' << k.Cm << ',' << k.Cn << ',' << k.CDi << ',' << k.CDp << ','
              << p.total.force.x << ',' << p.total.force.y << ',' << p.total.force.z << ',' << p.total.moment.x << ','
              << p.total.moment.y << ',' << p.total.moment.z << '\n';
        }
    }

    void exportVtk(const PointResult& r, const std::string& dir) const override {
        QDir().mkpath(QString::fromStdString(dir));
        for (const auto& fm : r.fields) {
            std::ofstream f(dir + "/" + fm.name + ".vtu");
            size_t conn = 0;
            for (auto& c : fm.cells) conn += c.size();
            f << "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\">\n<UnstructuredGrid>\n"
              << "<Piece NumberOfPoints=\"" << fm.points.size() << "\" NumberOfCells=\"" << fm.cells.size() << "\">\n<PointData>\n";
            for (auto& [n, v] : fm.pointScalars) {
                f << "<DataArray type=\"Float64\" Name=\"" << n << "\" format=\"ascii\">";
                for (double x : v) f << x << ' ';
                f << "</DataArray>\n";
            }
            f << "</PointData>\n<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">";
            for (auto& p : fm.points) f << p.x << ' ' << p.y << ' ' << p.z << ' ';
            f << "</DataArray></Points>\n<Cells>\n<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">";
            for (auto& c : fm.cells) for (int i : c) f << i << ' ';
            f << "</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">";
            size_t off = 0;
            for (auto& c : fm.cells) f << (off += c.size()) << ' ';
            f << "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">";
            for (size_t i = 0; i < fm.cells.size(); ++i) f << 7 << ' ';  // VTK_POLYGON
            f << "</DataArray>\n</Cells>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n";
            (void)conn;
        }
    }
    // Проверки конструкции заглушки: только те коды из CONTRACT.md, что можно честно оценить по её данным.
    std::vector<DesignFinding> reviewDesign(const Aircraft& ac, const std::vector<CaseResult>& results) const override {
        std::vector<DesignFinding> out;
        const double clmax = 1.24;
        for (const auto& r : results) {
            for (const auto& f : r.findings) out.push_back(f);
            double worstCl = -1e9, worstA = 0;
            for (const auto& p : r.points) {
                if (p.condition.airspeed <= 0.1) continue;
                if (p.coeffs.CL > worstCl) { worstCl = p.coeffs.CL; worstA = p.condition.alphaDeg; }
                if (p.derivatives) {
                    const double sm = p.derivatives->staticMarginMac;
                    if (sm < 0.05) {
                        DesignFinding f;
                        f.severity = sm < 0 ? DesignFinding::Severity::Critical : DesignFinding::Severity::Warning;
                        f.code = sm < 0 ? "static_margin_negative" : "static_margin_low";
                        f.category = "stability";
                        f.where = "aircraft";
                        f.value = sm; f.threshold = 0.05;
                        f.text = "Малый запас статической устойчивости по тангажу";
                        f.suggestion = "Сдвинуть ЦТ вперёд или увеличить площадь/плечо оперения";
                        out.push_back(f);
                        break;
                    }
                    if (p.derivatives->Cnb < 0) {
                        DesignFinding f;
                        f.severity = DesignFinding::Severity::Critical;
                        f.code = "cnb_negative"; f.category = "stability"; f.where = "aircraft";
                        f.value = p.derivatives->Cnb; f.threshold = 0; f.unit = "1/рад";
                        f.text = "Путевая неустойчивость: Cnβ < 0";
                        f.suggestion = "Увеличить площадь киля / V-оперения или плечо";
                        out.push_back(f);
                    }
                }
            }
            if (worstCl > 0.8 * clmax && !ac.surfaces.empty()) {
                DesignFinding f;
                f.severity = DesignFinding::Severity::Warning;
                f.code = "stall_margin_low"; f.category = "performance";
                f.where = "surface:" + ac.surfaces.front().id;
                f.value = worstCl; f.threshold = 0.8 * clmax;
                f.text = "Случай «" + r.caseId + "»: CL = " + QString::number(worstCl, 'f', 2).toStdString() + " при α = " +
                         QString::number(worstA, 'f', 1).toStdString() + "° — меньше 20 % до срыва (заглушка)";
                f.suggestion = "Летать быстрее, увеличить площадь крыла или CLmax (закрылки)";
                out.push_back(f);
            }
        }
        return out;
    }

    void exportAvl(const Aircraft&, const std::string&) const override {
        throw std::runtime_error("Экспорт в AVL появится в ядре (в заглушке GUI его нет)");
    }

private:
    struct Job {
        std::thread th;
        std::atomic<bool> cancel{false};
        std::atomic<bool> done{false};
    };

    CaseResult compute(const Aircraft& ac, const RunCase& rc, const JobEvents* ev, std::atomic<bool>* cancel, JobId id) {
        const auto t0 = std::chrono::steady_clock::now();
        CaseResult res;
        res.caseId = rc.id;
        res.solverId = rc.solverId;
        res.messages.push_back(message(Message::Level::Warning, "Расчёт выполнен ЗАГЛУШКОЙ GUI: ядро ещё не подключено"));
        for (const auto& sw : rc.sweeps)
            if (sw.param == Sweep::Param::Geometry)
                res.messages.push_back(message(Message::Level::Warning, "Серия по геометрии («" + sw.target + "»): заглушка геометрию не меняет"));
        if (rc.solverId == "panel2d") {
            // v0.4: одна поляра = Sweep по alpha; Re, Mach, nCrit, viscous; профиль — airfoil или surface + section.
            std::string afName = rc.options.count("airfoil") ? rc.options.at("airfoil") : "";
            if (afName.empty() && rc.options.count("surface")) {
                const int sec = int(opt(rc.options, "section", 0));
                for (const auto& sf : ac.surfaces)
                    if (sf.id == rc.options.at("surface") && sec >= 0 && sec < int(sf.sections.size()))
                        afName = sf.sections[size_t(sec)].airfoil.name;
            }
            if (afName.empty()) afName = "NACA 4412";
            const double Re = opt(rc.options, "Re", 300000);
            auto conds = expand(rc);
            auto xy = nacaCoords(afName, 60);
            size_t le = 0;
            for (size_t i = 0; i < xy.size(); ++i) if (xy[i][0] < xy[le][0]) le = i;
            for (size_t i = 0; i < conds.size(); ++i) {
                if (cancel->load()) { res.status = Status::Cancelled; break; }
                PointResult pr;
                pr.condition = conds[i];
                Polar pol;
                pol.airfoil = afName;
                pol.Re = Re;
                pol.Mach = opt(rc.options, "Mach", 0);
                pol.nCrit = opt(rc.options, "nCrit", 9);
                const PolarPoint pp = airfoilPoint(afName, conds[i].alphaDeg, Re);
                pol.points.push_back(pp);
                pr.polars.push_back(pol);
                pr.coeffs.CL = pp.cl;
                pr.coeffs.CD = pp.cd;
                pr.coeffs.Cm = pp.cm;
                pr.coeffs.filled = Coefficients::kCL | Coefficients::kCD | Coefficients::kCm;
                Polyline cp;
                cp.name = "Cp";
                for (size_t j = 0; j < xy.size(); ++j) {
                    cp.points.push_back({xy[j][0], xy[j][1], 0});
                    cp.scalar.push_back(stubCp(xy[j][0], j <= le, pp.cl));
                }
                pr.lines.push_back(std::move(cp));
                std::this_thread::sleep_for(std::chrono::milliseconds(2));
                if (ev && ev->onPoint) ev->onPoint(id, pr);
                if (ev && ev->onProgress) ev->onProgress(id, double(i + 1) / conds.size(), "α = " + std::to_string(conds[i].alphaDeg));
                res.points.push_back(std::move(pr));
            }
        } else {
            auto conds = expand(rc);
            for (size_t i = 0; i < conds.size(); ++i) {
                if (cancel->load()) { res.status = Status::Cancelled; break; }
                PointResult pr = solveStub(ac, conds[i], rc);
                std::this_thread::sleep_for(std::chrono::milliseconds(15));
                if (ev && ev->onPoint) ev->onPoint(id, pr);
                if (ev && ev->onProgress) ev->onProgress(id, double(i + 1) / conds.size(), "точка " + std::to_string(i + 1) + " из " + std::to_string(conds.size()));
                res.points.push_back(std::move(pr));
            }
        }
        res.wallTimeSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return res;
    }

    std::mutex m_;
    JobId lastId_ = 0;
    std::map<JobId, std::unique_ptr<Job>> jobs_;
    std::map<std::string, QJsonObject> extra_;
};

}  // namespace

std::unique_ptr<IEngine> createStubEngine() { return std::make_unique<StubEngine>(); }

}  // namespace vtol::gui
