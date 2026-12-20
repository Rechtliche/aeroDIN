#include "vtol/core/project_io.hpp"

#include <algorithm>
#include <cctype>
#include <limits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <array>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include "vtol/geom/airfoil.hpp"
#include "vtol/geom/polar_io.hpp"
#include "vtol/geom/vtk_io.hpp"

namespace fs = std::filesystem;

namespace vtol::core {

// ---------- пути ----------
std::string makeRelative(const std::string& path, const std::string& baseDir) {
    if (path.empty() || baseDir.empty()) return path;
    fs::path p(path);
    if (!p.is_absolute()) return path;
    std::error_code ec;
    fs::path rel = fs::relative(p, fs::path(baseDir), ec);
    if (ec || rel.empty() || rel.string().rfind("..", 0) == 0) return p.generic_string();  // вне проекта — абсолютный
    return rel.generic_string();
}
std::string makeAbsolute(const std::string& path, const std::string& baseDir) {
    if (path.empty()) return path;
    fs::path p(path);
    if (p.is_absolute() || baseDir.empty()) return p.generic_string();
    return (fs::path(baseDir) / p).lexically_normal().generic_string();
}

// ---------- базовые ----------
Json toJson(const Vec3& v) { return Json(JsonArray{v.x, v.y, v.z}); }
Vec3 vec3FromJson(const Json& j) {
    auto a = j.asNumberArray();
    if (a.size() != 3) throw std::runtime_error("ожидался вектор [x, y, z]");
    return {a[0], a[1], a[2]};
}
static Vec3 vec(const Json& j, std::string_view k, Vec3 def = {}) {
    const Json* v = j.find(k);
    return (v && !v->isNull()) ? vec3FromJson(*v) : def;
}
static std::string lower(std::string s) {
    for (auto& c : s) c = char(std::tolower(static_cast<unsigned char>(c)));
    return s;
}
static double num(const Json& j, std::string_view k, double def = 0) { return j.value(k, def); }
static std::string str(const Json& j, std::string_view k, const char* def = "") { return j.value(k, def); }

static Json mat3ToJson(const Mat3& m) {
    JsonArray rows;
    for (const auto& r : m) rows.push_back(Json(JsonArray{r[0], r[1], r[2]}));
    return Json(rows);
}
static Mat3 mat3FromJson(const Json& j) {
    Mat3 m{};
    if (j.size() != 3) throw std::runtime_error("ожидалась матрица 3x3");
    for (size_t i = 0; i < 3; ++i) {
        auto r = j[i].asNumberArray();
        if (r.size() != 3) throw std::runtime_error("ожидалась матрица 3x3");
        for (size_t k = 0; k < 3; ++k) m[i][k] = r[k];
    }
    return m;
}

// Контекст чтения с понятным путём ошибки: "aircraft.surfaces[1].sections[0]: ..."
template <class F>
static auto withPath(const std::string& where, F&& f) -> decltype(f()) {
    try {
        return f();
    } catch (const std::exception& e) {
        throw std::runtime_error(where + ": " + e.what());
    }
}

// ---------- перечисления (строки как в C++) ----------
template <class E, size_t N>
static std::string enumName(E v, const std::array<std::pair<E, const char*>, N>& t) {
    for (const auto& [e, n] : t)
        if (e == v) return n;
    return t[0].second;
}
template <class E, size_t N>
static E enumFrom(const Json& j, std::string_view key, E def, const std::array<std::pair<E, const char*>, N>& t) {
    const Json* v = j.find(key);
    if (!v || v->isNull()) return def;
    for (const auto& [e, n] : t)
        if (v->asString() == n) return e;
    std::string all;
    for (const auto& [e, n] : t) all += (all.empty() ? "" : ", ") + std::string(n);
    throw std::runtime_error(std::string(key) + " = \"" + v->asString() + "\" — допустимо: " + all);
}
static const std::array<std::pair<SurfaceRole, const char*>, 8> kSurfaceRoles{{
    {SurfaceRole::Wing, "Wing"}, {SurfaceRole::HorizontalTail, "HorizontalTail"}, {SurfaceRole::VerticalTail, "VerticalTail"},
    {SurfaceRole::VTail, "VTail"}, {SurfaceRole::Canard, "Canard"}, {SurfaceRole::Fin, "Fin"},
    {SurfaceRole::Winglet, "Winglet"}, {SurfaceRole::Other, "Other"}}};
static const std::array<std::pair<StructuralMember::Kind, const char*>, 4> kMemberKinds{{
    {StructuralMember::Kind::Tube, "Tube"}, {StructuralMember::Kind::RectTube, "RectTube"},
    {StructuralMember::Kind::Skin, "Skin"}, {StructuralMember::Kind::Explicit, "Explicit"}}};
static const std::array<std::pair<RotorRole, const char*>, 5> kRotorRoles{{
    {RotorRole::Lift, "Lift"}, {RotorRole::Cruise, "Cruise"}, {RotorRole::LiftAndCruise, "LiftAndCruise"},
    {RotorRole::Tail, "Tail"}, {RotorRole::Other, "Other"}}};
static const std::array<std::pair<SectionShape, const char*>, 4> kShapes{{
    {SectionShape::Octagon, "Octagon"}, {SectionShape::Ellipse, "Ellipse"}, {SectionShape::SuperEllipse, "SuperEllipse"},
    {SectionShape::Revolution, "Revolution"}}};
static const std::array<std::pair<DesignFinding::Severity, const char*>, 3> kSeverity{{
    {DesignFinding::Severity::Info, "Info"}, {DesignFinding::Severity::Warning, "Warning"},
    {DesignFinding::Severity::Critical, "Critical"}}};

static Json jointToJson(const std::optional<TiltJoint>& j) {
    if (!j) return Json();
    Json o = Json::object();
    o["pivot"] = toJson(j->pivot);
    o["axis"] = toJson(j->axis);
    o["minDeg"] = j->minDeg;
    o["maxDeg"] = j->maxDeg;
    o["controlName"] = j->controlName;
    return o;
}
static std::optional<TiltJoint> jointFrom(const Json& o, std::string_view key, double L) {
    const Json* j = o.find(key);
    if (!j || !j->isObject()) return std::nullopt;
    TiltJoint t;
    t.pivot = vec(*j, "pivot") * L;
    t.axis = vec(*j, "axis", {0, 1, 0});
    t.minDeg = num(*j, "minDeg", 0);
    t.maxDeg = num(*j, "maxDeg", 90);
    t.controlName = str(*j, "controlName");
    return t;
}

// ---------- Aircraft ----------
static Json airfoilToJson(const Airfoil& a, const std::string& baseDir) {
    Json j = Json::object();
    j["name"] = a.name;
    if (!a.xy.empty()) {
        JsonArray pts;
        for (const auto& p : a.xy) pts.push_back(Json(JsonArray{p[0], p[1]}));
        j["xy"] = Json(pts);
    }
    if (!a.polars.empty()) {
        JsonArray pol;
        for (const auto& p : a.polars) {
            Json o = Json::object();
            if (!p.file.empty()) o["file"] = makeRelative(p.file, baseDir);
            o["format"] = p.format;
            o["Re"] = p.Re;
            o["Mach"] = p.Mach;
            o["nCrit"] = p.nCrit;
            if (!p.source.empty()) o["source"] = p.source;
            if (p.file.empty()) {  // строки пишем только для поляры без файла
                JsonArray rows;
                for (const auto& r : p.rows) rows.push_back(Json(std::vector<double>(r.begin(), r.end())));
                o["rows"] = Json(rows);
            }
            pol.push_back(o);
        }
        j["polars"] = Json(pol);
    }
    return j;
}

static MeasuredPolar polarFromJson(const Json& o, const std::string& baseDir, const std::string& where) {
    if (!o.isObject()) throw std::runtime_error(where + ": ожидался объект");
    MeasuredPolar p;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    p.file = str(o, "file");
    std::string ext = lower(fs::path(p.file).extension().string());
    p.format = str(o, "format", ext == ".csv" ? "csv" : "xfoil");
    if (p.format != "xfoil" && p.format != "csv")
        throw std::runtime_error(where + ": format = \"" + p.format + "\" (ожидалось xfoil или csv)");
    p.Re = o.contains("Re") ? num(o, "Re") : nan;
    p.Mach = o.contains("Mach") ? num(o, "Mach") : nan;
    p.nCrit = o.contains("nCrit") ? num(o, "nCrit") : nan;
    p.source = str(o, "source");
    if (!p.file.empty()) {
        p.file = makeAbsolute(p.file, baseDir);
    } else if (const Json* rows = o.find("rows"); rows && rows->isArray()) {
        for (size_t i = 0; i < rows->size(); ++i) {
            auto v = (*rows)[i].asNumberArray();
            if (v.size() != 4) throw std::runtime_error(where + ".rows[" + std::to_string(i) + "]: ожидалось [alpha_deg, cl, cd, cm]");
            p.rows.push_back({v[0], v[1], v[2], v[3]});
        }
    } else {
        throw std::runtime_error(where + ": нет ни file, ни rows");
    }
    try {
        geom::loadMeasuredPolar(p);
    } catch (const std::exception& e) {
        throw std::runtime_error(where + ": " + e.what());
    }
    return p;
}
static Airfoil airfoilFromJson(const Json& j, const std::string& baseDir) {
    Airfoil a;
    a.name = str(j, "name");
    if (const Json* f = j.find("file"); f && f->isString()) {
        auto shape = geom::AirfoilShape::loadDat(makeAbsolute(f->asString(), baseDir));
        a = shape.toContract();
        if (const Json* n = j.find("name"); n && n->isString()) a.name = n->asString();
    } else if (const Json* xy = j.find("xy"); xy && xy->isArray()) {
        for (const auto& p : xy->asArray()) {
            auto v = p.asNumberArray();
            if (v.size() != 2) throw std::runtime_error("airfoil.xy: ожидались пары [x, y]");
            a.xy.push_back({v[0], v[1]});
        }
    }
    if (a.name.empty() && a.xy.empty()) throw std::runtime_error("airfoil: нет ни name, ни xy, ни file");
    if (const Json* pl = j.find("polars"); pl && pl->isArray())
        for (size_t i = 0; i < pl->size(); ++i)
            a.polars.push_back(polarFromJson((*pl)[i], baseDir, "airfoil \"" + a.name + "\".polars[" + std::to_string(i) + "]"));
    return a;
}

Json toJson(const Aircraft& ac, const std::string& baseDir) {
    Json j = Json::object();
    j["name"] = ac.name;
    j["revision"] = ac.revision;
    j["configuration"] = ac.configuration;
    j["refArea"] = ac.refArea;
    j["refChord"] = ac.refChord;
    j["refSpan"] = ac.refSpan;
    j["refPoint"] = toJson(ac.refPoint);
    JsonArray surfs;
    for (const auto& s : ac.surfaces) {
        Json o = Json::object();
        o["id"] = s.id;
        o["role"] = enumName(s.role, kSurfaceRoles);
        o["tilt"] = jointToJson(s.tilt);
        o["mirrorY"] = s.mirrorY;
        o["roughnessKs"] = s.roughnessKs;
        o["forcedTransitionXc"] = s.forcedTransitionXc ? Json(*s.forcedTransitionXc) : Json();
        JsonArray secs;
        for (const auto& sec : s.sections) {
            Json q = Json::object();
            q["leadingEdge"] = toJson(sec.leadingEdge);
            q["chord"] = sec.chord;
            q["incidenceDeg"] = sec.incidenceDeg;
            q["airfoil"] = airfoilToJson(sec.airfoil, baseDir);
            secs.push_back(q);
        }
        o["sections"] = Json(secs);
        JsonArray ctr;
        for (const auto& c : s.controls) {
            Json q = Json::object();
            q["name"] = c.name;
            q["hingeChordFrac"] = c.hingeChordFrac;
            q["etaStart"] = c.etaStart;
            q["etaEnd"] = c.etaEnd;
            q["minDeg"] = c.minDeg;
            q["maxDeg"] = c.maxDeg;
            q["gainSym"] = c.gainSym;
            q["gainAnti"] = c.gainAnti;
            ctr.push_back(q);
        }
        o["controls"] = Json(ctr);
        if (s.structure) {
            Json st = Json::object();
            st["elasticAxisXc"] = s.structure->elasticAxisXc;
            st["massFromMembers"] = s.structure->massFromMembers;
            JsonArray mem;
            for (const auto& m : s.structure->members) {
                Json q = Json::object();
                q["name"] = m.name; q["kind"] = enumName(m.kind, kMemberKinds); q["material"] = m.material;
                q["sStart"] = m.sStart; q["sEnd"] = m.sEnd; q["xc"] = m.xc;
                q["outerDiameter"] = m.outerDiameter; q["wall"] = m.wall; q["width"] = m.width; q["height"] = m.height;
                q["xcFront"] = m.xcFront; q["xcRear"] = m.xcRear; q["bending"] = m.bending; q["torsion"] = m.torsion;
                if (m.kind == StructuralMember::Kind::Explicit) {
                    q["EI"] = m.EI; q["EIchord"] = m.EIchord; q["GJ"] = m.GJ;
                    q["massPerLength"] = m.massPerLength; q["inertiaPerLength"] = m.inertiaPerLength;
                }
                mem.push_back(q);
            }
            st["members"] = Json(mem);
            o["structure"] = st;
        }
        surfs.push_back(o);
    }
    j["surfaces"] = Json(surfs);
    JsonArray bodies;
    for (const auto& b : ac.bodies) {
        Json o = Json::object();
        o["id"] = b.id;
        o["origin"] = toJson(b.origin);
        o["shape"] = enumName(b.shape, kShapes);
        o["superEllipseExponent"] = b.superEllipseExponent;
        o["tilt"] = jointToJson(b.tilt);
        o["tiltWithRotor"] = b.tiltWithRotor;
        o["mirrorY"] = b.mirrorY;
        o["meshFile"] = makeRelative(b.meshFile, baseDir);
        JsonArray st;
        for (const auto& s : b.stations) {
            Json q = Json::object();
            q["x"] = s.x;
            q["halfWidth"] = s.halfWidth;
            q["zTop"] = s.zTop;
            q["zBottom"] = s.zBottom;
            q["chamfer"] = s.chamfer;
            st.push_back(q);
        }
        o["stations"] = Json(st);
        bodies.push_back(o);
    }
    j["bodies"] = Json(bodies);
    JsonArray rotors;
    for (const auto& r : ac.rotors) {
        Json o = Json::object();
        o["id"] = r.id;
        o["role"] = enumName(r.role, kRotorRoles);
        o["ducted"] = r.ducted;
        o["ductChord"] = r.ductChord;
        o["variablePitch"] = r.variablePitch;
        o["coaxialWith"] = r.coaxialWith;
        if (!r.mountedOn.empty()) o["mountedOn"] = r.mountedOn;
        if (r.mountedSide != 0) o["mountedSide"] = r.mountedSide;
        if (r.inertiaKgM2 != 0) o["inertiaKgM2"] = r.inertiaKgM2;
        o["hub"] = toJson(r.hub);
        o["thrustAxisCruise"] = toJson(r.thrustAxisCruise);
        o["tiltPivot"] = toJson(r.tiltPivot);
        o["tiltAxis"] = toJson(r.tiltAxis);
        o["tiltMinDeg"] = r.tiltMinDeg;
        o["tiltMaxDeg"] = r.tiltMaxDeg;
        o["diameter"] = r.diameter;
        o["blades"] = r.blades;
        o["spin"] = r.spin;
        o["pitchInch"] = r.pitchInch;
        if (!r.blade.empty()) {
            JsonArray bl;
            for (const auto& b : r.blade) {
                Json q = Json::object();
                q["rR"] = b.rR;
                q["chordR"] = b.chordR;
                q["twistDeg"] = b.twistDeg;
                q["airfoil"] = b.airfoil;
                bl.push_back(q);
            }
            o["blade"] = Json(bl);
        } else {
            o["blade"] = Json();
        }
        o["motorId"] = r.motorId;
        rotors.push_back(o);
    }
    j["rotors"] = Json(rotors);
    JsonArray motors;
    for (const auto& m : ac.motors) {
        Json o = Json::object();
        o["id"] = m.id; o["kv"] = m.kv; o["r0"] = m.r0; o["i0"] = m.i0;
        o["maxCurrent"] = m.maxCurrent; o["mass"] = m.mass;
        motors.push_back(o);
    }
    j["motors"] = Json(motors);
    JsonArray bats;
    for (const auto& b : ac.batteries) {
        Json o = Json::object();
        o["id"] = b.id; o["nominalVoltage"] = b.nominalVoltage; o["maxVoltage"] = b.maxVoltage;
        o["minVoltage"] = b.minVoltage; o["energyWh"] = b.energyWh; o["internalResistance"] = b.internalResistance;
        bats.push_back(o);
    }
    j["batteries"] = Json(bats);
    JsonArray masses;
    for (const auto& m : ac.masses) {
        Json o = Json::object();
        o["name"] = m.name; o["mass"] = m.mass; o["count"] = m.count;
        o["position"] = toJson(m.position); o["group"] = m.group; o["attachedTo"] = m.attachedTo;
        o["inertiaOwn"] = m.inertiaOwn ? mat3ToJson(*m.inertiaOwn) : Json();
        masses.push_back(o);
    }
    j["masses"] = Json(masses);
    if (!ac.materials.empty()) {
        JsonArray mats;
        for (const auto& m : ac.materials) {
            Json o = Json::object();
            o["id"] = m.id; o["E"] = m.E; o["G"] = m.G; o["density"] = m.density;
            o["allowBending"] = m.allowBending; o["allowShear"] = m.allowShear; o["source"] = m.source;
            mats.push_back(o);
        }
        j["materials"] = Json(mats);
    }
    return j;
}

Aircraft aircraftFromJson(const Json& j, const std::string& baseDir, double L) {
    Aircraft ac;
    ac.name = str(j, "name");
    ac.revision = str(j, "revision");
    ac.configuration = str(j, "configuration");
    ac.refArea = num(j, "refArea") * L * L;
    ac.refChord = num(j, "refChord") * L;
    ac.refSpan = num(j, "refSpan") * L;
    ac.refPoint = vec(j, "refPoint") * L;
    if (const Json* a = j.find("surfaces"))
        for (size_t i = 0; i < a->size(); ++i) {
            const Json& o = (*a)[i];
            withPath("surfaces[" + std::to_string(i) + "]", [&] {
                LiftingSurface s;
                s.id = str(o, "id");
                s.role = enumFrom(o, "role", SurfaceRole::Other, kSurfaceRoles);
                s.tilt = jointFrom(o, "tilt", L);
                s.mirrorY = o.value("mirrorY", true);
                s.roughnessKs = num(o, "roughnessKs") * L;
                if (const Json* t = o.find("forcedTransitionXc"); t && t->isNumber()) s.forcedTransitionXc = t->asNumber();
                if (const Json* ss = o.find("sections"))
                    for (size_t k = 0; k < ss->size(); ++k) {
                        const Json& q = (*ss)[k];
                        withPath("sections[" + std::to_string(k) + "]", [&] {
                            WingSection w;
                            w.leadingEdge = vec(q, "leadingEdge") * L;
                            w.chord = num(q, "chord") * L;
                            w.incidenceDeg = num(q, "incidenceDeg");
                            if (const Json* af = q.find("airfoil")) w.airfoil = airfoilFromJson(*af, baseDir);
                            s.sections.push_back(w);
                            return 0;
                        });
                    }
                if (const Json* cc = o.find("controls"))
                    for (const auto& q : cc->asArray()) {
                        ControlSurface c;
                        c.name = str(q, "name");
                        c.hingeChordFrac = num(q, "hingeChordFrac", 0.75);
                        c.etaStart = num(q, "etaStart", 0);
                        c.etaEnd = num(q, "etaEnd", 1);
                        c.minDeg = num(q, "minDeg", -25);
                        c.maxDeg = num(q, "maxDeg", 25);
                        c.gainSym = num(q, "gainSym", 1);
                        c.gainAnti = num(q, "gainAnti", 0);
                        s.controls.push_back(c);
                    }
                if (const Json* st = o.find("structure"); st && st->isObject()) {
                    SurfaceStructure ss;
                    ss.elasticAxisXc = num(*st, "elasticAxisXc", -1);
                    ss.massFromMembers = st->value("massFromMembers", false);
                    if (const Json* mm = st->find("members"))
                        for (size_t k = 0; k < mm->size(); ++k) {
                            const Json& q = (*mm)[k];
                            withPath("structure.members[" + std::to_string(k) + "]", [&] {
                                StructuralMember m;
                                m.name = str(q, "name");
                                m.kind = enumFrom(q, "kind", StructuralMember::Kind::Tube, kMemberKinds);
                                m.material = str(q, "material");
                                m.sStart = num(q, "sStart") * L;
                                m.sEnd = num(q, "sEnd") * L;
                                m.xc = num(q, "xc", 0.25);
                                m.outerDiameter = num(q, "outerDiameter") * L;
                                m.wall = num(q, "wall") * L;
                                m.width = num(q, "width") * L;
                                m.height = num(q, "height") * L;
                                m.xcFront = num(q, "xcFront", 0);
                                m.xcRear = num(q, "xcRear", 1);
                                m.bending = q.value("bending", true);
                                m.torsion = q.value("torsion", true);
                                m.EI = num(q, "EI"); m.EIchord = num(q, "EIchord"); m.GJ = num(q, "GJ");
                                m.massPerLength = num(q, "massPerLength"); m.inertiaPerLength = num(q, "inertiaPerLength");
                                ss.members.push_back(m);
                                return 0;
                            });
                        }
                    s.structure = ss;
                }
                ac.surfaces.push_back(s);
                return 0;
            });
        }
    if (const Json* a = j.find("bodies"))
        for (const auto& o : a->asArray()) {
            Body b;
            b.id = str(o, "id");
            b.origin = vec(o, "origin") * L;
            b.shape = enumFrom(o, "shape", SectionShape::Octagon, kShapes);
            b.superEllipseExponent = num(o, "superEllipseExponent", 2.5);
            b.tilt = jointFrom(o, "tilt", L);
            b.tiltWithRotor = str(o, "tiltWithRotor");
            b.mirrorY = o.value("mirrorY", false);
            b.meshFile = makeAbsolute(str(o, "meshFile"), baseDir);
            if (const Json* st = o.find("stations"))
                for (const auto& q : st->asArray())
                    b.stations.push_back({num(q, "x") * L, num(q, "halfWidth") * L, num(q, "zTop") * L,
                                          num(q, "zBottom") * L, num(q, "chamfer") * L});
            ac.bodies.push_back(b);
        }
    if (const Json* a = j.find("rotors"))
        for (const auto& o : a->asArray()) {
            Rotor r;
            r.id = str(o, "id");
            r.role = enumFrom(o, "role", RotorRole::Other, kRotorRoles);
            r.ducted = o.value("ducted", false);
            r.ductChord = num(o, "ductChord") * L;
            r.variablePitch = o.value("variablePitch", false);
            r.coaxialWith = str(o, "coaxialWith");
            r.mountedOn = str(o, "mountedOn");
            r.mountedSide = o.value("mountedSide", 0);
            r.inertiaKgM2 = num(o, "inertiaKgM2") * L * L;  // кг·(ед. длины)² → кг·м², как inertiaOwn
            r.hub = vec(o, "hub") * L;
            r.thrustAxisCruise = vec(o, "thrustAxisCruise", {-1, 0, 0});
            r.tiltPivot = vec(o, "tiltPivot", r.hub * (1.0 / L)) * L;
            r.tiltAxis = vec(o, "tiltAxis", {0, 1, 0});
            r.tiltMinDeg = num(o, "tiltMinDeg", 0);
            r.tiltMaxDeg = num(o, "tiltMaxDeg", 90);
            r.diameter = num(o, "diameter") * L;
            r.blades = o.value("blades", 2);
            r.spin = o.value("spin", 1);
            r.pitchInch = num(o, "pitchInch");
            if (const Json* bl = o.find("blade"); bl && bl->isArray())
                for (const auto& q : bl->asArray())
                    r.blade.push_back({num(q, "rR"), num(q, "chordR"), num(q, "twistDeg"), str(q, "airfoil")});
            r.motorId = str(o, "motorId");
            ac.rotors.push_back(r);
        }
    if (const Json* a = j.find("motors"))
        for (const auto& o : a->asArray())
            ac.motors.push_back({str(o, "id"), num(o, "kv"), num(o, "r0"), num(o, "i0"), num(o, "maxCurrent"), num(o, "mass")});
    if (const Json* a = j.find("batteries"))
        for (const auto& o : a->asArray())
            ac.batteries.push_back({str(o, "id"), num(o, "nominalVoltage"), num(o, "maxVoltage"), num(o, "minVoltage"),
                                    num(o, "energyWh"), num(o, "internalResistance")});
    if (const Json* a = j.find("masses"))
        for (const auto& o : a->asArray()) {
            MassItem m;
            m.name = str(o, "name");
            m.mass = num(o, "mass");
            m.count = o.value("count", 1);
            m.position = vec(o, "position") * L;
            m.group = str(o, "group");
            m.attachedTo = str(o, "attachedTo");
            if (const Json* in = o.find("inertiaOwn"); in && in->isArray()) {
                Mat3 I = mat3FromJson(*in);
                for (auto& r : I) for (auto& x : r) x *= L * L;
                m.inertiaOwn = I;
            }
            ac.masses.push_back(m);
        }
    if (const Json* a = j.find("materials"))
        for (const auto& o : a->asArray()) {
            StructuralMaterial m;  // СИ, без масштаба длины
            m.id = str(o, "id");
            m.E = num(o, "E"); m.G = num(o, "G"); m.density = num(o, "density");
            m.allowBending = num(o, "allowBending"); m.allowShear = num(o, "allowShear");
            m.source = str(o, "source");
            ac.materials.push_back(m);
        }
    return ac;
}

// ---------- режимы ----------
Json toJson(const FlightCondition& fc) {
    Json j = Json::object();
    j["label"] = fc.label;
    j["airspeed"] = fc.airspeed;
    j["alphaDeg"] = fc.alphaDeg;
    j["betaDeg"] = fc.betaDeg;
    j["omega"] = toJson(fc.omega);
    j["altitude"] = fc.altitude;
    Json atm = Json::object();
    atm["rho"] = fc.atm.rho; atm["mu"] = fc.atm.mu; atm["a"] = fc.atm.a;
    j["atm"] = atm;
    j["heightAboveGround"] = fc.heightAboveGround;
    Json c = Json::object();
    for (const auto& [k, v] : fc.controlsDeg) c[k] = v;
    j["controlsDeg"] = c;
    Json r = Json::object();
    for (const auto& [k, v] : fc.rotors) {
        Json o = Json::object();
        o["tiltDeg"] = v.tiltDeg; o["rpm"] = v.rpm; o["thrustN"] = v.thrustN;
        o["collectiveDeg"] = v.collectiveDeg; o["enabled"] = v.enabled;
        r[k] = o;
    }
    j["rotors"] = r;
    j["windSpeed"] = fc.windSpeed;
    j["windDirDeg"] = fc.windDirDeg;
    return j;
}

FlightCondition conditionFromJson(const Json& j) {
    FlightCondition fc;
    fc.label = str(j, "label");
    fc.airspeed = num(j, "airspeed");
    fc.alphaDeg = num(j, "alphaDeg");
    fc.betaDeg = num(j, "betaDeg");
    fc.omega = vec(j, "omega");
    fc.altitude = num(j, "altitude");
    if (const Json* a = j.find("atm"); a && a->isObject()) {
        Atmosphere d = Atmosphere::isa(fc.altitude);
        fc.atm = {num(*a, "rho", d.rho), num(*a, "mu", d.mu), num(*a, "a", d.a)};
    } else {
        fc.atm = Atmosphere::isa(fc.altitude);  // ДОПУЩЕНИЕ: без "atm" — ISA на высоте altitude
    }
    fc.heightAboveGround = num(j, "heightAboveGround", -1);
    if (const Json* c = j.find("controlsDeg"); c && c->isObject())
        for (const auto& [k, v] : c->asObject()) fc.controlsDeg[k] = v.asNumber();
    if (const Json* r = j.find("rotors"); r && r->isObject())
        for (const auto& [k, v] : r->asObject())
        {
            RotorState rs;
            rs.tiltDeg = num(v, "tiltDeg");
            rs.rpm = num(v, "rpm");
            rs.thrustN = num(v, "thrustN");
            rs.collectiveDeg = num(v, "collectiveDeg");
            rs.enabled = v.value("enabled", true);
            fc.rotors[k] = rs;
        }
    fc.windSpeed = num(j, "windSpeed");
    fc.windDirDeg = num(j, "windDirDeg");
    return fc;
}

std::string sweepParamName(Sweep::Param p) {
    switch (p) {
        case Sweep::Param::Alpha: return "alpha";
        case Sweep::Param::Beta: return "beta";
        case Sweep::Param::Airspeed: return "airspeed";
        case Sweep::Param::Tilt: return "tilt";
        case Sweep::Param::Rpm: return "rpm";
        case Sweep::Param::Control: return "control";
        case Sweep::Param::HeightAboveGround: return "heightAboveGround";
        case Sweep::Param::Altitude: return "altitude";
        case Sweep::Param::Geometry: return "geometry";
    }
    return "alpha";
}
Sweep::Param sweepParamFromName(const std::string& s) {
    for (auto p : {Sweep::Param::Alpha, Sweep::Param::Beta, Sweep::Param::Airspeed, Sweep::Param::Tilt,
                   Sweep::Param::Rpm, Sweep::Param::Control, Sweep::Param::HeightAboveGround, Sweep::Param::Altitude,
                   Sweep::Param::Geometry})
        if (sweepParamName(p) == s) return p;
    throw std::runtime_error("неизвестный параметр серии \"" + s + "\"");
}

Json toJson(const RunCase& rc) {
    Json j = Json::object();
    j["id"] = rc.id;
    j["solverId"] = rc.solverId;
    j["base"] = toJson(rc.base);
    JsonArray sw;
    for (const auto& s : rc.sweeps) {
        Json o = Json::object();
        o["param"] = sweepParamName(s.param);
        if (!s.target.empty()) o["target"] = s.target;
        o["from"] = s.from; o["to"] = s.to; o["step"] = s.step;
        sw.push_back(o);
    }
    j["sweeps"] = Json(sw);
    Json op = Json::object();
    for (const auto& [k, v] : rc.options) op[k] = v;
    j["options"] = op;
    j["trim"] = rc.trim;
    return j;
}

RunCase runCaseFromJson(const Json& j) {
    RunCase rc;
    rc.id = str(j, "id");
    rc.solverId = str(j, "solverId");
    if (const Json* b = j.find("base")) rc.base = conditionFromJson(*b);
    if (const Json* s = j.find("sweeps"))
        for (const auto& o : s->asArray())
            rc.sweeps.push_back({sweepParamFromName(str(o, "param", "alpha")), str(o, "target"), num(o, "from"),
                                 num(o, "to"), num(o, "step", 1)});
    if (const Json* o = j.find("options"); o && o->isObject())
        for (const auto& [k, v] : o->asObject()) {
            if (v.isString()) rc.options[k] = v.asString();
            else if (v.isBool()) rc.options[k] = v.asBool() ? "1" : "0";
            else if (v.isNumber()) rc.options[k] = Json(v.asNumber()).dump(0);
        }
    rc.trim = j.value("trim", false);
    return rc;
}

// ---------- результаты ----------
static Json coeffJson(const Coefficients& c) {
    Json j = Json::object();
    j["CL"] = c.CL; j["CD"] = c.CD; j["CY"] = c.CY; j["Cl"] = c.Cl; j["Cm"] = c.Cm; j["Cn"] = c.Cn;
    j["CDi"] = c.CDi; j["CDp"] = c.CDp;
    return j;
}
static Coefficients coeffFrom(const Json& j) {
    return {num(j, "CL"), num(j, "CD"), num(j, "CY"), num(j, "Cl"), num(j, "Cm"), num(j, "Cn"), num(j, "CDi"), num(j, "CDp")};
}
static Json wrenchJson(const Wrench& w) {
    Json j = Json::object();
    j["force"] = toJson(w.force); j["moment"] = toJson(w.moment); j["ref"] = toJson(w.ref);
    return j;
}
static Wrench wrenchFrom(const Json& j) { return {vec(j, "force"), vec(j, "moment"), vec(j, "ref")}; }
static Json arr(const std::vector<double>& v) { return Json(v); }
static std::vector<double> arrFrom(const Json& j, std::string_view k) {
    const Json* a = j.find(k);
    if (!a || !a->isArray()) return {};
    std::vector<double> r;
    for (const auto& e : a->asArray()) r.push_back(e.isNumber() ? e.asNumber() : std::nan(""));
    return r;
}
static const char* statusName(Status s) {
    switch (s) {
        case Status::Ok: return "ok";
        case Status::NotConverged: return "notConverged";
        case Status::InvalidInput: return "invalidInput";
        case Status::Unsupported: return "unsupported";
        case Status::Cancelled: return "cancelled";
        case Status::Error: return "error";
    }
    return "error";
}
static Status statusFrom(const std::string& s) {
    for (auto st : {Status::Ok, Status::NotConverged, Status::InvalidInput, Status::Unsupported, Status::Cancelled, Status::Error})
        if (s == statusName(st)) return st;
    return Status::Error;
}
static Json messagesJson(const std::vector<Message>& ms) {
    JsonArray a;
    for (const auto& m : ms) {
        Json o = Json::object();
        o["level"] = m.level == Message::Level::Info ? "info" : (m.level == Message::Level::Warning ? "warning" : "error");
        o["text"] = m.text;
        a.push_back(o);
    }
    return Json(a);
}
static std::vector<Message> messagesFrom(const Json& j) {
    std::vector<Message> r;
    if (const Json* a = j.find("messages"))
        for (const auto& o : a->asArray()) {
            std::string l = str(o, "level", "info");
            r.push_back({l == "error" ? Message::Level::Error : (l == "warning" ? Message::Level::Warning : Message::Level::Info),
                         str(o, "text")});
        }
    return r;
}

Json findingsToJson(const std::vector<DesignFinding>& fs) {
    JsonArray a;
    for (const auto& f : fs) {
        Json o = Json::object();
        o["severity"] = enumName(f.severity, kSeverity);
        o["code"] = f.code; o["category"] = f.category; o["text"] = f.text; o["where"] = f.where;
        o["value"] = f.value; o["threshold"] = f.threshold; o["unit"] = f.unit; o["suggestion"] = f.suggestion;
        a.push_back(o);
    }
    return Json(a);
}
std::vector<DesignFinding> findingsFromJson(const Json& j) {
    std::vector<DesignFinding> r;
    for (const auto& o : j.asArray()) {
        DesignFinding f;
        f.severity = enumFrom(o, "severity", DesignFinding::Severity::Info, kSeverity);
        f.code = str(o, "code"); f.category = str(o, "category"); f.text = str(o, "text"); f.where = str(o, "where");
        f.value = num(o, "value"); f.threshold = num(o, "threshold"); f.unit = str(o, "unit"); f.suggestion = str(o, "suggestion");
        r.push_back(f);
    }
    return r;
}

Json toJson(const PointResult& r) {
    Json j = Json::object();
    j["condition"] = toJson(r.condition);
    j["status"] = statusName(r.status);
    j["coeffs"] = coeffJson(r.coeffs);
    j["total"] = wrenchJson(r.total);
    Json bc = Json::object();
    for (const auto& [k, w] : r.byComponent) bc[k] = wrenchJson(w);
    j["byComponent"] = bc;
    if (r.derivatives) {
        const auto& d = *r.derivatives;
        Json o = Json::object();
        o["CLa"] = d.CLa; o["CYb"] = d.CYb; o["Clb"] = d.Clb; o["Cma"] = d.Cma; o["Cnb"] = d.Cnb;
        o["CLq"] = d.CLq; o["Cmq"] = d.Cmq; o["Clp"] = d.Clp; o["Cnr"] = d.Cnr; o["Clr"] = d.Clr; o["Cnp"] = d.Cnp;
        o["neutralPointX"] = d.neutralPointX; o["staticMarginMac"] = d.staticMarginMac;
        Json dc = Json::object();
        for (const auto& [k, c] : d.dControl) dc[k] = coeffJson(c);
        o["dControl"] = dc;
        j["derivatives"] = o;
    }
    JsonArray rot;
    for (const auto& x : r.rotors) {
        Json o = Json::object();
        o["rotorId"] = x.rotorId; o["rpm"] = x.rpm; o["thrust"] = x.thrust; o["torque"] = x.torque; o["power"] = x.power;
        o["CT"] = x.CT; o["CP"] = x.CP; o["efficiency"] = x.efficiency; o["advanceRatio"] = x.advanceRatio;
        o["figureOfMerit"] = x.figureOfMerit; o["tipMach"] = x.tipMach; o["hubLoads"] = wrenchJson(x.hubLoads);
        o["rR"] = arr(x.rR); o["dTdr"] = arr(x.dTdr); o["dQdr"] = arr(x.dQdr);
        o["inflowAngleDeg"] = arr(x.inflowAngleDeg); o["alphaDeg"] = arr(x.alphaDeg); o["Re"] = arr(x.Re);
        o["slipstreamVelocity"] = x.slipstreamVelocity;
        rot.push_back(o);
    }
    j["rotors"] = Json(rot);
    JsonArray sl;
    for (const auto& s : r.spanLoads) {
        Json o = Json::object();
        o["surfaceId"] = s.surfaceId;
        o["y"] = arr(s.y); o["chord"] = arr(s.chord); o["cl"] = arr(s.cl); o["cd"] = arr(s.cd); o["cm"] = arr(s.cm);
        o["Re"] = arr(s.Re); o["circulation"] = arr(s.circulation); o["shear"] = arr(s.shear);
        o["bendingMoment"] = arr(s.bendingMoment); o["torsion"] = arr(s.torsion);
        sl.push_back(o);
    }
    j["spanLoads"] = Json(sl);
    JsonArray pol;
    for (const auto& p : r.polars) {
        Json o = Json::object();
        o["airfoil"] = p.airfoil; o["Re"] = p.Re; o["Mach"] = p.Mach; o["nCrit"] = p.nCrit;
        JsonArray pts;
        for (const auto& q : p.points) pts.push_back(Json(JsonArray{q.alphaDeg, q.cl, q.cd, q.cm, q.xtrTop, q.xtrBot}));
        o["points"] = Json(pts);
        o["cpX"] = arr(p.cpX); o["cp"] = arr(p.cp);
        pol.push_back(o);
    }
    j["polars"] = Json(pol);
    JsonArray fn;
    for (const auto& f : r.fields) fn.push_back(Json(f.name));
    j["fieldFiles"] = Json(fn);  // сами поля — в VTU рядом
    JsonArray ln;
    for (const auto& l : r.lines) ln.push_back(Json(l.name));
    j["lineNames"] = Json(ln);
    Json sc = Json::object();
    for (const auto& [k, v] : r.scalars) sc[k] = v;
    j["scalars"] = sc;
    j["messages"] = messagesJson(r.messages);
    j["findings"] = findingsToJson(r.findings);
    return j;
}

PointResult pointResultFromJson(const Json& j) {
    PointResult r;
    if (const Json* c = j.find("condition")) r.condition = conditionFromJson(*c);
    r.status = statusFrom(str(j, "status", "ok"));
    if (const Json* c = j.find("coeffs")) r.coeffs = coeffFrom(*c);
    if (const Json* c = j.find("total")) r.total = wrenchFrom(*c);
    if (const Json* c = j.find("byComponent"); c && c->isObject())
        for (const auto& [k, v] : c->asObject()) r.byComponent[k] = wrenchFrom(v);
    if (const Json* d = j.find("derivatives"); d && d->isObject()) {
        StabilityDerivatives s;
        s.CLa = num(*d, "CLa"); s.CYb = num(*d, "CYb"); s.Clb = num(*d, "Clb"); s.Cma = num(*d, "Cma");
        s.Cnb = num(*d, "Cnb"); s.CLq = num(*d, "CLq"); s.Cmq = num(*d, "Cmq"); s.Clp = num(*d, "Clp");
        s.Cnr = num(*d, "Cnr"); s.Clr = num(*d, "Clr"); s.Cnp = num(*d, "Cnp");
        s.neutralPointX = num(*d, "neutralPointX"); s.staticMarginMac = num(*d, "staticMarginMac");
        if (const Json* dc = d->find("dControl"); dc && dc->isObject())
            for (const auto& [k, v] : dc->asObject()) s.dControl[k] = coeffFrom(v);
        r.derivatives = s;
    }
    if (const Json* a = j.find("rotors"))
        for (const auto& o : a->asArray()) {
            RotorResult x;
            x.rotorId = str(o, "rotorId"); x.rpm = num(o, "rpm"); x.thrust = num(o, "thrust");
            x.torque = num(o, "torque"); x.power = num(o, "power"); x.CT = num(o, "CT"); x.CP = num(o, "CP");
            x.efficiency = num(o, "efficiency"); x.advanceRatio = num(o, "advanceRatio");
            x.figureOfMerit = num(o, "figureOfMerit"); x.tipMach = num(o, "tipMach");
            if (const Json* h = o.find("hubLoads")) x.hubLoads = wrenchFrom(*h);
            x.rR = arrFrom(o, "rR"); x.dTdr = arrFrom(o, "dTdr"); x.dQdr = arrFrom(o, "dQdr");
            x.inflowAngleDeg = arrFrom(o, "inflowAngleDeg"); x.alphaDeg = arrFrom(o, "alphaDeg"); x.Re = arrFrom(o, "Re");
            x.slipstreamVelocity = num(o, "slipstreamVelocity");
            r.rotors.push_back(x);
        }
    if (const Json* a = j.find("spanLoads"))
        for (const auto& o : a->asArray()) {
            SpanLoad s;
            s.surfaceId = str(o, "surfaceId");
            s.y = arrFrom(o, "y"); s.chord = arrFrom(o, "chord"); s.cl = arrFrom(o, "cl"); s.cd = arrFrom(o, "cd");
            s.cm = arrFrom(o, "cm"); s.Re = arrFrom(o, "Re"); s.circulation = arrFrom(o, "circulation");
            s.shear = arrFrom(o, "shear"); s.bendingMoment = arrFrom(o, "bendingMoment"); s.torsion = arrFrom(o, "torsion");
            r.spanLoads.push_back(s);
        }
    if (const Json* a = j.find("polars"))
        for (const auto& o : a->asArray()) {
            Polar p;
            p.airfoil = str(o, "airfoil"); p.Re = num(o, "Re"); p.Mach = num(o, "Mach"); p.nCrit = num(o, "nCrit", 9);
            if (const Json* pts = o.find("points"))
                for (const auto& q : pts->asArray()) {
                    auto v = q.asNumberArray();
                    if (v.size() >= 6) p.points.push_back({v[0], v[1], v[2], v[3], v[4], v[5]});
                }
            p.cpX = arrFrom(o, "cpX"); p.cp = arrFrom(o, "cp");
            r.polars.push_back(p);
        }
    if (const Json* s = j.find("scalars"); s && s->isObject())
        for (const auto& [k, v] : s->asObject())
            if (v.isNumber()) r.scalars[k] = v.asNumber();
    r.messages = messagesFrom(j);
    if (const Json* f = j.find("findings")) r.findings = findingsFromJson(*f);
    return r;
}

Json toJson(const CaseResult& r) {
    Json j = Json::object();
    j["format"] = "vtol-result";
    j["formatVersion"] = "0.2";
    j["caseId"] = r.caseId;
    j["solverId"] = r.solverId;
    j["wallTimeSec"] = r.wallTimeSec;
    j["status"] = statusName(r.status);
    j["messages"] = messagesJson(r.messages);
    j["findings"] = findingsToJson(r.findings);
    JsonArray pts;
    for (const auto& p : r.points) pts.push_back(toJson(p));
    j["points"] = Json(pts);
    return j;
}

CaseResult caseResultFromJson(const Json& j) {
    CaseResult r;
    r.caseId = str(j, "caseId");
    r.solverId = str(j, "solverId");
    r.wallTimeSec = num(j, "wallTimeSec");
    r.status = statusFrom(str(j, "status", "ok"));
    r.messages = messagesFrom(j);
    if (const Json* f = j.find("findings")) r.findings = findingsFromJson(*f);
    if (const Json* a = j.find("points"))
        for (const auto& p : a->asArray()) r.points.push_back(pointResultFromJson(p));
    return r;
}

// ---------- merge и документ ----------
void mergeInto(Json& orig, const Json& fresh) {
    if (orig.isObject() && fresh.isObject()) {
        bool airfoilFromFile = orig.contains("file");
        for (const auto& [k, v] : fresh.asObject()) {
            if (airfoilFromFile && k == "xy") continue;  // профиль из файла: не раздувать документ точками
            if (orig.contains(k)) mergeInto(orig[k], v);
            else orig[k] = v;
        }
        // Поляра: в fresh rows без file — значит, файл убрали, ключ file в orig больше не действует.
        if (fresh.contains("rows") && !fresh.contains("file") && orig.contains("file")) {
            auto& o = orig.asObject();
            o.erase(std::remove_if(o.begin(), o.end(), [](const auto& kv) { return kv.first == "file"; }), o.end());
        }
        // Поляра: в fresh file — старые rows из документа убрать.
        if (fresh.contains("file") && fresh.contains("format") && !fresh.contains("rows") && orig.contains("rows")) {
            auto& o = orig.asObject();
            o.erase(std::remove_if(o.begin(), o.end(), [](const auto& kv) { return kv.first == "rows"; }), o.end());
        }
        return;
    }
    if (orig.isArray() && fresh.isArray() && orig.size() == fresh.size()) {
        bool allObj = true;
        for (const auto& e : fresh.asArray())
            if (!e.isObject()) { allObj = false; break; }
        if (allObj) {
            auto& oa = orig.asArray();
            const auto& fa = fresh.asArray();
            for (size_t i = 0; i < fa.size(); ++i) mergeInto(oa[i], fa[i]);
            return;
        }
    }
    orig = fresh;
}

static double lengthScaleOf(const Json& doc) {
    std::string u = doc.contains("units") ? doc.at("units").value("length", "m") : std::string("m");
    if (u == "m") return 1.0;
    if (u == "mm") return 0.001;
    if (u == "cm") return 0.01;
    throw std::runtime_error("units.length = \"" + u + "\" не поддерживается (m, cm, mm)");
}

ProjectDocument loadProjectDocument(const std::string& path) {
    ProjectDocument d;
    try {
        d.doc = Json::loadFile(path);
    } catch (const std::exception& e) {
        throw std::runtime_error(std::string("Проект: ") + e.what());
    }
    const Json& doc = d.doc;
    if (doc.value("format", "") != "vtol-project")
        throw std::runtime_error("Проект " + path + ": нет \"format\": \"vtol-project\"");
    std::string ver = doc.value("formatVersion", "0.1");
    if (ver.rfind("0.", 0) != 0)
        throw std::runtime_error("Проект " + path + ": версия формата " + ver + " новее программы");
    std::string base = fs::absolute(fs::path(path)).parent_path().generic_string();
    double L = lengthScaleOf(doc);
    d.project.path = fs::absolute(fs::path(path)).generic_string();
    d.project.aircraft = withPath("aircraft", [&] { return aircraftFromJson(doc.at("aircraft"), base, L); });
    if (const Json* c = doc.find("cases"))
        for (size_t i = 0; i < c->size(); ++i)
            d.project.cases.push_back(withPath("cases[" + std::to_string(i) + "]", [&] { return runCaseFromJson((*c)[i]); }));
    // Сохранённые результаты
    std::string rd = resultsDir(path);
    if (fs::exists(rd))
        for (const auto& e : fs::directory_iterator(rd))
            if (e.is_directory() && fs::exists(e.path() / "result.json")) {
                try {
                    d.project.results.push_back(loadCaseResult(e.path().string()));
                } catch (...) {
                    // повреждённый результат не мешает открыть проект
                }
            }
    return d;
}

void saveProjectDocument(const Project& p, const std::string& path, const Json& original) {
    std::string base = fs::absolute(fs::path(path)).parent_path().generic_string();
    Json doc = original.isObject() ? original : Json::object();
    if (doc.isObject() && lengthScaleOf(doc) != 1.0) doc["units"]["length"] = "m";  // пишем всегда в метрах
    Json fresh = Json::object();
    fresh["format"] = "vtol-project";
    fresh["formatVersion"] = "0.2";
    Json units = Json::object();
    units["length"] = "m"; units["mass"] = "kg"; units["angle"] = "deg";
    fresh["units"] = units;
    fresh["aircraft"] = toJson(p.aircraft, base);
    JsonArray cases;
    for (const auto& c : p.cases) cases.push_back(toJson(c));
    fresh["cases"] = Json(cases);
    // Если в исходном документе была длина в мм, merge с метрами даст смесь — поэтому числа
    // aircraft заменяются целиком, а неизвестные ключи переносятся merge-ем.
    mergeInto(doc, fresh);
    // Атомарная запись: во временный файл и переименование (не теряем проект при сбое).
    fs::path tmp = fs::path(path).string() + ".tmp";
    doc.saveFile(tmp.string());
    std::error_code ec;
    fs::rename(tmp, path, ec);
    if (ec) {
        fs::copy_file(tmp, path, fs::copy_options::overwrite_existing);
        fs::remove(tmp);
    }
    // Результаты
    if (!p.results.empty()) {
        std::string rd = resultsDir(path);
        for (const auto& r : p.results) saveCaseResult(r, rd);
    }
}

std::string resultsDir(const std::string& projectPath) {
    fs::path p(projectPath);
    std::string stem = p.filename().string();
    for (const char* ext : {".vtol.json", ".json"})
        if (stem.size() > std::strlen(ext) && stem.compare(stem.size() - std::strlen(ext), std::strlen(ext), ext) == 0) {
            stem.resize(stem.size() - std::strlen(ext));
            break;
        }
    return (p.parent_path() / (stem + ".results")).generic_string();
}

static std::string safeName(const std::string& s) {
    std::string o;
    for (char c : s) o += (std::isalnum((unsigned char)c) || c == '-' || c == '_' || c == '.') ? c : '_';
    return o.empty() ? "case" : o;
}

void saveCaseResult(const CaseResult& r, const std::string& dir) {
    fs::path cd = fs::path(dir) / safeName(r.caseId);
    fs::create_directories(cd);
    toJson(r).saveFile((cd / "result.json").string(), 1);
    std::vector<std::pair<std::string, double>> series;
    for (size_t i = 0; i < r.points.size(); ++i) {
        char pre[32];
        std::snprintf(pre, sizeof pre, "p%03zu_", i);
        for (const auto& f : r.points[i].fields) {
            std::string fn = pre + safeName(f.name) + ".vtu";
            geom::writeVtu(f, (cd / fn).string(), f.points.size() > 20000);
            series.push_back({fn, double(i)});
        }
        if (!r.points[i].lines.empty()) geom::writeVtp(r.points[i].lines, (cd / (std::string(pre) + "lines.vtp")).string());
    }
    if (!series.empty()) geom::writePvd(series, (cd / "series.pvd").string());
}

CaseResult loadCaseResult(const std::string& caseDir) {
    CaseResult r = caseResultFromJson(Json::loadFile((fs::path(caseDir) / "result.json").string()));
    // Поля ASCII подгружаем обратно (двоичные большие поля GUI откроет напрямую из VTU)
    for (size_t i = 0; i < r.points.size(); ++i) {
        char pre[32];
        std::snprintf(pre, sizeof pre, "p%03zu_", i);
        for (const auto& e : fs::directory_iterator(caseDir)) {
            std::string fn = e.path().filename().string();
            if (fn.rfind(pre, 0) == 0 && e.path().extension() == ".vtu") {
                try {
                    r.points[i].fields.push_back(geom::readVtu(e.path().string()));
                } catch (...) {
                }
            }
        }
    }
    return r;
}

}  // namespace vtol::core
