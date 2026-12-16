// Только для тестов physics: маленький разборщик JSON и чтение *.vtol.json в vtol::Aircraft.
// Модуль physics не зависит от core (контракт), поэтому тесты читают файл проекта сами.
// Поля — как в docs/data-format.md; неизвестные ключи пропускаются.
#pragma once
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vtol/geometry.hpp"

namespace vtol::test {

struct Json {
    enum class T { Null, Bool, Num, Str, Arr, Obj } t = T::Null;
    bool b = false;
    double n = 0;
    std::string s;
    std::vector<Json> a;
    std::map<std::string, Json> o;

    bool has(const std::string& k) const { return t == T::Obj && o.count(k); }
    const Json& operator[](const std::string& k) const {
        static const Json nul;
        auto it = o.find(k);
        return it == o.end() ? nul : it->second;
    }
    const Json& operator[](std::size_t i) const { return a.at(i); }
    double num(double def = 0) const { return t == T::Num ? n : (t == T::Bool ? (b ? 1 : 0) : def); }
    std::string str(const std::string& def = "") const { return t == T::Str ? s : def; }
};

class JsonParser {
public:
    explicit JsonParser(const std::string& text) : s_(text) {}
    Json parse() {
        Json v = value();
        ws();
        if (i_ != s_.size()) fail("лишние символы");
        return v;
    }

private:
    [[noreturn]] void fail(const std::string& m) const {
        throw std::runtime_error("JSON: " + m + " в позиции " + std::to_string(i_));
    }
    void ws() { while (i_ < s_.size() && (s_[i_] == ' ' || s_[i_] == '\n' || s_[i_] == '\r' || s_[i_] == '\t')) ++i_; }
    Json value() {
        ws();
        if (i_ >= s_.size()) fail("конец текста");
        const char c = s_[i_];
        Json v;
        if (c == '{') {
            v.t = Json::T::Obj; ++i_; ws();
            if (s_[i_] == '}') { ++i_; return v; }
            for (;;) {
                ws();
                std::string k = string();
                ws();
                if (s_[i_++] != ':') fail("ожидалось ':'");
                v.o[k] = value();
                ws();
                if (s_[i_] == ',') { ++i_; continue; }
                if (s_[i_] == '}') { ++i_; return v; }
                fail("ожидалось ',' или '}'");
            }
        }
        if (c == '[') {
            v.t = Json::T::Arr; ++i_; ws();
            if (s_[i_] == ']') { ++i_; return v; }
            for (;;) {
                v.a.push_back(value());
                ws();
                if (s_[i_] == ',') { ++i_; continue; }
                if (s_[i_] == ']') { ++i_; return v; }
                fail("ожидалось ',' или ']'");
            }
        }
        if (c == '"') { v.t = Json::T::Str; v.s = string(); return v; }
        if (s_.compare(i_, 4, "true") == 0) { i_ += 4; v.t = Json::T::Bool; v.b = true; return v; }
        if (s_.compare(i_, 5, "false") == 0) { i_ += 5; v.t = Json::T::Bool; return v; }
        if (s_.compare(i_, 4, "null") == 0) { i_ += 4; return v; }
        std::size_t end = 0;
        v.t = Json::T::Num;
        v.n = std::stod(s_.substr(i_, 40), &end);
        if (end == 0) fail("число");
        i_ += end;
        return v;
    }
    std::string string() {
        if (s_[i_] != '"') fail("ожидалась строка");
        ++i_;
        std::string out;
        while (i_ < s_.size() && s_[i_] != '"') {
            char c = s_[i_++];
            if (c == '\\') {
                char e = s_[i_++];
                if (e == 'u') {
                    unsigned cp = static_cast<unsigned>(std::stoul(s_.substr(i_, 4), nullptr, 16));
                    i_ += 4;
                    if (cp >= 0xD800 && cp <= 0xDBFF && s_.compare(i_, 2, "\\u") == 0) {  // суррогатная пара
                        unsigned lo = static_cast<unsigned>(std::stoul(s_.substr(i_ + 2, 4), nullptr, 16));
                        i_ += 6;
                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                    }
                    if (cp < 0x80) out += static_cast<char>(cp);
                    else if (cp < 0x800) { out += static_cast<char>(0xC0 | (cp >> 6)); out += static_cast<char>(0x80 | (cp & 0x3F)); }
                    else if (cp < 0x10000) {
                        out += static_cast<char>(0xE0 | (cp >> 12)); out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
                        out += static_cast<char>(0x80 | (cp & 0x3F));
                    } else {
                        out += static_cast<char>(0xF0 | (cp >> 18)); out += static_cast<char>(0x80 | ((cp >> 12) & 0x3F));
                        out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F)); out += static_cast<char>(0x80 | (cp & 0x3F));
                    }
                } else {
                    switch (e) {
                        case 'n': out += '\n'; break;
                        case 't': out += '\t'; break;
                        case 'r': out += '\r'; break;
                        case 'b': out += '\b'; break;
                        case 'f': out += '\f'; break;
                        default: out += e;
                    }
                }
            } else {
                out += c;
            }
        }
        if (i_ >= s_.size()) fail("незакрытая строка");
        ++i_;
        return out;
    }
    const std::string& s_;
    std::size_t i_ = 0;
};

inline std::string readFile(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("не открыть " + path);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}
inline Json loadJson(const std::string& path) {
    const std::string t = readFile(path);
    return JsonParser(t).parse();
}

inline Vec3 vec3(const Json& j, Vec3 def = {}) {
    if (j.t != Json::T::Arr || j.a.size() != 3) return def;
    return {j.a[0].num(), j.a[1].num(), j.a[2].num()};
}

inline SurfaceRole surfaceRole(const std::string& s) {
    static const std::map<std::string, SurfaceRole> m{{"Wing", SurfaceRole::Wing}, {"HorizontalTail", SurfaceRole::HorizontalTail},
        {"VerticalTail", SurfaceRole::VerticalTail}, {"VTail", SurfaceRole::VTail}, {"Canard", SurfaceRole::Canard},
        {"Fin", SurfaceRole::Fin}, {"Winglet", SurfaceRole::Winglet}};
    auto it = m.find(s);
    return it == m.end() ? SurfaceRole::Other : it->second;
}
inline SectionShape sectionShape(const std::string& s) {
    if (s == "Ellipse") return SectionShape::Ellipse;
    if (s == "SuperEllipse") return SectionShape::SuperEllipse;
    if (s == "Revolution") return SectionShape::Revolution;
    return SectionShape::Octagon;
}
inline RotorRole rotorRole(const std::string& s) {
    if (s == "Lift") return RotorRole::Lift;
    if (s == "Cruise") return RotorRole::Cruise;
    if (s == "LiftAndCruise") return RotorRole::LiftAndCruise;
    if (s == "Tail") return RotorRole::Tail;
    return RotorRole::Other;
}
inline std::optional<TiltJoint> tiltJoint(const Json& j) {
    if (j.t != Json::T::Obj) return std::nullopt;
    TiltJoint t;
    t.pivot = vec3(j["pivot"]);
    t.axis = vec3(j["axis"], {0, 1, 0});
    t.minDeg = j["minDeg"].num(0);
    t.maxDeg = j["maxDeg"].num(90);
    t.controlName = j["controlName"].str();
    return t;
}
inline Airfoil airfoil(const Json& j) {
    Airfoil a;
    a.name = j["name"].str();
    for (const auto& p : j["xy"].a) a.xy.push_back({p[0].num(), p[1].num()});
    return a;
}

inline Aircraft aircraftFromJson(const Json& root) {
    const Json& j = root.has("aircraft") ? root["aircraft"] : root;
    Aircraft ac;
    ac.name = j["name"].str();
    ac.revision = j["revision"].str();
    ac.configuration = j["configuration"].str();
    ac.refArea = j["refArea"].num();
    ac.refChord = j["refChord"].num();
    ac.refSpan = j["refSpan"].num();
    ac.refPoint = vec3(j["refPoint"]);
    for (const auto& s : j["surfaces"].a) {
        LiftingSurface ls;
        ls.id = s["id"].str();
        ls.role = surfaceRole(s["role"].str());
        ls.tilt = tiltJoint(s["tilt"]);
        ls.mirrorY = s.has("mirrorY") ? s["mirrorY"].b : true;
        ls.roughnessKs = s["roughnessKs"].num(0);
        if (s.has("forcedTransitionXc")) ls.forcedTransitionXc = s["forcedTransitionXc"].num();
        for (const auto& w : s["sections"].a) {
            WingSection ws;
            ws.leadingEdge = vec3(w["leadingEdge"]);
            ws.chord = w["chord"].num();
            ws.incidenceDeg = w["incidenceDeg"].num(0);
            ws.airfoil = airfoil(w["airfoil"]);
            ls.sections.push_back(ws);
        }
        for (const auto& c : s["controls"].a) {
            ControlSurface cs;
            cs.name = c["name"].str();
            cs.hingeChordFrac = c["hingeChordFrac"].num(0.75);
            cs.etaStart = c["etaStart"].num(0);
            cs.etaEnd = c["etaEnd"].num(1);
            cs.minDeg = c["minDeg"].num(-25);
            cs.maxDeg = c["maxDeg"].num(25);
            cs.gainSym = c["gainSym"].num(1);
            cs.gainAnti = c["gainAnti"].num(0);
            ls.controls.push_back(cs);
        }
        ac.surfaces.push_back(ls);
    }
    for (const auto& b : j["bodies"].a) {
        Body bd;
        bd.id = b["id"].str();
        bd.origin = vec3(b["origin"]);
        bd.shape = sectionShape(b["shape"].str());
        bd.superEllipseExponent = b["superEllipseExponent"].num(2.5);
        bd.tilt = tiltJoint(b["tilt"]);
        bd.tiltWithRotor = b["tiltWithRotor"].str();
        bd.mirrorY = b.has("mirrorY") && b["mirrorY"].b;
        bd.meshFile = b["meshFile"].str();
        for (const auto& st : b["stations"].a)
            {
                BodyStation b;
                b.x = st["x"].num();
                b.halfWidth = st["halfWidth"].num();
                b.zTop = st["zTop"].num();
                b.zBottom = st["zBottom"].num();
                b.chamfer = st["chamfer"].num(0);
                bd.stations.push_back(b);
            }
        ac.bodies.push_back(bd);
    }
    for (const auto& r : j["rotors"].a) {
        Rotor ro;
        ro.id = r["id"].str();
        ro.role = rotorRole(r["role"].str());
        ro.ducted = r.has("ducted") && r["ducted"].b;
        ro.ductChord = r["ductChord"].num(0);
        ro.variablePitch = r.has("variablePitch") && r["variablePitch"].b;
        ro.coaxialWith = r["coaxialWith"].str();
        ro.mountedOn = r["mountedOn"].str();
        ro.mountedSide = static_cast<int>(r["mountedSide"].num(0));
        ro.inertiaKgM2 = r["inertiaKgM2"].num(0);  // файлы physics/tests — в метрах
        ro.hub = vec3(r["hub"]);
        ro.thrustAxisCruise = vec3(r["thrustAxisCruise"], {-1, 0, 0});
        ro.tiltPivot = vec3(r["tiltPivot"], ro.hub);
        ro.tiltAxis = vec3(r["tiltAxis"], {0, 1, 0});
        ro.tiltMinDeg = r["tiltMinDeg"].num(0);
        ro.tiltMaxDeg = r["tiltMaxDeg"].num(90);
        ro.diameter = r["diameter"].num();
        ro.blades = static_cast<int>(r["blades"].num(2));
        ro.spin = static_cast<int>(r["spin"].num(1));
        ro.pitchInch = r["pitchInch"].num(0);
        ro.motorId = r["motorId"].str();
        for (const auto& bs : r["blade"].a)
            {
                BladeStation b;
                b.rR = bs["rR"].num();
                b.chordR = bs["chordR"].num();
                b.twistDeg = bs["twistDeg"].num();
                b.airfoil = bs["airfoil"].str();
                ro.blade.push_back(b);
            }
        ac.rotors.push_back(ro);
    }
    for (const auto& m : j["motors"].a)
    {
        Motor mo;
        mo.id = m["id"].str();
        mo.kv = m["kv"].num();
        mo.r0 = m["r0"].num();
        mo.i0 = m["i0"].num();
        mo.maxCurrent = m["maxCurrent"].num();
        mo.mass = m["mass"].num();
        ac.motors.push_back(mo);
    }
    for (const auto& b : j["batteries"].a)
    {
        Battery ba;
        ba.id = b["id"].str();
        ba.nominalVoltage = b["nominalVoltage"].num();
        ba.maxVoltage = b["maxVoltage"].num();
        ba.minVoltage = b["minVoltage"].num();
        ba.energyWh = b["energyWh"].num();
        ba.internalResistance = b["internalResistance"].num();
        ac.batteries.push_back(ba);
    }
    for (const auto& m : j["masses"].a) {
        MassItem mi;
        mi.name = m["name"].str();
        mi.mass = m["mass"].num();
        mi.count = static_cast<int>(m["count"].num(1));
        mi.position = vec3(m["position"]);
        mi.group = m["group"].str();
        mi.attachedTo = m["attachedTo"].str();
        const Json& I = m["inertiaOwn"];
        if (I.t == Json::T::Arr && I.a.size() == 3) {
            Mat3 t{};
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) t[r][c] = I[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)].num();
            mi.inertiaOwn = t;
        }
        ac.masses.push_back(mi);
    }
    return ac;
}

inline std::string dataDir() {
#ifdef VTOL_DATA_DIR
    return VTOL_DATA_DIR;
#else
    return "data";
#endif
}

}  // namespace vtol::test
