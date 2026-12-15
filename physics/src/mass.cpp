// Массы, центровка и моменты инерции для любого набора масс (vtol/mass.hpp).
//
// Поворот масс:
//   attachedTo = "rotor:<id ротора>" (или просто id)  — поворот на RotorState::tiltDeg вокруг оси наклона ротора;
//   attachedTo = "surface:<id поверхности>"          — поворот вместе с поворотной поверхностью (TiltJoint),
//                                                     угол из controlsDeg[TiltJoint::controlName];
//   attachedTo = "gear:px,py,pz:ax,ay,az"            — шасси: масса хранится в убранном положении,
//                                                     поворот на controlsDeg["gear"] (выпуск, градусы);
//   attachedTo = "joint:<имя>:px,py,pz:ax,ay,az"     — любой другой шарнир, угол controlsDeg[<имя>].
// Собственный тензор массы (inertiaOwn) поворачивается вместе с ней: I' = R I Rᵀ.
#include <cmath>
#include <sstream>

#include "vtol/mass.hpp"
#include "vtol/physics/util.hpp"
#include "vtol/physics/wing_geometry.hpp"

namespace vtol::physics {

namespace {

bool parseVec(const std::string& s, Vec3& v) {
    std::istringstream is(s);
    char c1 = 0, c2 = 0;
    if (!(is >> v.x >> c1 >> v.y >> c2 >> v.z)) return false;
    return c1 == ',' && c2 == ',';
}

std::vector<std::string> split(const std::string& s, char d) {
    std::vector<std::string> out;
    std::string cur;
    for (char c : s) {
        if (c == d) { out.push_back(cur); cur.clear(); } else cur.push_back(c);
    }
    out.push_back(cur);
    return out;
}

// Шарнир для массы: точка, ось, угол (рад). false — масса неподвижна.
bool jointFor(const Aircraft& ac, const FlightCondition& fc, const std::string& att, Vec3& pivot, Vec3& axis,
              double& angle) {
    if (att.empty()) return false;
    auto ctl = [&](const std::string& name) {
        auto it = fc.controlsDeg.find(name);
        return it == fc.controlsDeg.end() ? 0.0 : it->second;
    };
    const auto parts = split(att, ':');
    if (parts[0] == "gear" && parts.size() == 3) {
        if (!parseVec(parts[1], pivot) || !parseVec(parts[2], axis)) return false;
        angle = deg2rad(ctl("gear"));
        return true;
    }
    if (parts[0] == "joint" && parts.size() == 4) {
        if (!parseVec(parts[2], pivot) || !parseVec(parts[3], axis)) return false;
        angle = deg2rad(ctl(parts[1]));
        return true;
    }
    if (parts[0] == "surface" && parts.size() == 2) {
        for (const auto& s : ac.surfaces)
            if (s.id == parts[1] && s.tilt) {
                pivot = s.tilt->pivot;
                axis = s.tilt->axis;
                angle = deg2rad(clampd(ctl(s.tilt->controlName), s.tilt->minDeg, s.tilt->maxDeg));
                return true;
            }
        return false;
    }
    const std::string rid = parts[0] == "rotor" && parts.size() == 2 ? parts[1] : att;
    for (const auto& r : ac.rotors)
        if (r.id == rid) {
            pivot = r.tiltPivot;
            axis = r.tiltAxis;
            auto it = fc.rotors.find(r.id);
            // то же правило, что geom::rotorTiltDeg ядра: нет состояния — 0°, затем ограничение ходом
            const double t = it == fc.rotors.end() ? 0.0 : it->second.tiltDeg;
            angle = deg2rad(clampd(t, std::min(r.tiltMinDeg, r.tiltMaxDeg), std::max(r.tiltMinDeg, r.tiltMaxDeg)));
            return true;
        }
    return false;
}

Mat3 mul(const Mat3& A, const Mat3& B) {
    Mat3 C{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) C[i][j] += A[i][k] * B[k][j];
    return C;
}
Mat3 transpose(const Mat3& A) {
    Mat3 T{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) T[i][j] = A[j][i];
    return T;
}

}  // namespace

}  // namespace vtol::physics

namespace vtol::physics {

MassProperties computeMassProperties(const Aircraft& ac, const FlightCondition& fc) {
    MassProperties mp;
    struct P { double m; Vec3 r; std::optional<Mat3> I; };
    std::vector<P> pts;
    for (const MassItem& it : ac.masses) {
        const double m = it.mass * std::max(0, it.count);  // count = 0 — штуки нет (как в core)
        if (m <= 0) continue;
        Vec3 r = it.position;
        std::optional<Mat3> I;
        if (it.inertiaOwn) {
            I = *it.inertiaOwn;
            for (auto& row : *I)
                for (auto& v : row) v *= std::max(0, it.count);
        }
        Vec3 pivot, axis;
        double ang = 0;
        if (jointFor(ac, fc, it.attachedTo, pivot, axis, ang) && ang != 0) {
            const Vec3 k = axis.normalized();
            r = pivot + rotate(r - pivot, k, ang);
            if (I) {
                const Mat3 R = rotationMatrix(k, ang);
                I = mul(mul(R, *I), transpose(R));
            }
        }
        pts.push_back({m, r, I});
        mp.massByGroup[it.group.empty() ? "other" : it.group] += m;
    }
    for (const auto& p : pts) { mp.mass += p.m; mp.cg += p.r * p.m; }
    if (mp.mass <= 0) return mp;
    mp.cg = mp.cg / mp.mass;
    Mat3 J{};
    for (const auto& p : pts) {
        const Vec3 d = p.r - mp.cg;
        const double dd = d.dot(d);
        const double c[3] = {d.x, d.y, d.z};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) J[i][j] += p.m * ((i == j ? dd : 0.0) - c[i] * c[j]);
        if (p.I)
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) J[i][j] += (*p.I)[i][j];
    }
    mp.inertia = J;
    const MacInfo mac = meanAerodynamicChord(ac);
    if (mac.mac > 0) mp.cgPercentMac = 100.0 * (mp.cg.x - mac.xLE) / mac.mac;
    return mp;
}

}  // namespace vtol::physics
