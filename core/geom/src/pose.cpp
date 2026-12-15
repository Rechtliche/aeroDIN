#include "vtol/geom/pose.hpp"

#include <algorithm>

namespace vtol::geom {

double jointAngleDeg(const TiltJoint& j, const FlightCondition& fc) {
    double a = 0;
    if (!j.controlName.empty())
        if (auto it = fc.controlsDeg.find(j.controlName); it != fc.controlsDeg.end()) a = it->second;
    return std::clamp(a, std::min(j.minDeg, j.maxDeg), std::max(j.minDeg, j.maxDeg));
}

Transform jointTransform(const TiltJoint& j, double angleDeg) {
    return Transform::aboutPivot(j.pivot, j.axis, deg2rad(angleDeg));
}

Transform surfacePose(const LiftingSurface& s, const FlightCondition& fc) {
    if (!s.tilt) return {};
    return jointTransform(*s.tilt, jointAngleDeg(*s.tilt, fc));
}

double rotorTiltDeg(const Rotor& r, const FlightCondition& fc) {
    double t = 0;
    if (auto it = fc.rotors.find(r.id); it != fc.rotors.end()) t = it->second.tiltDeg;
    return std::clamp(t, std::min(r.tiltMinDeg, r.tiltMaxDeg), std::max(r.tiltMinDeg, r.tiltMaxDeg));
}

Transform rotorTransform(const Rotor& r, const FlightCondition& fc) {
    return Transform::aboutPivot(r.tiltPivot, r.tiltAxis, deg2rad(rotorTiltDeg(r, fc)));
}

Transform bodyPose(const Body& b, const Aircraft& ac, const FlightCondition& fc) {
    if (!b.tiltWithRotor.empty()) {
        for (const auto& r : ac.rotors)
            if (r.id == b.tiltWithRotor) return rotorTransform(r, fc);
        return {};
    }
    if (b.tilt) return jointTransform(*b.tilt, jointAngleDeg(*b.tilt, fc));
    return {};
}

void transformLattice(VortexLattice& lat, const Transform& T, int surfaceIndex) {
    for (auto& p : lat.panels) {
        if (surfaceIndex >= 0 && p.surface != surfaceIndex) continue;
        for (auto& c : p.corners) c = T.apply(c);
        p.vortexA = T.apply(p.vortexA);
        p.vortexB = T.apply(p.vortexB);
        p.control = T.apply(p.control);
        p.normal = T.applyDir(p.normal);
    }
    for (auto& s : lat.strips) {
        if (surfaceIndex >= 0 && s.surface != surfaceIndex) continue;
        s.le = T.apply(s.le);
        s.te = T.apply(s.te);
    }
}

}  // namespace vtol::geom
