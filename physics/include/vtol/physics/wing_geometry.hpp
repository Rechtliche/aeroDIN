// vtol/physics/wing_geometry.hpp — геометрические величины несущих поверхностей и поворот узлов.
#pragma once
#include <cmath>
#include <map>
#include <string>

#include "vtol/geometry.hpp"
#include "vtol/physics/util.hpp"

namespace vtol::physics {

struct MacInfo {
    double area = 0;     // площадь (обе половины при mirrorY), м²
    double mac = 0;      // САХ, м
    double xLE = 0;      // x носка САХ, м
    double span = 0;     // размах проекции на y (обе половины), м
    int surface = -1;    // индекс поверхности
};

// Площадь и САХ поверхности (по проекции на плоскость её сечений).
inline MacInfo surfaceMac(const LiftingSurface& s) {
    MacInfo m;
    double S = 0, Sc = 0, Sx = 0, b = 0;
    for (std::size_t k = 0; k + 1 < s.sections.size(); ++k) {
        const auto &a = s.sections[k], &c = s.sections[k + 1];
        const double dy = std::hypot(c.leadingEdge.y - a.leadingEdge.y, c.leadingEdge.z - a.leadingEdge.z);
        const int n = 20;
        for (int i = 0; i < n; ++i) {
            const double t = (i + 0.5) / n;
            const double ch = a.chord + (c.chord - a.chord) * t;
            const double xl = a.leadingEdge.x + (c.leadingEdge.x - a.leadingEdge.x) * t;
            const double ds = dy / n;
            S += ch * ds; Sc += ch * ch * ds; Sx += ch * xl * ds;
        }
        b += std::abs(c.leadingEdge.y - a.leadingEdge.y);
    }
    const double f = s.mirrorY ? 2.0 : 1.0;
    m.area = f * S;
    m.mac = S > 0 ? Sc / S : 0;
    m.xLE = S > 0 ? Sx / S : 0;
    m.span = f * b;
    return m;
}

// Главное крыло: роль Wing (наибольшая площадь), иначе наибольшая поверхность.
inline MacInfo meanAerodynamicChord(const Aircraft& ac) {
    MacInfo best;
    bool bestIsWing = false;
    for (std::size_t i = 0; i < ac.surfaces.size(); ++i) {
        MacInfo m = surfaceMac(ac.surfaces[i]);
        m.surface = static_cast<int>(i);
        const bool isWing = ac.surfaces[i].role == SurfaceRole::Wing;
        if (best.surface < 0 || (isWing && !bestIsWing) || (isWing == bestIsWing && m.area > best.area)) {
            best = m;
            bestIsWing = isWing;
        }
    }
    return best;
}

// Копия аппарата с поверхностями, повёрнутыми на углы поворотных узлов (tilt-wing и т. п.).
inline Aircraft applySurfaceTilts(const Aircraft& ac, const std::map<std::string, double>& controlsDeg) {
    Aircraft out = ac;
    for (auto& s : out.surfaces) {
        if (!s.tilt) continue;
        auto it = controlsDeg.find(s.tilt->controlName);
        const double deg = clampd(it == controlsDeg.end() ? 0.0 : it->second, s.tilt->minDeg, s.tilt->maxDeg);
        if (deg == 0) continue;
        const Vec3 k = s.tilt->axis.normalized();
        const double a = deg2rad(deg);
        for (auto& sec : s.sections) {
            sec.leadingEdge = s.tilt->pivot + rotate(sec.leadingEdge - s.tilt->pivot, k, a);
            // поворот вокруг оси вдоль размаха меняет установку (+ вокруг +y — носок вверх)
            sec.incidenceDeg += deg * k.y;
        }
        s.tilt.reset();
    }
    return out;
}

}  // namespace vtol::physics
