#include "vtol/geom/rotor.hpp"

#include <algorithm>
#include <cmath>

#include "vtol/geom/airfoil.hpp"
#include "vtol/geom/spline.hpp"

namespace vtol::geom {

Vec3 RotorPose::diskPoint(double r, double psi) const {
    return hub + inPlaneRef * (r * std::cos(psi)) + inPlane90 * (r * std::sin(psi));
}

RotorPose rotorPose(const Rotor& r, double tiltDeg) {
    RotorPose p;
    p.tiltDeg = tiltDeg;
    Transform T = Transform::aboutPivot(r.tiltPivot, r.tiltAxis, deg2rad(tiltDeg));
    p.hub = T.apply(r.hub);
    p.thrustAxis = T.applyDir(r.thrustAxisCruise).normalized();
    // Опорное направление в плоскости диска: ось z тела (в крейсере), повёрнутая вместе с ротором;
    // при тяге вдоль z берём x.
    Vec3 ref0 = std::fabs(r.thrustAxisCruise.normalized().z) < 0.9 ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
    Vec3 t0 = r.thrustAxisCruise.normalized();
    ref0 = (ref0 - t0 * ref0.dot(t0)).normalized();
    p.inPlaneRef = T.applyDir(ref0).normalized();
    // Контракт: spin = +1 — против часовой, если смотреть сзади по направлению тяги
    // (взгляд вдоль +t). Вектор угловой скорости тогда направлен на наблюдателя: ω = −t.
    Vec3 omegaDir = p.thrustAxis * (r.spin >= 0 ? -1.0 : 1.0);
    p.inPlane90 = cross(omegaDir, p.inPlaneRef).normalized();
    return p;
}

std::vector<BladeStation> bladeStations(const Rotor& r, int n) {
    if (!r.blade.empty()) return r.blade;
    // ДОПУЩЕНИЕ: реальная геометрия Hobbywing VSC 22.1x7.4 неизвестна. Хорда — типичная для
    // карбоновых винтов мультикоптеров 22" (максимум ~0.16R ≈ 45 мм около r/R 0.35, сужение
    // к концу), сплошность ≈ 0.07 при 2 лопастях. Заменить данными замера/производителя, когда будут.
    const std::vector<double> rr{0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95, 1.00};
    const std::vector<double> cR{0.120, 0.150, 0.160, 0.155, 0.145, 0.130, 0.115, 0.095, 0.070, 0.045};
    CubicSpline chord(rr, cR);
    const double R = 0.5 * r.diameter;
    const double P = r.pitchInch * 0.0254;
    std::vector<BladeStation> st;
    n = std::max(n, 3);
    for (int i = 0; i < n; ++i) {
        // сгущение к концу (там основная тяга и концевые потери)
        double t = double(i) / (n - 1);
        double x = 0.15 + 0.85 * std::sin(0.5 * kPi * t);
        BladeStation b;
        b.rR = x;
        b.chordR = std::max(0.01, chord(x));
        b.twistDeg = R > 0 ? rad2deg(std::atan(P / (2 * kPi * x * R))) : 0;
        b.airfoil = "NACA 4412";
        st.push_back(b);
    }
    return st;
}

double solidity(const Rotor& r, const std::vector<BladeStation>& st) {
    if (st.size() < 2) return 0;
    double R = 0.5 * r.diameter, I = 0;
    for (size_t i = 0; i + 1 < st.size(); ++i)
        I += 0.5 * (st[i].chordR + st[i + 1].chordR) * R * (st[i + 1].rR - st[i].rR) * R;
    return r.blades * I / (kPi * R * R);
}

SurfaceMesh buildRotorDisk(const Rotor& r, double tiltDeg, int nr, int na) {
    SurfaceMesh m;
    m.groupNames = {"rotor:" + r.id};
    RotorPose p = rotorPose(r, tiltDeg);
    double R = 0.5 * r.diameter;
    std::vector<std::vector<int>> rings;
    for (int i = 0; i <= nr; ++i) {
        double rad = R * (0.15 + 0.85 * double(i) / nr);
        std::vector<int> ring;
        for (int j = 0; j < na; ++j) ring.push_back(m.addNode(p.diskPoint(rad, 2 * kPi * j / na)));
        rings.push_back(ring);
    }
    for (int i = 0; i < nr; ++i)
        for (int j = 0; j < na; ++j) {
            int j1 = (j + 1) % na;
            m.addQuad(rings[size_t(i)][size_t(j)], rings[size_t(i + 1)][size_t(j)], rings[size_t(i + 1)][size_t(j1)],
                      rings[size_t(i)][size_t(j1)]);
        }
    // нормаль граней — по тяге
    if (!m.faces.empty() && m.faceNormal(0).dot(p.thrustAxis) < 0)
        for (auto& f : m.faces) std::reverse(f.n.begin(), f.n.begin() + 4);
    return m;
}

SurfaceMesh buildBladeSkin(const Rotor& r, double tiltDeg, double azimuthDeg, int nChordPts) {
    SurfaceMesh m;
    m.groupNames = {"blade:" + r.id};
    RotorPose p = rotorPose(r, tiltDeg);
    auto st = bladeStations(r);
    double R = 0.5 * r.diameter;
    AirfoilShape af = AirfoilShape::naca4("4412", 2 * nChordPts);
    int npts = int(af.points().size());
    for (int b = 0; b < std::max(1, r.blades); ++b) {
        double psi = deg2rad(azimuthDeg) + 2 * kPi * b / std::max(1, r.blades);
        Vec3 radial = (p.inPlaneRef * std::cos(psi) + p.inPlane90 * std::sin(psi)).normalized();
        Vec3 tangential = cross(p.thrustAxis * (r.spin >= 0 ? -1.0 : 1.0), radial).normalized();  // по вращению
        std::vector<std::vector<int>> rings;
        for (const auto& s : st) {
            double c = s.chordR * R, th = deg2rad(s.twistDeg);
            // Хорда: носок по направлению вращения, задняя кромка назад и по тяге... лопасть
            // при положительном угле установки отбрасывает воздух против тяги.
            Vec3 chordDir = (tangential * -std::cos(th) - p.thrustAxis * std::sin(th)).normalized();
            Vec3 upDir = (p.thrustAxis * std::cos(th) - tangential * std::sin(th)).normalized();
            Vec3 le = p.hub + radial * (s.rR * R) - chordDir * (0.25 * c);  // ось лопасти на 1/4 хорды
            std::vector<int> ring;
            for (const auto& q : af.points()) ring.push_back(m.addNode(le + chordDir * (q.x * c) + upDir * (q.y * c)));
            rings.push_back(ring);
        }
        for (size_t j = 0; j + 1 < rings.size(); ++j)
            for (int k = 0; k + 1 < npts; ++k)
                m.addQuad(rings[j][size_t(k)], rings[j][size_t(k + 1)], rings[j + 1][size_t(k + 1)],
                          rings[j + 1][size_t(k)]);
    }
    return m;
}

}  // namespace vtol::geom
