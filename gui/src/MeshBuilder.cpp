#include "MeshBuilder.h"

#include <QFile>
#include <QFileInfo>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <limits>

namespace vtol::gui {

std::vector<std::array<double, 2>> nacaCoords(const std::string& name, int n) {
    std::string digits;
    for (char c : name) if (std::isdigit(static_cast<unsigned char>(c))) digits += c;
    double m = 0, p = 0, t = 0.12;
    if (digits.size() == 4) {
        m = (digits[0] - '0') / 100.0;
        p = (digits[1] - '0') / 10.0;
        t = std::stoi(digits.substr(2)) / 100.0;
    }
    auto yt = [t](double x) {
        return 5 * t * (0.2969 * std::sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x * x * x -
                        0.1036 * x * x * x * x);  // замкнутая задняя кромка
    };
    auto camber = [m, p](double x, double& yc, double& dyc) {
        if (m == 0 || p == 0) { yc = 0; dyc = 0; return; }
        if (x < p) { yc = m / (p * p) * (2 * p * x - x * x); dyc = 2 * m / (p * p) * (p - x); }
        else { yc = m / ((1 - p) * (1 - p)) * (1 - 2 * p + 2 * p * x - x * x); dyc = 2 * m / ((1 - p) * (1 - p)) * (p - x); }
    };
    std::vector<std::array<double, 2>> up, lo;
    for (int i = 0; i <= n; ++i) {
        double beta = kPi * i / n;
        double x = 0.5 * (1 - std::cos(beta));  // сгущение к кромкам
        double yc, dyc;
        camber(x, yc, dyc);
        double th = std::atan(dyc), y = yt(x);
        up.push_back({x - y * std::sin(th), yc + y * std::cos(th)});
        lo.push_back({x + y * std::sin(th), yc - y * std::cos(th)});
    }
    std::vector<std::array<double, 2>> out(up.rbegin(), up.rend());  // ЗК → носок по верху
    out.insert(out.end(), lo.begin() + 1, lo.end());                   // носок → ЗК по низу
    return out;
}

std::vector<std::array<double, 2>> airfoilCoords(const Airfoil& af, int n) {
    if (af.xy.size() >= 5) return af.xy;
    return nacaCoords(af.name, n);
}

Vec3 rotate(const Vec3& v, const Vec3& k, double a) {
    double c = std::cos(a), s = std::sin(a);
    return v * c + k.cross(v) * s + k * (k.dot(v) * (1 - c));
}

static Vec3 unit(const Vec3& v) {
    double n = v.norm();
    return n > 0 ? v * (1.0 / n) : Vec3{0, 0, 0};
}

void rotorPose(const Rotor& r, double tiltDeg, Vec3& hub, Vec3& axis) {
    Vec3 k = unit(r.tiltAxis);
    double a = deg2rad(tiltDeg);
    hub = r.tiltPivot + rotate(r.hub - r.tiltPivot, k, a);
    axis = unit(rotate(r.thrustAxisCruise, k, a));
}

void rotateMesh(FieldMesh& m, const Vec3& pivot, const Vec3& axis, double deg) {
    if (std::abs(deg) < 1e-12) return;
    const Vec3 k = unit(axis);
    const double a = deg2rad(deg);
    for (auto& p : m.points) p = pivot + rotate(p - pivot, k, a);
}

FieldMesh surfaceMesh(const LiftingSurface& s, double tiltDeg) {
    FieldMesh fm;
    fm.name = s.id;
    const size_t ns = s.sections.size();
    if (ns < 2) return fm;
    // Длина вдоль панели для eta.
    std::vector<double> sLen(ns, 0.0);
    for (size_t i = 1; i < ns; ++i)
        sLen[i] = sLen[i - 1] + (s.sections[i].leadingEdge - s.sections[i - 1].leadingEdge).norm();
    const double total = std::max(sLen.back(), 1e-9);

    auto& xc = fm.pointScalars["x/c"];
    auto& upper = fm.pointScalars["upper"];
    auto& eta = fm.pointScalars["eta"];
    size_t nPts = 0;
    for (int side = 0; side < (s.mirrorY ? 2 : 1); ++side) {
        const double sy = side == 0 ? 1.0 : -1.0;
        const size_t base = fm.points.size();
        for (size_t i = 0; i < ns; ++i) {
            const auto& sec = s.sections[i];
            Vec3 a = sec.leadingEdge, b = sec.leadingEdge;
            if (i > 0) a = s.sections[i - 1].leadingEdge;
            if (i + 1 < ns) b = s.sections[i + 1].leadingEdge;
            Vec3 span = unit(Vec3{0, b.y - a.y, b.z - a.z});
            if (span.norm() == 0) span = {0, 1, 0};
            Vec3 X{1, 0, 0}, U{0, -span.z, span.y};
            double inc = deg2rad(sec.incidenceDeg);
            Vec3 Xr = X * std::cos(inc) - U * std::sin(inc);
            Vec3 Ur = X * std::sin(inc) + U * std::cos(inc);
            auto pts = airfoilCoords(sec.airfoil);
            if (i == 0) nPts = pts.size();
            if (pts.size() != nPts) pts = nacaCoords("0012");  // разное число точек — упрощаем
            size_t le = 0;
            for (size_t j = 0; j < pts.size(); ++j) if (pts[j][0] < pts[le][0]) le = j;
            for (size_t j = 0; j < pts.size(); ++j) {
                Vec3 p = sec.leadingEdge + (Xr * pts[j][0] + Ur * pts[j][1]) * sec.chord;
                p.y *= sy;
                fm.points.push_back(p);
                xc.push_back(pts[j][0]);
                upper.push_back(j <= le ? 1.0 : 0.0);
                eta.push_back(sLen[i] / total);
            }
        }
        for (size_t i = 0; i + 1 < ns; ++i)
            for (size_t j = 0; j + 1 < nPts; ++j) {
                int a = int(base + i * nPts + j), b = a + 1;
                int c = int(base + (i + 1) * nPts + j + 1), d = c - 1;
                fm.cells.push_back({a, b, c, d});
            }
        // Торцы (концевая и, для незеркальной, корневая нервюра) — веер.
        // (для зеркальной корневой торец не нужен: консоли смыкаются)
        for (size_t end : {size_t(0), ns - 1}) {
            if (end == 0 && s.mirrorY) continue;
            int b0 = int(base + end * nPts);
            std::vector<int> cap;
            for (size_t j = 0; j + 1 < nPts; ++j) cap.push_back(b0 + int(j));
            fm.cells.push_back(cap);
        }
    }
    if (s.tilt) {  // поворотная поверхность: зеркальная половина поворачивается вокруг зеркальной оси
        // Обе консоли поворачиваются синхронно вокруг общей оси (ось обычно по y — симметрична сама себе).
        rotateMesh(fm, s.tilt->pivot, s.tilt->axis, std::clamp(tiltDeg, s.tilt->minDeg, s.tilt->maxDeg));
    }
    return fm;
}

// Контур сечения тела: точки (y, z) по кругу, начиная справа сверху, против часовой стрелки при взгляде с носа.
static std::vector<std::array<double, 2>> sectionRing(const Body& b, const BodyStation& st) {
    const double w = st.halfWidth, zt = st.zTop, zb = st.zBottom, zc = 0.5 * (zt + zb), h = 0.5 * (zt - zb);
    std::vector<std::array<double, 2>> ring;
    if (b.shape == SectionShape::Octagon) {
        double c = std::min({st.chamfer, w, std::max(0.0, h)});
        ring = {{w, zt - c}, {w - c, zt}, {-(w - c), zt}, {-w, zt - c}, {-w, zb + c}, {-(w - c), zb}, {w - c, zb}, {w, zb + c}};
        return ring;
    }
    const int n = 24;
    const double ex = b.shape == SectionShape::SuperEllipse ? std::max(0.5, b.superEllipseExponent) : 2.0;
    for (int i = 0; i < n; ++i) {
        double t = 2 * kPi * i / n, ct = std::cos(t), st2 = std::sin(t);
        double ry = w, rz = b.shape == SectionShape::Revolution ? w : h;
        double y = ry * (ct >= 0 ? 1 : -1) * std::pow(std::abs(ct), 2.0 / ex);
        double z = rz * (st2 >= 0 ? 1 : -1) * std::pow(std::abs(st2), 2.0 / ex);
        ring.push_back({y, zc + z});
    }
    return ring;
}

FieldMesh bodyMesh(const Body& b) {
    FieldMesh fm;
    fm.name = b.id;
    const int nr = b.shape == SectionShape::Octagon ? 8 : 24;
    for (int side = 0; side < (b.mirrorY ? 2 : 1); ++side) {
        const double sy = side == 0 ? 1.0 : -1.0;
        const size_t base = fm.points.size();
        for (const auto& st : b.stations)
            for (auto& q : sectionRing(b, st)) {
                Vec3 p = b.origin + Vec3{st.x, q[0], q[1]};
                p.y *= sy;  // зеркальное тело — отражение всего тела (с origin) в −y
                fm.points.push_back(p);
            }
        for (size_t i = 0; i + 1 < b.stations.size(); ++i)
            for (int j = 0; j < nr; ++j) {
                int a = int(base + i * nr + j), bb = int(base + i * nr + (j + 1) % nr);
                fm.cells.push_back({a, bb, bb + nr, a + nr});
            }
    }
    return fm;
}

FieldMesh rotorDisc(const Rotor& r, double tiltDeg) {
    FieldMesh fm;
    fm.name = "rotor:" + r.id;
    Vec3 hub, ax;
    // Наклон не выходит за пределы узла (неподвижный винт с min = max не поворачивается серией «все винты»).
    rotorPose(r, std::clamp(tiltDeg, std::min(r.tiltMinDeg, r.tiltMaxDeg), std::max(r.tiltMinDeg, r.tiltMaxDeg)), hub, ax);
    Vec3 e1 = unit(ax.cross(std::abs(ax.z) < 0.9 ? Vec3{0, 0, 1} : Vec3{0, 1, 0}));
    Vec3 e2 = ax.cross(e1);
    const int nSeg = 48, nRad = 6;
    const double R = r.diameter / 2;
    auto& rr = fm.pointScalars["r/R"];
    for (int i = 0; i <= nRad; ++i)
        for (int j = 0; j < nSeg; ++j) {
            double rad = R * (0.1 + 0.9 * i / nRad), a = 2 * kPi * j / nSeg;
            fm.points.push_back(hub + e1 * (rad * std::cos(a)) + e2 * (rad * std::sin(a)));
            rr.push_back(0.1 + 0.9 * i / nRad);
        }
    for (int i = 0; i < nRad; ++i)
        for (int j = 0; j < nSeg; ++j) {
            int a = i * nSeg + j, b = i * nSeg + (j + 1) % nSeg;
            fm.cells.push_back({a, b, b + nSeg, a + nSeg});
        }
    if (r.ducted) {  // кольцо: цилиндр радиуса 1,03 R длиной ductChord (или 0,25 D), центр — плоскость диска
        const double len = r.ductChord > 0 ? r.ductChord : 0.25 * r.diameter, Rd = 1.03 * R;
        const int b0 = int(fm.points.size());
        for (int k = 0; k < 2; ++k)
            for (int j = 0; j < nSeg; ++j) {
                double a = 2 * kPi * j / nSeg;
                fm.points.push_back(hub + ax * (len * (k - 0.5)) + e1 * (Rd * std::cos(a)) + e2 * (Rd * std::sin(a)));
                rr.push_back(1.0);
            }
        for (int j = 0; j < nSeg; ++j) {
            int a = b0 + j, b = b0 + (j + 1) % nSeg;
            fm.cells.push_back({a, b, b + nSeg, a + nSeg});
        }
    }
    return fm;
}

std::string meshNameFor(const std::string& where) {
    for (const char* pre : {"surface:", "body:"})
        if (where.rfind(pre, 0) == 0) return where.substr(std::strlen(pre));
    return where;  // "rotor:<id>" — так и называется слой диска
}

std::vector<FieldMesh> aircraftMeshes(const Aircraft& ac, const FlightCondition* fc) {
    auto rotorTilt = [&](const Rotor& r) {
        double t = r.tiltMinDeg;
        if (fc) if (auto it = fc->rotors.find(r.id); it != fc->rotors.end()) t = it->second.tiltDeg;
        return std::clamp(t, std::min(r.tiltMinDeg, r.tiltMaxDeg), std::max(r.tiltMinDeg, r.tiltMaxDeg));
    };
    auto jointAngle = [&](const TiltJoint& j) {
        double t = j.minDeg;
        if (fc) if (auto it = fc->controlsDeg.find(j.controlName); it != fc->controlsDeg.end()) t = it->second;
        return std::clamp(t, std::min(j.minDeg, j.maxDeg), std::max(j.minDeg, j.maxDeg));
    };
    std::vector<FieldMesh> out;
    for (const auto& s : ac.surfaces) out.push_back(surfaceMesh(s, s.tilt ? jointAngle(*s.tilt) : 0.0));
    for (const auto& b : ac.bodies) {
        FieldMesh m = bodyMesh(b);
        if (!b.tiltWithRotor.empty()) {
            for (const auto& r : ac.rotors)
                if (r.id == b.tiltWithRotor) rotateMesh(m, r.tiltPivot, r.tiltAxis, rotorTilt(r));
        } else if (b.tilt) {
            rotateMesh(m, b.tilt->pivot, b.tilt->axis, jointAngle(*b.tilt));
        }
        out.push_back(std::move(m));
    }
    for (const auto& r : ac.rotors) out.push_back(rotorDisc(r, rotorTilt(r)));
    return out;
}

StlMesh loadStl(const QString& path, double scale) {
    StlMesh m;
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) { m.error = QStringLiteral("Не открыть файл: ") + path; return m; }
    const QByteArray data = f.readAll();
    bool binary = false;
    quint32 n = 0;
    if (data.size() >= 84) {
        std::memcpy(&n, data.constData() + 80, 4);
        binary = qint64(84) + qint64(n) * 50 == data.size();
    }
    if (binary) {
        m.xyz.resize(size_t(n) * 9);
        const char* p = data.constData() + 84;
        for (quint32 i = 0; i < n; ++i, p += 50) std::memcpy(&m.xyz[size_t(i) * 9], p + 12, 36);
    } else {
        // ASCII: строки «vertex x y z».
        const char* p = data.constData();
        const char* end = p + data.size();
        while (p < end) {
            const char* v = static_cast<const char*>(std::memchr(p, 'v', size_t(end - p)));
            if (!v) break;
            if (end - v > 6 && std::strncmp(v, "vertex", 6) == 0) {
                char* q = const_cast<char*>(v + 6);
                for (int k = 0; k < 3; ++k) m.xyz.push_back(std::strtof(q, &q));
                p = q;
            } else p = v + 1;
        }
        m.xyz.resize(m.xyz.size() / 9 * 9);
    }
    if (m.xyz.empty()) { m.error = QStringLiteral("В файле нет треугольников: ") + QFileInfo(path).fileName(); return m; }
    float mn[3] = {std::numeric_limits<float>::max(), std::numeric_limits<float>::max(), std::numeric_limits<float>::max()};
    float mx[3] = {-mn[0], -mn[1], -mn[2]};
    for (size_t i = 0; i < m.xyz.size(); ++i) {
        mn[i % 3] = std::min(mn[i % 3], m.xyz[i]);
        mx[i % 3] = std::max(mx[i % 3], m.xyz[i]);
    }
    if (scale <= 0) {
        float ext = std::max({mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2]});
        scale = ext > 20.0f ? 0.001 : 1.0;  // больше 20 «единиц» — почти наверняка миллиметры
    }
    for (auto& v : m.xyz) v *= float(scale);
    for (int k = 0; k < 3; ++k) { m.bboxMin[k] = mn[k] * float(scale); m.bboxMax[k] = mx[k] * float(scale); }
    return m;
}

}  // namespace vtol::gui
