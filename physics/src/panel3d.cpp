// 3D-панельный метод для тел: постоянные источники на четырёхугольниках (Хесс–Смит), сетка из сечений проекта.
#include "vtol/physics/panel3d.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/wing_geometry.hpp"
#include "vtol/physics/util.hpp"
#include "vtol/physics/vlm.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {

// Точка контура сечения: смещение (y, z) от оси сечения по углу φ (φ = 0 — вправо, +y; φ = π/2 — вверх).
void sectionOffset(const Body& b, double a, double c, double ch, double phi, double& y, double& z) {
    const double cs = std::cos(phi), sn = std::sin(phi);
    switch (b.shape) {
        case SectionShape::Revolution: y = a * cs; z = a * sn; return;
        case SectionShape::Ellipse: y = a * cs; z = c * sn; return;
        case SectionShape::SuperEllipse: {
            const double e = 2 / std::max(1.0, b.superEllipseExponent);
            y = a * (cs < 0 ? -1 : 1) * std::pow(std::abs(cs), e);
            z = c * (sn < 0 ? -1 : 1) * std::pow(std::abs(sn), e);
            return;
        }
        case SectionShape::Octagon:
        default: {
            // прямоугольник |y| ≤ a, |z| ≤ c со скосами 45°: |y| + |z| ≤ a + c − ch (луч из центра)
            const double k = std::min(ch, std::min(a, c));
            double r = 1e300;
            if (std::abs(cs) > 1e-12) r = std::min(r, a / std::abs(cs));
            if (std::abs(sn) > 1e-12) r = std::min(r, c / std::abs(sn));
            r = std::min(r, (a + c - k) / (std::abs(cs) + std::abs(sn)));
            y = r * cs; z = r * sn;
            return;
        }
    }
}

double interpStations(const std::vector<BodyStation>& st, double x, double BodyStation::*f) {
    if (x <= st.front().x) return st.front().*f;
    for (std::size_t i = 1; i < st.size(); ++i)
        if (x <= st[i].x) {
            const double t = st[i].x > st[i - 1].x ? (x - st[i - 1].x) / (st[i].x - st[i - 1].x) : 1.0;
            return st[i - 1].*f + t * (st[i].*f - st[i - 1].*f);
        }
    return st.back().*f;
}

// скорость от единичного источника на четырёхугольнике (билинейная параметризация) в точке P
void sourceVelocity(const Vec3& v0, const Vec3& v1, const Vec3& v2, const Vec3& v3, const Vec3& P, int depth, Vec3& acc) {
    const Vec3 c = (v0 + v1 + v2 + v3) * 0.25;
    const Vec3 d = P - c;
    const double r2 = d.dot(d);
    const double diag2 = std::max((v2 - v0).dot(v2 - v0), (v3 - v1).dot(v3 - v1));
    if (r2 > 9 * diag2 || depth >= 7) {
        const double A = 0.5 * (v2 - v0).cross(v3 - v1).norm();
        if (r2 > 1e-30) acc += d * (A / (4 * kPi * r2 * std::sqrt(r2)));
        return;
    }
    const Vec3 m01 = (v0 + v1) * 0.5, m12 = (v1 + v2) * 0.5, m23 = (v2 + v3) * 0.5, m30 = (v3 + v0) * 0.5;
    sourceVelocity(v0, m01, c, m30, P, depth + 1, acc);
    sourceVelocity(m01, v1, m12, c, P, depth + 1, acc);
    sourceVelocity(c, m12, v2, m23, P, depth + 1, acc);
    sourceVelocity(m30, c, m23, v3, P, depth + 1, acc);
}

// Собственная скорость единичного источника плоской панели в её центре, касательная составляющая
// (Хесс–Смит, точная для плоского многоугольника): (1/4π) Σ m_k ln((r_k + r_{k+1} + d_k)/(r_k + r_{k+1} − d_k)),
// m_k — внешняя нормаль ребра в плоскости панели. У треугольников и трапеций она не равна нулю.
Vec3 selfTangential(const Vec3* v, const Vec3& c, const Vec3& n) {
    Vec3 acc;
    for (int k = 0; k < 4; ++k) {
        const Vec3& a = v[k];
        const Vec3& b = v[(k + 1) % 4];
        const double d = (b - a).norm();
        if (d < 1e-14) continue;
        const double ra = (a - c).norm(), rb = (b - c).norm();
        const double den = ra + rb - d;
        if (den <= 1e-300) continue;
        const Vec3 m = (b - a).cross(n).normalized();
        acc += m * (std::log((ra + rb + d) / den) / (4 * kPi));
    }
    return acc;
}

// Четырёхугольник в сетку: совпавшие узлы — треугольник (повтор последнего), вырожденный — пропуск,
// нормаль — от точки ref наружу. Возвращает false, если панель не добавлена.
bool addQuadTo(BodyPanelMesh& m, std::array<int, 4> q, const Vec3& ref) {
    std::array<int, 4> u{};
    int nu = 0;
    for (int k : q) {
        bool dup = false;
        for (int t = 0; t < nu; ++t)
            if ((m.points[std::size_t(k)] - m.points[std::size_t(u[std::size_t(t)])]).norm() < 1e-12) dup = true;
        if (!dup) u[std::size_t(nu++)] = k;
    }
    if (nu < 3) return false;
    if (nu == 3) u[3] = u[2];
    q = u;
    const Vec3 &A = m.points[std::size_t(q[0])], &B = m.points[std::size_t(q[1])], &C = m.points[std::size_t(q[2])],
               &D = m.points[std::size_t(q[3])];
    const Vec3 cr = (C - A).cross(D - B);
    const double area = 0.5 * cr.norm();
    const double scale = (C - A).dot(C - A) + (D - B).dot(D - B);
    if (area <= 1e-9 * scale || area < 1e-14) return false;   // вырожденная (точка носка)
    const Vec3 cen = q[2] == q[3] ? (A + B + C) / 3.0 : (A + B + C + D) * 0.25;
    if (cr.dot(cen - ref) < 0) {   // нормаль наружу
        if (q[2] == q[3]) q = {q[0], q[2], q[1], q[1]};
        else std::reverse(q.begin(), q.end());
    }
    m.quads.push_back(q);
    return true;
}

struct Panel {
    Vec3 v[4];
    Vec3 c, n;
    double area = 0;
    int body = 0;
    bool thin = false;
};

}  // namespace

void quadGeometry(const BodyPanelMesh& m, std::size_t q, Vec3& center, Vec3& normal, double& area) {
    const auto& k = m.quads[q];
    const Vec3 &a = m.points[std::size_t(k[0])], &b = m.points[std::size_t(k[1])], &c = m.points[std::size_t(k[2])],
               &d = m.points[std::size_t(k[3])];
    const Vec3 cr = (c - a).cross(d - b);
    area = 0.5 * cr.norm();
    normal = cr.normalized();
    center = (a + b + c + d) * 0.25;
    if (k[2] == k[3]) center = (a + b + c) / 3.0;  // треугольник
}

std::vector<BodyPanelMesh> bodyPanelMeshes(const Aircraft& ac, const FlightCondition& fc, const BodyMeshOptions& o) {
    std::vector<BodyPanelMesh> out;
    const int na = std::max(6, o.nAround);
    double lmax = 0;
    for (const auto& b : ac.bodies)
        if (b.stations.size() >= 2) lmax = std::max(lmax, b.stations.back().x - b.stations.front().x);
    if (lmax <= 0) return out;
    const auto joints = jointAngles(ac, fc);
    for (const Body& b : ac.bodies) {
        if (b.stations.size() < 2) continue;
        std::vector<BodyStation> st = b.stations;
        std::stable_sort(st.begin(), st.end(), [](const BodyStation& p, const BodyStation& q) { return p.x < q.x; });
        const double x0 = st.front().x, x1 = st.back().x;
        if (x1 - x0 <= 1e-9) continue;
        const int nx = std::max(6, static_cast<int>(std::lround(o.nAxial * (x1 - x0) / lmax)));
        // поворот (как в VLM): поворотный узел или гондола с ротором
        Vec3 pivot, axis{0, 1, 0};
        double ang = 0;
        if (b.tilt) {
            pivot = b.tilt->pivot; axis = b.tilt->axis;
            auto it = joints.find(b.tilt->controlName);
            ang = deg2rad(clampd(it == joints.end() ? 0.0 : it->second, b.tilt->minDeg, b.tilt->maxDeg));
        } else if (!b.tiltWithRotor.empty()) {
            for (const auto& r : ac.rotors)
                if (r.id == b.tiltWithRotor) {
                    pivot = r.tiltPivot; axis = r.tiltAxis;
                    auto it = joints.find("rotor:" + r.id);
                    ang = deg2rad(it == joints.end() ? 0.0 : it->second);
                }
        }
        for (int side = 1; side >= (b.mirrorY ? -1 : 1); side -= 2) {
            BodyPanelMesh m;
            m.id = b.id + (b.mirrorY ? (side > 0 ? "_r" : "_l") : "");
            auto place = [&](Vec3 p) {
                p = b.origin + p;
                if (ang != 0) p = pivot + rotate(p - pivot, axis.normalized(), ang);
                if (side < 0) p.y = -p.y;
                return p;
            };
            std::vector<Vec3> axisPts;
            std::vector<double> rmax;
            for (int i = 0; i <= nx; ++i) {
                const double x = x0 + (x1 - x0) * 0.5 * (1 - std::cos(kPi * i / nx));   // сгущение к торцам
                const double a = std::max(0.0, interpStations(st, x, &BodyStation::halfWidth));
                const double zt = interpStations(st, x, &BodyStation::zTop), zb = interpStations(st, x, &BodyStation::zBottom);
                const double ch = std::max(0.0, interpStations(st, x, &BodyStation::chamfer));
                const double zc = 0.5 * (zt + zb), c = std::max(0.0, 0.5 * (zt - zb));
                axisPts.push_back(place({x, 0, zc}));
                rmax.push_back(std::max(a, b.shape == SectionShape::Revolution ? a : c));
                for (int k = 0; k < na; ++k) {
                    double y, z;
                    sectionOffset(b, a, c, ch, 2 * kPi * k / na, y, z);
                    m.points.push_back(place({x, y, zc + z}));
                }
            }
            Vec3 mean;
            for (const auto& p : axisPts) mean += p;
            mean = mean / double(axisPts.size());
            auto addQuad = [&](std::array<int, 4> q, const Vec3& ref) { addQuadTo(m, q, ref); };
            // сечение-точка (нос, корма): все узлы кольца — один узел, чтобы треугольники веера были соседями (градиент μ)
            auto id = [&](int i, int k) { return rmax[std::size_t(i)] <= 1e-12 ? i * na : i * na + k; };
            for (int i = 0; i < nx; ++i)
                for (int k = 0; k < na; ++k) {
                    const int k1 = (k + 1) % na;
                    addQuad({id(i, k), id(i, k1), id(i + 1, k1), id(i + 1, k)}, (axisPts[std::size_t(i)] + axisPts[std::size_t(i + 1)]) * 0.5);
                }
            // крышки торцов
            for (int e = 0; e < 2; ++e) {
                const int i = e == 0 ? 0 : nx;
                if (rmax[std::size_t(i)] <= 1e-9) continue;
                const int ci = static_cast<int>(m.points.size());
                m.points.push_back(axisPts[std::size_t(i)]);
                for (int k = 0; k < na; ++k) addQuad({ci, i * na + k, i * na + (k + 1) % na, i * na + (k + 1) % na}, mean);
            }
            out.push_back(std::move(m));
        }
    }
    return out;
}

Panel3DResult solveSourcePanels(const std::vector<BodyPanelMesh>& meshes, const Vec3& vInfIn) {
    Panel3DResult r;
    std::vector<Panel> P;
    for (std::size_t b = 0; b < meshes.size(); ++b)
        for (std::size_t q = 0; q < meshes[b].quads.size(); ++q) {
            Panel p;
            for (int k = 0; k < 4; ++k) p.v[k] = meshes[b].points[std::size_t(meshes[b].quads[q][std::size_t(k)])];
            quadGeometry(meshes[b], q, p.c, p.n, p.area);
            p.body = static_cast<int>(b);
            p.thin = meshes[b].thin;
            P.push_back(p);
        }
    const std::size_t n = P.size();
    if (n == 0) return r;
    const Vec3 vInf = vInfIn.normalized();
    Matrix A(n, n);
    std::vector<double> rhs(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) { A(i, j) = 0.5; continue; }
            Vec3 v;
            sourceVelocity(P[j].v[0], P[j].v[1], P[j].v[2], P[j].v[3], P[i].c, 0, v);
            A(i, j) = v.dot(P[i].n);
        }
        rhs[i] = -vInf.dot(P[i].n);
    }
    LU lu(std::move(A));
    r.sigma = lu.solve(rhs);
    r.velocity.resize(n);
    r.cp.resize(n);
    r.body.resize(n);
    r.panelForce.assign(n, Vec3{});
    double sumS = 0, sumAbs = 0, sumA = 0;
    Vec3 F;
    for (std::size_t i = 0; i < n; ++i) {
        Vec3 V = vInf + selfTangential(P[i].v, P[i].c, P[i].n) * r.sigma[i];
        for (std::size_t j = 0; j < n; ++j) {
            if (j == i) continue;
            Vec3 v;
            sourceVelocity(P[j].v[0], P[j].v[1], P[j].v[2], P[j].v[3], P[i].c, 0, v);
            V += v * r.sigma[j];
        }
        V = V - P[i].n * V.dot(P[i].n);   // остаток нормальной составляющей (собственная σ/2 его гасит)
        r.velocity[i] = V;
        r.cp[i] = 1 - V.dot(V);
        r.body[i] = P[i].body;
        sumS += r.sigma[i] * P[i].area;
        sumAbs += std::abs(r.sigma[i]) * P[i].area;
        sumA += P[i].area;
        F -= P[i].n * (r.cp[i] * P[i].area);
    }
    r.sourceSum = sumAbs > 0 ? sumS / sumAbs : 0;
    r.forceCoef = sumA > 0 ? F / sumA : Vec3{};
    return r;
}

// ---------------------------------------------------------------------------------------------
// Несущие поверхности: сетка по сечениям, след; метод Дирихле.

namespace {

struct WingStation {
    Vec3 le;
    double chord = 0, incDeg = 0;
    std::vector<Pt2> xy;   // контур Selig (верх ЗК → носок → низ ЗК), ЗК замкнута
};

std::vector<Pt2> closedContour(const Airfoil& af, int n) {
    std::vector<Pt2> p = airfoilCoordinates(af, n);
    const Pt2 te{0.5 * (p.front().x + p.back().x), 0.5 * (p.front().y + p.back().y)};
    p.front() = te;
    p.back() = te;
    return p;
}

// потенциал единичного источника: S(P) = −(1/4π) ∫ dA / |P − Q|
void sourcePotential(const Vec3& v0, const Vec3& v1, const Vec3& v2, const Vec3& v3, const Vec3& P, int depth, double& acc) {
    const Vec3 c = (v0 + v1 + v2 + v3) * 0.25;
    const Vec3 d = P - c;
    const double r2 = d.dot(d);
    const double diag2 = std::max((v2 - v0).dot(v2 - v0), (v3 - v1).dot(v3 - v1));
    if (r2 > 9 * diag2 || depth >= 7) {
        const double A = 0.5 * (v2 - v0).cross(v3 - v1).norm();
        if (r2 > 1e-30) acc -= A / (4 * kPi * std::sqrt(r2));
        return;
    }
    const Vec3 m01 = (v0 + v1) * 0.5, m12 = (v1 + v2) * 0.5, m23 = (v2 + v3) * 0.5, m30 = (v3 + v0) * 0.5;
    sourcePotential(v0, m01, c, m30, P, depth + 1, acc);
    sourcePotential(m01, v1, m12, c, P, depth + 1, acc);
    sourcePotential(c, m12, v2, m23, P, depth + 1, acc);
    sourcePotential(m30, c, m23, v3, P, depth + 1, acc);
}

// собственный потенциал источника в центре плоской панели: −(1/4π) Σ h_k ln((r_a + r_b + d)/(r_a + r_b − d))
double selfSourcePotential(const Vec3* v, const Vec3& c, const Vec3& n) {
    double acc = 0;
    for (int k = 0; k < 4; ++k) {
        const Vec3& a = v[k];
        const Vec3& b = v[(k + 1) % 4];
        const double d = (b - a).norm();
        if (d < 1e-14) continue;
        const double ra = (a - c).norm(), rb = (b - c).norm();
        const double den = ra + rb - d;
        if (den <= 1e-300) continue;
        const Vec3 m = (b - a).cross(n).normalized();
        acc += (a - c).dot(m) * std::log((ra + rb + d) / den);
    }
    return -acc / (4 * kPi);
}

// потенциал единичного диполя: Ω/(4π), Ω — телесный угол панели, > 0 со стороны нормали (ван Устером–Страккее)
double triSolid(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& P) {
    const Vec3 R1 = a - P, R2 = b - P, R3 = c - P;
    const double r1 = R1.norm(), r2 = R2.norm(), r3 = R3.norm();
    const double num = R1.dot(R2.cross(R3));
    const double den = r1 * r2 * r3 + R1.dot(R2) * r3 + R1.dot(R3) * r2 + R2.dot(R3) * r1;
    if (std::abs(num) < 1e-300 && std::abs(den) < 1e-300) return 0;
    return -2 * std::atan2(num, den);
}
double doubletPotential(const Vec3& v0, const Vec3& v1, const Vec3& v2, const Vec3& v3, const Vec3& P) {
    return (triSolid(v0, v1, v2, P) + triSolid(v0, v2, v3, P)) / (4 * kPi);
}

// луч P + t·d (t > 0) и треугольник: t пересечения или −1 (Мёллер–Трумбор)
double rayTri(const Vec3& P, const Vec3& d, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 e1 = b - a, e2 = c - a, h = d.cross(e2);
    const double det = e1.dot(h);
    if (std::abs(det) < 1e-300) return -1;
    const Vec3 s = P - a;
    const double u = s.dot(h) / det;
    if (u < 0 || u > 1) return -1;
    const Vec3 q = s.cross(e1);
    const double v = d.dot(q) / det;
    if (v < 0 || u + v > 1) return -1;
    const double t = e2.dot(q) / det;
    return t > 0 ? t : -1;
}

// точка внутри замкнутой сетки: Σ телесных углов панелей = −4π изнутри (нормали наружу), 0 снаружи
bool insideMesh(const BodyPanelMesh& m, const Vec3& P) {
    double s = 0;
    for (const auto& q : m.quads)
        s += doubletPotential(m.points[std::size_t(q[0])], m.points[std::size_t(q[1])], m.points[std::size_t(q[2])],
                              m.points[std::size_t(q[3])], P);
    return s < -0.5;
}

}  // namespace

std::vector<BodyPanelMesh> surfacePanelMeshes(const Aircraft& acIn, const FlightCondition& fc, const WingMeshOptions& o,
                                              const std::vector<BodyPanelMesh>* bodies) {
    std::vector<BodyPanelMesh> out;
    const Aircraft ac = applySurfaceTilts(acIn, fc.controlsDeg);
    const int nc = std::max(4, o.nChord);
    for (const LiftingSurface& S : ac.surfaces) {
        if (S.sections.size() < 2) continue;
        double L = 0;
        for (std::size_t k = 1; k < S.sections.size(); ++k) L += (S.sections[k].leadingEdge - S.sections[k - 1].leadingEdge).norm();
        if (L <= 1e-9) continue;
        // половины сшиваются через плоскость симметрии, если корень у неё (V-оперение: зазор 9 мм). Иначе толстые
        // корневые сечения двух наклонных половин пересекаются, а пересечение тел для метода Дирихле некорректно.
        const double yRoot = std::abs(S.sections.front().leadingEdge.y);
        // корень внутри тела (крыло сквозь фюзеляж): половины не сшиваются, а обрезаются по поверхности тела
        auto insideBody = [&](const Vec3& p) -> int {
            if (!bodies) return -1;
            for (std::size_t bi = 0; bi < bodies->size(); ++bi) {
                const auto& bm = (*bodies)[bi];
                Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (const auto& q : bm.points) {
                    lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                    hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
                }
                if (p.x < lo.x || p.y < lo.y || p.z < lo.z || p.x > hi.x || p.y > hi.y || p.z > hi.z) continue;
                if (insideMesh(bm, p)) return static_cast<int>(bi);
            }
            return -1;
        };
        const bool thinS = std::find(o.thin.begin(), o.thin.end(), S.id) != o.thin.end();
        const WingSection& r0 = S.sections.front();
        const bool rootInBody = !thinS && insideBody(r0.leadingEdge + Vec3{0.5 * r0.chord, 0, 0}) >= 0;
        const bool joined = S.mirrorY && !rootInBody && yRoot < std::max(1e-4 * L, 0.25 * S.sections.front().chord);
        // зазор у корня закрывается: корень переносится на плоскость симметрии (у V-оперения на 9 мм). Перемычка через
        // зазор с наклонными сечениями сама себя пересекает (толщина профиля больше зазора) — проверено, CL +70 %.
        std::vector<WingSection> secsS = S.sections;
        if (joined) secsS.front().leadingEdge.y = 0;
        // половины: список сечений слева направо (по ходу +y у правой половины)
        std::vector<std::pair<std::string, std::vector<WingSection>>> halves;
        auto mirrored = [](std::vector<WingSection> v) {
            for (auto& s : v) s.leadingEdge.y = -s.leadingEdge.y;
            std::reverse(v.begin(), v.end());
            return v;
        };
        if (joined) {
            std::vector<WingSection> v = mirrored(secsS);
            v.insert(v.end(), secsS.begin() + 1, secsS.end());
            halves.push_back({S.id, v});
        } else {
            halves.push_back({S.id + (S.mirrorY ? "_r" : ""), S.sections});
            if (S.mirrorY) halves.push_back({S.id + "_l", mirrored(S.sections)});
        }
        for (const auto& [mid, secs] : halves) {
            std::vector<std::string> m0Pierced;
            bool m0PiercedTE = false;
            std::vector<std::pair<std::string, double>> m0TailLimit;
            // станции: на каждый отрезок — доля nSpan по длине (полуразмах = L)
            std::vector<WingStation> st;
            std::vector<std::vector<Pt2>> cont;
            for (const auto& s : secs) cont.push_back(closedContour(s.airfoil, 2 * nc));
            std::vector<double> segLen, segAt{0.0};
            for (std::size_t k = 0; k + 1 < secs.size(); ++k) {
                segLen.push_back((secs[k + 1].leadingEdge - secs[k].leadingEdge).norm());
                segAt.push_back(segAt.back() + segLen.back());
            }
            auto stationAt = [&](double sp) {
                std::size_t k = 0;
                while (k + 1 < segLen.size() && sp > segAt[k + 1]) ++k;
                const double t = clampd(segLen[k] > 0 ? (sp - segAt[k]) / segLen[k] : 0.0, 0.0, 1.0);
                WingStation w;
                w.le = secs[k].leadingEdge + (secs[k + 1].leadingEdge - secs[k].leadingEdge) * t;
                w.chord = secs[k].chord + (secs[k + 1].chord - secs[k].chord) * t;
                w.incDeg = secs[k].incidenceDeg + (secs[k + 1].incidenceDeg - secs[k].incidenceDeg) * t;
                for (std::size_t q = 0; q < cont[k].size(); ++q)
                    w.xy.push_back({cont[k][q].x + (cont[k + 1][q].x - cont[k][q].x) * t, cont[k][q].y + (cont[k + 1][q].y - cont[k][q].y) * t});
                Vec3 es = secs[k + 1].leadingEdge - secs[k].leadingEdge;
                es.x = 0;
                es = es.normalized();
                if (es.norm() < 0.5) es = {0, 1, 0};
                return std::pair{w, es};
            };
            std::vector<double> sAt;
            for (std::size_t k = 0; k < segLen.size(); ++k) {
                const int n = std::max(1, static_cast<int>(std::lround(o.nSpan * segLen[k] / L)));
                for (int i = (k == 0 ? 0 : 1); i <= n; ++i) sAt.push_back(segAt[k] + segLen[k] * i / n);
            }
            // тело, сквозь которое проходит крыло не корнем (мотогондола): станции ставятся точно на границы
            // пересечения по размаху и посередине — панели крыла между ними целиком внутри тела и убираются,
            // остальные целиком снаружи (иначе часть панелей крыла остаётся внутри гондолы: система вырождена,
            // tilt-tri CL −9)
            const double Lh = segAt.back();
            if (bodies && Lh > 0 && !thinS) {
                const int rootBody = insideBody(secs.front().leadingEdge + Vec3{0.5 * secs.front().chord, 0, 0}) >= 0
                                         ? insideBody(secs.front().leadingEdge + Vec3{0.5 * secs.front().chord, 0, 0})
                                         : insideBody(secs.back().leadingEdge + Vec3{0.5 * secs.back().chord, 0, 0});
                auto hit = [&](double sp) {
                    const auto [w, es] = stationAt(sp);
                    const Vec3 up = Vec3{1, 0, 0}.cross(es);
                    const double inc = deg2rad(w.incDeg);
                    const Vec3 cx = rotate({1, 0, 0}, es, inc), cz = rotate(up, es, inc);
                    for (const auto& q : w.xy) {
                        const int bi = insideBody(w.le + cx * (q.x * w.chord) + cz * (q.y * w.chord));
                        if (bi >= 0 && bi != rootBody) return bi;
                    }
                    return -1;
                };
                const int N = 240;
                std::vector<double> extra;
                int prev = hit(0);
                double sIn = prev >= 0 ? 0.0 : -1.0;
                for (int i = 1; i <= N; ++i) {
                    const double sp = Lh * i / N;
                    const int h = hit(sp);
                    if (h == prev) continue;
                    double a = Lh * (i - 1) / N, b = sp;
                    for (int it = 0; it < 24; ++it) {
                        const double c = 0.5 * (a + b);
                        (hit(c) == prev ? a : b) = c;
                    }
                    const double edge = 0.5 * (a + b);
                    if (prev >= 0 && sIn >= 0) {   // выход из тела: граница и середина
                        extra.push_back(sIn);
                        extra.push_back(edge);
                        extra.push_back(0.5 * (sIn + edge));
                        m0Pierced.push_back((*bodies)[std::size_t(prev)].id);
                        // тело доходит до ЗК (ближе 3 % хорды): пересечение идёт вдоль тонкой ЗК под малым углом,
                        // панели крыла и тела почти совпадают — на густой сетке система вырождается (tilt-tri)
                        const auto& bm = (*bodies)[std::size_t(prev)];
                        double teLim = 1e300, teMax = -1e300;
                        bool atTE = false;
                        for (int k = 0; k <= 4; ++k) {
                            const auto [w, es] = stationAt(sIn + (edge - sIn) * k / 4);
                            const Vec3 up = Vec3{1, 0, 0}.cross(es);
                            const double inc = deg2rad(w.incDeg);
                            const Vec3 cx = rotate({1, 0, 0}, es, inc), cz = rotate(up, es, inc);
                            const Vec3 teP = w.le + cx * (w.xy.front().x * w.chord) + cz * (w.xy.front().y * w.chord);
                            if (insideMesh(bm, teP)) atTE = true;
                            for (const auto& q : bm.points)
                                if ((q - teP).norm() < 0.03 * w.chord) atTE = true;
                            teLim = std::min(teLim, teP.x - 0.1 * w.chord);
                            teMax = std::max(teMax, teP.x + 0.05 * w.chord);
                        }
                        if (atTE) {
                            m0PiercedTE = true;
                            // укорачивать можно только хвост, кончающийся у самой ЗК (не дальше 5 % хорды за ней)
                            double xEnd = -1e300;
                            for (const auto& q : bm.points) xEnd = std::max(xEnd, q.x);
                            if (xEnd <= teMax) m0TailLimit.push_back({bm.id, teLim});
                        }
                    }
                    sIn = h >= 0 ? edge : -1.0;
                    prev = h;
                }
                if (!extra.empty()) {
                    const double ds = Lh / std::max(1, static_cast<int>(sAt.size()) - 1);
                    std::vector<double> keep;
                    for (std::size_t i = 0; i < sAt.size(); ++i) {
                        bool close = false;
                        for (double e : extra) close = close || std::abs(sAt[i] - e) < 0.35 * ds;
                        if (!close || i == 0 || i + 1 == sAt.size()) keep.push_back(sAt[i]);
                    }
                    for (double e : extra)
                        if (e > 1e-9 * Lh && e < Lh * (1 - 1e-9)) keep.push_back(e);
                    std::sort(keep.begin(), keep.end());
                    sAt = keep;
                }
            }
            for (double sp : sAt) st.push_back(stationAt(sp).first);
            int ns = static_cast<int>(st.size());
            const int np = static_cast<int>(st.front().xy.size());
            BodyPanelMesh m;
            m.id = mid;
            m.pierced = m0Pierced;
            m.piercedAtTE = m0PiercedTE;
            m.tailLimit = m0TailLimit;
            std::vector<Vec3> le(static_cast<std::size_t>(ns)), te(static_cast<std::size_t>(ns));
            for (int j = 0; j < ns; ++j) {
                // направление размаха в плоскости yz (среднее соседних отрезков)
                Vec3 es;
                if (j > 0) es += (st[std::size_t(j)].le - st[std::size_t(j - 1)].le);
                if (j + 1 < ns) es += (st[std::size_t(j + 1)].le - st[std::size_t(j)].le);
                es.x = 0;
                es = es.normalized();
                if (es.norm() < 0.5) es = {0, 1, 0};
                const Vec3 up = Vec3{1, 0, 0}.cross(es);
                const double inc = deg2rad(st[std::size_t(j)].incDeg);
                const Vec3 cx = rotate({1, 0, 0}, es, inc), cz = rotate(up, es, inc);
                const auto& w = st[std::size_t(j)];
                for (const auto& p : w.xy) m.points.push_back(w.le + cx * (p.x * w.chord) + cz * (p.y * w.chord));
                le[std::size_t(j)] = w.le;
                te[std::size_t(j)] = w.le + cx * w.chord;
            }
            if (thinS) {
                // тонкая поверхность: кольца диполей на средней линии, сдвинутые на 1/4 панели назад (как в VLM),
                // контрольная точка — центр кольца (3/4 панели); условие непротекания. След — от ЗК последнего кольца
                BodyPanelMesh t;
                t.id = mid;
                t.thin = true;
                const int mLE = (np - 1) / 2, nk = mLE;   // узлы средней линии: носок … ЗК
                for (int j = 0; j < ns; ++j) {
                    Vec3 es;
                    if (j > 0) es += (st[std::size_t(j)].le - st[std::size_t(j - 1)].le);
                    if (j + 1 < ns) es += (st[std::size_t(j + 1)].le - st[std::size_t(j)].le);
                    es.x = 0;
                    es = es.normalized();
                    if (es.norm() < 0.5) es = {0, 1, 0};
                    const Vec3 up = Vec3{1, 0, 0}.cross(es);
                    const double inc = deg2rad(st[std::size_t(j)].incDeg);
                    const Vec3 cx = rotate({1, 0, 0}, es, inc), cz = rotate(up, es, inc);
                    const auto& w = st[std::size_t(j)];
                    std::vector<Vec3> c;
                    for (int k = 0; k <= nk; ++k) {
                        const Pt2 a = w.xy[std::size_t(mLE - k)], b = w.xy[std::size_t(mLE + k)];
                        c.push_back(w.le + cx * (0.5 * (a.x + b.x) * w.chord) + cz * (0.5 * (a.y + b.y) * w.chord));
                    }
                    for (int k = 0; k <= nk; ++k)
                        t.points.push_back(k < nk ? c[std::size_t(k)] + (c[std::size_t(k + 1)] - c[std::size_t(k)]) * 0.25
                                                  : c[std::size_t(k)] + (c[std::size_t(k)] - c[std::size_t(k - 1)]) * 0.25);
                }
                const int nr = nk + 1;
                for (int j = 0; j + 1 < ns; ++j) {
                    int teq = -1;
                    for (int k = 0; k < nk; ++k) {
                        const std::array<int, 4> q{j * nr + k, j * nr + k + 1, (j + 1) * nr + k + 1, (j + 1) * nr + k};
                        const Vec3 A = t.points[std::size_t(q[0])], B = t.points[std::size_t(q[1])], C = t.points[std::size_t(q[2])];
                        // нормаль «вверх» по сечению: ось cz станции j
                        Vec3 es = st[std::size_t(j + 1)].le - st[std::size_t(j)].le;
                        es.x = 0;
                        es = es.normalized();
                        if (es.norm() < 0.5) es = {0, 1, 0};
                        const Vec3 upj = Vec3{1, 0, 0}.cross(es);
                        const Vec3 cen = (A + B + C + t.points[std::size_t(q[3])]) * 0.25;
                        if (addQuadTo(t, q, cen - upj)) {
                            t.spanStrip.push_back(j);
                            if (k == nk - 1) teq = static_cast<int>(t.quads.size()) - 1;
                        }
                    }
                    if (teq >= 0) t.wake.push_back({teq, -1, j * nr + nk, (j + 1) * nr + nk});
                }
                out.push_back(std::move(t));
                continue;
            }
            // обрезка корня по поверхности тела: каждая точка контура корня переносится вдоль своей линии размаха
            // на выход из тела (бисекция), станции целиком внутри тела отбрасываются
            bool clipped0 = false, clipped1 = false;
            if (rootInBody) {
                const bool rootFirst = std::abs(le.front().y) <= std::abs(le.back().y);
                const int j0 = rootFirst ? 0 : ns - 1, dj = rootFirst ? 1 : -1;
                auto P = [&](int j, int k) { return m.points[std::size_t(j * np + k)]; };
                std::vector<Vec3> e(static_cast<std::size_t>(np));
                int jfar = j0, attached = -1;
                bool ok = true;
                for (int k = 0; k < np && ok; ++k) {
                    int j = j0, bi = insideBody(P(j, k));
                    if (bi < 0) { e[std::size_t(k)] = P(j, k); continue; }
                    attached = bi;
                    while (j >= 0 && j < ns && insideBody(P(j, k)) >= 0) j += dj;
                    if (j < 0 || j >= ns) { ok = false; break; }
                    Vec3 a = P(j - dj, k), b = P(j, k);
                    for (int it = 0; it < 30; ++it) {
                        const Vec3 c = (a + b) * 0.5;
                        if (insideBody(c) >= 0) a = c; else b = c;
                    }
                    e[std::size_t(k)] = b;
                    if ((j - jfar) * dj > 0) jfar = j;
                }
                if (!ok) continue;   // поверхность целиком внутри тела
                if (attached >= 0) {
                    // новые кольца: обрезанный корень + станции от jfar к законцовке
                    std::vector<Vec3> pts;
                    std::vector<Vec3> le2, te2;
                    std::vector<WingStation> st2;
                    auto pushRing = [&](const std::vector<Vec3>& ring, const WingStation& w, const Vec3& l, const Vec3& t) {
                        pts.insert(pts.end(), ring.begin(), ring.end());
                        st2.push_back(w); le2.push_back(l); te2.push_back(t);
                    };
                    std::vector<int> order;
                    for (int j = jfar; j >= 0 && j < ns; j += dj) order.push_back(j);
                    const WingStation& wr = st[std::size_t(j0)];
                    const Vec3 lr = e[std::size_t(np / 2)], tr = e[0];
                    if (rootFirst) {
                        pushRing(e, wr, lr, tr);
                        for (int j : order) {
                            std::vector<Vec3> ring(m.points.begin() + j * np, m.points.begin() + (j + 1) * np);
                            pushRing(ring, st[std::size_t(j)], le[std::size_t(j)], te[std::size_t(j)]);
                        }
                    } else {
                        for (auto it = order.rbegin(); it != order.rend(); ++it) {
                            const int j = *it;
                            std::vector<Vec3> ring(m.points.begin() + j * np, m.points.begin() + (j + 1) * np);
                            pushRing(ring, st[std::size_t(j)], le[std::size_t(j)], te[std::size_t(j)]);
                        }
                        pushRing(e, wr, lr, tr);
                    }
                    m.points = pts;
                    st = st2;
                    le = le2;
                    te = te2;
                    ns = static_cast<int>(st.size());
                    (rootFirst ? clipped0 : clipped1) = true;
                    m.attachedTo = (*bodies)[std::size_t(attached)].id;
                    const int jr = rootFirst ? 0 : ns - 1;
                    for (int k = 0; k < np; ++k) m.rootRing.push_back(jr * np + k);
                }
            }
            auto chordRef = [&](int j, const Vec3& c) {
                const Vec3 a = (le[std::size_t(j)] + le[std::size_t(j + 1)]) * 0.5, b = (te[std::size_t(j)] + te[std::size_t(j + 1)]) * 0.5;
                const double t = clampd((c - a).dot(b - a) / std::max((b - a).dot(b - a), 1e-30), 0.0, 1.0);
                return a + (b - a) * t;
            };
            for (int j = 0; j + 1 < ns; ++j) {
                int upper = -1, lower = -1;
                for (int k = 0; k + 1 < np; ++k) {
                    const std::array<int, 4> q{j * np + k, j * np + k + 1, (j + 1) * np + k + 1, (j + 1) * np + k};
                    const Vec3 c = (m.points[std::size_t(q[0])] + m.points[std::size_t(q[1])] + m.points[std::size_t(q[2])] + m.points[std::size_t(q[3])]) * 0.25;
                    if (addQuadTo(m, q, chordRef(j, c))) {
                        m.spanStrip.push_back(j);
                        if (k == 0) upper = static_cast<int>(m.quads.size()) - 1;
                        if (k == np - 2) lower = static_cast<int>(m.quads.size()) - 1;
                    }
                }
                if (upper >= 0 && lower >= 0) m.wake.push_back({upper, lower, j * np, (j + 1) * np});
            }
            // крышки законцовок (и корня, если половины не сшиты)
            for (int e = 0; e < 2; ++e) {
                const int j = e == 0 ? 0 : ns - 1, jin = e == 0 ? 1 : ns - 2;
                if (st[std::size_t(j)].chord <= 1e-9 || (e == 0 ? clipped0 : clipped1)) continue;   // обрезанный корень лежит на теле
                const Vec3 ref = (le[std::size_t(jin)] + te[std::size_t(jin)]) * 0.5;
                for (int k = 0; k < (np - 1) / 2; ++k)
                    if (addQuadTo(m, {j * np + k, j * np + k + 1, j * np + np - 2 - k, j * np + np - 1 - k}, ref)) m.spanStrip.push_back(-1);
            }
            out.push_back(std::move(m));
        }
    }
    return out;
}

namespace {
// стык, построенный сеткой: корень крыла на своём теле или крыло, проходящее сквозь гондолу со станциями по границам
bool junctionPair(const BodyPanelMesh& a, const BodyPanelMesh& b) {
    auto has = [](const std::vector<std::string>& v, const std::string& id) { return std::find(v.begin(), v.end(), id) != v.end(); };
    return a.attachedTo == b.id || b.attachedTo == a.id || has(a.pierced, b.id) || has(b.pierced, a.id);
}
}  // namespace

std::vector<BodyPanelMesh> trimIntersections(const std::vector<BodyPanelMesh>& in, std::size_t* removed, std::size_t* junction) {
    std::vector<BodyPanelMesh> out = in;
    std::size_t nrem = 0, njun = 0;
    // для проверки «внутри» сетка с открытым корнем на теле замыкается веером по корню
    std::vector<BodyPanelMesh> closed = in;
    for (auto& m : closed) {
        if (m.rootRing.size() < 3) continue;
        Vec3 c;
        for (int v : m.rootRing) c += m.points[std::size_t(v)];
        c = c / double(m.rootRing.size());
        const int ci = static_cast<int>(m.points.size());
        m.points.push_back(c);
        Vec3 mean;
        for (const auto& p : m.points) mean += p;
        mean = mean / double(m.points.size());
        for (std::size_t k = 0; k + 1 < m.rootRing.size(); ++k) addQuadTo(m, {ci, m.rootRing[k], m.rootRing[k + 1], m.rootRing[k + 1]}, mean);
    }
    for (std::size_t b = 0; b < in.size(); ++b) {
        // drop: 1 — панель внутри чужой части (пересечение), 2 — под корнем крыла, пристыкованного к этому телу (стык)
        std::vector<char> drop(in[b].quads.size(), 0);
        for (std::size_t q = 0; q < in[b].quads.size(); ++q) {
            Vec3 c, n;
            double A;
            quadGeometry(in[b], q, c, n, A);
            for (std::size_t o = 0; o < in.size() && !drop[q]; ++o) {
                if (o == b || in[b].attachedTo == in[o].id || in[o].thin) continue;   // обрезанное крыло лежит на своём теле
                if (insideMesh(closed[o], c)) drop[q] = junctionPair(in[o], in[b]) ? 2 : 1;
            }
        }
        std::vector<int> remap(in[b].quads.size(), -1);
        BodyPanelMesh& m = out[b];
        m.quads.clear();
        m.spanStrip.clear();
        for (std::size_t q = 0; q < in[b].quads.size(); ++q) {
            if (drop[q]) { ++(drop[q] == 2 ? njun : nrem); continue; }
            remap[q] = static_cast<int>(m.quads.size());
            m.quads.push_back(in[b].quads[q]);
            if (q < in[b].spanStrip.size()) m.spanStrip.push_back(in[b].spanStrip[q]);
        }
        m.wake.clear();
        for (const auto& w : in[b].wake) {
            const int u = remap[std::size_t(w.upper)], l = w.lower >= 0 ? remap[std::size_t(w.lower)] : -1;
            if (u >= 0 && (l >= 0 || w.lower < 0)) m.wake.push_back({u, l, w.a, w.b});   // у тонкой lower = −1
        }
    }
    if (removed) *removed = nrem;
    if (junction) *junction = njun;
    return out;
}

namespace {
// скорость от прямолинейного вихря a→b единичной циркуляции (Био–Савар; на оси отрезка — 0)
Vec3 segmentVelocity(const Vec3& a, const Vec3& b, const Vec3& X) {
    const Vec3 r1 = X - a, r2 = X - b, r0 = b - a;
    const Vec3 cr = r1.cross(r2);
    const double c2 = cr.dot(cr), n1 = r1.norm(), n2 = r2.norm();
    if (c2 < 1e-12 * std::max(r0.dot(r0), 1e-30) * std::max(r0.dot(r0), 1e-30) || n1 < 1e-12 || n2 < 1e-12) return {};
    return cr * (r0.dot(r1 / n1 - r2 / n2) / (4 * kPi * c2));
}
// скорость от кольца v0→v1→v2→v3 (диполь постоянной интенсивности = вихревое кольцо по его контуру)
Vec3 ringVelocity(const Vec3* v, const Vec3& X) {
    Vec3 u;
    for (int k = 0; k < 4; ++k) {
        const Vec3 &a = v[k], &b = v[(k + 1) % 4];
        if ((b - a).dot(b - a) > 0) u += segmentVelocity(a, b, X);
    }
    return u;
}
// знак: ∇(μ·Ω/4π) = s·μ·ringVelocity при обходе вершин в порядке панели (проверяется численно один раз)
double ringSign() {
    static const double sg = [] {
        const Vec3 v[4] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
        const Vec3 X{0.3, 0.4, 0.7};
        const double h = 1e-5;
        Vec3 g;
        for (int k = 0; k < 3; ++k) {
            Vec3 d;
            (k == 0 ? d.x : k == 1 ? d.y : d.z) = h;
            const double f = (doubletPotential(v[0], v[1], v[2], v[3], X + d) - doubletPotential(v[0], v[1], v[2], v[3], X - d)) / (2 * h);
            (k == 0 ? g.x : k == 1 ? g.y : g.z) = f;
        }
        return g.dot(ringVelocity(v, X)) >= 0 ? 1.0 : -1.0;
    }();
    return sg;
}
}  // namespace

Panel3DResult solveDirichletPanels(const std::vector<BodyPanelMesh>& meshes, const Vec3& vInfIn, double wakeLength, const Vec3& wakeDirIn) {
    Panel3DResult r;
    std::vector<Panel> P;
    std::vector<std::size_t> off;
    for (std::size_t b = 0; b < meshes.size(); ++b) {
        off.push_back(P.size());
        for (std::size_t q = 0; q < meshes[b].quads.size(); ++q) {
            Panel p;
            for (int k = 0; k < 4; ++k) p.v[k] = meshes[b].points[std::size_t(meshes[b].quads[q][std::size_t(k)])];
            quadGeometry(meshes[b], q, p.c, p.n, p.area);
            p.body = static_cast<int>(b);
            p.thin = meshes[b].thin;
            P.push_back(p);
        }
    }
    const std::size_t n = P.size();
    if (n == 0) return r;
    const Vec3 vInf = vInfIn.normalized();
    const Vec3 wd = wakeDirIn.norm() > 0 ? wakeDirIn.normalized() : vInf;
    // размер модели — для длины следа
    Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (const auto& p : P) {
        lo = {std::min(lo.x, p.c.x), std::min(lo.y, p.c.y), std::min(lo.z, p.c.z)};
        hi = {std::max(hi.x, p.c.x), std::max(hi.y, p.c.y), std::max(hi.z, p.c.z)};
    }
    const double Lw = wakeLength > 0 ? wakeLength : 50 * std::max((hi - lo).norm(), 1e-6);
    // μ_w = Σ k·μ панелей (terms): толстая — μ_верх − μ_низ, тонкая — μ_ЗК, перемычка за телом — среднее двух корней
    struct WakeP { Vec3 v[4]; std::size_t up, lowr; std::vector<std::pair<std::size_t, double>> terms; };
    constexpr std::size_t kNone = static_cast<std::size_t>(-1);
    std::vector<WakeP> W;
    for (std::size_t b = 0; b < meshes.size(); ++b)
        for (const auto& w : meshes[b].wake) {
            WakeP wp;
            const Vec3 a = meshes[b].points[std::size_t(w.a)], c = meshes[b].points[std::size_t(w.b)];
            // след, попадающий в другую часть (V-оперение, хвост фюзеляжа), обрывается в её середине: диполь,
            // пересекающий замкнутую часть, ломает условие φ = 0 внутри неё (CL tilt-tri был −47)
            // лучи от обоих концов полосы и от середины: полоса задевает часть и краем (у корня V-оперения)
            double len = Lw;
            for (const double f : {0.02, 0.5, 0.98}) {
                const Vec3 o0 = a + (c - a) * f;
                for (std::size_t o = 0; o < meshes.size(); ++o) {
                    // след от корня идёт вдоль своего тела; тонкая поверхность не замкнута — след может проходить сквозь неё
                    if (o == b || meshes[o].id == meshes[b].attachedTo || meshes[o].thin) continue;
                    std::vector<double> ts;
                    for (const auto& q : meshes[o].quads) {
                        const Vec3 &A = meshes[o].points[std::size_t(q[0])], &B = meshes[o].points[std::size_t(q[1])],
                                   &C = meshes[o].points[std::size_t(q[2])], &D = meshes[o].points[std::size_t(q[3])];
                        for (double t : {rayTri(o0, wd, A, B, C), q[2] == q[3] ? -1.0 : rayTri(o0, wd, A, C, D)})
                            if (t > 0) ts.push_back(t);
                    }
                    if (ts.empty()) continue;
                    std::sort(ts.begin(), ts.end());
                    const double tin = ts.front(), tout = ts.size() > 1 ? ts[1] : ts.front();
                    len = std::min(len, 0.5 * (tin + tout));
                    r.wakeHitIds.push_back(meshes[o].id);
                }
            }
            if (len < Lw) ++r.wakeTrimmed;
            // след вплотную к другой части (ближе 25 % ширины полосы на первых трёх размерах модели): в невязком
            // методе с жёстким следом это даёт большую ошибку (tilt-tri: след крыла в 1 мм под корнем V-оперения)
            {
                const double near = 0.25 * (c - a).norm();
                const double lc = std::min(len, 3 * (hi - lo).norm());
                const Vec3 e1 = (c - a), e2 = wd * lc, nw = e1.cross(e2).normalized();
                bool close = false;
                for (std::size_t o = 0; o < meshes.size() && !close; ++o) {
                    if (o == b || meshes[o].id == meshes[b].attachedTo || meshes[o].thin) continue;
                    const bool junction = junctionPair(meshes[o], meshes[b]);
                    for (const auto& p : meshes[o].points) {
                        const Vec3 dpt = p - a;
                        const double h = std::abs(dpt.dot(nw));
                        if (h > near) continue;
                        const double u = dpt.dot(e1) / e1.dot(e1), v = dpt.dot(e2) / e2.dot(e2);
                        // хвост гондолы, сквозь которую прошло крыло, кончается у самой ЗК (tilt-tri: 1 мм за ней) — это стык
                        if (junction && v * lc < near) continue;
                        if (u >= -0.25 && u <= 1.25 && v >= 0 && v <= 1) { close = true; r.wakeHitIds.push_back(meshes[o].id); break; }
                    }
                }
                if (close) ++r.wakeNear;
            }
            wp.v[0] = a; wp.v[1] = c; wp.v[2] = c + wd * len; wp.v[3] = a + wd * len;
            wp.up = off[b] + std::size_t(w.upper);
            wp.lowr = w.lower >= 0 ? off[b] + std::size_t(w.lower) : kNone;
            // нормаль следа — как у панели верха у ЗК
            if ((wp.v[2] - wp.v[0]).cross(wp.v[3] - wp.v[1]).dot(P[wp.up].n) < 0) { std::swap(wp.v[0], wp.v[1]); std::swap(wp.v[2], wp.v[3]); }
            wp.terms.push_back({wp.up, 1.0});
            if (wp.lowr != kNone) wp.terms.push_back({wp.lowr, -1.0});
            W.push_back(wp);
        }
    // перемычка следа за телом между корнями левой и правой половин крыла, обрезанных по этому телу: подъёмная
    // сила крыла переходит через фюзеляж, иначе у корней — сильные вихри вдоль фюзеляжа (на tilt-tri — в 4 см от
    // корня V-оперения). Начинается за телом (выход луча из тела), μ — среднее корневых полос
    {
        std::size_t wi = 0;
        std::vector<std::size_t> wOf(meshes.size());
        for (std::size_t b = 0; b < meshes.size(); ++b) { wOf[b] = wi; wi += meshes[b].wake.size(); }
        auto rootStrip = [&](std::size_t b) -> int {
            const auto& m = meshes[b];
            if (m.rootRing.empty()) return -1;
            for (std::size_t k = 0; k < m.wake.size(); ++k)
                if (m.wake[k].a == m.rootRing.front() || m.wake[k].b == m.rootRing.front()) return static_cast<int>(k);
            return -1;
        };
        for (std::size_t br = 0; br < meshes.size(); ++br) {
            const auto& mr = meshes[br];
            if (mr.attachedTo.empty() || mr.id.size() < 2 || mr.id.substr(mr.id.size() - 2) != "_r") continue;
            const std::string base = mr.id.substr(0, mr.id.size() - 2);
            std::size_t bl = meshes.size(), bo = meshes.size();
            for (std::size_t k = 0; k < meshes.size(); ++k) {
                if (meshes[k].id == base + "_l" && meshes[k].attachedTo == mr.attachedTo) bl = k;
                if (meshes[k].id == mr.attachedTo) bo = k;
            }
            const int sr = rootStrip(br), sl = bl < meshes.size() ? rootStrip(bl) : -1;
            if (bl == meshes.size() || bo == meshes.size() || sr < 0 || sl < 0) continue;
            const Vec3 Pr = mr.points[std::size_t(mr.rootRing.front())], Pl = meshes[bl].points[std::size_t(meshes[bl].rootRing.front())];
            double t0 = 0;
            // начало перемычки — за телом: последний выход лучей из тела по всей ширине перемычки
            for (const double f : {0.0, 0.25, 0.5, 0.75, 1.0}) {
                const Vec3 o0 = Pl + (Pr - Pl) * f;
                for (const auto& q : meshes[bo].quads) {
                    const Vec3 &A = meshes[bo].points[std::size_t(q[0])], &B = meshes[bo].points[std::size_t(q[1])],
                               &C = meshes[bo].points[std::size_t(q[2])], &D = meshes[bo].points[std::size_t(q[3])];
                    for (double t : {rayTri(o0, wd, A, B, C), q[2] == q[3] ? -1.0 : rayTri(o0, wd, A, C, D)})
                        if (t > 0) t0 = std::max(t0, t);
                }
            }
            const WakeP& wr = W[wOf[br] + std::size_t(sr)];
            const WakeP& wl = W[wOf[bl] + std::size_t(sl)];
            WakeP bp;
            bp.up = wr.up;
            bp.lowr = kNone;
            bp.v[0] = Pl + wd * t0; bp.v[1] = Pr + wd * t0; bp.v[2] = Pr + wd * Lw; bp.v[3] = Pl + wd * Lw;
            if ((bp.v[2] - bp.v[0]).cross(bp.v[3] - bp.v[1]).dot(P[wr.up].n) < 0) { std::swap(bp.v[0], bp.v[1]); std::swap(bp.v[2], bp.v[3]); }
            for (const auto& t : wr.terms) bp.terms.push_back({t.first, 0.5 * t.second});
            for (const auto& t : wl.terms) bp.terms.push_back({t.first, 0.5 * t.second});
            W.push_back(bp);
            ++r.wakeBridges;
        }
    }
    std::vector<double> sigma(n);
    for (std::size_t j = 0; j < n; ++j) sigma[j] = P[j].thin ? 0.0 : -P[j].n.dot(vInf);
    Matrix A(n, n);
    std::vector<double> rhs(n, 0.0);
    const double sg = ringSign();
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& X = P[i].c;
        if (P[i].thin) {
            // тонкая поверхность: n·V = 0 в центре кольца
            Vec3 vs = vInf;
            for (std::size_t j = 0; j < n; ++j) {
                A(i, j) = sg * P[i].n.dot(ringVelocity(P[j].v, X));
                if (sigma[j] != 0) {
                    Vec3 u;
                    sourceVelocity(P[j].v[0], P[j].v[1], P[j].v[2], P[j].v[3], X, 0, u);
                    vs += u * sigma[j];
                }
            }
            for (const auto& w : W) {
                const double d = sg * P[i].n.dot(ringVelocity(w.v, X));
                for (const auto& [j, k] : w.terms) A(i, j) += d * k;
            }
            rhs[i] = -P[i].n.dot(vs);
            continue;
        }
        double s = 0;
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) {
                A(i, j) = -0.5;
                s += sigma[j] * selfSourcePotential(P[j].v, P[j].c, P[j].n);
                continue;
            }
            A(i, j) = doubletPotential(P[j].v[0], P[j].v[1], P[j].v[2], P[j].v[3], X);
            double sp = 0;
            sourcePotential(P[j].v[0], P[j].v[1], P[j].v[2], P[j].v[3], X, 0, sp);
            s += sigma[j] * sp;
        }
        for (const auto& w : W) {
            const double d = doubletPotential(w.v[0], w.v[1], w.v[2], w.v[3], X);
            for (const auto& [j, k] : w.terms) A(i, j) += d * k;
        }
        rhs[i] = -s;
    }
    LU lu(std::move(A));
    r.mu = lu.solve(rhs);
    r.sigma = sigma;
    for (const auto& w : W) {
        double mw = 0;
        for (const auto& [j, k] : w.terms) mw += r.mu[j] * k;
        r.wakeMu.push_back(mw);
    }
    // градиент μ: МНК по соседям через общее ребро (верх и низ у ЗК не соседи: у них разные узлы)
    r.velocity.resize(n);
    r.cp.resize(n);
    r.body.resize(n);
    r.panelForce.assign(n, Vec3{});
    r.force.assign(meshes.size(), Vec3{});
    double sumS = 0, sumAbs = 0, sumA = 0;
    Vec3 F;
    // полная скорость в точке (для сил на тонких поверхностях)
    auto velocityAt = [&](const Vec3& X) {
        Vec3 V = vInf;
        for (std::size_t j = 0; j < n; ++j) {
            V += ringVelocity(P[j].v, X) * (sg * r.mu[j]);
            if (sigma[j] != 0) {
                Vec3 u;
                sourceVelocity(P[j].v[0], P[j].v[1], P[j].v[2], P[j].v[3], X, 0, u);
                V += u * sigma[j];
            }
        }
        for (std::size_t k = 0; k < W.size(); ++k) V += ringVelocity(W[k].v, X) * (sg * r.wakeMu[k]);
        return V;
    };
    for (std::size_t b = 0; b < meshes.size(); ++b) {
        const auto& m = meshes[b];
        if (m.thin) {
            // силы Жуковского на рёбрах колец: Γ ребра = сумма μ соседних колец (и следа у ЗК), F/q = 2·V × Γ·dl
            std::map<std::pair<int, int>, std::pair<Vec3, std::vector<std::size_t>>> eg;
            for (std::size_t q = 0; q < m.quads.size(); ++q)
                for (int k = 0; k < 4; ++k) {
                    const int a = m.quads[q][std::size_t(k)], c = m.quads[q][std::size_t((k + 1) % 4)];
                    if (a == c) continue;
                    auto& e = eg[{std::min(a, c), std::max(a, c)}];
                    e.first += (m.points[std::size_t(c)] - m.points[std::size_t(a)]) * (sg * r.mu[off[b] + q]);
                    e.second.push_back(q);
                }
            std::size_t wk = 0;
            for (std::size_t bb = 0; bb < b; ++bb) wk += meshes[bb].wake.size();
            for (std::size_t s2 = 0; s2 < m.wake.size(); ++s2) {
                const auto& w = W[wk + s2];
                auto it = eg.find({std::min(m.wake[s2].a, m.wake[s2].b), std::max(m.wake[s2].a, m.wake[s2].b)});
                if (it != eg.end()) it->second.first += (w.v[1] - w.v[0]) * (sg * r.wakeMu[wk + s2]);
            }
            std::vector<Vec3> fq(m.quads.size());
            for (const auto& [key, e] : eg) {
                if (e.first.norm() < 1e-12) continue;
                const Vec3 M = (m.points[std::size_t(key.first)] + m.points[std::size_t(key.second)]) * 0.5;
                const Vec3 f = velocityAt(M).cross(e.first) * 2.0;
                for (std::size_t q : e.second) fq[q] += f / double(e.second.size());
            }
            for (std::size_t q = 0; q < m.quads.size(); ++q) {
                const std::size_t i = off[b] + q;
                r.velocity[i] = vInf;
                r.cp[i] = -fq[q].dot(P[i].n) / P[i].area;   // перепад Cp (верх − низ); −Cp·n·A — нормальная сила кольца
                r.body[i] = static_cast<int>(b);
                r.panelForce[i] = fq[q];
                r.force[b] += fq[q];
                F += fq[q];
                sumA += P[i].area;
            }
            continue;
        }
        std::map<std::pair<int, int>, std::vector<std::size_t>> edges;
        for (std::size_t q = 0; q < m.quads.size(); ++q)
            for (int k = 0; k < 4; ++k) {
                const int a = m.quads[q][std::size_t(k)], c = m.quads[q][std::size_t((k + 1) % 4)];
                if (a == c) continue;
                edges[{std::min(a, c), std::max(a, c)}].push_back(q);
            }
        std::vector<std::vector<std::size_t>> nb(m.quads.size());
        for (const auto& [e, qs] : edges)
            for (std::size_t x : qs)
                for (std::size_t y : qs)
                    if (x != y) nb[x].push_back(y);
        for (std::size_t q = 0; q < m.quads.size(); ++q) {
            const std::size_t i = off[b] + q;
            const Vec3 nn = P[i].n;
            Vec3 t1 = (P[i].v[1] - P[i].v[0]);
            t1 = (t1 - nn * t1.dot(nn)).normalized();
            const Vec3 t2 = nn.cross(t1);
            double a11 = 0, a12 = 0, a22 = 0, b1 = 0, b2 = 0;
            for (std::size_t j : nb[q]) {
                const Vec3 d = P[off[b] + j].c - P[i].c;
                const double dx = d.dot(t1), dy = d.dot(t2), w = 1 / std::max(dx * dx + dy * dy, 1e-30);
                const double dm = r.mu[off[b] + j] - r.mu[i];
                a11 += w * dx * dx; a12 += w * dx * dy; a22 += w * dy * dy;
                b1 += w * dx * dm; b2 += w * dy * dm;
            }
            const double det = a11 * a22 - a12 * a12;
            Vec3 g;
            if (std::abs(det) > 1e-12 * std::max(a11 * a22, 1e-300)) g = t1 * ((a22 * b1 - a12 * b2) / det) + t2 * ((a11 * b2 - a12 * b1) / det);
            Vec3 V = vInf - nn * vInf.dot(nn) + g;
            r.velocity[i] = V;
            r.cp[i] = 1 - V.dot(V);
            r.body[i] = static_cast<int>(b);
            // плоские торцы законцовок в силу не входят: в невязком течении на их острых кромках ложный подсос
            // (у крыла с V 44° он давал +16 % CL против циркуляции следа); Cp на них показывается
            const bool cap = q < m.spanStrip.size() && m.spanStrip[q] < 0;
            const Vec3 f = cap ? Vec3{} : nn * (-r.cp[i] * P[i].area);
            r.force[b] += f;
            F += f;
            sumS += sigma[i] * P[i].area;
            sumAbs += std::abs(sigma[i]) * P[i].area;
            sumA += P[i].area;
        }
    }
    r.sourceSum = sumAbs > 0 ? sumS / sumAbs : 0;
    r.forceCoef = sumA > 0 ? F / sumA : Vec3{};
    return r;
}

namespace {

class Panel3DSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "panel3d", "Панели 3D (крылья и тела)",
            "Метод Дирихле (Морино): источники и диполи на поверхности крыльев с толщиной и тел, плоский след из диполей "
            "по потоку, условие Кутты; невязкое несжимаемое течение",
            CapSurface3D | CapBody | CapFieldOutput, "0.2.0",
            std::vector<SolverInfo::Option>{
                makeOption("nAround", "Панелей по окружности тела", "20", "панелей по контуру сечения тела"),
                makeOption("nAxial", "Панелей по длине тела", "36", "у самого длинного тела; у других — пропорционально длине"),
                makeOption("nChord", "Панелей по хорде", "16", "на каждую сторону профиля"),
                makeOption("nSpan", "Панелей по размаху", "12", "на половину поверхности"),
                makeOption("wings", "Крылья", "1", "0 — только тела"),
                makeOption("bodies", "Тела", "1", "0 — только крылья"),
                makeOption("ref", "Точка моментов", "ref", "ref — refPoint проекта, cg — центр масс"),
                makeOption("thin", "Тонкие поверхности", "auto", "id через запятую — поверхности считаются тонкими (кольца диполей на средней линии, как VLM), след может проходить сквозь них; auto — тонкими становятся поверхности, в которые попадает след; none — все толстые"),
                makeOption("shortenTail", "Укорачивать хвост тела у ЗК", "1", "хвост гондолы, кончающийся у задней кромки крыла, сжимается до 10 % хорды перед ней"),
                makeOption("strict", "Строгая проверка", "1", "0 — выдать числа и при пересечениях частей (для исследования, результат ненадёжен)")});
        return i;
    }
    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink&) override {
        PointResult pr;
        pr.condition = fc;
        try {
            const std::string thinOpt = optStr(o, "thin", "auto");
            std::vector<std::string> autoThin, shortened;
            std::vector<BodyPanelMesh> meshes;
            std::size_t removed = 0, junction = 0, n = 0;
            const Vec3 d = freestreamDir(deg2rad(fc.alphaDeg), deg2rad(fc.betaDeg));
            Panel3DResult r;
            for (int pass = 0;; ++pass) {
                std::vector<BodyPanelMesh> bodyMeshes;
                meshes.clear();
                shortened.clear();
                removed = junction = 0;
                if (optNum(o, "bodies", 1) != 0) {
                    BodyMeshOptions mo;
                    mo.nAround = static_cast<int>(optNum(o, "nAround", 20));
                    mo.nAxial = static_cast<int>(optNum(o, "nAxial", 36));
                    bodyMeshes = bodyPanelMeshes(ac, fc, mo);
                }
                if (optNum(o, "wings", 1) != 0) {
                    WingMeshOptions wo;
                    wo.nChord = static_cast<int>(optNum(o, "nChord", 16));
                    wo.nSpan = static_cast<int>(optNum(o, "nSpan", 12));
                    {
                        std::size_t p0 = 0;
                        while (thinOpt != "auto" && thinOpt != "none" && p0 < thinOpt.size()) {
                            std::size_t p1 = thinOpt.find(',', p0);
                            if (p1 == std::string::npos) p1 = thinOpt.size();
                            if (p1 > p0) wo.thin.push_back(thinOpt.substr(p0, p1 - p0));
                            p0 = p1 + 1;
                        }
                        wo.thin.insert(wo.thin.end(), autoThin.begin(), autoThin.end());
                    }
                    meshes = surfacePanelMeshes(ac, fc, wo, bodyMeshes.empty() ? nullptr : &bodyMeshes);
                    // хвост тела (гондолы), сквозь которое прошло крыло, у самой ЗК: стык вдоль тонкой ЗК метод не держит.
                    // Упрощение геометрии: хвост тела сжимается вдоль оси, чтобы кончаться на 10 % хорды впереди ЗК
                    // (tilt-tri: обтекатель гондолы 1,004…1,034 → 0,967…0,995). Влияние на CL — 2–3 % (сдвиг конца
                    // хвоста на ±3 см), сетка сходится. shortenTail=0 — без упрощения (тогда отказ)
                    if (optNum(o, "shortenTail", 1) != 0 && !bodyMeshes.empty()) {
                        std::map<std::string, double> lim;   // id тела → предел x конца (в осях самолёта)
                        for (const auto& m : meshes)
                            for (const auto& [mid, x] : m.tailLimit) {
                                for (const Body& b : ac.bodies)
                                    if (mid == b.id || mid == b.id + "_r" || mid == b.id + "_l")
                                        lim[b.id] = lim.count(b.id) ? std::min(lim[b.id], x) : x;
                            }
                        if (!lim.empty()) {
                            Aircraft a2 = ac;
                            for (Body& b : a2.bodies) {
                                auto it = lim.find(b.id);
                                if (it == lim.end() || b.stations.size() < 2) continue;
                                // только тело без поворота: ось x тела совпадает с осью x самолёта
                                bool straight = false;
                                for (const auto& bm : bodyMeshes)
                                    if (bm.id == b.id || bm.id == b.id + "_r" || bm.id == b.id + "_l") {
                                        double lo = 1e300, hi = -1e300, x0 = 1e300, x1 = -1e300;
                                        for (const auto& p : bm.points) { lo = std::min(lo, p.x); hi = std::max(hi, p.x); }
                                        for (const auto& st : b.stations) { x0 = std::min(x0, st.x); x1 = std::max(x1, st.x); }
                                        straight = std::abs(lo - (b.origin.x + x0)) < 1e-6 && std::abs(hi - (b.origin.x + x1)) < 1e-6;
                                    }
                                if (!straight) continue;
                                std::stable_sort(b.stations.begin(), b.stations.end(), [](const BodyStation& p, const BodyStation& q) { return p.x < q.x; });
                                const double xe = b.stations.back().x, xl = it->second - b.origin.x;
                                if (xe <= xl) continue;
                                double xp = b.stations.front().x;
                                for (const auto& st : b.stations)
                                    if (st.x <= xl - (xe - xl)) xp = st.x;
                                if (xp >= xl) continue;
                                for (auto& st : b.stations)
                                    if (st.x > xp) st.x = xp + (st.x - xp) * (xl - xp) / (xe - xp);
                                shortened.push_back(b.id);
                            }
                            if (!shortened.empty()) {
                                BodyMeshOptions mo;
                                mo.nAround = static_cast<int>(optNum(o, "nAround", 20));
                                mo.nAxial = static_cast<int>(optNum(o, "nAxial", 36));
                                bodyMeshes = bodyPanelMeshes(a2, fc, mo);
                                meshes = surfacePanelMeshes(a2, fc, wo, &bodyMeshes);
                            }
                        }
                    }
                }
                meshes.insert(meshes.end(), bodyMeshes.begin(), bodyMeshes.end());
                if (meshes.size() > 1) meshes = trimIntersections(meshes, &removed, &junction);
                n = 0;
                for (const auto& m : meshes) n += m.quads.size();
                if (n == 0) {
                    pr.status = Status::InvalidInput;
                    pr.messages.push_back(makeMessage(Message::Level::Error, "panel3d: в проекте нет поверхностей и тел с сечениями"));
                    return pr;
                }
                if (n > 6000) {
                    pr.status = Status::InvalidInput;
                    pr.messages.push_back(makeMessage(Message::Level::Error, "panel3d: больше 6000 панелей — уменьшите nChord, nSpan, nAround или nAxial"));
                    return pr;
                }
                r = solveDirichletPanels(meshes, d);
                // thin=auto: несущая поверхность, в которую попадает или вплотную к которой проходит след другой
                // поверхности (tilt-tri: след корня крыла под корнем V-оперения), считается тонкой — след может
                // проходить сквозь неё. Один повторный расчёт
                if (pass > 0 || thinOpt != "auto") break;
                std::vector<std::string> add;
                for (const auto& hid : r.wakeHitIds)
                    for (const auto& S : ac.surfaces)
                        if ((hid == S.id || hid == S.id + "_r" || hid == S.id + "_l") &&
                            std::find(add.begin(), add.end(), S.id) == add.end())
                            add.push_back(S.id);
                if (add.empty()) break;
                autoThin = add;
            }
            for (const auto& id : autoThin)
                pr.messages.push_back(makeMessage(Message::Level::Info, "panel3d: поверхность " + id +
                                                                            " считается тонкой (кольца диполей на средней линии): в неё или вплотную к ней проходит след другой поверхности"));
            pr.scalars["panel3d_thin_auto"] = static_cast<double>(autoThin.size());
            const Vec3 ref = momentRef(ac, fc, optStr(o, "ref", "ref"));
            std::size_t off = 0;
            double cpMin = 1e300, cpMinSurf = 1e300;
            Vec3 F, M;
            for (const auto& m : meshes) {
                FieldMesh f;
                f.name = "panel3d:" + m.id;
                f.points = m.points;
                std::vector<double> cc, pc(m.points.size(), 0.0), pw(m.points.size(), 0.0);
                for (std::size_t q = 0; q < m.quads.size(); ++q) {
                    const auto& k = m.quads[q];
                    std::vector<int> cell{k[0], k[1], k[2]};
                    if (k[3] != k[2]) cell.push_back(k[3]);
                    f.cells.push_back(cell);
                    const double cp = r.cp[off + q];
                    cc.push_back(cp);
                    cpMin = std::min(cpMin, cp);
                    Vec3 c, nrm;
                    double area;
                    quadGeometry(m, q, c, nrm, area);
                    const bool cap = q < m.spanStrip.size() && m.spanStrip[q] < 0;   // торец законцовки (см. solveDirichletPanels)
                    if (!cap) cpMinSurf = std::min(cpMinSurf, cp);
                    const Vec3 fq = cap ? Vec3{} : m.thin ? r.panelForce[off + q] : nrm * (-cp * area);
                    F += fq;
                    M += (c - ref).cross(fq);
                    for (int v : cell) { pc[std::size_t(v)] += cp * area; pw[std::size_t(v)] += area; }
                }
                for (std::size_t v = 0; v < pc.size(); ++v) pc[v] = pw[v] > 0 ? pc[v] / pw[v] : 0.0;
                f.cellScalars["Cp"] = std::move(cc);
                f.pointScalars["Cp"] = std::move(pc);
                off += m.quads.size();
                pr.fields.push_back(std::move(f));
            }
            // след: линии по ЗК (для 3D-полей), scalar — циркуляция полосы
            {
                std::size_t w = 0;
                for (const auto& m : meshes)
                    for (const auto& s : m.wake) {
                        Polyline l;
                        l.name = "wake_" + m.id;
                        const Vec3 a = m.points[std::size_t(s.a)];
                        l.points = {a, a + d * (2 * std::max(ac.refChord, 0.1))};
                        l.scalar = {r.wakeMu[w], r.wakeMu[w]};
                        ++w;
                        pr.lines.push_back(std::move(l));
                    }
            }
            const double S = ac.refArea > 0 ? ac.refArea : 1.0, c = ac.refChord > 0 ? ac.refChord : 1.0,
                         b = ac.refSpan > 0 ? ac.refSpan : 1.0;
            Vec3 lift = d.cross({0, 1, 0}).normalized();
            const Vec3 side = lift.cross(d);
            pr.coeffs.CL = F.dot(lift) / S;
            pr.coeffs.CD = F.dot(d) / S;
            pr.coeffs.CY = F.dot(side) / S;
            // моменты в осях AVL: Cl > 0 — правое крыло вниз (−x), Cm — носок вверх (+y), Cn — нос вправо (−z)
            pr.coeffs.Cl = -M.x / (S * b);
            pr.coeffs.Cm = M.y / (S * c);
            pr.coeffs.Cn = -M.z / (S * b);
            for (auto bit : {Coefficients::kCL, Coefficients::kCD, Coefficients::kCY, Coefficients::kCl, Coefficients::kCm, Coefficients::kCn})
                pr.coeffs.set(bit);
            const double q = 0.5 * fc.atm.rho * fc.airspeed * fc.airspeed;
            pr.total.force = F * q;
            pr.total.moment = M * q;
            pr.total.ref = ref;
            pr.scalars["panel3d_panels"] = static_cast<double>(n);
            pr.scalars["panel3d_cp_min"] = cpMin;
            pr.scalars["panel3d_cp_min_surface"] = cpMinSurf;
            pr.scalars["panel3d_source_sum"] = r.sourceSum;
            pr.scalars["panel3d_removed_inside"] = static_cast<double>(removed);
            pr.scalars["panel3d_junction_removed"] = static_cast<double>(junction);
            pr.scalars["panel3d_wake_trimmed"] = r.wakeTrimmed;
            pr.scalars["panel3d_wake_near"] = r.wakeNear;
            pr.scalars["panel3d_wake_bridges"] = r.wakeBridges;
            // Несущие поверхности вместе с пересекающимися частями или со следом вплотную к другой части: жёсткий след
            // и несшитые части дают неверный результат (tilt-tri: CL от −17 до 0.3 против VLM 0.85). Чисел не выдаём.
            bool lifting = false;
            for (const auto& m : meshes) lifting = lifting || !m.wake.empty();
            int atTE = 0;
            for (const auto& m : meshes) atTE += m.piercedAtTE ? 1 : 0;
            // развал системы (почти совпадающие панели частей): |Cp| в тысячи раз больше возможного (на сшитых стыках местные пики до −500 бывают и при сошедшемся решении) — чисел не выдаём
            const bool blown = cpMinSurf < -5000;
            pr.scalars["panel3d_pierced_at_te"] = atTE;
            pr.scalars["panel3d_tail_shortened"] = static_cast<double>(shortened.size());
            for (const auto& id : shortened)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                                                  "panel3d: хвост тела " + id + " доходил до задней кромки крыла и укорочен до 10 % хорды перед ней "
                                                  "(упрощение геометрии: стык вдоль тонкой ЗК метод не держит; влияние на CL порядка 2–3 %). "
                                                  "shortenTail=0 — без упрощения"));
            if (lifting && (r.wakeNear > 0 || r.wakeTrimmed > 0 || removed > 0 || atTE > 0 || blown) && optNum(o, "strict", 1) != 0) {
                pr.status = Status::NotConverged;
                pr.coeffs = Coefficients{};
                pr.total = Wrench{};
                std::string why;
                if (r.wakeNear > 0) why += "след " + std::to_string(r.wakeNear) + " полос проходит вплотную к другой части или сквозь неё";
                if (r.wakeTrimmed > 0) why += std::string(why.empty() ? "" : "; ") + "след " + std::to_string(r.wakeTrimmed) + " полос входит в другую часть";
                if (removed > 0) why += std::string(why.empty() ? "" : "; ") + "части пересекаются (" + std::to_string(removed) + " панелей внутри других частей)";
                if (atTE > 0) why += std::string(why.empty() ? "" : "; ") + "тело, сквозь которое проходит крыло (гондола), доходит до задней кромки — такой стык пока не поддерживается";
                if (blown) why += std::string(why.empty() ? "" : "; ") + "система вырождена (Cp " + std::to_string(cpMinSurf) + ")";
                pr.messages.push_back(makeMessage(
                    Message::Level::Error,
                    "panel3d: " + why + ". Крылья в этом решателе пока считаются только без пересечений и без следа, "
                    "задевающего другие части: силы и Cp здесь неверны. Для сил используйте vlm или coupled; давление на телах — "
                    "panel3d с wings=0"));
            } else if (lifting && (r.wakeNear > 0 || r.wakeTrimmed > 0 || removed > 0 || atTE > 0 || blown)) {
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                                                  "panel3d: strict=0 — части пересекаются или след задевает другую часть; "
                                                  "числа только для исследования, ненадёжны"));
            }
            pr.messages.push_back(makeMessage(Message::Level::Info,
                                              "panel3d: невязкое течение, без трения и винтов; CD — только сопротивление давления (грубо); "
                                              "рули не отклоняются; корень крыла обрезан по поверхности своего тела, прочие части не сшиты: панели внутри другой части убраны, "
                                              "след, попавший в другую часть, обрывается в ней"));
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("panel3d: ") + e.what()));
        }
        return pr;
    }
};

}  // namespace

void registerPanel3D(SolverRegistry& reg) {
    reg.add(Panel3DSolver().info(), [] { return std::make_unique<Panel3DSolver>(); });
}

}  // namespace vtol::physics
