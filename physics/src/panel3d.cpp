// 3D-панельный метод для тел: постоянные источники на четырёхугольниках (Хесс–Смит), сетка из сечений проекта.
#include "vtol/physics/panel3d.hpp"

#include <algorithm>
#include <cmath>

#include "vtol/physics/aero_eval.hpp"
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

struct Panel {
    Vec3 v[4];
    Vec3 c, n;
    double area = 0;
    int body = 0;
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
            auto addQuad = [&](std::array<int, 4> q, const Vec3& ref) {
                // совпавшие узлы (сечение-точка у носа) — треугольник с повтором последнего узла
                std::array<int, 4> u{};
                int nu = 0;
                for (int k : q) {
                    bool dup = false;
                    for (int t = 0; t < nu; ++t)
                        if ((m.points[std::size_t(k)] - m.points[std::size_t(u[std::size_t(t)])]).norm() < 1e-12) dup = true;
                    if (!dup) u[std::size_t(nu++)] = k;
                }
                if (nu < 3) return;
                if (nu == 3) u[3] = u[2];
                q = u;
                const Vec3 &A = m.points[std::size_t(q[0])], &B = m.points[std::size_t(q[1])], &C = m.points[std::size_t(q[2])],
                           &D = m.points[std::size_t(q[3])];
                const Vec3 cr = (C - A).cross(D - B);
                const double area = 0.5 * cr.norm();
                const double scale = (C - A).dot(C - A) + (D - B).dot(D - B);
                if (area <= 1e-9 * scale || area < 1e-14) return;   // вырожденная (точка носка)
                const Vec3 cen = q[2] == q[3] ? (A + B + C) / 3.0 : (A + B + C + D) * 0.25;
                if (cr.dot(cen - ref) < 0) {   // нормаль наружу
                    if (q[2] == q[3]) q = {q[0], q[2], q[1], q[1]};
                    else std::reverse(q.begin(), q.end());
                }
                m.quads.push_back(q);
            };
            for (int i = 0; i < nx; ++i)
                for (int k = 0; k < na; ++k) {
                    const int k1 = (k + 1) % na;
                    addQuad({i * na + k, i * na + k1, (i + 1) * na + k1, (i + 1) * na + k}, (axisPts[std::size_t(i)] + axisPts[std::size_t(i + 1)]) * 0.5);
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

namespace {

class Panel3DSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "panel3d", "Тела 3D (панели-источники)",
            "Хесс–Смит: постоянные источники на панелях поверхности тел, невязкое несжимаемое течение без подъёмной силы",
            CapBody | CapFieldOutput, "0.1.0",
            std::vector<SolverInfo::Option>{
                makeOption("nAround", "Панелей по окружности", "20", "панелей по контуру сечения тела"),
                makeOption("nAxial", "Панелей по длине", "36", "у самого длинного тела; у других — пропорционально длине")});
        return i;
    }
    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink&) override {
        PointResult pr;
        pr.condition = fc;
        try {
            BodyMeshOptions mo;
            mo.nAround = static_cast<int>(optNum(o, "nAround", 20));
            mo.nAxial = static_cast<int>(optNum(o, "nAxial", 36));
            const auto meshes = bodyPanelMeshes(ac, fc, mo);
            std::size_t n = 0;
            for (const auto& m : meshes) n += m.quads.size();
            if (n == 0) {
                pr.status = Status::InvalidInput;
                pr.messages.push_back(makeMessage(Message::Level::Error, "panel3d: в проекте нет тел с сечениями"));
                return pr;
            }
            if (n > 6000) {
                pr.status = Status::InvalidInput;
                pr.messages.push_back(makeMessage(Message::Level::Error, "panel3d: больше 6000 панелей — уменьшите nAround или nAxial"));
                return pr;
            }
            const Panel3DResult r = solveSourcePanels(meshes, freestreamDir(deg2rad(fc.alphaDeg), deg2rad(fc.betaDeg)));
            std::size_t off = 0;
            double cpMin = 1e300;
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
                    for (int v : cell) { pc[std::size_t(v)] += cp * area; pw[std::size_t(v)] += area; }
                }
                for (std::size_t v = 0; v < pc.size(); ++v) pc[v] = pw[v] > 0 ? pc[v] / pw[v] : 0.0;
                f.cellScalars["Cp"] = std::move(cc);
                f.pointScalars["Cp"] = std::move(pc);
                off += m.quads.size();
                pr.fields.push_back(std::move(f));
            }
            pr.scalars["panel3d_panels"] = static_cast<double>(n);
            pr.scalars["panel3d_cp_min"] = cpMin;
            pr.scalars["panel3d_source_sum"] = r.sourceSum;
            pr.scalars["panel3d_force_coef"] = r.forceCoef.norm();
            pr.messages.push_back(makeMessage(Message::Level::Info,
                                              "panel3d: невязкое течение около тел без крыльев и винтов; силы не считаются (без подъёмной силы и трения)"));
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
