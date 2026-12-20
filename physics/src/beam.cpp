// Балочная модель половины несущей поверхности. Метод и знаки — в beam.hpp.
#include "vtol/physics/beam.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/eigen.hpp"

namespace vtol::physics {

namespace {
constexpr double kPi = 3.14159265358979323846;

const StructuralMaterial* findMaterial(const std::vector<StructuralMaterial>& mats, const std::string& id) {
    for (const auto& m : mats)
        if (m.id == id) return &m;
    return nullptr;
}

std::string memberLabel(const StructuralMember& m) { return m.name.empty() ? std::string("(без имени)") : m.name; }

// Замкнутый контур профиля (хорда 1) между долями хорды xf и xr: обход верх (от xf к xr), стенка xr,
// низ (от xr к xf), стенка xf.
std::vector<Pt2> skinContour(const Airfoil& af, double xf, double xr) {
    const std::vector<Pt2> pts = airfoilCoordinates(af, 200);
    if (pts.size() < 10) throw std::runtime_error("обшивка: нет координат профиля " + af.name);
    std::size_t ile = 0;
    for (std::size_t i = 0; i < pts.size(); ++i)
        if (pts[i].x < pts[ile].x) ile = i;
    // верх: от носка к ЗК (по возрастанию x), низ: от носка к ЗК
    std::vector<Pt2> up(pts.begin(), pts.begin() + static_cast<std::ptrdiff_t>(ile) + 1), lo(pts.begin() + static_cast<std::ptrdiff_t>(ile), pts.end());
    std::reverse(up.begin(), up.end());
    const double x0 = pts[ile].x;
    double x1 = std::max(pts.front().x, pts.back().x);
    const double c = x1 - x0;
    auto norm = [&](std::vector<Pt2>& v) {
        for (auto& p : v) p = {(p.x - x0) / c, p.y / c};
    };
    norm(up);
    norm(lo);
    auto yAt = [](const std::vector<Pt2>& v, double x) {
        if (x <= v.front().x) return v.front().y;
        for (std::size_t i = 1; i < v.size(); ++i)
            if (v[i].x >= x) {
                const double t = (x - v[i - 1].x) / std::max(v[i].x - v[i - 1].x, 1e-15);
                return v[i - 1].y + t * (v[i].y - v[i - 1].y);
            }
        return v.back().y;
    };
    auto clip = [&](const std::vector<Pt2>& v) {
        std::vector<Pt2> o;
        o.push_back({xf, yAt(v, xf)});
        for (const auto& p : v)
            if (p.x > xf + 1e-9 && p.x < xr - 1e-9) o.push_back(p);
        o.push_back({xr, yAt(v, xr)});
        return o;
    };
    std::vector<Pt2> cu = clip(up), cl = clip(lo);
    std::vector<Pt2> poly = cu;                    // верх xf → xr
    for (std::size_t i = cl.size(); i-- > 0;) poly.push_back(cl[i]);  // низ xr → xf (стенка xr — отрезок между ними)
    return poly;                                   // замыкание (стенка xf) — последний отрезок к poly[0]
}

// Средняя линия профиля (доля хорды) в xc; без координат профиля — 0 (хорда).
double camberAt(const Airfoil& af, double xc) {
    const double x = std::min(std::max(xc, 0.001), 0.997);
    try {
        const std::vector<Pt2> p = skinContour(af, x, x + 0.002);
        return 0.5 * (p.front().y + p.back().y);
    } catch (const std::exception&) {
        return 0;
    }
}
}  // namespace

double memberSigma(const MemberSection& ms, double k1, double k2, double xNA, double zNA) {
    if (ms.zMax <= 0) return 0;
    const double dx = ms.xM - xNA, dz = ms.zM - zNA;
    double best = 0;
    for (double sg : {1.0, -1.0}) {
        const double kk2 = sg * k2;
        double v;
        if (ms.kind == StructuralMember::Kind::Tube) {
            v = std::fabs(k1 * dz + kk2 * dx) + ms.zMax * std::hypot(k1, kk2);   // центр + радиус в направлении градиента
        } else if (!ms.fibres.empty()) {
            v = 0;
            for (const Pt2& f : ms.fibres) v = std::max(v, std::fabs(k1 * (f.y - zNA) + kk2 * (f.x - xNA)));
        } else {
            v = std::fabs(k1 * dz + kk2 * dx) + std::fabs(k1) * ms.zMax + std::fabs(kk2) * ms.xMax;
        }
        best = std::max(best, v);
    }
    return ms.E * best;
}

MemberSection memberSection(const StructuralMember& m, const std::vector<StructuralMaterial>& materials, double chord,
                            const Airfoil& airfoil) {
    MemberSection r;
    r.name = m.name;
    r.kind = m.kind;
    r.bending = m.bending;
    r.torsion = m.torsion;
    r.xc = m.xc;
    const StructuralMaterial* mat = findMaterial(materials, m.material);
    if (!mat && m.kind != StructuralMember::Kind::Explicit)
        throw std::runtime_error("силовой элемент " + memberLabel(m) + ": нет материала \"" + m.material + "\" в Aircraft::materials");
    if (mat) {
        r.E = mat->E;
        r.G = mat->G;
        r.allowBending = mat->allowBending;
        r.allowShear = mat->allowShear;
    }
    const double rho = mat ? mat->density : 0;
    switch (m.kind) {
    case StructuralMember::Kind::Tube: {
        const double D = m.outerDiameter, t = m.wall, d = D - 2 * t;
        if (!(D > 0) || !(t > 0) || d < 0)
            throw std::runtime_error("труба " + memberLabel(m) + ": нужны outerDiameter > 0 и 0 < wall ≤ D/2");
        const double A = kPi / 4 * (D * D - d * d), I = kPi / 64 * (std::pow(D, 4) - std::pow(d, 4));
        r.EI = r.E * I;
        r.EIc = r.E * I;
        r.GJ = r.G * 2 * I;
        r.area = A;
        r.mass = rho * A;
        r.Icg = rho * 2 * I;
        r.zMax = r.xMax = D / 2;
        r.xM = m.xc * chord;
        r.zM = camberAt(airfoil, m.xc) * chord;
        r.EA = r.E * A;
        r.shearPerForce = 2 / A;
        r.tauPerTwistRate = r.G * D / 2;
        break;
    }
    case StructuralMember::Kind::RectTube: {
        const double w = m.width, h = m.height, t = m.wall;
        if (!(w > 0) || !(h > 0) || !(t > 0) || 2 * t > std::min(w, h))
            throw std::runtime_error("прямоугольная труба " + memberLabel(m) + ": нужны width, height > 0 и 0 < wall ≤ min/2");
        const double wi = w - 2 * t, hi = h - 2 * t;
        const double I = (w * h * h * h - wi * hi * hi * hi) / 12, Ic = (h * w * w * w - hi * wi * wi * wi) / 12;
        const double Am = (w - t) * (h - t), sm = 2 * ((w - t) + (h - t));
        const double J = 4 * Am * Am * t / sm;
        r.EI = r.E * I;
        r.EIc = r.E * Ic;
        r.GJ = r.G * J;
        r.area = w * h - wi * hi;
        r.mass = rho * r.area;
        r.Icg = rho * (I + Ic);
        r.zMax = h / 2;
        r.xMax = w / 2;
        {
            // поток сдвига тонкостенной коробки по средней линии: S половины относительно нейтральной оси
            const double wm = w - t, hm = h - t;
            const double Sh = wm * t * hm / 2 + 2 * t * (hm / 2) * (hm / 4), Im = wm * t * hm * hm / 2 + 2 * t * hm * hm * hm / 12;
            r.shearPerForce = Sh / (Im * 2 * t);
        }
        r.xM = m.xc * chord;
        r.zM = camberAt(airfoil, m.xc) * chord;
        r.EA = r.E * r.area;
        for (double sx : {-0.5, 0.5})
            for (double sz : {-0.5, 0.5}) r.fibres.push_back({r.xM + sx * w, r.zM + sz * h});
        r.tauPerTwistRate = r.G * J / (2 * Am * t);
        break;
    }
    case StructuralMember::Kind::Skin: {
        const double t = m.wall;
        if (!(t > 0) || !(chord > 0) || m.xcFront < 0 || m.xcRear > 1 || m.xcRear - m.xcFront < 0.02)
            throw std::runtime_error("обшивка " + memberLabel(m) + ": нужны wall > 0 и 0 ≤ xcFront < xcRear ≤ 1");
        const std::vector<Pt2> poly = skinContour(airfoil, m.xcFront, m.xcRear);
        const std::size_t n = poly.size();
        double A2 = 0, S = 0, sx = 0, sz = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const Pt2 &a = poly[i], &b = poly[(i + 1) % n];
            A2 += a.x * b.y - b.x * a.y;
            const double L = std::hypot(b.x - a.x, b.y - a.y);
            S += L;
            sx += L * 0.5 * (a.x + b.x);
            sz += L * 0.5 * (a.y + b.y);
        }
        const double xb = sx / S, zb = sz / S;
        double Iz = 0, Ix = 0, xm = 0, zm = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const Pt2 &a = poly[i], &b = poly[(i + 1) % n];
            const double L = std::hypot(b.x - a.x, b.y - a.y);
            const double za = a.y - zb, zb2 = b.y - zb, xa = a.x - xb, xb2 = b.x - xb;
            Iz += L * (za * za + za * zb2 + zb2 * zb2) / 3;
            Ix += L * (xa * xa + xa * xb2 + xb2 * xb2) / 3;
            zm = std::max({zm, std::fabs(za), std::fabs(zb2)});
            xm = std::max({xm, std::fabs(xa), std::fabs(xb2)});
        }
        const double c = chord, Aenc = std::fabs(A2) / 2 * c * c, Sper = S * c;
        const double I = t * Iz * c * c * c, Ic = t * Ix * c * c * c;
        const double J = 4 * Aenc * Aenc * t / Sper;
        r.EI = r.E * I;
        r.EIc = r.E * Ic;
        r.GJ = r.G * J;
        r.area = t * Sper;
        r.mass = rho * r.area;
        r.Icg = rho * (I + Ic);
        r.zMax = zm * c;
        r.xMax = xm * c;
        r.xc = xb;
        r.xM = xb * c;
        r.zM = zb * c;
        r.EA = r.E * r.area;
        r.shearPerForce = 2 / r.area;
        for (const Pt2& p : poly) r.fibres.push_back({p.x * c, p.y * c});
        r.tauPerTwistRate = 2 * Aenc * r.G / Sper;
        break;
    }
    case StructuralMember::Kind::Explicit:
        if (m.EI < 0 || m.GJ < 0 || m.EIchord < 0 || m.massPerLength < 0 || m.inertiaPerLength < 0)
            throw std::runtime_error("элемент " + memberLabel(m) + ": жёсткости и масса не могут быть отрицательными");
        r.EI = m.EI;
        r.EIc = m.EIchord;
        r.GJ = m.GJ;
        r.mass = m.massPerLength;
        r.Icg = m.inertiaPerLength;
        r.xM = m.xc * chord;
        break;
    }
    if (!m.bending) r.EI = r.EIc = r.EA = 0;
    if (!m.torsion) r.GJ = 0;
    return r;
}

namespace {
const Airfoil& airfoilAt(const LiftingSurface& surf, double s) {
    static const Airfoil none;
    if (surf.sections.empty()) return none;
    double acc = 0;
    for (std::size_t k = 1; k < surf.sections.size(); ++k) {
        const Vec3 d = surf.sections[k].leadingEdge - surf.sections[k - 1].leadingEdge;
        const double L = std::hypot(d.y, d.z);
        if (s <= acc + L) return (s - acc) < 0.5 * L ? surf.sections[k - 1].airfoil : surf.sections[k].airfoil;
        acc += L;
    }
    return surf.sections.back().airfoil;
}
}  // namespace

SectionTotals sectionAt(const LiftingSurface& surf, const std::vector<StructuralMaterial>& materials, double s, double chord,
                        bool outboardSide) {
    SectionTotals t;
    if (!surf.structure) return t;
    const Airfoil& af = airfoilAt(surf, s);
    for (const auto& m : surf.structure->members) {
        const bool in = outboardSide ? (s >= m.sStart - 1e-12 && s < m.sEnd - 1e-12) : (s > m.sStart + 1e-12 && s <= m.sEnd + 1e-12);
        if (!in) continue;
        t.members.push_back(memberSection(m, materials, chord, af));
    }
    // общая нейтральная ось по E·A (элементы, несущие изгиб); без EA (Explicit) — ось первого изгибного элемента
    double ea = 0, eax = 0, eaz = 0;
    for (const auto& ms : t.members) {
        ea += ms.EA;
        eax += ms.EA * ms.xM;
        eaz += ms.EA * ms.zM;
    }
    if (ea > 0) {
        t.xNA = eax / ea;
        t.zNA = eaz / ea;
    } else {
        for (const auto& ms : t.members)
            if (ms.EI > 0) {
                t.xNA = ms.xM;
                t.zNA = ms.zM;
                break;
            }
    }
    double mx = 0;
    for (const auto& ms : t.members) {
        t.EI += ms.EI + ms.EA * std::pow(ms.zM - t.zNA, 2);
        t.EIc += ms.EIc + ms.EA * std::pow(ms.xM - t.xNA, 2);
        t.GJ += ms.GJ;
        t.mass += ms.mass;
        mx += ms.mass * ms.xc;
    }
    t.xcCg = t.mass > 0 ? mx / t.mass : 0;
    double mz = 0;
    for (const auto& ms : t.members) mz += ms.mass * ms.zM;
    const double zCg = t.mass > 0 ? mz / t.mass : 0;
    for (const auto& ms : t.members)
        t.Icg += ms.Icg + ms.mass * (std::pow((ms.xc - t.xcCg) * chord, 2) + std::pow(ms.zM - zCg, 2));
    return t;
}

double elasticAxisFor(const LiftingSurface& surf, const std::vector<StructuralMaterial>& materials) {
    if (!surf.structure) throw std::runtime_error("поверхность " + surf.id + ": нет structure");
    if (surf.structure->elasticAxisXc >= 0) return surf.structure->elasticAxisXc;
    double s0 = 1e30;
    for (const auto& m : surf.structure->members) s0 = std::min(s0, m.sStart);
    if (s0 > 1e29) throw std::runtime_error("поверхность " + surf.id + ": structure без силовых элементов");
    const double c = surf.sections.empty() ? 1.0 : surf.sections.front().chord;
    const SectionTotals t = sectionAt(surf, materials, s0, c, true);
    double ei = 0, x = 0;
    for (const auto& ms : t.members) {
        ei += ms.EI;
        x += ms.EI * ms.xc;
    }
    if (!(ei > 0)) throw std::runtime_error("поверхность " + surf.id + ": у корня нет элемента, несущего изгиб");
    return x / ei;
}

// ---------------------------------------------------------------------------------------------
std::size_t BeamHalf::elementAt(double s) const {
    if (el.empty()) return 0;
    for (std::size_t e = 0; e < el.size(); ++e)
        if (s < el[e].s1) return e;
    return el.size() - 1;
}

namespace {
// Точка упругой оси по s: линейно между центрами полос, на краях — продолжение крайних отрезков.
Vec3 axisFromStrips(const std::vector<LoadStrip>& st, double s) {
    if (st.empty()) return Vec3{};
    if (s <= st.front().s) {
        // к корню — продолжение первого отрезка между полосами (rootPoint из loads построен по стреловидности ПК
        // и дал бы излом оси у корня); одна полоса — по её направлению размаха
        const LoadStrip& a = st.front();
        if (st.size() == 1) return a.axisPoint + a.eSpan * (s - a.s);
        const LoadStrip& b = st[1];
        return a.axisPoint + (b.axisPoint - a.axisPoint) * ((s - a.s) / std::max(b.s - a.s, 1e-15));
    }
    for (std::size_t k = 1; k < st.size(); ++k)
        if (s <= st[k].s) {
            const double t = (s - st[k - 1].s) / std::max(st[k].s - st[k - 1].s, 1e-15);
            return st[k - 1].axisPoint + (st[k].axisPoint - st[k - 1].axisPoint) * t;
        }
    if (st.size() == 1) return st.back().axisPoint + st.back().eSpan * (s - st.back().s);
    const LoadStrip &a = st[st.size() - 2], &b = st.back();
    return b.axisPoint + (b.axisPoint - a.axisPoint) * ((s - b.s) / std::max(b.s - a.s, 1e-15));
}
}  // namespace

Vec3 BeamHalf::axisAt(double s) const {
    if (el.empty()) return rootPoint;
    const std::size_t e = elementAt(s);
    const BeamElement& E = el[e];
    const double t = clampd((s - E.s0) / std::max(E.s1 - E.s0, 1e-15), 0.0, 1.0);
    return E.A + (E.B - E.A) * t;
}

void BeamHalf::locate(const Vec3& P, std::size_t& e, double& xi) const {
    double best = 1e300;
    e = 0;
    xi = 0;
    for (std::size_t k = 0; k < el.size(); ++k) {
        const Vec3 d = el[k].B - el[k].A;
        const double t = clampd((P - el[k].A).dot(d) / std::max(d.dot(d), 1e-30), 0.0, 1.0);
        const double dist = (P - (el[k].A + d * t)).norm();
        if (dist < best - 1e-12) {
            best = dist;
            e = k;
            xi = t;
        }
    }
}

double BeamHalf::chordAt(double s) const {
    if (strips.empty()) return 0;
    if (strips.size() == 1) return strips.front().chord;
    std::size_t i = 1;
    while (i + 1 < strips.size() && strips[i].s < s) ++i;
    const LoadStrip &a = strips[i - 1], &b = strips[i];
    return a.chord + (b.chord - a.chord) * (s - a.s) / std::max(b.s - a.s, 1e-12);  // с экстраполяцией на краях
}

int beamDof(std::size_t e, int local) {
    const int node = static_cast<int>(e) + (local >= 3 ? 1 : 0);
    if (node == 0) return -1;
    return 3 * (node - 1) + (local % 3);
}

void beamInterpolation(const BeamHalf& b, std::size_t e, double xiIn, double T[3][6]) {
    const double l = b.el[e].len, x = clampd(xiIn, 0.0, 1.0);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 6; ++j) T[i][j] = 0;
    // w
    T[0][0] = 1 - 3 * x * x + 2 * x * x * x;
    T[0][1] = l * (x - 2 * x * x + x * x * x);
    T[0][3] = 3 * x * x - 2 * x * x * x;
    T[0][4] = l * (-x * x + x * x * x);
    // θ = dw/dℓ
    T[1][0] = (-6 * x + 6 * x * x) / l;
    T[1][1] = 1 - 4 * x + 3 * x * x;
    T[1][3] = (6 * x - 6 * x * x) / l;
    T[1][4] = -2 * x + 3 * x * x;
    // φ
    T[2][2] = 1 - x;
    T[2][5] = x;
}

namespace {
// Кинематика твёрдого тела в точке r от оси: скорости по (ẇ, θ̇, φ̇) и угловые скорости.
void pointKinematics(const BeamElement& E, const Vec3& r, Vec3 v[3], Vec3 om[3]) {
    v[0] = E.eN;
    v[1] = E.eB.cross(r);
    v[2] = E.eT.cross(r);
    om[0] = Vec3{};
    om[1] = E.eB;
    om[2] = E.eT;
}
Vec3 mul(const Mat3& I, const Vec3& a) {
    return {I[0][0] * a.x + I[0][1] * a.y + I[0][2] * a.z, I[1][0] * a.x + I[1][1] * a.y + I[1][2] * a.z,
            I[2][0] * a.x + I[2][1] * a.y + I[2][2] * a.z};
}

void addPointMassAt(const BeamHalf& b, Matrix& Mf, std::size_t e, double xi, const Vec3& P, double m, const Mat3& I) {
    const BeamElement& E = b.el[e];
    const Vec3 r = P - (E.A + (E.B - E.A) * xi);
    Vec3 v[3], om[3];
    pointKinematics(E, r, v, om);
    double mp[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) mp[i][j] = m * v[i].dot(v[j]) + om[i].dot(mul(I, om[j]));
    double T[3][6];
    beamInterpolation(b, e, xi, T);
    const std::size_t base = 3 * e;  // полные DOF: узел e → 3e
    for (int a = 0; a < 6; ++a)
        for (int c = 0; c < 6; ++c) {
            double sum = 0;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) sum += T[i][a] * mp[i][j] * T[j][c];
            Mf(base + static_cast<std::size_t>(a), base + static_cast<std::size_t>(c)) += sum;
        }
}

void addPointLoad(const BeamHalf& b, std::vector<double>& Q, const Vec3& P, const Vec3& F, const Vec3& Mo) {
    std::size_t e;
    double xi;
    b.locate(P, e, xi);
    const BeamElement& E = b.el[e];
    const Vec3 r = P - (E.A + (E.B - E.A) * xi);
    Vec3 v[3], om[3];
    pointKinematics(E, r, v, om);
    double g[3];
    for (int i = 0; i < 3; ++i) g[i] = F.dot(v[i]) + Mo.dot(om[i]);
    double T[3][6];
    beamInterpolation(b, e, xi, T);
    for (int a = 0; a < 6; ++a)
        for (int i = 0; i < 3; ++i) Q[3 * e + static_cast<std::size_t>(a)] += T[i][a] * g[i];
}

Matrix dropRoot(const Matrix& F) {
    const std::size_t n = F.rows() - 3;
    Matrix R(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) R(i, j) = F(i + 3, j + 3);
    return R;
}
}  // namespace

BeamHalf buildBeam(const LoadsHalf& half, const LiftingSurface& surf, const std::vector<StructuralMaterial>& materials,
                   const BeamOptions& opt) {
    if (!surf.structure) throw std::runtime_error("поверхность " + surf.id + ": нет structure");
    if (half.strips.empty()) throw std::runtime_error("половина " + half.key + ": нет полос");
    BeamHalf b;
    b.key = half.key;
    b.surfaceId = half.surfaceId;
    b.side = half.side;
    b.xea = elasticAxisFor(surf, materials);
    b.strips = half.strips;
    std::sort(b.strips.begin(), b.strips.end(), [](const LoadStrip& a, const LoadStrip& c) { return a.s < c.s; });
    b.rootPoint = half.rootPoint;
    // длина половины по s — по сечениям, как spanCoord в VLM (√(Δy² + Δz²)); края полос — середины между центрами
    // соседних полос (у скошенной полосы |B − A| больше шага по s, края по ширине не стыкуются)
    double L = 0;
    for (std::size_t k = 1; k < surf.sections.size(); ++k) {
        const Vec3 d = surf.sections[k].leadingEdge - surf.sections[k - 1].leadingEdge;
        L += std::hypot(d.y, d.z);
    }
    if (!(L > b.strips.back().s)) L = b.strips.back().s + 0.5 * b.strips.back().width;
    std::vector<double> s{0.0, L};
    for (std::size_t k = 0; k + 1 < b.strips.size(); ++k) s.push_back(0.5 * (b.strips[k].s + b.strips[k + 1].s));
    for (const auto& m : surf.structure->members) {
        s.push_back(m.sStart);
        s.push_back(m.sEnd);
    }
    for (double& v : s) v = clampd(v, 0.0, L);
    std::sort(s.begin(), s.end());
    // узлы ближе 1e-4·L сливаются (границы элементов, заданные в мм, и края полос с округлением); конец — точно L
    const double tol = 1e-4 * std::max(L, 1e-3);
    std::vector<double> nodes;
    for (double v : s)
        if (nodes.empty() || v - nodes.back() > tol) nodes.push_back(v);
    if (nodes.size() < 2) nodes.push_back(L);
    nodes.back() = L;
    if (opt.maxElementLength > 0) {
        std::vector<double> fine{nodes.front()};
        for (std::size_t i = 1; i < nodes.size(); ++i) {
            const int k = std::max(1, static_cast<int>(std::ceil((nodes[i] - nodes[i - 1]) / opt.maxElementLength - 1e-9)));
            for (int j = 1; j <= k; ++j) fine.push_back(nodes[i - 1] + (nodes[i] - nodes[i - 1]) * j / k);
        }
        nodes = fine;
    }
    b.node = nodes;
    const std::size_t nn = nodes.size();
    // элементы — отрезки упругой оси в пространстве (длина — по оси, не по s)
    for (std::size_t e = 0; e + 1 < nn; ++e) {
        BeamElement E;
        E.s0 = nodes[e];
        E.s1 = nodes[e + 1];
        E.A = axisFromStrips(b.strips, E.s0);
        E.B = axisFromStrips(b.strips, E.s1);
        E.len = (E.B - E.A).norm();
        if (!(E.len > 0)) throw std::runtime_error("половина " + half.key + ": нулевой элемент балки");
        E.eS = (E.B - E.A) / E.len;
        const double sm = 0.5 * (E.s0 + E.s1);
        std::size_t k = 0;
        while (k + 1 < b.strips.size() && sm > 0.5 * (b.strips[k].s + b.strips[k + 1].s)) ++k;
        const LoadStrip& st = b.strips[k];
        E.eN = (st.eNormal - E.eS * st.eNormal.dot(E.eS)).normalized();
        E.eC = (st.eChord - E.eS * st.eChord.dot(E.eS) - E.eN * st.eChord.dot(E.eN)).normalized();
        E.eT = E.eN.cross(E.eC).normalized();
        E.eB = E.eS.cross(E.eN).normalized();
        b.el.push_back(E);
    }
    for (auto& E : b.el) {
        const double sm = 0.5 * (E.s0 + E.s1);
        E.chord = b.chordAt(sm);
        E.sec = sectionAt(surf, materials, sm, E.chord, true);
    }
    // законцовка за концом изгибного элемента (лонжерон короче консоли): жёсткое продолжение балки — её силы и
    // массы ставятся на конец лонжерона со своим плечом (locate зажимает ξ = 1)
    while (b.el.size() > 1 && !(b.el.back().sec.EI > 0)) {
        b.rigidTip += b.el.back().s1 - b.el.back().s0;
        b.el.pop_back();
        b.node.pop_back();
    }
    if (b.rigidTip > 0) {
        char buf[240];
        std::snprintf(buf, sizeof buf, "%s: за концом изгибного элемента (s = %.3f м) %.1f мм консоли — жёсткая законцовка", half.key.c_str(),
                      b.node.back(), 1e3 * b.rigidTip);
        b.notes.push_back(buf);
    }
    {
        // излом оси: модель «развёрнутая» — изгиб и кручение на изломе не перемешиваются (точно для прямой оси)
        double worst = 0, sAt = 0;
        for (std::size_t e = 1; e < b.el.size(); ++e) {
            const double a = std::acos(std::min(1.0, std::max(-1.0, b.el[e - 1].eS.dot(b.el[e].eS)))) * 180 / kPi;
            if (a > worst) {
                worst = a;
                sAt = b.el[e].s0;
            }
        }
        if (worst > 5) {
            char buf[300];
            std::snprintf(buf, sizeof buf,
                          "%s: излом упругой оси %.1f° на s = %.3f м — модель развёрнутая (изгиб и кручение на изломе не "
                          "перемешиваются), результаты у излома приближённые",
                          half.key.c_str(), worst, sAt);
            b.notes.push_back(buf);
        }
    }
    for (auto& E : b.el) {
        if (!(E.sec.EI > 0) || !(E.sec.GJ > 0)) {
            char buf[240];
            std::snprintf(buf, sizeof buf, "поверхность %s: на участке s %.4f…%.4f м нет элемента, несущего %s", surf.id.c_str(), E.s0,
                          E.s1, E.sec.EI > 0 ? "кручение" : "изгиб");
            throw std::runtime_error(buf);
        }
    }
    // жёсткость и масса
    const std::size_t nf = 3 * b.node.size();
    Matrix Kf(nf, nf), Mf(nf, nf);
    for (std::size_t e = 0; e < b.el.size(); ++e) {
        const BeamElement& E = b.el[e];
        const double l = E.len, EI = E.sec.EI, GJ = E.sec.GJ;
        const std::size_t w0 = 3 * e, t0 = w0 + 1, p0 = w0 + 2, w1 = w0 + 3, t1 = w0 + 4, p1 = w0 + 5;
        const std::size_t bi[4] = {w0, t0, w1, t1};
        const double kb[4][4] = {{12, 6 * l, -12, 6 * l}, {6 * l, 4 * l * l, -6 * l, 2 * l * l}, {-12, -6 * l, 12, -6 * l},
                                 {6 * l, 2 * l * l, -6 * l, 4 * l * l}};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) Kf(bi[i], bi[j]) += EI / (l * l * l) * kb[i][j];
        Kf(p0, p0) += GJ / l;
        Kf(p1, p1) += GJ / l;
        Kf(p0, p1) -= GJ / l;
        Kf(p1, p0) -= GJ / l;
        if (surf.structure->massFromMembers && (E.sec.mass > 0 || E.sec.Icg > 0)) {
            // погонная масса в ЦТ (xcCg) и момент инерции кручения вокруг него: квадратура Гаусса, 4 точки
            static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
            static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
            for (int g = 0; g < 4; ++g) {
                const double xi = 0.5 * (1 + gx[g]);
                const double c = b.chordAt(E.s0 + xi * (E.s1 - E.s0));
                const Vec3 P = E.A + (E.B - E.A) * xi + E.eC * ((E.sec.xcCg - b.xea) * c);
                const double wgt = 0.5 * l * gw[g];
                const double et[3] = {E.eT.x, E.eT.y, E.eT.z};
                Mat3 Iw{};  // I_cg·eT·eTᵀ на вес точки
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) Iw[i][j] = E.sec.Icg * et[i] * et[j] * wgt;
                addPointMassAt(b, Mf, e, xi, P, E.sec.mass * wgt, Iw);
                b.massTotal += E.sec.mass * wgt;
            }
        }
    }
    for (const auto& m : half.masses) {
        if (!(m.mass > 0)) continue;
        std::size_t e;
        double xi;
        b.locate(m.point, e, xi);
        addPointMassAt(b, Mf, e, xi, m.point, m.mass, m.inertia);
        b.massTotal += m.mass;
    }
    b.Kfull = Kf;
    b.K = dropRoot(Kf);
    b.M = dropRoot(Mf);
    return b;
}

BeamStatic beamStatic(const BeamHalf& b, const LoadsHalf& half) {
    BeamStatic r;
    const std::size_t nf = 3 * b.node.size();
    std::vector<double> Q(nf, 0.0);
    for (const auto& l : half.strips) addPointLoad(b, Q, l.forcePoint, l.force, l.moment);
    for (const auto& p : half.loads) addPointLoad(b, Q, p.point, p.force, p.moment);
    {
        const BeamElement& E0 = b.el.front();
        Vec3 F, M;
        auto add = [&](const Vec3& P, const Vec3& f, const Vec3& m) {
            F += f;
            M += (P - E0.A).cross(f) + m;
        };
        for (const auto& l : half.strips) add(l.forcePoint, l.force, l.moment);
        for (const auto& p : half.loads) add(p.point, p.force, p.moment);
        r.appliedRootShear = F.dot(E0.eN);
        r.appliedRootBending = M.dot(E0.eB);
        r.appliedRootTorsion = M.dot(E0.eT);
    }
    LU lu(b.K);
    if (lu.singular()) throw std::runtime_error("балка " + b.key + ": матрица жёсткости вырождена");
    std::vector<double> qf(Q.begin() + 3, Q.end());
    r.u = lu.solve(qf);
    std::vector<double> uf(nf, 0.0);
    std::copy(r.u.begin(), r.u.end(), uf.begin() + 3);
    double R[3] = {0, 0, 0};
    for (int i = 0; i < 3; ++i) {
        double v = 0;
        for (std::size_t j = 0; j < nf; ++j) v += b.Kfull(static_cast<std::size_t>(i), j) * uf[j];
        R[i] = v - Q[static_cast<std::size_t>(i)];
    }
    r.rootShear = -R[0];
    r.rootBending = -R[1];
    r.rootTorsion = -R[2];
    for (std::size_t i = 0; i < b.node.size(); ++i) {
        r.w.push_back(uf[3 * i]);
        r.theta.push_back(uf[3 * i + 1]);
        r.phi.push_back(uf[3 * i + 2]);
        r.maxAbsW = std::max(r.maxAbsW, std::fabs(uf[3 * i]));
        r.maxAbsPhiDeg = std::max(r.maxAbsPhiDeg, std::fabs(uf[3 * i + 2]) * 180 / kPi);
    }
    r.tipW = r.w.back();
    r.tipPhiDeg = r.phi.back() * 180 / kPi;
    return r;
}

std::vector<BeamMode> beamModes(const BeamHalf& b, int nModes) {
    std::vector<double> w2;
    Matrix X;
    if (!generalizedSymmetricEigen(b.K, b.M, w2, X)) throw std::runtime_error("балка " + b.key + ": K не положительно определённа");
    std::vector<BeamMode> out;
    for (std::size_t k = 0; k < w2.size() && static_cast<int>(k) < nModes; ++k) {
        BeamMode m;
        m.omega = std::sqrt(std::max(w2[k], 0.0));
        m.freqHz = m.omega / (2 * kPi);
        m.q.resize(b.ndof());
        for (std::size_t i = 0; i < b.ndof(); ++i) m.q[i] = X(i, k);
        double ut = 0;
        for (std::size_t e = 0; e < b.el.size(); ++e) {
            const int d0 = beamDof(e, 2), d1 = beamDof(e, 5);
            const double p0 = d0 < 0 ? 0 : m.q[static_cast<std::size_t>(d0)], p1 = m.q[static_cast<std::size_t>(d1)];
            ut += 0.5 * b.el[e].sec.GJ / b.el[e].len * (p1 - p0) * (p1 - p0);
        }
        m.torsionEnergyFraction = w2[k] > 0 ? ut / (0.5 * w2[k]) : 0;
        m.tipW = m.q[b.ndof() - 3];
        m.tipPhi = m.q[b.ndof() - 1];
        out.push_back(std::move(m));
    }
    return out;
}

}  // namespace vtol::physics
