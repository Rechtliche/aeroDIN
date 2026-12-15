#include "vtol/geom/lattice.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

#include "vtol/geom/airfoil.hpp"
#include "vtol/geom/pose.hpp"

namespace vtol::geom {

namespace {

double dist(Spacing sp, double t) {
    switch (sp) {
        case Spacing::Uniform: return t;
        case Spacing::Cosine: return 0.5 * (1 - std::cos(kPi * t));
        case Spacing::Sine: return std::sin(0.5 * kPi * t);
    }
    return t;
}

// Ось размаха сегмента в плоскости y-z (для поворота хорды на установку).
Vec3 spanAxis(const WingSection& a, const WingSection& b) {
    Vec3 d{0, b.leadingEdge.y - a.leadingEdge.y, b.leadingEdge.z - a.leadingEdge.z};
    if (d.norm() < 1e-12) return {0, 1, 0};
    return d.normalized();
}

struct Station {
    Vec3 le;
    Vec3 chordVec;  // от LE к TE
    double chord, incidenceDeg, eta;
    Vec3 axis;      // ось размаха (наружу)
    std::string airfoil;
};

Station interpStation(const LiftingSurface& s, size_t seg, double t, double etaA, double etaB) {
    const auto& A = s.sections[seg];
    const auto& B = s.sections[seg + 1];
    Station st;
    st.le = A.leadingEdge + (B.leadingEdge - A.leadingEdge) * t;
    st.chord = A.chord + (B.chord - A.chord) * t;
    st.incidenceDeg = A.incidenceDeg + (B.incidenceDeg - A.incidenceDeg) * t;
    st.axis = spanAxis(A, B);
    st.eta = etaA + (etaB - etaA) * t;
    st.chordVec = mul(rotation(st.axis, deg2rad(st.incidenceDeg)), Vec3{st.chord, 0, 0});
    st.airfoil = (t < 0.5 ? A : B).airfoil.name;
    return st;
}

// Профиль на относительном размахе eta: сегмент, где лежит eta, затем ближайшее сечение.
std::string stripAirfoil(const LiftingSurface& s, const SpanParam& sp, double eta) {
    double acc = 0;
    for (size_t seg = 0; seg < sp.segLength.size(); ++seg) {
        double e0 = acc / sp.total;
        acc += sp.segLength[seg];
        double e1 = acc / sp.total;
        if (eta <= e1 + 1e-12 || seg + 1 == sp.segLength.size()) {
            double t = e1 > e0 ? (eta - e0) / (e1 - e0) : 0.0;
            return (t < 0.5 ? s.sections[seg] : s.sections[seg + 1]).airfoil.name;
        }
    }
    return s.sections.front().airfoil.name;
}

Vec3 mirror(const Vec3& p) { return {p.x, -p.y, p.z}; }

std::vector<double> chordNodes(const LiftingSurface& s, const LatticeOptions& opt) {
    std::set<double> hinges;
    if (opt.hingeBreak)
        for (const auto& c : s.controls)
            if (c.hingeChordFrac > 0.02 && c.hingeChordFrac < 0.98) hinges.insert(c.hingeChordFrac);
    std::vector<double> u;
    int n = std::max(1, opt.nChord);
    if (hinges.size() == 1 && n >= 2) {
        double h = *hinges.begin();
        int nf = std::clamp(int(std::lround(n * h)), 1, n - 1), na = n - nf;
        for (int i = 0; i <= nf; ++i) u.push_back(h * dist(opt.chordSpacing, double(i) / nf));
        for (int i = 1; i <= na; ++i) u.push_back(h + (1 - h) * dist(opt.chordSpacing, double(i) / na));
    } else {
        for (int i = 0; i <= n; ++i) u.push_back(dist(opt.chordSpacing, double(i) / n));
    }
    return u;
}

}  // namespace

SpanParam spanParam(const LiftingSurface& s) {
    SpanParam p;
    for (size_t i = 0; i + 1 < s.sections.size(); ++i) {
        const Vec3 &a = s.sections[i].leadingEdge, &b = s.sections[i + 1].leadingEdge;
        double l = std::hypot(b.y - a.y, b.z - a.z);
        p.segLength.push_back(l);
        p.total += l;
    }
    return p;
}

// Станции по размаху. Cosine у зеркальной поверхности = косинусное по полному размаху
// (сгущение к концу и без лишнего сгущения у оси симметрии), т. е. Sine на половине.
static std::vector<Station> spanStations(const LiftingSurface& s, const SpanParam& sp, int nSpan, Spacing spacing) {
    if (spacing == Spacing::Cosine && s.mirrorY) spacing = Spacing::Sine;
    int n = std::max(1, nSpan);
    std::vector<double> secEta{0.0};
    double acc = 0;
    for (double l : sp.segLength) { acc += l; secEta.push_back(acc / sp.total); }
    std::vector<double> eta;
    for (int j = 0; j <= n; ++j) eta.push_back(dist(spacing, double(j) / n));
    // Изломы: заменить ближайший узел на точное значение излома
    for (size_t k = 1; k + 1 < secEta.size(); ++k) {
        auto it = std::min_element(eta.begin(), eta.end(),
                                   [&](double a, double b) { return std::fabs(a - secEta[k]) < std::fabs(b - secEta[k]); });
        *it = secEta[k];
    }
    std::sort(eta.begin(), eta.end());
    eta.erase(std::unique(eta.begin(), eta.end(), [](double a, double b) { return std::fabs(a - b) < 1e-9; }), eta.end());
    std::vector<Station> st;
    for (double e : eta) {
        size_t seg = 0;
        while (seg + 2 < secEta.size() && e > secEta[seg + 1] + 1e-12) ++seg;
        double t = (e - secEta[seg]) / (secEta[seg + 1] - secEta[seg]);
        st.push_back(interpStation(s, seg, std::clamp(t, 0.0, 1.0), secEta[seg], secEta[seg + 1]));
    }
    return st;
}

VortexLattice buildLattice(const LiftingSurface& s, const LatticeOptions& opt, int surfaceIndex) {
    if (s.sections.size() < 2) throw std::invalid_argument("Поверхность \"" + s.id + "\": нужно >= 2 сечений");
    VortexLattice lat;
    lat.surfaceNames.push_back(s.id);
    SpanParam sp = spanParam(s);
    if (sp.total <= 0) throw std::invalid_argument("Поверхность \"" + s.id + "\": нулевой размах");
    const std::vector<double> u = chordNodes(s, opt);
    const int nc = int(u.size()) - 1;

    // Станции по размаху (правая половина) — по закону сгущения в целом по полуразмаху,
    // с обязательными узлами в изломах (сечениях).
    std::vector<Station> st = spanStations(s, sp, opt.nSpan, opt.spanSpacing);

    auto makeHalf = [&](bool left) {
        int stripBase = int(lat.strips.size());
        for (size_t j = 0; j + 1 < st.size(); ++j) {
            const Station &a = st[j], &b = st[j + 1];
            double etaMid = 0.5 * (a.eta + b.eta);
            LatticeStrip strip;
            strip.surface = surfaceIndex;
            Vec3 leM = (a.le + b.le) * 0.5, teM = (a.le + a.chordVec + b.le + b.chordVec) * 0.5;
            strip.le = left ? mirror(leM) : leM;
            strip.te = left ? mirror(teM) : teM;
            strip.chord = 0.5 * (a.chord + b.chord);
            strip.width = std::hypot(b.le.y - a.le.y, b.le.z - a.le.z);
            strip.yCenter = (left ? -1 : 1) * etaMid * sp.total;
            // Профиль полосы — по её сегменту и ближайшему сечению (то же правило, что interpStation).
            strip.airfoil = stripAirfoil(s, sp, etaMid);
            strip.twistDeg = 0.5 * (a.incidenceDeg + b.incidenceDeg);
            int stripIdx = int(lat.strips.size());
            lat.strips.push_back(strip);


            for (int i = 0; i < nc; ++i) {
                Vec3 p0 = a.le + a.chordVec * u[size_t(i)];      // LE внутр.
                Vec3 p1 = b.le + b.chordVec * u[size_t(i)];      // LE внешн.
                Vec3 p2 = b.le + b.chordVec * u[size_t(i + 1)];  // TE внешн.
                Vec3 p3 = a.le + a.chordVec * u[size_t(i + 1)];  // TE внутр.
                LatticePanel P;
                Vec3 va = p0 + (p3 - p0) * 0.25, vb = p1 + (p2 - p1) * 0.25;
                Vec3 ctl = (p0 + (p3 - p0) * 0.75 + p1 + (p2 - p1) * 0.75) * 0.5;
                Vec3 chordDir = ((p3 + p2) - (p0 + p1)) * 0.5;
                Vec3 spanDir = ((p1 + p2) - (p0 + p3)) * 0.5;
                Vec3 n = cross(chordDir, spanDir).normalized();
                P.area = 0.5 * cross(p2 - p0, p1 - p3).norm();
                if (left) {
                    P.corners = {mirror(p0), mirror(p1), mirror(p2), mirror(p3)};
                    P.vortexA = mirror(vb);  // A->B в сторону +y
                    P.vortexB = mirror(va);
                    P.control = mirror(ctl);
                    P.normal = mirror(n);
                } else {
                    P.corners = {p0, p1, p2, p3};
                    P.vortexA = va;
                    P.vortexB = vb;
                    P.control = ctl;
                    P.normal = n;
                }
                P.strip = stripIdx;
                P.chordIndex = i;
                P.surface = surfaceIndex;
                P.trailingEdge = (i == nc - 1);
                double uc = 0.5 * (u[size_t(i)] + u[size_t(i + 1)]);
                P.eta = etaMid;
                P.xc = uc;
                P.control_surface = -1;
                for (size_t c = 0; c < s.controls.size(); ++c)
                    if (etaMid >= s.controls[c].etaStart && etaMid <= s.controls[c].etaEnd &&
                        uc >= s.controls[c].hingeChordFrac) { P.control_surface = int(c); break; }
                lat.panels.push_back(P);
            }
        }
        (void)stripBase;
    };
    makeHalf(false);
    if (s.mirrorY) makeHalf(true);
    return lat;
}

VortexLattice buildLattice(const Aircraft& ac, const LatticeOptions& opt) {
    VortexLattice all;
    for (size_t i = 0; i < ac.surfaces.size(); ++i) {
        VortexLattice l = buildLattice(ac.surfaces[i], opt, int(i));
        int stripBase = int(all.strips.size());
        for (auto p : l.panels) {
            p.strip += stripBase;
            all.panels.push_back(p);
        }
        all.strips.insert(all.strips.end(), l.strips.begin(), l.strips.end());
        all.surfaceNames.push_back(ac.surfaces[i].id);
    }
    return all;
}

double controlDeflectionDeg(const ControlSurface& c, const std::map<std::string, double>& cmd, bool leftHalf) {
    auto get = [&](const std::string& k, double& v) {
        auto it = cmd.find(k);
        if (it == cmd.end()) return false;
        v = it->second;
        return true;
    };
    double uSym = 0, uAnti = 0, plain = 0;
    get(c.name + "_sym", uSym);
    get(c.name + "_anti", uAnti);
    if (get(c.name, plain)) {
        if (c.gainSym != 0) uSym = plain;
        else uAnti = plain;
    }
    double d = c.gainSym * uSym + (leftHalf ? -1 : 1) * c.gainAnti * uAnti;
    return std::clamp(d, c.minDeg, c.maxDeg);
}

std::vector<double> applyControls(VortexLattice& lat, const Aircraft& ac, const std::map<std::string, double>& cmd) {
    // Несколько рулей на одной панели (elevator + rudder из AVL) складываются.
    std::vector<double> defl(lat.panels.size(), 0.0);
    for (size_t k = 0; k < lat.panels.size(); ++k) {
        auto& P = lat.panels[k];
        if (P.surface < 0 || size_t(P.surface) >= ac.surfaces.size()) continue;
        const auto& surf = ac.surfaces[size_t(P.surface)];
        bool left = surf.mirrorY && P.control.y < 0;
        double d = 0;
        for (const auto& c : surf.controls)
            if (P.eta >= c.etaStart && P.eta <= c.etaEnd && P.xc >= c.hingeChordFrac)
                d += controlDeflectionDeg(c, cmd, left);
        defl[k] = d;
        if (d == 0) continue;
        // Ось шарнира ≈ направление присоединённого вихря A->B (+y на обеих половинах):
        // поворот нормали на +δ вокруг неё отклоняет заднюю кромку вниз (от нормали).
        Vec3 axis = (P.vortexB - P.vortexA).normalized();
        P.normal = mul(rotation(axis, deg2rad(d)), P.normal);
    }
    return defl;
}

SurfaceMesh buildSurfaceSkin(const LiftingSurface& s, int nChordPts, int nSpan, const std::string& airfoilDir) {
    (void)airfoilDir;
    SurfaceMesh m;
    m.groupNames = {s.id};
    if (s.sections.size() < 2) return m;
    // Профили сечений, перепанелированные на одинаковое число точек.
    std::vector<AirfoilShape> af;
    for (const auto& sec : s.sections) af.push_back(AirfoilShape::fromContract(sec.airfoil, 2 * nChordPts).repanel(2 * nChordPts));
    SpanParam sp = spanParam(s);
    int npts = 2 * nChordPts + 1;

    auto buildHalf = [&](bool left) {
        std::vector<std::vector<int>> rings;
        std::vector<Station> stations = spanStations(s, sp, nSpan, Spacing::Cosine);
        std::vector<double> secEta{0.0};
        double acc = 0;
        for (double l : sp.segLength) { acc += l; secEta.push_back(acc / sp.total); }
        {
            for (const Station& st : stations) {
                size_t seg = 0;
                while (seg + 2 < secEta.size() && st.eta > secEta[seg + 1] + 1e-12) ++seg;
                double t = std::clamp((st.eta - secEta[seg]) / (secEta[seg + 1] - secEta[seg]), 0.0, 1.0);
                Vec3 up = cross(st.chordVec, st.axis).normalized();  // «вверх» профиля
                Vec3 cx = st.chordVec * (1.0 / st.chord);
                std::vector<int> ring;
                const auto& A = af[seg].points();
                const auto& B = af[seg + 1].points();
                for (int k = 0; k < npts; ++k) {
                    double x = A[size_t(k)].x + (B[size_t(k)].x - A[size_t(k)].x) * t;
                    double y = A[size_t(k)].y + (B[size_t(k)].y - A[size_t(k)].y) * t;
                    Vec3 p = st.le + cx * (x * st.chord) + up * (y * st.chord);
                    ring.push_back(m.addNode(left ? mirror(p) : p));
                }
                rings.push_back(ring);
            }
        }
        for (size_t j = 0; j + 1 < rings.size(); ++j)
            for (int k = 0; k + 1 < npts; ++k) {
                int a = rings[j][size_t(k)], b = rings[j][size_t(k + 1)], c = rings[j + 1][size_t(k + 1)],
                    d = rings[j + 1][size_t(k)];
                // Обход Selig (верх: TE->LE) и рост размаха дают нормаль наружу для правой половины
                if (left) m.addQuad(a, b, c, d); else m.addQuad(a, d, c, b);
            }
        // Концевая крышка: веер от средней точки
        const auto& tip = rings.back();
        Vec3 c;
        for (int idx : tip) c += m.nodes[size_t(idx)];
        int ci = m.addNode(c / double(tip.size()));
        for (int k = 0; k + 1 < npts; ++k) {
            if (left) m.addTri(ci, tip[size_t(k)], tip[size_t(k + 1)]);
            else m.addTri(ci, tip[size_t(k + 1)], tip[size_t(k)]);
        }
        if (!s.mirrorY) {  // корневая крышка, если поверхность не зеркалится
            const auto& root = rings.front();
            Vec3 c0;
            for (int idx : root) c0 += m.nodes[size_t(idx)];
            int c0i = m.addNode(c0 / double(root.size()));
            for (int k = 0; k + 1 < npts; ++k) m.addTri(c0i, root[size_t(k)], root[size_t(k + 1)]);
        }
    };
    buildHalf(false);
    if (s.mirrorY) buildHalf(true);
    return m;
}

SurfaceMesh buildBodySkin(const Body& b, int nAround) {
    SurfaceMesh m;
    m.groupNames = {b.id};
    if (b.stations.size() < 2) return m;
    // Точки сечения обходятся одинаково для всех форм: от верха вправо (y > 0) вниз и обратно,
    // так что при x назад нормали граней смотрят наружу.
    auto ring = [&](const BodyStation& s) {
        std::vector<Vec3> p;
        double w = std::max(0.0, s.halfWidth);
        double zc = 0.5 * (s.zTop + s.zBottom), h = std::max(0.0, 0.5 * (s.zTop - s.zBottom));
        switch (b.shape) {
            case SectionShape::Octagon: {
                double c = std::min({s.chamfer, w, h});
                double zt = s.zTop, zb = s.zBottom;
                p = {{s.x, w - c, zt}, {s.x, w, zt - c}, {s.x, w, zb + c}, {s.x, w - c, zb},
                     {s.x, -(w - c), zb}, {s.x, -w, zb + c}, {s.x, -w, zt - c}, {s.x, -(w - c), zt}};
                break;
            }
            case SectionShape::Ellipse:
            case SectionShape::SuperEllipse:
            case SectionShape::Revolution: {
                double a = w, bb = (b.shape == SectionShape::Revolution) ? w : h;
                double n = b.shape == SectionShape::SuperEllipse ? std::max(1.0, b.superEllipseExponent) : 2.0;
                int N = std::max(8, nAround);
                for (int k = 0; k < N; ++k) {
                    double t = 2 * kPi * k / N;  // 0 — верх, далее вправо (y > 0)
                    double st = std::sin(t), ct = std::cos(t);
                    double y = a * (st >= 0 ? 1 : -1) * std::pow(std::fabs(st), 2.0 / n);
                    double z = bb * (ct >= 0 ? 1 : -1) * std::pow(std::fabs(ct), 2.0 / n);
                    p.push_back({s.x, y, zc + z});
                }
                break;
            }
        }
        std::vector<int> idx;
        for (auto q : p) idx.push_back(m.addNode(q + b.origin));
        return idx;
    };
    std::vector<std::vector<int>> rings;
    for (const auto& s : b.stations) rings.push_back(ring(s));
    const size_t N = rings.front().size();
    for (size_t j = 0; j + 1 < rings.size(); ++j)
        for (size_t k = 0; k < N; ++k) {
            size_t k1 = (k + 1) % N;
            m.addQuad(rings[j][k], rings[j + 1][k], rings[j + 1][k1], rings[j][k1]);
        }
    m.mergeNodes(1e-9);  // нос/хвост в точку — вырожденные quad станут tri или уйдут
    if (b.mirrorY) {
        SurfaceMesh mm = m;
        for (auto& p : mm.nodes) p.y = -p.y;
        for (auto& f : mm.faces) std::reverse(f.n.begin(), f.n.begin() + f.count());
        m.append(mm);
    }
    return m;
}

VortexLattice buildLattice(const Aircraft& ac, const FlightCondition& fc, const LatticeOptions& opt,
                           std::vector<double>* defl) {
    VortexLattice lat = buildLattice(ac, opt);
    std::vector<double> d = applyControls(lat, ac, fc.controlsDeg);
    for (size_t i = 0; i < ac.surfaces.size(); ++i)
        if (ac.surfaces[i].tilt) transformLattice(lat, surfacePose(ac.surfaces[i], fc), int(i));
    if (defl) *defl = std::move(d);
    return lat;
}

SurfaceMesh buildAircraftSkin(const Aircraft& ac, const FlightCondition& fc, int nChordPts, int nSpan) {
    SurfaceMesh all;
    all.groupNames.clear();
    for (const auto& s : ac.surfaces) {
        SurfaceMesh m = buildSurfaceSkin(s, nChordPts, nSpan);
        if (s.tilt) m.transform(surfacePose(s, fc));
        all.append(m);
    }
    for (const auto& b : ac.bodies) {
        SurfaceMesh m = buildBodySkin(b);
        Transform T = bodyPose(b, ac, fc);
        m.transform(T);
        all.append(m);
    }
    if (all.groupNames.empty()) all.groupNames.push_back("default");
    return all;
}

}  // namespace vtol::geom
