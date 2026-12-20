#include "vtol/physics/vlm.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <mutex>
#include <sstream>

#include "vtol/physics/polardb.hpp"

namespace vtol::physics {

namespace {

constexpr double FOUR_PI = 4 * kPi;

// Отрезок вихря P1→P2 единичной циркуляции, скорость в X (Katz & Plotkin), с ядром.
// Отрезок вихря P1→P2 единичной циркуляции, скорость в X (Katz & Plotkin) со сглаженным ядром
// радиуса rc (поправка знаменателя |r1×r2|² + rc²|r0|², как в AVL/Vatistas n = 1).
Vec3 segment(const Vec3& P1, const Vec3& P2, const Vec3& X, double rc) {
    const Vec3 r1 = X - P1, r2 = X - P2, r0 = P2 - P1;
    const Vec3 c = r1.cross(r2);
    const double l0 = r0.dot(r0);
    const double c2 = c.dot(c) + rc * rc * l0;
    const double n1 = r1.norm(), n2 = r2.norm();
    if (c2 < 1e-14 * (l0 + 1e-12) || n1 < 1e-10 || n2 < 1e-10) return {};
    const double k = r0.dot(r1 / n1 - r2 / n2) / (FOUR_PI * c2);
    return c * k;
}

double sectionArea(const Body& b, const BodyStation& s) {
    const double h = std::max(0.0, s.zTop - s.zBottom), w = 2 * std::max(0.0, s.halfWidth);
    switch (b.shape) {
        case SectionShape::Ellipse: return kPi * 0.25 * w * h;
        case SectionShape::Revolution: return kPi * s.halfWidth * s.halfWidth;
        case SectionShape::SuperEllipse: {
            const double n = std::max(1.0, b.superEllipseExponent);
            return w * h * std::pow(std::tgamma(1 + 1 / n), 2) / std::tgamma(1 + 2 / n);
        }
        case SectionShape::Octagon:
        default: {
            const double c = std::min(s.chamfer, 0.5 * std::min(h, w));
            return std::max(0.0, w * h - 2 * c * c);
        }
    }
}
double sectionPerimeter(const Body& b, const BodyStation& s) {
    const double h = std::max(0.0, s.zTop - s.zBottom), w = 2 * std::max(0.0, s.halfWidth);
    switch (b.shape) {
        case SectionShape::Revolution: return 2 * kPi * s.halfWidth;
        case SectionShape::Ellipse:
        case SectionShape::SuperEllipse: {  // Рамануджан
            const double a = 0.5 * w, c = 0.5 * h;
            return kPi * (3 * (a + c) - std::sqrt((3 * a + c) * (a + 3 * c)));
        }
        case SectionShape::Octagon:
        default: {
            const double c = std::min(s.chamfer, 0.5 * std::min(h, w));
            return 2 * (w - 2 * c) + 2 * (h - 2 * c) + 4 * c * std::sqrt(2.0);
        }
    }
}
double sectionAxisZ(const Body& b, const BodyStation& s) {
    (void)b;
    return 0.5 * (s.zTop + s.zBottom);
}

}  // namespace

Vec3 freestreamDir(double a, double b) {
    return {std::cos(a) * std::cos(b), -std::sin(b), std::sin(a) * std::cos(b)};
}
Vec3 omegaToGeom(const Vec3& pqr) { return {-pqr.x, pqr.y, -pqr.z}; }

Vec3 Slipstream::velocityAt(const Vec3& p) const {
    if (R <= 0 || vi.empty()) return {};
    const Vec3 d3 = p - hub;
    const double d = d3.dot(wakeDir);
    if (d < -2 * R) return {};
    const Vec3 rad = d3 - wakeDir * d;
    const double rho = rad.norm();
    const double k = 1 + d / std::sqrt(d * d + R * R);  // 0…2 (диск = 1)
    double viMean = 0;
    for (double v : vi) viMean += v;
    viMean /= vi.size();
    const double u0 = std::max(throughFlow, 0.1);
    const double Rd = R * std::sqrt(u0 / std::max(u0 + viMean * (k - 1), 0.05 * u0));  // сжатие струи
    const double r0 = rho * R / Rd;
    if (r0 >= 1.05 * R) return {};
    const double edge = r0 <= 0.95 * R ? 1.0 : 0.5 * (1 + std::cos(kPi * (r0 - 0.95 * R) / (0.1 * R)));
    const double x = r0 / R;
    const double v_i = interp1(rR, vi, x), v_t = interp1(rR, vt, x);
    Vec3 out = axis * (-v_i * k * edge);
    if (d > 0 && rho > 1e-6) {
        const Vec3 w = axis * (spin > 0 ? -1.0 : 1.0);  // направление вращения
        const Vec3 et = w.cross(rad / rho);
        out += et * (std::min(k, 2.0) * v_t * std::min(r0 / rho, 3.0) * edge);
    }
    return out;
}

Vec3 OnsetField::at(const Vec3& p) const {
    Vec3 v = vInf - omegaGeom.cross(p - ref);
    for (auto& s : slips) v += s.velocityAt(p);
    return v;
}

// --------------------------------------------------------------------------------------------

namespace {
// Точка P на четырёхугольной панели (углы corners по кругу) с допуском tol: расстояние до плоскости и
// попадание в один из двух треугольников с запасом tol по краям.
bool pointOnPanel(const VlmPanel& p, const Vec3& P, double tol) {
    auto inTri = [&](const Vec3& a, const Vec3& b, const Vec3& c) {
        const Vec3 n = (b - a).cross(c - a);
        const double A2 = n.norm();
        if (A2 < 1e-30) return false;
        const Vec3 u = n * (1.0 / A2);
        if (std::abs((P - a).dot(u)) > tol) return false;
        // расстояние со знаком до каждого ребра в плоскости треугольника
        for (const auto& [e0, e1] : {std::pair{a, b}, std::pair{b, c}, std::pair{c, a}}) {
            const Vec3 e = e1 - e0;
            const double L = e.norm();
            if (L < 1e-30) return false;
            if (u.cross(e).dot(P - e0) / L < -tol) return false;
        }
        return true;
    };
    return inTri(p.corners[0], p.corners[1], p.corners[2]) || inTri(p.corners[0], p.corners[2], p.corners[3]);
}

// Корень зеркальной поверхности на плоскости симметрии, а на корневой хорде стоит другая поверхность
// (киль на ГО): у корня тогда не плоскость симметрии, а стык — разбиение по размаху сгущается и к корню.
bool rootJunction(const Aircraft& ac, std::size_t si) {
    const LiftingSurface& S = ac.surfaces[si];
    if (!S.mirrorY || S.sections.empty()) return false;
    const WingSection& r = S.sections.front();
    const double tol = 1e-3 * r.chord;
    const double x0 = r.leadingEdge.x, x1 = r.leadingEdge.x + r.chord, z = r.leadingEdge.z;
    for (std::size_t k = 0; k < ac.surfaces.size(); ++k) {
        if (k == si) continue;
        for (const WingSection* t : {&ac.surfaces[k].sections.front(), &ac.surfaces[k].sections.back()}) {
            if (ac.surfaces[k].sections.empty()) break;
            const Vec3& le = t->leadingEdge;
            if (std::abs(le.y) > tol || std::abs(le.z - z) > tol) continue;
            if (le.x < x1 - tol && le.x + t->chord > x0 + tol) return true;  // хорды перекрываются
        }
    }
    return false;
}
// Разрезы параметра t ∈ [0, 1] (возрастают, без 0 и 1) → число панелей на участке: пропорционально длине по t,
// не меньше одной; каждая следующая — участку с наибольшим недобором. Разрезов больше, чем панелей, — без них.
std::vector<int> splitCounts(std::vector<double>& t, int n) {
    if (static_cast<int>(t.size()) - 1 > n) t = {0.0, 1.0};
    const int ns = static_cast<int>(t.size()) - 1;
    std::vector<int> cnt(ns, 1);
    for (int left = n - ns; left > 0; --left) {
        int best = 0;
        for (int k = 1; k < ns; ++k)
            if (n * (t[k + 1] - t[k]) - cnt[k] > n * (t[best + 1] - t[best]) - cnt[best]) best = k;
        ++cnt[best];
    }
    return cnt;
}
std::vector<double> withBreaks(std::vector<double> cuts) {
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> t{0.0};
    for (double c : cuts)
        if (c - t.back() > 1e-9 && c < 1 - 1e-9) t.push_back(c);
    t.push_back(1.0);
    return t;
}
}  // namespace

std::vector<double> vlmChordNodes(const std::vector<ControlSurface>& controls, int nChord, bool hingeBreak) {
    const int n = std::max(1, nChord);
    auto xOf = [](double t) { return 0.5 * (1 - std::cos(kPi * t)); };  // t = θ/π
    std::vector<double> cuts;
    if (hingeBreak && n >= 2)
        for (const auto& c : controls)
            if (c.hingeChordFrac > 0.02 && c.hingeChordFrac < 0.98)
                cuts.push_back(std::acos(std::clamp(1 - 2 * c.hingeChordFrac, -1.0, 1.0)) / kPi);
    std::vector<double> t = withBreaks(cuts);
    const std::vector<int> cnt = splitCounts(t, n);
    const int ns = static_cast<int>(cnt.size());
    std::vector<double> u{0.0};
    for (int k = 0; k < ns; ++k)
        for (int i = 1; i <= cnt[k]; ++i) {
            const double f = double(i) / cnt[k];
            if (ns == 1) { u.push_back(xOf(f)); continue; }
            // косинусное сгущение внутри участка — к носку, к задней кромке и с обеих сторон оси руля
            // (там особенность нагрузки); так же разбивает geom::buildLattice
            const double xa = xOf(t[k]), xb = xOf(t[k + 1]);
            u.push_back(xa + (xb - xa) * 0.5 * (1 - std::cos(kPi * f)));
        }
    u.back() = 1.0;
    return u;
}

std::vector<double> vlmSpanParams(const std::vector<ControlSurface>& controls, int nSpan, bool rootOnPlane, bool hingeBreak) {
    const int n = std::max(1, nSpan);
    // η = s/L → параметр разбиения t (обратное к s(t) в конструкторе VlmModel)
    auto tOf = [rootOnPlane](double eta) {
        eta = std::clamp(eta, 0.0, 1.0);
        return rootOnPlane ? std::asin(eta) * 2 / kPi : std::acos(1 - 2 * eta) / kPi;
    };
    std::vector<double> cuts;
    if (hingeBreak)
        for (const auto& c : controls)
            for (double e : {c.etaStart, c.etaEnd})
                if (e > 0.01 && e < 0.99) cuts.push_back(tOf(e));
    std::vector<double> t = withBreaks(cuts);
    const std::vector<int> cnt = splitCounts(t, n);
    std::vector<double> out{0.0};
    for (std::size_t k = 0; k < cnt.size(); ++k)
        for (int i = 1; i <= cnt[k]; ++i) out.push_back(t[k] + (t[k + 1] - t[k]) * double(i) / cnt[k]);
    out.back() = 1.0;
    return out;
}

VlmModel::VlmModel(const Aircraft& ac, const VlmOptions& opt)
    : coreFrac_(opt.coreFraction), hasGround_(opt.groundZ.has_value()), groundZ_(opt.groundZ.value_or(0.0)) {
    double spanMax = 1;
    for (std::size_t si = 0; si < ac.surfaces.size(); ++si) {
        const LiftingSurface& S = ac.surfaces[si];
        if (S.sections.size() < 2) continue;
        const int surfIdx = static_cast<int>(surfIds_.size());
        surfIds_.push_back(S.id);
        controls_.push_back(S.controls);
        // длина половины поверхности по линии носков
        std::vector<double> sCum{0.0};
        for (std::size_t k = 1; k < S.sections.size(); ++k) {
            const Vec3 d = S.sections[k].leadingEdge - S.sections[k - 1].leadingEdge;
            sCum.push_back(sCum.back() + std::hypot(d.y, d.z) + 1e-12 * d.x);
        }
        const double L = sCum.back();
        spanMax = std::max(spanMax, L);
        const bool isMain = si == 0 || S.id == "wing";
        const int ns0 = std::max(2, isMain ? opt.nSpanWing : opt.nSpanOther);
        // узлы по хорде: косинусное разбиение; при opt.hingeBreak узел точно на каждой оси руля
        // (иначе эффективность руля скачет с сеткой: панель отклоняется или нет целиком, −39 % при 4 панелях)
        const std::vector<double> uN = vlmChordNodes(S.controls, std::max(1, opt.nChord), opt.hingeBreak);
        const int nc = static_cast<int>(uN.size()) - 1;
        // разбиение по размаху: сгущение к концу (и к корню, если корень не на оси симметрии)
        // Корень на плоскости симметрии — сгущение только к концу. Если между половинами есть зазор
        // (корень не на y = 0), корень работает как свободная кромка — сгущение к обоим концам.
        const bool rootOnPlane = S.mirrorY && std::abs(S.sections.front().leadingEdge.y) < 1e-4 * std::max(L, 1e-9) && !rootJunction(ac, si);
        auto spacing = [&](double t) { return rootOnPlane ? L * std::sin(0.5 * kPi * t) : L * 0.5 * (1 - std::cos(kPi * t)); };
        // узлы по размаху точно на краях рулей (opt.hingeBreak): иначе полоса входит в руль целиком или нет
        const std::vector<double> tN = vlmSpanParams(S.controls, ns0, rootOnPlane, opt.hingeBreak);
        const int ns = static_cast<int>(tN.size()) - 1;
        std::vector<double> sNodes(ns + 1), sCtrl(ns);
        for (int k = 0; k <= ns; ++k) sNodes[k] = spacing(tN[k]);
        // контрольные точки — в середине по параметру разбиения, а не по длине: при сгущении к концам
        // это даёт сходимость по CLα уже при 10 полосах (по длине — 1-й порядок, −3 % при 10 → 160)
        for (int k = 0; k < ns; ++k) sCtrl[k] = spacing(0.5 * (tN[k] + tN[k + 1]));
        auto sectionAt = [&](double s, Vec3& le, double& chord, double& inc, std::size_t& seg) {
            seg = 0;
            while (seg + 2 < sCum.size() && s > sCum[seg + 1]) ++seg;
            const double t = (s - sCum[seg]) / std::max(sCum[seg + 1] - sCum[seg], 1e-12);
            const auto &a = S.sections[seg], &b = S.sections[seg + 1];
            le = a.leadingEdge + (b.leadingEdge - a.leadingEdge) * t;
            chord = a.chord + (b.chord - a.chord) * t;
            inc = deg2rad(a.incidenceDeg + (b.incidenceDeg - a.incidenceDeg) * t);
        };
        // кэш средних линий по профилям сечений
        std::map<std::string, CamberLine> camb;
        for (int side = 1; side >= (S.mirrorY ? -1 : 1); side -= 2) {
            for (int k = 0; k < ns; ++k) {
                Vec3 le0, le1;
                double c0, c1, i0, i1;
                std::size_t g0, g1;
                sectionAt(sNodes[k], le0, c0, i0, g0);
                sectionAt(sNodes[k + 1], le1, c1, i1, g1);
                const double sm = 0.5 * (sNodes[k] + sNodes[k + 1]);
                Vec3 lem;
                double cm_, im;
                std::size_t gm;
                sectionAt(sm, lem, cm_, im, gm);
                // профиль полосы — ближайшего сечения
                const auto& secA = S.sections[gm];
                const auto& secB = S.sections[gm + 1];
                const double tm = (sm - sCum[gm]) / std::max(sCum[gm + 1] - sCum[gm], 1e-12);
                const Airfoil& af = tm < 0.5 ? secA.airfoil : secB.airfoil;
                const std::string key = airfoilKey(af);
                if (!camb.count(key)) camb[key] = camberLine(airfoilCoordinates(af, 160));
                const CamberLine& cl = camb[key];

                VlmStrip st;
                st.surface = surfIdx;
                st.surfaceId = S.id;
                st.side = side;
                st.chord = cm_;
                st.eta = sm / std::max(L, 1e-12);
                st.spanCoord = sm;
                st.incidence = im;
                st.airfoil = af;
                st.alpha0Thin = cl.zeroLiftAlphaThin;
                st.cmThin = cl.cmThin;
                auto mir = [side](Vec3 v) { if (side < 0) v.y = -v.y; return v; };
                const Vec3 ex{1, 0, 0};
                for (int j = 0; j < nc; ++j) {
                    const double x0 = uN[j], x1 = uN[j + 1];
                    // узлы правой половины: внутренний (k) и внешний (k+1) край
                    const Vec3 Pi0 = le0 + ex * (c0 * x0), Po0 = le1 + ex * (c1 * x0);
                    const Vec3 Pi1 = le0 + ex * (c0 * x1), Po1 = le1 + ex * (c1 * x1);
                    const Vec3 Ai = Pi0 + (Pi1 - Pi0) * 0.25, Bo = Po0 + (Po1 - Po0) * 0.25;
                    const Vec3 Ci = Pi0 + (Pi1 - Pi0) * 0.75, Co = Po0 + (Po1 - Po0) * 0.75;
                    VlmPanel p;
                    if (side > 0) { p.A = Ai; p.B = Bo; } else { p.A = mir(Bo); p.B = mir(Ai); }
                    const double fc = (sCtrl[k] - sNodes[k]) / std::max(sNodes[k + 1] - sNodes[k], 1e-12);
                    p.C = mir(Ci + (Co - Ci) * fc);
                    p.mid = (p.A + p.B) * 0.5;
                    p.corners[0] = mir(Pi0); p.corners[1] = mir(Po0); p.corners[2] = mir(Po1); p.corners[3] = mir(Pi1);
                    p.xc = 0.5 * (x0 + x1);
                    p.chordLocal = cm_;
                    const Vec3 d1 = p.corners[2] - p.corners[0], d2 = p.corners[1] - p.corners[3];
                    p.area = 0.5 * d1.cross(d2).norm();
                    const Vec3 sH = (p.B - p.A).normalized();
                    // проекция размаха полосы на плоскость y–z (поперечное V), правая половина
                    const Vec3 sR = (Bo - Ai).normalized();
                    Vec3 sYZr{0, sR.y, sR.z};
                    sYZr = sYZr.norm() > 1e-12 ? sYZr.normalized() : sR;
                    const Vec3 sYZ = side > 0 ? sYZr : Vec3{0, sYZr.y, -sYZr.z};  // как mir(B−A) у левой половины
                    const double xcp = x0 + 0.75 * (x1 - x0);
                    p.baseAngle = im - std::atan(cl.slopeAt(xcp));
                    Vec3 n0, axis;
                    if (opt.normalModel == VlmOptions::NormalModel::SweptAxis) {
                        n0 = ex.cross(sH).normalized();
                        axis = sH;
                        p.nBase = rotate(n0, sH, p.baseAngle);
                    } else {
                        n0 = ex.cross(sYZ).normalized();
                        axis = sYZ;
                        if (opt.normalModel == VlmOptions::NormalModel::SpanYZ) {
                            p.nBase = rotate(n0, sYZ, p.baseAngle);
                        } else {
                            // точная нормаль средней поверхности правой половины в контрольной точке
                            const Vec3 n0r = ex.cross(sYZr).normalized();
                            const double sc = sNodes[k] + fc * (sNodes[k + 1] - sNodes[k]);
                            const double hs = 1e-4 * std::max(sNodes[k + 1] - sNodes[k], 1e-9);
                            auto surf = [&](double s, double xi) {
                                Vec3 le_; double c_, i_; std::size_t g_;
                                sectionAt(s, le_, c_, i_, g_);
                                const Vec3 e1 = rotate(ex, sYZr, i_), e3 = rotate(n0r, sYZr, i_);
                                return le_ + (e1 * xi + e3 * interp1(cl.x, cl.z, xi)) * c_;
                            };
                            const Vec3 dS = (surf(std::min(sc + hs, L), xcp) - surf(std::max(sc - hs, 0.0), xcp));
                            // ∂M/∂ξ = c·(e1 + z_c'·e3): наклон — тот же, что у других режимов (slopeAt)
                            Vec3 leC; double cC, iC; std::size_t gC;
                            sectionAt(sc, leC, cC, iC, gC);
                            const Vec3 dX = rotate(ex, sYZr, iC) + rotate(n0r, sYZr, iC) * cl.slopeAt(xcp);
                            Vec3 nr = dS.cross(dX).normalized();
                            if (nr.dot(rotate(n0r, sYZr, p.baseAngle)) < 0) nr = nr * -1.0;
                            p.nBase = side > 0 ? nr : Vec3{nr.x, -nr.y, nr.z};
                        }
                    }
                    p.strip = static_cast<int>(strips_.size());
                    if (j == 0) { st.sHat = sH; st.sAxis = axis; st.n0 = n0; st.width = (p.B - p.A).norm(); }
                    st.panels.push_back(static_cast<int>(panels_.size()));
                    panels_.push_back(p);
                }
                st.qc = mir(lem + Vec3{0.25 * cm_, 0, 0});
                strips_.push_back(st);
            }
        }
    }
    n_ = panels_.size();
    farLength_ = 200 * spanMax;
    // Стыки поверхностей (корень киля на ГО, Т-оперение, винглет, крыло на пилоне): начало свободной ноги
    // одной поверхности лежит на панели другой. Ноги стыка проходят у контрольных точек соседней поверхности,
    // и с ядром у одной и без ядра у другой ответ зависит от радиуса ядра (киль с ГО у корня: CYβ −0.128 при
    // ядре 0.05 хорды, −0.155 без ядра, торцевой эффект ГО пропадает). Состыкованные поверхности влияют друг
    // на друга без ядра, как одна поверхность.
    {
        const std::size_t nsurf = surfIds_.size();
        joined_.assign(nsurf * nsurf, 0);
        // габариты поверхностей: пары без пересечения габаритов не проверяются (иначе O(n²) на каждую сборку)
        std::vector<Vec3> lo(nsurf, Vec3{1e300, 1e300, 1e300}), hi(nsurf, Vec3{-1e300, -1e300, -1e300});
        double cmax = 0;
        for (const auto& p : panels_) {
            const int sf = strips_[p.strip].surface;
            cmax = std::max(cmax, p.chordLocal);
            for (const Vec3& c : p.corners) {
                lo[sf] = {std::min(lo[sf].x, c.x), std::min(lo[sf].y, c.y), std::min(lo[sf].z, c.z)};
                hi[sf] = {std::max(hi[sf].x, c.x), std::max(hi[sf].y, c.y), std::max(hi[sf].z, c.z)};
            }
        }
        const double gap = 1e-3 * cmax;
        auto overlap = [&](int a2, int b2) {
            return lo[a2].x <= hi[b2].x + gap && lo[b2].x <= hi[a2].x + gap && lo[a2].y <= hi[b2].y + gap &&
                   lo[b2].y <= hi[a2].y + gap && lo[a2].z <= hi[b2].z + gap && lo[b2].z <= hi[a2].z + gap;
        };
        std::vector<char> near(nsurf * nsurf, 0);
        bool any = false;
        for (std::size_t a2 = 0; a2 < nsurf; ++a2)
            for (std::size_t b2 = a2 + 1; b2 < nsurf; ++b2)
                if (overlap(int(a2), int(b2))) { near[a2 * nsurf + b2] = near[b2 * nsurf + a2] = 1; any = true; }
        for (std::size_t i = 0; i < n_ && any; ++i) {
            const int si = strips_[panels_[i].strip].surface;
            for (const Vec3& P : {panels_[i].A, panels_[i].B})
                for (std::size_t j = 0; j < n_; ++j) {
                    const int sj = strips_[panels_[j].strip].surface;
                    if (si == sj || !near[si * nsurf + sj] || joined_[si * nsurf + sj]) continue;
                    if (pointOnPanel(panels_[j], P, 1e-3 * std::min(panels_[i].chordLocal, panels_[j].chordLocal)))
                        joined_[si * nsurf + sj] = joined_[sj * nsurf + si] = 1;
                }
        }
    }
    // матрица влияния
    Matrix A(n_, n_);
    wMid_.assign(n_ * n_, Vec3{});
    for (std::size_t i = 0; i < n_; ++i)
        for (std::size_t j = 0; j < n_; ++j) {
            const int si = strips_[panels_[i].strip].surface, sj = strips_[panels_[j].strip].surface;
            const bool same = si == sj || joined_[si * surfIds_.size() + sj];
            A(i, j) = hsVelocity(panels_[j], panels_[i].C, same).dot(panels_[i].nBase);
            wMid_[i * n_ + j] = hsVelocity(panels_[j], panels_[i].mid, same);
        }
    lu_.factor(std::move(A));
    // тела
    if (opt.bodies) {
        for (const Body& b : ac.bodies) {
            if (b.stations.size() < 2) continue;
            // поворот тела (гондола с винтом, поворотный узел)
            Vec3 pivot, axis{0, 1, 0};
            double ang = 0;
            if (b.tilt) {
                pivot = b.tilt->pivot; axis = b.tilt->axis;
                auto it = opt.jointDeg.find(b.tilt->controlName);
                ang = deg2rad(clampd(it == opt.jointDeg.end() ? 0.0 : it->second, b.tilt->minDeg, b.tilt->maxDeg));
            } else if (!b.tiltWithRotor.empty()) {
                for (const auto& r : ac.rotors)
                    if (r.id == b.tiltWithRotor) {
                        pivot = r.tiltPivot; axis = r.tiltAxis;
                        auto it = opt.jointDeg.find("rotor:" + r.id);
                        ang = deg2rad(it == opt.jointDeg.end() ? r.tiltMinDeg : it->second);
                    }
            }
            for (int side = 1; side >= (b.mirrorY ? -1 : 1); side -= 2) {
                BodyLine bl;
                bl.id = b.id + (b.mirrorY ? (side > 0 ? "_r" : "_l") : "");
                for (const auto& s : b.stations) {
                    Vec3 p = b.origin + Vec3{s.x, 0, sectionAxisZ(b, s)};
                    if (ang != 0) p = pivot + rotate(p - pivot, axis.normalized(), ang);
                    if (side < 0) p.y = -p.y;
                    bl.axis.push_back(p);
                    bl.area.push_back(sectionArea(b, s));
                    bl.wetPerimeter.push_back(sectionPerimeter(b, s));
                    bl.maxDiameter = std::max(bl.maxDiameter, 2 * std::sqrt(sectionArea(b, s) / kPi));
                }
                bl.length = (bl.axis.back() - bl.axis.front()).norm();
                bodies_.push_back(bl);
            }
        }
        for (const auto& bl : bodies_) {
            for (const auto& p : bl.axis) {
                std::vector<Vec3> row(n_);
                for (std::size_t j = 0; j < n_; ++j) row[j] = hsVelocity(panels_[j], p, false);
                wBody_.push_back(row);
            }
        }
    }
}

Vec3 VlmModel::hsVelocity(const VlmPanel& p, const Vec3& x, bool sameSurface) const {
    const Vec3 far{farLength_, 0, 0};
    // ядро только для влияния на другие, не состыкованные поверхности и тела (след крыла проходит у корня оперения)
    const double rc = sameSurface ? 0.0 : coreFrac_ * p.chordLocal;
    Vec3 v = segment(p.A + far, p.A, x, rc) + segment(p.A, p.B, x, rc) + segment(p.B, p.B + far, x, rc);
    if (hasGround_) {  // зеркальное отражение относительно земли z = groundZ, циркуляция −Γ
        auto m = [this](Vec3 q) { q.z = 2 * groundZ_ - q.z; return q; };
        const Vec3 A = m(p.A), B = m(p.B);
        const double rg = coreFrac_ * p.chordLocal;
        v -= segment(A + far, A, x, rg) + segment(A, B, x, rg) + segment(B, B + far, x, rg);
    }
    return v;
}

VlmControls VlmModel::controlsFrom(const std::map<std::string, double>& cdeg) const {
    VlmControls out;
    for (const auto& cs : controls_)
        for (const auto& c : cs) {
            double sym = 0, anti = 0;
            auto get = [&](const std::string& k, double& v) { auto it = cdeg.find(k); if (it != cdeg.end()) v = it->second; };
            get(c.name + "_sym", sym);
            get(c.name + "_anti", anti);
            auto it = cdeg.find(c.name);
            if (it != cdeg.end()) {
                if (c.gainSym == 0 && c.gainAnti != 0) anti = it->second; else sym = it->second;
            }
            double dr = c.gainSym * sym + c.gainAnti * anti, dl = c.gainSym * sym - c.gainAnti * anti;
            dr = clampd(dr, c.minDeg, c.maxDeg);
            dl = clampd(dl, c.minDeg, c.maxDeg);
            out.delta[c.name] = {deg2rad(dr), deg2rad(dl)};
        }
    return out;
}

VlmSolution VlmModel::solve(const OnsetField& on, const VlmControls& ctl, double rho, double mu, double aSound,
                            bool viscous, int maxIter) const {
    VlmSolution sol;
    const std::size_t ns = strips_.size();
    // дополнительный поворот нормали каждой панели (рули) относительно nBase
    std::vector<double> extra(n_, 0.0);
    for (std::size_t si = 0; si < ns; ++si) {
        const VlmStrip& st = strips_[si];
        for (const auto& c : controls_[st.surface]) {
            if (st.eta < c.etaStart || st.eta > c.etaEnd) continue;
            auto it = ctl.delta.find(c.name);
            if (it == ctl.delta.end()) continue;
            const double d = st.side > 0 ? it->second.first : it->second.second;
            for (int pi : st.panels)
                if (panels_[pi].xc > c.hingeChordFrac) extra[pi] += d;
        }
    }
    std::vector<Vec3> vC(n_), vM(n_);
    for (std::size_t i = 0; i < n_; ++i) { vC[i] = on.at(panels_[i].C); vM[i] = on.at(panels_[i].mid); }
    std::vector<double> stripV(ns), stripRe(ns);
    for (std::size_t si = 0; si < ns; ++si) {
        Vec3 v = on.at(strips_[si].qc);
        // скорость в плоскости сечения (без составляющей вдоль размаха)
        v = v - strips_[si].sHat * v.dot(strips_[si].sHat);
        stripV[si] = std::max(v.norm(), 1e-6);
        stripRe[si] = rho * stripV[si] * strips_[si].chord / mu;
    }
    // полосы с местной скоростью ниже vDead не несут нагрузки (иначе Cl = 2Γ/(V c) не определён)
    double vMaxStrip = 0;
    for (double v : stripV) vMaxStrip = std::max(vMaxStrip, v);
    const double vDead = std::max(0.2, 0.02 * vMaxStrip);
    constexpr double kVtMax = 1.9;  // рад: допускает местный α до ±(90° + запас)
    const double kAttached = deg2rad(25.0);
    // Глубокий срыв (|α_геом| > 30…40°, струя винта на крыле в висении и переходе): у cl(α) там отрицательный наклон,
    // и связанная задача «полоса ↔ индукция соседей» неединственна — простая итерация ходит по циклу (невязка Cl
    // 0.02…0.15 не убывает), и силы зависят от того, на какой итерации она остановилась. Там нагрузку полосы
    // берём по поляре от геометрического угла местного потока (с отклонением руля по тонкому профилю), без
    // собственной индукции: полоса за глубоким срывом слабо связана с соседями (вихревая пелена отрывается).
    // Между 30° и 40° — плавный переход весом w (без скачка нагрузки при смене режима).
    std::vector<double> stripAlphaGeo(ns, 0.0), stripW(ns, 0.0);
    {
        const Vec3 ex{1, 0, 0};
        for (std::size_t si = 0; si < ns; ++si) {
            const VlmStrip& st = strips_[si];
            Vec3 v = on.at(st.qc);
            v = v - st.sHat * v.dot(st.sHat);
            const Vec3 nc = rotate(st.n0, st.sAxis, st.incidence), tc = rotate(ex, st.sAxis, st.incidence);
            double a = std::atan2(v.dot(nc), v.dot(tc));
            // руль: Δα = Σ δ_j·[(θ_b − θ_a) − (sin θ_b − sin θ_a)]/π по панелям (тонкий профиль)
            double x0 = 0;
            for (int pi : st.panels) {
                const double x1 = std::min(1.0, 2 * panels_[pi].xc - x0);
                if (extra[pi] != 0) {
                    const double ta = std::acos(clampd(1 - 2 * x0, -1.0, 1.0)), tb = std::acos(clampd(1 - 2 * x1, -1.0, 1.0));
                    a += extra[pi] * ((tb - ta) - (std::sin(tb) - std::sin(ta))) / kPi;
                }
                x0 = x1;
            }
            stripAlphaGeo[si] = a;
            const double u = clampd((std::abs(a) - deg2rad(30.0)) / deg2rad(10.0), 0.0, 1.0);
            stripW[si] = u * u * (3 - 2 * u);
        }
    }
    // Полосы с w = 1 решаются точно: циркуляция полосы задаётся (Γ = ½·V·c·cl(α_геом)) добавкой нормальной
    // скорости, одинаковой по панелям полосы; добавки всех таких полос — из одной малой линейной системы
    // (отклики на единичную добавку — обратные ходы той же LU). Без итераций, поэтому без цикла.
    std::vector<int> fixedStrips;
    std::vector<int> fixedPos(ns, -1);
    std::vector<double> fixedTarget, fixedCl, fixedCd, fixedCm;
    std::vector<std::vector<double>> fixedResp;
    LU fixedLU;
    if (viscous) {
        auto& db0 = PolarDB::instance();
        for (std::size_t si = 0; si < ns; ++si) {
            if (stripV[si] < vDead || stripW[si] < 1 - 1e-12) continue;
            double gl, gd, gm;
            db0.eval(strips_[si].airfoil, stripRe[si], stripV[si] / aSound, stripAlphaGeo[si], gl, gd, gm);
            fixedPos[si] = static_cast<int>(fixedStrips.size());
            fixedStrips.push_back(static_cast<int>(si));
            fixedTarget.push_back(0.5 * stripV[si] * strips_[si].chord * gl);
            fixedCl.push_back(gl);
            fixedCd.push_back(gd);
            fixedCm.push_back(gm);
        }
        const std::size_t nf = fixedStrips.size();
        if (nf > 0) {
            Matrix G(nf, nf);
            fixedResp.resize(nf);
            for (std::size_t j = 0; j < nf; ++j) {
                std::vector<double> r(n_, 0.0);
                for (int pi : strips_[fixedStrips[j]].panels) r[pi] = 1.0;
                fixedResp[j] = lu_.solve(r);
                for (std::size_t i = 0; i < nf; ++i) {
                    double g = 0;
                    for (int pi : strips_[fixedStrips[i]].panels) g += fixedResp[j][pi];
                    G(i, j) = g;
                }
            }
            fixedLU.factor(std::move(G));
        }
    }
    std::vector<double> vt(ns, 0.0);  // виртуальная крутка полос
    std::vector<double> vtPrev(ns, 0.0), resPrev(ns, 0.0);
    sol.stripCl.assign(ns, 0); sol.stripCd.assign(ns, 0); sol.stripCm.assign(ns, 0); sol.stripClInv.assign(ns, 0);
    sol.stripAlphaEff.assign(ns, 0); sol.stripRe = stripRe; sol.stripQ.assign(ns, 0);
    auto& db = PolarDB::instance();
    const int iters = viscous ? std::max(1, maxIter) : 1;
    std::vector<double> rhs(n_);
    for (int it = 0; it < iters; ++it) {
        for (std::size_t i = 0; i < n_; ++i) {
            const VlmPanel& p = panels_[i];
            const VlmStrip& st = strips_[p.strip];
            const double dA = extra[i] + vt[p.strip];
            const Vec3 n = dA == 0 ? p.nBase : rotate(p.nBase, st.sAxis, dA);
            rhs[i] = -vC[i].dot(n);
        }
        sol.gamma = lu_.solve(rhs);
        if (!viscous) break;
        if (!fixedStrips.empty()) {
            std::vector<double> b(fixedStrips.size());
            for (std::size_t i = 0; i < fixedStrips.size(); ++i) {
                double g = 0;
                for (int pi : strips_[fixedStrips[i]].panels) g += sol.gamma[pi];
                b[i] = fixedTarget[i] - g;
            }
            const std::vector<double> d = fixedLU.solve(b);
            for (std::size_t j = 0; j < fixedStrips.size(); ++j)
                for (std::size_t k = 0; k < n_; ++k) sol.gamma[k] += d[j] * fixedResp[j][k];
        }
        double maxRes = 0, maxResSt = 0;
        int nSt = 0, nUnc = 0;
        for (std::size_t si = 0; si < ns; ++si) {
            const VlmStrip& st = strips_[si];
            if (stripV[si] < vDead) {  // полоса вне потока (висение, вне струи): нагрузки нет, Cl/Γ не определены
                sol.stripCl[si] = sol.stripCd[si] = sol.stripCm[si] = sol.stripClInv[si] = 0;
                sol.stripAlphaEff[si] = 0;
                continue;
            }
            double G = 0;
            for (int pi : st.panels) G += sol.gamma[pi];
            const double clv = 2 * G / (stripV[si] * st.chord);
            if (fixedPos[si] >= 0) {  // глубокий срыв: нагрузка задана точно
                const int f = fixedPos[si];
                sol.stripCl[si] = fixedCl[f]; sol.stripCd[si] = fixedCd[f]; sol.stripCm[si] = fixedCm[f];
                sol.stripClInv[si] = clv;
                sol.stripAlphaEff[si] = stripAlphaGeo[si];
                ++nSt;
                continue;
            }
            // эффективный угол сечения: Cl_VLM = 2π(α_эфф + вирт. крутка − α0_тонк)
            const double aEff = clv / (2 * kPi) + st.alpha0Thin - vt[si];
            double c_l, c_d, c_m;
            db.eval(st.airfoil, stripRe[si], stripV[si] / aSound, aEff, c_l, c_d, c_m);
            const double w = stripW[si];
            if (w > 0) {
                double gl, gd, gm;
                db.eval(st.airfoil, stripRe[si], stripV[si] / aSound, stripAlphaGeo[si], gl, gd, gm);
                c_l = (1 - w) * c_l + w * gl;
                c_d = (1 - w) * c_d + w * gd;
                c_m = (1 - w) * c_m + w * gm;
            }
            const double res = c_l - clv;
            // невязка в долях наибольшего скоростного напора: в висении и переходе полосы вне струи
            // и в слабом подсосе несут малую нагрузку и не должны держать итерации
            const double wq = (stripV[si] / vMaxStrip) * (stripV[si] / vMaxStrip);
            if (std::abs(aEff) <= kAttached && w == 0) {
                maxRes = std::max(maxRes, std::abs(res) * wq);
                if (std::abs(res) * wq >= 2e-3) ++nUnc;
            } else {
                maxResSt = std::max(maxResSt, std::abs(res) * wq);
                ++nSt;
                if (std::abs(res) * wq >= 2e-2) ++nUnc;
            }
            // шаг виртуальной крутки: простая итерация (Cl_VLM ≈ 2π·vt), с секущей по истории полосы,
            // когда она есть — за срывом наклон cl(α) мал или отрицателен, и простая итерация еле идёт
            double step = 0.5 * res / (2 * kPi);
            if (it > 0 && std::abs(res - resPrev[si]) > 1e-9) {
                const double sec = -res * (vt[si] - vtPrev[si]) / (res - resPrev[si]);
                if (std::isfinite(sec)) step = clampd(sec, -0.15, 0.15);
            }
            vtPrev[si] = vt[si];
            resPrev[si] = res;
            vt[si] += step;
            // за срывом (струя винта на крыле в висении и переходе: α до 90°) поворот нормали может быть большим
            vt[si] = clampd(vt[si], -kVtMax, kVtMax);
            sol.stripCl[si] = c_l; sol.stripCd[si] = c_d; sol.stripCm[si] = c_m; sol.stripClInv[si] = clv;
            sol.stripAlphaEff[si] = aEff;
        }
        sol.iterations = it + 1;
        sol.maxResidualCl = maxRes;
        sol.maxResidualClStalled = maxResSt;
        sol.stalledStrips = nSt;
        sol.unconvergedStrips = nUnc;
        if (maxRes < 2e-3 && maxResSt < 2e-2) break;
    }
    sol.converged = !viscous || (sol.maxResidualCl < 2e-2 && sol.maxResidualClStalled < 0.2);
    sol.virtualTwist = vt;
    // силы на присоединённых вихрях
    sol.panelForce.assign(n_, Vec3{});
    std::map<std::string, Wrench> comp;
    Wrench tot;
    tot.ref = on.ref;
    for (std::size_t i = 0; i < n_; ++i) {
        Vec3 v = vM[i];
        for (std::size_t j = 0; j < n_; ++j) v += wMid_[i * n_ + j] * sol.gamma[j];
        const VlmPanel& p = panels_[i];
        const Vec3 F = v.cross(p.B - p.A) * (rho * sol.gamma[i]);
        sol.panelForce[i] = F;
        const std::string& id = strips_[p.strip].surfaceId;
        Wrench& w = comp[id];
        w.ref = on.ref;
        w.force += F;
        w.moment += (p.mid - on.ref).cross(F);
    }    // вязкие добавки полос: профильное сопротивление и момент (сверх тонкого профиля)
    if (viscous) {
        for (std::size_t si = 0; si < ns; ++si) {
            const VlmStrip& st = strips_[si];
            Vec3 v = on.at(st.qc);
            v = v - st.sHat * v.dot(st.sHat);
            const double q = 0.5 * rho * v.dot(v);
            sol.stripQ[si] = q;
            if (stripV[si] < vDead) continue;
            const double area = st.chord * st.width;
            const Vec3 D = v.normalized() * (q * area * sol.stripCd[si]);
            const Vec3 M = st.sHat * (q * area * st.chord * (sol.stripCm[si] - st.cmThin));
            Wrench& w = comp[st.surfaceId];
            w.force += D;
            w.moment += (st.qc - on.ref).cross(D) + M;
        }
    } else {
        for (std::size_t si = 0; si < ns; ++si) {
            const VlmStrip& st = strips_[si];
            double G = 0;
            for (int pi : st.panels) G += sol.gamma[pi];
            sol.stripClInv[si] = 2 * G / (stripV[si] * st.chord);
            sol.stripCl[si] = sol.stripClInv[si];
            Vec3 v = on.at(st.qc);
            sol.stripQ[si] = 0.5 * rho * v.dot(v);
        }
    }
    // тела: теория тонкого тела по местной поперечной скорости
    std::size_t row = 0;
    for (const BodyLine& bl : bodies_) {
        const std::size_t m = bl.axis.size();
        std::vector<Vec3> G(m);
        std::vector<double> Vax(m);
        for (std::size_t k = 0; k < m; ++k, ++row) {
            Vec3 v = on.at(bl.axis[k]);
            for (std::size_t j = 0; j < n_; ++j) v += wBody_[row][j] * sol.gamma[j];
            const std::size_t a = k == 0 ? 0 : k - 1, b = std::min(m - 1, k + 1);
            const Vec3 e = (bl.axis[b] - bl.axis[a]).normalized();
            Vax[k] = v.dot(e);
            G[k] = (v - e * Vax[k]) * bl.area[k];  // поперечная скорость × площадь
        }
        Wrench& w = comp[bl.id];
        w.ref = on.ref;
        for (std::size_t k = 0; k + 1 < m; ++k) {
            const Vec3 F = (G[k + 1] - G[k]) * (rho * 0.5 * (Vax[k] + Vax[k + 1]));
            const Vec3 P = (bl.axis[k] + bl.axis[k + 1]) * 0.5;
            w.force += F;
            w.moment += (P - on.ref).cross(F);
        }
    }
    for (auto& [id, w] : comp) {
        w.ref = on.ref;
        tot.force += w.force;
        tot.moment += w.moment;
    }
    sol.byComponent = comp;
    sol.total = tot;
    // плоскость Треффца
    {
        std::vector<double> Gs(ns, 0.0), y(ns), z(ns), ya(ns), za(ns), yb(ns), zb(ns), ny(ns), nz(ns), len(ns);
        for (std::size_t si = 0; si < ns; ++si) {
            const VlmStrip& st = strips_[si];
            for (int pi : st.panels) Gs[si] += sol.gamma[pi];
            const VlmPanel& p0 = panels_[st.panels.front()];
            ya[si] = p0.A.y; za[si] = p0.A.z; yb[si] = p0.B.y; zb[si] = p0.B.z;
            y[si] = p0.C.y; z[si] = p0.C.z;  // точка оценки — как контрольная точка полосы
            const double dy = yb[si] - ya[si], dz = zb[si] - za[si];
            len[si] = std::hypot(dy, dz);
            ny[si] = -dz / std::max(len[si], 1e-12); nz[si] = dy / std::max(len[si], 1e-12);
        }
        double Di = 0;
        for (std::size_t i = 0; i < ns; ++i) {
            double wy = 0, wz = 0;
            for (std::size_t t = 0; t < ns; ++t) {
                auto add = [&](double y0, double z0, double g) {
                    const double dy = y[i] - y0, dz = z[i] - z0, r2 = dy * dy + dz * dz + 1e-10;
                    wy += g / (2 * kPi * r2) * (-dz);
                    wz += g / (2 * kPi * r2) * dy;
                };
                add(ya[t], za[t], -Gs[t]);
                add(yb[t], zb[t], Gs[t]);
                if (hasGround_) {  // зеркальные вихри под землёй: z' = 2 z_g − z, циркуляция обратная
                    add(ya[t], 2 * groundZ_ - za[t], Gs[t]);
                    add(yb[t], 2 * groundZ_ - zb[t], -Gs[t]);
                }
            }
            Di += -0.5 * rho * Gs[i] * (wy * ny[i] + wz * nz[i]) * len[i];
        }
        sol.Di = Di;
        const double V = on.vInf.norm();
        sol.DiOverQ_trefftz = V > 0 ? Di / (0.5 * rho * V * V) : 0;
    }
    return sol;
}

double VlmModel::bodyDragArea(double V, double rho, double mu) const {
    double area = 0;
    for (const BodyLine& bl : bodies_) {
        if (bl.length <= 0) continue;
        double swet = 0;
        for (std::size_t k = 0; k + 1 < bl.axis.size(); ++k)
            swet += 0.5 * (bl.wetPerimeter[k] + bl.wetPerimeter[k + 1]) * (bl.axis[k + 1] - bl.axis[k]).norm();
        const double Re = std::max(rho * V * bl.length / mu, 1e5);
        const double cf = 0.455 / std::pow(std::log10(Re), 2.58);
        const double f = bl.length / std::max(bl.maxDiameter, 1e-3);
        const double FF = 1 + 60 / (f * f * f) + f / 400;
        area += cf * FF * swet;
    }
    return area;
}

FieldMesh VlmModel::surfaceField(const VlmSolution& s, const OnsetField& on, double rho) const {
    FieldMesh fm;
    fm.name = "lifting_surfaces";
    std::vector<double> dcp, gam, clStrip;
    for (std::size_t i = 0; i < n_; ++i) {
        const VlmPanel& p = panels_[i];
        const int base = static_cast<int>(fm.points.size());
        for (const auto& c : p.corners) fm.points.push_back(c);
        fm.cells.push_back({base, base + 1, base + 2, base + 3});
        const Vec3 v = on.at(p.C);
        const double q = 0.5 * rho * v.dot(v);
        const Vec3 n = p.nBase;
        dcp.push_back(i < s.panelForce.size() && q > 0 ? s.panelForce[i].dot(n) / (q * std::max(p.area, 1e-12)) : 0);
        gam.push_back(i < s.gamma.size() ? s.gamma[i] : 0);
        clStrip.push_back(static_cast<std::size_t>(p.strip) < s.stripCl.size() ? s.stripCl[p.strip] : 0);
    }
    fm.cellScalars["dCp"] = dcp;
    fm.cellScalars["Gamma"] = gam;
    fm.cellScalars["cl_strip"] = clStrip;
    return fm;
}

std::vector<Polyline> VlmModel::wakeLines(double length) const {
    std::vector<Polyline> out;
    for (const VlmStrip& st : strips_) {
        const VlmPanel& p = panels_[st.panels.back()];
        Polyline pl;
        pl.name = "wake_" + st.surfaceId;
        pl.points = {p.B, p.B + Vec3{length, 0, 0}};
        out.push_back(pl);
    }
    return out;
}

Coefficients coefficientsFrom(const Wrench& w, double a, double b, double q, double S, double c, double span) {
    Coefficients k;
    if (q <= 0 || S <= 0) return k;
    const Vec3 u = freestreamDir(a, b);
    const Vec3 lift{-std::sin(a), 0, std::cos(a)};
    k.CD = w.force.dot(u) / (q * S);
    k.CL = w.force.dot(lift) / (q * S);
    k.CY = w.force.y / (q * S);
    k.Cl = -w.moment.x / (q * S * span);
    k.Cm = w.moment.y / (q * S * c);
    k.Cn = -w.moment.z / (q * S * span);
    for (auto bit : {Coefficients::kCL, Coefficients::kCD, Coefficients::kCY, Coefficients::kCl, Coefficients::kCm,
                     Coefficients::kCn})
        k.set(bit);
    return k;
}

std::shared_ptr<const VlmModel> vlmModelFor(const Aircraft& ac, const VlmOptions& opt) {
    std::ostringstream key;
    key.precision(10);
    key << opt.nSpanWing << ',' << opt.nSpanOther << ',' << opt.nChord << ',' << opt.hingeBreak << ',' << opt.bodies << ',' << opt.coreFraction << ';' << int(opt.normalModel) << ';';
    for (const auto& [k, v] : opt.jointDeg) key << k << '=' << v << ';';
    if (opt.groundZ) key << "g" << *opt.groundZ << ';';
    for (const auto& s : ac.surfaces) {
        key << s.id << s.mirrorY;
        for (const auto& c : s.sections)
            key << c.leadingEdge.x << ' ' << c.leadingEdge.y << ' ' << c.leadingEdge.z << ' ' << c.chord << ' '
                << c.incidenceDeg << ' ' << airfoilKey(c.airfoil) << ';';
        for (const auto& c : s.controls)
            key << c.name << c.hingeChordFrac << c.etaStart << c.etaEnd << c.gainSym << c.gainAnti << c.minDeg << c.maxDeg;
    }
    if (opt.bodies)
        for (const auto& b : ac.bodies) {
            key << b.id << b.mirrorY << b.origin.x << b.origin.y << b.origin.z << int(b.shape) << b.superEllipseExponent << b.tiltWithRotor;
            if (b.tilt) key << b.tilt->pivot.x << b.tilt->pivot.y << b.tilt->pivot.z << b.tilt->axis.x << b.tilt->axis.y << b.tilt->axis.z << b.tilt->controlName;
            for (const auto& s : b.stations) key << s.x << ' ' << s.halfWidth << ' ' << s.zTop << ' ' << s.zBottom << ' ' << s.chamfer;
        }
    static std::mutex m;
    static std::map<std::string, std::shared_ptr<const VlmModel>> cache;
    const std::string k = key.str();
    {
        std::lock_guard<std::mutex> lk(m);
        auto it = cache.find(k);
        if (it != cache.end()) return it->second;
    }
    auto mdl = std::make_shared<const VlmModel>(ac, opt);
    std::lock_guard<std::mutex> lk(m);
    if (cache.size() > 16) cache.clear();
    cache[k] = mdl;
    return mdl;
}

}  // namespace vtol::physics
