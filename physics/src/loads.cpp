// Нагрузки на конструкцию несущих поверхностей (решатель "loads") и диаграмма V–n.
// Метод и знаки — в loads.hpp.
#include "vtol/physics/loads.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <optional>
#include <set>
#include <sstream>

#include "vtol/mass.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/physics/vlm.hpp"
#include "vtol/physics/wing_geometry.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {
constexpr double kG0 = 9.80665;
constexpr double kRho0 = 1.225;
const char* kLoadsVersion = "0.1.0";

Vec3 orthoUnit(const Vec3& v, const Vec3& to) {
    const Vec3 t = to.normalized();
    return (v - t * v.dot(t)).normalized();
}

std::string keySafe(std::string k) {
    for (auto& c : k)
        if (c == ':' || c == ' ' || c == '/') c = '_';
    return k;
}
}  // namespace

// ---------------------------------------------------------------------------------------------
HalfLoads integrateHalf(std::vector<LoadStrip> strips, const std::vector<PointLoad>& loads, const Vec3& rootPoint) {
    HalfLoads h;
    h.rootPoint = rootPoint;
    if (strips.empty()) return h;
    std::sort(strips.begin(), strips.end(), [](const LoadStrip& a, const LoadStrip& b) { return a.s < b.s; });
    const std::size_t n = strips.size();
    h.s.resize(n);
    h.shear.resize(n);
    h.shearChord.resize(n);
    h.bending.resize(n);
    h.bendingInPlane.resize(n);
    h.torsion.resize(n);
    auto project = [](const Vec3& V, const Vec3& M, const LoadStrip& ax, double& sh, double& shc, double& b, double& bi,
                      double& t) {
        sh = V.dot(ax.eNormal);
        shc = V.dot(ax.eChord);
        b = M.dot(ax.eSpan.cross(ax.eNormal));
        bi = M.dot(ax.eNormal);                 // изгиб в плоскости хорд (от сопротивления и тяги), по оси eNormal
        t = M.dot(ax.eNormal.cross(ax.eChord));
    };
    for (std::size_t i = 0; i < n; ++i) {
        const LoadStrip& ax = strips[i];
        const Vec3 P = ax.axisPoint;
        Vec3 V, M;
        for (std::size_t j = i + 1; j < n; ++j) {
            V += strips[j].force;
            M += (strips[j].forcePoint - P).cross(strips[j].force) + strips[j].moment;
        }
        // своя полоса: внешняя половина (равномерная нагрузка) — половина силы с плечом 1/4 ширины наружу
        const Vec3 Fh = ax.force * 0.5;
        V += Fh;
        M += (ax.forcePoint + ax.eSpan * (0.25 * ax.width) - P).cross(Fh) + ax.moment * 0.5;
        for (const PointLoad& pl : loads)
            if (pl.s > ax.s) {
                V += pl.force;
                M += (pl.point - P).cross(pl.force) + pl.moment;
            }
        h.s[i] = ax.s;
        project(V, M, ax, h.shear[i], h.shearChord[i], h.bending[i], h.bendingInPlane[i], h.torsion[i]);
    }
    // корень: всё
    Vec3 V, M;
    for (const LoadStrip& st : strips) {
        V += st.force;
        M += (st.forcePoint - rootPoint).cross(st.force) + st.moment;
    }
    for (const PointLoad& pl : loads)
        if (pl.s >= 0) {
            V += pl.force;
            M += (pl.point - rootPoint).cross(pl.force) + pl.moment;
        }
    h.rootForce = V;
    h.rootMoment = M;
    LoadStrip rootAx = strips.front();
    project(V, M, rootAx, h.rootShear, h.rootShearChord, h.rootBending, h.rootBendingInPlane, h.rootTorsion);
    return h;
}

StationLoads loadsAtStation(const std::vector<LoadStrip>& strips, const std::vector<PointLoad>& loads, double s0) {
    StationLoads r;
    r.s = s0;
    if (strips.empty()) return r;
    const LoadStrip* ax = &strips.front();
    double best = 1e30;
    for (const auto& l : strips) {
        const double d = s0 < l.s - 0.5 * l.width ? l.s - 0.5 * l.width - s0 : (s0 > l.s + 0.5 * l.width ? s0 - l.s - 0.5 * l.width : 0);
        if (d < best) { best = d; ax = &l; }
    }
    const Vec3 P = ax->axisPoint + ax->eSpan * (s0 - ax->s);
    Vec3 V, M;
    for (const auto& l : strips) {
        const double e0 = l.s - 0.5 * l.width, e1 = l.s + 0.5 * l.width;
        if (e1 <= s0) continue;
        if (e0 >= s0) {
            V += l.force;
            M += (l.forcePoint - P).cross(l.force) + l.moment;
        } else {
            const double f = (e1 - s0) / l.width;
            const Vec3 F = l.force * f;
            const Vec3 pt = l.forcePoint + l.eSpan * (0.5 * (s0 + e1) - l.s);
            V += F;
            M += (pt - P).cross(F) + l.moment * f;
        }
    }
    for (const auto& pl : loads)
        if (pl.s > s0) {
            V += pl.force;
            M += (pl.point - P).cross(pl.force) + pl.moment;
        }
    r.shear = V.dot(ax->eNormal);
    r.shearChord = V.dot(ax->eChord);
    r.bending = M.dot(ax->eSpan.cross(ax->eNormal));
    r.bendingInPlane = M.dot(ax->eNormal);
    r.torsion = M.dot(ax->eNormal.cross(ax->eChord));
    return r;
}

// ---------------------------------------------------------------------------------------------
double prattDeltaN(const VnInput& in, double V, double Ude, double* muOut, double* kOut) {
    const double WS = in.mass * kG0 / in.S;
    const double mu = 2 * WS / (in.rho * in.meanChord * in.CLalpha * kG0);
    const double k = 0.88 * mu / (5.3 + mu);
    if (muOut) *muOut = mu;
    if (kOut) *kOut = k;
    return k * kRho0 * Ude * V * in.CLalpha / (2 * WS);
}

VnResult vnDiagram(const VnInput& in) {
    VnResult r;
    const double W = in.mass * kG0;
    r.VS1 = std::sqrt(2 * W / (kRho0 * in.S * in.CLmax));
    r.VA = r.VS1 * std::sqrt(in.nPos);
    r.VSneg = in.CLmin < 0 ? std::sqrt(2 * W / (kRho0 * in.S * -in.CLmin)) : 0;
    r.VG = r.VSneg * std::sqrt(std::fabs(in.nNeg));
    const double dC = prattDeltaN(in, in.VC, in.UdeC, &r.muG, &r.kG);
    const double dD = prattDeltaN(in, in.VD, in.UdeD);
    r.prattCpos = 1 + dC;
    r.prattCneg = 1 - dC;
    r.prattDpos = 1 + dD;
    r.prattDneg = 1 - dD;
    auto stallPos = [&](double V) { return std::pow(V / r.VS1, 2); };
    auto stallNeg = [&](double V) { return r.VSneg > 0 ? -std::pow(V / r.VSneg, 2) : -1e30; };
    r.nGustCpos = std::min(r.prattCpos, stallPos(in.VC));
    r.nGustDpos = std::min(r.prattDpos, stallPos(in.VD));
    r.nGustCneg = std::max(r.prattCneg, stallNeg(in.VC));
    r.nGustDneg = std::max(r.prattDneg, stallNeg(in.VD));
    r.gustStallLimited = r.nGustCpos < r.prattCpos || r.nGustDpos < r.prattDpos || r.nGustCneg > r.prattCneg ||
                         r.nGustDneg > r.prattDneg;
    // VB: (V/VS1)² = 1 + k·V, k = Δn(VC)/VC
    const double k = dC / in.VC, v2 = r.VS1 * r.VS1;
    r.VB = v2 * (k + std::sqrt(k * k + 4 / v2)) / 2;
    r.VAdesign = std::min(r.VA, in.VC);
    r.nDesignPos = std::max({in.nPos, r.nGustCpos, r.nGustDpos});
    r.nDesignNeg = std::min({in.nNeg, r.nGustCneg, r.nGustDneg});
    // манёвр: положительная кривая сваливания до VA, nPos до VD, вниз до 0, к nNeg при VC, nNeg до VG,
    // отрицательная кривая сваливания к 0
    r.maneuver.name = "vn_maneuver";
    const int nc = 24;
    for (int i = 0; i <= nc; ++i) {
        const double V = r.VA * i / nc;
        r.maneuver.points.push_back({V, std::pow(V / r.VS1, 2), 0});
    }
    r.maneuver.points.push_back({in.VD, in.nPos, 0});
    r.maneuver.points.push_back({in.VD, 0, 0});
    r.maneuver.points.push_back({in.VC, in.nNeg, 0});
    if (r.VG > 0) {
        r.maneuver.points.push_back({r.VG, in.nNeg, 0});
        for (int i = nc; i >= 0; --i) {
            const double V = r.VG * i / nc;
            r.maneuver.points.push_back({V, -std::pow(V / r.VSneg, 2), 0});
        }
    }
    for (const auto& p : r.maneuver.points) r.maneuver.scalar.push_back(p.y);
    r.gustPos.name = "vn_gust_pos";
    // линии порыва — по Пратту (как на диаграмме CS-VLA); ограничение CLmax видно по кривой манёвра
    r.gustPos.points = {{0, 1, 0}, {in.VC, r.prattCpos, 0}, {in.VD, r.prattDpos, 0}};
    r.gustNeg.name = "vn_gust_neg";
    r.gustNeg.points = {{0, 1, 0}, {in.VC, r.prattCneg, 0}, {in.VD, r.prattDneg, 0}};
    for (auto* pl : {&r.gustPos, &r.gustNeg})
        for (const auto& p : pl->points) pl->scalar.push_back(p.y);
    return r;
}

double vnEnvelope(const VnInput& in, const VnResult& r, double V, bool positive) {
    // линия порыва: 0…VC — по Пратту с Ude(VC), VC…VD — линейно до точки VD
    double g;
    if (V <= in.VC) g = 1 + (r.prattCpos - 1) * V / in.VC;
    else if (V <= in.VD) g = r.prattCpos + (r.prattDpos - r.prattCpos) * (V - in.VC) / (in.VD - in.VC);
    else g = r.prattDpos;
    if (positive) return std::min(std::pow(V / r.VS1, 2), std::max(V <= in.VD ? in.nPos : 0.0, g));
    const double gn = 2 - g;  // симметрично относительно n = 1
    const double stall = r.VSneg > 0 ? -std::pow(V / r.VSneg, 2) : -1e30;
    return std::max(stall, std::min(V <= in.VD ? in.nNeg : 0.0, gn));
}

// ---------------------------------------------------------------------------------------------
namespace {

struct Half {
    std::string key, surfaceId;
    int side = 1;
    std::vector<int> strips;  // индексы полос модели в порядке модели
    std::vector<LoadStrip> ls;
    std::vector<PointLoad> pl;
    Vec3 rootPoint;
    LoadStrip rootAx;
    double massKg = 0;
    std::vector<LoadsMass> mass;  // массы на половине (для балочной модели), независимо от massRelief
};

// Направление подъёмной силы: перпендикуляр к скорости воздуха в плоскости симметрии (ẑ без компоненты по v̂).
Vec3 liftDir(const FlightCondition& fc) {
    const Vec3 v = airVelocity(fc);
    const Vec3 z{0, 0, 1};
    if (v.norm() < 1e-9) return z;
    const Vec3 vh = v.normalized();
    const Vec3 l = z - vh * z.dot(vh);
    return l.norm() > 1e-9 ? l.normalized() : z;
}

// α, при котором подъёмная сила (F·L̂, перпендикулярно скорости) равна n·M·g: секущие по α, рули из fc.
// n — как в CS-VLA 321: составляющая внешних сил по нормали к траектории, отнесённая к весу.
AircraftEval solveAlphaForN(const Aircraft& ac, FlightCondition& fc, const EvalOptions& eo, double target,
                            std::string& note) {
    auto fz = [&](double a) {
        FlightCondition f = fc;
        f.alphaDeg = a;
        AircraftEval e = evaluateAircraft(ac, f, eo);
        return std::make_pair(e.pr.total.force.dot(liftDir(f)), e);
    };
    double a0 = fc.alphaDeg, a1 = fc.alphaDeg + (target >= 0 ? 2.0 : -2.0);
    auto r0 = fz(a0), r1 = fz(a1);
    for (int it = 0; it < 25; ++it) {
        const double f0 = r0.first - target, f1 = r1.first - target;
        if (std::fabs(f1) <= std::max(0.02, 5e-4 * std::fabs(target))) {
            fc.alphaDeg = a1;
            return r1.second;
        }
        double a2 = std::fabs(f1 - f0) > 1e-9 ? a1 - f1 * (a1 - a0) / (f1 - f0) : a1 + 1;
        a2 = clampd(a2, -25.0, 30.0);
        a0 = a1; r0 = r1;
        a1 = a2; r1 = fz(a1);
    }
    note = "loads: α для заданной перегрузки не найден за 25 шагов (срыв?), взята последняя точка";
    fc.alphaDeg = a1;
    return r1.second;
}

double coefCL(const Aircraft& ac, const FlightCondition& fc0, const EvalOptions& eo, double a) {
    FlightCondition f = fc0;
    f.alphaDeg = a;
    f.rotors.clear();
    return evaluateAircraft(ac, f, eo).pr.coeffs.CL;
}

class LoadsSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "loads", "Нагрузки на конструкцию (V–n, Q, M, T)",
            "VLM + вязкая поправка по полосам, разгрузка массами −(m/M)·F, силы роторов на поверхности; "
            "манёвр CS-VLA 337, порыв по Пратту (CS-VLA 341 / ASTM F2245)",
            CapLoads | CapSurface3D | CapViscous | CapRotor, kLoadsVersion,
            std::vector<SolverInfo::Option>{
                makeOption("n", "Перегрузка n", "", "пусто — точка как задана; число — подобрать режим под n; design / design- — по V–n"),
                makeOption("mode", "Как получить n", "", "trim (балансировка, n > 0), alpha (подбор α при заданных рулях), point"),
                makeOption("elasticAxis", "Упругая ось, доля хорды", "0.25", "ось кручения и точка моментов сечения"),
                makeOption("rotorMounts", "Роторы на поверхностях", "auto", "auto — по полю Rotor.mountedOn, для незаданных по геометрии; none; или rotorId:surfaceId через запятую"),
                makeOption("rootStation", "Станция у борта, м", "", "м от оси вдоль половины (изгиб у борта); body — по полуширине фюзеляжа у корневой хорды"),
                makeOption("massRelief", "Разгрузка массами", "auto", "auto — массы в плане половины и surface:<id>; none — без разгрузки"),
                makeOption("safetyFactor", "Коэффициент безопасности", "1.5", "расчётная = эксплуатационная × f (CS-VLA 303)"),
                makeOption("maxRootBending_Nm", "Допустимый корневой изгиб, Н·м", "", "расчётный (×f); пусто — не проверять"),
                makeOption("vn", "Диаграмма V–n", "1", "0 — не строить"),
                makeOption("VC", "VC, м/с EAS", "", "пусто — скорость точки"),
                makeOption("VD", "VD, м/с EAS", "", "пусто — 1.25·VC (минимум CS-VLA 335)"),
                makeOption("nPos", "n манёвра +", "3.8", "CS-VLA 337"),
                makeOption("nNeg", "n манёвра −", "-1.5", "CS-VLA 337"),
                makeOption("Ude", "Порыв при VC, м/с EAS", "15.24", "при VD — половина"),
                makeOption("CLmax", "CLmax аппарата", "", "пусто — перебор α по VLM"),
                makeOption("CLmin", "CLmin аппарата", "", "пусто — перебор α по VLM"),
                makeOption("mass", "Масса, кг", "", "если в проекте нет масс"),
                makeOption("nSpanWing", "Панелей по размаху (крыло)", "20", ""),
                makeOption("nChord", "Панелей по хорде", "4", "")});
        return i;
    }

    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fcIn, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fcIn;
        try {
            solve(ac, fcIn, o, sink, pr, nullptr);
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("loads: ") + e.what()));
        }
        return pr;
    }

public:
    // out != nullptr — вернуть половины с полосами, сосредоточенными нагрузками и массами (computeLoads)
    static void solve(const Aircraft& ac, const FlightCondition& fcIn, const std::map<std::string, std::string>& o,
                      const ProgressSink& sink, PointResult& pr, std::vector<LoadsHalf>* out) {
        std::map<std::string, std::string> oo = o;
        if (!oo.count("nSpanWing")) oo["nSpanWing"] = "20";
        if (!oo.count("nSpanOther")) oo["nSpanOther"] = "10";
        if (!oo.count("nChord")) oo["nChord"] = "4";
        if (!oo.count("fields")) oo["fields"] = "0";
        if (ac.surfaces.empty()) {
            pr.status = Status::InvalidInput;
            pr.messages.push_back(makeMessage(Message::Level::Error, "loads: нет несущих поверхностей"));
            return;
        }
        const MassProperties mp0 = computeMassProperties(ac, fcIn);
        const double M = mp0.mass > 0 ? mp0.mass : optNum(o, "mass", 0);
        const double sf = optNum(o, "safetyFactor", 1.5);
        const MacInfo mac = meanAerodynamicChord(ac);
        const double S = ac.refArea > 0 ? ac.refArea : mac.area;
        const double bspan = ac.refSpan > 0 ? ac.refSpan : mac.span;
        std::vector<Message>& msg = pr.messages;

        // ---- V–n
        std::optional<VnResult> vn;
        VnInput vnIn;
        const std::string nStr = optStr(o, "n", "");
        if (optNum(o, "vn", 1) != 0 || nStr.rfind("design", 0) == 0) {
            if (M <= 0) {
                msg.push_back(makeMessage(Message::Level::Warning, "loads: нет массы — V–n не строится (опция mass)"));
            } else {
                EvalOptions ea = evalOptionsFrom(oo, "vlm");
                ea.fields = false;
                ea.rotors = false;
                VnInput in;
                in.mass = M;
                in.S = S;
                in.meanChord = bspan > 0 ? S / bspan : mac.mac;
                in.rho = fcIn.atm.rho;
                const double sig = std::sqrt(fcIn.atm.rho / kRho0);
                FlightCondition fa = fcIn;
                fa.airspeed = std::max(fcIn.airspeed, 5.0);
                in.CLalpha = (coefCL(ac, fa, ea, 2.0) - coefCL(ac, fa, ea, -2.0)) / deg2rad(4.0);
                double clMax = optNum(o, "CLmax", std::nan("")), clMin = optNum(o, "CLmin", std::nan(""));
                if (std::isnan(clMax) || std::isnan(clMin)) {
                    double hi = -1e9, lo = 1e9;
                    for (int a = -20; a <= 24; a += 2) {
                        if (sink.isCancelled()) { pr.status = Status::Cancelled; return; }
                        const double cl = coefCL(ac, fa, ea, a);
                        hi = std::max(hi, cl);
                        lo = std::min(lo, cl);
                    }
                    if (std::isnan(clMax)) clMax = hi;
                    if (std::isnan(clMin)) clMin = lo;
                    msg.push_back(makeMessage(Message::Level::Warning,
                                              "loads: CLmax/CLmin по перебору α −20…24° (VLM + поляры) без балансировки, рули 0. "
                                              "У сбалансированного аппарата при нагрузке ГО вниз CLmax меньше, VS1 выше — "
                                              "для расчётных нагрузок задайте CLmax/CLmin опциями (балансировка, продувка, полёт)"));
                }
                in.CLmax = clMax;
                in.CLmin = clMin;
                in.VC = optNum(o, "VC", fcIn.airspeed * sig);
                in.VD = optNum(o, "VD", 1.25 * in.VC);
                in.nPos = optNum(o, "nPos", 3.8);
                in.nNeg = optNum(o, "nNeg", -1.5);
                in.UdeC = optNum(o, "Ude", 15.24);
                in.UdeD = 0.5 * in.UdeC;
                if (in.CLalpha <= 0 || in.CLmax <= 0 || in.VC <= 0) {
                    msg.push_back(makeMessage(Message::Level::Warning, "loads: V–n не строится — CLα, CLmax или VC не положительны"));
                } else {
                    vn = vnDiagram(in);
                    vnIn = in;
                    auto& sc = pr.scalars;
                    sc["vn_CLalpha_per_rad"] = in.CLalpha;
                    sc["vn_CLmax"] = in.CLmax;
                    sc["vn_CLmin"] = in.CLmin;
                    sc["vn_VS1_EAS"] = vn->VS1;
                    sc["vn_VA_EAS"] = vn->VA;
                    sc["vn_VC_EAS"] = in.VC;
                    sc["vn_VD_EAS"] = in.VD;
                    sc["vn_mu_g"] = vn->muG;
                    sc["vn_k_g"] = vn->kG;
                    sc["vn_VA_design_EAS"] = vn->VAdesign;
                    sc["vn_VB_EAS"] = vn->VB;
                    sc["vn_n_gust_VC_pos_pratt"] = vn->prattCpos;
                    sc["vn_n_gust_VC_neg_pratt"] = vn->prattCneg;
                    sc["vn_n_gust_VD_pos_pratt"] = vn->prattDpos;
                    sc["vn_n_gust_VD_neg_pratt"] = vn->prattDneg;
                    sc["vn_n_gust_VC_pos"] = vn->nGustCpos;
                    sc["vn_n_gust_VC_neg"] = vn->nGustCneg;
                    sc["vn_n_gust_VD_pos"] = vn->nGustDpos;
                    sc["vn_n_gust_VD_neg"] = vn->nGustDneg;
                    sc["vn_n_design_pos"] = vn->nDesignPos;
                    sc["vn_n_design_neg"] = vn->nDesignNeg;
                    pr.lines.push_back(vn->maneuver);
                    pr.lines.push_back(vn->gustPos);
                    pr.lines.push_back(vn->gustNeg);
                    char buf[400];
                    if (vn->gustStallLimited) {
                        std::snprintf(buf, sizeof buf,
                                      "loads: порыв упирается в CLmax/CLmin — n порыва ограничен линией сваливания "
                                      "(при VC %.1f м/с: по Пратту %.2f, предел CLmax %.2f); VB = %.1f м/с EAS. "
                                      "Расчётная точка — CLmax при этой скорости",
                                      in.VC, vn->prattCpos, vn->nGustCpos, vn->VB);
                        msg.push_back(makeMessage(Message::Level::Info, buf));
                    }
                    if (in.VC < vn->VA) {
                        std::snprintf(buf, sizeof buf,
                                      "loads: VC %.1f м/с ниже VS1·√n+ = %.1f м/с — по CS-VLA 335(c) VA = VC; "
                                      "при VC манёвр ограничен CLmax (n = %.2f), n+ %.2f достигается от %.1f м/с",
                                      in.VC, vn->VA, std::pow(in.VC / vn->VS1, 2), in.nPos, vn->VA);
                        msg.push_back(makeMessage(Message::Level::Warning, buf));
                    }
                    if (vn->nGustCpos > in.nPos)
                        pr.findings.push_back(makeFinding(
                            DesignFinding::Severity::Warning, "gust_exceeds_maneuver", "structure",
                            "Перегрузка от порыва при VC (с ограничением CLmax) больше манёвренной: расчётный случай — порыв",
                            "aircraft",
                            vn->nGustCpos, in.nPos, "", "конструкцию считать на n порыва; снизить VC или поднять нагрузку на крыло"));
                }
            }
        }
        if (sink.isCancelled()) { pr.status = Status::Cancelled; return; }

        // ---- рабочая точка
        FlightCondition fc = fcIn;
        double nTarget = std::nan("");
        // design — огибающая V–n при скорости точки (EAS): не выше линии сваливания при этой скорости
        const double Veas = fcIn.airspeed * std::sqrt(fcIn.atm.rho / kRho0);
        if ((nStr == "design" || nStr == "design-") && vn) {
            nTarget = vnEnvelope(vnIn, *vn, Veas, nStr == "design");
            char b[300];
            std::snprintf(b, sizeof b, "loads: n = %s при %.1f м/с EAS — огибающая V–n %.3f (вся диаграмма: %.3f … %.3f)",
                          nStr.c_str(), Veas, nTarget, vn->nDesignNeg, vn->nDesignPos);
            msg.push_back(makeMessage(Message::Level::Info, b));
            pr.scalars["loads_n_target"] = nTarget;
        }
        else if (!nStr.empty() && nStr.rfind("design", 0) != 0) nTarget = std::stod(nStr);
        else if (!nStr.empty()) throw std::runtime_error("n = " + nStr + ": нет диаграммы V–n");
        std::string mode = optStr(o, "mode", "");
        bool thrust = false;
        for (const auto& r : ac.rotors) {
            auto it = fc.rotors.find(r.id);
            thrust = thrust || it == fc.rotors.end() || it->second.enabled;
        }
        if (mode.empty()) {
            mode = std::isnan(nTarget) ? "point" : (nTarget > 0 && M > 0 && thrust ? "trim" : "alpha");
            if (mode == "alpha" && nTarget > 0 && M > 0)
                msg.push_back(makeMessage(Message::Level::Info, "loads: роторов нет — балансировка ΣFx = 0 невозможна, n подбирается по α"));
        }
        AircraftEval ev;
        EvalOptions eo;
        if (mode == "trim") {
            if (std::isnan(nTarget) || nTarget <= 0) throw std::runtime_error("mode = trim: нужна перегрузка n > 0");
            eo = evalOptionsFrom(oo, "trim");
            Aircraft acN = ac;  // вес ×n при тех же ЦТ и инерции: балансировка «как в горизонтальном полёте» при n·W
            for (auto& m : acN.masses) m.mass *= nTarget;
            TrimOptions to;
            to.massOverride = nTarget * optNum(o, "mass", 0);
            TrimResult tr = trimAircraft(acN, fc, eo, to);
            ev = tr.eval;
            fc.alphaDeg = tr.alphaDeg;
            for (auto& [k, v] : tr.controlsDeg) fc.controlsDeg[k] = v;
            for (auto& [k, v] : tr.rpm) fc.rotors[k].rpm = v;
            pr.scalars["trim_converged"] = tr.converged;
            pr.scalars["trim_alpha_deg"] = tr.alphaDeg;
            for (auto& [k, v] : tr.controlsDeg) pr.scalars["trim_" + k + "_deg"] = v;
            if (!tr.converged || !tr.feasible) {
                pr.status = Status::NotConverged;
                msg.push_back(makeMessage(Message::Level::Warning, "loads: балансировка при n = " + std::to_string(nTarget) +
                                                                       " не сошлась или вне хода рулей — нагрузки по последней итерации"));
            }
        } else if (mode == "alpha") {
            if (std::isnan(nTarget)) throw std::runtime_error("mode = alpha: нужна перегрузка n");
            if (M <= 0) throw std::runtime_error("mode = alpha: нет массы (опция mass)");
            eo = evalOptionsFrom(oo, "coupled");
            std::string note;
            ev = solveAlphaForN(ac, fc, eo, nTarget * M * kG0, note);
            if (!note.empty()) { msg.push_back(makeMessage(Message::Level::Warning, note)); pr.status = Status::NotConverged; }
            msg.push_back(makeMessage(Message::Level::Info, "loads: α подобран под n без балансировки по тангажу (рули как заданы)"));
            pr.scalars["loads_alpha_deg"] = fc.alphaDeg;
        } else if (mode == "point") {
            eo = evalOptionsFrom(oo, "coupled");
            ev = evaluateAircraft(ac, fc, eo);
        } else {
            throw std::runtime_error("mode = " + mode + ": ожидалось trim, alpha или point");
        }
        const Status stKeep = pr.status;
        std::vector<Message> keepMsg = std::move(pr.messages);
        std::vector<DesignFinding> keepFind = std::move(pr.findings);
        auto keepLines = std::move(pr.lines);
        auto keepScalars = std::move(pr.scalars);
        pr = ev.pr;
        pr.condition = fc;
        if (stKeep != Status::Ok) pr.status = stKeep;
        pr.messages.insert(pr.messages.begin(), keepMsg.begin(), keepMsg.end());
        pr.findings.insert(pr.findings.end(), keepFind.begin(), keepFind.end());
        pr.lines.insert(pr.lines.end(), keepLines.begin(), keepLines.end());
        for (auto& [k, v] : keepScalars) pr.scalars[k] = v;

        // ---- модель той же геометрии, что в evaluateAircraft
        VlmOptions vo = eo.vlm;
        vo.jointDeg = jointAngles(ac, fc);
        if (eo.groundEffect && fc.heightAboveGround >= 0) vo.groundZ = ev.ref.z - fc.heightAboveGround;
        auto mdl = vlmModelFor(applySurfaceTilts(ac, fc.controlsDeg), vo);
        const auto& strips = mdl->strips();
        const auto& panels = mdl->panels();
        if (ev.vlm.panelForce.size() != panels.size() || ev.vlm.stripCl.size() != strips.size())
            throw std::runtime_error("решение VLM не совпадает с моделью (" + std::to_string(ev.vlm.panelForce.size()) + " / " +
                                     std::to_string(panels.size()) + " панелей) — поверхности не считались?");
        const double xea = clampd(optNum(o, "elasticAxis", 0.25), 0.0, 1.0);
        const Vec3 vAir = airVelocity(fc);

        // ---- половины и полосы
        std::map<std::string, Half> halves;
        std::vector<std::string> order;
        for (std::size_t i = 0; i < strips.size(); ++i) {
            const VlmStrip& st = strips[i];
            const std::string key = st.surfaceId + (st.side > 0 ? "" : ":left");
            if (!halves.count(key)) order.push_back(key);
            Half& h = halves[key];
            h.key = key;
            h.surfaceId = st.surfaceId;
            h.side = st.side;
            h.strips.push_back(static_cast<int>(i));
            LoadStrip ls;
            ls.s = st.spanCoord;
            ls.width = st.width;
            ls.chord = st.chord;
            ls.eSpan = (st.sHat * static_cast<double>(st.side)).normalized();
            ls.eNormal = orthoUnit(st.n0, ls.eSpan);
            const VlmPanel& pf = panels[st.panels.front()];
            const VlmPanel& pb = panels[st.panels.back()];
            const Vec3 le = (pf.corners[0] + pf.corners[1]) * 0.5, te = (pb.corners[2] + pb.corners[3]) * 0.5;
            ls.eChord = orthoUnit(te - le, ls.eSpan);
            ls.axisPoint = le + (te - le) * xea;
            ls.forcePoint = st.qc;
            for (int p : st.panels) {
                ls.force += ev.vlm.panelForce[p];
                ls.moment += (panels[p].mid - st.qc).cross(ev.vlm.panelForce[p]);
            }
            // вязкие добавки — как в VlmModel::solve: сопротивление в 1/4 хорды и момент cm − cm тонкого профиля
            if (eo.viscous && i < ev.vlm.stripQ.size() && ev.vlm.stripQ[i] > 1e-9) {
                Vec3 v = vAir - st.sHat * vAir.dot(st.sHat);
                if (v.norm() > 1e-9) {
                    const double qa = ev.vlm.stripQ[i] * st.chord * st.width;
                    ls.force += v.normalized() * (qa * ev.vlm.stripCd[i]);
                    ls.moment += st.sHat * (qa * st.chord * (ev.vlm.stripCm[i] - st.cmThin));
                }
            }
            h.ls.push_back(ls);
        }
        for (auto& [k, h] : halves) {
            const LoadStrip* r = &h.ls.front();
            for (const auto& l : h.ls)
                if (l.s < r->s) r = &l;
            h.rootAx = *r;
            h.rootPoint = r->axisPoint - r->eSpan * (r->s - 0.0);
        }
        auto spanOf = [](const Half& h, const Vec3& p) { return (p - h.rootPoint).dot(h.rootAx.eSpan); };
        auto halfFor = [&](const std::string& surf, double y) -> Half* {
            auto it = halves.find(surf + (y < 0 ? ":left" : ""));
            if (it == halves.end()) it = halves.find(surf);
            return it == halves.end() ? nullptr : &it->second;
        };

        // ---- проверка: сумма сил полос = силы поверхностей VLM
        {
            std::map<std::string, Vec3> sum;
            for (auto& [k, h] : halves)
                for (const auto& l : h.ls) sum[h.surfaceId] += l.force;
            double worst = 0;
            for (const auto& [sid, F] : sum) {
                auto it = ev.vlm.byComponent.find(sid);
                if (it == ev.vlm.byComponent.end()) continue;
                const double ref = std::max(it->second.force.norm(), 1e-6);
                const double err = (F - it->second.force).norm() / ref;
                pr.scalars["loads_check_force_rel_err_" + keySafe(sid)] = err;
                worst = std::max(worst, err);
            }
            if (worst > 0.01)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                                                  "loads: сумма сил полос отличается от VLM на " + std::to_string(100 * worst) +
                                                      " % (струи винтов: направление сопротивления полос взято по набегающему потоку)"));
        }

        // ---- роторы на поверхностях: rotorMounts = auto (mountedOn, затем геометрия) | none | rotorId:surfaceId,...
        const Vec3 Fext = ev.pr.total.force;
        struct Mount { Half* half = nullptr; Vec3 hub, pivot, onSurface; };
        std::map<std::string, Mount> mounts;
        auto stripAt = [](const Half& h, double s) -> const LoadStrip* {
            const LoadStrip* best = nullptr;
            for (const auto& l : h.ls)
                if (std::fabs(s - l.s) <= 0.5 * l.width + 1e-9) best = &l;
            return best;
        };
        auto hubOf = [&](const Rotor& rot) {
            for (const auto& r : ev.rotors)
                if (r.id == rot.id) return r.pose.hub;
            return rot.hub;
        };
        auto addMount = [&](const Rotor& rot, Half* h) {
            Mount m;
            m.half = h;
            m.hub = hubOf(rot);
            m.pivot = rot.tiltPivot;
            const double s = std::max(spanOf(*h, rot.tiltPivot), 0.0);
            const LoadStrip* l = stripAt(*h, s);
            m.onSurface = l ? l->axisPoint + l->eSpan * (s - l->s) : h->rootPoint + h->rootAx.eSpan * s;
            mounts[rot.id] = m;
        };
        const std::string mountOpt = optStr(o, "rotorMounts", "auto");
        if (mountOpt == "auto") {
            // 1) явное крепление из модели (контракт v0.6: Rotor.mountedOn / mountedSide) — первым;
            // 2) геометрия — только для роторов без mountedOn.
            std::string listField, list;
            for (const auto& rot : ac.rotors) {
                if (rot.mountedOn.empty()) continue;
                const double ySide = rot.mountedSide != 0 ? double(rot.mountedSide) : rot.hub.y;
                Half* h = halfFor(rot.mountedOn, ySide);
                if (!h)
                    throw std::runtime_error("ротор " + rot.id + ": mountedOn \"" + rot.mountedOn +
                                             "\" — нет такой несущей поверхности в расчёте нагрузок");
                addMount(rot, h);
                listField += (listField.empty() ? "" : ", ") + rot.id + ":" + h->key;
            }
            for (const auto& rot : ac.rotors) {
                if (!rot.mountedOn.empty()) continue;
                for (auto& [k, h] : halves) {
                    const Vec3& pv = rot.tiltPivot;
                    if ((h.side > 0 && pv.y < 1e-3 && h.rootAx.eSpan.y > 0.3) || (h.side < 0 && pv.y > -1e-3)) continue;
                    const double s = spanOf(h, pv);
                    if (s <= 0.02) continue;
                    const LoadStrip* l = stripAt(h, s);
                    if (!l) continue;
                    const Vec3 d = pv - (l->axisPoint + l->eSpan * (s - l->s));
                    const double xc = d.dot(l->eChord) / l->chord;
                    if (std::fabs(xc) <= 3.0 && std::fabs(d.dot(l->eNormal)) <= 0.5 * l->chord) {
                        addMount(rot, &h);
                        list += (list.empty() ? "" : ", ") + rot.id + ":" + h.key;
                        break;
                    }
                }
            }
            if (!listField.empty())
                msg.push_back(makeMessage(Message::Level::Info, "loads: роторы на поверхностях по полю mountedOn: " + listField));
            if (!list.empty())
                msg.push_back(makeMessage(Message::Level::Info,
                                          "loads: роторы на поверхностях определены по геометрии (ось поворота в плане половины, "
                                          "до 3 хорд от упругой оси): " + list + ". Другое крепление — опция rotorMounts"));
        } else if (mountOpt != "none") {
            std::stringstream ss(mountOpt);
            for (std::string t; std::getline(ss, t, ',');) {
                if (t.empty()) continue;
                const auto c = t.find(':');
                if (c == std::string::npos) throw std::runtime_error("rotorMounts: ожидалось rotorId:surfaceId, auto или none, получено " + t);
                const std::string rid = t.substr(0, c), sid = t.substr(c + 1);
                const Rotor* rot = nullptr;
                for (const auto& r : ac.rotors)
                    if (r.id == rid) rot = &r;
                if (!rot) throw std::runtime_error("rotorMounts: нет ротора " + rid);
                Half* h = halfFor(sid, rot->tiltPivot.y);
                if (!h) throw std::runtime_error("rotorMounts: нет поверхности " + sid);
                addMount(*rot, h);
            }
        }
        for (const auto& [rid, m] : mounts) {
            for (const auto& re : ev.rotors) {
                if (re.id != rid || !re.active) continue;
                PointLoad pl;
                pl.name = "rotor:" + rid;
                pl.point = m.hub;
                pl.force = re.result.hubLoads.force;
                pl.moment = re.result.hubLoads.moment - (m.hub - re.result.hubLoads.ref).cross(pl.force);
                pl.s = std::max(spanOf(*m.half, m.hub), 0.0);
                m.half->pl.push_back(pl);
            }
        }
        pr.scalars["loads_rotors_mounted"] = static_cast<double>(mounts.size());

        // ---- разгрузка массами
        const std::string relief = optStr(o, "massRelief", "auto");
        if (relief != "auto" && relief != "none") throw std::runtime_error("massRelief = " + relief + ": ожидалось auto или none");
        // тела по оси аппарата (фюзеляж): масса внутри них не относится к крылу
        auto insideCenterBody = [&](const Vec3& r) {
            for (const Body& b : ac.bodies) {
                if (!b.tiltWithRotor.empty() || b.tilt || b.mirrorY || std::fabs(b.origin.y) > 1e-3 || b.stations.size() < 2) continue;
                const double x = r.x - b.origin.x;
                for (std::size_t i = 0; i + 1 < b.stations.size(); ++i) {
                    const auto &A = b.stations[i], &B = b.stations[i + 1];
                    if (x < std::min(A.x, B.x) || x > std::max(A.x, B.x)) continue;
                    const double t = std::fabs(B.x - A.x) > 1e-12 ? (x - A.x) / (B.x - A.x) : 0;
                    const double hw = A.halfWidth + (B.halfWidth - A.halfWidth) * t;
                    const double zt = A.zTop + (B.zTop - A.zTop) * t + b.origin.z;
                    const double zb = A.zBottom + (B.zBottom - A.zBottom) * t + b.origin.z;
                    if (std::fabs(r.y - b.origin.y) <= hw && r.z <= zt && r.z >= zb) return true;
                }
            }
            return false;
        };
        auto distToSegment = [](const Vec3& p, const Vec3& a, const Vec3& b) {
            const Vec3 ab = b - a;
            const double L2 = ab.dot(ab);
            const double t = L2 > 0 ? clampd((p - a).dot(ab) / L2, 0.0, 1.0) : 0.0;
            return (p - (a + ab * t)).norm();
        };
        int inBody = 0;
        const bool reliefOn = relief == "auto" && M > 0;
        if ((reliefOn || out) && !ac.masses.empty()) {
            Aircraft one = ac;
            for (const MassItem& it : ac.masses) {
                one.masses = {it};
                const MassProperties mi = computeMassProperties(one, fc);
                if (mi.mass <= 0) continue;
                const Vec3 f = reliefOn ? Fext * (-mi.mass / M) : Vec3{};
                const Vec3 r = mi.cg;
                Half* target = nullptr;
                // 1) на роторе, закреплённом на поверхности
                if (it.attachedTo.rfind("rotor:", 0) == 0) {
                    auto m = mounts.find(it.attachedTo.substr(6));
                    if (m != mounts.end()) target = m->second.half;
                }
                // 2) surface:<id> на плоскости симметрии — распределить по площади полос обеих половин
                if (!target && it.attachedTo.rfind("surface:", 0) == 0 && std::fabs(r.y) < 0.02 * std::max(bspan, 0.1)) {
                    const std::string sid = it.attachedTo.substr(8);
                    double area = 0;
                    for (auto& [k, h] : halves)
                        if (h.surfaceId == sid)
                            for (const auto& l : h.ls) area += l.chord * l.width;
                    if (area > 0) {
                        for (auto& [k, h] : halves)
                            if (h.surfaceId == sid)
                                for (const auto& l : h.ls) {
                                    const double w = l.chord * l.width / area;
                                    PointLoad pl;
                                    pl.name = it.name;
                                    pl.point = l.axisPoint;
                                    pl.force = f * w;
                                    pl.s = l.s;
                                    LoadsMass lm;
                                    lm.name = it.name;
                                    lm.mass = mi.mass * w;
                                    lm.point = l.axisPoint;
                                    lm.s = l.s;
                                    h.mass.push_back(lm);
                                    if (!reliefOn) continue;
                                    h.pl.push_back(pl);
                                    h.massKg += mi.mass * w;
                                }
                        continue;
                    }
                }
                // 3) на штанге закреплённого ротора: у отрезков втулка → крепление и ось поворота → крепление
                if (!target && it.attachedTo.empty())
                    for (auto& [rid, m] : mounts) {
                        const LoadStrip* l = stripAt(*m.half, std::max(spanOf(*m.half, m.onSurface), 0.0));
                        const double tol = std::max(0.05, 0.15 * (l ? l->chord : 0.0));
                        if (std::min(distToSegment(r, m.hub, m.onSurface), distToSegment(r, m.pivot, m.onSurface)) <= tol) {
                            target = m.half;
                            break;
                        }
                    }
                // 4) масса в плане половины поверхности (не внутри фюзеляжа и без привязки к другим узлам)
                if (!target && (it.attachedTo.empty() || it.attachedTo.rfind("surface:", 0) == 0)) {
                    if (insideCenterBody(r)) {
                        if (std::fabs(r.y) > 1e-3) ++inBody;   // вне плоскости симметрии — кандидат на крыло, но в фюзеляже
                        continue;
                    }
                    for (auto& [k, h] : halves) {
                        if (h.side > 0 && h.ls.front().eSpan.y > 0.3 && r.y < 1e-3) continue;   // правая — только y > 0
                        if (h.side < 0 && r.y > -1e-3) continue;
                        if (it.attachedTo.rfind("surface:", 0) == 0 && it.attachedTo.substr(8) != h.surfaceId) continue;
                        const LoadStrip* best = stripAt(h, spanOf(h, r));
                        if (!best) continue;
                        const Vec3 d = r - best->axisPoint;
                        const double xc = d.dot(best->eChord) / best->chord + xea;
                        const double zn = std::fabs(d.dot(best->eNormal)) / best->chord;
                        if (xc >= -0.25 && xc <= 1.25 && zn <= 0.5) { target = &h; break; }
                    }
                }
                if (!target) continue;
                PointLoad pl;
                pl.name = it.name;
                pl.point = r;
                pl.force = f;
                pl.s = std::max(spanOf(*target, r), 0.0);
                LoadsMass lm;
                lm.name = it.name;
                lm.mass = mi.mass;
                lm.point = r;
                lm.inertia = mi.inertia;
                lm.s = pl.s;
                target->mass.push_back(lm);
                if (!reliefOn) continue;
                target->pl.push_back(pl);
                target->massKg += mi.mass;
            }
        }
        pr.scalars["loads_masses_inside_fuselage_skipped"] = inBody;

        // ---- интегрирование и выход
        // n — по нормали к траектории (CS-VLA 321), n_z — по оси z аппарата (геометрии)
        pr.scalars["loads_n"] = M > 0 ? Fext.dot(liftDir(fc)) / (M * kG0) : std::nan("");
        pr.scalars["loads_nz"] = M > 0 ? Fext.z / (M * kG0) : std::nan("");
        pr.scalars["loads_mass_kg"] = M;
        const double maxRootB = optNum(o, "maxRootBending_Nm", 0);
        // станция у борта: число (м от оси вдоль половины) или body — наибольшая полуширина тел по оси аппарата
        // в пределах корневой хорды поверхности
        const std::string rsOpt = optStr(o, "rootStation", "");
        auto bodySide = [&](const Half& h) {
            double hw = 0;
            const double x0 = h.rootAx.axisPoint.x - xea * h.rootAx.chord - 0.05, x1 = x0 + h.rootAx.chord + 0.1;
            for (const Body& b : ac.bodies) {
                if (!b.tiltWithRotor.empty() || b.tilt || b.mirrorY || std::fabs(b.origin.y) > 1e-3) continue;
                for (int k = 0; k <= 20; ++k) {   // полуширина по интерполяции станций на корневой хорде
                    const double x = x0 + (x1 - x0) * k / 20.0 - b.origin.x;
                    for (std::size_t i = 0; i + 1 < b.stations.size(); ++i) {
                        const auto &A = b.stations[i], &B = b.stations[i + 1];
                        if (x < std::min(A.x, B.x) || x > std::max(A.x, B.x)) continue;
                        const double t = std::fabs(B.x - A.x) > 1e-12 ? (x - A.x) / (B.x - A.x) : 0;
                        hw = std::max(hw, A.halfWidth + (B.halfWidth - A.halfWidth) * t);
                    }
                }
            }
            return hw;
        };
        for (const std::string& key : order) {
            Half& h = halves[key];
            HalfLoads hl = integrateHalf(h.ls, h.pl, h.rootPoint);
            if (out) {
                LoadsHalf oh;
                oh.key = key;
                oh.surfaceId = h.surfaceId;
                oh.side = h.side;
                oh.strips = h.ls;
                std::sort(oh.strips.begin(), oh.strips.end(), [](const LoadStrip& a, const LoadStrip& b) { return a.s < b.s; });
                oh.loads = h.pl;
                oh.masses = h.mass;
                oh.rootPoint = h.rootPoint;
                oh.integrated = hl;
                out->push_back(std::move(oh));
            }
            if (!rsOpt.empty()) {
                const double s0 = rsOpt == "body" ? bodySide(h) : std::stod(rsOpt);
                if (s0 > 0) {
                    StationLoads st = loadsAtStation(h.ls, h.pl, s0);
                    const std::string ks = keySafe(key);
                    pr.scalars["loads_station_s_m_" + ks] = s0;
                    pr.scalars["loads_station_shear_N_" + ks] = st.shear;
                    pr.scalars["loads_station_bending_Nm_" + ks] = st.bending;
                    pr.scalars["loads_station_torsion_Nm_" + ks] = st.torsion;
                    pr.scalars["loads_station_bending_ultimate_Nm_" + ks] = sf * st.bending;
                }
            }
            // в SpanLoad — в порядке полос модели (порядок y из evaluateAircraft)
            for (auto& L : pr.spanLoads) {
                if (L.surfaceId != key) continue;
                std::vector<double> sOrder(h.ls.size());
                for (std::size_t i = 0; i < h.ls.size(); ++i) sOrder[i] = h.ls[i].s;
                L.shear.assign(h.ls.size(), 0);
                L.bendingMoment.assign(h.ls.size(), 0);
                L.torsion.assign(h.ls.size(), 0);
                for (std::size_t i = 0; i < h.ls.size(); ++i) {
                    const auto it = std::lower_bound(hl.s.begin(), hl.s.end(), sOrder[i] - 1e-12);
                    const std::size_t j = static_cast<std::size_t>(it - hl.s.begin());
                    if (j < hl.s.size()) {
                        L.shear[i] = hl.shear[j];
                        L.bendingMoment[i] = hl.bending[j];
                        L.torsion[i] = hl.torsion[j];
                    }
                }
            }
            const std::string ks = keySafe(key);
            auto& sc = pr.scalars;
            sc["loads_root_shear_N_" + ks] = hl.rootShear;
            sc["loads_root_shear_chord_N_" + ks] = hl.rootShearChord;
            sc["loads_root_bending_Nm_" + ks] = hl.rootBending;
            sc["loads_root_bending_inplane_Nm_" + ks] = hl.rootBendingInPlane;
            sc["loads_root_torsion_Nm_" + ks] = hl.rootTorsion;
            sc["loads_root_bending_ultimate_Nm_" + ks] = sf * hl.rootBending;
            sc["loads_relief_mass_kg_" + ks] = h.massKg;
            double bmax = 0;
            for (double b : hl.bending) bmax = std::max(bmax, std::fabs(b));
            sc["loads_max_abs_bending_Nm_" + ks] = std::max(bmax, std::fabs(hl.rootBending));
            // линии вдоль упругой оси
            std::vector<LoadStrip> sorted = h.ls;
            std::sort(sorted.begin(), sorted.end(), [](const LoadStrip& a, const LoadStrip& b) { return a.s < b.s; });
            const char* names[3] = {"loads_shear:", "loads_bending:", "loads_torsion:"};
            const std::vector<double>* vals[3] = {&hl.shear, &hl.bending, &hl.torsion};
            const double root[3] = {hl.rootShear, hl.rootBending, hl.rootTorsion};
            for (int q = 0; q < 3; ++q) {
                Polyline pl;
                pl.name = std::string(names[q]) + key;
                pl.points.push_back(h.rootPoint);
                pl.scalar.push_back(root[q]);
                for (std::size_t i = 0; i < sorted.size(); ++i) {
                    pl.points.push_back(sorted[i].axisPoint);
                    pl.scalar.push_back((*vals[q])[i]);
                }
                pr.lines.push_back(pl);
            }
            if (maxRootB > 0 && std::fabs(sf * hl.rootBending) > maxRootB)
                pr.findings.push_back(makeFinding(
                    DesignFinding::Severity::Critical, "root_bending_over_limit", "structure",
                    "Расчётный изгибающий момент в корне больше допустимого", "surface:" + h.surfaceId,
                    std::fabs(sf * hl.rootBending), maxRootB, "Н·м",
                    "усилить лонжерон у корня, снизить перегрузку (VC, n) или разгрузить крыло массами на размахе"));
        }
    }
};

}  // namespace

PointResult computeLoads(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& options,
                         const ProgressSink& sink, std::vector<LoadsHalf>& halves) {
    halves.clear();
    PointResult pr;
    pr.condition = fc;
    try {
        LoadsSolver::solve(ac, fc, options, sink, pr, &halves);
    } catch (const std::exception& e) {
        pr.status = Status::Error;
        pr.messages.push_back(makeMessage(Message::Level::Error, std::string("loads: ") + e.what()));
    }
    return pr;
}

void registerLoads(SolverRegistry& reg) {
    reg.add(LoadsSolver().info(), [] { return std::make_unique<LoadsSolver>(); });
}

}  // namespace vtol::physics
