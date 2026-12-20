// Решатели "structure" (прочность и жёсткость: прогиб, закрутка, напряжения, запасы, частоты) и "flutter"
// (флаттер p-k и дивергенция) по балочной модели (beam.hpp, flutter.hpp) и нагрузкам решателя loads.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <sstream>

#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/beam.hpp"
#include "vtol/physics/flutter.hpp"
#include "vtol/physics/loads.hpp"
#include "vtol/physics/vlm.hpp"
#include "vtol/physics/wing_geometry.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kRho0 = 1.225;
const char* kStructureVersion = "0.1.0";
const char* kFlutterVersion = "0.1.0";

std::string keySafe(std::string k) {
    for (auto& c : k)
        if (c == ':' || c == ' ' || c == '/') c = '_';
    return k;
}

std::string fmt(const char* f, double a, double b = 0, double c = 0, double d = 0) {
    char buf[256];
    std::snprintf(buf, sizeof buf, f, a, b, c, d);
    return buf;
}

const LiftingSurface* surfaceById(const Aircraft& ac, const std::string& id) {
    for (const auto& s : ac.surfaces)
        if (s.id == id) return &s;
    return nullptr;
}

std::vector<std::string> splitList(const std::string& s) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    for (std::string t; std::getline(ss, t, ',');) {
        while (!t.empty() && t.front() == ' ') t.erase(t.begin());
        while (!t.empty() && t.back() == ' ') t.pop_back();
        if (!t.empty()) out.push_back(t);
    }
    return out;
}

// Поверхности с силовым набором (опция surfaces — список id, пусто — все с structure).
std::vector<const LiftingSurface*> structuredSurfaces(const Aircraft& ac, const std::map<std::string, std::string>& o) {
    std::vector<const LiftingSurface*> out;
    const auto want = splitList(optStr(o, "surfaces", ""));
    for (const auto& s : ac.surfaces) {
        if (!s.structure) continue;
        if (!want.empty() && std::find(want.begin(), want.end(), s.id) == want.end()) continue;
        out.push_back(&s);
    }
    return out;
}

// Половины поверхностей с силовым набором по расчёту loads. Расчёт идёт отдельно для каждой упругой оси
// (опция loads elasticAxis одна на прогон). Возвращает результат первого прогона (линии, spanLoads, scalars loads).
struct HalfRun {
    LoadsHalf half;
    const LiftingSurface* surf = nullptr;
    double xea = 0.25;
};
PointResult runHalves(const Aircraft& ac, const FlightCondition& fc, std::map<std::string, std::string> lo,
                      const std::vector<const LiftingSurface*>& surfs, const ProgressSink& sink, std::vector<HalfRun>& out) {
    out.clear();
    std::map<double, std::vector<const LiftingSurface*>> byAxis;
    for (const auto* s : surfs) byAxis[elasticAxisFor(*s, ac.materials)].push_back(s);
    PointResult first;
    bool have = false;
    for (const auto& [xea, list] : byAxis) {
        lo["elasticAxis"] = fmt("%.12g", xea);
        std::vector<LoadsHalf> halves;
        PointResult pr = computeLoads(ac, fc, lo, sink, halves);
        if (pr.status == Status::Error || pr.status == Status::InvalidInput || pr.status == Status::Cancelled) return pr;
        for (auto& h : halves)
            for (const auto* s : list)
                if (h.surfaceId == s->id) out.push_back({h, s, xea});
        if (!have) { first = std::move(pr); have = true; }
        else {
            first.messages.insert(first.messages.end(), pr.messages.begin(), pr.messages.end());
            if (pr.status != Status::Ok) first.status = pr.status;
        }
    }
    return first;
}

void addModes(PointResult& pr, const BeamHalf& b, const std::vector<BeamMode>& modes) {
    const std::string ks = keySafe(b.key);
    for (std::size_t k = 0; k < modes.size(); ++k) {
        const std::string n = std::to_string(k + 1);
        pr.scalars["struct_mode" + n + "_Hz_" + ks] = modes[k].freqHz;
        pr.scalars["struct_mode" + n + "_torsion_fraction_" + ks] = modes[k].torsionEnergyFraction;
        Polyline pl;
        pl.name = "struct_mode" + n + ":" + b.key;
        double wmax = 0;
        for (std::size_t i = 1; i < b.node.size(); ++i) wmax = std::max(wmax, std::fabs(modes[k].q[3 * (i - 1)]));
        const double sc = wmax > 0 ? 0.1 * b.length() / wmax : 0;  // форма в масштабе 10 % длины
        pl.points.push_back(b.axisAt(0));
        pl.scalar.push_back(0);
        for (std::size_t i = 1; i < b.node.size(); ++i) {
            const double w = modes[k].q[3 * (i - 1)];
            const std::size_t e = b.elementAt(b.node[i] - 1e-9);
            pl.points.push_back(b.axisAt(b.node[i]) + b.el[e].eN * (w * sc));
            pl.scalar.push_back(w * sc);
        }
        pr.lines.push_back(pl);
    }
}

std::string modeKind(const BeamMode& m) {
    return m.torsionEnergyFraction > 0.7 ? "кручение" : m.torsionEnergyFraction < 0.3 ? "изгиб" : "изгиб+кручение";
}

// ------------------------------------------------------------------------------------------------
// Напряжения в силовых элементах на станциях половины.
struct MemberWorst {
    double rf = std::numeric_limits<double>::infinity();
    double sigma = 0, tau = 0, s = 0;   // расчётные (× f), Па; станция
    double allowB = 0, allowS = 0;
    std::string caseName, kind;         // kind: "изгиб" / "сдвиг"
};

void stressAtStations(const LoadsHalf& h, const LiftingSurface& surf, const std::vector<StructuralMaterial>& mats, double sf,
                      const BeamHalf& b, const std::string& caseName, std::map<std::string, MemberWorst>& worst,
                      std::vector<double>& rfAtStrip) {
    std::vector<std::pair<double, bool>> st;  // s, outboard side
    st.push_back({0.0, true});
    for (const auto& m : surf.structure->members) {
        for (double sb : {m.sStart, m.sEnd})
            if (sb > 1e-9 && sb < b.length() - 1e-9) {
                st.push_back({sb, false});
                st.push_back({sb, true});
            }
    }
    const std::size_t nStripSt = h.strips.size();
    for (const auto& l : h.strips) st.push_back({l.s, true});
    rfAtStrip.assign(nStripSt, std::numeric_limits<double>::infinity());
    for (std::size_t k = 0; k < st.size(); ++k) {
        const double s = st[k].first;
        StationLoads L;
        if (s <= 1e-12) {
            const HalfLoads& r = h.integrated;
            L.s = 0;
            L.shear = r.rootShear;
            L.shearChord = r.rootShearChord;
            L.bending = r.rootBending;
            L.bendingInPlane = r.rootBendingInPlane;
            L.torsion = r.rootTorsion;
        } else {
            L = loadsAtStation(h.strips, h.loads, s);
        }
        const double c = b.chordAt(s);
        const SectionTotals sec = sectionAt(surf, mats, s, c, st[k].second);
        double rfMin = std::numeric_limits<double>::infinity();
        for (const auto& ms : sec.members) {
            if (ms.zMax <= 0) continue;
            double sigma = 0, tau = 0;
            if (ms.bending && sec.EI > 0) {
                const double k1 = L.bending / sec.EI, k2 = sec.EIc > 0 ? L.bendingInPlane / sec.EIc : 0;
                sigma = memberSigma(ms, k1, k2, sec.xNA, sec.zNA);
                // поперечная сила делится по доле изгибной жёсткости относительно общей оси (со Штейнером)
                const double share = (ms.EI + ms.EA * std::pow(ms.zM - sec.zNA, 2)) / sec.EI;
                tau += ms.shearPerForce * std::hypot(L.shear, L.shearChord) * share;
            }
            if (ms.torsion && sec.GJ > 0 && ms.tauPerTwistRate > 0) tau += ms.tauPerTwistRate * std::fabs(L.torsion) / sec.GJ;
            sigma *= sf;
            tau *= sf;
            const double rfB = ms.allowBending > 0 && sigma > 0 ? ms.allowBending / sigma : std::numeric_limits<double>::infinity();
            const double rfS = ms.allowShear > 0 && tau > 0 ? ms.allowShear / tau : std::numeric_limits<double>::infinity();
            const double rf = std::min(rfB, rfS);
            rfMin = std::min(rfMin, rf);
            MemberWorst& w = worst[ms.name];
            if (rf < w.rf) {
                w.rf = rf;
                w.sigma = sigma;
                w.tau = tau;
                w.s = s;
                w.allowB = ms.allowBending;
                w.allowS = ms.allowShear;
                w.caseName = caseName;
                w.kind = rfB <= rfS ? "изгиб" : "сдвиг";
            }
        }
        if (k + nStripSt >= st.size()) rfAtStrip[k + nStripSt - st.size()] = rfMin;
    }
}

// ------------------------------------------------------------------------------------------------
class StructureSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "structure", "Прочность и жёсткость (балка)",
            "балка Эйлера–Бернулли + кручение Сен-Венана по силовому набору (трубы, обшивка по Бредту), нагрузки — "
            "решатель loads по V–n; σ = E·κ·z, τ по φ'; запас RF = допуск/(напряжение × f); частоты — МКЭ",
            CapLoads | CapSurface3D, kStructureVersion,
            std::vector<SolverInfo::Option>{
                makeOption("cases", "Случаи нагрузки (n)", "design,design-", "через запятую: design, design-, число n; см. loads"),
                makeOption("safetyFactor", "Коэффициент безопасности", "1.5", "расчётная = эксплуатационная × f"),
                makeOption("reserveWarn", "Порог малого запаса", "1.15", "RF ниже — Warning, ниже 1 — Critical"),
                makeOption("nModes", "Число форм колебаний", "6", ""),
                makeOption("surfaces", "Поверхности", "", "id через запятую; пусто — все с силовым набором"),
                makeOption("maxElementLength", "Макс. длина элемента, м", "", "пусто — элементы по полосам VLM"),
                makeOption("VC", "VC, м/с EAS", "", "для V–n (loads); пусто — скорость точки"),
                makeOption("VD", "VD, м/с EAS", "", "для V–n (loads)"),
                makeOption("nPos", "n манёвра +", "3.8", "CS-VLA 337"),
                makeOption("nNeg", "n манёвра −", "-1.5", "CS-VLA 337"),
                makeOption("CLmax", "CLmax аппарата", "", "для V–n (loads)"),
                makeOption("CLmin", "CLmin аппарата", "", "для V–n (loads)"),
                makeOption("mode", "Как получить n", "", "trim / alpha / point (loads)"),
                makeOption("mass", "Масса, кг", "", "если в проекте нет масс"),
                makeOption("nSpanWing", "Панелей по размаху (крыло)", "20", ""),
                makeOption("nChord", "Панелей по хорде", "4", "")});
        return i;
    }

    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            solve(ac, fc, o, sink, pr);
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("structure: ") + e.what()));
        }
        return pr;
    }

private:
    static void solve(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                      const ProgressSink& sink, PointResult& pr) {
        const auto surfs = structuredSurfaces(ac, o);
        if (surfs.empty()) {
            pr.status = Status::InvalidInput;
            pr.messages.push_back(makeMessage(Message::Level::Error,
                                              "structure: нет поверхностей с силовым набором (LiftingSurface.structure)"));
            return;
        }
        const double sf = optNum(o, "safetyFactor", 1.5), warnRF = optNum(o, "reserveWarn", 1.15);
        const int nModes = static_cast<int>(optNum(o, "nModes", 6));
        BeamOptions bo;
        bo.maxElementLength = optNum(o, "maxElementLength", 0);
        std::vector<std::string> cases = splitList(optStr(o, "cases", "design,design-"));
        if (cases.empty()) cases = {""};
        std::map<std::string, std::string> lo = o;
        for (const char* k : {"cases", "reserveWarn", "nModes", "surfaces", "maxElementLength"}) lo.erase(k);
        std::map<std::string, std::map<std::string, MemberWorst>> worst;   // половина → элемент
        std::map<std::string, std::vector<double>> rfLine;
        std::map<std::string, BeamHalf> beams;
        bool first = true;
        for (std::size_t ci = 0; ci < cases.size(); ++ci) {
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return; }
            sink.report(double(ci) / cases.size(), "structure: случай " + cases[ci]);
            lo["n"] = cases[ci];
            if (!first) lo["vn"] = "0";
            std::vector<HalfRun> halves;
            PointResult lr = runHalves(ac, fc, lo, surfs, sink, halves);
            if (lr.status == Status::Error || lr.status == Status::InvalidInput || lr.status == Status::Cancelled) {
                pr.status = lr.status;
                pr.messages.insert(pr.messages.end(), lr.messages.begin(), lr.messages.end());
                return;
            }
            const std::string ct = keySafe(cases[ci].empty() ? "point" : cases[ci]);
            if (first) {
                pr = lr;                              // нагрузки первого случая — линии, spanLoads, V–n
                pr.condition = fc;
            } else {
                for (auto& m : lr.messages) pr.messages.push_back(m);
                for (auto& f : lr.findings) {   // замечания loads о V–n одинаковы во всех случаях
                    bool dup = false;
                    for (const auto& g : pr.findings) dup = dup || (g.code == f.code && g.text == f.text);
                    if (!dup) pr.findings.push_back(f);
                }
                if (lr.status != Status::Ok) pr.status = lr.status;
            }
            if (lr.scalars.count("loads_n")) pr.scalars["struct_case_n_" + ct] = lr.scalars.at("loads_n");
            for (const HalfRun& hr : halves) {
                BeamHalf b = buildBeam(hr.half, *hr.surf, ac.materials, bo);
                if (ci == 0)
                    for (const auto& n : b.notes) pr.messages.push_back(makeMessage(Message::Level::Info, "structure: " + n));
                const BeamStatic bs = beamStatic(b, hr.half);
                const std::string ks = keySafe(b.key);
                pr.scalars["struct_tip_deflection_m_" + ks + "_" + ct] = bs.tipW;
                pr.scalars["struct_tip_twist_deg_" + ks + "_" + ct] = bs.tipPhiDeg;
                pr.scalars["struct_max_twist_deg_" + ks + "_" + ct] = bs.maxAbsPhiDeg;
                // контроль: реакция заделки = момент приложенных сил (равновесие балки, точно для прямой оси);
                // отличие от loads — оси корня loads по присоединённому вихрю (наклон ПК), у балки — по упругой оси
                const double ref = std::max(std::fabs(bs.appliedRootBending), 1e-9);
                pr.scalars["struct_check_root_bending_rel_err_" + ks + "_" + ct] = std::fabs(bs.rootBending - bs.appliedRootBending) / ref;
                pr.scalars["struct_root_bending_vs_loads_rel_" + ks + "_" + ct] =
                    std::fabs(bs.rootBending - hr.half.integrated.rootBending) / std::max(std::fabs(hr.half.integrated.rootBending), 1e-9);
                std::vector<double> rfs;
                stressAtStations(hr.half, *hr.surf, ac.materials, sf, b, cases[ci], worst[b.key], rfs);
                auto& line = rfLine[b.key];
                if (line.empty()) line = rfs;
                for (std::size_t i = 0; i < rfs.size() && i < line.size(); ++i) line[i] = std::min(line[i], rfs[i]);
                if (first) {
                    // прогиб под эксплуатационной нагрузкой первого случая — линия вдоль оси
                    Polyline pl;
                    pl.name = "struct_deflection:" + b.key;
                    for (std::size_t i = 0; i < b.node.size(); ++i) {
                        const std::size_t e = b.elementAt(std::max(b.node[i] - 1e-9, 0.0));
                        pl.points.push_back(b.axisAt(b.node[i]) + b.el[e].eN * bs.w[i]);
                        pl.scalar.push_back(bs.w[i]);
                    }
                    pr.lines.push_back(pl);
                    pr.scalars["struct_half_mass_kg_" + ks] = b.massTotal;
                }
                beams.emplace(b.key, std::move(b));
            }
            first = false;
        }
        // запасы
        double rfAll = std::numeric_limits<double>::infinity();
        for (auto& [key, members] : worst) {
            const std::string ks = keySafe(key);
            double rfHalf = std::numeric_limits<double>::infinity();
            std::string surfId = beams.count(key) ? beams.at(key).surfaceId : key;
            for (auto& [name, w] : members) {
                if (!std::isfinite(w.rf)) continue;
                const std::string mk = keySafe(name);
                pr.scalars["struct_rf_" + ks + "_" + mk] = w.rf;
                pr.scalars["struct_sigma_MPa_" + ks + "_" + mk] = w.sigma / 1e6;
                pr.scalars["struct_tau_MPa_" + ks + "_" + mk] = w.tau / 1e6;
                pr.scalars["struct_rf_s_m_" + ks + "_" + mk] = w.s;
                rfHalf = std::min(rfHalf, w.rf);
                const std::string rfTxt = w.rf > 1000 ? std::string("> 1000") : fmt("%.2f", w.rf);
                const std::string sigTxt = w.allowB > 0 ? fmt("σ %.1f МПа (допуск %.0f)", w.sigma / 1e6, w.allowB / 1e6)
                                                        : fmt("σ %.1f МПа (допуска нет — не проверяется)", w.sigma / 1e6);
                const std::string tauTxt = w.allowS > 0 ? fmt("τ %.1f МПа (допуск %.0f)", w.tau / 1e6, w.allowS / 1e6)
                                                        : fmt("τ %.1f МПа (допуска нет — не проверяется)", w.tau / 1e6);
                pr.messages.push_back(makeMessage(Message::Level::Info,
                                                  "structure: " + key + ", " + name + " — запас " + rfTxt + " (" + w.kind + ") на s = " +
                                                      fmt("%.3f", w.s) + " м, случай " + w.caseName + ": " + sigTxt + ", " + tauTxt +
                                                      ", расчётные × " + fmt("%.2f", sf)));
                if (w.rf < warnRF)
                    pr.findings.push_back(makeFinding(
                        w.rf < 1 ? DesignFinding::Severity::Critical : DesignFinding::Severity::Warning, "strength_reserve_low",
                        "structure",
                        "Малый запас прочности: " + name + " (" + key + "), " + w.kind + " на s = " + fmt("%.3f", w.s) + " м, случай " +
                            w.caseName,
                        "surface:" + surfId, w.rf, w.rf < 1 ? 1.0 : warnRF, "",
                        "увеличить стенку или диаметр элемента на этом участке, продлить внутренний элемент дальше по размаху, "
                        "снизить расчётную перегрузку"));
            }
            if (std::isfinite(rfHalf)) pr.scalars["struct_rf_min_" + ks] = rfHalf;
            rfAll = std::min(rfAll, rfHalf);
        }
        if (std::isfinite(rfAll)) pr.scalars["struct_rf_min"] = rfAll;
        for (auto& [key, line] : rfLine) {
            if (!beams.count(key)) continue;
            const BeamHalf& b = beams.at(key);
            Polyline pl;
            pl.name = "struct_rf:" + key;
            for (std::size_t i = 0; i < line.size() && i < b.strips.size(); ++i) {
                if (!std::isfinite(line[i])) continue;
                pl.points.push_back(b.strips[i].axisPoint);
                pl.scalar.push_back(line[i]);
            }
            if (!pl.points.empty()) pr.lines.push_back(pl);
        }
        // частоты: правая половина зеркальных поверхностей и незеркальные
        for (auto& [key, b] : beams) {
            const LiftingSurface* s = surfaceById(ac, b.surfaceId);
            if (s && s->mirrorY && b.side < 0) continue;
            const auto modes = beamModes(b, nModes);
            addModes(pr, b, modes);
            if (modes.empty()) {
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                                                  "structure: " + key + " — масс нет (massFromMembers = false и нет масс Aircraft::masses "
                                                  "на поверхности), частоты не посчитаны"));
                continue;
            }
            std::string t = "structure: " + key + ", частоты (корень заделан):";
            for (std::size_t k = 0; k < modes.size(); ++k) t += fmt(" %.2f Гц", modes[k].freqHz) + " (" + modeKind(modes[k]) + ")";
            if (static_cast<int>(modes.size()) < nModes)
                t += " — форм меньше " + std::to_string(nModes) + ": масса только в " + std::to_string(modes.size()) + " степенях свободы";
            pr.messages.push_back(makeMessage(Message::Level::Info, t));
        }
        pr.messages.push_back(makeMessage(Message::Level::Warning,
                                          "structure: устойчивость сжатых элементов не проверена (местная потеря устойчивости "
                                          "тонкостенных труб и обшивки, смятие) — один допуск на растяжение и сжатие"));
        pr.messages.push_back(makeMessage(
            Message::Level::Info,
            "structure: допущения — корень заделан (фюзеляж и хвостовая балка жёсткие), элементы сечения работают "
            "совместно (общая нейтральная ось по E·A, без центробежного члена EIxz), сдвиг от поперечной силы: труба 2Q/A, "
            "прямоугольная труба — поток в стенках, обшивка 2Q/A по обводу (поток по контуру не считается), ось — "
            "развёрнутая ломаная, стыки и узлы (втулки, "
            "клей, штифты) не проверяются — их считать отдельно; при massFromMembers масса набора входит в частоты, "
            "но не в разгрузку статики (в запас); оперение — только в случаях V–n аппарата (свои расчётные случаи "
            "оперения: порыв на оперение, полное отклонение руля — не входят)"));
    }
};

// ------------------------------------------------------------------------------------------------
// Поправка наклона cl_α полос по VLM: невязкое решение при α ± 0.5° и β ± 0.5°, местный угол — проекция
// изменения направления потока на нормаль полосы. Ключ — половина и spanCoord.
std::map<std::string, std::vector<double>> vlmLiftSlopeFactors(const Aircraft& ac, const FlightCondition& fc,
                                                               const std::map<std::string, std::string>& oo,
                                                               const std::vector<HalfRun>& halves, std::vector<Message>& msg) {
    EvalOptions eo = evalOptionsFrom(oo, "vlm");
    eo.viscous = false;
    eo.rotors = false;
    eo.fields = false;
    FlightCondition f0 = fc;
    f0.airspeed = std::max(fc.airspeed, 5.0);
    VlmOptions vo = eo.vlm;
    vo.jointDeg = jointAngles(ac, f0);
    auto mdl = vlmModelFor(applySurfaceTilts(ac, f0.controlsDeg), vo);
    const auto& strips = mdl->strips();
    auto run = [&](double da, double db, Vec3& vhat) {
        FlightCondition f = f0;
        f.alphaDeg += da;
        f.betaDeg += db;
        vhat = airVelocity(f).normalized();
        AircraftEval e = evaluateAircraft(ac, f, eo);
        return e.vlm.stripClInv;
    };
    Vec3 va0, va1, vb0, vb1;
    const auto ca0 = run(-0.5, 0, va0), ca1 = run(0.5, 0, va1), cb0 = run(0, -0.5, vb0), cb1 = run(0, 0.5, vb1);
    std::map<std::string, std::vector<double>> out;
    int unmatched = 0, clamped = 0;
    for (const HalfRun& hr : halves) {
        std::vector<double> f(hr.half.strips.size(), 1.0);
        for (std::size_t i = 0; i < hr.half.strips.size(); ++i) {
            const double s = hr.half.strips[i].s;
            bool found = false;
            for (std::size_t j = 0; j < strips.size() && j < ca0.size(); ++j) {
                const VlmStrip& vs = strips[j];
                if (vs.surfaceId != hr.half.surfaceId || vs.side != hr.half.side || std::fabs(vs.spanCoord - s) > 1e-9) continue;
                const double daA = (va1 - va0).dot(vs.n0), daB = (vb1 - vb0).dot(vs.n0);
                const bool useA = std::fabs(daA) >= std::fabs(daB);
                const double dcl = useA ? ca1[j] - ca0[j] : cb1[j] - cb0[j];
                const double da = useA ? daA : daB;
                double fi = std::fabs(da) > 1e-6 ? dcl / da / (2 * kPi) : 1.0;
                if (!(fi >= 0.05 && fi <= 1.5)) { fi = clampd(std::isfinite(fi) ? fi : 1.0, 0.05, 1.5); ++clamped; }
                f[i] = fi;
                found = true;
                break;
            }
            if (!found) ++unmatched;
        }
        out[hr.half.key] = f;
    }
    if (unmatched)
        msg.push_back(makeMessage(Message::Level::Warning,
                                  "flutter: " + std::to_string(unmatched) + " полос не найдено в VLM — для них cl_α = 2π"));
    if (clamped)
        msg.push_back(makeMessage(Message::Level::Warning,
                                  "flutter: у " + std::to_string(clamped) + " полос cl_α по VLM вне 0.05…1.5·2π — ограничено"));
    return out;
}

class FlutterSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "flutter", "Флаттер и дивергенция",
            "p-k (Hassig) по формам балки, нестационарная аэродинамика Теодорсена в полосах (cl_α 2π и/или по VLM); "
            "дивергенция — квазистатика K·u = q·A₀·u; эталон — крыло Goland",
            CapLoads | CapSurface3D | CapUnsteady, kFlutterVersion,
            std::vector<SolverInfo::Option>{
                makeOption("nModes", "Число форм в p-k", "6", ""),
                makeOption("VD", "VD, м/с EAS", "", "для проверки 1,2·VD (CS-VLA/CS-23 629); пусто — 1,25·скорость точки"),
                makeOption("vMax", "Верх перебора скорости, м/с TAS", "", "пусто — 1,5·1,2·VD (не меньше 30)"),
                makeOption("vStep", "Шаг скорости, м/с", "", "пусто — 1/300 диапазона"),
                makeOption("clAlpha", "Наклон cl полос", "both", "2pi — классическая теория полос; vlm — по VLM (3D); both — оба, берётся худший"),
                makeOption("structuralDamping", "Конструкционное демпфирование g", "0", "0 — в запас"),
                makeOption("surfaces", "Поверхности", "", "id через запятую; пусто — все с силовым набором"),
                makeOption("maxElementLength", "Макс. длина элемента, м", "", ""),
                makeOption("nSpanWing", "Панелей по размаху (крыло)", "20", ""),
                makeOption("nChord", "Панелей по хорде", "4", "")});
        return i;
    }

    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            solve(ac, fc, o, sink, pr);
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("flutter: ") + e.what()));
        }
        return pr;
    }

private:
    static void solve(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                      const ProgressSink& sink, PointResult& pr) {
        const auto surfs = structuredSurfaces(ac, o);
        if (surfs.empty()) {
            pr.status = Status::InvalidInput;
            pr.messages.push_back(makeMessage(Message::Level::Error,
                                              "flutter: нет поверхностей с силовым набором (LiftingSurface.structure)"));
            return;
        }
        const double rho = fc.atm.rho, sig = std::sqrt(rho / kRho0);
        const double VD = optNum(o, "VD", 1.25 * fc.airspeed * sig);
        if (!(VD > 0)) throw std::runtime_error("нужна VD (опция) или скорость точки > 0");
        FlutterOptions fo;
        fo.nModes = static_cast<int>(optNum(o, "nModes", 6));
        fo.rho = rho;
        fo.vMax = optNum(o, "vMax", std::max(30.0, 1.5 * 1.2 * VD / sig));
        fo.vStep = optNum(o, "vStep", 0);
        fo.structuralDamping = optNum(o, "structuralDamping", 0);
        const std::string clMode = optStr(o, "clAlpha", "both");
        if (clMode != "both" && clMode != "2pi" && clMode != "vlm") throw std::runtime_error("clAlpha = " + clMode + ": ожидалось both, 2pi или vlm");
        BeamOptions bo;
        bo.maxElementLength = optNum(o, "maxElementLength", 0);
        std::map<std::string, std::string> lo;
        for (const char* k : {"nSpanWing", "nSpanOther", "nChord", "rotorMounts", "mass"})
            if (o.count(k)) lo[k] = o.at(k);
        lo["n"] = "";
        lo["vn"] = "0";
        lo["mode"] = "point";
        lo["massRelief"] = "none";
        std::vector<HalfRun> halves;
        PointResult lr = runHalves(ac, fc, lo, surfs, sink, halves);
        if (lr.status == Status::Error || lr.status == Status::InvalidInput || lr.status == Status::Cancelled) {
            pr.status = lr.status;
            pr.messages = lr.messages;
            return;
        }
        std::map<std::string, std::vector<double>> fv;
        if (clMode != "2pi") {
            std::map<std::string, std::string> oo = lo;
            if (!oo.count("nSpanWing")) oo["nSpanWing"] = "20";
            if (!oo.count("nSpanOther")) oo["nSpanOther"] = "10";
            if (!oo.count("nChord")) oo["nChord"] = "4";
            fv = vlmLiftSlopeFactors(ac, fc, oo, halves, pr.messages);
        }
        if (fo.vMax / fc.atm.a > 0.3)
            pr.messages.push_back(makeMessage(Message::Level::Warning,
                                              "flutter: верх перебора M > 0.3 — несжимаемая теория Теодорсена занижает аэродинамику"));
        double vfMinEas = std::numeric_limits<double>::infinity(), vdMinEas = std::numeric_limits<double>::infinity();
        std::size_t done = 0;
        for (const HalfRun& hr : halves) {
            if (hr.surf->mirrorY && hr.half.side < 0) continue;   // зеркальная половина даёт то же
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return; }
            sink.report(double(done++) / halves.size(), "flutter: " + hr.half.key);
            BeamHalf b = buildBeam(hr.half, *hr.surf, ac.materials, bo);
            for (const auto& n : b.notes) pr.messages.push_back(makeMessage(Message::Level::Info, "flutter: " + n));
            const std::string ks = keySafe(b.key);
            struct Variant { std::string tag; std::vector<double> f; };
            std::vector<Variant> vars;
            if (clMode != "vlm") vars.push_back({"2pi", {}});
            if (clMode != "2pi") vars.push_back({"vlm", fv[b.key]});
            double vfHalf = std::numeric_limits<double>::infinity(), vdHalf = std::numeric_limits<double>::infinity();
            bool modesAdded = false;
            for (const Variant& v : vars) {
                const auto st = aeroStrips(b, v.f);
                FlutterResult r = flutterAnalysis(b, st, fo);
                if (!modesAdded) {
                    addModes(pr, b, r.modes);
                    modesAdded = true;
                    pr.scalars["struct_half_mass_kg_" + ks] = b.massTotal;
                }
                const std::string sfx = "_" + ks + "_" + v.tag;
                if (r.flutter) {
                    pr.scalars["flutter_V_TAS" + sfx] = r.Vf;
                    pr.scalars["flutter_V_EAS" + sfx] = r.Vf * sig;
                    pr.scalars["flutter_freq_Hz" + sfx] = r.omegaF / (2 * kPi);
                    pr.scalars["flutter_k" + sfx] = r.kF;
                    pr.scalars["flutter_mode" + sfx] = r.modeF + 1;
                    vfHalf = std::min(vfHalf, r.Vf);
                } else {
                    pr.scalars["flutter_none_below_V_TAS" + sfx] = fo.vMax;
                }
                if (r.divergence) {
                    pr.scalars["divergence_V_TAS" + sfx] = r.Vdiv;
                    pr.scalars["divergence_V_EAS" + sfx] = r.Vdiv * sig;
                    vdHalf = std::min(vdHalf, r.Vdiv);
                }
                if (v.tag == "vlm" && !v.f.empty()) {
                    double fm = 0, w = 0;
                    for (std::size_t i = 0; i < v.f.size(); ++i) {
                        fm += v.f[i] * b.strips[i].width * b.strips[i].chord;
                        w += b.strips[i].width * b.strips[i].chord;
                    }
                    pr.scalars["flutter_clalpha_factor_mean_" + ks] = w > 0 ? fm / w : 1;
                }
                if (!r.note.empty()) pr.messages.push_back(makeMessage(Message::Level::Warning, "flutter: " + b.key + ": " + r.note));
                for (const auto& br : r.branches) {
                    Polyline pz, pf;
                    pz.name = "flutter_zeta:" + b.key + ":" + v.tag + ":" + std::to_string(br.mode + 1);
                    pf.name = "flutter_freq:" + b.key + ":" + v.tag + ":" + std::to_string(br.mode + 1);
                    for (std::size_t i = 0; i < br.U.size(); ++i) {
                        pz.points.push_back({br.U[i], br.zeta[i], 0});
                        pz.scalar.push_back(br.zeta[i]);
                        pf.points.push_back({br.U[i], br.omega[i] / (2 * kPi), 0});
                        pf.scalar.push_back(br.omega[i] / (2 * kPi));
                    }
                    pr.lines.push_back(pz);
                    pr.lines.push_back(pf);
                }
                std::string t = "flutter: " + b.key + " (cl_α " + (v.tag == "2pi" ? "2π" : "по VLM") + "): ";
                t += r.flutter ? fmt("флаттер %.1f м/с TAS (%.1f EAS), %.2f Гц, k %.3f, ветвь ", r.Vf, r.Vf * sig, r.omegaF / (2 * kPi), r.kF) +
                                     std::to_string(r.modeF + 1) + " (" + modeKind(r.modes[static_cast<std::size_t>(r.modeF)]) + ")"
                               : fmt("флаттера нет до %.1f м/с TAS", fo.vMax);
                t += r.divergence ? fmt("; дивергенция %.1f м/с TAS (%.1f EAS)", r.Vdiv, r.Vdiv * sig) : std::string("; дивергенции нет");
                pr.messages.push_back(makeMessage(Message::Level::Info, t));
            }
            const double vfE = vfHalf * sig, vdE = vdHalf * sig;
            if (std::isfinite(vfE)) pr.scalars["flutter_V_EAS_" + ks] = vfE;
            if (std::isfinite(vdE)) pr.scalars["divergence_V_EAS_" + ks] = vdE;
            vfMinEas = std::min(vfMinEas, vfE);
            vdMinEas = std::min(vdMinEas, vdE);
            if (vfE < 1.2 * VD)
                pr.findings.push_back(makeFinding(DesignFinding::Severity::Critical, "flutter_margin_low", "structure",
                                                  "Скорость флаттера " + b.key + " ниже 1,2·VD (CS-VLA/CS-23 629)", "surface:" + b.surfaceId,
                                                  vfE, 1.2 * VD, "м/с EAS",
                                                  "поднять крутильную жёсткость, сместить массы (гондолы, грузы) вперёд от упругой оси"));
            if (vdE < 1.2 * VD)
                pr.findings.push_back(makeFinding(DesignFinding::Severity::Critical, "divergence_margin_low", "structure",
                                                  "Скорость дивергенции " + b.key + " ниже 1,2·VD", "surface:" + b.surfaceId, vdE, 1.2 * VD,
                                                  "м/с EAS", "поднять крутильную жёсткость или сместить упругую ось вперёд к 1/4 хорды"));
        }
        if (std::isfinite(vfMinEas)) pr.scalars["flutter_V_min_EAS"] = vfMinEas;
        if (std::isfinite(vdMinEas)) pr.scalars["divergence_V_min_EAS"] = vdMinEas;
        pr.scalars["flutter_VD_EAS"] = VD;
        pr.scalars["flutter_vmax_TAS"] = fo.vMax;
        pr.messages.push_back(makeMessage(
            Message::Level::Info,
            "flutter: допущения — корень заделан (фюзеляж, балка и узел крыла жёсткие), без рулей и их балансировки, без "
            "вихревого флаттера винтов (whirl) и гироскопии роторов, несжимаемый поток, полосы по нормали к оси"));
    }
};
}  // namespace

void registerStructure(SolverRegistry& reg) {
    reg.add(StructureSolver().info(), [] { return std::make_unique<StructureSolver>(); });
    reg.add(FlutterSolver().info(), [] { return std::make_unique<FlutterSolver>(); });
}

}  // namespace vtol::physics
