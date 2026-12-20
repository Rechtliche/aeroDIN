// test_structure.cpp — решатели "structure" и "flutter" через реестр:
//  1) обычный самолёт (вторая схема: крыло + ГО + киль, толкающий винт): лонжерон-труба по всему размаху;
//     реакция заделки балки = корневой изгиб loads, σ у корня = f·M·r/I вручную, левая и правая половины,
//     киль (незеркальная поверхность) — своя балка и частоты, замечание strength_reserve_low при тонкой трубе;
//  2) «самолёт Goland» (прямоугольное крыло 2 × 6.096 м, хорда 1.8288, жёсткости Goland, массы из элементов):
//     решатель flutter с cl_α = 2π — 137.2 м/с (Goland & Luke), замечание flutter_margin_low при VD 125 м/с;
//     средняя поправка cl_α по VLM ≈ CLα/2π несущей поверхности (Гельмгольд: 2πλ/(2 + √(λ² + 4)));
//  3) tilt-tri ред. 7.4 с силовым набором по чертежам (лист 6, 9; таблица прочности): прогибы, запасы,
//     частоты, флаттер — печать и проверка порядка величин против листа прочности пользователя.
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/physics/flutter.hpp"
#include "vtol/solver.hpp"

using namespace vtol;
namespace T = vtol::test;

namespace {
constexpr double kPi = 3.14159265358979323846;

class TestRegistry final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory f) override { items_[info.id] = {info, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) override { af_ = std::move(a); }
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return af_; }
    std::vector<SolverInfo> list() const override {
        std::vector<SolverInfo> v;
        for (const auto& [k, it] : items_) v.push_back(it.first);
        return v;
    }
    std::unique_ptr<ISolver> create(const std::string& id) const override {
        auto it = items_.find(id);
        return it == items_.end() ? nullptr : it->second.second();
    }

private:
    std::map<std::string, std::pair<SolverInfo, SolverFactory>> items_;
    std::shared_ptr<IAirfoilAnalyzer> af_;
};

TestRegistry& registry() {
    static TestRegistry r;
    static bool init = false;
    if (!init) {
        physics::registerSolvers(r);
        init = true;
    }
    return r;
}

PointResult run(const std::string& id, const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o) {
    auto s = registry().create(id);
    if (!s) throw std::runtime_error("нет решателя " + id);
    ProgressSink sink;
    return s->solvePoint(ac, fc, o, sink);
}

double scalar(const PointResult& pr, const std::string& k) {
    auto it = pr.scalars.find(k);
    return it == pr.scalars.end() ? std::nan("") : it->second;
}
const DesignFinding* finding(const PointResult& pr, const std::string& code) {
    for (const auto& f : pr.findings)
        if (f.code == code) return &f;
    return nullptr;
}
void printMessages(const PointResult& pr, const char* filter) {
    if (std::getenv("VTOL_TEST_ALLMSG")) filter = "";
    for (const auto& m : pr.messages)
        if (m.text.find(filter) != std::string::npos) std::printf("  [%d] %s\n", static_cast<int>(m.level), m.text.c_str());
}

WingSection section(double x, double y, double z, double chord, const std::string& af) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = af;
    return s;
}
MassItem pointMass(const std::string& name, double m, const Vec3& p) {
    MassItem it;
    it.name = name;
    it.mass = m;
    it.position = p;
    it.group = "structure";
    return it;
}
StructuralMaterial material(const std::string& id, double E, double G, double rho, double allowB, double allowS) {
    StructuralMaterial m;
    m.id = id;
    m.E = E;
    m.G = G;
    m.density = rho;
    m.allowBending = allowB;
    m.allowShear = allowS;
    m.source = "тест";
    return m;
}
StructuralMember tube(const std::string& name, const std::string& mat, double s0, double s1, double D, double t, double xc = 0.25) {
    StructuralMember m;
    m.name = name;
    m.kind = StructuralMember::Kind::Tube;
    m.material = mat;
    m.sStart = s0;
    m.sEnd = s1;
    m.outerDiameter = D;
    m.wall = t;
    m.xc = xc;
    return m;
}
StructuralMember skin(const std::string& name, const std::string& mat, double s0, double s1, double t, bool bending) {
    StructuralMember m;
    m.name = name;
    m.kind = StructuralMember::Kind::Skin;
    m.material = mat;
    m.sStart = s0;
    m.sEnd = s1;
    m.wall = t;
    m.bending = bending;
    return m;
}

// Обычный самолёт: крыло 2 м × 0.25, ГО, киль, толкающий винт, 3 кг.
Aircraft conventional(double spanD, double spanT) {
    Aircraft ac;
    ac.name = "обычный самолёт (тест прочности)";
    ac.configuration = "conventional";
    const double b = 2.0, c = 0.25;
    ac.refArea = b * c;
    ac.refChord = c;
    ac.refSpan = b;
    ac.refPoint = {0.33, 0, 0};
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(0.27, 0, 0, c, "NACA 2412"), section(0.27, b / 2, 0, c, "NACA 2412")};
    SurfaceStructure ws;
    ws.members = {tube("spar", "cf", 0, b / 2, spanD, spanT), skin("skin", "asa", 0, b / 2, 0.0008, false)};
    ws.massFromMembers = true;   // масса силового набора не входит в Aircraft::masses
    w.structure = ws;
    ac.surfaces.push_back(w);
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    h.sections = {section(1.0, 0, 0.05, 0.15, "NACA 0012"), section(1.0, 0.3, 0.05, 0.15, "NACA 0012")};
    ac.surfaces.push_back(h);
    LiftingSurface f;
    f.id = "fin";
    f.role = SurfaceRole::VerticalTail;
    f.mirrorY = false;
    f.sections = {section(1.0, 0, 0.05, 0.15, "NACA 0012"), section(1.03, 0, 0.25, 0.12, "NACA 0012")};
    SurfaceStructure fs;
    fs.members = {tube("fin_spar", "cf", 0, 0.2, 0.010, 0.001), skin("fin_skin", "asa", 0, 0.2, 0.0008, false)};
    fs.massFromMembers = true;
    f.structure = fs;
    ac.surfaces.push_back(f);
    ac.materials = {material("cf", 100e9, 5e9, 1550, 450e6, 60e6), material("asa", 0.8e9, 0.3e9, 1000, 0, 2e6)};
    ac.masses.push_back(pointMass("фюзеляж", 2.6, {0.33, 0, 0}));
    ac.masses.push_back(pointMass("груз на крыле п", 0.2, {0.36, 0.6, 0}));
    ac.masses.push_back(pointMass("груз на крыле л", 0.2, {0.36, -0.6, 0}));
    return ac;
}

void testConventional() {
    VT_SECTION("Обычный самолёт: прочность, прогиб, частоты (вторая схема)");
    Aircraft ac = conventional(0.020, 0.001);
    FlightCondition fc;
    fc.airspeed = 28;   // выше VA: n design по манёвру/порыву, не на линии сваливания (VLM сходится)
    fc.alphaDeg = 2;
    fc.rotors["pusher"].enabled = false;   // без струи и реактивного момента — полёт симметричен
    const std::map<std::string, std::string> o{{"VC", "28"}, {"mode", "alpha"}};
    PointResult pr = run("structure", ac, fc, o);
    T::truth("structure: статус Ok", pr.status == Status::Ok);
    T::truth("Warning: устойчивость сжатых элементов не проверена", [&] {
        for (const auto& m : pr.messages)
            if (m.level == Message::Level::Warning && m.text.find("устойчивость сжатых") != std::string::npos) return true;
        return false;
    }());
    printMessages(pr, "structure:");
    T::near("равновесие балки: реакция заделки = момент приложенных сил (крыло)", scalar(pr, "struct_check_root_bending_rel_err_wing_design"), 0, 1e-7);
    T::near("то же, левая половина", scalar(pr, "struct_check_root_bending_rel_err_wing_left_design"), 0, 1e-7);
    T::near("то же, киль (ось со стреловидностью 8.5°)", scalar(pr, "struct_check_root_bending_rel_err_fin_design"), 0, 1e-7);
    T::near("корневой изгиб балки и loads (оси loads — по присоединённому вихрю)", scalar(pr, "struct_root_bending_vs_loads_rel_wing_design"), 0, 1e-3);
    // σ у корня вручную: f·M·(D/2)/I, M — корневой изгиб loads первого случая (design, n > 0)
    const double D = 0.020, d = 0.018, I = kPi / 64 * (std::pow(D, 4) - std::pow(d, 4));
    const double Mroot = scalar(pr, "loads_root_bending_Nm_wing"), Mip = scalar(pr, "loads_root_bending_inplane_Nm_wing");
    const double sigHand = 1.5 * std::hypot(Mroot, Mip) * (D / 2) / I;
    T::near("наихудшая станция лонжерона — корень (s = 0)", scalar(pr, "struct_rf_s_m_wing_spar"), 0, 1e-12);
    T::rel("σ лонжерона у корня = f·√(M² + M_пл²)·r/I", scalar(pr, "struct_sigma_MPa_wing_spar") * 1e6, sigHand, 1e-9);
    T::rel("запас = 450 МПа / σ", scalar(pr, "struct_rf_wing_spar"), 450e6 / sigHand, 1e-9);
    T::rel("левая половина — тот же запас (симметричный полёт)", scalar(pr, "struct_rf_wing_left_spar"), scalar(pr, "struct_rf_wing_spar"), 1e-3);
    T::truth("прогиб конца крыла вверх при n > 0", scalar(pr, "struct_tip_deflection_m_wing_design") > 0);
    T::truth("прогиб конца крыла вниз при n < 0", scalar(pr, "struct_tip_deflection_m_wing_design-") < 0);
    // прогиб: порядок — консоль с эллиптической нагрузкой между qL⁴/8EI·(треугольник) и равномерной
    const double EI = 100e9 * I, L = 1.0, Wn = scalar(pr, "loads_root_shear_N_wing");
    const double wUni = Wn * std::pow(L, 3) / (8 * EI);   // равномерная q = W/L
    T::within("прогиб конца: между 0.6 и 1.05 от равномерной нагрузки (эллипс + разгрузка)",
              scalar(pr, "struct_tip_deflection_m_wing_design") / wUni, 0.6, 1.05);
    T::truth("частоты крыла посчитаны (только правая половина)", std::isfinite(scalar(pr, "struct_mode1_Hz_wing")) &&
                                                               std::isnan(scalar(pr, "struct_mode1_Hz_wing_left")));
    T::truth("частоты киля посчитаны (незеркальный)", std::isfinite(scalar(pr, "struct_mode1_Hz_fin")));
    T::truth("при трубе Ø20×1 замечаний о прочности нет", finding(pr, "strength_reserve_low") == nullptr);
    // тонкая труба: Ø8×0.5 → запас < 1
    Aircraft thin = conventional(0.008, 0.0005);
    PointResult pt = run("structure", thin, fc, o);
    const DesignFinding* f = finding(pt, "strength_reserve_low");
    T::truth("Ø8×0.5: замечание strength_reserve_low", f != nullptr);
    T::truth("Ø8×0.5: Critical при RF < 1", f && f->severity == DesignFinding::Severity::Critical && f->value < 1);
    // нет силового набора
    Aircraft none = conventional(0.020, 0.001);
    for (auto& s : none.surfaces) s.structure.reset();
    PointResult pn = run("structure", none, fc, o);
    T::truth("без силового набора — InvalidInput", pn.status == Status::InvalidInput);
}

void testGolandAircraft() {
    VT_SECTION("Самолёт Goland: решатель flutter через реестр");
    const double L = 6.096, c = 1.8288, m = 35.71, Iea = 8.64, xa = 0.1 * c;
    Aircraft ac;
    ac.name = "Goland";
    ac.refArea = 2 * L * c;
    ac.refChord = c;
    ac.refSpan = 2 * L;
    LiftingSurface w;
    w.id = "wing";
    w.sections = {section(0, 0, 0, c, "NACA 0012"), section(0, L, 0, c, "NACA 0012")};
    SurfaceStructure st;
    StructuralMember g;
    g.name = "goland";
    g.kind = StructuralMember::Kind::Explicit;
    g.sEnd = L;
    g.EI = 9.77e6;
    g.EIchord = 1e8;
    g.GJ = 0.99e6;
    g.massPerLength = m;
    g.inertiaPerLength = Iea - m * xa * xa;
    g.xc = 0.43;
    st.members = {g};
    st.elasticAxisXc = 0.33;
    st.massFromMembers = true;
    w.structure = st;
    ac.surfaces.push_back(w);
    FlightCondition fc;
    fc.airspeed = 100;   // VD по умолчанию 125 м/с EAS
    PointResult pr = run("flutter", ac, fc, {{"vMax", "220"}, {"vStep", "2"}, {"nSpanWing", "24"}});
    T::truth("flutter: статус Ok", pr.status == Status::Ok);
    printMessages(pr, "flutter:");
    T::rel("Goland через реестр, cl_α 2π: V_флаттера 137.2 м/с", scalar(pr, "flutter_V_TAS_wing_2pi"), 137.2, 0.02);
    T::rel("Goland: ω_флаттера 70.7 рад/с", scalar(pr, "flutter_freq_Hz_wing_2pi") * 2 * kPi, 70.7, 0.02);
    T::rel("Goland: V дивергенции 252.7 м/с (точно, полосы 2π)", scalar(pr, "divergence_V_TAS_wing_2pi"), 252.66, 5e-3);
    const double lam = 2 * L / c, cla = 2 * kPi * lam / (2 + std::sqrt(lam * lam + 4));
    FlightCondition fa = fc, fb = fc;
    fa.alphaDeg = -0.5;
    fb.alphaDeg = 0.5;
    const std::map<std::string, std::string> vo{{"viscous", "0"}, {"nSpanWing", "24"}, {"nChord", "4"}};
    const double claVlm = (run("vlm", ac, fb, vo).coeffs.CL - run("vlm", ac, fa, vo).coeffs.CL) / (kPi / 180);
    std::printf("CLα VLM %.4f /рад, Гельмгольд %.4f /рад\n", claVlm, cla);
    T::rel("средняя поправка cl_α по VLM = CLα(VLM)/2π", scalar(pr, "flutter_clalpha_factor_mean_wing"), claVlm / (2 * kPi), 0.02);
    T::truth("cl_α по VLM меньше 2π → флаттер позже", scalar(pr, "flutter_V_TAS_wing_vlm") > scalar(pr, "flutter_V_TAS_wing_2pi"));
    T::rel("итог V_флаттера EAS = худший из двух", scalar(pr, "flutter_V_min_EAS"), scalar(pr, "flutter_V_TAS_wing_2pi"), 1e-12);
    const DesignFinding* f = finding(pr, "flutter_margin_low");
    T::truth("V_f 137 < 1.2·VD 150: замечание flutter_margin_low (Critical)", f && f->severity == DesignFinding::Severity::Critical);
    T::truth("дивергенция 252 > 150: замечания divergence_margin_low нет", finding(pr, "divergence_margin_low") == nullptr);
    T::truth("линии V–ζ и V–f для каждой ветви", [&] {
        int n = 0;
        for (const auto& l : pr.lines) n += l.name.rfind("flutter_zeta:wing:2pi:", 0) == 0;
        return n == 6;
    }());
}

// Силовой набор tilt-tri ред. 7.4 по чертежам: лист 6 (крыло: штык Ø25×1,5 y 0…600, гильза Ø27×1 y 90…800,
// лонжерон консоли Ø20×1 y 605…1440, обшивка LW-ASA 2 периметра ≈ 0,9 мм), лист 9 (V-оперение: лонжерон Ø16×1
// L 624), таблица прочности (допуски карбон 450/60 МПа, LW-ASA 2 МПа). Модули E и G — допущение (не измерены):
// карбоновая труба E 100 ГПа, G 5 ГПа; LW-ASA E 0,8 ГПа, G 0,3 ГПа.
// Обшивка изгиб не несёт (лист: «печатные детали изгиб крыла не несут»); skinBending = true — проверка, что будет,
// если она приклеена к трубам и деформируется вместе с ними.
void addTiltTriStructure(Aircraft& ac, bool skinBending = false) {
    ac.materials = {material("cf_tube", 100e9, 5e9, 1550, 450e6, 60e6), material("lw_asa", 0.8e9, 0.3e9, 600, 2e6, 2e6)};
    for (auto& s : ac.surfaces) {
        SurfaceStructure st;
        if (s.id == "wing") {
            st.members = {tube("shtyk_25x1.5", "cf_tube", 0, 0.6, 0.025, 0.0015), tube("gilza_27x1", "cf_tube", 0.09, 0.8, 0.027, 0.001),
                          tube("lonzheron_20x1", "cf_tube", 0.605, 1.44, 0.020, 0.001), skin("obshivka", "lw_asa", 0, 1.5, 0.0009, skinBending)};
        } else if (s.id == "vtail") {
            st.members = {tube("lonzheron_V_16x1", "cf_tube", 0, 0.624, 0.016, 0.001), skin("obshivka_V", "lw_asa", 0, 0.65, 0.0009, skinBending)};
        } else {
            continue;
        }
        st.elasticAxisXc = 0.25;
        s.structure = st;
    }
}

void testTiltTri() {
    VT_SECTION("tilt-tri ред. 7.4: силовой набор по чертежам");
    Aircraft ac = test::aircraftFromJson(test::loadJson(test::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    addTiltTriStructure(ac);
    FlightCondition fc;
    fc.airspeed = 30;   // лист прочности: V 30 м/с, 3,8g × 1,5
    fc.alphaDeg = 2;
    for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = 0;
    const auto t0 = std::chrono::steady_clock::now();
    PointResult pr = run("structure", ac, fc, {{"VC", "30"}, {"mode", "alpha"}});
    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("structure tilt-tri: %.2f с, статус %d\n", dt, static_cast<int>(pr.status));
    printMessages(pr, "structure:");
    T::truth("structure tilt-tri: статус Ok", pr.status == Status::Ok);
    T::near("равновесие балки (крыло)", scalar(pr, "struct_check_root_bending_rel_err_wing_design"), 0, 1e-7);
    T::near("равновесие балки (V-оперение)", scalar(pr, "struct_check_root_bending_rel_err_vtail_design"), 0, 1e-7);
    T::near("корневой изгиб балки и loads (крыло): оси loads по вихрю со стреловидностью ПК", scalar(pr, "struct_root_bending_vs_loads_rel_wing_design"), 0, 5e-3);
    std::printf("n design %.3f, корневой изгиб крыла %.1f Н·м (эксплуатационный), у борта лист: 230/1.5 = 153 Н·м при 15.2 кг\n",
                scalar(pr, "struct_case_n_design"), scalar(pr, "loads_root_bending_Nm_wing"));
    std::printf("прогиб конца %.1f мм, закрутка %.2f°; масса половины в модели %.3f кг\n",
                1e3 * scalar(pr, "struct_tip_deflection_m_wing_design"), scalar(pr, "struct_tip_twist_deg_wing_design"),
                scalar(pr, "struct_half_mass_kg_wing"));
    T::within("запас штыка у корня: порядок листа прочности (1.2 один, 2.1 со гильзой) — 0.8…4",
              scalar(pr, "struct_rf_wing_shtyk_25x1.5"), 0.8, 4.0);
    for (const auto& f : pr.findings) std::printf("  замечание %s: %s\n", f.code.c_str(), f.text.c_str());
    const double rfShtyk = scalar(pr, "struct_rf_wing_shtyk_25x1.5");
    T::truth("запас штыка < 1.15 ⇒ замечание strength_reserve_low (Warning)",
             rfShtyk >= 1.15 || (finding(pr, "strength_reserve_low") && finding(pr, "strength_reserve_low")->severity == DesignFinding::Severity::Warning));
    // случай листа прочности: 3,8g при 30 м/с, расчётные × 1,5 (лист — 15,2 кг, проект 16,68 кг)
    PointResult p38 = run("structure", ac, fc, {{"VC", "30"}, {"mode", "alpha"}, {"cases", "3.8"}});
    T::truth("structure tilt-tri 3,8g: статус Ok", p38.status == Status::Ok);
    const double m38 = scalar(p38, "loads_root_bending_Nm_wing"), sheet38 = 153.0 * 16.68 / 15.2;
    std::printf("лист прочности / наш (3,8g × 1,5):\n");
    std::printf("  корневой изгиб, экспл.: лист 153 Н·м при 15,2 кг (×16,68/15,2 = %.1f), наш %.1f Н·м (%+.1f %%)\n", sheet38, m38,
                100 * (m38 / sheet38 - 1));
    struct Row { const char* name; const char* key; double sheetSigma, sheetRf; };
    const Row rows[] = {{"штык Ø25×1,5 (лист — один, y = 90)", "wing_shtyk_25x1.5", 374.8, 1.2},
                        {"гильза Ø27×1", "wing_gilza_27x1", 182.7, 2.5},
                        {"лонжерон Ø20×1", "wing_lonzheron_20x1", 219.5, 2.0},
                        {"лонжерон V Ø16×1", "vtail_lonzheron_V_16x1", 246.9, 1.8}};
    for (const Row& r : rows)
        std::printf("  %-36s σ лист %6.1f / наш %6.1f МПа на s = %.3f м, запас лист %.1f / наш %.2f\n", r.name, r.sheetSigma,
                    scalar(p38, std::string("struct_sigma_MPa_") + r.key), scalar(p38, std::string("struct_rf_s_m_") + r.key), r.sheetRf,
                    scalar(p38, std::string("struct_rf_") + r.key));
    // лист берёт всю подъёмную силу консоли без разгрузки гондолой и балками; наш изгиб меньше, но того же порядка
    T::within("корневой изгиб 3,8g: наш / лист (с поправкой на массу) — 0.6…1.05", m38 / sheet38, 0.6, 1.05);
    // обшивка, приклеенная к трубам, деформируется вместе с ними: σ = E·κ·z
    Aircraft acSkin = test::aircraftFromJson(test::loadJson(test::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    addTiltTriStructure(acSkin, true);
    PointResult ps = run("structure", acSkin, fc, {{"VC", "30"}, {"mode", "alpha"}, {"cases", "3.8"}});
    std::printf("  если обшивка работает на изгиб: σ обшивки %.1f МПа (допуск LW-ASA 2), лонжерон Ø20×1 %.1f МПа\n",
                scalar(ps, "struct_sigma_MPa_wing_obshivka"), scalar(ps, "struct_sigma_MPa_wing_lonzheron_20x1"));
    T::truth("приклеенная обшивка LW-ASA перегружена изгибом: strength_reserve_low", finding(ps, "strength_reserve_low") != nullptr);
    FlightCondition ff = fc;
    PointResult pf = run("flutter", ac, ff, {{"VD", "37.5"}});
    printMessages(pf, "flutter:");
    T::truth("flutter tilt-tri: статус Ok", pf.status == Status::Ok);
    for (const auto& f : pf.findings) std::printf("  замечание %s: %s (%.1f / %.1f %s)\n", f.code.c_str(), f.text.c_str(), f.value, f.threshold, f.unit.c_str());
}
}  // namespace

int main() {
    testConventional();
    testGolandAircraft();
    testTiltTri();
    return T::finish("test_structure");
}
