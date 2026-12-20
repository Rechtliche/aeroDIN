// Тесты отчёта (vtol/core/report.hpp): величины, сверка с эталонами, чтение эталонов AVL, модель документа, HTML/SVG.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <algorithm>
#include <vector>

#include "vtol/core/report.hpp"

using namespace vtol;
using namespace vtol::core;
namespace fs = std::filesystem;

static int g_fail = 0, g_checks = 0;
#define CHECK(c)                                                                                   \
    do {                                                                                           \
        ++g_checks;                                                                                \
        if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #c); }        \
    } while (0)
#define CHECK_NEAR(a, b, tol)                                                                      \
    do {                                                                                           \
        ++g_checks;                                                                                \
        double _a = (a), _b = (b);                                                                 \
        if (!(std::fabs(_a - _b) <= (tol))) {                                                      \
            ++g_fail;                                                                              \
            std::printf("  FAIL %s:%d: %s = %.9g, ожидалось %.9g ± %.2g\n", __FILE__, __LINE__, #a, _a, _b, double(tol)); \
        }                                                                                          \
    } while (0)
#define CHECK_THROWS(expr)                                                                         \
    do {                                                                                           \
        ++g_checks;                                                                                \
        bool _t = false;                                                                           \
        try { (void)(expr); } catch (const std::exception&) { _t = true; }                         \
        if (!_t) { ++g_fail; std::printf("  FAIL %s:%d: не бросило: %s\n", __FILE__, __LINE__, #expr); } \
    } while (0)

static std::vector<std::pair<const char*, std::function<void()>>>& tests() {
    static std::vector<std::pair<const char*, std::function<void()>>> t;
    return t;
}
struct Reg { Reg(const char* n, std::function<void()> f) { tests().push_back({n, std::move(f)}); } };
#define TEST(name) static void name(); static Reg reg_##name(#name, name); static void name()

static fs::path tmp() {
    fs::path p = fs::temp_directory_path() / "vtol_report_tests";
    fs::create_directories(p);
    return p;
}
static size_t count(const std::string& s, const std::string& sub) {
    size_t n = 0;
    for (size_t p = s.find(sub); p != std::string::npos; p = s.find(sub, p + sub.size())) ++n;
    return n;
}

// ---- данные для тестов ----

static Aircraft plane() {
    Aircraft ac;
    ac.name = "Тест <самолёт>";
    ac.revision = "1";
    ac.configuration = "conventional";
    ac.refArea = 0.5;
    ac.refChord = 0.25;
    ac.refSpan = 2;
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    WingSection a, b;
    a.chord = 0.3;
    b.chord = 0.2;
    b.leadingEdge = {0.05, 1.0, 0};
    a.airfoil.name = b.airfoil.name = "NACA 4412";
    w.sections = {a, b};
    ac.surfaces.push_back(w);
    Rotor r;
    r.id = "nose";
    r.diameter = 0.4;
    ac.rotors.push_back(r);
    return ac;
}

static PointResult point(double alpha, double CL, double CD) {
    PointResult p;
    p.condition.alphaDeg = alpha;
    p.condition.airspeed = 20;
    p.coeffs.CL = CL;
    p.coeffs.CD = CD;
    p.coeffs.Cm = -0.1 * alpha;
    using B = Coefficients::Bit;
    p.coeffs.set(B::kCL);
    p.coeffs.set(B::kCD);
    p.coeffs.set(B::kCm);
    return p;
}

// структуры контракта — только по полям (правило интеграции v0.5)
static Sweep sweep(Sweep::Param p, double from, double to, double step) {
    Sweep s;
    s.param = p;
    s.from = from;
    s.to = to;
    s.step = step;
    return s;
}

static RunCase alphaCase() {
    RunCase rc;
    rc.id = "polar";
    rc.solverId = "vlm";
    rc.base.airspeed = 20;
    rc.sweeps.push_back(sweep(Sweep::Param::Alpha, -2, 4, 3));
    rc.options["nChord"] = "8";
    return rc;
}

static CaseResult alphaResult() {
    CaseResult r;
    r.caseId = "polar";
    r.solverId = "vlm";
    r.points = {point(-2, 0.1, 0.02), point(1, 0.4, 0.025), point(4, 0.7, 0.04)};
    StabilityDerivatives d;
    d.CLa = 5.0;
    d.Cma = -0.8;
    d.neutralPointX = 0.30;
    d.staticMarginMac = 0.16;
    r.points[1].derivatives = d;
    RotorResult rr;
    rr.rotorId = "nose";
    rr.thrust = 12.5;
    rr.power = 300;
    rr.rR = {0.3, 0.6, 0.9};
    rr.dTdr = {5, 20, 30};
    r.points[1].rotors.push_back(rr);
    r.points[1].scalars["power_total_W"] = 310;
    r.points[2].status = Status::NotConverged;
    Message m;
    m.level = Message::Level::Warning;
    m.text = "полосы за срывом";
    r.points[2].messages.push_back(m);
    return r;
}

// ---- тесты ----

TEST(nice_ticks) {
    auto t = niceTicks(0, 1, 5);
    CHECK(t.size() == 6);
    if (t.size() == 6) { CHECK_NEAR(t[0], 0, 1e-12); CHECK_NEAR(t[5], 1, 1e-12); CHECK_NEAR(t[1], 0.2, 1e-12); }
    t = niceTicks(-3.7, 12.1, 6);  // шаг 2.63 → 5: 0, 5, 10
    CHECK(t.size() == 3);
    if (t.size() == 3) { CHECK_NEAR(t[0], 0, 1e-12); CHECK_NEAR(t[2], 10, 1e-12); }
    t = niceTicks(0.0031, 0.0049, 4);  // шаг 4.5e-4 → 5e-4: 0.0035 … 0.0045
    CHECK(t.size() == 3);
    if (!t.empty()) CHECK_NEAR(t[0], 0.0035, 1e-15);
    CHECK(niceTicks(2, 2, 5).size() == 1);
    CHECK(niceTicks(NAN, 1, 5).empty());
}

TEST(quantity_values_and_filled) {
    CaseResult r = alphaResult();
    const PointResult& p = r.points[1];
    CHECK(quantityValue(p, "CL").value_or(-1) == 0.4);
    CHECK(!quantityValue(p, "CY").has_value());  // filled без kCY — «не считалось», а не 0
    PointResult legacy = p;
    legacy.coeffs.filled = 0;
    CHECK(quantityValue(legacy, "CY").value_or(-1) == 0);  // решатель до v0.4: 0 — число
    CHECK(quantityValue(p, "CLa_rad").value_or(0) == 5.0);
    CHECK(quantityValue(p, "CLa").value_or(0) == 5.0);
    CHECK(quantityValue(p, "Xnp_m").value_or(0) == 0.30);
    CHECK(quantityValue(p, "SM_mac").value_or(0) == 0.16);
    CHECK(quantityValue(p, "nose_T_N").value_or(0) == 12.5);
    CHECK(quantityValue(p, "nose_P_W").value_or(0) == 300);
    CHECK(quantityValue(p, "power_total_W").value_or(0) == 310);
    CHECK(quantityValue(p, "alpha_deg").value_or(0) == 1);
    CHECK(!quantityValue(r.points[0], "CLa_rad").has_value());  // производных в точке нет
    CHECK(!quantityValue(p, "nonexistent").has_value());
}

TEST(compare_tolerance_and_missing) {
    std::vector<CaseResult> rs{alphaResult()};
    ReportReference ref;
    ref.caseId = "polar";
    ref.point = 1;
    ref.quantity = "CLa_rad";
    ref.value = 5.15;           // ours 5.0: −2.913 %
    ref.tolerance = 0.03;
    auto c = compare(ref, rs);
    CHECK(c.found);
    CHECK_NEAR(c.absDev, -0.15, 1e-12);
    CHECK_NEAR(c.relDev, -0.15 / 5.15, 1e-12);
    CHECK(c.verdict == ReportComparison::Verdict::Pass);
    ref.tolerance = 0.029;      // 2.9 % < 2.913 %
    CHECK(compare(ref, rs).verdict == ReportComparison::Verdict::Fail);
    ref.quantity = "Xnp_m";     // абсолютный допуск ±3 мм
    ref.value = 0.303;
    ref.tolerance = 0.003;
    ref.relative = false;
    CHECK(compare(ref, rs).verdict == ReportComparison::Verdict::Pass);
    ref.value = 0.3031;
    CHECK(compare(ref, rs).verdict == ReportComparison::Verdict::Fail);
    ref.tolerance = -1;
    CHECK(compare(ref, rs).verdict == ReportComparison::Verdict::NoTolerance);
    ref.quantity = "Cm";        // эталон 0: относительного отклонения нет
    ref.value = 0;
    ref.tolerance = 0.2;
    ref.relative = false;
    c = compare(ref, rs);
    CHECK(std::isnan(c.relDev));
    CHECK(c.verdict == ReportComparison::Verdict::Pass);  // |−0.1| ≤ 0.2
    ref.point = 0;
    ref.quantity = "CLa_rad";   // в точке 0 нет производных
    CHECK(compare(ref, rs).verdict == ReportComparison::Verdict::Missing);
    ref.point = 7;              // нет такой точки
    CHECK(compare(ref, rs).verdict == ReportComparison::Verdict::Missing);
    ref.caseId = "";            // пустой случай — первый, где величина есть
    ref.point = 1;
    c = compare(ref, rs);
    CHECK(c.found && c.ref.caseId == "polar");
}

TEST(avl_st_references_real_file) {
    const fs::path f = fs::path(VTOL_DATA_DIR) / "avl/results/st_full_20.txt";
    if (!fs::exists(f)) { std::printf("  пропуск: нет %s\n", f.string().c_str()); return; }
    auto refs = referencesFromAvlSt(f.string(), "cruise_20", 0);
    CHECK(refs.size() == 12);
    auto get = [&](const std::string& q) -> const ReportReference* {
        for (const auto& r : refs)
            if (r.quantity == q) return &r;
        return nullptr;
    };
    // числа из файла (ST AVL, сам файл в data/avl/results)
    const ReportReference* r = get("CLa_rad");
    CHECK(r && r->value == 5.766725 && r->tolerance == 0.03 && r->relative);
    r = get("Clb_rad");
    CHECK(r && r->value == -0.068112);
    r = get("Cnb_rad");
    CHECK(r && r->value == 0.068483);
    r = get("Cma_rad");
    CHECK(r && r->value == -0.714375);
    r = get("Cmq");
    CHECK(r && r->value == -7.121193 && r->tolerance < 0);
    r = get("Clp");
    CHECK(r && r->value == -0.566839);
    r = get("Cnp");
    CHECK(r && r->value == -0.041701);
    r = get("Xnp_m");
    CHECK(r && r->value == 0.834031 && r->tolerance == 0.003 && !r->relative);
    CHECK(refs[0].caseId == "cruise_20" && refs[0].source == "AVL st_full_20.txt");
    // шапка: условия эталона
    const auto& c = refs[0].conditions;
    CHECK(c && c->Sref == 0.951 && c->Cref == 0.322 && c->Bref == 3.0 && c->Xref == 0.79414 && c->Zref == 0.12238);
    CHECK(c && c->Yref == -0.15639E-05 && c->alphaDeg == 2.86518 && c->betaDeg == 0.0 && c->mach == 0.0);
    CHECK(c && c->controlsDeg.size() == 3 && c->controlsDeg.at("elevator") == -4.80131 && c->controlsDeg.at("aileron") == -0.00007);
    CHECK(c && c->configuration.rfind("VTOL tilt-tri rev7.2", 0) == 0);
    for (const auto& x : refs) CHECK(x.conditions == c);  // одна шапка на все величины файла
    // не ST-файл
    const fs::path ft = fs::path(VTOL_DATA_DIR) / "avl/results/ft_cl064_20ms.txt";
    if (fs::exists(ft)) CHECK_THROWS(referencesFromAvlSt(ft.string(), "x", 0));
    CHECK_THROWS(referencesFromAvlSt((tmp() / "нет.txt").string(), "x", 0));
}

TEST(read_references_json) {
    const fs::path d = tmp() / "refs";
    fs::create_directories(d);
    const fs::path st = fs::path(VTOL_DATA_DIR) / "avl/results/st_full_20.txt";
    const bool haveSt = fs::exists(st);
    if (haveSt) fs::copy_file(st, d / "st.txt", fs::copy_options::overwrite_existing);
    {
        std::ofstream f(d / "refs.json");
        f << "{\"references\": [{\"case\": \"polar\", \"point\": 2, \"quantity\": \"CL\", \"value\": 0.41, \"tolerance\": 0.05,"
             " \"source\": \"аналитика\"}, {\"quantity\": \"CD\", \"value\": 0.02, \"tolerance\": 0.001, \"relative\": false}]";
        if (haveSt) f << ", \"avl\": [{\"file\": \"st.txt\", \"case\": \"cruise\", \"point\": 3}]";
        f << "}";
    }
    auto refs = readReferences((d / "refs.json").string());
    CHECK(refs.size() == (haveSt ? 14u : 2u));
    if (refs.size() >= 2) {
        CHECK(refs[0].caseId == "polar" && refs[0].point == 1 && refs[0].quantity == "CL" && refs[0].value == 0.41);
        CHECK(refs[0].tolerance == 0.05 && refs[0].relative && refs[0].source == "аналитика");
        CHECK(refs[1].caseId.empty() && refs[1].point == 0 && !refs[1].relative && refs[1].tolerance == 0.001);
    }
    if (haveSt && refs.size() == 14) CHECK(refs[2].caseId == "cruise" && refs[2].point == 2);  // путь относительно файла
    {
        std::ofstream f(d / "bad.json");
        f << "{\"references\": [{\"value\": 1}]}";
    }
    CHECK_THROWS(readReferences((d / "bad.json").string()));
    {
        std::ofstream f(d / "bad2.json");
        f << "{\"references\": [";
    }
    CHECK_THROWS(readReferences((d / "bad2.json").string()));
    CHECK_THROWS(readReferences((d / "нет.json").string()));
}

static const ReportBlock* findBlock(const ReportDocument& d, ReportBlock::Kind k, const std::string& textPart);

// Вывод ST AVL с заданной шапкой (тот же вид, что у AVL 3.5x)
static std::string writeSt(const std::string& name, double sref, double alpha, double mach, double elev) {
    char buf[2048];
    std::snprintf(buf, sizeof buf,
                  " ---------------------------------------------------------------\n"
                  " Vortex Lattice Output -- Total Forces\n\n"
                  " Configuration: Test plane\n"
                  "     # Surfaces =   2\n\n"
                  "  Sref = %.5f       Cref = 0.25000       Bref =  2.0000    \n"
                  "  Xref = 0.00000       Yref = 0.00000       Zref = 0.00000    \n\n"
                  " Run case:  -unnamed-\n\n"
                  "  Alpha =   %.5f     pb/2V =  -0.00000     p'b/2V =  -0.00000\n"
                  "  Beta  =   0.00000     qc/2V =   0.00000\n"
                  "  Mach  =     %.3f     rb/2V =  -0.00000     r'b/2V =  -0.00000\n\n"
                  "  CLtot =   0.40000\n"
                  "  CLff  =   0.39000     CDff  = 0.0100000    | Trefftz\n"
                  "  CYff  =  -0.00000         e =    0.9000    | Plane  \n\n"
                  "   elevator        =  %.5f\n\n"
                  " ---------------------------------------------------------------\n\n"
                  " Stability-axis derivatives...\n\n"
                  " z' force CL |    CLa =   5.100000    CLb =   0.000000\n"
                  " Neutral point  Xnp =   0.300000\n",
                  sref, alpha, mach, elev);
    const fs::path f = tmp() / name;
    std::ofstream(f) << buf;
    return f.string();
}

TEST(avl_conditions_mismatch_verdict) {
    Aircraft ac = plane();
    std::vector<CaseResult> res = {alphaResult()};  // точка 2: α 1°, V 20 м/с (M 0,059), рулей нет
    auto first = [&](const std::string& f, const std::map<std::string, std::string>& m = {}) {
        auto refs = referencesFromAvlSt(f, "polar", 1, m);
        return compare(refs[0], res, &ac);  // CLa 5,1 против нашего 5,0: −1,96 % при допуске 3 %
    };
    using V = ReportComparison::Verdict;
    // те же условия (Mach 0 против 0,059: множитель П–Г отличается на 0,17 % < 0,5 %) — обычный вердикт
    ReportComparison c = first(writeSt("st_same.txt", 0.5, 1.0, 0.0, 0.0));
    CHECK(c.ref.quantity == "CLa_rad" && c.verdict == V::Pass);
    // без аппарата условия не проверяются (старое поведение)
    CHECK(compare(referencesFromAvlSt(writeSt("st_s.txt", 0.52, 1.0, 0.0, 0.0), "polar", 1)[0], res).verdict == V::Pass);
    // другой Sref (+4 %), другой α (+0,2°), Mach 0,3, руль −2° — «условия не совпадают» вместо Pass
    CHECK(first(writeSt("st_sref.txt", 0.52, 1.0, 0.0, 0.0)).verdict == V::ConditionsMismatch);
    CHECK(first(writeSt("st_sref_ok.txt", 0.502, 1.0, 0.0, 0.0)).verdict == V::Pass);  // 0,4 % — в пределах 0,5 %
    CHECK(first(writeSt("st_alpha.txt", 0.5, 1.2, 0.0, 0.0)).verdict == V::ConditionsMismatch);
    CHECK(first(writeSt("st_alpha_ok.txt", 0.5, 1.05, 0.0, 0.0)).verdict == V::Pass);
    CHECK(first(writeSt("st_mach.txt", 0.5, 1.0, 0.3, 0.0)).verdict == V::ConditionsMismatch);
    const std::string fe = writeSt("st_elev.txt", 0.5, 1.0, 0.0, -2.0);
    CHECK(first(fe).verdict == V::ConditionsMismatch);  // у нас руля elevator нет → 0°
    res[0].points[1].condition.controlsDeg["elev"] = -2.0;
    CHECK(first(fe, {{"elevator", "elev"}}).verdict == V::Pass);  // соответствие имён из файла эталонов
    CHECK(first(fe).verdict == V::ConditionsMismatch);           // без соответствия: elevator 0 и лишний elev −2
    // строки таблицы условий
    auto rows = checkConditions(*referencesFromAvlSt(fe, "polar", 1)[0].conditions, ac, res[0].points[1].condition);
    int bad = 0;
    for (const auto& r : rows) bad += !r.ok;
    CHECK(bad == 2 && rows.size() == 11);  // 3 опорных + 3 точки моментов + α β Mach + elevator + лишний elev
    // отчёт: таблица условий, вердикт, предупреждение; итог не считает такую сверку ни ок, ни провалом
    ReportInput in;
    in.aircraft = &ac;
    in.cases = {alphaCase()};
    in.results = {alphaResult()};
    in.references = referencesFromAvlSt(writeSt("st_rep.txt", 0.52, 1.0, 0.0, 0.0), "polar", 1);
    ReportDocument d = buildReport(in);
    CHECK(d.comparisonsMismatched == 2 && d.comparisonsPassed == 0 && d.comparisonsFailed == 0);
    const ReportBlock* t = findBlock(d, ReportBlock::Kind::Table, "Условия эталона: AVL st_rep.txt");
    CHECK(t && t->table.rows[0][0] == "Sref, м²" && t->table.rows[0][5] == "НЕТ" && t->table.rowClass[0] == 3);
    CHECK(t && t->table.rows.back()[1] == "Test plane");
    CHECK(findBlock(d, ReportBlock::Kind::Note, "при других условиях") != nullptr);
    CHECK(findBlock(d, ReportBlock::Kind::Note, "Условия эталона не совпадают") != nullptr);
    CHECK(renderHtml(d).find("условия не совпадают") != std::string::npos);
    // JSON: "controls" — соответствие рулей
    const fs::path j = tmp() / "refs_ctl.json";
    std::ofstream(j) << R"({"avl":[{"file":"st_elev.txt","case":"polar","point":2,"controls":{"elevator":"elev"}}]})";
    auto jr = readReferences(j.string());
    CHECK(!jr.empty() && jr[0].conditions && jr[0].conditions->controlMap.at("elevator") == "elev" && jr[0].point == 1);
}

static const ReportBlock* findBlock(const ReportDocument& d, ReportBlock::Kind k, const std::string& textPart) {
    for (const auto& b : d.blocks) {
        if (b.kind != k) continue;
        const std::string& t = k == ReportBlock::Kind::Table ? b.table.caption : k == ReportBlock::Kind::Chart ? b.chart.caption : b.text;
        if (t.find(textPart) != std::string::npos) return &b;
    }
    return nullptr;
}

TEST(build_report_sections_and_numbers) {
    Aircraft ac = plane();
    ReportInput in;
    in.aircraft = &ac;
    MassProperties mp;
    mp.mass = 3.2;
    mp.cg = {0.31, 0, 0.01};
    mp.cgPercentMac = 24.5;
    in.mass = mp;
    in.cases = {alphaCase()};
    in.results = {alphaResult()};
    SolverInfo si;
    si.id = "vlm";
    si.displayName = "Вихревая решётка";
    si.method = "подковы";
    for (auto [k, l, v] : {std::tuple{"nChord", "Панелей по хорде", "6"}, std::tuple{"viscous", "Вязкость", "1"}}) {
        SolverInfo::Option op;
        op.key = k;
        op.label = l;
        op.defaultValue = v;
        si.options.push_back(op);
    }
    in.solvers = {si};
    ReportReference ref;
    ref.caseId = "polar";
    ref.point = 1;
    ref.quantity = "CLa_rad";
    ref.value = 5.2;
    ref.tolerance = 0.03;
    ref.source = "AVL";
    in.references = {ref};
    DesignFinding f;
    f.severity = DesignFinding::Severity::Critical;
    f.code = "spiral_unstable";
    f.where = "aircraft";
    f.text = "спираль";
    in.review = {f};
    ReportOptions o;
    o.date = "2026-12-16";
    ReportDocument d = buildReport(in, o);

    CHECK(d.subtitle == "Тест <самолёт>, ред. 1 · 2026-12-16 · aeroDIN");
    CHECK(d.blocks.size() > 10 && d.blocks[0].kind == ReportBlock::Kind::Heading && d.blocks[0].text == "Сводка");
    // площадь крыла: 2 × (0.3+0.2)/2 × 1.0 = 0.5 м², размах 2 м, λ = 8
    const ReportBlock* surf = findBlock(d, ReportBlock::Kind::Table, "Несущие поверхности");
    CHECK(surf && surf->table.rows.size() == 1);
    if (surf && !surf->table.rows.empty()) {
        CHECK(surf->table.rows[0][3] == "2");
        CHECK(surf->table.rows[0][4] == "0,5");
        CHECK(surf->table.rows[0][5] == "8");
        CHECK(surf->table.rows[0][6] == "NACA 4412");
    }
    // параметры решателя: заданный не по умолчанию выделен
    const ReportBlock* opts = findBlock(d, ReportBlock::Kind::Table, "Параметры решателя");
    CHECK(opts && opts->table.rows.size() == 2);
    if (opts && opts->table.rows.size() == 2) {
        CHECK(opts->table.rows[0][2] == "8" && opts->table.rowClass[0] == 2);
        CHECK(opts->table.rows[1][2] == "1" && opts->table.rowClass[1] == 0);
    }
    // таблица точек: CL, CD, Cm посчитаны; CY — нет (filled); статус «не сошлось» подсвечен
    const ReportBlock* pts = findBlock(d, ReportBlock::Kind::Table, "Результаты по точкам");
    CHECK(pts != nullptr);
    if (pts) {
        const auto& h = pts->table.header;
        CHECK(std::find(h.begin(), h.end(), "CL") != h.end());
        CHECK(std::find(h.begin(), h.end(), "CY") == h.end());
        CHECK(std::find(h.begin(), h.end(), "SM_mac") != h.end());
        CHECK(pts->table.rows.size() == 3 && pts->table.rowClass[2] == 2);
        CHECK(pts->table.rows[0][1] == "ок" && pts->table.rows[2][1] == "не сошлось");
        // α −2 → «−2» (минус — знак U+2212)
        auto it = std::find(h.begin(), h.end(), "α, °");
        if (it != h.end()) CHECK(pts->table.rows[0][size_t(it - h.begin())] == "−2");
    }
    // график CL(α): x = значения серии; точка «не сошлось» входит (с пометкой в тексте), ошибки — нет
    const ReportBlock* cl = findBlock(d, ReportBlock::Kind::Chart, "подъёмной силы CL");
    CHECK(cl && cl->chart.series.size() == 1 && cl->chart.xLabel == "α, °");
    if (cl && cl->chart.series.size() == 1) {
        CHECK(cl->chart.series[0].x == (std::vector<double>{-2, 1, 4}));
        CHECK(cl->chart.series[0].y == (std::vector<double>{0.1, 0.4, 0.7}));
    }
    CHECK(findBlock(d, ReportBlock::Kind::Chart, "Поляра CL(CD)") != nullptr);
    // подробная точка — точка сверки (2-я): в ней роторы и производные
    CHECK(findBlock(d, ReportBlock::Kind::Chart, "Тяга по радиусу, точка 2") != nullptr);
    CHECK(findBlock(d, ReportBlock::Kind::Table, "Производные устойчивости, точка 2") != nullptr);
    CHECK(findBlock(d, ReportBlock::Kind::Note, "полосы за срывом") != nullptr);
    // сверка: 5.0 против 5.2 — −3.85 % вне 3 %
    CHECK(d.comparisons.size() == 1 && d.comparisons[0].verdict == ReportComparison::Verdict::Fail);
    CHECK(d.comparisonsFailed == 1 && d.comparisonsPassed == 0);
    const ReportBlock* cmp = findBlock(d, ReportBlock::Kind::Table, "эталон / отклонение");
    CHECK(cmp && cmp->table.rows.size() == 1);
    if (cmp && cmp->table.rows.size() == 1) {
        CHECK(cmp->table.rows[0][3] == "5" && cmp->table.rows[0][4] == "5,2");
        CHECK(cmp->table.rows[0][5] == "−0,2");
        CHECK(cmp->table.rows[0][6] == "−3,85 %");
        CHECK(cmp->table.rows[0][7] == "±3 %");
        CHECK(cmp->table.rows[0][8] == "ВНЕ допуска" && cmp->table.rowClass[0] == 3);
    }
    // замечание critical + предупреждение сообщения
    CHECK(d.errors == 1 && d.warnings == 1);
    CHECK(d.uncertaintyCases == 0);
    CHECK(findBlock(d, ReportBlock::Kind::Note, "Погрешность результатов не оценивалась") != nullptr);
    CHECK(findBlock(d, ReportBlock::Kind::Table, "vlm — Вихревая решётка") != nullptr);  // пределы метода

    // HTML: экранирование, SVG на каждый график, нет «nan»
    const std::string html = renderHtml(d);
    CHECK(html.find("Тест &lt;самолёт&gt;") != std::string::npos);
    CHECK(html.find("Тест <самолёт>") == std::string::npos);
    size_t charts = 0;
    for (const auto& b : d.blocks) charts += b.kind == ReportBlock::Kind::Chart;
    CHECK(charts >= 4);
    CHECK(count(html, "<svg") == charts);
    CHECK(html.find("nan") == std::string::npos && html.find("inf") == std::string::npos);
    CHECK(html.find("class=\"c3\"") != std::string::npos);
    const fs::path out = tmp() / "r" / "report.html";
    writeHtmlReport(d, out.string());
    CHECK(fs::file_size(out) == html.size());
}

TEST(build_report_nested_sweep_and_special_solvers) {
    Aircraft ac = plane();
    // вложенная серия: V 10, 20 × α 0, 5
    RunCase rc;
    rc.id = "grid";
    rc.solverId = "vlm";
    rc.sweeps = {sweep(Sweep::Param::Airspeed, 10, 20, 10), sweep(Sweep::Param::Alpha, 0, 5, 5)};
    CaseResult r;
    r.caseId = "grid";
    r.solverId = "vlm";
    for (double V : {10.0, 20.0})
        for (double a : {0.0, 5.0}) {
            PointResult p = point(a, 0.1 * a + V / 100, 0.02);
            p.condition.airspeed = V;
            r.points.push_back(p);
        }
    // uncertainty
    CaseResult u;
    u.caseId = "unc";
    u.solverId = "uncertainty";
    PointResult up;
    up.scalars = {{"static_margin_nominal", 0.12}, {"static_margin_mean", 0.121}, {"static_margin_sd", 0.02},
                  {"static_margin_p05", 0.087}, {"static_margin_p95", 0.153}, {"share(static_margin,cg_x)", 0.7},
                  {"share(static_margin,err:body)", 0.3}, {"d(static_margin)/d(cg_x)", -4.0},
                  {"relerr(d(static_margin)/d(cg_x))", 0.35}, {"uncertainty_evaluations", 9}};
    u.points.push_back(up);
    // loads + 6DOF-линии + шум
    CaseResult l;
    l.caseId = "loads";
    l.solverId = "loads";
    PointResult lp;
    SpanLoad sl;
    sl.surfaceId = "wing";
    sl.y = {0.1, 0.5, 0.9};
    sl.cl = {0.5, 0.45, 0.3};
    sl.shear = {100, 50, 10};
    sl.bendingMoment = {60, 20, 2};
    sl.torsion = {-3, -2, -1};
    lp.spanLoads.push_back(sl);
    SpanLoad left = sl;
    left.surfaceId = "wing:left";
    for (double& y : left.y) y = -y;
    lp.spanLoads.push_back(left);
    Polyline vn;
    vn.name = "vn_maneuver";
    vn.points = {{0, 0, 0}, {15, 3.8, 0}, {30, 3.8, 0}};
    lp.lines.push_back(vn);
    Polyline ts;
    ts.name = "ts:theta_deg";
    ts.points = {{0, 2, 0}, {0.5, 2.5, 0}, {1, 3, 0}};
    lp.lines.push_back(ts);
    Polyline tr;
    tr.name = "sim_trajectory";
    tr.points = {{0, 0, 100}, {-10, 0, 101}};  // оси геометрии: x = −север
    tr.scalar = {0, 1};
    lp.lines.push_back(tr);
    Polyline spec;
    spec.name = "noise_spectrum";
    spec.points = {{0, 0, 70}, {100, 0, 72}, {200, 0, -5}};  // f = 0 и L < 0 не рисуются
    spec.scalar = {70, 72, -5};
    lp.lines.push_back(spec);
    lp.scalars["noise_OASPL_dB_phi0"] = 75;
    lp.scalars["noise_OASPL_dB_phi90"] = 70;
    l.points.push_back(lp);

    ReportInput in;
    in.aircraft = &ac;
    in.cases = {rc};
    in.results = {r, u, l};
    ReportOptions o;
    o.date = "2026-12-16";
    ReportDocument d = buildReport(in, o);

    const ReportBlock* cl = findBlock(d, ReportBlock::Kind::Chart, "подъёмной силы CL");
    CHECK(cl && cl->chart.series.size() == 2 && cl->chart.xLabel == "α, °");
    if (cl && cl->chart.series.size() == 2) {
        CHECK(cl->chart.series[0].name == "V, м/с = 10" && cl->chart.series[1].name == "V, м/с = 20");
        CHECK(cl->chart.series[1].x == (std::vector<double>{0, 5}));
        CHECK_NEAR(cl->chart.series[1].y[1], 0.7, 1e-12);
    }
    CHECK(d.uncertaintyCases == 1);
    const ReportBlock* ut = findBlock(d, ReportBlock::Kind::Table, "Разброс величин (unc)");
    CHECK(ut && ut->table.rows.size() == 1);
    if (ut && ut->table.rows.size() == 1) {
        const auto& row = ut->table.rows[0];
        CHECK(row[0] == "static_margin" && row[1] == "0,12" && row[3] == "0,02");
        CHECK(row[4] == "17 %");                      // 0.02/0.12
        CHECK(row[7] == "cg_x (70 %)");
    }
    const ReportBlock* sh = findBlock(d, ReportBlock::Kind::Table, "Доли дисперсии");
    CHECK(sh && sh->table.header.size() == 3);
    CHECK(findBlock(d, ReportBlock::Kind::Table, "погрешностью от шума") != nullptr);
    // прочие величины uncertainty без статистики и производных
    const ReportBlock* other = nullptr;
    for (const auto& b : d.blocks)
        if (b.kind == ReportBlock::Kind::Table && b.table.caption.find("Прочие") == 0 && b.table.rows.size() == 1) other = &b;
    CHECK(other && other->table.rows[0][0] == "uncertainty_evaluations");

    const ReportBlock* bend = findBlock(d, ReportBlock::Kind::Chart, "Изгибающий момент");
    CHECK(bend && bend->chart.series.size() == 1);  // левая и правая половины — одна серия по поверхности
    if (bend && bend->chart.series.size() == 1) {
        CHECK(bend->chart.series[0].x.size() == 6 && bend->chart.series[0].x.front() == -0.9);
        CHECK(std::is_sorted(bend->chart.series[0].x.begin(), bend->chart.series[0].x.end()));
    }
    CHECK(findBlock(d, ReportBlock::Kind::Chart, "Диаграмма V–n") != nullptr);
    const ReportBlock* th = findBlock(d, ReportBlock::Kind::Chart, "theta_deg по времени");
    CHECK(th && th->chart.xLabel == "t, с" && th->chart.series[0].y.back() == 3);
    const ReportBlock* traj = findBlock(d, ReportBlock::Kind::Chart, "Траектория");
    CHECK(traj && traj->chart.series[0].y == (std::vector<double>{100, 101}) && traj->chart.series[0].x == (std::vector<double>{0, 10}));
    const ReportBlock* sp = findBlock(d, ReportBlock::Kind::Chart, "Спектр шума");
    CHECK(sp && sp->chart.logX && sp->chart.series[0].x.size() == 2 && sp->chart.series[0].markers);
    const ReportBlock* dir = findBlock(d, ReportBlock::Kind::Chart, "Направленность");
    CHECK(dir && dir->chart.series[0].x == (std::vector<double>{0, 90}));
    // пределы: uncertainty и loads тянут vlm
    CHECK(findBlock(d, ReportBlock::Kind::Table, "uncertainty") != nullptr);
    CHECK(findBlock(d, ReportBlock::Kind::Table, "loads") != nullptr);
    CHECK(findBlock(d, ReportBlock::Kind::Table, "vlm") != nullptr);
    CHECK(!methodLimits("bemt").empty() && methodLimits("нет такого").empty());

    // спектр с логарифмической осью: f = 0 отброшена, html без NaN
    const std::string html = renderHtml(d);
    CHECK(html.find("NaN") == std::string::npos);
}

TEST(uncertainty_rows_and_time_series) {
    PointResult p;
    p.scalars = {{"P_nominal", 100}, {"P_sd", 5}, {"P_hover_nominal", 2600}, {"P_hover_sd", 80},
                 {"share(P_hover,mass)", 0.6}, {"share(P_hover,err:cp)", 0.4}, {"share(P,cg_x)", 1.0},
                 {"d(P)/d(cg_x)", 3}};
    auto rows = uncertaintyRows(p);
    CHECK(rows.size() == 2);
    for (const auto& r : rows) {
        if (r.quantity == "P_hover") {
            CHECK(r.nominal == 2600 && r.sd == 80 && std::isnan(r.mean));
            CHECK(r.shares.size() == 2 && r.shares[0].first == "mass" && r.shares[1].first == "err:cp");  // по убыванию
        } else {
            CHECK(r.quantity == "P" && r.shares.size() == 1 && r.shares[0].first == "cg_x");  // «P_hover,…» не попало в P
        }
    }
    Polyline a, b;
    a.name = "ts:height_m";
    a.points = {{0, 100, 0}, {1, 99, 0}};
    b.name = "ts:power_W";
    b.points = {{0, 800, 0}, {1, 820, 0}};
    p.lines = {a, b};
    CHECK(timeSeriesNames(p) == (std::vector<std::string>{"height_m", "power_W"}));
    ReportChart c = timeSeriesChart(p, {"power_W"});
    CHECK(c.series.size() == 1 && c.yLabel == "power_W" && c.series[0].y == (std::vector<double>{800, 820}));
    c = timeSeriesChart(p, {"height_m", "нет"});
    CHECK(c.series.size() == 1 && c.caption == "height_m по времени");
    CHECK(!reportChartHasData(trajectoryChart(p)));
    CHECK(!reportChartHasData(vnChart(p)) && !reportChartHasData(noiseDirectivityChart(p)));
}

TEST(render_rich_text_subset_and_callback) {
    Aircraft ac = plane();
    ReportInput in;
    in.aircraft = &ac;
    in.cases = {alphaCase()};
    in.results = {alphaResult()};
    ReportDocument d = buildReport(in);
    // без эталонов подробная точка — сошедшаяся, ближайшая к базовому режиму (α 0 → точка 2, α 1°)
    CHECK(findBlock(d, ReportBlock::Kind::Table, "Производные устойчивости, точка 2") != nullptr);
    int calls = 0, last = -1;
    HtmlOptions ho;
    ho.richTextSubset = true;
    ho.chart = [&](int i, const ReportChart&) {
        CHECK(i == last + 1);
        last = i;
        ++calls;
        return "<img src=\"chart" + std::to_string(i) + "\">";
    };
    const std::string h = renderHtml(d, ho);
    size_t charts = 0;
    for (const auto& b : d.blocks) charts += b.kind == ReportBlock::Kind::Chart;
    CHECK(size_t(calls) == charts && charts > 0);
    CHECK(h.find("<style>") == std::string::npos && h.find("<svg") == std::string::npos);
    CHECK(h.find("<img src=\"chart0\">") != std::string::npos);
    CHECK(h.find("bgcolor=\"#fff4dc\"") != std::string::npos);  // строка «не сошлось»
    // широкая таблица точек (16 столбцов) при печати делится на части не шире 9 столбцов, первый столбец повторяется
    CHECK(count(h, "Результаты по точкам (продолжение)") == 1);
    for (size_t p = h.find("<table"); p != std::string::npos; p = h.find("<table", p + 1)) {
        const size_t e = h.find("</tr>", p);
        CHECK(count(h.substr(p, e - p), "<th") <= 9);
    }
    CHECK(h.find("<td valign=\"top\"><img src=\"chart0\"><br><b>Рис. 1.") != std::string::npos);  // графики в ячейках по два
    ho.maxColumns = 100;
    last = -1;
    CHECK(count(renderHtml(d, ho), "(продолжение)") == 0);
    // без аппарата — понятная ошибка
    ReportInput bad;
    CHECK_THROWS(buildReport(bad));
}

TEST(chart_svg_axes_log_invert_empty) {
    ReportChart c;
    c.caption = "c";
    c.xLabel = "x";
    c.yLabel = "y";
    CHECK(chartSvg(c).find("нет данных") != std::string::npos);
    c.series.push_back({"a", {0, 10, 100, 1000}, {1, 2, 3, 4}, false});
    c.logX = true;
    std::string s = chartSvg(c, 600, 300);
    CHECK(s.find("NaN") == std::string::npos);
    CHECK(count(s, "<circle") == 3);           // x = 0 на логарифмической оси отброшен
    CHECK(s.find(">1000<") != std::string::npos && s.find(">10<") != std::string::npos);
    // одна серия — без легенды
    CHECK(s.find("rx=\"2\"") == std::string::npos);
    c.series.push_back({"b", {10, 100}, {4, 1}, false});
    s = chartSvg(c, 600, 300);
    CHECK(count(s, "rx=\"2\"") == 2);
    // ось Y перевёрнута: большее значение ниже
    ReportChart inv;
    inv.series.push_back({"cp", {0, 1}, {-1, 1}, false});
    inv.invertY = true;
    s = chartSvg(inv, 400, 200);
    const size_t p = s.find("<path d=\" M");
    CHECK(p != std::string::npos);
    if (p != std::string::npos) {
        double x0, y0, x1, y1;
        CHECK(std::sscanf(s.c_str() + p + 11, "%lf %lf L%lf %lf", &x0, &y0, &x1, &y1) == 4);
        CHECK(y0 < y1);  // Cp = −1 сверху
    }
}

int main() {
    for (auto& [name, fn] : tests()) {
        int before = g_fail;
        std::printf("[ RUN  ] %s\n", name);
        try {
            fn();
        } catch (const std::exception& e) {
            ++g_fail;
            std::printf("  FAIL исключение: %s\n", e.what());
        }
        std::printf("[ %s ] %s\n", g_fail == before ? " OK " : "FAIL", name);
    }
    std::printf("\n%d проверок, %d провалов\n", g_checks, g_fail);
    return g_fail == 0 ? 0 : 1;
}
