// vtol/core/report.hpp — отчёт по расчёту «как в ANSYS»: исходные данные, настройка, таблицы результатов,
// графики, сверка «наш / эталон / отклонение», погрешности (решатель uncertainty), предупреждения
// и пределы применимости методов.
//
// Отчёт строится в два шага:
//   1) buildReport — модель документа (заголовки, абзацы, таблицы, графики) без форматирования;
//   2) renderHtml — самостоятельный HTML с графиками SVG (открывается в любом браузере, печать в PDF
//      из браузера). GUI берёт ту же модель и печатает PDF через Qt (графики рисуются картинками).
// Ядро не тянет зависимостей: HTML и SVG пишутся вручную.
//
// Имена величин (для сверки и таблиц) — как в столбцах CSV ядра (IEngine::exportCsv):
//   CL CD CY Cl Cm Cn CDi CDp, Fx_N … Mz_Nm, CLa_rad CYb_rad Clb_rad Cma_rad Cnb_rad CLq Cmq Clp Cnr Clr Cnp
//   Xnp_m SM_mac, <ротор>_T_N _Q_Nm _P_W _eta _FM _CT _CP _J _tipMach _Vslip_ms, V_ms alpha_deg beta_deg,
//   любые scalars точки по своему имени. Синонимы: CLa = CLa_rad, Xnp = Xnp_m и т. п. (без суффикса единиц).
#pragma once
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "vtol/engine.hpp"

namespace vtol::core {

// Условия, при которых посчитан эталон (шапка вывода ST программы AVL). Сверка производных имеет смысл только при
// тех же опорных величинах, точке моментов, α, β, Mach и отклонениях рулей; иначе вердикт — «условия не совпадают».
struct ReferenceConditions {
    std::string source;                         // «AVL st_full_20.txt»
    std::string configuration;                  // строка «Configuration:» файла AVL
    std::optional<double> Sref, Cref, Bref;     // в единицах эталона (у нас — м², м)
    std::optional<double> Xref, Yref, Zref;
    std::optional<double> alphaDeg, betaDeg, mach;
    std::map<std::string, double> controlsDeg;  // рули эталона по его именам
    std::map<std::string, std::string> controlMap;  // имя руля эталона → имя нашего руля (пусто — то же имя)
};

// Пороги совпадения условий (проверяющий PR 53): опорные величины 0,5 %, точка моментов 1 мм, α, β и рули 0,1°,
// Mach — по множителю Прандтля–Глауэрта 1/√(1−M²) с тем же порогом 0,5 % (≈ ΔM 0,1 при малых M).
struct ConditionCheckRow {
    std::string name;           // «Sref, м²», «α, °», «руль elevator → ruddervator_sym, °»
    std::optional<double> ref;  // эталон
    std::optional<double> ours;
    std::string tolerance;      // «±0,5 %», «±1 мм»
    bool ok = true;             // нет одного из значений — тоже не ок
};
std::vector<ConditionCheckRow> checkConditions(const ReferenceConditions& rc, const Aircraft& ac, const FlightCondition& fc);

// Эталонное значение для таблицы «наш / эталон / отклонение».
struct ReportReference {
    std::string caseId;      // RunCase::id; пусто — первый случай, где величина есть
    int point = 0;           // индекс точки в CaseResult::points
    std::string quantity;    // имя величины (см. выше)
    double value = 0;        // эталон
    double tolerance = -1;   // допуск; < 0 — без допуска (только отклонение, без вердикта)
    bool relative = true;    // допуск — доля |эталона| (0.03 = 3 %); false — в единицах величины
    std::string source;      // откуда эталон: «AVL st_full_20.txt», «аналитика Гельмбольда», «продувка NACA TR-640»
    std::shared_ptr<const ReferenceConditions> conditions;  // для эталонов AVL; пусто — условия не проверяются
};

// Строка сверки после сопоставления с результатом.
struct ReportComparison {
    ReportReference ref;
    bool found = false;      // величина посчитана в этой точке
    double ours = 0;
    double absDev = 0;       // ours − ref
    double relDev = 0;       // (ours − ref)/|ref|; NaN при ref = 0
    // ConditionsMismatch: эталон посчитан при других условиях (см. ReferenceConditions) — отклонение показано, вердикта нет.
    enum class Verdict { NoTolerance, Pass, Fail, Missing, ConditionsMismatch } verdict = Verdict::Missing;
};

struct ReportTable {
    std::string caption;
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    // Подсветка строк: 0 — обычная, 1 — ок (зелёная), 2 — предупреждение, 3 — ошибка/не в допуске.
    std::vector<int> rowClass;
    bool numericColumns = true;  // числа выравниваются вправо (кроме первого столбца)
};

struct ReportSeries {
    std::string name;
    std::vector<double> x, y;    // NaN — разрыв линии
    bool markers = false;        // точки вместо линии (тоны спектра, отдельные значения)
};

struct ReportChart {
    std::string caption, xLabel, yLabel;
    std::vector<ReportSeries> series;
    bool logX = false;
    bool invertY = false;        // Cp(x)
};

struct ReportBlock {
    enum class Kind { Heading, Paragraph, Table, Chart, Note } kind = Kind::Paragraph;
    int level = 1;               // Heading: 1…3
    std::string text;            // Heading, Paragraph, Note
    int severity = 0;            // Note: 0 инфо, 1 предупреждение, 2 критично
    ReportTable table;
    ReportChart chart;
};

struct ReportDocument {
    std::string title;
    std::string subtitle;        // аппарат, редакция, дата
    std::vector<ReportBlock> blocks;
    std::vector<ReportComparison> comparisons;  // то же, что в таблице сверки, для программ и тестов
    int warnings = 0, errors = 0;               // сообщений и замечаний уровня Warning / Error+Critical
    int comparisonsPassed = 0, comparisonsFailed = 0, comparisonsMissing = 0, comparisonsMismatched = 0;
    int uncertaintyCases = 0;                   // случаев решателя uncertainty
    std::string program;                        // ReportOptions::programVersion
};

struct ReportInput {
    const Aircraft* aircraft = nullptr;          // обязателен
    std::optional<MassProperties> mass;          // IEngine::massProperties(ac, {}) — сводка масс
    std::vector<RunCase> cases;                  // настройки случаев (по caseId); можно пусто
    std::vector<CaseResult> results;             // что попадает в отчёт
    std::vector<SolverInfo> solvers;             // подписи опций и версии решателей; можно пусто
    std::vector<DesignFinding> review;           // IEngine::reviewDesign
    std::vector<ReportReference> references;     // сверка с эталонами
    std::string projectPath;
};

struct ReportOptions {
    std::string title = "Отчёт о расчёте";
    std::string date;                 // пусто — сегодняшняя дата (локальная)
    std::string programVersion = "aeroDIN";
    int maxTableRows = 200;           // длинные серии обрезаются с пометкой
    int maxScalars = 60;              // прочих величин точки в таблице
    bool charts = true;
};

ReportDocument buildReport(const ReportInput& in, const ReportOptions& opt = {});

// Как вставлять график в HTML. По умолчанию — встроенный SVG. GUI подставляет <img src="…">.
using ChartHtml = std::function<std::string(int chartIndex, const ReportChart& chart)>;
struct HtmlOptions {
    ChartHtml chart;                  // пусто — SVG
    bool richTextSubset = false;      // true — HTML для QTextDocument (без CSS-классов, атрибуты таблиц, графики по два в строке)
    size_t maxColumns = 9;            // richTextSubset: шире — таблица делится на части с повтором первого столбца
};
std::string renderHtml(const ReportDocument& doc, const HtmlOptions& opt = {});
void writeHtmlReport(const ReportDocument& doc, const std::string& path);  // бросает std::runtime_error

// Отдельный график SVG (для HTML и тестов). widthPx × heightPx.
std::string chartSvg(const ReportChart& chart, int widthPx = 640, int heightPx = 360);
// «Красивые» деления оси: шаг 1, 2, 5 × 10^k, не больше maxTicks+1 делений внутри [lo, hi].
std::vector<double> niceTicks(double lo, double hi, int maxTicks = 6);

// Значение величины точки по имени (см. шапку файла). nullopt — не считалась.
std::optional<double> quantityValue(const PointResult& p, const std::string& name);
// Сверка: ищет случай и точку, считает отклонение и вердикт. С аппаратом и ref.conditions проверяет условия эталона.
ReportComparison compare(const ReportReference& ref, const std::vector<CaseResult>& results, const Aircraft* ac = nullptr);

// Эталоны из файла JSON:
// { "references": [ {"case": "cruise_20", "point": 8, "quantity": "CLa_rad", "value": 5.7667,
//                    "tolerance": 0.03, "relative": true, "source": "AVL st_full_20.txt"} ],
//   "avl": [ {"file": "data/avl/results/st_full_20.txt", "case": "cruise_20", "point": 8} ] }
// "point" — номер точки с 1, как в окне и в отчёте (по умолчанию 1); в ReportReference::point — индекс с 0.
// "avl" — вывод команды ST программы AVL (можно "controls": {"elevator": "ruddervator_sym"} — соответствие рулей): из него берутся CLa, CYb, Clb, Cma, Cnb, CLq, Cmq, Clp, Cnr,
// Clr, Cnp и Xnp с допусками CONTRIBUTING.md (CLa, Cma, Cnb, Clb 3 %; Xnp ±3 мм; остальные без допуска).
// Пути — относительно файла эталонов. Бросает std::runtime_error с понятным текстом.
std::vector<ReportReference> readReferences(const std::string& path);
std::vector<ReportReference> referencesFromAvlSt(const std::string& stFile, const std::string& caseId, int pointIndex,
                                                const std::map<std::string, std::string>& controlMap = {});

// ---- графики и таблицы одной точки: те же, что в отчёте; окно программы рисует их на своих вкладках ----
bool reportChartHasData(const ReportChart& c);
enum class SpanQuantity { Cl, CCl, Shear, Bending, Torsion };
// По размаху (SpanLoad): серия на поверхность, левая половина ("<id>:left", y < 0) — в той же серии.
ReportChart spanLoadChart(const PointResult& p, SpanQuantity q);
ReportChart vnChart(const PointResult& p);              // линии vn_maneuver, vn_gust_pos/neg (loads)
ReportChart noiseSpectrumChart(const PointResult& p);   // noise_spectrum (тоны) и noise_spectrum_broadband, логарифмическая ось
ReportChart noiseDirectivityChart(const PointResult& p);  // scalars noise_OASPL_dB_phi<угол>
// Расчёты по времени (sim6dof и др.): линии "ts:<имя>" с points (t, значение, 0); имена без "ts:" в порядке линий.
std::vector<std::string> timeSeriesNames(const PointResult& p);
ReportChart timeSeriesChart(const PointResult& p, const std::vector<std::string>& names);
ReportChart trajectoryChart(const PointResult& p);      // sim_trajectory в осях геометрии: x = −север, y = восток, z = высота над землёй

// Решатель uncertainty: scalars "<q>_nominal/_mean/_sd/_p05/_p95" и "share(<q>,<вход>)".
struct UncertaintyRow {
    std::string quantity;
    double nominal = 0, mean = 0, sd = 0, p05 = 0, p95 = 0;   // NaN — не посчитано
    std::vector<std::pair<std::string, double>> shares;       // доля дисперсии по входам, по убыванию
};
std::vector<UncertaintyRow> uncertaintyRows(const PointResult& p);

// Пределы применимости метода решателя (по physics/README.md, «Ограничения»). Пусто — неизвестный решатель.
std::vector<std::string> methodLimits(const std::string& solverId);

}  // namespace vtol::core
