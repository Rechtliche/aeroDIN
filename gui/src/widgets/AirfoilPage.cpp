#include "widgets/AirfoilPage.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QGridLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QPushButton>
#include <QRegularExpression>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "MeshBuilder.h"
#include "ProjectModel.h"
#include "widgets/PlotWidget.h"

namespace vtol::gui {

namespace {
// Сечение проекта с собственными координатами профиля: решателю передаём surface + section,
// потому что по одному имени он такой профиль не построит.
struct SectionRef { std::string surface; int section = 0; const Airfoil* af = nullptr; };
std::map<QString, SectionRef> projectSections(const Aircraft& ac) {
    std::map<QString, SectionRef> m;
    for (const auto& s : ac.surfaces)
        for (size_t i = 0; i < s.sections.size(); ++i) {
            const auto& af = s.sections[i].airfoil;
            if (af.name.empty() || af.xy.empty()) continue;
            const QString n = QString::fromStdString(af.name);
            if (!m.count(n)) m[n] = {s.id, int(i), &af};
        }
    return m;
}
QString fmt(double v) { return QString::number(v, 'g', 10); }
}  // namespace

std::vector<double> AirfoilPage::parseReList(const QString& text, QString* error) {
    std::vector<double> out;
    QString t = text;
    t.remove(QChar(0x00A0)).remove(QChar(0x202F));
    // Разделители — запятая или точка с запятой; пробелы внутри числа («500 000») допускаются.
    for (QString part : t.split(QRegularExpression("[,;]"), Qt::SkipEmptyParts)) {
        part.remove(' ');
        if (part.isEmpty()) continue;
        bool ok = false;
        const double v = part.toDouble(&ok);
        if (!ok || !std::isfinite(v) || v <= 0) {
            if (error) *error = tr("Re «%1»: нужно положительное число").arg(part);
            return {};
        }
        if (std::find(out.begin(), out.end(), v) == out.end()) out.push_back(v);
    }
    if (out.empty() && error) *error = tr("Не задано ни одного Re");
    return out;
}

std::vector<PolarPoint> AirfoilPage::polarPoints(const CaseResult& r) {
    std::vector<PolarPoint> pts;
    using B = Coefficients::Bit;
    for (const auto& p : r.points) {
        if (p.status != Status::Ok) continue;
        bool fromPolar = false;
        for (const auto& pol : p.polars)
            for (const auto& q : pol.points) { pts.push_back(q); fromPolar = true; }
        if (fromPolar) continue;
        const auto& k = p.coeffs;
        // Без поляры берём коэффициенты точки; при filled != 0 — только если CL и CD посчитаны.
        if (k.filled != 0 && !(k.has(B::kCL) && k.has(B::kCD))) continue;
        PolarPoint q;
        q.alphaDeg = p.condition.alphaDeg;
        q.cl = k.CL;
        q.cd = k.CD;
        q.cm = (k.filled == 0 || k.has(B::kCm)) ? k.Cm : qQNaN();
        pts.push_back(q);
    }
    std::stable_sort(pts.begin(), pts.end(), [](const PolarPoint& a, const PolarPoint& b) { return a.alphaDeg < b.alphaDeg; });
    return pts;
}

std::vector<std::pair<double, double>> AirfoilPage::pointCp(const PointResult& p) {
    std::vector<std::pair<double, double>> cp;
    for (const auto& pol : p.polars)
        if (!pol.cpX.empty() && pol.cpX.size() == pol.cp.size()) {
            for (size_t i = 0; i < pol.cp.size(); ++i) cp.push_back({pol.cpX[i], pol.cp[i]});
            return cp;
        }
    // Порядок: линия с «cp» в имени → поле с pointScalars["Cp"] (physics: "airfoil_cp") → любая линия со скаляром.
    const Polyline* named = nullptr;
    const Polyline* any = nullptr;
    for (const auto& l : p.lines) {
        if (l.scalar.size() != l.points.size() || l.points.empty()) continue;
        if (!named && QString::fromStdString(l.name).contains("cp", Qt::CaseInsensitive)) named = &l;
        if (!any) any = &l;
    }
    auto fromLine = [&](const Polyline& l) {
        for (size_t i = 0; i < l.points.size(); ++i) cp.push_back({l.points[i].x, l.scalar[i]});
        return cp;
    };
    if (named) return fromLine(*named);
    for (const auto& f : p.fields) {
        auto it = f.pointScalars.find("Cp");
        if (it == f.pointScalars.end() || it->second.size() != f.points.size() || f.points.empty()) continue;
        // physics: "airfoil_cp" — точки (x·c, 0, y·c), для сечения проекта c — хорда в метрах; приводим к x/c.
        double x0 = 1e300, x1 = -1e300;
        for (const auto& q : f.points) { x0 = std::min(x0, q.x); x1 = std::max(x1, q.x); }
        const double c = x1 - x0 > 1e-12 ? x1 - x0 : 1;
        for (size_t i = 0; i < f.points.size(); ++i) cp.push_back({(f.points[i].x - x0) / c, it->second[i]});
        return cp;
    }
    if (any) return fromLine(*any);
    return cp;
}

AirfoilPage::AirfoilPage(ProjectModel* model, QWidget* parent) : QWidget(parent), model_(model) {
    auto* h = new QHBoxLayout(this);
    h->setContentsMargins(4, 4, 4, 4);
    auto* g = new QGroupBox(tr("Профиль и условия"));
    g->setFixedWidth(340);
    auto* f = new QFormLayout(g);
    airfoil_ = new QComboBox;
    airfoil_->setEditable(true);
    auto mk = [](double lo, double hi, int dec, double v, double step) {
        auto* s = new QDoubleSpinBox;
        s->setRange(lo, hi); s->setDecimals(dec); s->setValue(v); s->setSingleStep(step);
        return s;
    };
    re_ = new QLineEdit("200000, 300000, 500000");
    mach_ = mk(0, 0.9, 3, 0, 0.01);
    ncrit_ = mk(1, 14, 1, 9, 1);
    viscous_ = new QCheckBox(tr("с пограничным слоем"));
    viscous_->setChecked(true);
    a0_ = mk(-30, 30, 1, -6, 1);
    a1_ = mk(-30, 40, 1, 18, 1);
    da_ = mk(0.05, 5, 2, 0.5, 0.25);
    cpA_ = mk(-20, 30, 1, 4, 1);
    f->addRow(tr("Профиль"), airfoil_);
    f->addRow(tr("Re (через запятую)"), re_);
    f->addRow(tr("Mach"), mach_);
    f->addRow(tr("N крит. (e^N)"), ncrit_);
    f->addRow(tr("Вязкость"), viscous_);
    f->addRow(tr("α от, °"), a0_);
    f->addRow(tr("α до, °"), a1_);
    f->addRow(tr("Шаг α, °"), da_);
    f->addRow(tr("Cp(x) при α, °"), cpA_);
    run_ = new QPushButton(tr("▶  Рассчитать поляры"));
    f->addRow(run_);
    summary_ = new QLabel;
    summary_->setWordWrap(true);
    summary_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    f->addRow(summary_);
    h->addWidget(g);

    auto* grid = new QGridLayout;
    const char* titles[6][3] = {{"Подъёмная сила", "α, °", "cl"},  {"Поляра", "cd", "cl"},
                                {"Момент (c/4)", "α, °", "cm"},    {"Качество", "α, °", "cl/cd"},
                                {"Распределение давления", "x/c", "Cp"}, {"Контур профиля", "x/c", "y/c"}};
    for (int i = 0; i < 6; ++i) {
        plots_[i] = new PlotWidget;
        plots_[i]->setTitle(tr(titles[i][0]));
        plots_[i]->setAxisLabels(tr(titles[i][1]), tr(titles[i][2]));
        plots_[i]->setPlaceholder(tr("Нажмите «Рассчитать поляры»"));
        grid->addWidget(plots_[i], i / 3, i % 3);
    }
    plots_[4]->setInvertY(true);
    plots_[5]->setEqualAspect(true);
    h->addLayout(grid, 1);

    auto refreshNames = [this] {
        QString cur = airfoil_->currentText();
        std::set<QString> names{"NACA 4412", "NACA 0012", "NACA 0010", "NACA 2412", "NACA 6412"};
        for (auto& s : model_->aircraft().surfaces)
            for (auto& w : s.sections) if (!w.airfoil.name.empty()) names.insert(QString::fromStdString(w.airfoil.name));
        airfoil_->blockSignals(true);
        airfoil_->clear();
        for (auto& n : names) airfoil_->addItem(n);
        airfoil_->blockSignals(false);
        airfoil_->setCurrentText(cur.isEmpty() ? "NACA 4412" : cur);
        emit airfoil_->currentTextChanged(airfoil_->currentText());
    };
    connect(airfoil_, &QComboBox::currentTextChanged, this, [this](const QString& n) {  // контур сразу
        plots_[5]->clear();
        PlotSeries s;
        s.name = n;
        auto secs = projectSections(model_->aircraft());
        if (auto it = secs.find(n); it != secs.end())
            for (auto& p : it->second.af->xy) s.pts.push_back({p[0], p[1]});
        else
            for (auto& p : nacaCoords(n.toStdString(), 60)) s.pts.push_back({p[0], p[1]});
        s.markers = false;
        plots_[5]->addSeries(s);
    });
    refreshNames();
    connect(model_, &ProjectModel::projectReset, this, refreshNames);
    connect(run_, &QPushButton::clicked, this, &AirfoilPage::run);
    connect(model_, &ProjectModel::runFinished, this, &AirfoilPage::showResult);
    connect(model_, &ProjectModel::runStarted, this, [this] { run_->setEnabled(false); });
    connect(model_, &ProjectModel::runFinished, this, [this] { run_->setEnabled(!model_->running() && !busy()); });
}

void AirfoilPage::run() {
    if (busy()) return;
    QString err;
    auto re = parseReList(re_->text(), &err);
    if (re.empty()) { summary_->setText(err); return; }
    if (a1_->value() <= a0_->value()) { summary_->setText(tr("«α до» должно быть больше «α от»")); return; }
    if (model_->running()) { summary_->setText(tr("Идёт другой расчёт, дождитесь его окончания")); return; }
    runs_.clear();
    for (int i = 0; i < 5; ++i) plots_[i]->clear();
    queue_ = re;
    startNext();
}

void AirfoilPage::startNext() {
    if (queue_.empty()) { active_ = false; return; }
    curRe_ = queue_.front();
    queue_.erase(queue_.begin());
    RunCase rc;
    rc.id = kCaseId;
    rc.solverId = "panel2d";
    rc.base.label = "поляры профиля";
    rc.base.alphaDeg = a0_->value();
    Sweep sw;
    sw.param = Sweep::Param::Alpha;
    sw.from = a0_->value();
    sw.to = a1_->value();
    sw.step = da_->value();
    rc.sweeps.push_back(sw);
    const QString name = airfoil_->currentText().trimmed();
    auto secs = projectSections(model_->aircraft());
    if (auto it = secs.find(name); it != secs.end()) {
        rc.options["surface"] = it->second.surface;
        rc.options["section"] = std::to_string(it->second.section);
    } else {
        rc.options["airfoil"] = name.toStdString();
    }
    rc.options["Re"] = fmt(curRe_).toStdString();
    rc.options["Mach"] = fmt(mach_->value()).toStdString();
    rc.options["nCrit"] = fmt(ncrit_->value()).toStdString();
    rc.options["viscous"] = viscous_->isChecked() ? "1" : "0";
    active_ = true;
    if (!model_->runCase(rc)) {
        active_ = false;
        queue_.clear();
        summary_->setText(tr("Расчёт не запущен: уже идёт другой расчёт"));
    }
}

void AirfoilPage::showResult(int idx) {
    const auto& res = model_->results();
    if (!active_ || idx < 0 || idx >= int(res.size()) || res[size_t(idx)].caseId != kCaseId) return;
    const CaseResult& r = res[size_t(idx)];
    runs_.push_back({curRe_, r});
    active_ = false;
    // Отмена, ошибка ввода или нет решателя — остальные Re не запускаем.
    if (r.status != Status::Ok && r.status != Status::NotConverged) queue_.clear();
    redraw();
    startNext();
}

void AirfoilPage::redraw() {
    for (int i = 0; i < 5; ++i) plots_[i]->clear();
    QString sum;
    PointResult const* cpPoint = nullptr;
    for (const auto& [re, r] : runs_) {
        const QString name = QString("Re %1k").arg(re / 1000, 0, 'f', re < 10000 ? 1 : 0);
        auto pts = polarPoints(r);
        int bad = 0;
        for (const auto& p : r.points) if (p.status != Status::Ok) ++bad;
        if (pts.empty()) {
            QString why;
            for (const auto& m : r.messages) if (m.level == Message::Level::Error) { why = QString::fromStdString(m.text); break; }
            sum += tr("%1: нет точек%2\n").arg(name, why.isEmpty() ? QString() : " (" + why + ")");
            continue;
        }
        PlotSeries cl{name, {}, {}}, cd{name, {}, {}}, cm{name, {}, {}}, k{name, {}, {}}, cp{name, {}, {}};
        double clmax = -1e9, amax = 0, kmax = -1e9, ak = 0;
        for (const auto& p : pts) {
            cl.pts.push_back({p.alphaDeg, p.cl});
            cd.pts.push_back({p.cd, p.cl});
            if (std::isfinite(p.cm)) cm.pts.push_back({p.alphaDeg, p.cm});
            k.pts.push_back({p.alphaDeg, p.cd > 0 ? p.cl / p.cd : qQNaN()});
            if (p.cl > clmax) { clmax = p.cl; amax = p.alphaDeg; }
            if (p.cd > 0 && p.cl / p.cd > kmax) { kmax = p.cl / p.cd; ak = p.alphaDeg; }
        }
        // Cp — из точки с α, ближайшим к заданному.
        const PointResult* near = nullptr;
        for (const auto& p : r.points)
            if (p.status == Status::Ok && !pointCp(p).empty() &&
                (!near || std::abs(p.condition.alphaDeg - cpA_->value()) < std::abs(near->condition.alphaDeg - cpA_->value())))
                near = &p;
        if (near) {
            for (auto [x, c] : pointCp(*near)) cp.pts.push_back({x, c});
            if (!cpPoint) cpPoint = near;
        }
        cp.markers = false;
        for (auto* s : {&cl, &cd, &cm, &k}) s->markers = s->pts.size() <= 25;
        plots_[0]->addSeries(cl);
        plots_[1]->addSeries(cd);
        if (!cm.pts.empty()) plots_[2]->addSeries(cm);
        plots_[3]->addSeries(k);
        if (!cp.pts.empty()) plots_[4]->addSeries(cp);
        sum += tr("%1: cl max %2 при %3°, K max %4 при %5°").arg(name).arg(clmax, 0, 'f', 3).arg(amax, 0, 'f', 1)
                   .arg(kmax, 0, 'f', 1).arg(ak, 0, 'f', 1);
        if (bad) sum += tr(" (не сошлось: %1 точек)").arg(bad);
        sum += '\n';
    }
    plots_[4]->setTitle(cpPoint ? tr("Распределение давления, α = %1°").arg(cpPoint->condition.alphaDeg, 0, 'f', 1)
                                : tr("Распределение давления"));
    if (!cpPoint) plots_[4]->setPlaceholder(tr("Решатель не вернул Cp(x)"));
    if (!queue_.empty()) sum += tr("Считается Re %1…").arg(queue_.front(), 0, 'f', 0);
    summary_->setText(sum.trimmed());
}

}  // namespace vtol::gui
