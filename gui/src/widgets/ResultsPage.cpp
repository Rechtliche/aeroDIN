#include "widgets/ResultsPage.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QListWidget>
#include <QMessageBox>
#include <QPushButton>
#include <QSpinBox>
#include <QSplitter>
#include <QTableWidget>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <set>
#include <tuple>

#include "MeshBuilder.h"
#include "ProjectModel.h"
#include "widgets/AirfoilPage.h"
#include "widgets/PlotWidget.h"
#include "widgets/Viewer3D.h"

namespace vtol::gui {

namespace {
const std::pair<const char*, const char*> kAirframeLabels[] = {
    {"airframe_CL", "CL планера"}, {"airframe_CD", "CD планера"}, {"airframe_CY", "CY планера"},
    {"airframe_Cl", "Cl (крен) планера"}, {"airframe_Cm", "Cm (тангаж) планера"}, {"airframe_Cn", "Cn (рыскание) планера"}};
bool isAirframeScalar(const std::string& n) {
    for (auto [k, l] : kAirframeLabels) if (n == k) return true;
    return false;
}
}  // namespace

QString coefficientLabel(const QString& name, bool withRotors) {
    return withRotors ? name + " (с винтами)" : name;
}

// Линии только для графиков, не геометрия 3D: спектры шума и временные ряды sim6dof ("ts:<величина>")
// и графики флаттера V–g / V–f ("flutter_zeta:…", "flutter_freq:…": points.x = V TAS, points.y = ζ или f).
bool isPlotOnlyLine(const std::string& name) {
    for (const char* pre : {"noise_spectrum", "ts:", "flutter_zeta:", "flutter_freq:"})
        if (name.rfind(pre, 0) == 0) return true;
    return false;
}

std::vector<std::pair<QString, double>> pointVariables(const PointResult& p) {
    std::vector<std::pair<QString, double>> v;
    const auto& c = p.condition;
    const auto& k = p.coeffs;
    v.push_back({"α, °", c.alphaDeg});
    v.push_back({"β, °", c.betaDeg});
    v.push_back({"V, м/с", c.airspeed});
    for (const auto& [id, st] : c.rotors) v.push_back({QString("наклон %1, °").arg(QString::fromStdString(id)), st.tiltDeg});
    for (const auto& [id, d] : c.controlsDeg) v.push_back({QString("δ %1, °").arg(QString::fromStdString(id)), d});
    if (c.heightAboveGround >= 0) v.push_back({"h над землёй, м", c.heightAboveGround});
    // v0.4: при filled != 0 непосчитанные коэффициенты не выводятся вовсе; при filled == 0 — все (старое поведение).
    const bool legacy = k.filled == 0;
    using B = Coefficients::Bit;
    // physics (PR 25): при работающих роторах coeffs — силы всего аппарата вместе с тягой винтов (их уравновешивает
    // балансировка), а планер без винтов — в scalars airframe_*. Тогда подписи coeffs получают «(с винтами)».
    const bool af = p.scalars.count("airframe_CD") > 0;
    for (auto [n, x, bit] : {std::tuple{"CL", k.CL, B::kCL}, {"CD", k.CD, B::kCD}, {"CY", k.CY, B::kCY},
                             {"Cl (крен)", k.Cl, B::kCl}, {"Cm (тангаж)", k.Cm, B::kCm}, {"Cn (рыскание)", k.Cn, B::kCn},
                             {"CDi", k.CDi, B::kCDi}, {"CDp", k.CDp, B::kCDp}})
        if (legacy || k.has(bit)) v.push_back({coefficientLabel(n, af), x});
    if (af) {
        for (auto [key, label] : kAirframeLabels)
            if (auto it = p.scalars.find(key); it != p.scalars.end()) v.push_back({label, it->second});
        const auto cl = p.scalars.find("airframe_CL"), cdv = p.scalars.find("airframe_CD");
        if (cl != p.scalars.end() && cdv->second > 0) v.push_back({"K планера = CL/CD", cl->second / cdv->second});
    } else if (k.CD > 0 && (legacy || (k.has(B::kCL) && k.has(B::kCD)))) {
        v.push_back({"K = CL/CD", k.CL / k.CD});
    }
    const auto& w = p.total;
    for (auto [n, x] : {std::pair{"Fx, Н", w.force.x}, {"Fy, Н", w.force.y}, {"Fz, Н", w.force.z},
                        {"Mx, Н·м", w.moment.x}, {"My, Н·м", w.moment.y}, {"Mz, Н·м", w.moment.z}})
        v.push_back({n, x});
    for (const auto& r : p.rotors) {
        const QString id = QString::fromStdString(r.rotorId);
        v.push_back({QString("T %1, Н").arg(id), r.thrust});
        v.push_back({QString("P %1, Вт").arg(id), r.power});
        v.push_back({QString("Q %1, Н·м").arg(id), r.torque});
        v.push_back({QString("n %1, об/мин").arg(id), r.rpm});
        v.push_back({QString("CT %1").arg(id), r.CT});
        v.push_back({QString("CP %1").arg(id), r.CP});
        v.push_back({QString("КПД %1").arg(id), r.efficiency});
        v.push_back({QString("FM %1").arg(id), r.figureOfMerit});
        v.push_back({QString("J %1").arg(id), r.advanceRatio});
        v.push_back({QString("M конца %1").arg(id), r.tipMach});
    }
    if (const auto& d = p.derivatives) {
        for (auto [n, x] : {std::pair{"CLα", d->CLa}, {"Cmα", d->Cma}, {"CYβ", d->CYb}, {"Clβ", d->Clb}, {"Cnβ", d->Cnb},
                            {"CLq", d->CLq}, {"Cmq", d->Cmq}, {"Clp", d->Clp}, {"Cnr", d->Cnr}, {"Clr", d->Clr}, {"Cnp", d->Cnp},
                            {"x НФ, м", d->neutralPointX},
                            {"запас устойчивости, % САХ", d->staticMarginMac * 100}})
            v.push_back({n, x});
    }
    for (const auto& [n, x] : p.scalars)
        if (!(af && isAirframeScalar(n))) v.push_back({QString::fromStdString(n), x});
    return v;
}

QString formatValue(double v) {
    if (!std::isfinite(v)) return QString();
    if (std::abs(v) < 1e-10) return "0";
    return QString::number(v, 'g', 5);
}

QStringList computedVariables(const PointResult& p) {
    const auto& k = p.coeffs;
    QStringList out;
    if (k.filled == 0) return out;
    using B = Coefficients::Bit;
    const bool af = p.scalars.count("airframe_CD") > 0;
    for (auto [n, bit] : {std::pair{"CL", B::kCL}, {"CD", B::kCD}, {"CY", B::kCY}, {"Cl (крен)", B::kCl},
                          {"Cm (тангаж)", B::kCm}, {"Cn (рыскание)", B::kCn}, {"CDi", B::kCDi}, {"CDp", B::kCDp}})
        if (k.has(bit)) out << coefficientLabel(n, af);
    return out;
}

QStringList shownVariables(const VarRows& rows, bool showZeros, const QStringList& computed) {
    QStringList names;
    for (const auto& r : rows) for (const auto& [n, v] : r) if (!names.contains(n)) names << n;
    if (showZeros) return names;
    QStringList out;
    for (const auto& n : names) {
        bool any = n == "α, °" || n == "β, °" || n == "V, м/с" || computed.contains(n);
        for (const auto& r : rows) for (const auto& [k, v] : r) if (k == n && v != 0 && std::isfinite(v)) any = true;
        if (any) out << n;
    }
    return out;
}

// ---------------- ResultsPage ----------------

ResultsPage::ResultsPage(ProjectModel* model, QWidget* parent) : QWidget(parent), model_(model) {
    auto* lay = new QHBoxLayout(this);
    lay->setContentsMargins(4, 4, 4, 4);
    auto* split = new QSplitter;
    lay->addWidget(split);

    auto* left = new QWidget;
    auto* lv = new QVBoxLayout(left);
    lv->setContentsMargins(0, 0, 0, 0);
    lv->addWidget(new QLabel(tr("Результаты")));
    list_ = new QListWidget;
    lv->addWidget(list_);
    auto* csv = new QPushButton(tr("Экспорт CSV..."));
    auto* vtk = new QPushButton(tr("Экспорт полей VTK..."));
    auto* to3d = new QPushButton(tr("Показать точку в 3D"));
    for (auto* b : {to3d, csv, vtk}) lv->addWidget(b);
    zeros_ = new QCheckBox(tr("Показывать нулевые величины"));
    lv->addWidget(zeros_);
    info_ = new QLabel;
    info_->setWordWrap(true);
    lv->addWidget(info_);
    split->addWidget(left);

    auto* right = new QSplitter(Qt::Vertical);
    auto* top = new QWidget;
    auto* tv = new QVBoxLayout(top);
    tv->setContentsMargins(0, 0, 0, 0);
    auto* bar = new QHBoxLayout;
    mode_ = new QComboBox;
    mode_->addItems({tr("Серия: Y от X"), tr("По размаху (точка)"), tr("Винт по радиусу (точка)"), tr("Спектр шума (точка)"),
                     tr("Направленность шума (точка)"), tr("Флаттер V–g (точка)"), tr("Флаттер V–f (точка)")});
    x_ = new QComboBox;
    y_ = new QComboBox;
    point_ = new QSpinBox;
    point_->setPrefix(tr("точка "));
    point_->setMinimum(1);
    bar->addWidget(mode_);
    bar->addWidget(new QLabel("X:"));
    bar->addWidget(x_, 1);
    bar->addWidget(new QLabel("Y:"));
    bar->addWidget(y_, 1);
    bar->addWidget(point_);
    tv->addLayout(bar);
    plot_ = new PlotWidget;
    plot_->setPlaceholder(tr("Запустите расчёт на вкладке «Режимы»"));
    tv->addWidget(plot_, 1);
    right->addWidget(top);
    table_ = new QTableWidget;
    table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    table_->verticalHeader()->setDefaultSectionSize(22);
    table_->setAlternatingRowColors(true);
    right->addWidget(table_);
    right->setSizes({520, 260});
    split->addWidget(right);
    split->setSizes({220, 1000});

    connect(list_, &QListWidget::currentRowChanged, this, &ResultsPage::refreshResult);
    connect(zeros_, &QCheckBox::toggled, this, &ResultsPage::refreshResult);
    for (auto* c : {mode_, x_, y_}) connect(c, &QComboBox::currentIndexChanged, this, &ResultsPage::refreshPlot);
    connect(point_, &QSpinBox::valueChanged, this, &ResultsPage::refreshPlot);
    connect(table_, &QTableWidget::currentCellChanged, this, [this](int r) { if (r >= 0) point_->setValue(r + 1); });
    connect(model_, &ProjectModel::resultsChanged, this, &ResultsPage::refreshList);
    connect(model_, &ProjectModel::runFinished, this, [this](int idx) { selectResult(idx); });
    connect(to3d, &QPushButton::clicked, this, [this] {
        if (list_->currentItem()) emit showPointIn3D(list_->currentItem()->data(Qt::UserRole).toInt(), point_->value() - 1);
    });
    connect(csv, &QPushButton::clicked, this, [this] {
        const CaseResult* r = current();
        if (!r) return;
        QString f = QFileDialog::getSaveFileName(this, tr("Экспорт CSV"), QString::fromStdString(r->caseId) + ".csv", "CSV (*.csv)");
        if (f.isEmpty()) return;
        try { model_->engine().exportCsv(*r, f.toStdString()); }
        catch (const std::exception& e) { QMessageBox::warning(this, tr("Экспорт"), QString::fromUtf8(e.what())); }
    });
    connect(vtk, &QPushButton::clicked, this, [this] {
        const CaseResult* r = current();
        int pi = point_->value() - 1;
        if (!r || pi >= int(r->points.size())) return;
        QString d = QFileDialog::getExistingDirectory(this, tr("Папка для .vtu (ParaView)"));
        if (d.isEmpty()) return;
        try { model_->engine().exportVtk(r->points[size_t(pi)], d.toStdString()); }
        catch (const std::exception& e) { QMessageBox::warning(this, tr("Экспорт"), QString::fromUtf8(e.what())); }
    });
}

const CaseResult* ResultsPage::current() const {
    auto* it = list_->currentItem();
    if (!it) return nullptr;
    int i = it->data(Qt::UserRole).toInt();
    return i >= 0 && i < int(model_->results().size()) ? &model_->results()[size_t(i)] : nullptr;
}

void ResultsPage::refreshList() {
    int keep = list_->currentItem() ? list_->currentItem()->data(Qt::UserRole).toInt() : -1;
    list_->blockSignals(true);
    list_->clear();
    const auto& res = model_->results();
    for (int i = 0; i < int(res.size()); ++i) {
        if (res[size_t(i)].caseId == AirfoilPage::kCaseId) continue;
        auto* it = new QListWidgetItem(QString("%1 · %2 · %3 т.").arg(QString::fromStdString(res[size_t(i)].caseId),
                                                                       QString::fromStdString(res[size_t(i)].solverId))
                                           .arg(res[size_t(i)].points.size()));
        it->setData(Qt::UserRole, i);
        list_->addItem(it);
        if (i == keep) list_->setCurrentItem(it);
    }
    list_->blockSignals(false);
    if (!list_->currentItem() && list_->count()) list_->setCurrentRow(0);
    refreshResult();
}

void ResultsPage::selectResult(int idx) {
    for (int r = 0; r < list_->count(); ++r)
        if (list_->item(r)->data(Qt::UserRole).toInt() == idx) list_->setCurrentRow(r);
}

void ResultsPage::refreshResult() {
    const CaseResult* r = current();
    table_->clear();
    table_->setRowCount(0);
    vars_.clear();
    if (!r) { info_->clear(); plot_->clear(); return; }
    // Объединение имён переменных по всем точкам, в порядке появления.
    VarRows rows;
    QStringList computed;
    for (const auto& p : r->points) {
        rows.push_back(pointVariables(p));
        for (const auto& n : computedVariables(p)) if (!computed.contains(n)) computed << n;
    }
    vars_ = shownVariables(rows, zeros_->isChecked(), computed);
    QStringList heads = vars_;
    heads.prepend(tr("Статус"));
    table_->setColumnCount(int(heads.size()));
    table_->setHorizontalHeaderLabels(heads);
    table_->setRowCount(int(rows.size()));
    const char* st[] = {"ок", "не сошлось", "ошибка ввода", "не поддерж.", "отменено", "ошибка"};
    for (int i = 0; i < int(rows.size()); ++i) {
        table_->setItem(i, 0, new QTableWidgetItem(tr(st[std::min(5, int(r->points[size_t(i)].status))])));
        for (auto& [n, v] : rows[size_t(i)])
            if (int col = int(vars_.indexOf(n)); col >= 0) table_->setItem(i, col + 1, new QTableWidgetItem(formatValue(v)));
    }
    table_->resizeColumnsToContents();
    int warn = 0;
    for (const auto& p : r->points) for (const auto& m : p.messages) if (m.level != Message::Level::Info) ++warn;
    info_->setText(tr("Решатель %1, %2 точек, %3 с.%4")
                       .arg(QString::fromStdString(r->solverId)).arg(r->points.size()).arg(r->wallTimeSec, 0, 'f', 2)
                       .arg(warn ? tr("\nПредупреждений: %1 (см. журнал)").arg(warn) : QString()));
    point_->setMaximum(std::max<int>(1, int(r->points.size())));

    // Оси: X — то, что менялось в серии; Y — CL (или тяга для винтов).
    const QString oldX = x_->currentText(), oldY = y_->currentText();
    x_->blockSignals(true);
    y_->blockSignals(true);
    x_->clear(); y_->clear();
    x_->addItems(vars_); y_->addItems(vars_);
    QString defX = vars_.value(0), defY = vars_.contains("CL") ? "CL" : vars_.contains("CL планера") ? "CL планера" : vars_.value(1);
    if (rows.size() > 1)
        for (const auto& n : vars_) {
            double a = 0, b = 0;
            for (auto& [k, v] : rows.front()) if (k == n) a = v;
            for (auto& [k, v] : rows.back()) if (k == n) b = v;
            if (std::abs(a - b) > 1e-12) { defX = n; break; }
        }
    if (r->solverId == "bemt") for (const auto& n : vars_) if (n.startsWith("T ")) { defY = n; break; }
    if (r->solverId == "noise" && vars_.contains("noise_dBA")) defY = "noise_dBA";
    x_->setCurrentText(vars_.contains(oldX) ? oldX : defX);
    y_->setCurrentText(vars_.contains(oldY) ? oldY : defY);
    x_->blockSignals(false);
    y_->blockSignals(false);
    if (r->solverId == "noise" && r->points.size() == 1 && mode_->currentIndex() == 0) {
        QSignalBlocker b(mode_);
        mode_->setCurrentIndex(3);   // одна точка шума: сразу спектр
    }
    if (r->solverId == "flutter" && r->points.size() == 1 && mode_->currentIndex() == 0) {
        QSignalBlocker b(mode_);
        mode_->setCurrentIndex(5);   // одна точка флаттера: сразу V–g
    }
    refreshPlot();
}

void ResultsPage::setPlotMode(int mode, const QString& x, const QString& y) {
    mode_->setCurrentIndex(mode);
    if (!x.isEmpty()) x_->setCurrentText(x);
    if (!y.isEmpty()) y_->setCurrentText(y);
    refreshPlot();
}

void ResultsPage::refreshPlot() {
    plot_->clear();
    plot_->setLogX(false);
    const CaseResult* r = current();
    const int mode = mode_->currentIndex();
    x_->setEnabled(mode == 0);
    y_->setEnabled(mode == 0 || mode == 1);
    if (!r || r->points.empty()) return;
    const int pi = std::min(point_->value() - 1, int(r->points.size()) - 1);
    if (mode == 0) {
        const QString xn = x_->currentText(), yn = y_->currentText();
        PlotSeries s;
        s.name = yn;
        for (const auto& p : r->points) {
            double xv = qQNaN(), yv = qQNaN();
            for (auto& [n, v] : pointVariables(p)) { if (n == xn) xv = v; if (n == yn) yv = v; }
            if (std::isfinite(xv)) s.pts.push_back({xv, yv});
        }
        plot_->setTitle(QString("%1 — %2").arg(QString::fromStdString(r->caseId), yn));
        plot_->setAxisLabels(xn, yn);
        plot_->addSeries(s);
    } else if (mode == 1) {
        const auto& p = r->points[size_t(pi)];
        // Y-переключатель здесь выбирает величину по размаху.
        static const QStringList kSpan{"cl", "c·cl, м", "Re", "Q (перерез.), Н", "Mизг, Н·м", "Mкр, Н·м", "Γ, м²/с"};
        if (y_->count() != kSpan.size() || y_->itemText(0) != kSpan[0]) {
            y_->blockSignals(true);
            y_->clear();
            y_->addItems(kSpan);
            y_->blockSignals(false);
        }
        const int k = y_->currentIndex();
        // physics отдаёт половины отдельно: "<id>" (правая, s ≥ 0) и "<id>:left" (левая, s < 0).
        // Одна поверхность — одна серия и один цвет: половины склеиваются по s.
        std::vector<QString> order;
        std::map<QString, PlotSeries> bySurf;
        for (const auto& sl : p.spanLoads) {
            QString id = QString::fromStdString(sl.surfaceId);
            if (id.endsWith(":left")) id.chop(5);
            if (!bySurf.count(id)) { order.push_back(id); bySurf[id].name = id; }
            PlotSeries& s = bySurf[id];
            for (size_t i = 0; i < sl.y.size(); ++i) {
                auto at = [&](const std::vector<double>& v) { return i < v.size() ? v[i] : qQNaN(); };
                double val = k == 0 ? at(sl.cl) : k == 1 ? at(sl.chord) * at(sl.cl) : k == 2 ? at(sl.Re)
                           : k == 3 ? at(sl.shear) : k == 4 ? at(sl.bendingMoment) : k == 5 ? at(sl.torsion) : at(sl.circulation);
                s.pts.push_back({sl.y[i], val});
            }
        }
        for (const auto& id : order) {
            PlotSeries& s = bySurf[id];
            std::stable_sort(s.pts.begin(), s.pts.end(), [](const QPointF& a, const QPointF& b) { return a.x() < b.x(); });
            s.markers = false;
            plot_->addSeries(s);
        }
        plot_->setTitle(tr("По размаху, точка %1 (α = %2°)").arg(pi + 1).arg(p.condition.alphaDeg));
        plot_->setAxisLabels(tr("вдоль панели, м"), y_->currentText());
        if (p.spanLoads.empty()) plot_->setPlaceholder(tr("Решатель не выдал распределений по размаху"));
    } else if (mode == 3) {
        // physics "noise": линии noise_spectrum (тоны) и noise_spectrum_broadband (1/3-октавы), points.x = f, scalar = SPL
        const auto& p = r->points[size_t(pi)];
        for (const auto& l : p.lines) {
            if (l.name.rfind("noise_spectrum", 0) != 0) continue;
            PlotSeries s;
            const bool tones = l.name == "noise_spectrum";
            s.name = tones ? tr("тоны BPF") : tr("широкополосный");
            // тоны ниже 0 дБ (порог слышимости; у оси винта — математический ноль) не показываются
            for (size_t i = 0; i < l.points.size(); ++i) {
                const double L = i < l.scalar.size() ? l.scalar[i] : l.points[i].z;
                if (L >= 0 || !tones) s.pts.push_back({l.points[i].x, L});
            }
            if (s.pts.isEmpty()) continue;
            s.lines = !tones;
            s.stems = tones;
            plot_->addSeries(s);
        }
        plot_->setLogX(true);
        const auto oa = p.scalars.find("noise_OASPL_dB"), da = p.scalars.find("noise_dBA"), dd = p.scalars.find("noise_distance_m");
        plot_->setTitle(oa != p.scalars.end() && da != p.scalars.end()
                            ? tr("Спектр шума, точка %1: %2 м под аппаратом, OASPL %3 дБ, %4 дБА")
                                  .arg(pi + 1).arg(dd != p.scalars.end() ? dd->second : 0, 0, 'g', 3)
                                  .arg(oa->second, 0, 'f', 1).arg(da->second, 0, 'f', 1)
                            : tr("Спектр шума, точка %1").arg(pi + 1));
        plot_->setAxisLabels(tr("частота, Гц"), tr("SPL, дБ (20 мкПа)"));
        if (plot_->series().isEmpty()) plot_->setPlaceholder(tr("Нет спектра: выберите решатель «Шум винтов»"));
    } else if (mode == 4) {
        const auto& p = r->points[size_t(pi)];
        PlotSeries s;
        s.name = "OASPL";
        const std::string pre = "noise_OASPL_dB_phi";
        for (const auto& [n, v] : p.scalars)
            if (n.rfind(pre, 0) == 0) s.pts.push_back({std::atof(n.c_str() + pre.size()), v});
        std::sort(s.pts.begin(), s.pts.end(), [](const QPointF& a, const QPointF& b) { return a.x() < b.x(); });
        if (!s.pts.isEmpty()) plot_->addSeries(s);
        plot_->setTitle(tr("Направленность шума, точка %1 (0° — вниз, 90° — вперёд, 180° — вверх)").arg(pi + 1));
        plot_->setAxisLabels(tr("угол φ, °"), tr("OASPL, дБ"));
        if (s.pts.isEmpty()) plot_->setPlaceholder(tr("Нет диаграммы направленности: выберите решатель «Шум винтов»"));
    } else if (mode == 5 || mode == 6) {
        // physics "flutter" (CONTRACT, PR 51): линии flutter_zeta:<половина>:<вариант>:<форма> и flutter_freq:…,
        // points.x = V TAS, м/с; points.y = ζ (демпфирование) или f, Гц. Флаттер — где ζ форм переходит через 0.
        const auto& p = r->points[size_t(pi)];
        const std::string pre = mode == 5 ? "flutter_zeta:" : "flutter_freq:";
        for (const auto& l : p.lines) {
            if (l.name.rfind(pre, 0) != 0) continue;
            PlotSeries s;
            s.name = QString::fromStdString(l.name.substr(pre.size()));
            for (const auto& q : l.points) s.pts.push_back({q.x, q.y});
            s.markers = false;
            plot_->addSeries(s);
        }
        auto sc = [&](const char* k) { auto it = p.scalars.find(k); return it == p.scalars.end() ? qQNaN() : it->second; };
        const double vf = sc("flutter_V_TAS"), ve = sc("flutter_V_EAS"), vd = sc("flutter_VD_EAS"), vnone = sc("flutter_none_below_V_TAS");
        QString head = mode == 5 ? tr("Флаттер V–g") : tr("Флаттер V–f");
        if (std::isfinite(vf)) head += tr(": V флаттера %1 м/с TAS (%2 EAS)").arg(vf, 0, 'f', 1).arg(ve, 0, 'f', 1);
        else if (std::isfinite(vnone)) head += tr(": флаттера нет до %1 м/с TAS").arg(vnone, 0, 'f', 1);
        if (std::isfinite(vd)) head += tr(", V_D %1 м/с EAS").arg(vd, 0, 'f', 1);
        plot_->setTitle(head);
        plot_->setAxisLabels(tr("V, м/с TAS"), mode == 5 ? tr("демпфирование ζ (< 0 — флаттер)") : tr("частота f, Гц"));
        if (plot_->series().isEmpty()) plot_->setPlaceholder(tr("Нет графиков флаттера: выберите решатель «flutter»"));
    } else {
        const auto& p = r->points[size_t(pi)];
        for (const auto& rr : p.rotors) {
            PlotSeries s;
            s.name = QString::fromStdString(rr.rotorId);
            for (size_t i = 0; i < rr.rR.size() && i < rr.dTdr.size(); ++i) s.pts.push_back({rr.rR[i], rr.dTdr[i]});
            plot_->addSeries(s);
        }
        plot_->setTitle(tr("Тяга по радиусу, точка %1").arg(pi + 1));
        plot_->setAxisLabels("r/R", tr("dT/dr, Н/м"));
        if (p.rotors.empty()) plot_->setPlaceholder(tr("В этой точке нет результатов по винтам"));
    }
    if (mode != 1 && y_->count() != vars_.size()) {  // вернуть список величин после режима «по размаху»
        y_->blockSignals(true);
        y_->clear();
        y_->addItems(vars_);
        y_->setCurrentText(vars_.contains("CL") ? "CL" : "CL планера");
        y_->blockSignals(false);
    }
    for (int c = 0; c < table_->rowCount(); ++c)
        if (auto* it = table_->item(c, 0)) it->setBackground(c == pi ? QColor("#cce3fd") : QBrush());
}

// ---------------- FieldsPage ----------------

FieldsPage::FieldsPage(ProjectModel* model, QWidget* parent) : QWidget(parent), model_(model) {
    auto* lay = new QHBoxLayout(this);
    lay->setContentsMargins(4, 4, 4, 4);
    auto* side = new QWidget;
    side->setMaximumWidth(280);
    auto* sv = new QVBoxLayout(side);
    sv->setContentsMargins(0, 0, 0, 0);
    title_ = new QLabel(tr("Геометрия"));
    title_->setWordWrap(true);
    sv->addWidget(title_);
    auto* g = new QGroupBox(tr("Поле"));
    auto* f = new QFormLayout(g);
    field_ = new QComboBox;
    cmap_ = new QComboBox;
    cmap_->addItems({tr("Расходящаяся (0 — серый)"), tr("Последовательная"), tr("Радуга (как в ANSYS)")});
    lo_ = new QDoubleSpinBox;
    hi_ = new QDoubleSpinBox;
    for (auto* s : {lo_, hi_}) { s->setRange(-1e9, 1e9); s->setDecimals(4); }
    auto* autoR = new QPushButton(tr("Авто"));
    f->addRow(tr("Величина"), field_);
    f->addRow(tr("Шкала"), cmap_);
    f->addRow(tr("min"), lo_);
    f->addRow(tr("max"), hi_);
    f->addRow(autoR);
    sv->addWidget(g);
    auto* gv = new QGroupBox(tr("Вид"));
    auto* vv = new QVBoxLayout(gv);
    geom_ = new QCheckBox(tr("Модель из геометрии"));
    geom_->setChecked(true);
    cad_ = new QCheckBox(tr("CAD-оболочка (STL тела)"));
    wire_ = new QCheckBox(tr("Сетка (рёбра)"));
    for (auto* c : {geom_, cad_, wire_}) vv->addWidget(c);
    auto* views = new QHBoxLayout;
    const std::pair<const char*, Viewer3D::View> vs[] = {{"Изо", Viewer3D::View::Iso}, {"Спереди", Viewer3D::View::Front},
                                                          {"Сбоку", Viewer3D::View::Side}, {"Сверху", Viewer3D::View::Top}};
    for (auto& [n, v] : vs) {
        auto* b = new QPushButton(tr(n));
        b->setMaximumWidth(64);
        views->addWidget(b);
        Viewer3D::View vw = v;
        connect(b, &QPushButton::clicked, this, [this, vw] { viewer_->setView(vw); });
    }
    vv->addLayout(views);
    auto* shot = new QPushButton(tr("Снимок PNG..."));
    vv->addWidget(shot);
    sv->addWidget(gv);
    sv->addWidget(new QLabel(tr("Слои")));
    layers_ = new QListWidget;
    sv->addWidget(layers_, 1);
    auto* help = new QLabel(tr("ЛКМ — вращать, ПКМ — сдвиг, колесо — масштаб, двойной щелчок — показать всё."));
    help->setWordWrap(true);
    sv->addWidget(help);
    lay->addWidget(side);
    viewer_ = new Viewer3D;
    lay->addWidget(viewer_, 1);

    connect(field_, &QComboBox::currentTextChanged, this, [this](const QString& s) {
        if (!syncing_) viewer_->setScalar(s == tr("(нет)") ? QString() : s);
    });
    connect(cmap_, &QComboBox::currentIndexChanged, this, [this](int i) { viewer_->setColorMap(ColorMap(i)); });
    connect(autoR, &QPushButton::clicked, viewer_, &Viewer3D::setAutoRange);
    for (auto* s : {lo_, hi_})
        connect(s, &QDoubleSpinBox::editingFinished, this, [this] { viewer_->setRange(lo_->value(), hi_->value()); });
    connect(viewer_, &Viewer3D::rangeChanged, this, [this](double lo, double hi) {
        QSignalBlocker a(lo_), b(hi_);
        lo_->setValue(lo);
        hi_->setValue(hi);
    });
    connect(viewer_, &Viewer3D::layersChanged, this, &FieldsPage::refreshLayers);
    connect(layers_, &QListWidget::itemChanged, this, [this](QListWidgetItem* it) {
        viewer_->setLayerVisible(it->text(), it->checkState() == Qt::Checked);
        refreshScalars();
    });
    connect(wire_, &QCheckBox::toggled, viewer_, &Viewer3D::setWireframe);
    connect(cad_, &QCheckBox::toggled, this, &FieldsPage::reloadCad);
    connect(geom_, &QCheckBox::toggled, this, &FieldsPage::rebuildGeometry);
    connect(shot, &QPushButton::clicked, this, [this] {
        QString f = QFileDialog::getSaveFileName(this, tr("Снимок 3D"), "view3d.png", "PNG (*.png)");
        if (!f.isEmpty()) viewer_->grabFramebuffer().save(f);
    });
    auto resetGeom = [this] {
        viewer_->clearGroup("results");
        cond_.reset();
        title_->setText(tr("Геометрия (без результатов)"));
        rebuildGeometry();
        reloadCad();
        viewer_->fitAll();
    };
    connect(model_, &ProjectModel::projectReset, this, resetGeom);
    connect(model_, &ProjectModel::aircraftChanged, this, &FieldsPage::rebuildGeometry);
    resetGeom();
}

void FieldsPage::rebuildGeometry() {
    viewer_->clearGroup("geometry");
    if (!geom_->isChecked()) return;
    // Узлы в положении показываемой точки (наклон винтов, поворотное крыло); без точки — крейсер.
    for (const auto& m : aircraftMeshes(model_->aircraft(), cond_ ? &*cond_ : nullptr)) {
        FieldMesh mm = m;
        mm.pointScalars.clear();
        const bool rotor = m.name.rfind("rotor:", 0) == 0;
        viewer_->addMesh("geometry", mm, rotor ? QColor("#f47230") : QColor("#9db4cc"), rotor ? 0.45f : 1.0f);
    }
}

void FieldsPage::highlightElement(const QString& layer) {
    viewer_->clearGroup("highlight");
    if (!layer.isEmpty() && !geom_->isChecked())
        for (const auto& m : aircraftMeshes(model_->aircraft(), cond_ ? &*cond_ : nullptr)) {
            const QString n = QString::fromStdString(m.name);
            if (n != layer && !n.startsWith(layer + "_")) continue;
            FieldMesh mm = m;
            mm.pointScalars.clear();
            viewer_->addMesh("highlight", mm, QColor("#f2a600"), 0.55f);
        }
    viewer_->setHighlight(layer);
}

void FieldsPage::reloadCad() {
    viewer_->clearGroup("cad");
    if (!cad_->isChecked()) return;
    for (const auto& b : model_->aircraft().bodies) {
        if (b.meshFile.empty()) continue;
        QString path = model_->resolvePath(b.meshFile);
        StlMesh m = loadStl(path);
        if (!m.error.isEmpty()) { emit model_->log(1, m.error); continue; }
        emit model_->log(0, tr("CAD %1: %2 треугольников").arg(QFileInfo(path).fileName()).arg(m.triangles()));
        viewer_->addStl("cad", "CAD " + QString::fromStdString(b.id), m, QColor("#c9c9c9"), geom_->isChecked() ? 0.35f : 1.0f);
    }
}

void FieldsPage::showPoint(int ri, int pi) {
    const auto& res = model_->results();
    if (ri < 0 || ri >= int(res.size()) || pi < 0 || pi >= int(res[size_t(ri)].points.size())) return;
    const auto& p = res[size_t(ri)].points[size_t(pi)];
    viewer_->clearGroup("results");
    viewer_->clearGroup("highlight");
    for (const auto& fm : p.fields) viewer_->addMesh("results", fm, QColor("#9db4cc"));
    // Цвет линии — по её имени (одно имя = один слой и один цвет); следы — нейтральным серым.
    std::map<std::string, int> lineColor;
    for (const auto& l : p.lines) {
        if (isPlotOnlyLine(l.name)) continue;   // спектры — график на вкладке «Результаты», не геометрия
        const bool wake = l.name.rfind("wake", 0) == 0;
        if (!wake && !lineColor.count(l.name)) { const int n = int(lineColor.size()); lineColor[l.name] = n; }
        viewer_->addPolyline("results", l, wake ? QColor("#6b6b6b") : PlotWidget::paletteColor(lineColor[l.name] % 7));
    }
    cond_ = p.condition;
    // Поля результатов заменяют однотонную модель тех же узлов: модель показываем, только если полей нет.
    {
        QSignalBlocker b(geom_);
        geom_->setChecked(p.fields.empty());
    }
    rebuildGeometry();
    title_->setText(tr("%1 · точка %2: α = %3°, V = %4 м/с")
                        .arg(QString::fromStdString(res[size_t(ri)].caseId)).arg(pi + 1)
                        .arg(p.condition.alphaDeg).arg(p.condition.airspeed));
    refreshScalars();
    // Величина по умолчанию: давление (Cp у заглушки и panel2d, dCp у vlm/coupled), затем тяга диска,
    // затем шум на земле (дБА, noise), затем любая.
    QStringList sc = viewer_->availableScalars();
    sc.removeAll("upper");
    bool picked = false;
    for (const char* n : {"Cp", "dCp", "dT/dr", "cl_strip", "Gamma", "dBA", "OASPL_dB"})   // ячейковые идут с суффиксом « (яч.)»
        for (const QString& c : {QString(n), QString(n) + tr(" (яч.)")})
            if (!picked && sc.contains(c)) {
                field_->setCurrentText(c);
                picked = true;
                // уровни шума — величина одного знака: последовательная шкала, а не расходящаяся от нуля
                if (QString(n) == "dBA" || QString(n) == "OASPL_dB") cmap_->setCurrentIndex(1);
            }
    if (!picked && !sc.isEmpty()) field_->setCurrentText(sc.front());
    viewer_->setScalar(field_->currentText() == tr("(нет)") ? QString() : field_->currentText());
    viewer_->fitAll();
}

void FieldsPage::refreshLayers() {
    QSignalBlocker b(layers_);
    layers_->clear();
    for (const auto& n : viewer_->layerNames()) {
        auto* it = new QListWidgetItem(n);
        it->setFlags(Qt::ItemIsEnabled | Qt::ItemIsUserCheckable);
        it->setCheckState(viewer_->layerVisible(n) ? Qt::Checked : Qt::Unchecked);
        layers_->addItem(it);
    }
    refreshScalars();
}

void FieldsPage::refreshScalars() {
    syncing_ = true;
    QString cur = field_->currentText();
    field_->clear();
    field_->addItem(tr("(нет)"));
    for (const auto& s : viewer_->availableScalars())
        if (s != "upper") field_->addItem(s);
    int i = field_->findText(cur);
    field_->setCurrentIndex(i >= 0 ? i : 0);
    syncing_ = false;
}

}  // namespace vtol::gui
