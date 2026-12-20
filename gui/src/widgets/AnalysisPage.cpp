#include "AnalysisPage.h"

#include <QComboBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QListWidget>
#include <QProgressBar>
#include <QSet>
#include <QSpinBox>
#include <QSplitter>
#include <QTabWidget>
#include <QTableWidget>
#include <QVBoxLayout>
#include <cmath>

#include "ProjectModel.h"
#include "ReportExport.h"
#include "widgets/PlotWidget.h"
#include "widgets/ResultsPage.h"
#include "widgets/TableUtil.h"
#include "vtol/core/report.hpp"

namespace vtol::gui {

namespace {
QTableWidget* readOnlyTable(const QStringList& h) {
    auto* t = makeTable(h);
    t->setEditTriggers(QAbstractItemView::NoEditTriggers);
    t->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    t->horizontalHeader()->setStretchLastSection(true);
    return t;
}
void fillScalars(QTableWidget* t, const PointResult& p, const std::string& prefix, const std::string& skipPrefix = {}) {
    t->setRowCount(0);
    for (const auto& [k, v] : p.scalars) {
        if (k.rfind(prefix, 0) != 0 || (!skipPrefix.empty() && k.rfind(skipPrefix, 0) == 0)) continue;
        const int r = t->rowCount();
        t->insertRow(r);
        setCell(t, r, 0, QString::fromStdString(k));
        setCell(t, r, 1, formatValue(v));
    }
}
}  // namespace

bool AnalysisPage::hasData(Tab t, const PointResult& p) {
    switch (t) {
        case Time:
            return !core::timeSeriesNames(p).empty() || core::reportChartHasData(core::trajectoryChart(p));
        case Uncertainty: return !core::uncertaintyRows(p).empty();
        case Loads:
            if (core::reportChartHasData(core::vnChart(p))) return true;
            for (const auto& s : p.spanLoads)
                if (!s.shear.empty() || !s.bendingMoment.empty()) return true;
            return false;
        case Noise:
            return core::reportChartHasData(core::noiseSpectrumChart(p)) || core::reportChartHasData(core::noiseDirectivityChart(p));
        default: return false;
    }
}

AnalysisPage::AnalysisPage(ProjectModel* model, QWidget* parent) : QWidget(parent), model_(model) {
    tabs_ = new QTabWidget;
    auto* lay = new QVBoxLayout(this);
    lay->setContentsMargins(0, 0, 0, 0);
    lay->addWidget(tabs_);

    // ---- движение по времени ----
    {
        auto* body = new QSplitter(Qt::Horizontal);
        channels_ = new QListWidget;
        channels_->setSelectionMode(QAbstractItemView::ExtendedSelection);
        channels_->setToolTip(tr("Величины расчёта по времени (линии ts:*). Ctrl — несколько: на одной оси сравнивайте величины одной размерности."));
        channels_->setMaximumWidth(220);
        auto* plots = new QSplitter(Qt::Vertical);
        timePlot_ = new PlotWidget;
        trajPlot_ = new PlotWidget;
        plots->addWidget(timePlot_);
        plots->addWidget(trajPlot_);
        body->addWidget(channels_);
        body->addWidget(plots);
        body->setStretchFactor(1, 1);
        tabs_->addTab(makeTab(Time, body), tr("Движение (6DOF)"));
        connect(channels_, &QListWidget::itemSelectionChanged, this, [this] { if (!syncing_) refreshTime(); });
    }
    // ---- погрешности ----
    {
        auto* body = new QSplitter(Qt::Vertical);
        uncTable_ = readOnlyTable({tr("Величина"), tr("Номинал"), tr("Среднее"), tr("σ"), tr("σ/|номинал|"), tr("p05"), tr("p95"),
                                   tr("Главный вклад")});
        uncTable_->setSelectionMode(QAbstractItemView::SingleSelection);
        shareTable_ = readOnlyTable({tr("Вход"), tr("Доля дисперсии"), tr("%")});
        body->addWidget(uncTable_);
        body->addWidget(shareTable_);
        tabs_->addTab(makeTab(Uncertainty, body), tr("Погрешности"));
        connect(uncTable_, &QTableWidget::itemSelectionChanged, this, [this] { if (!syncing_) refreshShares(); });
    }
    // ---- нагрузки ----
    {
        auto* body = new QWidget;
        auto* v = new QVBoxLayout(body);
        v->setContentsMargins(0, 0, 0, 0);
        auto* row = new QHBoxLayout;
        row->addWidget(new QLabel(tr("По размаху:")));
        spanQ_ = new QComboBox;
        spanQ_->addItems({tr("Перерезывающая сила Q, Н"), tr("Изгибающий момент Mизг, Н·м"), tr("Крутящий момент Mкр, Н·м"), tr("cl"),
                          tr("c·cl, м")});
        row->addWidget(spanQ_);
        row->addStretch(1);
        v->addLayout(row);
        auto* sp = new QSplitter(Qt::Horizontal);
        auto* plots = new QSplitter(Qt::Vertical);
        spanPlot_ = new PlotWidget;
        vnPlot_ = new PlotWidget;
        plots->addWidget(spanPlot_);
        plots->addWidget(vnPlot_);
        loadsTable_ = readOnlyTable({tr("Величина"), tr("Значение")});
        sp->addWidget(plots);
        sp->addWidget(loadsTable_);
        sp->setStretchFactor(0, 3);
        sp->setStretchFactor(1, 2);
        v->addWidget(sp, 1);
        tabs_->addTab(makeTab(Loads, body), tr("Нагрузки"));
        connect(spanQ_, &QComboBox::currentIndexChanged, this, [this] { if (!syncing_) refreshLoads(); });
    }
    // ---- шум ----
    {
        auto* sp = new QSplitter(Qt::Horizontal);
        auto* plots = new QSplitter(Qt::Vertical);
        specPlot_ = new PlotWidget;
        dirPlot_ = new PlotWidget;
        plots->addWidget(specPlot_);
        plots->addWidget(dirPlot_);
        noiseTable_ = readOnlyTable({tr("Величина"), tr("Значение")});
        sp->addWidget(plots);
        sp->addWidget(noiseTable_);
        sp->setStretchFactor(0, 3);
        sp->setStretchFactor(1, 2);
        tabs_->addTab(makeTab(Noise, sp), tr("Шум"));
    }

    connect(model_, &ProjectModel::resultsChanged, this, &AnalysisPage::refreshSources);
    connect(model_, &ProjectModel::runFinished, this, &AnalysisPage::refreshSources);
    connect(model_, &ProjectModel::projectReset, this, &AnalysisPage::refreshSources);
    refreshSources();
}

QWidget* AnalysisPage::makeTab(Tab t, QWidget* body) {
    auto* w = new QWidget;
    auto* v = new QVBoxLayout(w);
    auto* row = new QHBoxLayout;
    row->addWidget(new QLabel(tr("Случай:")));
    src_[t] = new QComboBox;
    src_[t]->setMinimumWidth(260);
    row->addWidget(src_[t]);
    row->addWidget(new QLabel(tr("Точка:")));
    pt_[t] = new QSpinBox;
    pt_[t]->setRange(1, 1);
    row->addWidget(pt_[t]);
    row->addStretch(1);
    v->addLayout(row);
    info_[t] = new QLabel;
    info_[t]->setWordWrap(true);
    v->addWidget(info_[t]);
    v->addWidget(body, 1);
    connect(src_[t], &QComboBox::currentIndexChanged, this, [this, t] {
        if (syncing_) return;
        const int ri = src_[t]->currentData().toInt();
        const auto& rs = model_->results();
        int n = ri >= 0 && size_t(ri) < rs.size() ? int(rs[size_t(ri)].points.size()) : 1;
        syncing_ = true;
        pt_[t]->setRange(1, std::max(1, n));
        // первая точка с данными
        if (ri >= 0 && size_t(ri) < rs.size())
            for (int i = 0; i < n; ++i)
                if (hasData(t, rs[size_t(ri)].points[size_t(i)])) { pt_[t]->setValue(i + 1); break; }
        syncing_ = false;
        refresh(t);
    });
    connect(pt_[t], &QSpinBox::valueChanged, this, [this, t] { if (!syncing_) refresh(t); });
    return w;
}

void AnalysisPage::refreshSources() {
    const auto& rs = model_->results();
    for (int t = 0; t < TabCount; ++t) {
        const QString was = src_[t]->currentText();
        syncing_ = true;
        src_[t]->clear();
        for (size_t i = 0; i < rs.size(); ++i) {
            bool any = false;
            for (const auto& p : rs[i].points) any = any || hasData(Tab(t), p);
            if (any)
                src_[t]->addItem(QString("%1 [%2]").arg(QString::fromStdString(rs[i].caseId), QString::fromStdString(rs[i].solverId)), int(i));
        }
        syncing_ = false;
        const int keep = src_[t]->findText(was);
        // последний посчитанный — обычно тот, что нужен
        if (src_[t]->count()) {
            src_[t]->setCurrentIndex(-1);
            src_[t]->setCurrentIndex(keep >= 0 ? keep : src_[t]->count() - 1);
        } else {
            refresh(Tab(t));
        }
    }
}

const PointResult* AnalysisPage::currentPoint(Tab t) const {
    const int ri = src_[t]->currentData().toInt();
    const auto& rs = model_->results();
    if (src_[t]->currentIndex() < 0 || ri < 0 || size_t(ri) >= rs.size()) return nullptr;
    const int pi = pt_[t]->value() - 1;
    if (pi < 0 || size_t(pi) >= rs[size_t(ri)].points.size()) return nullptr;
    return &rs[size_t(ri)].points[size_t(pi)];
}

void AnalysisPage::refresh(Tab t) {
    switch (t) {
        case Time: refreshTime(); break;
        case Uncertainty: refreshUncertainty(); break;
        case Loads: refreshLoads(); break;
        case Noise: refreshNoise(); break;
        default: break;
    }
}

void AnalysisPage::refreshTime() {
    const PointResult* p = currentPoint(Time);
    const auto names = p ? core::timeSeriesNames(*p) : std::vector<std::string>{};
    // список каналов: сохранить выбор, если имена те же
    QStringList sel;
    for (auto* it : channels_->selectedItems()) sel << it->text();
    QStringList now;
    for (const auto& n : names) now << QString::fromStdString(n);
    QStringList old;
    for (int i = 0; i < channels_->count(); ++i) old << channels_->item(i)->text();
    if (old != now) {
        syncing_ = true;
        channels_->clear();
        channels_->addItems(now);
        syncing_ = false;
        sel.clear();
    }
    if (sel.isEmpty() && channels_->count()) {
        // по умолчанию — высота (если есть), иначе первая величина
        const auto found = channels_->findItems("height_m", Qt::MatchExactly);
        syncing_ = true;
        (found.isEmpty() ? channels_->item(0) : found.first())->setSelected(true);
        syncing_ = false;
        for (auto* it : channels_->selectedItems()) sel << it->text();
    }
    std::vector<std::string> pick;
    for (const auto& s : sel) pick.push_back(s.toStdString());
    if (p) {
        fillPlot(timePlot_, core::timeSeriesChart(*p, pick));
        fillPlot(trajPlot_, core::trajectoryChart(*p));
    } else {
        timePlot_->clear();
        trajPlot_->clear();
        timePlot_->setTitle({});
        trajPlot_->setTitle({});
        timePlot_->setPlaceholder(tr("Нет расчёта по времени: выберите решатель «sim6dof» на вкладке «Режимы»"));
    }
    // единицы по суффиксу: на одной оси — одна размерность
    QSet<QString> units;
    for (const auto& s : sel) units.insert(s.section('_', -1));
    QString text;
    if (p && !names.empty()) {
        for (const auto& l : p->lines)
            if (l.name.rfind("ts:", 0) == 0 && !l.points.empty()) {
                text = tr("Время расчёта: %1 … %2 с, %3 отсчётов.").arg(l.points.front().x).arg(l.points.back().x).arg(l.points.size());
                break;
            }
        if (units.size() > 1) text += tr(" Выбраны величины разной размерности (%1) — их шкалы несравнимы, лучше смотреть по одной.")
                                          .arg(QStringList(units.values()).join(", "));
    } else if (!p) {
        text = tr("Здесь показываются расчёты по времени (решатель sim6dof и др.): высота, скорость, углы, мощность и траектория.");
    }
    info_[Time]->setText(text);
}

void AnalysisPage::refreshUncertainty() {
    const PointResult* p = currentPoint(Uncertainty);
    const auto rows = p ? core::uncertaintyRows(*p) : std::vector<core::UncertaintyRow>{};
    syncing_ = true;
    uncTable_->setRowCount(int(rows.size()));
    for (int r = 0; r < int(rows.size()); ++r) {
        const auto& u = rows[size_t(r)];
        setCell(uncTable_, r, 0, QString::fromStdString(u.quantity));
        int c = 1;
        for (double v : {u.nominal, u.mean, u.sd}) setCell(uncTable_, r, c++, formatValue(v));
        setCell(uncTable_, r, c++, u.nominal != 0 && std::isfinite(u.sd) ? QString::number(100 * u.sd / std::abs(u.nominal), 'g', 3) + " %" : "—");
        for (double v : {u.p05, u.p95}) setCell(uncTable_, r, c++, formatValue(v));
        setCell(uncTable_, r, c, u.shares.empty() ? "—"
                                                  : QString("%1 (%2 %)").arg(QString::fromStdString(u.shares[0].first))
                                                        .arg(100 * u.shares[0].second, 0, 'g', 3));
    }
    if (!rows.empty()) uncTable_->selectRow(0);
    syncing_ = false;
    info_[Uncertainty]->setText(p ? tr("σ — стандартное отклонение (≈ 2 из 3 значений в пределах номинал ± σ); между p05 и p95 лежат 90 % "
                                       "возможных значений. Доли дисперсии показывают, что уточнять в первую очередь.")
                                  : tr("Нет оценки погрешности: запустите решатель «Чувствительность и неопределённость» (uncertainty)."));
    refreshShares();
}

void AnalysisPage::refreshShares() {
    const PointResult* p = currentPoint(Uncertainty);
    shareTable_->setRowCount(0);
    if (!p) return;
    const auto rows = core::uncertaintyRows(*p);
    const int r = uncTable_->currentRow();
    if (r < 0 || size_t(r) >= rows.size()) return;
    const auto& u = rows[size_t(r)];
    shareTable_->setRowCount(int(u.shares.size()));
    for (int i = 0; i < int(u.shares.size()); ++i) {
        setCell(shareTable_, i, 0, QString::fromStdString(u.shares[size_t(i)].first));
        auto* bar = new QProgressBar;
        bar->setRange(0, 1000);
        bar->setValue(int(std::lround(1000 * std::clamp(u.shares[size_t(i)].second, 0.0, 1.0))));
        bar->setTextVisible(false);
        shareTable_->setCellWidget(i, 1, bar);
        setCell(shareTable_, i, 2, QString::number(100 * u.shares[size_t(i)].second, 'g', 3));
    }
}

void AnalysisPage::refreshLoads() {
    const PointResult* p = currentPoint(Loads);
    static const core::SpanQuantity q[] = {core::SpanQuantity::Shear, core::SpanQuantity::Bending, core::SpanQuantity::Torsion,
                                           core::SpanQuantity::Cl, core::SpanQuantity::CCl};
    if (p) {
        fillPlot(spanPlot_, core::spanLoadChart(*p, q[std::clamp(spanQ_->currentIndex(), 0, 4)]));
        fillPlot(vnPlot_, core::vnChart(*p));
        fillScalars(loadsTable_, *p, "loads_");
    } else {
        spanPlot_->clear();
        vnPlot_->clear();
        spanPlot_->setTitle({});
        vnPlot_->setTitle({});
        loadsTable_->setRowCount(0);
        spanPlot_->setPlaceholder(tr("Нет нагрузок: выберите решатель «Нагрузки на конструкцию» (loads)"));
    }
    info_[Loads]->setText(p ? tr("Знаки по physics/loads.hpp: Q > 0 — подъёмная сила вверх, Mизг > 0 — «конец вверх», Mкр > 0 — на кабрирование. "
                                 "Левая половина — отрицательные координаты.")
                            : QString());
}

void AnalysisPage::refreshNoise() {
    const PointResult* p = currentPoint(Noise);
    if (p) {
        fillPlot(specPlot_, core::noiseSpectrumChart(*p));
        fillPlot(dirPlot_, core::noiseDirectivityChart(*p));
        fillScalars(noiseTable_, *p, "noise_", "noise_OASPL_dB_phi");
        const auto da = p->scalars.find("noise_dBA");
        const auto dd = p->scalars.find("noise_distance_m");
        info_[Noise]->setText(da != p->scalars.end()
                                  ? tr("Уровень %1 дБА на %2 м под аппаратом. Тоны — Фокс Уильямс–Хокингс по BEMT, широкополосный — по Пеггу.")
                                        .arg(da->second, 0, 'f', 1).arg(dd != p->scalars.end() ? dd->second : 0, 0, 'g', 3)
                                  : QString());
    } else {
        specPlot_->clear();
        dirPlot_->clear();
        specPlot_->setTitle({});
        dirPlot_->setTitle({});
        noiseTable_->setRowCount(0);
        specPlot_->setPlaceholder(tr("Нет шума: выберите решатель «Шум винтов» (noise)"));
        info_[Noise]->setText(QString());
    }
}

}  // namespace vtol::gui
