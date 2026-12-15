#include "widgets/AirfoilPage.h"

#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QGridLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QPushButton>
#include <QVBoxLayout>
#include <set>

#include "MeshBuilder.h"
#include "ProjectModel.h"
#include "widgets/PlotWidget.h"

namespace vtol::gui {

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
    a0_ = mk(-30, 30, 1, -6, 1);
    a1_ = mk(-30, 40, 1, 18, 1);
    da_ = mk(0.05, 5, 2, 0.5, 0.25);
    cpA_ = mk(-20, 30, 1, 4, 1);
    f->addRow(tr("Профиль"), airfoil_);
    f->addRow(tr("Re (через запятую)"), re_);
    f->addRow(tr("Mach"), mach_);
    f->addRow(tr("N крит. (e^N)"), ncrit_);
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
        airfoil_->clear();
        for (auto& n : names) airfoil_->addItem(n);
        airfoil_->setCurrentText(cur.isEmpty() ? "NACA 4412" : cur);
    };
    refreshNames();
    connect(model_, &ProjectModel::projectReset, this, refreshNames);
    connect(airfoil_, &QComboBox::currentTextChanged, this, [this](const QString& n) {  // контур сразу
        plots_[5]->clear();
        PlotSeries s;
        s.name = n;
        for (auto& p : nacaCoords(n.toStdString(), 60)) s.pts.push_back({p[0], p[1]});
        s.markers = false;
        plots_[5]->addSeries(s);
    });
    emit airfoil_->currentTextChanged(airfoil_->currentText());
    connect(run_, &QPushButton::clicked, this, &AirfoilPage::run);
    connect(model_, &ProjectModel::runFinished, this, &AirfoilPage::showResult);
    connect(model_, &ProjectModel::runStarted, this, [this] { run_->setEnabled(false); });
    connect(model_, &ProjectModel::runFinished, this, [this] { run_->setEnabled(true); });
}

void AirfoilPage::run() {
    RunCase rc;
    rc.id = kCaseId;
    rc.solverId = "panel2d";
    rc.base.label = "поляры профиля";
    rc.options = {{"airfoil", airfoil_->currentText().toStdString()},
                  {"re", re_->text().toStdString()},
                  {"mach", QString::number(mach_->value()).toStdString()},
                  {"ncrit", QString::number(ncrit_->value()).toStdString()},
                  {"alphaFrom", QString::number(a0_->value()).toStdString()},
                  {"alphaTo", QString::number(a1_->value()).toStdString()},
                  {"alphaStep", QString::number(da_->value()).toStdString()},
                  {"cpAlpha", QString::number(cpA_->value()).toStdString()}};
    model_->runCase(rc);
}

void AirfoilPage::showResult(int idx) {
    const auto& res = model_->results();
    if (idx < 0 || idx >= int(res.size()) || res[size_t(idx)].caseId != kCaseId) return;
    for (int i = 0; i < 5; ++i) plots_[i]->clear();
    QString sum;
    for (const auto& pt : res[size_t(idx)].points)
        for (const auto& pol : pt.polars) {
            const QString name = QString("Re %1k").arg(pol.Re / 1000, 0, 'f', 0);
            PlotSeries cl{name, {}, {}}, cd{name, {}, {}}, cm{name, {}, {}}, k{name, {}, {}}, cp{name, {}, {}};
            double clmax = -1e9, amax = 0, kmax = -1e9, ak = 0;
            for (const auto& p : pol.points) {
                cl.pts.push_back({p.alphaDeg, p.cl});
                cd.pts.push_back({p.cd, p.cl});
                cm.pts.push_back({p.alphaDeg, p.cm});
                k.pts.push_back({p.alphaDeg, p.cd > 0 ? p.cl / p.cd : qQNaN()});
                if (p.cl > clmax) { clmax = p.cl; amax = p.alphaDeg; }
                if (p.cd > 0 && p.cl / p.cd > kmax) { kmax = p.cl / p.cd; ak = p.alphaDeg; }
            }
            for (size_t i = 0; i < pol.cpX.size() && i < pol.cp.size(); ++i) cp.pts.push_back({pol.cpX[i], pol.cp[i]});
            cp.markers = false;
            for (auto* s : {&cl, &cd, &cm, &k}) s->markers = s->pts.size() <= 25;
            plots_[0]->addSeries(cl);
            plots_[1]->addSeries(cd);
            plots_[2]->addSeries(cm);
            plots_[3]->addSeries(k);
            plots_[4]->addSeries(cp);
            sum += tr("%1: cl max %2 при %3°, K max %4 при %5°\n").arg(name).arg(clmax, 0, 'f', 3).arg(amax, 0, 'f', 1)
                       .arg(kmax, 0, 'f', 1).arg(ak, 0, 'f', 1);
        }
    plots_[4]->setTitle(tr("Распределение давления, α = %1°").arg(cpA_->value()));
    summary_->setText(sum.trimmed());
}

}  // namespace vtol::gui
