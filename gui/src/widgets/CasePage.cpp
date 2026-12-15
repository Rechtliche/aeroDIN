#include "widgets/CasePage.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QGridLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QPushButton>
#include <QScrollArea>
#include <QSplitter>
#include <QTableWidget>
#include <QVBoxLayout>
#include <cmath>

#include "ProjectModel.h"
#include "widgets/TableUtil.h"

namespace vtol::gui {

namespace {
QDoubleSpinBox* spin(double lo, double hi, int dec, const QString& suffix, double step = 1) {
    auto* s = new QDoubleSpinBox;
    s->setRange(lo, hi);
    s->setDecimals(dec);
    s->setSuffix(suffix);
    s->setSingleStep(step);
    return s;
}
const std::pair<Sweep::Param, const char*> kSweepNames[] = {
    {Sweep::Param::Alpha, "α, °"}, {Sweep::Param::Beta, "β, °"}, {Sweep::Param::Airspeed, "V, м/с"},
    {Sweep::Param::Tilt, "наклон винта, °"}, {Sweep::Param::Rpm, "обороты, об/мин"},
    {Sweep::Param::Control, "руль / поворотный узел, °"}, {Sweep::Param::HeightAboveGround, "высота над землёй, м"},
    {Sweep::Param::Altitude, "высота полёта (МСА), м"}, {Sweep::Param::Geometry, "параметр геометрии"}};
}  // namespace

CasePage::CasePage(ProjectModel* model, QWidget* parent) : QWidget(parent), model_(model) {
    auto* split = new QSplitter(this);
    (new QHBoxLayout(this))->addWidget(split);
    layout()->setContentsMargins(4, 4, 4, 4);

    auto* left = new QWidget;
    auto* lv = new QVBoxLayout(left);
    lv->setContentsMargins(0, 0, 0, 0);
    list_ = new QListWidget;
    lv->addWidget(new QLabel(tr("Расчётные случаи")));
    lv->addWidget(list_);
    auto* add = new QPushButton(tr("+ новый"));
    auto* dup = new QPushButton(tr("Копировать"));
    auto* del = new QPushButton(tr("Удалить"));
    for (auto* b : {add, dup, del}) lv->addWidget(b);
    split->addWidget(left);

    auto* scroll = new QScrollArea;
    scroll->setWidgetResizable(true);
    auto* body = new QWidget;
    scroll->setWidget(body);
    split->addWidget(scroll);
    split->setSizes({200, 900});
    auto* v = new QVBoxLayout(body);

    // Решатель.
    {
        auto* g = new QGroupBox(tr("Случай и решатель"));
        auto* f = new QFormLayout(g);
        id_ = new QLineEdit;
        label_ = new QLineEdit;
        solver_ = new QComboBox;
        solverInfo_ = new QLabel;
        solverInfo_->setWordWrap(true);
        trim_ = new QCheckBox(tr("Искать балансировку (α, рули, обороты)"));
        f->addRow(tr("Идентификатор"), id_);
        f->addRow(tr("Подпись режима"), label_);
        f->addRow(tr("Решатель"), solver_);
        f->addRow(QString(), solverInfo_);
        f->addRow(QString(), trim_);
        v->addWidget(g);
    }
    // Рабочая точка.
    {
        auto* g = new QGroupBox(tr("Рабочая точка"));
        auto* grid = new QGridLayout(g);
        V_ = spin(0, 300, 2, " м/с");
        alpha_ = spin(-90, 90, 2, "°", 0.5);
        beta_ = spin(-90, 90, 2, "°", 0.5);
        alt_ = spin(-500, 20000, 0, " м", 100);
        hag_ = spin(-1, 1000, 3, " м", 0.1);
        hag_->setSpecialValueText(tr("без влияния земли"));
        p_ = spin(-20, 20, 3, " рад/с", 0.1);
        q_ = spin(-20, 20, 3, " рад/с", 0.1);
        r_ = spin(-20, 20, 3, " рад/с", 0.1);
        wind_ = spin(0, 50, 2, " м/с");
        windDir_ = spin(-180, 180, 1, "°", 15);
        atmInfo_ = new QLabel;
        int row = 0;
        auto put = [&](const QString& l1, QWidget* w1, const QString& l2, QWidget* w2) {
            grid->addWidget(new QLabel(l1), row, 0);
            grid->addWidget(w1, row, 1);
            grid->addWidget(new QLabel(l2), row, 2);
            grid->addWidget(w2, row, 3);
            ++row;
        };
        put(tr("Скорость V∞"), V_, tr("Высота (МСА)"), alt_);
        put(tr("Угол атаки α"), alpha_, tr("Скольжение β"), beta_);
        put(tr("Крен p"), p_, tr("Тангаж q"), q_);
        put(tr("Рыскание r"), r_, tr("Высота над землёй"), hag_);
        put(tr("Ветер (висение)"), wind_, tr("Направление ветра"), windDir_);
        grid->addWidget(atmInfo_, row, 0, 1, 4);
        v->addWidget(g);
    }
    // Винты и рули.
    {
        auto* h = new QHBoxLayout;
        auto* g1 = new QGroupBox(tr("Винты"));
        rotors_ = makeTable({tr("Винт"), tr("Наклон, °"), tr("Обороты, об/мин"), tr("Тяга цель, Н"), tr("Коллектив, °"), tr("Работает")});
        rotors_->setMinimumHeight(130);
        (new QVBoxLayout(g1))->addWidget(rotors_);
        auto* hint = new QLabel(tr("Наклон 0° — крейсер, 90° — висение. Обороты 0 и тяга > 0 — решатель подбирает обороты."));
        hint->setWordWrap(true);
        g1->layout()->addWidget(hint);
        auto* g2 = new QGroupBox(tr("Рули и поворотные узлы"));
        controls_ = makeTable({tr("Руль"), tr("δ, °")});
        (new QVBoxLayout(g2))->addWidget(controls_);
        h->addWidget(g1, 3);
        h->addWidget(g2, 2);
        v->addLayout(h);
    }
    // Серии.
    {
        auto* g = new QGroupBox(tr("Серия расчётов (перебор параметра; вторая строка — вложенный цикл)"));
        auto* grid = new QGridLayout(g);
        QStringList heads{tr("Вкл."), tr("Параметр"), tr("Винт / руль"), tr("от"), tr("до"), tr("шаг")};
        for (int c = 0; c < heads.size(); ++c) grid->addWidget(new QLabel(heads[c]), 0, c);
        for (int i = 0; i < 2; ++i) {
            auto& s = sweep_[i];
            s.on = new QCheckBox;
            s.param = new QComboBox;
            for (auto& [p, n] : kSweepNames) s.param->addItem(tr(n), int(p));
            s.target = new QLineEdit;
            s.target->setPlaceholderText(tr("винт / руль / путь, напр. surfaces/wing/sections/1/chord"));
            s.from = spin(-1e6, 1e6, 3, "");
            s.to = spin(-1e6, 1e6, 3, "");
            s.step = spin(0, 1e6, 3, "");
            QWidget* ws[] = {s.on, s.param, s.target, s.from, s.to, s.step};
            for (int c = 0; c < 6; ++c) grid->addWidget(ws[c], i + 1, c);
        }
        pointsInfo_ = new QLabel;
        grid->addWidget(pointsInfo_, 3, 0, 1, 6);
        v->addWidget(g);
    }
    installNumericValidation(rotors_, {0, 5});
    installNumericValidation(controls_, {0});
    optBox_ = new QGroupBox(tr("Параметры решателя"));
    optForm_ = new QFormLayout(optBox_);
    v->addWidget(optBox_);
    {
        auto* h = new QHBoxLayout;
        run_ = new QPushButton(tr("▶  Рассчитать"));
        run_->setDefault(true);
        run_->setMinimumHeight(32);
        cancel_ = new QPushButton(tr("Остановить"));
        cancel_->setEnabled(false);
        h->addStretch();
        h->addWidget(cancel_);
        h->addWidget(run_);
        v->addLayout(h);
    }
    v->addStretch();

    connect(list_, &QListWidget::currentRowChanged, this, &CasePage::load);
    connect(add, &QPushButton::clicked, this, [this] { addCase(false); });
    connect(dup, &QPushButton::clicked, this, [this] { addCase(true); });
    connect(del, &QPushButton::clicked, this, &CasePage::removeCase);
    for (auto* e : {id_, label_}) connect(e, &QLineEdit::editingFinished, this, &CasePage::store);
    connect(solver_, &QComboBox::currentIndexChanged, this, [this] { rebuildOptions(); store(); });
    connect(trim_, &QCheckBox::toggled, this, &CasePage::store);
    for (auto* s : {V_, alpha_, beta_, alt_, hag_, p_, q_, r_, wind_, windDir_})
        connect(s, &QDoubleSpinBox::valueChanged, this, &CasePage::store);
    connect(rotors_, &QTableWidget::cellChanged, this, &CasePage::store);
    connect(controls_, &QTableWidget::cellChanged, this, &CasePage::store);
    for (auto& s : sweep_) {
        connect(s.on, &QCheckBox::toggled, this, &CasePage::store);
        connect(s.param, &QComboBox::currentIndexChanged, this, &CasePage::store);
        connect(s.target, &QLineEdit::editingFinished, this, &CasePage::store);
        for (auto* sp : {s.from, s.to, s.step}) connect(sp, &QDoubleSpinBox::valueChanged, this, &CasePage::store);
    }
    connect(run_, &QPushButton::clicked, this, [this] { store(); if (cur_ >= 0) emit runRequested(cur_); });
    connect(cancel_, &QPushButton::clicked, model_, &ProjectModel::cancelRun);
    connect(model_, &ProjectModel::runStarted, this, [this] { run_->setEnabled(false); cancel_->setEnabled(true); });
    connect(model_, &ProjectModel::runFinished, this, [this] { run_->setEnabled(true); cancel_->setEnabled(false); });
    connect(model_, &ProjectModel::projectReset, this, &CasePage::reload);
    connect(model_, &ProjectModel::aircraftChanged, this, [this] { if (cur_ >= 0) load(cur_); });

    reload();
}

int CasePage::currentCase() const { return cur_; }

void CasePage::reload() {
    loading_ = true;
    solver_->clear();
    for (const auto& s : model_->engine().solvers()) {
        if (s.capabilities == (s.capabilities & (CapAirfoil2D | CapViscous))) continue;  // профили — на своей вкладке
        solver_->addItem(QString::fromStdString(s.displayName), QString::fromStdString(s.id));
    }
    list_->clear();
    for (const auto& c : model_->project().cases)
        list_->addItem(QString("%1 · %2").arg(QString::fromStdString(c.id), QString::fromStdString(c.solverId)));
    loading_ = false;
    cur_ = -1;
    if (list_->count()) list_->setCurrentRow(0);
    else load(-1);
}

void CasePage::load(int i) {
    cur_ = i;
    setEnabled(true);
    const bool has = i >= 0 && i < int(model_->project().cases.size());
    for (QWidget* w : std::initializer_list<QWidget*>{id_, label_, solver_, V_, alpha_, beta_, rotors_, controls_, run_})
        w->setEnabled(has);
    if (!has) return;
    const RunCase& rc = model_->project().cases[size_t(i)];
    const auto& ac = model_->aircraft();
    const auto& fc = rc.base;
    loading_ = true;
    id_->setText(QString::fromStdString(rc.id));
    label_->setText(QString::fromStdString(fc.label));
    int si = solver_->findData(QString::fromStdString(rc.solverId));
    if (si < 0 && !rc.solverId.empty()) {  // неизвестный решатель — показать, не терять
        solver_->addItem(QString::fromStdString(rc.solverId) + tr(" (нет в сборке)"), QString::fromStdString(rc.solverId));
        si = solver_->count() - 1;
    }
    solver_->setCurrentIndex(std::max(0, si));
    trim_->setChecked(rc.trim);
    V_->setValue(fc.airspeed);
    alpha_->setValue(fc.alphaDeg);
    beta_->setValue(fc.betaDeg);
    alt_->setValue(fc.altitude);
    hag_->setValue(fc.heightAboveGround < 0 ? -1 : fc.heightAboveGround);
    p_->setValue(fc.omega.x); q_->setValue(fc.omega.y); r_->setValue(fc.omega.z);
    wind_->setValue(fc.windSpeed);
    windDir_->setValue(fc.windDirDeg);

    rotors_->setRowCount(int(ac.rotors.size()));
    for (int r = 0; r < int(ac.rotors.size()); ++r) {
        const auto& ro = ac.rotors[size_t(r)];
        RotorState st;
        if (auto it = fc.rotors.find(ro.id); it != fc.rotors.end()) st = it->second;
        setCell(rotors_, r, 0, QString::fromStdString(ro.id));
        rotors_->item(r, 0)->setFlags(Qt::ItemIsEnabled);
        setNum(rotors_, r, 1, st.tiltDeg);
        setNum(rotors_, r, 2, st.rpm);
        setNum(rotors_, r, 3, st.thrustN);
        setNum(rotors_, r, 4, st.collectiveDeg);
        if (!ro.variablePitch) rotors_->item(r, 4)->setFlags(Qt::ItemIsEnabled);  // фиксированный шаг — не редактируется
        setCell(rotors_, r, 5, QString());
        rotors_->item(r, 5)->setFlags(Qt::ItemIsEnabled | Qt::ItemIsUserCheckable);
        rotors_->item(r, 5)->setCheckState(st.enabled ? Qt::Checked : Qt::Unchecked);
    }
    std::vector<std::string> names;
    auto addName = [&](const std::string& n) { if (!n.empty() && std::find(names.begin(), names.end(), n) == names.end()) names.push_back(n); };
    for (const auto& s : ac.surfaces) {
        for (const auto& c : s.controls) addName(c.name);
        if (s.tilt) addName(s.tilt->controlName);
    }
    for (const auto& b : ac.bodies) if (b.tilt) addName(b.tilt->controlName);
    for (const auto& [k, v] : fc.controlsDeg) if (std::find(names.begin(), names.end(), k) == names.end()) names.push_back(k);
    controls_->setRowCount(int(names.size()));
    for (int r = 0; r < int(names.size()); ++r) {
        setCell(controls_, r, 0, QString::fromStdString(names[size_t(r)]));
        controls_->item(r, 0)->setFlags(Qt::ItemIsEnabled);
        auto it = fc.controlsDeg.find(names[size_t(r)]);
        setNum(controls_, r, 1, it != fc.controlsDeg.end() ? it->second : 0.0);
    }
    for (int k = 0; k < 2; ++k) {
        auto& s = sweep_[k];
        const bool on = k < int(rc.sweeps.size());
        s.on->setChecked(on);
        Sweep sw = on ? rc.sweeps[size_t(k)] : Sweep{};
        s.param->setCurrentIndex(std::max(0, s.param->findData(int(sw.param))));
        s.target->setText(QString::fromStdString(sw.target));
        s.from->setValue(sw.from);
        s.to->setValue(sw.to);
        s.step->setValue(on ? std::abs(sw.step) : 1);  // шаг по модулю; направление задают «от» и «до»
    }
    rebuildOptions();
    for (auto& [k, e] : optEdits_)
        if (auto it = rc.options.find(k); it != rc.options.end()) e->setText(QString::fromStdString(it->second));
    loading_ = false;
    updateLabels();  // только подписи: загрузка не меняет проект
}

void CasePage::rebuildOptions() {
    while (optForm_->rowCount()) optForm_->removeRow(0);
    optEdits_.clear();
    const std::string id = solver_->currentData().toString().toStdString();
    solverInfo_->clear();
    for (const auto& s : model_->engine().solvers()) {
        if (s.id != id) continue;
        QStringList caps;
        const std::pair<unsigned, const char*> cn[] = {{CapSurface3D, "крыло/оперение"}, {CapRotor, "винты"}, {CapBody, "фюзеляж"},
            {CapInteraction, "обдув винт–крыло"}, {CapViscous, "вязкость"}, {CapUnsteady, "нестационарность"},
            {CapGroundEffect, "влияние земли"}, {CapFieldOutput, "поля для 3D"}, {CapDerivatives, "производные"},
            {CapTrim, "балансировка"}, {CapLoads, "нагрузки"}};
        for (auto& [c, n] : cn) if (s.capabilities & c) caps << tr(n);
        solverInfo_->setText(QString("%1 · %2 · v%3").arg(QString::fromStdString(s.method), caps.join(", "), QString::fromStdString(s.version)));
        for (const auto& o : s.options) {
            auto* e = new QLineEdit(QString::fromStdString(o.defaultValue));
            e->setToolTip(QString::fromStdString(o.hint));
            connect(e, &QLineEdit::editingFinished, this, &CasePage::store);
            optForm_->addRow(QString::fromStdString(o.label), e);
            optEdits_[o.key] = e;
        }
    }
    optBox_->setVisible(!optEdits_.empty());
}

void CasePage::store() {
    if (loading_ || cur_ < 0 || cur_ >= int(model_->project().cases.size())) return;
    RunCase& rc = model_->project().cases[size_t(cur_)];
    rc.id = id_->text().toStdString();
    rc.solverId = solver_->currentData().toString().toStdString();
    rc.trim = trim_->isChecked();
    auto& fc = rc.base;
    fc.label = label_->text().toStdString();
    fc.airspeed = V_->value();
    fc.alphaDeg = alpha_->value();
    fc.betaDeg = beta_->value();
    fc.altitude = alt_->value();
    fc.atm = Atmosphere::isa(fc.altitude);
    fc.heightAboveGround = hag_->value() <= -1 + 1e-9 ? -1 : hag_->value();
    fc.omega = {p_->value(), q_->value(), r_->value()};
    fc.windSpeed = wind_->value();
    fc.windDirDeg = windDir_->value();
    fc.rotors.clear();
    for (int r = 0; r < rotors_->rowCount(); ++r) {
        RotorState st;
        st.tiltDeg = cellNum(rotors_, r, 1);
        st.rpm = cellNum(rotors_, r, 2);
        st.thrustN = cellNum(rotors_, r, 3);
        st.collectiveDeg = cellNum(rotors_, r, 4);
        st.enabled = !rotors_->item(r, 5) || rotors_->item(r, 5)->checkState() == Qt::Checked;
        fc.rotors[cellText(rotors_, r, 0).toStdString()] = st;
    }
    fc.controlsDeg.clear();
    for (int r = 0; r < controls_->rowCount(); ++r) fc.controlsDeg[cellText(controls_, r, 0).toStdString()] = cellNum(controls_, r, 1);
    rc.sweeps.clear();
    for (auto& s : sweep_) {
        if (!s.on->isChecked()) continue;
        Sweep sw;
        sw.param = Sweep::Param(s.param->currentData().toInt());
        sw.target = s.target->text().toStdString();
        sw.from = s.from->value();
        sw.to = s.to->value();
        // В форме шаг по модулю; в проект — со знаком, ведущим от «от» к «до» (так требует ядро: 90 → 0 шагом −10).
        sw.step = (sw.to < sw.from ? -1.0 : 1.0) * s.step->value();
        rc.sweeps.push_back(sw);
    }
    rc.options.clear();
    for (auto& [k, e] : optEdits_) rc.options[k] = e->text().trimmed().toStdString();
    if (auto* it = list_->item(cur_)) it->setText(QString("%1 · %2").arg(id_->text(), QString::fromStdString(rc.solverId)));
    updateLabels();
    model_->notifyCasesEdited();
}

void CasePage::updateLabels() {
    if (cur_ < 0 || cur_ >= int(model_->project().cases.size())) return;
    const RunCase& rc = model_->project().cases[size_t(cur_)];
    const auto& fc = rc.base;
    long points = 1;
    bool badStep = false;
    for (const auto& sw : rc.sweeps) {
        if (sw.step <= 0) { badStep = true; continue; }
        points *= long(std::floor(std::abs(sw.to - sw.from) / sw.step + 1e-9)) + 1;
    }

    atmInfo_->setText(tr("МСА: ρ = %1 кг/м³, a = %2 м/с, M = %3, q = %4 Па")
                          .arg(fc.atm.rho, 0, 'f', 4).arg(fc.atm.a, 0, 'f', 1)
                          .arg(fc.airspeed / fc.atm.a, 0, 'f', 3).arg(0.5 * fc.atm.rho * fc.airspeed * fc.airspeed, 0, 'f', 1));
    pointsInfo_->setText(badStep ? tr("⚠ Шаг серии должен быть больше 0") : tr("Всего точек: %1").arg(points));
    run_->setEnabled(!badStep && !model_->running());
}

void CasePage::addCase(bool duplicate) {
    auto& cases = model_->project().cases;
    RunCase rc;
    if (duplicate && cur_ >= 0) {
        rc = cases[size_t(cur_)];
        rc.id += "_copy";
    } else {
        rc.id = "case_" + std::to_string(cases.size() + 1);
        rc.solverId = solver_->count() ? solver_->itemData(0).toString().toStdString() : "vlm";
        rc.base.airspeed = 20;
        rc.base.label = "новый режим";
        rc.base.atm = Atmosphere::isa(0);
    }
    cases.push_back(rc);
    model_->notifyCasesEdited();
    list_->addItem(QString("%1 · %2").arg(QString::fromStdString(rc.id), QString::fromStdString(rc.solverId)));
    list_->setCurrentRow(list_->count() - 1);
}

void CasePage::removeCase() {
    auto& cases = model_->project().cases;
    if (cur_ < 0 || cur_ >= int(cases.size())) return;
    cases.erase(cases.begin() + cur_);
    model_->notifyCasesEdited();
    int keep = cur_;
    reload();
    if (list_->count()) list_->setCurrentRow(std::min(keep, list_->count() - 1));
}

}  // namespace vtol::gui
