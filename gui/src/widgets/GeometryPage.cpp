#include "widgets/GeometryPage.h"

#include "ContractInit.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QMenu>
#include <QPushButton>
#include <QScrollArea>
#include <QSpinBox>
#include <QSplitter>
#include <QStackedWidget>
#include <QTableWidget>
#include <QTreeWidget>
#include <QVBoxLayout>
#include <cmath>
#include <functional>

#include "MeshBuilder.h"
#include "ProjectModel.h"
#include "widgets/TableUtil.h"
#include "widgets/Viewer3D.h"

namespace vtol::gui {

namespace {
QDoubleSpinBox* spin(double lo, double hi, int dec, const QString& suffix) {
    auto* s = new QDoubleSpinBox;
    s->setRange(lo, hi);
    s->setDecimals(dec);
    s->setSuffix(suffix);
    s->setSingleStep(std::pow(10.0, -dec + 1));
    s->setKeyboardTracking(false);  // значение применяется по Enter/уходу, а не на каждую цифру
    return s;
}
QPushButton* button(const QString& t, QWidget* parent) { auto* b = new QPushButton(t, parent); b->setAutoDefault(false); return b; }

// Три поля x, y, z в строку.
QWidget* vec3Row(QDoubleSpinBox*& x, QDoubleSpinBox*& y, QDoubleSpinBox*& z, double lim = 100) {
    auto* w = new QWidget;
    auto* h = new QHBoxLayout(w);
    h->setContentsMargins(0, 0, 0, 0);
    x = spin(-lim, lim, 4, "");
    y = spin(-lim, lim, 4, "");
    z = spin(-lim, lim, 4, "");
    for (auto [l, s] : {std::pair{"x", x}, {"y", y}, {"z", z}}) {
        h->addWidget(new QLabel(l));
        h->addWidget(s, 1);
    }
    return w;
}

QWidget* withRowButtons(QTableWidget* t, std::function<void()> changed) {
    auto* w = new QWidget;
    auto* v = new QVBoxLayout(w);
    v->setContentsMargins(0, 0, 0, 0);
    v->addWidget(t);
    auto* h = new QHBoxLayout;
    auto* add = button(QObject::tr("+ строка"), w);
    auto* del = button(QObject::tr("− строка"), w);
    h->addWidget(add);
    h->addWidget(del);
    h->addStretch();
    v->addLayout(h);
    QObject::connect(add, &QPushButton::clicked, w, [t, changed] {
        {
            QSignalBlocker b(t);
            int r = t->rowCount();
            t->insertRow(r);
            for (int c = 0; c < t->columnCount(); ++c) setCell(t, r, c, r > 0 ? cellText(t, r - 1, c) : "0");
        }
        changed();
    });
    QObject::connect(del, &QPushButton::clicked, w, [t, changed] {
        int r = t->currentRow() >= 0 ? t->currentRow() : t->rowCount() - 1;
        if (r >= 0) { t->removeRow(r); changed(); }
    });
    return w;
}

const std::pair<SurfaceRole, const char*> kSurfRoles[] = {
    {SurfaceRole::Wing, "Крыло"}, {SurfaceRole::HorizontalTail, "Стабилизатор"}, {SurfaceRole::VerticalTail, "Киль"},
    {SurfaceRole::VTail, "V-оперение"}, {SurfaceRole::Canard, "ПГО (канард)"}, {SurfaceRole::Fin, "Плавник"},
    {SurfaceRole::Winglet, "Винглет"}, {SurfaceRole::Other, "Поверхность"}};
const std::pair<RotorRole, const char*> kRotorRoles[] = {
    {RotorRole::Lift, "Подъёмный"}, {RotorRole::Cruise, "Маршевый"}, {RotorRole::LiftAndCruise, "Подъёмно-маршевый"},
    {RotorRole::Tail, "Хвостовой"}, {RotorRole::Other, "Винт"}};
const std::pair<SectionShape, const char*> kShapes[] = {
    {SectionShape::Octagon, "Восьмигранник со скосами"}, {SectionShape::Ellipse, "Эллипс"},
    {SectionShape::SuperEllipse, "Суперэллипс"}, {SectionShape::Revolution, "Тело вращения"}};
}  // namespace

QString surfaceRoleName(SurfaceRole r) {
    for (auto& [e, n] : kSurfRoles) if (e == r) return QObject::tr(n);
    return QObject::tr("Поверхность");
}
QString rotorRoleName(RotorRole r) {
    for (auto& [e, n] : kRotorRoles) if (e == r) return QObject::tr(n);
    return QObject::tr("Винт");
}

// ---------------- TiltEditor ----------------

TiltEditor::TiltEditor(bool withControlName, QWidget* parent) : QWidget(parent) {
    auto* v = new QVBoxLayout(this);
    v->setContentsMargins(0, 0, 0, 0);
    box_ = new QGroupBox(tr("Поворотный узел (tilt-wing, поворотная гондола)"));
    box_->setCheckable(true);
    box_->setChecked(false);
    auto* f = new QFormLayout(box_);
    f->addRow(tr("Точка оси, м"), vec3Row(px_, py_, pz_));
    f->addRow(tr("Направление оси"), vec3Row(ax_, ay_, az_, 1));
    min_ = spin(-180, 180, 1, "°");
    max_ = spin(-180, 180, 1, "°");
    auto* h = new QHBoxLayout;
    h->addWidget(new QLabel(tr("от")));
    h->addWidget(min_);
    h->addWidget(new QLabel(tr("до")));
    h->addWidget(max_);
    f->addRow(tr("Угол"), h);
    if (withControlName) {
        control_ = new QLineEdit;
        control_->setPlaceholderText("wing_tilt");
        control_->setToolTip(tr("Имя угла в режиме полёта (как руль), например wing_tilt"));
        f->addRow(tr("Имя управления"), control_);
        connect(control_, &QLineEdit::editingFinished, this, &TiltEditor::edited);
    }
    v->addWidget(box_);
    connect(box_, &QGroupBox::toggled, this, &TiltEditor::edited);
    for (auto* s : {px_, py_, pz_, ax_, ay_, az_, min_, max_}) connect(s, &QDoubleSpinBox::valueChanged, this, &TiltEditor::edited);
}

void TiltEditor::set(const std::optional<TiltJoint>& t) {
    const QSignalBlocker self(this);  // загрузка не должна порождать edited()
    const TiltJoint j = t.value_or(TiltJoint{});
    box_->setChecked(t.has_value());
    px_->setValue(j.pivot.x); py_->setValue(j.pivot.y); pz_->setValue(j.pivot.z);
    ax_->setValue(j.axis.x); ay_->setValue(j.axis.y); az_->setValue(j.axis.z);
    min_->setValue(j.minDeg); max_->setValue(j.maxDeg);
    if (control_) control_->setText(QString::fromStdString(j.controlName));
}

std::optional<TiltJoint> TiltEditor::get() const {
    if (!box_->isChecked()) return std::nullopt;
    TiltJoint j;
    j.pivot = {px_->value(), py_->value(), pz_->value()};
    j.axis = {ax_->value(), ay_->value(), az_->value()};
    if (j.axis.norm() < 1e-9) j.axis = {0, 1, 0};
    j.minDeg = min_->value();
    j.maxDeg = max_->value();
    if (control_) j.controlName = control_->text().trimmed().toStdString();
    return j;
}

// ---------------- GeometryPage ----------------

GeometryPage::GeometryPage(ProjectModel* model, QWidget* parent) : QWidget(parent), model_(model) {
    auto* split = new QSplitter(this);
    auto* lay = new QHBoxLayout(this);
    lay->setContentsMargins(4, 4, 4, 4);
    lay->addWidget(split);

    auto* left = new QWidget;
    auto* lv = new QVBoxLayout(left);
    lv->setContentsMargins(0, 0, 0, 0);
    tree_ = new QTreeWidget;
    tree_->setHeaderHidden(true);
    lv->addWidget(tree_);
    auto* add = button(tr("+ добавить узел"), left);
    auto* addMenu = new QMenu(add);
    addMenu->addAction(tr("Несущая поверхность"), this, [this] { addNode(Surface); });
    addMenu->addAction(tr("Тело (фюзеляж, гондола)"), this, [this] { addNode(Body); });
    addMenu->addAction(tr("Ротор / винт"), this, [this] { addNode(Rotor); });
    add->setMenu(addMenu);
    auto* del = button(tr("Удалить узел"), left);
    lv->addWidget(add);
    lv->addWidget(del);
    split->addWidget(left);

    stack_ = new QStackedWidget;
    auto* scroll = new QScrollArea;
    scroll->setWidgetResizable(true);
    scroll->setWidget(stack_);
    split->addWidget(scroll);

    // 0 — общие данные.
    {
        auto* w = new QWidget;
        auto* f = new QFormLayout(w);
        name_ = new QLineEdit;
        rev_ = new QLineEdit;
        config_ = new QLineEdit;
        config_->setPlaceholderText(tr("например: обычный самолёт, квадрокоптер, tilt-rotor"));
        S_ = spin(0, 1000, 4, " м²");
        cref_ = spin(0, 100, 4, " м");
        bref_ = spin(0, 1000, 4, " м");
        f->addRow(tr("Название"), name_);
        f->addRow(tr("Редакция"), rev_);
        f->addRow(tr("Схема (для людей)"), config_);
        f->addRow(tr("Опорная площадь S"), S_);
        f->addRow(tr("САХ (c_ref)"), cref_);
        f->addRow(tr("Размах (b_ref)"), bref_);
        f->addRow(tr("Точка моментов, м"), vec3Row(refX_, refY_, refZ_));
        auto* note = new QLabel(tr("Система координат: x — назад от носка, y — вправо, z — вверх; метры, углы в градусах. "
                                   "Для мультикоптера без крыла S, САХ и размах — условные опорные величины."));
        note->setWordWrap(true);
        f->addRow(note);
        for (auto* e : {name_, rev_, config_}) connect(e, &QLineEdit::editingFinished, this, &GeometryPage::storeGeneral);
        for (auto* s : {S_, cref_, bref_, refX_, refY_, refZ_}) connect(s, &QDoubleSpinBox::valueChanged, this, &GeometryPage::storeGeneral);
        stack_->addWidget(w);
    }
    // 1 — несущая поверхность.
    {
        auto* w = new QWidget;
        auto* v = new QVBoxLayout(w);
        auto* f = new QFormLayout;
        sId_ = new QLineEdit;
        sRole_ = new QComboBox;
        for (auto& [e, n] : kSurfRoles) sRole_->addItem(tr(n), int(e));
        sMirror_ = new QCheckBox(tr("Зеркально в −y (две консоли)"));
        f->addRow(tr("Идентификатор"), sId_);
        f->addRow(tr("Роль"), sRole_);
        f->addRow(QString(), sMirror_);
        v->addLayout(f);
        sections_ = makeTable({tr("x ПК, м"), tr("y ПК, м"), tr("z ПК, м"), tr("Хорда, м"), tr("Установка, °"), tr("Профиль")});
        sections_->setMinimumHeight(160);
        controls_ = makeTable({tr("Руль"), tr("Ось, доля хорды"), tr("η от"), tr("η до"), tr("δ min, °"), tr("δ max, °"), tr("k сим."), tr("k диф.")});
        controls_->setMinimumHeight(110);
        auto* g1 = new QGroupBox(tr("Сечения от корня к концу (передняя кромка); излом и V задаются сечениями"));
        (new QVBoxLayout(g1))->addWidget(withRowButtons(sections_, [this] { storeSurface(); }));
        auto* g2 = new QGroupBox(tr("Рули"));
        (new QVBoxLayout(g2))->addWidget(withRowButtons(controls_, [this] { storeSurface(); }));
        sTilt_ = new TiltEditor(true);
        sInfo_ = new QLabel;
        v->addWidget(g1, 3);
        v->addWidget(g2, 1);
        v->addWidget(sTilt_);
        v->addWidget(sInfo_);
        connect(sId_, &QLineEdit::editingFinished, this, &GeometryPage::storeSurface);
        connect(sRole_, &QComboBox::currentIndexChanged, this, &GeometryPage::storeSurface);
        connect(sMirror_, &QCheckBox::toggled, this, &GeometryPage::storeSurface);
        connect(sTilt_, &TiltEditor::edited, this, &GeometryPage::storeSurface);
        connect(sections_, &QTableWidget::cellChanged, this, &GeometryPage::storeSurface);
        connect(controls_, &QTableWidget::cellChanged, this, &GeometryPage::storeSurface);
        stack_->addWidget(w);
    }
    // 2 — тело.
    {
        auto* w = new QWidget;
        auto* v = new QVBoxLayout(w);
        auto* f = new QFormLayout;
        bId_ = new QLineEdit;
        bShape_ = new QComboBox;
        for (auto& [e, n] : kShapes) bShape_->addItem(tr(n), int(e));
        bExp_ = spin(0.5, 10, 2, "");
        bMirror_ = new QCheckBox(tr("Зеркально в −y (пара гондол)"));
        bTiltRotor_ = new QComboBox;
        bMesh_ = new QLineEdit;
        auto* browse = button(tr("Выбрать STL..."), w);
        auto* h = new QHBoxLayout;
        h->addWidget(bMesh_);
        h->addWidget(browse);
        f->addRow(tr("Идентификатор"), bId_);
        f->addRow(tr("Форма сечения"), bShape_);
        f->addRow(tr("Показатель суперэллипса"), bExp_);
        f->addRow(tr("Смещение станций, м"), vec3Row(bOx_, bOy_, bOz_));
        f->addRow(QString(), bMirror_);
        f->addRow(tr("Поворачивается с ротором"), bTiltRotor_);
        f->addRow(tr("Сетка (STL)"), h);
        v->addLayout(f);
        stations_ = makeTable({tr("x, м"), tr("Полуширина / радиус, м"), tr("z верх, м"), tr("z низ, м"), tr("Скос 45°, м")});
        stations_->setMinimumHeight(180);
        auto* g = new QGroupBox(tr("Поперечные сечения"));
        (new QVBoxLayout(g))->addWidget(withRowButtons(stations_, [this] { storeBody(); }));
        v->addWidget(g, 1);
        bTilt_ = new TiltEditor(true);
        v->addWidget(bTilt_);
        connect(bId_, &QLineEdit::editingFinished, this, &GeometryPage::storeBody);
        connect(bMesh_, &QLineEdit::editingFinished, this, &GeometryPage::storeBody);
        connect(bShape_, &QComboBox::currentIndexChanged, this, &GeometryPage::storeBody);
        connect(bTiltRotor_, &QComboBox::currentIndexChanged, this, &GeometryPage::storeBody);
        connect(bMirror_, &QCheckBox::toggled, this, &GeometryPage::storeBody);
        for (auto* s : {bExp_, bOx_, bOy_, bOz_}) connect(s, &QDoubleSpinBox::valueChanged, this, &GeometryPage::storeBody);
        connect(bTilt_, &TiltEditor::edited, this, &GeometryPage::storeBody);
        connect(stations_, &QTableWidget::cellChanged, this, &GeometryPage::storeBody);
        connect(browse, &QPushButton::clicked, this, [this] {
            QString f = QFileDialog::getOpenFileName(this, tr("Сетка тела"), QString(), "STL (*.stl)");
            if (!f.isEmpty()) { bMesh_->setText(f); storeBody(); }
        });
        stack_->addWidget(w);
    }
    // 3 — ротор.
    {
        auto* w = new QWidget;
        auto* f = new QFormLayout(w);
        rId_ = new QLineEdit;
        rRole_ = new QComboBox;
        for (auto& [e, n] : kRotorRoles) rRole_->addItem(tr(n), int(e));
        rD_ = spin(0, 50, 4, " м");
        rBlades_ = new QSpinBox;
        rBlades_->setRange(1, 12);
        rSpin_ = new QComboBox;
        rSpin_->addItem(tr("против часовой (+1)"), 1);
        rSpin_->addItem(tr("по часовой (−1)"), -1);
        rPitch_ = spin(0, 100, 2, " ″");
        rMotor_ = new QLineEdit;
        rTmin_ = spin(-180, 180, 1, "°");
        rTmax_ = spin(-180, 180, 1, "°");
        auto* th = new QHBoxLayout;
        th->addWidget(new QLabel(tr("от")));
        th->addWidget(rTmin_);
        th->addWidget(new QLabel(tr("до")));
        th->addWidget(rTmax_);
        rDucted_ = new QCheckBox(tr("Импеллер / кольцевой винт"));
        rDuct_ = spin(0, 5, 3, " м");
        rVarPitch_ = new QCheckBox(tr("Изменяемый шаг (коллектив в режиме полёта)"));
        rCoax_ = new QComboBox;
        f->addRow(tr("Идентификатор"), rId_);
        f->addRow(tr("Назначение"), rRole_);
        f->addRow(tr("Втулка в крейсере, м"), vec3Row(rHx_, rHy_, rHz_));
        f->addRow(tr("Ось тяги в крейсере"), vec3Row(rTx_, rTy_, rTz_, 1));
        f->addRow(tr("Точка оси наклона, м"), vec3Row(rPx_, rPy_, rPz_));
        f->addRow(tr("Ось наклона"), vec3Row(rAx_, rAy_, rAz_, 1));
        f->addRow(tr("Наклон"), th);
        f->addRow(tr("Диаметр"), rD_);
        f->addRow(tr("Лопастей"), rBlades_);
        f->addRow(tr("Вращение (по тяге, сзади)"), rSpin_);
        f->addRow(tr("Шаг винта"), rPitch_);
        f->addRow(tr("Мотор"), rMotor_);
        f->addRow(QString(), rDucted_);
        f->addRow(tr("Хорда кольца"), rDuct_);
        f->addRow(QString(), rVarPitch_);
        f->addRow(tr("Соосен с"), rCoax_);
        auto* note = new QLabel(tr("Наклон 0° — крейсер, 90° — висение. Неподвижный винт: «от» = «до». "
                                   "Квадрокоптер: ось тяги (0, 0, 1), наклон 0…0."));
        note->setWordWrap(true);
        f->addRow(note);
        for (auto* e : {rId_, rMotor_}) connect(e, &QLineEdit::editingFinished, this, &GeometryPage::storeRotor);
        for (auto* c : {rRole_, rSpin_, rCoax_}) connect(c, &QComboBox::currentIndexChanged, this, &GeometryPage::storeRotor);
        for (auto* c : {rDucted_, rVarPitch_}) connect(c, &QCheckBox::toggled, this, &GeometryPage::storeRotor);
        connect(rBlades_, &QSpinBox::valueChanged, this, &GeometryPage::storeRotor);
        for (auto* s : {rHx_, rHy_, rHz_, rTx_, rTy_, rTz_, rPx_, rPy_, rPz_, rAx_, rAy_, rAz_, rD_, rPitch_, rTmin_, rTmax_, rDuct_})
            connect(s, &QDoubleSpinBox::valueChanged, this, &GeometryPage::storeRotor);
        stack_->addWidget(w);
    }
    // 4 — массы.
    {
        auto* w = new QWidget;
        auto* v = new QVBoxLayout(w);
        masses_ = makeTable({tr("Агрегат"), tr("m, кг (шт.)"), tr("Кол-во"), tr("x, м"), tr("y, м"), tr("z, м"), tr("Группа"), tr("Подвижная часть")});
        masses_->setMinimumHeight(300);
        v->addWidget(withRowButtons(masses_, [this] { storeMasses(); }));
        auto* hint = new QLabel(tr("«Подвижная часть»: rotor:<id>, surface:<id> или gear:px,py,pz:ax,ay,az — масса поворачивается вместе с узлом."));
        hint->setWordWrap(true);
        v->addWidget(hint);
        massInfo_ = new QLabel;
        massInfo_->setWordWrap(true);
        v->addWidget(massInfo_);
        connect(masses_, &QTableWidget::cellChanged, this, &GeometryPage::storeMasses);
        stack_->addWidget(w);
    }
    stack_->addWidget(new QLabel(tr("Выберите узел в дереве слева.")));  // 5 — группа

    installNumericValidation(sections_, {5});
    installNumericValidation(controls_, {0});
    installNumericValidation(stations_, {});
    installNumericValidation(masses_, {0, 6, 7});

    preview_ = new Viewer3D;
    split->addWidget(preview_);
    split->setStretchFactor(0, 0);
    split->setStretchFactor(1, 3);
    split->setStretchFactor(2, 3);
    split->setSizes({240, 620, 500});

    connect(tree_, &QTreeWidget::currentItemChanged, this, [this](QTreeWidgetItem* it) { showItem(it); });
    connect(del, &QPushButton::clicked, this, &GeometryPage::removeCurrent);
    connect(model_, &ProjectModel::projectReset, this, [this] { curKind_ = General; curIndex_ = -1; reload(); });
    connect(model_, &ProjectModel::aircraftChanged, this, &GeometryPage::refreshPreview);
    reload();
}

void GeometryPage::reload() {
    const auto& ac = model_->aircraft();
    const int keepKind = curKind_, keepIdx = curIndex_;
    loading_ = true;
    tree_->clear();
    auto node = [](QTreeWidgetItem* parent, const QString& text, int kind, int idx) {
        auto* it = new QTreeWidgetItem(parent, {text});
        it->setData(0, Qt::UserRole, kind);
        it->setData(0, Qt::UserRole + 1, idx);
        return it;
    };
    auto* gen = new QTreeWidgetItem(tree_, {tr("Общие данные")});
    gen->setData(0, Qt::UserRole, General);
    auto* gs = new QTreeWidgetItem(tree_, {tr("Несущие поверхности (%1)").arg(ac.surfaces.size())});
    gs->setData(0, Qt::UserRole, Group);
    for (int i = 0; i < int(ac.surfaces.size()); ++i)
        node(gs, QString("%1 (%2)").arg(QString::fromStdString(ac.surfaces[size_t(i)].id), surfaceRoleName(ac.surfaces[size_t(i)].role).toLower()), Surface, i);
    auto* gb = new QTreeWidgetItem(tree_, {tr("Тела (%1)").arg(ac.bodies.size())});
    gb->setData(0, Qt::UserRole, Group);
    for (int i = 0; i < int(ac.bodies.size()); ++i) node(gb, QString::fromStdString(ac.bodies[size_t(i)].id), Body, i);
    auto* gr = new QTreeWidgetItem(tree_, {tr("Роторы (%1)").arg(ac.rotors.size())});
    gr->setData(0, Qt::UserRole, Group);
    for (int i = 0; i < int(ac.rotors.size()); ++i)
        node(gr, QString("%1 (%2)").arg(QString::fromStdString(ac.rotors[size_t(i)].id), rotorRoleName(ac.rotors[size_t(i)].role).toLower()), Rotor, i);
    auto* gm = new QTreeWidgetItem(tree_, {tr("Массы (%1)").arg(ac.masses.size())});
    gm->setData(0, Qt::UserRole, Masses);
    tree_->expandAll();
    // Вернуть выбор на тот же узел, если он ещё есть.
    QTreeWidgetItem* sel = gen;
    for (QTreeWidgetItemIterator it(tree_); *it; ++it) {
        const int k = (*it)->data(0, Qt::UserRole).toInt();
        if (k == keepKind && k != Group && (k == General || k == Masses || (*it)->data(0, Qt::UserRole + 1).toInt() == keepIdx)) sel = *it;
    }
    tree_->setCurrentItem(sel);
    loading_ = false;
    showItem(sel);
    refreshPreview();
    preview_->fitAll();
}

bool GeometryPage::selectElement(const QString& where) {
    const auto& ac = model_->aircraft();
    const QString kind = where.section(':', 0, 0), id = where.section(':', 1);
    for (QTreeWidgetItemIterator it(tree_); *it; ++it) {
        const int k = (*it)->data(0, Qt::UserRole).toInt();
        const size_t i = size_t(std::max(0, (*it)->data(0, Qt::UserRole + 1).toInt()));
        const bool hit = (k == Surface && kind == "surface" && QString::fromStdString(ac.surfaces[i].id) == id) ||
                         (k == Body && kind == "body" && QString::fromStdString(ac.bodies[i].id) == id) ||
                         (k == Rotor && kind == "rotor" && QString::fromStdString(ac.rotors[i].id) == id) ||
                         (k == General && kind == "aircraft");
        if (hit) { tree_->setCurrentItem(*it); return true; }
    }
    return false;
}

void GeometryPage::showItem(QTreeWidgetItem* it) {
    if (loading_ || !it) return;
    curKind_ = Kind(it->data(0, Qt::UserRole).toInt());
    curIndex_ = it->data(0, Qt::UserRole + 1).toInt();
    switch (curKind_) {
        case General: loadGeneral(); stack_->setCurrentIndex(0); break;
        case Surface: loadSurface(curIndex_); stack_->setCurrentIndex(1); break;
        case Body: loadBody(curIndex_); stack_->setCurrentIndex(2); break;
        case Rotor: loadRotor(curIndex_); stack_->setCurrentIndex(3); break;
        case Masses: loadMasses(); stack_->setCurrentIndex(4); break;
        case Group: stack_->setCurrentIndex(5); break;
    }
}

void GeometryPage::renameCurrent(const QString& text) {
    if (auto* it = tree_->currentItem()) it->setText(0, text);
}

void GeometryPage::loadGeneral() {
    loading_ = true;
    const auto& ac = model_->aircraft();
    name_->setText(QString::fromStdString(ac.name));
    rev_->setText(QString::fromStdString(ac.revision));
    config_->setText(QString::fromStdString(ac.configuration));
    S_->setValue(ac.refArea);
    cref_->setValue(ac.refChord);
    bref_->setValue(ac.refSpan);
    refX_->setValue(ac.refPoint.x);
    refY_->setValue(ac.refPoint.y);
    refZ_->setValue(ac.refPoint.z);
    loading_ = false;
}

void GeometryPage::storeGeneral() {
    if (loading_) return;
    auto& ac = model_->aircraftMutable();
    ac.name = name_->text().toStdString();
    ac.revision = rev_->text().toStdString();
    ac.configuration = config_->text().toStdString();
    ac.refArea = S_->value();
    ac.refChord = cref_->value();
    ac.refSpan = bref_->value();
    ac.refPoint = {refX_->value(), refY_->value(), refZ_->value()};
    model_->notifyAircraftEdited();
}

void GeometryPage::loadSurface(int i) {
    const auto& s = model_->aircraft().surfaces.at(size_t(i));
    loading_ = true;
    sId_->setText(QString::fromStdString(s.id));
    sRole_->setCurrentIndex(std::max(0, sRole_->findData(int(s.role))));
    sMirror_->setChecked(s.mirrorY);
    sTilt_->set(s.tilt);
    sections_->setRowCount(int(s.sections.size()));
    for (int r = 0; r < int(s.sections.size()); ++r) {
        const auto& w = s.sections[size_t(r)];
        setNum(sections_, r, 0, w.leadingEdge.x);
        setNum(sections_, r, 1, w.leadingEdge.y);
        setNum(sections_, r, 2, w.leadingEdge.z);
        setNum(sections_, r, 3, w.chord);
        setNum(sections_, r, 4, w.incidenceDeg);
        setCell(sections_, r, 5, QString::fromStdString(w.airfoil.name));
    }
    controls_->setRowCount(int(s.controls.size()));
    for (int r = 0; r < int(s.controls.size()); ++r) {
        const auto& c = s.controls[size_t(r)];
        setCell(controls_, r, 0, QString::fromStdString(c.name));
        setNum(controls_, r, 1, c.hingeChordFrac);
        setNum(controls_, r, 2, c.etaStart);
        setNum(controls_, r, 3, c.etaEnd);
        setNum(controls_, r, 4, c.minDeg);
        setNum(controls_, r, 5, c.maxDeg);
        setNum(controls_, r, 6, c.gainSym);
        setNum(controls_, r, 7, c.gainAnti);
    }
    loading_ = false;
    updateSurfaceInfo();
}

void GeometryPage::storeSurface() {
    if (loading_ || curKind_ != Surface) return;
    auto& s = model_->aircraftMutable().surfaces.at(size_t(curIndex_));
    s.id = sId_->text().trimmed().toStdString();
    s.role = SurfaceRole(sRole_->currentData().toInt());
    s.mirrorY = sMirror_->isChecked();
    s.tilt = sTilt_->get();
    std::vector<WingSection> secs;
    for (int r = 0; r < sections_->rowCount(); ++r) {
        WingSection w = r < int(s.sections.size()) ? s.sections[size_t(r)] : WingSection{};
        w.leadingEdge = {cellNum(sections_, r, 0), cellNum(sections_, r, 1), cellNum(sections_, r, 2)};
        w.chord = cellNum(sections_, r, 3);
        w.incidenceDeg = cellNum(sections_, r, 4);
        std::string af = cellText(sections_, r, 5).toStdString();
        if (af != w.airfoil.name) { w.airfoil.name = af; w.airfoil.xy.clear(); }
        secs.push_back(w);
    }
    s.sections = secs;
    std::vector<ControlSurface> ctr;
    for (int r = 0; r < controls_->rowCount(); ++r) {
        ControlSurface c;
        c.name = cellText(controls_, r, 0).toStdString();
        c.hingeChordFrac = cellNum(controls_, r, 1, 0.75);
        c.etaStart = cellNum(controls_, r, 2);
        c.etaEnd = cellNum(controls_, r, 3, 1);
        c.minDeg = cellNum(controls_, r, 4, -25);
        c.maxDeg = cellNum(controls_, r, 5, 25);
        c.gainSym = cellNum(controls_, r, 6, 1);
        c.gainAnti = cellNum(controls_, r, 7, 0);
        ctr.push_back(c);
    }
    s.controls = ctr;
    renameCurrent(QString("%1 (%2)").arg(QString::fromStdString(s.id), surfaceRoleName(s.role).toLower()));
    updateSurfaceInfo();
    model_->notifyAircraftEdited();
}

void GeometryPage::updateSurfaceInfo() {
    if (curKind_ != Surface) return;
    const auto& s = model_->aircraft().surfaces.at(size_t(curIndex_));
    double area = 0, mac = 0, span = 0;
    for (size_t i = 0; i + 1 < s.sections.size(); ++i) {
        const auto &a = s.sections[i], &b = s.sections[i + 1];
        double len = std::hypot(b.leadingEdge.y - a.leadingEdge.y, b.leadingEdge.z - a.leadingEdge.z);
        double A = (a.chord + b.chord) / 2 * len;
        area += A;
        span += len;
        // САХ трапеции: 2/3 (a² + ab + b²)/(a + b), усреднение по площади
        if (a.chord + b.chord > 0) mac += A * 2.0 / 3.0 * (a.chord * a.chord + a.chord * b.chord + b.chord * b.chord) / (a.chord + b.chord);
    }
    const double k = s.mirrorY ? 2 : 1;
    mac = area > 0 ? mac / area : 0;
    area *= k;
    span *= k;
    sInfo_->setText(tr("Площадь %1 м² · размах по панели %2 м · САХ %3 м · удлинение %4")
                        .arg(area, 0, 'f', 4).arg(span, 0, 'f', 3).arg(mac, 0, 'f', 4)
                        .arg(area > 0 ? span * span / area : 0, 0, 'f', 2));
}

void GeometryPage::loadBody(int i) {
    const auto& ac = model_->aircraft();
    const auto& b = ac.bodies.at(size_t(i));
    loading_ = true;
    bId_->setText(QString::fromStdString(b.id));
    bShape_->setCurrentIndex(std::max(0, bShape_->findData(int(b.shape))));
    bExp_->setValue(b.superEllipseExponent);
    bOx_->setValue(b.origin.x); bOy_->setValue(b.origin.y); bOz_->setValue(b.origin.z);
    bMirror_->setChecked(b.mirrorY);
    bTiltRotor_->clear();
    bTiltRotor_->addItem(tr("— нет —"), QString());
    for (const auto& r : ac.rotors) bTiltRotor_->addItem(QString::fromStdString(r.id), QString::fromStdString(r.id));
    bTiltRotor_->setCurrentIndex(std::max(0, bTiltRotor_->findData(QString::fromStdString(b.tiltWithRotor))));
    bTilt_->set(b.tilt);
    bMesh_->setText(QString::fromStdString(b.meshFile));
    stations_->setRowCount(int(b.stations.size()));
    for (int r = 0; r < int(b.stations.size()); ++r) {
        const auto& s = b.stations[size_t(r)];
        setNum(stations_, r, 0, s.x);
        setNum(stations_, r, 1, s.halfWidth);
        setNum(stations_, r, 2, s.zTop);
        setNum(stations_, r, 3, s.zBottom);
        setNum(stations_, r, 4, s.chamfer);
    }
    loading_ = false;
}

void GeometryPage::storeBody() {
    if (loading_ || curKind_ != Body) return;
    auto& b = model_->aircraftMutable().bodies.at(size_t(curIndex_));
    b.id = bId_->text().trimmed().toStdString();
    b.shape = SectionShape(bShape_->currentData().toInt());
    b.superEllipseExponent = bExp_->value();
    b.origin = {bOx_->value(), bOy_->value(), bOz_->value()};
    b.mirrorY = bMirror_->isChecked();
    b.tiltWithRotor = bTiltRotor_->currentData().toString().toStdString();
    b.tilt = bTilt_->get();
    b.meshFile = bMesh_->text().toStdString();
    b.stations.clear();
    for (int r = 0; r < stations_->rowCount(); ++r)
        b.stations.push_back(station(cellNum(stations_, r, 0), cellNum(stations_, r, 1), cellNum(stations_, r, 2),
                                     cellNum(stations_, r, 3), cellNum(stations_, r, 4)));
    renameCurrent(QString::fromStdString(b.id));
    model_->notifyAircraftEdited();
}

void GeometryPage::loadRotor(int i) {
    const auto& ac = model_->aircraft();
    const auto& r = ac.rotors.at(size_t(i));
    loading_ = true;
    rId_->setText(QString::fromStdString(r.id));
    rRole_->setCurrentIndex(std::max(0, rRole_->findData(int(r.role))));
    rHx_->setValue(r.hub.x); rHy_->setValue(r.hub.y); rHz_->setValue(r.hub.z);
    rTx_->setValue(r.thrustAxisCruise.x); rTy_->setValue(r.thrustAxisCruise.y); rTz_->setValue(r.thrustAxisCruise.z);
    rPx_->setValue(r.tiltPivot.x); rPy_->setValue(r.tiltPivot.y); rPz_->setValue(r.tiltPivot.z);
    rAx_->setValue(r.tiltAxis.x); rAy_->setValue(r.tiltAxis.y); rAz_->setValue(r.tiltAxis.z);
    rTmin_->setValue(r.tiltMinDeg);
    rTmax_->setValue(r.tiltMaxDeg);
    rD_->setValue(r.diameter);
    rBlades_->setValue(r.blades);
    rSpin_->setCurrentIndex(r.spin >= 0 ? 0 : 1);
    rPitch_->setValue(r.pitchInch);
    rMotor_->setText(QString::fromStdString(r.motorId));
    rDucted_->setChecked(r.ducted);
    rDuct_->setValue(r.ductChord);
    rVarPitch_->setChecked(r.variablePitch);
    rCoax_->clear();
    rCoax_->addItem(tr("— нет —"), QString());
    for (const auto& o : ac.rotors) if (o.id != r.id) rCoax_->addItem(QString::fromStdString(o.id), QString::fromStdString(o.id));
    rCoax_->setCurrentIndex(std::max(0, rCoax_->findData(QString::fromStdString(r.coaxialWith))));
    loading_ = false;
}

void GeometryPage::storeRotor() {
    if (loading_ || curKind_ != Rotor) return;
    auto& ac = model_->aircraftMutable();
    auto& r = ac.rotors.at(size_t(curIndex_));
    const std::string oldId = r.id;
    r.id = rId_->text().trimmed().toStdString();
    r.role = RotorRole(rRole_->currentData().toInt());
    r.hub = {rHx_->value(), rHy_->value(), rHz_->value()};
    r.thrustAxisCruise = {rTx_->value(), rTy_->value(), rTz_->value()};
    if (r.thrustAxisCruise.norm() < 1e-9) r.thrustAxisCruise = {-1, 0, 0};
    r.tiltPivot = {rPx_->value(), rPy_->value(), rPz_->value()};
    r.tiltAxis = {rAx_->value(), rAy_->value(), rAz_->value()};
    if (r.tiltAxis.norm() < 1e-9) r.tiltAxis = {0, 1, 0};
    r.tiltMinDeg = rTmin_->value();
    r.tiltMaxDeg = rTmax_->value();
    r.diameter = rD_->value();
    r.blades = rBlades_->value();
    r.spin = rSpin_->currentData().toInt();
    r.pitchInch = rPitch_->value();
    r.motorId = rMotor_->text().trimmed().toStdString();
    r.ducted = rDucted_->isChecked();
    r.ductChord = rDuct_->value();
    r.variablePitch = rVarPitch_->isChecked();
    r.coaxialWith = rCoax_->currentData().toString().toStdString();
    const std::string newId = r.id;
    const QString label = QString("%1 (%2)").arg(QString::fromStdString(newId), rotorRoleName(r.role).toLower());
    // Переименование ротора — обновить ссылки на него в режимах, телах и соосных парах.
    if (oldId != newId && !oldId.empty()) {
        for (auto& c : model_->project().cases) {
            if (auto it = c.base.rotors.find(oldId); it != c.base.rotors.end()) {
                auto st = it->second;
                c.base.rotors.erase(it);
                c.base.rotors[newId] = st;
            }
            for (auto& s : c.sweeps) if (s.target == oldId) s.target = newId;
        }
        for (auto& b : ac.bodies) if (b.tiltWithRotor == oldId) b.tiltWithRotor = newId;
        for (auto& o : ac.rotors) if (o.coaxialWith == oldId) o.coaxialWith = newId;
        for (auto& m : ac.masses) if (m.attachedTo == "rotor:" + oldId) m.attachedTo = "rotor:" + newId;
        model_->notifyCasesEdited();
    }
    renameCurrent(label);
    model_->notifyAircraftEdited();
}

void GeometryPage::loadMasses() {
    const auto& ms = model_->aircraft().masses;
    loading_ = true;
    masses_->setRowCount(int(ms.size()));
    for (int r = 0; r < int(ms.size()); ++r) {
        const auto& m = ms[size_t(r)];
        setCell(masses_, r, 0, QString::fromStdString(m.name));
        setNum(masses_, r, 1, m.mass);
        setNum(masses_, r, 2, m.count);
        setNum(masses_, r, 3, m.position.x); setNum(masses_, r, 4, m.position.y); setNum(masses_, r, 5, m.position.z);
        setCell(masses_, r, 6, QString::fromStdString(m.group));
        setCell(masses_, r, 7, QString::fromStdString(m.attachedTo));
    }
    loading_ = false;
    updateMassInfo();
}

void GeometryPage::storeMasses() {
    if (loading_) return;
    auto& ms = model_->aircraftMutable().masses;
    std::vector<MassItem> out;
    for (int r = 0; r < masses_->rowCount(); ++r) {
        MassItem m = r < int(ms.size()) ? ms[size_t(r)] : MassItem{};
        m.name = cellText(masses_, r, 0).toStdString();
        m.mass = cellNum(masses_, r, 1);
        m.count = std::max(0, int(std::lround(cellNum(masses_, r, 2, 1))));
        m.position = {cellNum(masses_, r, 3), cellNum(masses_, r, 4), cellNum(masses_, r, 5)};
        m.group = cellText(masses_, r, 6).toStdString();
        m.attachedTo = cellText(masses_, r, 7).toStdString();
        out.push_back(m);
    }
    ms = out;
    renameCurrent(tr("Массы (%1)").arg(ms.size()));
    updateMassInfo();
    model_->notifyAircraftEdited();
}

void GeometryPage::updateMassInfo() {
    FlightCondition fc;
    MassProperties mp;
    try {
        mp = model_->engine().massProperties(model_->aircraft(), fc);
    } catch (const std::exception& e) {
        massInfo_->setText(tr("Ошибка расчёта масс: %1").arg(QString::fromUtf8(e.what())));
        return;
    }
    if (mp.mass <= 0) { massInfo_->setText(tr("Массы не заданы.")); return; }
    QString groups;
    for (auto& [g, m] : mp.massByGroup) groups += QString("%1 %2 кг; ").arg(QString::fromStdString(g)).arg(m, 0, 'f', 3);
    massInfo_->setText(tr("Итого %1 кг · ЦТ x = %2, y = %3, z = %4 м · %5 % САХ\n%6")
                           .arg(mp.mass, 0, 'f', 3).arg(mp.cg.x, 0, 'f', 4).arg(mp.cg.y, 0, 'f', 4).arg(mp.cg.z, 0, 'f', 4)
                           .arg(mp.cgPercentMac, 0, 'f', 1).arg(groups));
}

void GeometryPage::addNode(Kind kind) {
    auto& ac = model_->aircraftMutable();
    auto uniq = [](const std::string& base, const auto& vec) {
        for (int n = 1;; ++n) {
            std::string id = base + "_" + std::to_string(n);
            bool used = false;
            for (const auto& x : vec) used |= x.id == id;
            if (!used) return id;
        }
    };
    if (kind == Surface) {
        LiftingSurface s;
        s.id = uniq("surface", ac.surfaces);
        WingSection a, b;
        a.chord = 0.3;
        b.chord = 0.2;
        b.leadingEdge = {0.05, 0.5, 0};
        a.airfoil.name = b.airfoil.name = "NACA 0012";
        s.sections = {a, b};
        ac.surfaces.push_back(s);
        curIndex_ = int(ac.surfaces.size()) - 1;
    } else if (kind == Body) {
        vtol::Body b;
        b.id = uniq("body", ac.bodies);
        b.shape = SectionShape::Ellipse;
        b.stations = {station(0, 0, 0.05, 0.05, 0), station(0.2, 0.05, 0.1, 0, 0), station(0.6, 0.05, 0.1, 0, 0), station(0.8, 0, 0.05, 0.05, 0)};
        ac.bodies.push_back(b);
        curIndex_ = int(ac.bodies.size()) - 1;
    } else if (kind == Rotor) {
        vtol::Rotor r;
        r.id = uniq("rotor", ac.rotors);
        r.diameter = 0.3;
        r.tiltMaxDeg = 0;
        ac.rotors.push_back(r);
        curIndex_ = int(ac.rotors.size()) - 1;
    } else {
        return;
    }
    curKind_ = kind;
    model_->notifyAircraftEdited();
    reload();
}

void GeometryPage::removeCurrent() {
    auto& ac = model_->aircraftMutable();
    if (curKind_ == Surface) ac.surfaces.erase(ac.surfaces.begin() + curIndex_);
    else if (curKind_ == Body) ac.bodies.erase(ac.bodies.begin() + curIndex_);
    else if (curKind_ == Rotor) ac.rotors.erase(ac.rotors.begin() + curIndex_);
    else return;
    curKind_ = General;
    curIndex_ = -1;
    model_->notifyAircraftEdited();
    reload();
}

void GeometryPage::refreshPreview() {
    preview_->clearGroup("geometry");
    for (const auto& m : aircraftMeshes(model_->aircraft())) {
        const bool rotor = m.name.rfind("rotor:", 0) == 0;
        FieldMesh mm = m;
        mm.pointScalars.clear();  // в предпросмотре — однотонно
        preview_->addMesh("geometry", mm, rotor ? QColor("#f47230") : QColor("#9db4cc"), rotor ? 0.55f : 1.0f);
    }
}

}  // namespace vtol::gui
