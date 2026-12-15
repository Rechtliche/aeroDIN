// GeometryPage.h — модель аппарата любой схемы: общие данные, несущие поверхности, тела, роторы, массы.
// Дерево слева строится из данных (любое число узлов), в центре — редактор выбранного узла,
// справа — 3D-предпросмотр, обновляется при каждой правке.
#pragma once
#include <QWidget>
#include <optional>

#include "vtol/geometry.hpp"

class QTreeWidget;
class QTreeWidgetItem;
class QStackedWidget;
class QLineEdit;
class QCheckBox;
class QComboBox;
class QLabel;
class QTableWidget;
class QDoubleSpinBox;
class QSpinBox;
class QGroupBox;

namespace vtol::gui {

class ProjectModel;
class Viewer3D;

// Редактор поворотного узла (TiltJoint): включатель + ось + пределы + имя управления.
class TiltEditor : public QWidget {
    Q_OBJECT
public:
    explicit TiltEditor(bool withControlName, QWidget* parent = nullptr);
    void set(const std::optional<TiltJoint>& t);
    std::optional<TiltJoint> get() const;
signals:
    void edited();
private:
    QGroupBox* box_;
    QDoubleSpinBox *px_, *py_, *pz_, *ax_, *ay_, *az_, *min_, *max_;
    QLineEdit* control_ = nullptr;
};

class GeometryPage : public QWidget {
    Q_OBJECT
public:
    explicit GeometryPage(ProjectModel* model, QWidget* parent = nullptr);
    Viewer3D* preview() const { return preview_; }
    QTreeWidget* tree() const { return tree_; }
    // Выбрать узел по ссылке DesignFinding::where ("surface:wing", "rotor:front_r", "body:fuselage").
    bool selectElement(const QString& where);

public slots:
    void reload();          // перестроить дерево из модели
    void refreshPreview();

private:
    enum Kind { General, Surface, Body, Rotor, Masses, Group };
    void showItem(QTreeWidgetItem* it);
    void loadGeneral();
    void loadSurface(int i);
    void loadBody(int i);
    void loadRotor(int i);
    void loadMasses();
    void storeGeneral();
    void storeSurface();
    void storeBody();
    void storeRotor();
    void storeMasses();
    void addNode(Kind kind);
    void removeCurrent();
    void updateSurfaceInfo();
    void updateMassInfo();
    void renameCurrent(const QString& text);

    ProjectModel* model_;
    bool loading_ = false;
    Kind curKind_ = General;
    int curIndex_ = -1;

    QTreeWidget* tree_;
    QStackedWidget* stack_;
    Viewer3D* preview_;
    // общие
    QLineEdit *name_, *rev_, *config_;
    QDoubleSpinBox *S_, *cref_, *bref_, *refX_, *refY_, *refZ_;
    // поверхность
    QLineEdit* sId_;
    QComboBox* sRole_;
    QCheckBox* sMirror_;
    TiltEditor* sTilt_;
    QTableWidget *sections_, *controls_;
    QLabel* sInfo_;
    // тело
    QLineEdit *bId_, *bMesh_;
    QComboBox *bShape_, *bTiltRotor_;
    QDoubleSpinBox* bExp_;
    QCheckBox* bMirror_;
    QDoubleSpinBox *bOx_, *bOy_, *bOz_;
    TiltEditor* bTilt_;
    QTableWidget* stations_;
    // ротор
    QLineEdit *rId_, *rMotor_;
    QComboBox *rRole_, *rCoax_, *rSpin_;
    QCheckBox *rDucted_, *rVarPitch_;
    QDoubleSpinBox *rHx_, *rHy_, *rHz_, *rTx_, *rTy_, *rTz_, *rPx_, *rPy_, *rPz_, *rAx_, *rAy_, *rAz_;
    QDoubleSpinBox *rD_, *rPitch_, *rTmin_, *rTmax_, *rDuct_;
    QSpinBox* rBlades_;
    // массы
    QTableWidget* masses_;
    QLabel* massInfo_;
};

QString surfaceRoleName(SurfaceRole r);
QString rotorRoleName(RotorRole r);

}  // namespace vtol::gui
