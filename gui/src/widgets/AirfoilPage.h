// AirfoilPage.h — поляры профиля: cl(α), cl(cd), cm(α), K(α), Cp(x) и контур. Решатель panel2d.
#pragma once
#include <QWidget>

class QComboBox;
class QLineEdit;
class QDoubleSpinBox;
class QPushButton;
class QLabel;

namespace vtol::gui {

class ProjectModel;
class PlotWidget;

class AirfoilPage : public QWidget {
    Q_OBJECT
public:
    explicit AirfoilPage(ProjectModel* model, QWidget* parent = nullptr);
    static constexpr const char* kCaseId = "__airfoil_polar";
    PlotWidget* plot(int i) const { return plots_[i]; }

public slots:
    void run();
    void showResult(int resultIndex);

private:
    ProjectModel* model_;
    QComboBox* airfoil_;
    QLineEdit* re_;
    QDoubleSpinBox *mach_, *ncrit_, *a0_, *a1_, *da_, *cpA_;
    QPushButton* run_;
    QLabel* summary_;
    PlotWidget* plots_[6];
};

}  // namespace vtol::gui
