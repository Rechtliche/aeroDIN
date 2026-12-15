// AirfoilPage.h — поляры профиля: cl(α), cl(cd), cm(α), K(α), Cp(x) и контур. Решатель panel2d.
// Контракт v0.4: одна поляра = один RunCase с Sweep по alpha; опции Re, Mach, nCrit, viscous и
// airfoil (имя) либо surface + section. Несколько Re считаются по очереди, по одному расчёту на Re.
#pragma once
#include <QWidget>
#include <vector>

#include "vtol/results.hpp"

class QComboBox;
class QLineEdit;
class QDoubleSpinBox;
class QPushButton;
class QLabel;
class QCheckBox;

namespace vtol::gui {

class ProjectModel;
class PlotWidget;

class AirfoilPage : public QWidget {
    Q_OBJECT
public:
    explicit AirfoilPage(ProjectModel* model, QWidget* parent = nullptr);
    static constexpr const char* kCaseId = "__airfoil_polar";
    PlotWidget* plot(int i) const { return plots_[i]; }
    bool busy() const { return !queue_.empty() || active_; }

    // Разбор списка Re («200000, 3e5; 500 000»). Пустой список = ошибка ввода (сообщение в *error).
    static std::vector<double> parseReList(const QString& text, QString* error);
    // Точки одной поляры из результата расчёта: polars[] точки или, если их нет, α из условия + CL/CD/Cm.
    static std::vector<PolarPoint> polarPoints(const CaseResult& r);
    // Cp(x/c) точки: Polar.cpX/cp, иначе линия (x = points.x, Cp = scalar), иначе поле с pointScalars["Cp"].
    static std::vector<std::pair<double, double>> pointCp(const PointResult& p);

public slots:
    void run();
    void showResult(int resultIndex);

private:
    void startNext();
    void redraw();

    ProjectModel* model_;
    QCheckBox* viscous_;
    std::vector<double> queue_;        // Re, ещё не посчитанные
    bool active_ = false;              // идёт расчёт, запущенный этой страницей
    double curRe_ = 0;
    std::vector<std::pair<double, CaseResult>> runs_;  // (Re, результат)
    QComboBox* airfoil_;
    QLineEdit* re_;
    QDoubleSpinBox *mach_, *ncrit_, *a0_, *a1_, *da_, *cpA_;
    QPushButton* run_;
    QLabel* summary_;
    PlotWidget* plots_[6];
};

}  // namespace vtol::gui
