// ResultsPage.h — результаты: таблица точек, графики любых величин серии, распределения по размаху
// и по радиусу винта; FieldsPage — 3D-поля (Cp и др.), след, CAD-оболочка.
#pragma once
#include <QString>
#include <optional>
#include <QWidget>
#include <utility>
#include <vector>

#include "vtol/results.hpp"

class QListWidget;
class QComboBox;
class QSpinBox;
class QTableWidget;
class QLabel;
class QDoubleSpinBox;
class QCheckBox;

namespace vtol::gui {

class ProjectModel;
class PlotWidget;
class Viewer3D;

// Все скалярные величины точки в виде (имя с единицами, значение) — для таблиц и осей графиков.
std::vector<std::pair<QString, double>> pointVariables(const PointResult& p);

using VarRows = std::vector<std::vector<std::pair<QString, double>>>;
// Имена величин для таблицы и осей в порядке появления. Пустое поле = «не считалось» (контракт, п. 4):
// величина, равная нулю во всех точках, скрывается (кроме α, β, V), если showZeros = false.
// computed — величины, которые решатель явно отметил посчитанными (Coefficients.filled, v0.4):
// они показываются и при нуле во всех точках.
QStringList shownVariables(const VarRows& rows, bool showZeros, const QStringList& computed = {});
// Число для таблицы: 5 значащих цифр; остаток округления решателя (|v| < 1e-10) показывается как 0.
QString formatValue(double v);
// Подпись коэффициента: при работающих роторах (есть scalars airframe_*) coeffs включают тягу винтов — «CL (с винтами)».
QString coefficientLabel(const QString& name, bool withRotors);
// Линии, которые не геометрия, а данные для графика (спектры noise: points.x = частота): в 3D не рисуются.
bool isPlotOnlyLine(const std::string& name);
// Коэффициенты, отмеченные посчитанными (пусто, если решатель до v0.4: filled == 0).
QStringList computedVariables(const PointResult& p);

class ResultsPage : public QWidget {
    Q_OBJECT
public:
    explicit ResultsPage(ProjectModel* model, QWidget* parent = nullptr);
    PlotWidget* plot() const { return plot_; }
    void selectResult(int idx);
    void setPlotMode(int mode, const QString& x = {}, const QString& y = {});

signals:
    void showPointIn3D(int resultIndex, int pointIndex);

private:
    void refreshList();
    void refreshResult();
    void refreshPlot();
    const CaseResult* current() const;

    ProjectModel* model_;
    QListWidget* list_;
    QComboBox *mode_, *x_, *y_;
    QSpinBox* point_;
    QTableWidget* table_;
    PlotWidget* plot_;
    QLabel* info_;
    QCheckBox* zeros_;
    QStringList vars_;
};

class FieldsPage : public QWidget {
    Q_OBJECT
public:
    explicit FieldsPage(ProjectModel* model, QWidget* parent = nullptr);
    Viewer3D* viewer() const { return viewer_; }

public slots:
    void showPoint(int resultIndex, int pointIndex);
    // Подсветка узла (замечание, дерево). Если модель из геометрии скрыта полями, узел рисуется поверх поля.
    void highlightElement(const QString& layerName);
    void reloadCad();

private:
    void refreshLayers();
    void refreshScalars();

    ProjectModel* model_;
    Viewer3D* viewer_;
    QComboBox *field_, *cmap_;
    QDoubleSpinBox *lo_, *hi_;
    QListWidget* layers_;
    QCheckBox *cad_, *wire_, *geom_;
    QLabel* title_;
    bool syncing_ = false;
    std::optional<FlightCondition> cond_;  // положение узлов (наклоны) показываемой точки
    void rebuildGeometry();
};

}  // namespace vtol::gui
