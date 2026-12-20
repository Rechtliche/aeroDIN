// AnalysisPage.h — вкладка «Анализ»: результаты специальных решателей на своих подвкладках.
//   Движение (6DOF) — линии "ts:<величина>" от времени и траектория "sim_trajectory" (sim6dof, переход, отказы);
//   Погрешности     — uncertainty: номинал, σ, p05–p95, доли дисперсии по входам;
//   Нагрузки        — loads: Q, Mизг, Mкр, cl по размаху, диаграмма V–n, величины loads_*;
//   Шум             — noise: спектр, направленность, уровни noise_*.
// Графики и таблицы строятся теми же функциями ядра, что и отчёт (vtol/core/report.hpp), — в окне и в отчёте одно и то же.
#pragma once
#include <QWidget>
#include <functional>
#include <vector>

#include "vtol/results.hpp"

class QComboBox;
class QSpinBox;
class QLabel;
class QListWidget;
class QTableWidget;
class QTabWidget;

namespace vtol::gui {

class ProjectModel;
class PlotWidget;

class AnalysisPage : public QWidget {
    Q_OBJECT
public:
    enum Tab { Time = 0, Uncertainty, Loads, Noise, TabCount };
    explicit AnalysisPage(ProjectModel* model, QWidget* parent = nullptr);

    QTabWidget* tabs() const { return tabs_; }
    QComboBox* source(Tab t) const { return src_[t]; }      // случаи с данными этой подвкладки
    QSpinBox* point(Tab t) const { return pt_[t]; }         // номер точки с 1
    QLabel* info(Tab t) const { return info_[t]; }
    PlotWidget* timePlot() const { return timePlot_; }
    PlotWidget* trajectoryPlot() const { return trajPlot_; }
    QListWidget* timeChannels() const { return channels_; }
    QTableWidget* uncertaintyTable() const { return uncTable_; }
    QTableWidget* sharesTable() const { return shareTable_; }
    PlotWidget* spanPlot() const { return spanPlot_; }
    PlotWidget* vnPlot() const { return vnPlot_; }
    QComboBox* spanQuantity() const { return spanQ_; }
    QTableWidget* loadsTable() const { return loadsTable_; }
    PlotWidget* spectrumPlot() const { return specPlot_; }
    PlotWidget* directivityPlot() const { return dirPlot_; }
    QTableWidget* noiseTable() const { return noiseTable_; }

    // Есть ли у точки данные подвкладки (по ним заполняется список случаев).
    static bool hasData(Tab t, const PointResult& p);

public slots:
    void refreshSources();   // после нового результата

private:
    QWidget* makeTab(Tab t, QWidget* body);
    const PointResult* currentPoint(Tab t) const;
    void refresh(Tab t);
    void refreshTime();
    void refreshUncertainty();
    void refreshShares();
    void refreshLoads();
    void refreshNoise();

    ProjectModel* model_;
    QTabWidget* tabs_;
    QComboBox* src_[TabCount] = {};
    QSpinBox* pt_[TabCount] = {};
    QLabel* info_[TabCount] = {};
    PlotWidget *timePlot_, *trajPlot_, *spanPlot_, *vnPlot_, *specPlot_, *dirPlot_;
    QListWidget* channels_;
    QTableWidget *uncTable_, *shareTable_, *loadsTable_, *noiseTable_;
    QComboBox* spanQ_;
    bool syncing_ = false;
};

}  // namespace vtol::gui
