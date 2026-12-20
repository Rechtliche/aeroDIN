// ReportExport.h — отчёт о расчёте из окна: HTML (как vtol_cli --report) и PDF через Qt.
// Модель отчёта строит ядро (vtol/core/report.hpp); здесь — сбор данных проекта, PDF и окно настройки.
#pragma once
#include <QDialog>
#include <QImage>
#include <QString>
#include <QStringList>
#include <vector>

#include "vtol/core/report.hpp"

class QListWidget;
class QLineEdit;

namespace vtol::gui {

class ProjectModel;
class PlotWidget;

// Данные отчёта из проекта: аппарат, массы, случаи, выбранные результаты (индексы в model.results(); пусто — все),
// решатели, reviewDesign. Эталоны — отдельно (readReferences).
core::ReportInput reportInputFrom(ProjectModel& model, const std::vector<int>& resultIndices = {});

// График отчёта в PlotWidget (те же серии и подписи; цвета — палитра окна).
void fillPlot(PlotWidget* plot, const core::ReportChart& chart);
// Картинка графика: size — в логических точках, dpr — масштаб (2 — для печати).
QImage renderChart(const core::ReportChart& chart, QSize size = {720, 380}, qreal dpr = 2.0);

// PDF A4 через QTextDocument: таблицы и текст — HTML ядра (richTextSubset), графики — картинки renderChart.
bool writeReportPdf(const core::ReportDocument& doc, const QString& path, QString* error);
bool writeReportHtml(const core::ReportDocument& doc, const QString& path, QString* error);
// По расширению: .pdf — PDF, иначе HTML.
bool writeReport(const core::ReportDocument& doc, const QString& path, QString* error);

// Весь путь окна: данные проекта → эталоны (если путь не пуст) → отчёт → файл (.pdf или .html).
// resultIndices пусто — ошибка «не выбраны случаи». doc (если не nullptr) получает модель отчёта — для проверки.
bool exportProjectReport(ProjectModel& model, const QString& path, const std::vector<int>& resultIndices,
                         const QString& referencesPath, const QString& title, QString* error,
                         core::ReportDocument* doc = nullptr);

// «Файл → Отчёт о расчёте…»: какие случаи, файл эталонов, заголовок.
class ReportDialog : public QDialog {
    Q_OBJECT
public:
    explicit ReportDialog(ProjectModel* model, QWidget* parent = nullptr);
    std::vector<int> selectedResults() const;
    QString referencesPath() const;
    QString title() const;
    void setReferencesPath(const QString& p);

private:
    ProjectModel* model_;
    QListWidget* list_;
    QLineEdit *refs_, *title_;
};

}  // namespace vtol::gui
