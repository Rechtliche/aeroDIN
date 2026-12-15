// MainWindow.h — главное окно: вкладки Геометрия / Режимы / Профили / Результаты / 3D-поля, журнал, прогресс.
#pragma once
#include <QMainWindow>

class QTabWidget;
class QPlainTextEdit;
class QProgressBar;
class QLabel;
class QDockWidget;

namespace vtol::gui {

class ProjectModel;
class GeometryPage;
class CasePage;
class AirfoilPage;
class ResultsPage;
class FieldsPage;
class FindingsPanel;

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    explicit MainWindow(ProjectModel* model, QWidget* parent = nullptr);
    bool openProject(const QString& path);

    QTabWidget* tabs() const { return tabs_; }
    GeometryPage* geometryPage() const { return geom_; }
    CasePage* casePage() const { return cases_; }
    AirfoilPage* airfoilPage() const { return airfoil_; }
    ResultsPage* resultsPage() const { return results_; }
    FieldsPage* fieldsPage() const { return fields_; }
    FindingsPanel* findingsPanel() const { return findings_; }
    void newFromTemplate(int index);        // индекс в projectTemplates()
    void activateElement(const QString& where);

protected:
    void closeEvent(QCloseEvent*) override;

private:
    bool maybeSave();
    bool save(bool as);
    void importGeometry();
    void exportAvl();
    void updateTitle();
    void appendLog(int level, const QString& text);

    ProjectModel* model_;
    QTabWidget* tabs_;
    GeometryPage* geom_;
    CasePage* cases_;
    AirfoilPage* airfoil_;
    ResultsPage* results_;
    FieldsPage* fields_;
    FindingsPanel* findings_;
    QDockWidget* findingsDock_;
    QPlainTextEdit* log_;
    QProgressBar* progress_;
    QLabel* stage_;
};

}  // namespace vtol::gui
