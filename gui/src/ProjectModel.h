// ProjectModel.h — состояние открытого проекта и мост к IEngine.
// События движка приходят из рабочего потока; модель перекладывает их в UI-поток (Qt::QueuedConnection).
#pragma once
#include <QObject>
#include <QString>
#include <memory>

#include "vtol/engine.hpp"

namespace vtol::gui {

class ProjectModel : public QObject {
    Q_OBJECT
public:
    explicit ProjectModel(std::unique_ptr<IEngine> engine, bool engineIsStub, QObject* parent = nullptr);
    ~ProjectModel() override;

    IEngine& engine() { return *engine_; }
    bool engineIsStub() const { return stub_; }

    Project& project() { return project_; }
    const Aircraft& aircraft() const { return project_.aircraft; }
    Aircraft& aircraftMutable() { return project_.aircraft; }
    QString path() const { return QString::fromStdString(project_.path); }
    bool modified() const { return modified_; }

    void newProject();
    void newProject(const Project& fromTemplate);
    bool open(const QString& path, QString* error);
    bool save(const QString& path, QString* error);

    void setAircraft(const Aircraft& ac);   // заменить целиком (импорт)
    void notifyAircraftEdited();             // после правок через aircraftMutable()
    void notifyCasesEdited();

    // Запуск расчёта. Возвращает false, если уже идёт расчёт.
    bool runCase(const RunCase& rc);
    void cancelRun();
    bool running() const { return job_ != 0; }

    const std::vector<CaseResult>& results() const { return project_.results; }
    void clearResults();

    QString resolvePath(const std::string& relative) const;  // относительно файла проекта

signals:
    void projectReset();
    void aircraftChanged();
    void casesChanged();
    void modifiedChanged(bool);
    void runStarted(QString caseId);
    void runProgress(double fraction, QString stage);
    void runFinished(int resultIndex);
    void resultsChanged();
    void log(int level, QString text);   // level: 0 info, 1 warning, 2 error

private:
    void setModified(bool m);

    std::unique_ptr<IEngine> engine_;
    bool stub_;
    Project project_;
    bool modified_ = false;
    JobId job_ = 0;
};

}  // namespace vtol::gui
