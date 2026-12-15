#include "ProjectModel.h"

#include "CpuState.h"

#include <QDir>
#include <QFileInfo>
#include <QMetaObject>
#include <QPointer>
#include <stdexcept>

namespace vtol::gui {

ProjectModel::ProjectModel(std::unique_ptr<IEngine> engine, bool stub, QObject* parent)
    : QObject(parent), engine_(std::move(engine)), stub_(stub) {}

ProjectModel::~ProjectModel() {
    if (job_) engine_->cancel(job_);
    engine_.reset();  // движок дожидается своих потоков
}

void ProjectModel::newProject() {
    project_ = Project{};
    project_.aircraft.name = "Новый аппарат";
    setModified(false);
    emit projectReset();
}

void ProjectModel::newProject(const Project& t) {
    project_ = t;
    project_.path.clear();
    project_.results.clear();
    setModified(true);  // шаблон ещё не сохранён
    emit projectReset();
}

bool ProjectModel::open(const QString& path, QString* error) {
    try {
        project_ = engine_->loadProject(QDir::toNativeSeparators(path).toStdString());
        project_.path = path.toStdString();
    } catch (const std::exception& e) {
        if (error) *error = QString::fromUtf8(e.what());
        return false;
    }
    setModified(false);
    emit projectReset();
    emit log(0, tr("Открыт проект %1").arg(QFileInfo(path).fileName()));
    for (const auto& w : engine_->validate(project_.aircraft)) emit log(1, QString::fromStdString(w));
    return true;
}

bool ProjectModel::save(const QString& path, QString* error) {
    try {
        engine_->saveProject(project_, path.toStdString());
        project_.path = path.toStdString();
    } catch (const std::exception& e) {
        if (error) *error = QString::fromUtf8(e.what());
        return false;
    }
    setModified(false);
    emit log(0, tr("Сохранено: %1").arg(path));
    return true;
}

void ProjectModel::setAircraft(const Aircraft& ac) {
    project_.aircraft = ac;
    notifyAircraftEdited();
}

void ProjectModel::notifyAircraftEdited() {
    setModified(true);
    emit aircraftChanged();
}

void ProjectModel::notifyCasesEdited() {
    setModified(true);
    emit casesChanged();
}

bool ProjectModel::runCase(const RunCase& rc) {
    if (job_) return false;
    for (const auto& w : engine_->validate(project_.aircraft)) emit log(1, QString::fromStdString(w));
    QPointer<ProjectModel> self(this);
    JobEvents ev;
    // События приходят из рабочего потока движка: каждое перекладываем в UI-поток.
    ev.onProgress = [self](JobId, double f, const std::string& s) {
        QString st = QString::fromStdString(s);
        if (self) QMetaObject::invokeMethod(self.data(), [self, f, st] { if (self) emit self->runProgress(f, st); }, Qt::QueuedConnection);
    };
    ev.onLog = [self](JobId, const Message& m) {
        int lvl = int(m.level);
        QString t = QString::fromStdString(m.text);
        if (self) QMetaObject::invokeMethod(self.data(), [self, lvl, t] { if (self) emit self->log(lvl, t); }, Qt::QueuedConnection);
    };
    ev.onFinished = [self](JobId, const CaseResult& r) {
        if (!self) return;
        QMetaObject::invokeMethod(self.data(), [self, r] {
            if (!self) return;
            self->job_ = 0;
            auto& res = self->project_.results;
            // Последний результат по caseId заменяет предыдущий.
            auto it = std::find_if(res.begin(), res.end(), [&](const CaseResult& x) { return x.caseId == r.caseId; });
            int idx;
            if (it != res.end()) { *it = r; idx = int(it - res.begin()); }
            else { res.push_back(r); idx = int(res.size()) - 1; }
            for (const auto& m : r.messages) emit self->log(int(m.level), QString::fromStdString(m.text));
            int bad = 0;
            for (const auto& p : r.points) if (p.status != Status::Ok) ++bad;
            emit self->log(r.status == Status::Ok ? 0 : 1,
                           tr("%1: %2 точек за %3 с%4")
                               .arg(r.caseId.rfind("__", 0) == 0 ? tr("Поляры профиля") : tr("Случай «%1»").arg(QString::fromStdString(r.caseId))).arg(r.points.size())
                               .arg(r.wallTimeSec, 0, 'f', 2)
                               .arg(bad ? tr(", не сошлось: %1").arg(bad) : QString()));
            emit self->resultsChanged();
            emit self->runFinished(idx);
        }, Qt::QueuedConnection);
    };
    // Потоки расчёта наследуют векторное состояние этого потока; после виджетов Qt оно «грязное»
    // и замедляет физику в ~5 раз (см. CpuState.h). Чистим перед созданием потоков.
    clearUpperVectorState();
    job_ = engine_->run(project_.aircraft, rc, std::move(ev));
    emit runStarted(QString::fromStdString(rc.id));
    return true;
}

void ProjectModel::cancelRun() {
    if (job_) {
        engine_->cancel(job_);
        emit log(1, tr("Отмена расчёта..."));
    }
}

void ProjectModel::clearResults() {
    project_.results.clear();
    emit resultsChanged();
}

QString ProjectModel::resolvePath(const std::string& rel) const {
    QString r = QString::fromStdString(rel);
    if (r.isEmpty() || QFileInfo(r).isAbsolute() || project_.path.empty()) return r;
    return QFileInfo(QString::fromStdString(project_.path)).dir().filePath(r);
}

void ProjectModel::setModified(bool m) {
    if (modified_ != m) {
        modified_ = m;
        emit modifiedChanged(m);
    }
}

}  // namespace vtol::gui
