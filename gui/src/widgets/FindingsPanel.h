// FindingsPanel.h — «Замечания к конструкции»: DesignFinding из всех посчитанных случаев.
// Щелчок по замечанию — сигнал elementActivated(where) для подсветки узла в 3D и в дереве модели.
#pragma once
#include <QWidget>
#include <vector>

#include "vtol/results.hpp"

class QTreeWidget;
class QLabel;

namespace vtol::gui {

class ProjectModel;

// Замечания движка (reviewDesign) плюс замечания решателей из CaseResult.findings, без повторов,
// отсортированные по важности (критичные первыми).
std::vector<DesignFinding> collectFindings(ProjectModel& model);

class FindingsPanel : public QWidget {
    Q_OBJECT
public:
    explicit FindingsPanel(ProjectModel* model, QWidget* parent = nullptr);
    int count() const;
    QTreeWidget* tree() const { return tree_; }

public slots:
    void refresh();

signals:
    void elementActivated(const QString& where);
    void countChanged(int critical, int total);

private:
    ProjectModel* model_;
    QTreeWidget* tree_;
    QLabel* summary_;
};

}  // namespace vtol::gui
