// CasePage.h — режимы полёта (RunCase): рабочая точка, винты, рули, серии (sweep), решатель и его опции.
#pragma once
#include <QWidget>
#include <map>

class QListWidget;
class QLineEdit;
class QComboBox;
class QDoubleSpinBox;
class QCheckBox;
class QTableWidget;
class QFormLayout;
class QGroupBox;
class QPushButton;
class QLabel;

namespace vtol::gui {

class ProjectModel;

class CasePage : public QWidget {
    Q_OBJECT
public:
    explicit CasePage(ProjectModel* model, QWidget* parent = nullptr);
    int currentCase() const;

public slots:
    void reload();

signals:
    void runRequested(int caseIndex);

private:
    void load(int i);
    void store();
    void updateLabels();
    void rebuildOptions();
    void addCase(bool duplicate);
    void removeCase();

    ProjectModel* model_;
    bool loading_ = false;
    int cur_ = -1;

    QListWidget* list_;
    QLineEdit *id_, *label_;
    QComboBox* solver_;
    QLabel* solverInfo_;
    QDoubleSpinBox *V_, *alpha_, *beta_, *alt_, *hag_, *p_, *q_, *r_, *wind_, *windDir_;
    QLabel* atmInfo_;
    QCheckBox* trim_;
    QTableWidget *rotors_, *controls_;
    struct SweepRow { QCheckBox* on; QComboBox* param; QLineEdit* target; QDoubleSpinBox *from, *to, *step; };
    SweepRow sweep_[2];
    QLabel* pointsInfo_;
    QGroupBox* optBox_;
    QFormLayout* optForm_;
    std::map<std::string, QLineEdit*> optEdits_;
    QPushButton *run_, *cancel_;
};

}  // namespace vtol::gui
