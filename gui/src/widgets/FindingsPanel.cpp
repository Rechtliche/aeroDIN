#include "widgets/FindingsPanel.h"

#include <QHeaderView>
#include <QLabel>
#include <QTreeWidget>
#include <QVBoxLayout>
#include <algorithm>
#include <set>
#include <tuple>

#include "ProjectModel.h"

namespace vtol::gui {

std::vector<DesignFinding> collectFindings(ProjectModel& model) {
    std::vector<DesignFinding> all;
    try {
        all = model.engine().reviewDesign(model.aircraft(), model.results());
    } catch (const std::exception& e) {
        DesignFinding f;
        f.severity = DesignFinding::Severity::Warning;
        f.code = "review_failed";
        f.text = std::string("Обзор конструкции не выполнен: ") + e.what();
        f.where = "aircraft";
        all.push_back(f);
    }
    for (const auto& r : model.results()) {
        all.insert(all.end(), r.findings.begin(), r.findings.end());
        for (const auto& p : r.points) all.insert(all.end(), p.findings.begin(), p.findings.end());
    }
    std::set<std::tuple<std::string, std::string, std::string>> seen;
    std::vector<DesignFinding> out;
    for (auto& f : all)
        if (seen.insert({f.code, f.where, f.text}).second) out.push_back(f);
    std::stable_sort(out.begin(), out.end(), [](const DesignFinding& a, const DesignFinding& b) { return a.severity > b.severity; });
    return out;
}

FindingsPanel::FindingsPanel(ProjectModel* model, QWidget* parent) : QWidget(parent), model_(model) {
    auto* v = new QVBoxLayout(this);
    v->setContentsMargins(2, 2, 2, 2);
    summary_ = new QLabel;
    v->addWidget(summary_);
    tree_ = new QTreeWidget;
    tree_->setHeaderLabels({tr("Важность"), tr("Где"), tr("Замечание"), tr("Значение / порог"), tr("Что изменить")});
    tree_->setRootIsDecorated(false);
    tree_->setWordWrap(true);
    tree_->setAlternatingRowColors(true);
    tree_->header()->setSectionResizeMode(2, QHeaderView::Stretch);
    tree_->header()->setSectionResizeMode(4, QHeaderView::Stretch);
    v->addWidget(tree_);
    connect(tree_, &QTreeWidget::currentItemChanged, this, [this](QTreeWidgetItem* it) {
        if (it) emit elementActivated(it->data(0, Qt::UserRole).toString());
    });
    connect(model_, &ProjectModel::resultsChanged, this, &FindingsPanel::refresh);
    connect(model_, &ProjectModel::projectReset, this, &FindingsPanel::refresh);
    refresh();
}

int FindingsPanel::count() const { return tree_->topLevelItemCount(); }

void FindingsPanel::refresh() {
    tree_->clear();
    const auto fs = collectFindings(*model_);
    int crit = 0;
    for (const auto& f : fs) {
        // Важность — значком и словом, не только цветом.
        static const char* sev[] = {"ℹ инфо", "⚠ внимание", "✖ критично"};
        const int s = std::clamp(int(f.severity), 0, 2);
        if (s == 2) ++crit;
        QString val;
        if (f.value != 0 || f.threshold != 0) {
            const QString u = f.unit.empty() ? QString() : " " + QString::fromStdString(f.unit);
            val = QString("%1%3 / %2%3").arg(f.value, 0, 'g', 4).arg(f.threshold, 0, 'g', 4).arg(u);
        }
        auto* it = new QTreeWidgetItem({tr(sev[s]), QString::fromStdString(f.where), QString::fromStdString(f.text), val,
                                        QString::fromStdString(f.suggestion)});
        it->setData(0, Qt::UserRole, QString::fromStdString(f.where));
        it->setToolTip(2, QString::fromStdString(f.code + " · " + f.category));
        if (s == 2) it->setForeground(0, QColor("#b3261e"));
        else if (s == 1) it->setForeground(0, QColor("#8a5a00"));
        tree_->addTopLevelItem(it);
    }
    for (int c : {0, 1, 3}) tree_->resizeColumnToContents(c);
    summary_->setText(fs.empty() ? (model_->results().empty() ? tr("Замечаний нет: ещё ничего не посчитано.")
                                                              : tr("Замечаний нет по посчитанным случаям."))
                                 : tr("Замечаний: %1, из них критичных: %2. Щелчок — показать узел в 3D.").arg(fs.size()).arg(crit));
    emit countChanged(crit, int(fs.size()));
}

}  // namespace vtol::gui
