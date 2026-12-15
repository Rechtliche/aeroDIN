// TableUtil.h — мелкие помощники для таблиц ввода.
#pragma once
#include <QHeaderView>
#include <QLocale>
#include <QStringList>
#include <QTableWidget>
#include <QSignalBlocker>
#include <QColor>
#include <QBrush>

namespace vtol::gui {

inline QTableWidget* makeTable(const QStringList& headers, QWidget* parent = nullptr) {
    auto* t = new QTableWidget(0, int(headers.size()), parent);
    t->setHorizontalHeaderLabels(headers);
    t->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    t->verticalHeader()->setDefaultSectionSize(24);
    t->setSelectionBehavior(QAbstractItemView::SelectRows);
    t->setAlternatingRowColors(true);
    return t;
}

// Числа в таблицах: принимаем и точку, и запятую.
inline double parseNum(QString s, bool* ok = nullptr) {
    s = s.trimmed().replace(',', '.');
    return s.toDouble(ok);
}
inline QString fmtNum(double v, int prec = 6) { return QString::number(v, 'g', prec); }

inline void setCell(QTableWidget* t, int r, int c, const QString& s) {
    auto* it = t->item(r, c);
    if (!it) t->setItem(r, c, it = new QTableWidgetItem);
    it->setText(s);
}
inline void setNum(QTableWidget* t, int r, int c, double v) { setCell(t, r, c, fmtNum(v)); }
inline QString cellText(const QTableWidget* t, int r, int c) {
    auto* it = t->item(r, c);
    return it ? it->text().trimmed() : QString();
}
inline double cellNum(const QTableWidget* t, int r, int c, double def = 0) {
    bool ok = false;
    double v = parseNum(cellText(t, r, c), &ok);
    return ok ? v : def;
}

}  // namespace vtol::gui

namespace vtol::gui {
// Подсветка неверного ввода: в числовых столбцах нечисловой текст — красный фон и подсказка.
inline void installNumericValidation(QTableWidget* t, QList<int> textColumns) {
    QObject::connect(t, &QTableWidget::itemChanged, t, [t, textColumns](QTableWidgetItem* it) {
        if (!it || textColumns.contains(it->column()) || !(it->flags() & Qt::ItemIsEditable)) return;
        bool ok = false;
        parseNum(it->text(), &ok);
        QSignalBlocker b(t);
        it->setBackground(ok ? QBrush() : QBrush(QColor("#f9d0c4")));
        it->setToolTip(ok ? QString() : QObject::tr("Нужно число (точка или запятая). Пока стоит значение по умолчанию."));
    });
}
}  // namespace vtol::gui
