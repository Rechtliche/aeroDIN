// HelpTips.h — справка для новичков во всплывающих подсказках.
// Тексты — из справки «Термины и расчёты aeroDIN» (Claude Doc, разделы по вкладкам) в сокращении: что это и зачем нужно.
// Фильтр событий приложения показывает подсказку у подписи (QLabel), флажка, кнопки, рамки и заголовка столбца таблицы,
// если у виджета нет своей: так подсказки есть и у таблиц, которые строятся заново после каждого расчёта.
#pragma once
#include <QObject>
#include <QString>

namespace vtol::gui {

// Подсказка по подписи окна: «Скорость V∞», «CLα», «T front_r, Н» (имя ротора отбрасывается), «Хорда, м:».
// Пусто — подсказки нет.
QString helpTip(const QString& label);
// Число статей справки (для теста полноты).
int helpTipCount();

class HelpTipFilter : public QObject {
    Q_OBJECT
public:
    using QObject::QObject;
    // Текст, который фильтр покажет для виджета в точке pos (локальные координаты); пусто — ничего.
    static QString tipFor(QObject* widget, const QPoint& pos);

protected:
    bool eventFilter(QObject* obj, QEvent* ev) override;
};

// Ставит фильтр на приложение (один раз).
void installHelpTips();

}  // namespace vtol::gui
