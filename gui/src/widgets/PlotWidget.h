// PlotWidget.h — 2D-графики (поляры, распределения, серии) на QPainter, без внешних библиотек.
// Мышь: наведение — значения ближайшей точки; протянуть ЛКМ — приблизить область;
// двойной щелчок — весь график; ПКМ — экспорт PNG/CSV.
#pragma once
#include <QColor>
#include <QPointF>
#include <QRectF>
#include <QString>
#include <QVector>
#include <QWidget>

namespace vtol::gui {

struct PlotSeries {
    QString name;
    QVector<QPointF> pts;
    QColor color;          // пусто — взять следующий цвет палитры по порядку
    bool lines = true;
    bool markers = true;
    bool closed = false;   // замкнуть (контур профиля)
    bool stems = false;    // вертикальные линии от низа графика к точкам (тоны спектра)
};

class PlotWidget : public QWidget {
    Q_OBJECT
public:
    explicit PlotWidget(QWidget* parent = nullptr);

    void clear();
    void addSeries(PlotSeries s);
    void setTitle(const QString& t) { title_ = t; update(); }
    void setAxisLabels(const QString& x, const QString& y) { xLabel_ = x; yLabel_ = y; update(); }
    void setInvertY(bool on) { invertY_ = on; update(); }        // для Cp(x)
    void setEqualAspect(bool on) { equal_ = on; update(); }      // для контура профиля
    void setLogX(bool on);                                       // логарифмическая ось X (спектры); x ≤ 0 не рисуются
    bool logX() const { return logX_; }
    void setPlaceholder(const QString& t) { placeholder_ = t; update(); }
    void resetZoom();

    const QVector<PlotSeries>& series() const { return series_; }
    bool exportPng(const QString& path);
    bool exportCsv(const QString& path) const;

    static QColor paletteColor(int i);   // фиксированный порядок категорий

    QSize sizeHint() const override { return {640, 420}; }
    QSize minimumSizeHint() const override { return {260, 180}; }

protected:
    void paintEvent(QPaintEvent*) override;
    void mousePressEvent(QMouseEvent*) override;
    void mouseMoveEvent(QMouseEvent*) override;
    void mouseReleaseEvent(QMouseEvent*) override;
    void mouseDoubleClickEvent(QMouseEvent*) override;
    void leaveEvent(QEvent*) override;
    void contextMenuEvent(QContextMenuEvent*) override;

private:
    QRectF dataBounds() const;
    QRect plotRect() const;
    QPointF toScreen(const QPointF& d, const QRect& pr) const;
    QPointF toData(const QPointF& s, const QRect& pr) const;

    QVector<PlotSeries> series_;
    QString title_, xLabel_, yLabel_, placeholder_;
    bool invertY_ = false, equal_ = false, logX_ = false;
    double tx(double x) const;   // x → координата оси (lg x при логарифмической)
    QRectF view_;          // текущая область данных
    bool zoomed_ = false;
    QPoint dragStart_, dragNow_;
    bool dragging_ = false;
    QPoint hover_{-1, -1};
};

}  // namespace vtol::gui
