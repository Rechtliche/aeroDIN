#include "widgets/PlotWidget.h"

#include <QContextMenuEvent>
#include <QFile>
#include <QFileDialog>
#include <QMenu>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QTextStream>
#include <algorithm>
#include <cmath>
#include <limits>

namespace vtol::gui {

namespace {
// Шаг «красивых» делений: 1, 2, 5 × 10^n.
double niceStep(double range, int target) {
    if (range <= 0) return 1;
    double raw = range / target, mag = std::pow(10.0, std::floor(std::log10(raw)));
    double f = raw / mag;
    return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * mag;
}
QString fmt(double v, double step) {
    int dec = std::clamp(int(-std::floor(std::log10(step) + 1e-9)), 0, 6);
    if (std::abs(v) < step * 1e-6) v = 0;
    if (std::abs(v) >= 1e5 || (std::abs(v) < 1e-3 && v != 0)) return QString::number(v, 'g', 3);
    return QString::number(v, 'f', dec);
}
const QColor kText(0x1f, 0x1f, 0x1f), kText2(0x6b, 0x6b, 0x6b), kGrid(0xe6, 0xe6, 0xe6), kAxis(0xb5, 0xb5, 0xb5);
}  // namespace

QColor PlotWidget::paletteColor(int i) {
    static const QColor c[] = {QColor("#257de0"), QColor("#f47230"), QColor("#00b894"), QColor("#f2a600"),
                               QColor("#ee7fac"), QColor("#008a17"), QColor("#8a63d2"), QColor("#6b6b6b")};
    return c[std::clamp(i, 0, 7)];  // больше 8 серий не красим новыми оттенками
}

PlotWidget::PlotWidget(QWidget* parent) : QWidget(parent) {
    setMouseTracking(true);
    setAutoFillBackground(true);
    QPalette p = palette();
    p.setColor(QPalette::Window, Qt::white);
    setPalette(p);
}

void PlotWidget::clear() {
    series_.clear();
    zoomed_ = false;
    update();
}

void PlotWidget::addSeries(PlotSeries s) {
    if (!s.color.isValid()) s.color = paletteColor(int(series_.size()));
    series_.push_back(std::move(s));
    if (!zoomed_) view_ = dataBounds();
    update();
}

void PlotWidget::setLogX(bool on) {
    logX_ = on;
    zoomed_ = false;
    view_ = dataBounds();
    update();
}

double PlotWidget::tx(double x) const {
    if (!logX_) return x;
    return x > 0 ? std::log10(x) : std::numeric_limits<double>::quiet_NaN();
}

void PlotWidget::resetZoom() {
    zoomed_ = false;
    view_ = dataBounds();
    update();
}

QRectF PlotWidget::dataBounds() const {
    double x0 = std::numeric_limits<double>::max(), x1 = -x0, y0 = x0, y1 = -x0;
    for (const auto& s : series_)
        for (const auto& p : s.pts) {
            const double X = tx(p.x());
            if (!std::isfinite(X) || !std::isfinite(p.y())) continue;
            x0 = std::min(x0, X); x1 = std::max(x1, X);
            y0 = std::min(y0, p.y()); y1 = std::max(y1, p.y());
        }
    if (x0 > x1) return {0, 0, 1, 1};
    if (x1 - x0 < 1e-12) { x0 -= 0.5; x1 += 0.5; }
    if (y1 - y0 < 1e-12) { y0 -= std::max(0.5, std::abs(y0) * 0.1); y1 += std::max(0.5, std::abs(y1) * 0.1); }
    double py = (y1 - y0) * 0.06, px = (x1 - x0) * 0.02;
    return QRectF(QPointF(x0 - px, y0 - py), QPointF(x1 + px, y1 + py));
}

QRect PlotWidget::plotRect() const {
    const int legendW = series_.size() > 1 ? 150 : 0;
    return QRect(64, title_.isEmpty() ? 16 : 36, width() - 64 - 18 - legendW, height() - (title_.isEmpty() ? 16 : 36) - 48);
}

QPointF PlotWidget::toScreen(const QPointF& d, const QRect& pr) const {
    QRectF v = view_;
    if (equal_) {  // одинаковый масштаб по осям
        double sx = pr.width() / v.width(), sy = pr.height() / v.height(), s = std::min(sx, sy);
        QPointF c = v.center();
        v = QRectF(c.x() - pr.width() / s / 2, c.y() - pr.height() / s / 2, pr.width() / s, pr.height() / s);
    }
    double fx = (tx(d.x()) - v.left()) / v.width(), fy = (d.y() - v.top()) / v.height();
    if (invertY_) fy = 1 - fy;
    return {pr.left() + fx * pr.width(), pr.bottom() - fy * pr.height()};
}

QPointF PlotWidget::toData(const QPointF& s, const QRect& pr) const {
    QRectF v = view_;
    if (equal_) {
        double sx = pr.width() / v.width(), sy = pr.height() / v.height(), sc = std::min(sx, sy);
        QPointF c = v.center();
        v = QRectF(c.x() - pr.width() / sc / 2, c.y() - pr.height() / sc / 2, pr.width() / sc, pr.height() / sc);
    }
    double fx = (s.x() - pr.left()) / pr.width(), fy = (pr.bottom() - s.y()) / pr.height();
    if (invertY_) fy = 1 - fy;
    return {v.left() + fx * v.width(), v.top() + fy * v.height()};
}

void PlotWidget::paintEvent(QPaintEvent*) {
    QPainter p(this);
    p.setRenderHint(QPainter::Antialiasing);
    const QRect pr = plotRect();
    QFont f = font();
    p.setFont(f);
    if (!title_.isEmpty()) {
        QFont tf = f;
        tf.setBold(true);
        p.setFont(tf);
        p.setPen(kText);
        p.drawText(QRect(pr.left(), 6, width() - pr.left() - 8, 24), Qt::AlignLeft | Qt::AlignVCenter,
                   p.fontMetrics().elidedText(title_, Qt::ElideRight, width() - pr.left() - 8));
        p.setFont(f);
    }
    if (series_.isEmpty()) {
        p.setPen(kText2);
        p.drawText(rect(), Qt::AlignCenter, placeholder_.isEmpty() ? tr("Нет данных") : placeholder_);
        return;
    }
    // Сетка и подписи делений.
    QPointF d0 = toData(pr.bottomLeft(), pr), d1 = toData(pr.topRight(), pr);
    double xa = std::min(d0.x(), d1.x()), xb = std::max(d0.x(), d1.x());
    double ya = std::min(d0.y(), d1.y()), yb = std::max(d0.y(), d1.y());
    double sx = niceStep(xb - xa, std::max(3, pr.width() / 90)), sy = niceStep(yb - ya, std::max(3, pr.height() / 60));
    p.setPen(QPen(kGrid, 1));
    if (logX_) {   // деления 1, 2, 5 × 10^k; подписи — в исходных единицах
        const bool dense = xb - xa < 2.5;
        for (int k = int(std::floor(xa)); k <= int(std::ceil(xb)); ++k)
            for (int m : {1, 2, 5}) {
                const double v = m * std::pow(10.0, k), L = std::log10(v);
                if (L < xa - 1e-12 || L > xb + 1e-12 || (m != 1 && !dense && m == 2)) continue;
                const double X = toScreen({v, ya}, pr).x();
                p.setPen(QPen(kGrid, 1));
                p.drawLine(QPointF(X, pr.top()), QPointF(X, pr.bottom()));
                p.setPen(kText2);
                p.drawText(QRectF(X - 40, pr.bottom() + 4, 80, 18), Qt::AlignHCenter | Qt::AlignTop,
                           v >= 1e5 || v < 1e-3 ? QString::number(v, 'g', 3) : QString::number(v, 'f', k < 0 ? -k : 0));
            }
    } else
    for (double x = std::ceil(xa / sx) * sx; x <= xb + 1e-12; x += sx) {
        double X = toScreen({x, ya}, pr).x();
        p.setPen(QPen(std::abs(x) < sx * 1e-6 ? kAxis : kGrid, 1));
        p.drawLine(QPointF(X, pr.top()), QPointF(X, pr.bottom()));
        p.setPen(kText2);
        p.drawText(QRectF(X - 40, pr.bottom() + 4, 80, 18), Qt::AlignHCenter | Qt::AlignTop, fmt(x, sx));
    }
    for (double y = std::ceil(ya / sy) * sy; y <= yb + 1e-12; y += sy) {
        double Y = toScreen({xa, y}, pr).y();
        p.setPen(QPen(std::abs(y) < sy * 1e-6 ? kAxis : kGrid, 1));
        p.drawLine(QPointF(pr.left(), Y), QPointF(pr.right(), Y));
        p.setPen(kText2);
        p.drawText(QRectF(0, Y - 9, pr.left() - 6, 18), Qt::AlignRight | Qt::AlignVCenter, fmt(y, sy));
    }
    p.setPen(kText2);
    p.drawText(QRect(pr.left(), pr.bottom() + 22, pr.width(), 20), Qt::AlignHCenter, xLabel_);
    p.save();
    p.translate(14, pr.center().y());
    p.rotate(-90);
    p.drawText(QRect(-pr.height() / 2, -10, pr.height(), 20), Qt::AlignCenter, yLabel_);
    p.restore();

    // Серии.
    p.save();
    p.setClipRect(pr.adjusted(-6, -6, 6, 6));
    for (const auto& s : series_) {
        if (s.lines && s.pts.size() > 1) {
            QPainterPath path;
            bool started = false;
            for (const auto& d : s.pts) {
                if (!std::isfinite(d.y()) || !std::isfinite(tx(d.x()))) { started = false; continue; }
                QPointF q = toScreen(d, pr);
                if (!started) { path.moveTo(q); started = true; } else path.lineTo(q);
            }
            if (s.closed) path.closeSubpath();
            p.setPen(QPen(s.color, 2, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
            p.setBrush(Qt::NoBrush);
            p.drawPath(path);
        }
        if (s.stems) {
            p.setPen(QPen(s.color, 2, Qt::SolidLine, Qt::FlatCap));
            for (const auto& d : s.pts)
                if (std::isfinite(d.y()) && std::isfinite(tx(d.x()))) {
                    const QPointF q = toScreen(d, pr);
                    p.drawLine(QPointF(q.x(), pr.bottom()), q);
                }
        }
        if (s.markers && s.pts.size() <= 400) {
            p.setPen(QPen(Qt::white, 2));  // кольцо цвета фона вокруг маркера
            p.setBrush(s.color);
            for (const auto& d : s.pts)
                if (std::isfinite(d.y()) && std::isfinite(tx(d.x()))) p.drawEllipse(toScreen(d, pr), 4, 4);
        }
    }
    p.restore();

    // Легенда (≥ 2 серий).
    if (series_.size() > 1) {
        int lx = pr.right() + 14, ly = pr.top();
        for (const auto& s : series_) {
            p.setPen(QPen(s.color, 2));
            p.drawLine(lx, ly + 9, lx + 18, ly + 9);
            p.setBrush(s.color);
            p.setPen(QPen(Qt::white, 1.5));
            p.drawEllipse(QPointF(lx + 9, ly + 9), 3.5, 3.5);
            p.setPen(kText);
            p.drawText(QRect(lx + 24, ly, width() - lx - 26, 18), Qt::AlignLeft | Qt::AlignVCenter,
                       p.fontMetrics().elidedText(s.name, Qt::ElideRight, width() - lx - 26));
            ly += 20;
        }
    }

    // Наведение: перекрестие и ближайшая точка.
    if (!dragging_ && pr.contains(hover_)) {
        double best = 30 * 30;
        const PlotSeries* bs = nullptr;
        QPointF bd;
        for (const auto& s : series_)
            for (const auto& d : s.pts) {
                if (!std::isfinite(d.y()) || !std::isfinite(tx(d.x()))) continue;
                QPointF q = toScreen(d, pr);
                double dd = std::pow(q.x() - hover_.x(), 2) + std::pow(q.y() - hover_.y(), 2);
                if (dd < best) { best = dd; bs = &s; bd = d; }
            }
        if (bs) {
            QPointF q = toScreen(bd, pr);
            p.setPen(QPen(kAxis, 1, Qt::DashLine));
            p.drawLine(QPointF(q.x(), pr.top()), QPointF(q.x(), pr.bottom()));
            p.setPen(QPen(Qt::white, 2));
            p.setBrush(bs->color);
            p.drawEllipse(q, 6, 6);
            QString txt = QString("%1\n%2 = %3\n%4 = %5").arg(bs->name, xLabel_.isEmpty() ? "x" : xLabel_)
                              .arg(bd.x(), 0, 'g', 5).arg(yLabel_.isEmpty() ? "y" : yLabel_).arg(bd.y(), 0, 'g', 5);
            QRect tr = p.fontMetrics().boundingRect(QRect(0, 0, 400, 100), Qt::AlignLeft, txt).adjusted(-8, -6, 8, 6);
            tr.moveTopLeft((q + QPointF(12, 12)).toPoint());
            if (tr.right() > width()) tr.moveRight(int(q.x()) - 12);
            if (tr.bottom() > height()) tr.moveBottom(int(q.y()) - 12);
            p.setPen(QPen(kAxis, 1));
            p.setBrush(QColor(255, 255, 255, 240));
            p.drawRoundedRect(tr, 4, 4);
            p.setPen(kText);
            p.drawText(tr.adjusted(8, 6, -8, -6), Qt::AlignLeft, txt);
        }
    }
    if (dragging_) {
        p.setPen(QPen(paletteColor(0), 1, Qt::DashLine));
        p.setBrush(QColor(37, 125, 224, 30));
        p.drawRect(QRect(dragStart_, dragNow_).normalized());
    }
}

void PlotWidget::mousePressEvent(QMouseEvent* e) {
    if (e->button() == Qt::LeftButton && plotRect().contains(e->pos())) {
        dragging_ = true;
        dragStart_ = dragNow_ = e->pos();
    }
}
void PlotWidget::mouseMoveEvent(QMouseEvent* e) {
    hover_ = e->pos();
    if (dragging_) dragNow_ = e->pos();
    update();
}
void PlotWidget::mouseReleaseEvent(QMouseEvent* e) {
    if (!dragging_) return;
    dragging_ = false;
    QRect r = QRect(dragStart_, e->pos()).normalized();
    if (r.width() > 8 && r.height() > 8) {
        const QRect pr = plotRect();
        QPointF a = toData(r.topLeft(), pr), b = toData(r.bottomRight(), pr);
        view_ = QRectF(QPointF(std::min(a.x(), b.x()), std::min(a.y(), b.y())), QPointF(std::max(a.x(), b.x()), std::max(a.y(), b.y())));
        zoomed_ = true;
    }
    update();
}
void PlotWidget::mouseDoubleClickEvent(QMouseEvent*) { resetZoom(); }
void PlotWidget::leaveEvent(QEvent*) { hover_ = {-1, -1}; update(); }

void PlotWidget::contextMenuEvent(QContextMenuEvent* e) {
    QMenu m(this);
    m.addAction(tr("Весь график"), this, &PlotWidget::resetZoom);
    m.addSeparator();
    m.addAction(tr("Сохранить PNG..."), this, [this] {
        QString f = QFileDialog::getSaveFileName(this, tr("Сохранить график"), "plot.png", "PNG (*.png)");
        if (!f.isEmpty()) exportPng(f);
    });
    m.addAction(tr("Сохранить CSV..."), this, [this] {
        QString f = QFileDialog::getSaveFileName(this, tr("Сохранить данные"), "plot.csv", "CSV (*.csv)");
        if (!f.isEmpty()) exportCsv(f);
    });
    m.exec(e->globalPos());
}

bool PlotWidget::exportPng(const QString& path) {
    QPoint h = hover_;
    hover_ = {-1, -1};
    QPixmap pm(size() * 2);
    pm.setDevicePixelRatio(2);
    render(&pm);
    hover_ = h;
    return pm.save(path);
}

bool PlotWidget::exportCsv(const QString& path) const {
    QFile f(path);
    if (!f.open(QIODevice::WriteOnly | QIODevice::Text)) return false;
    QTextStream t(&f);
    t << "series," << (xLabel_.isEmpty() ? "x" : xLabel_) << ',' << (yLabel_.isEmpty() ? "y" : yLabel_) << '\n';
    for (const auto& s : series_)
        for (const auto& p : s.pts) t << '"' << s.name << "\"," << QString::number(p.x(), 'g', 10) << ',' << QString::number(p.y(), 'g', 10) << '\n';
    return true;
}

}  // namespace vtol::gui
