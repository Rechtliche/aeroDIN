// Viewer3D.h — 3D-окно: геометрия аппарата, STL-оболочка, поля результатов (Cp и др.), линии следа.
// Свой рендер на QOpenGLWidget (OpenGL 3.3 core). Слои группируются: "geometry", "cad", "results".
// Мышь: ЛКМ — вращать, ПКМ/СКМ — сдвиг, колесо — масштаб, двойной щелчок — показать всё.
#pragma once
#include <QColor>
#include <QMatrix4x4>
#include <QOpenGLExtraFunctions>
#include <QOpenGLWidget>
#include <QString>
#include <QStringList>
#include <QVector3D>
#include <map>
#include <memory>
#include <vector>

#include "MeshBuilder.h"
#include "vtol/results.hpp"

class QOpenGLShaderProgram;
class QPainter;

namespace vtol::gui {

enum class ColorMap { Diverging, Sequential, Rainbow };

class Viewer3D : public QOpenGLWidget, protected QOpenGLExtraFunctions {
    Q_OBJECT
public:
    explicit Viewer3D(QWidget* parent = nullptr);
    ~Viewer3D() override;

    void clearGroup(const QString& group);
    void addMesh(const QString& group, const FieldMesh& m, const QColor& color, float opacity = 1.0f);
    void addStl(const QString& group, const QString& name, const StlMesh& m, const QColor& color, float opacity = 1.0f);
    void addPolyline(const QString& group, const Polyline& l, const QColor& color);

    QStringList layerNames() const;
    void setLayerVisible(const QString& name, bool on);
    bool layerVisible(const QString& name) const;
    void setLayerOpacity(const QString& name, float a);

    QStringList availableScalars() const;     // по видимым слоям
    void setScalar(const QString& name);      // пусто — однотонная заливка
    QString scalar() const { return scalar_; }
    void setColorMap(ColorMap m);
    void setAutoRange();
    void setRange(double lo, double hi);
    double rangeLo() const { return lo_; }
    double rangeHi() const { return hi_; }

    void setWireframe(bool on) { wire_ = on; update(); }
    // Подсветка узла: слой с этим именем или «имя_…» (поле результата узла). Пусто — снять.
    void setHighlight(const QString& name);
    QStringList highlighted() const;
    enum class View { Iso, Front, Side, Top };
    void setView(View v);
    void fitAll();
    QString glInfo() const { return glInfo_; }

signals:
    void layersChanged();
    void rangeChanged(double lo, double hi);

protected:
    void initializeGL() override;
    void paintGL() override;
    void resizeGL(int, int) override {}
    void mousePressEvent(QMouseEvent*) override;
    void mouseMoveEvent(QMouseEvent*) override;
    void mouseDoubleClickEvent(QMouseEvent*) override;
    void wheelEvent(QWheelEvent*) override;

private:
    struct Layer;
    void recolor(Layer& L);
    void recolorAll();
    void upload(Layer& L);
    void destroyGl(Layer& L);
    QVector3D mapColor(double v) const;
    QMatrix4x4 viewMatrix() const;
    QMatrix4x4 projMatrix() const;
    friend class ViewerOverlay;
    void drawOverlay(QPainter& p);
    QWidget* overlay_ = nullptr;   // шкала и оси — обычным виджетом поверх GL (QPainter в paintGL ненадёжен в core-профиле)

    std::vector<std::unique_ptr<Layer>> layers_;
    std::unique_ptr<QOpenGLShaderProgram> prog_;
    bool glReady_ = false;
    QString glInfo_;

    QString scalar_;
    ColorMap cmap_ = ColorMap::Diverging;
    double lo_ = 0, hi_ = 1;
    bool manualRange_ = false;
    bool wire_ = false;

    QVector3D target_{0.8f, 0, 0.15f};
    float dist_ = 4, yaw_ = -135, pitch_ = 25;  // градусы
    QPoint last_;
};

}  // namespace vtol::gui
