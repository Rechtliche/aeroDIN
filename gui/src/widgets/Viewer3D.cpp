#include "widgets/Viewer3D.h"

#include <QMouseEvent>
#include <QOpenGLBuffer>
#include <QOpenGLShaderProgram>
#include <QOpenGLVertexArrayObject>
#include <QPainter>
#include <QWheelEvent>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

namespace vtol::gui {

struct Viewer3D::Layer {
    QString group, name;
    bool lines = false;
    bool visible = true;
    float opacity = 1;
    QColor color;
    std::vector<float> xyz;                                // по вершинам треугольников (или отрезков)
    std::map<QString, std::vector<float>> scalars;         // по тем же вершинам
    std::vector<float> rgb;
    QOpenGLVertexArrayObject* vao = nullptr;
    QOpenGLBuffer* vboPos = nullptr;
    QOpenGLBuffer* vboCol = nullptr;
    bool dirtyPos = true, dirtyCol = true;
    bool highlight = false;
    float bmin[3]{}, bmax[3]{};
};

namespace {
const char* kVs = R"(#version 330 core
layout(location = 0) in vec3 aPos;
layout(location = 1) in vec3 aCol;
uniform mat4 uMv;
uniform mat4 uP;
out vec3 vPos;
out vec3 vCol;
void main() {
    vec4 p = uMv * vec4(aPos, 1.0);
    vPos = p.xyz;
    vCol = aCol;
    gl_Position = uP * p;
})";
const char* kFs = R"(#version 330 core
in vec3 vPos;
in vec3 vCol;
uniform int uLit;
uniform float uAlpha;
out vec4 frag;
void main() {
    vec3 c = vCol;
    if (uLit == 1) {
        vec3 n = normalize(cross(dFdx(vPos), dFdy(vPos)));   // плоская нормаль грани
        vec3 l = normalize(vec3(0.3, 0.5, 1.0));
        float d = abs(dot(n, l));                              // двусторонний свет
        c = c * (0.35 + 0.65 * d) + vec3(0.08) * pow(d, 24.0);
    }
    frag = vec4(c, uAlpha);
})";

QVector3D lerp(const QVector3D& a, const QVector3D& b, float t) { return a + (b - a) * t; }
QVector3D hex(unsigned v) { return QVector3D(((v >> 16) & 255) / 255.f, ((v >> 8) & 255) / 255.f, (v & 255) / 255.f); }
}  // namespace

// Прозрачный для мыши слой поверх GL-окна: шкала цвета, оси, сообщения.
class ViewerOverlay : public QWidget {
public:
    explicit ViewerOverlay(Viewer3D* v) : QWidget(v), v_(v) {
        setAttribute(Qt::WA_TransparentForMouseEvents);
        setAttribute(Qt::WA_NoSystemBackground);
        setAttribute(Qt::WA_TranslucentBackground);
    }
protected:
    void paintEvent(QPaintEvent*) override {
        QPainter p(this);
        v_->drawOverlay(p);
    }
private:
    Viewer3D* v_;
};

Viewer3D::Viewer3D(QWidget* parent) : QOpenGLWidget(parent) {
    setMinimumSize(320, 240);
    setFocusPolicy(Qt::StrongFocus);
    overlay_ = new ViewerOverlay(this);
}

Viewer3D::~Viewer3D() {
    makeCurrent();
    for (auto& L : layers_) destroyGl(*L);
    prog_.reset();
    doneCurrent();
}

void Viewer3D::destroyGl(Layer& L) {
    delete L.vao; delete L.vboPos; delete L.vboCol;
    L.vao = nullptr; L.vboPos = L.vboCol = nullptr;
}

void Viewer3D::clearGroup(const QString& group) {
    if (glReady_) makeCurrent();
    for (auto& L : layers_) if (L->group == group && glReady_) destroyGl(*L);
    if (glReady_) doneCurrent();
    layers_.erase(std::remove_if(layers_.begin(), layers_.end(), [&](auto& L) { return L->group == group; }), layers_.end());
    if (!manualRange_) setAutoRange();
    emit layersChanged();
    update();
}

static void bbox(std::vector<float>& xyz, float* mn, float* mx) {
    for (int k = 0; k < 3; ++k) { mn[k] = std::numeric_limits<float>::max(); mx[k] = -mn[k]; }
    for (size_t i = 0; i < xyz.size(); ++i) { mn[i % 3] = std::min(mn[i % 3], xyz[i]); mx[i % 3] = std::max(mx[i % 3], xyz[i]); }
}

void Viewer3D::addMesh(const QString& group, const FieldMesh& m, const QColor& color, float opacity) {
    auto L = std::make_unique<Layer>();
    L->group = group;
    L->name = QString::fromStdString(m.name);
    L->color = color;
    L->opacity = opacity;
    std::vector<int> idx;
    for (const auto& c : m.cells) {
        if (m.kind != FieldMesh::CellKind::Polygon) break;  // объёмные ячейки: показываем только полигоны
        for (size_t i = 1; i + 1 < c.size(); ++i) { idx.push_back(c[0]); idx.push_back(c[i]); idx.push_back(c[i + 1]); }
    }
    L->xyz.reserve(idx.size() * 3);
    for (int i : idx) {
        if (i < 0 || size_t(i) >= m.points.size()) { L->xyz.insert(L->xyz.end(), {0, 0, 0}); continue; }
        const auto& p = m.points[size_t(i)];
        L->xyz.insert(L->xyz.end(), {float(p.x), float(p.y), float(p.z)});
    }
    for (const auto& [name, v] : m.pointScalars) {
        if (v.size() != m.points.size()) continue;
        auto& s = L->scalars[QString::fromStdString(name)];
        s.reserve(idx.size());
        for (int i : idx) s.push_back(i >= 0 && size_t(i) < v.size() ? float(v[size_t(i)]) : 0.f);
    }
    for (const auto& [name, v] : m.cellScalars) {  // ячейковые величины — разнести по вершинам
        if (v.size() != m.cells.size()) continue;
        auto& s = L->scalars[QString::fromStdString(name) + " (яч.)"];
        for (size_t c = 0; c < m.cells.size(); ++c)
            for (size_t i = 1; i + 1 < m.cells[c].size(); ++i) s.insert(s.end(), 3, float(v[c]));
    }
    bbox(L->xyz, L->bmin, L->bmax);
    recolor(*L);
    layers_.push_back(std::move(L));
    if (!manualRange_) setAutoRange();
    emit layersChanged();
    update();
}

void Viewer3D::addStl(const QString& group, const QString& name, const StlMesh& m, const QColor& color, float opacity) {
    auto L = std::make_unique<Layer>();
    L->group = group;
    L->name = name;
    L->color = color;
    L->opacity = opacity;
    L->xyz = m.xyz;
    bbox(L->xyz, L->bmin, L->bmax);
    recolor(*L);
    layers_.push_back(std::move(L));
    emit layersChanged();
    update();
}

void Viewer3D::addPolyline(const QString& group, const Polyline& l, const QColor& color) {
    auto L = std::make_unique<Layer>();
    L->group = group;
    L->name = QString::fromStdString(l.name);
    L->lines = true;
    L->color = color;
    for (size_t i = 0; i + 1 < l.points.size(); ++i)
        for (size_t j : {i, i + 1}) L->xyz.insert(L->xyz.end(), {float(l.points[j].x), float(l.points[j].y), float(l.points[j].z)});
    bbox(L->xyz, L->bmin, L->bmax);
    recolor(*L);
    layers_.push_back(std::move(L));
    emit layersChanged();
    update();
}

QStringList Viewer3D::layerNames() const {
    QStringList out;
    for (auto& L : layers_) if (!out.contains(L->name)) out << L->name;   // одно имя — один слой (следы и т. п.)
    return out;
}
void Viewer3D::setLayerVisible(const QString& n, bool on) {
    for (auto& L : layers_) if (L->name == n) L->visible = on;
    if (!manualRange_) setAutoRange();
    update();
}
bool Viewer3D::layerVisible(const QString& n) const {
    for (auto& L : layers_) if (L->name == n) return L->visible;
    return false;
}
void Viewer3D::setLayerOpacity(const QString& n, float a) {
    for (auto& L : layers_) if (L->name == n) L->opacity = a;
    update();
}

QStringList Viewer3D::availableScalars() const {
    std::set<QString> s;
    for (auto& L : layers_) for (auto& [k, v] : L->scalars) s.insert(k);
    return QStringList(s.begin(), s.end());
}

void Viewer3D::setHighlight(const QString& name) {
    for (auto& L : layers_) {
        const bool h = !name.isEmpty() && (L->name == name || L->name.startsWith(name + "_"));
        if (h != L->highlight) { L->highlight = h; recolor(*L); }
    }
    update();
}

QStringList Viewer3D::highlighted() const {
    QStringList out;
    for (auto& L : layers_) if (L->highlight) out << L->name;
    return out;
}

void Viewer3D::setScalar(const QString& name) {
    scalar_ = name;
    manualRange_ = false;
    setAutoRange();
}

void Viewer3D::setColorMap(ColorMap m) {
    cmap_ = m;
    recolorAll();
}

void Viewer3D::setAutoRange() {
    double lo = std::numeric_limits<double>::max(), hi = -lo;
    for (auto& L : layers_) {
        if (!L->visible) continue;
        auto it = L->scalars.find(scalar_);
        if (it == L->scalars.end()) continue;
        for (float v : it->second) if (std::isfinite(v)) { lo = std::min(lo, double(v)); hi = std::max(hi, double(v)); }
    }
    if (lo > hi) { lo = 0; hi = 1; }
    if (hi - lo < 1e-12) hi = lo + 1;
    lo_ = lo; hi_ = hi;
    manualRange_ = false;
    recolorAll();
    emit rangeChanged(lo_, hi_);
}

void Viewer3D::setRange(double lo, double hi) {
    if (hi <= lo) return;
    lo_ = lo; hi_ = hi;
    manualRange_ = true;
    recolorAll();
    emit rangeChanged(lo_, hi_);
}

QVector3D Viewer3D::mapColor(double v) const {
    double t = std::clamp((v - lo_) / (hi_ - lo_), 0.0, 1.0);
    switch (cmap_) {
        case ColorMap::Sequential: {  // одна синяя шкала, светлое → тёмное
            const QVector3D a = hex(0xcce3fd), b = hex(0x257de0), c = hex(0x0e3d7e);
            return t < 0.5 ? lerp(a, b, float(t * 2)) : lerp(b, c, float(t * 2 - 1));
        }
        case ColorMap::Rainbow: {  // «как в ANSYS»: синий → голубой → зелёный → жёлтый → красный
            const QVector3D k[5] = {hex(0x0000ff), hex(0x00c8ff), hex(0x00d000), hex(0xffe000), hex(0xff0000)};
            double s = t * 4;
            int i = std::min(3, int(s));
            return lerp(k[i], k[i + 1], float(s - i));
        }
        case ColorMap::Diverging:
        default: {  // синий — серый (ноль) — оранжевый; ноль в центре, если диапазон его содержит
            const QVector3D neg = hex(0x1757ac), mid = hex(0xe6e6e6), pos = hex(0xc4501a);
            double m = (lo_ < 0 && hi_ > 0) ? (0 - lo_) / (hi_ - lo_) : 0.5;
            return t < m ? lerp(neg, mid, float(t / std::max(m, 1e-9))) : lerp(mid, pos, float((t - m) / std::max(1 - m, 1e-9)));
        }
    }
}

void Viewer3D::recolor(Layer& L) {
    const size_t nv = L.xyz.size() / 3;
    L.rgb.resize(nv * 3);
    auto it = L.scalars.find(scalar_);
    QVector3D base(L.color.redF(), L.color.greenF(), L.color.blueF());
    for (size_t i = 0; i < nv; ++i) {
        QVector3D c = (it != L.scalars.end() && i < it->second.size()) ? mapColor(it->second[i]) : base;
        if (L.highlight) c = c * 0.35f + QVector3D(0.95f, 0.65f, 0.0f) * 0.65f;  // жёлтый #f2a600 поверх
        L.rgb[i * 3] = c.x(); L.rgb[i * 3 + 1] = c.y(); L.rgb[i * 3 + 2] = c.z();
    }
    L.dirtyCol = true;
}

void Viewer3D::recolorAll() {
    for (auto& L : layers_) recolor(*L);
    update();
}

void Viewer3D::upload(Layer& L) {
    if (!L.vao) {
        L.vao = new QOpenGLVertexArrayObject;
        L.vao->create();
        L.vboPos = new QOpenGLBuffer(QOpenGLBuffer::VertexBuffer);
        L.vboPos->create();
        L.vboCol = new QOpenGLBuffer(QOpenGLBuffer::VertexBuffer);
        L.vboCol->create();
        L.vao->bind();
        L.vboPos->bind();
        glEnableVertexAttribArray(0);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 0, nullptr);
        L.vboCol->bind();
        glEnableVertexAttribArray(1);
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 0, nullptr);
        L.vao->release();
    }
    if (L.dirtyPos) {
        L.vboPos->bind();
        L.vboPos->allocate(L.xyz.data(), int(L.xyz.size() * sizeof(float)));
        L.dirtyPos = false;
    }
    if (L.dirtyCol) {
        L.vboCol->bind();
        L.vboCol->allocate(L.rgb.data(), int(L.rgb.size() * sizeof(float)));
        L.dirtyCol = false;
    }
}

void Viewer3D::initializeGL() {
    initializeOpenGLFunctions();
    prog_ = std::make_unique<QOpenGLShaderProgram>();
    bool ok = prog_->addShaderFromSourceCode(QOpenGLShader::Vertex, kVs) &&
              prog_->addShaderFromSourceCode(QOpenGLShader::Fragment, kFs) && prog_->link();
    glInfo_ = QString("%1 | %2").arg(reinterpret_cast<const char*>(glGetString(GL_VERSION)),
                                      reinterpret_cast<const char*>(glGetString(GL_RENDERER)));
    if (!ok) glInfo_ += " | шейдер: " + prog_->log();
    glReady_ = ok;
}

QMatrix4x4 Viewer3D::viewMatrix() const {
    const float y = qDegreesToRadians(yaw_), p = qDegreesToRadians(pitch_);
    QVector3D eye = target_ + dist_ * QVector3D(std::cos(p) * std::cos(y), std::cos(p) * std::sin(y), std::sin(p));
    QMatrix4x4 v;
    v.lookAt(eye, target_, QVector3D(0, 0, 1));
    return v;
}
QMatrix4x4 Viewer3D::projMatrix() const {
    QMatrix4x4 m;
    m.perspective(35.f, float(width()) / std::max(1, height()), dist_ * 0.01f, dist_ * 100.f);
    return m;
}

void Viewer3D::paintGL() {
    glClearColor(0.97f, 0.97f, 0.98f, 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    if (glReady_) {
        glEnable(GL_DEPTH_TEST);
        glDisable(GL_CULL_FACE);
        glEnable(GL_BLEND);
        // Альфа кадра должна оставаться 1: Qt компонует окно как premultiplied, иначе полупрозрачное «просвечивает» искажёнными цветами.
        glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
        prog_->bind();
        prog_->setUniformValue("uMv", viewMatrix());
        prog_->setUniformValue("uP", projMatrix());
        for (int pass = 0; pass < 2; ++pass) {  // 0 — непрозрачные, 1 — полупрозрачные
            glDepthMask(pass == 0 ? GL_TRUE : GL_FALSE);
            for (auto& L : layers_) {
                if (!L->visible || L->xyz.empty() || ((L->opacity < 0.999f) != (pass == 1))) continue;
                upload(*L);
                prog_->setUniformValue("uLit", L->lines ? 0 : 1);
                prog_->setUniformValue("uAlpha", L->opacity);
                L->vao->bind();
                if (L->lines) {
                    glDrawArrays(GL_LINES, 0, GLsizei(L->xyz.size() / 3));
                } else {
                    glEnable(GL_POLYGON_OFFSET_FILL);
                    glPolygonOffset(1, 1);
                    glDrawArrays(GL_TRIANGLES, 0, GLsizei(L->xyz.size() / 3));
                    glDisable(GL_POLYGON_OFFSET_FILL);
                    if (wire_ && L->xyz.size() < 3 * 3 * 400000) {
                        prog_->setUniformValue("uLit", 0);
                        glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
                        glVertexAttrib3f(1, 0.2f, 0.2f, 0.2f);
                        glDisableVertexAttribArray(1);
                        glDrawArrays(GL_TRIANGLES, 0, GLsizei(L->xyz.size() / 3));
                        glEnableVertexAttribArray(1);
                        glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
                    }
                }
                L->vao->release();
            }
        }
        glDepthMask(GL_TRUE);
        prog_->release();
        // Вернуть состояние GL перед QPainter (иначе оверлей отсекается глубиной).
        glBindVertexArray(0);
        glBindBuffer(GL_ARRAY_BUFFER, 0);
        glDisable(GL_DEPTH_TEST);
        glDisable(GL_POLYGON_OFFSET_FILL);
    }
    overlay_->setGeometry(rect());
    overlay_->update();
}

void Viewer3D::drawOverlay(QPainter& p) {
    p.setRenderHint(QPainter::Antialiasing);
    if (!glReady_) {
        p.setPen(Qt::darkRed);
        p.drawText(rect().adjusted(12, 12, -12, -12), Qt::AlignCenter | Qt::TextWordWrap,
                   tr("Нужен OpenGL 3.3. Сейчас: %1").arg(glInfo_));
        return;
    }
    // Оси в углу: x назад, y вправо, z вверх.
    QMatrix4x4 v = viewMatrix();
    v.setColumn(3, QVector4D(0, 0, 0, 1));
    const QPointF o(46, height() - 46);
    const struct { QVector3D d; QColor c; const char* t; } ax[] = {
        {{1, 0, 0}, QColor("#c4501a"), "x"}, {{0, 1, 0}, QColor("#008a17"), "y"}, {{0, 0, 1}, QColor("#1757ac"), "z"}};
    for (auto& a : ax) {
        QVector3D s = v.mapVector(a.d);
        QPointF e = o + QPointF(s.x(), -s.y()) * 30;
        p.setPen(QPen(a.c, 2));
        p.drawLine(o, e);
        p.drawText(e + QPointF(3, 4), a.t);
    }
    // Шкала цвета.
    bool used = false;
    for (auto& L : layers_) if (L->visible && L->scalars.count(scalar_)) used = true;
    if (!scalar_.isEmpty() && used) {
        const int w = 18, h = std::min(260, height() - 80), x = width() - 70, y = 30;
        for (int i = 0; i < h; ++i) {
            QVector3D c = mapColor(hi_ - (hi_ - lo_) * i / (h - 1));
            p.setPen(QColor::fromRgbF(c.x(), c.y(), c.z()));
            p.drawLine(x, y + i, x + w, y + i);
        }
        p.setPen(QColor(0x6b, 0x6b, 0x6b));
        p.drawRect(x, y, w, h);
        p.setPen(QColor(0x1f, 0x1f, 0x1f));
        p.drawText(QRect(x - 80, y - 24, 140, 18), Qt::AlignRight, scalar_);
        for (int k = 0; k <= 4; ++k) {
            double val = hi_ - (hi_ - lo_) * k / 4;
            int yy = y + (h - 1) * k / 4;
            p.drawLine(x - 4, yy, x, yy);
            p.drawText(QRect(x - 66, yy - 9, 60, 18), Qt::AlignRight | Qt::AlignVCenter, QString::number(val, 'g', 3));
        }
    }
}

void Viewer3D::fitAll() {
    float mn[3] = {1e30f, 1e30f, 1e30f}, mx[3] = {-1e30f, -1e30f, -1e30f};
    bool any = false;
    for (auto& L : layers_) {
        if (!L->visible || L->xyz.empty()) continue;
        any = true;
        for (int k = 0; k < 3; ++k) { mn[k] = std::min(mn[k], L->bmin[k]); mx[k] = std::max(mx[k], L->bmax[k]); }
    }
    if (!any) return;
    target_ = QVector3D((mn[0] + mx[0]) / 2, (mn[1] + mx[1]) / 2, (mn[2] + mx[2]) / 2);
    float r = QVector3D(mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2]).length() / 2;
    dist_ = std::max(0.05f, r / std::sin(qDegreesToRadians(17.5f)) * 0.95f);
    update();
}

void Viewer3D::setView(View vw) {
    switch (vw) {
        case View::Iso: yaw_ = -135; pitch_ = 25; break;    // спереди-слева-сверху
        case View::Front: yaw_ = 180; pitch_ = 0; break;    // с носа (x назад → смотрим из −x)
        case View::Side: yaw_ = -90; pitch_ = 0; break;     // слева
        case View::Top: yaw_ = 180; pitch_ = 89.9f; break;
    }
    fitAll();
}

void Viewer3D::mousePressEvent(QMouseEvent* e) { last_ = e->pos(); }
void Viewer3D::mouseMoveEvent(QMouseEvent* e) {
    QPoint d = e->pos() - last_;
    last_ = e->pos();
    if (e->buttons() & Qt::LeftButton) {
        yaw_ -= d.x() * 0.4f;
        pitch_ = std::clamp(pitch_ + d.y() * 0.4f, -89.9f, 89.9f);
    } else if (e->buttons() & (Qt::RightButton | Qt::MiddleButton)) {
        QMatrix4x4 inv = viewMatrix().inverted();
        float s = dist_ * 0.0015f;
        target_ -= inv.mapVector(QVector3D(d.x() * s, -d.y() * s, 0));
    } else return;
    update();
}
void Viewer3D::mouseDoubleClickEvent(QMouseEvent*) { fitAll(); }
void Viewer3D::wheelEvent(QWheelEvent* e) {
    dist_ *= std::pow(0.999f, float(e->angleDelta().y()));
    update();
}

}  // namespace vtol::gui
