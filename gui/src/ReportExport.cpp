#include "ReportExport.h"

#include <QAbstractTextDocumentLayout>
#include <QCoreApplication>
#include <QDialogButtonBox>
#include <QFile>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QPageLayout>
#include <QPageSize>
#include <QPainter>
#include <QPdfWriter>
#include <QPushButton>
#include <QTextDocument>
#include <QUrl>
#include <QVBoxLayout>
#include <cmath>
#include <map>

#include "ProjectModel.h"
#include "widgets/PlotWidget.h"

namespace vtol::gui {

core::ReportInput reportInputFrom(ProjectModel& model, const std::vector<int>& idx) {
    core::ReportInput in;
    in.aircraft = &model.aircraft();
    try {
        in.mass = model.engine().massProperties(model.aircraft(), {});
    } catch (const std::exception&) {
        in.mass.reset();  // без масс отчёт строится, раздел масс пропускается
    }
    in.cases = model.project().cases;
    const auto& all = model.results();
    if (idx.empty()) {
        in.results = all;
    } else {
        for (int i : idx)
            if (i >= 0 && size_t(i) < all.size()) in.results.push_back(all[size_t(i)]);
    }
    in.solvers = model.engine().solvers();
    try {
        in.review = model.engine().reviewDesign(model.aircraft(), in.results);
    } catch (const std::exception&) {
        in.review.clear();
    }
    in.projectPath = model.project().path;
    return in;
}

void fillPlot(PlotWidget* plot, const core::ReportChart& c) {
    plot->clear();
    plot->setLogX(c.logX);
    plot->setInvertY(c.invertY);
    plot->setTitle(QString::fromStdString(c.caption));
    plot->setAxisLabels(QString::fromStdString(c.xLabel), QString::fromStdString(c.yLabel));
    for (const auto& s : c.series) {
        PlotSeries ps;
        ps.name = QString::fromStdString(s.name);
        for (size_t i = 0; i < s.x.size() && i < s.y.size(); ++i) ps.pts.push_back({s.x[i], s.y[i]});
        ps.lines = !s.markers;
        ps.markers = s.markers || s.x.size() <= 40;
        ps.stems = s.markers && c.logX;  // тоны спектра — «палками», как во вкладке «Результаты»
        plot->addSeries(ps);
    }
    plot->setPlaceholder(core::reportChartHasData(c) ? QString() : QCoreApplication::translate("Report", "Нет данных"));
    plot->resetZoom();
}

QImage renderChart(const core::ReportChart& chart, QSize size, qreal dpr) {
    PlotWidget w;
    w.setAttribute(Qt::WA_DontShowOnScreen);
    w.resize(size);
    fillPlot(&w, chart);
    w.setTitle({});  // подпись графика — в тексте отчёта
    QImage img(QSize(int(std::lround(size.width() * dpr)), int(std::lround(size.height() * dpr))), QImage::Format_ARGB32_Premultiplied);
    img.setDevicePixelRatio(dpr);
    img.fill(Qt::white);
    QPainter p(&img);
    w.render(&p);
    p.end();
    return img;
}

bool writeReportHtml(const core::ReportDocument& doc, const QString& path, QString* error) {
    try {
        core::writeHtmlReport(doc, QFile::encodeName(path).toStdString());
        return true;
    } catch (const std::exception& e) {
        if (error) *error = QString::fromStdString(e.what());
        return false;
    }
}

bool writeReportPdf(const core::ReportDocument& doc, const QString& path, QString* error) {
    // графики → картинки-ресурсы документа
    std::map<int, QImage> images;
    const QSize chartSize(330, 220);  // по два графика в строке A4
    core::HtmlOptions ho;
    ho.richTextSubset = true;
    ho.chart = [&](int i, const core::ReportChart& c) {
        images[i] = renderChart(c, chartSize, 3.0);
        return "<img src=\"chart" + std::to_string(i) + ".png\" width=\"" + std::to_string(chartSize.width()) + "\" height=\"" +
               std::to_string(chartSize.height()) + "\">";
    };
    const std::string html = core::renderHtml(doc, ho);

    QPdfWriter pdf(path);
    pdf.setTitle(QString::fromStdString(doc.title));
    pdf.setCreator(QString::fromStdString(doc.program));
    pdf.setResolution(300);
    pdf.setPageLayout(QPageLayout(QPageSize(QPageSize::A4), QPageLayout::Portrait, QMarginsF(15, 15, 15, 15), QPageLayout::Millimeter));
    QTextDocument td;
    QFont f("Arial");
    f.setPointSizeF(7.5);  // широкие таблицы серий должны помещаться на A4
    td.setDefaultFont(f);
    for (const auto& [i, img] : images)
        td.addResource(QTextDocument::ImageResource, QUrl(QString("chart%1.png").arg(i)), img);
    td.setHtml(QString::fromStdString(html));
    td.print(&pdf);
    // QPdfWriter не сообщает об ошибке записи — проверяем файл
    QFileInfo fi(path);
    if (!fi.exists() || fi.size() < 100) {
        if (error) *error = QCoreApplication::translate("Report", "Не удалось записать PDF: %1").arg(path);
        return false;
    }
    return true;
}

bool writeReport(const core::ReportDocument& doc, const QString& path, QString* error) {
    return path.endsWith(".pdf", Qt::CaseInsensitive) ? writeReportPdf(doc, path, error) : writeReportHtml(doc, path, error);
}

bool exportProjectReport(ProjectModel& model, const QString& path, const std::vector<int>& idx, const QString& refs,
                         const QString& title, QString* error, core::ReportDocument* out) {
    if (idx.empty()) {
        if (error) *error = QCoreApplication::translate("Report", "Не выбрано ни одного случая");
        return false;
    }
    try {
        core::ReportInput in = reportInputFrom(model, idx);
        if (!refs.isEmpty()) in.references = core::readReferences(QFile::encodeName(refs).toStdString());
        core::ReportOptions opt;
        if (!title.isEmpty()) opt.title = title.toStdString();
        opt.programVersion = QString("aeroDIN, %1").arg(model.engineIsStub() ? QCoreApplication::translate("Report", "ЗАГЛУШКА движка — данные не физические")
                                                                              : QCoreApplication::translate("Report", "ядро vtol::core"))
                                 .toStdString();
        core::ReportDocument doc = core::buildReport(in, opt);
        if (model.engineIsStub()) {
            core::ReportBlock b;
            b.kind = core::ReportBlock::Kind::Note;
            b.severity = 2;
            b.text = "Расчёт выполнен заглушкой движка: числа не физические, отчёт только для проверки окна.";
            doc.blocks.insert(doc.blocks.begin(), b);
        }
        const bool ok = writeReport(doc, path, error);
        if (out) *out = std::move(doc);
        return ok;
    } catch (const std::exception& e) {
        if (error) *error = QString::fromStdString(e.what());
        return false;
    }
}

ReportDialog::ReportDialog(ProjectModel* model, QWidget* parent) : QDialog(parent), model_(model) {
    setWindowTitle(tr("Отчёт о расчёте"));
    auto* lay = new QVBoxLayout(this);
    lay->addWidget(new QLabel(tr("Случаи в отчёте (исходные данные, настройка, таблицы, графики, замечания, пределы методов):")));
    list_ = new QListWidget;
    const auto& rs = model_->results();
    for (size_t i = 0; i < rs.size(); ++i) {
        size_t ok = 0;
        for (const auto& p : rs[i].points) ok += p.status == Status::Ok;
        auto* it = new QListWidgetItem(tr("%1 [%2] — точек %3, сошлось %4")
                                           .arg(QString::fromStdString(rs[i].caseId), QString::fromStdString(rs[i].solverId))
                                           .arg(rs[i].points.size()).arg(ok));
        it->setFlags(it->flags() | Qt::ItemIsUserCheckable);
        it->setCheckState(Qt::Checked);
        it->setData(Qt::UserRole, int(i));
        list_->addItem(it);
    }
    lay->addWidget(list_);
    auto* form = new QFormLayout;
    title_ = new QLineEdit(tr("Отчёт о расчёте"));
    form->addRow(tr("Заголовок"), title_);
    auto* row = new QHBoxLayout;
    refs_ = new QLineEdit;
    refs_->setPlaceholderText(tr("необязательно: эталоны JSON для таблицы «наш / эталон / отклонение»"));
    refs_->setToolTip(tr("Файл JSON: {\"references\": [{\"case\", \"point\" (с 1), \"quantity\", \"value\", \"tolerance\", \"relative\", "
                         "\"source\"}], \"avl\": [{\"file\": вывод ST программы AVL, \"case\", \"point\"}]}. Формат — core/README.md."));
    auto* browse = new QPushButton(tr("Обзор..."));
    connect(browse, &QPushButton::clicked, this, [this] {
        const QString f = QFileDialog::getOpenFileName(this, tr("Эталоны"), refs_->text(), tr("Эталоны (*.json)"));
        if (!f.isEmpty()) refs_->setText(f);
    });
    row->addWidget(refs_, 1);
    row->addWidget(browse);
    form->addRow(tr("Эталоны"), row);
    lay->addLayout(form);
    auto* bb = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
    bb->button(QDialogButtonBox::Ok)->setText(tr("Сохранить отчёт..."));
    bb->button(QDialogButtonBox::Ok)->setEnabled(!rs.empty());
    connect(bb, &QDialogButtonBox::accepted, this, &QDialog::accept);
    connect(bb, &QDialogButtonBox::rejected, this, &QDialog::reject);
    lay->addWidget(bb);
    resize(620, 420);
}

std::vector<int> ReportDialog::selectedResults() const {
    std::vector<int> v;
    for (int i = 0; i < list_->count(); ++i)
        if (list_->item(i)->checkState() == Qt::Checked) v.push_back(list_->item(i)->data(Qt::UserRole).toInt());
    return v;
}
QString ReportDialog::referencesPath() const { return refs_->text().trimmed(); }
QString ReportDialog::title() const { return title_->text().trimmed(); }
void ReportDialog::setReferencesPath(const QString& p) { refs_->setText(p); }

}  // namespace vtol::gui
