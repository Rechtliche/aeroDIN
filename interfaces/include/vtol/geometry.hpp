// vtol/geometry.hpp — модель аппарата. Контракт v0.3.
// Универсальна: самолёт любой схемы, мультиротор, VTOL любого вида (tilt-rotor, tilt-wing,
// lift+cruise, tailsitter, tilt-tri…), планер. Ни одно поле не привязано к конкретному аппарату.
// Это то, что лежит в файле проекта (*.vtol.json, см. docs/data-format.md).
// Все координаты — в системе геометрии (x назад, y вправо, z вверх), метры.
#pragma once
#include <optional>
#include <string>
#include <vector>

#include "vtol/types.hpp"

namespace vtol {

// Профиль: точки в долях хорды, обход Selig (от задней кромки по верху к носку и по низу назад).
// v0.5: внешняя поляра профиля (XFOIL .pol, продувка). Ядро читает file и заполняет rows;
// решатели берут rows вместо своей поляры при близких Re/Mach (интерполяция по Re).
struct MeasuredPolar {
    std::string file;                         // путь относительно проекта; пусто, если rows заданы в JSON
    std::string format = "xfoil";             // "xfoil" (.pol) | "csv" (alpha_deg,cl,cd,cm)
    double Re = 0, Mach = 0, nCrit = 9;
    std::string source;                       // откуда данные: "XFOIL 6.99", "NACA TR-824", "продувка 2026"
    std::vector<std::array<double, 4>> rows;  // alpha_deg, cl, cd, cm
};

struct Airfoil {
    std::string name;                         // "NACA 4412"
    std::vector<std::array<double, 2>> xy;    // пусто => генерировать по name (NACA 4/5 цифр)
    std::vector<MeasuredPolar> polars;        // v0.5: внешние поляры
};

struct ControlSurface {
    std::string name;          // "aileron", "ruddervator"
    double hingeChordFrac = 0.75;  // доля хорды оси
    double etaStart = 0, etaEnd = 1;  // доля полуразмаха (по длине панели) начала/конца
    double minDeg = -25, maxDeg = 25;
    double gainSym = 1, gainAnti = 0;  // смешивание: δ = gainSym*sym + gainAnti*anti (для V-оперения)
};

// Сечение несущей поверхности. Положение — передняя кромка.
struct WingSection {
    Vec3 leadingEdge;        // м
    double chord = 0;        // м
    double incidenceDeg = 0; // установка/крутка, + носок вверх
    Airfoil airfoil;
};

// Поворотный узел (наклон винта, поворотное крыло tilt-wing, поворот всего аппарата нет — это FlightCondition).
// Угол задаётся в FlightCondition::controlsDeg[controlName] или RotorState::tiltDeg.
struct TiltJoint {
    Vec3 pivot;                     // точка оси
    Vec3 axis{0, 1, 0};             // ось, правило правой руки
    double minDeg = 0, maxDeg = 90;
    std::string controlName;        // для поверхностей: имя в controlsDeg ("wing_tilt"); для роторов не нужно
};

// Роль поверхности — только для GUI, отчётов и подсказок; решатели её не используют.
enum class SurfaceRole { Wing, HorizontalTail, VerticalTail, VTail, Canard, Fin, Winglet, Other };

// ---------- Силовой набор (v0.8, решатели structure и flutter) ----------
// Материал. Величины всегда в СИ (Па, кг/м³), независимо от units.length файла.
struct StructuralMaterial {
    std::string id;                 // "cf_ud", "d16t"
    double E = 0;                   // модуль Юнга, Па
    double G = 0;                   // модуль сдвига, Па
    double density = 0;             // кг/м³
    double allowBending = 0;        // допускаемое нормальное напряжение, Па; 0 — не проверять
    double allowShear = 0;          // допускаемое касательное напряжение, Па; 0 — не проверять
    std::string source;             // откуда значения (справочник, испытание)
};

// Элемент силового набора на участке полуразмаха. s — расстояние от корня вдоль половины поверхности
// (как s в loads), м. Размеры сечения — в единицах длины файла (ядро переводит в м);
// жёсткости Explicit — всегда в СИ.
struct StructuralMember {
    enum class Kind { Tube, RectTube, Skin, Explicit };
    std::string name;
    Kind kind = Kind::Tube;
    std::string material;           // id StructuralMaterial (для Explicit не нужен)
    double sStart = 0, sEnd = 0;    // участок, м от корня
    double xc = 0.25;               // центр по хорде, доля (Tube/RectTube; Explicit — ЦТ массы)
    double outerDiameter = 0;       // Tube: наружный диаметр, м
    double wall = 0;                // Tube/RectTube/Skin: толщина стенки, м
    double width = 0, height = 0;   // RectTube: наружные ширина (по хорде) и высота, м
    double xcFront = 0, xcRear = 1; // Skin: замкнутый контур профиля между долями хорды
    bool bending = true;            // несёт изгиб
    bool torsion = true;            // несёт кручение
    // Explicit: EI — изгиб из плоскости, EIchord — в плоскости хорды (Н·м²), GJ (Н·м²),
    // massPerLength (кг/м), inertiaPerLength — массовый момент инерции на длину относительно ЦТ сечения (кг·м).
    double EI = 0, EIchord = 0, GJ = 0, massPerLength = 0, inertiaPerLength = 0;
};

struct SurfaceStructure {
    std::vector<StructuralMember> members;
    double elasticAxisXc = -1;      // доля хорды; < 0 — определить по элементам
    bool massFromMembers = false;   // false — массы только из Aircraft::masses (без двойного учёта)
};

// Несущая поверхность: крыло, оперение, канард, киль и т. п. Сечения от корня к концу одной половины.
// Любое число поверхностей; излом и V задаются сечениями.
struct LiftingSurface {
    std::string id;                 // "wing", "vtail", "canard"...
    SurfaceRole role = SurfaceRole::Other;
    std::optional<TiltJoint> tilt;  // tilt-wing / поворотный стабилизатор
    std::vector<WingSection> sections;
    bool mirrorY = true;            // зеркалить в -y
    std::vector<ControlSurface> controls;
    double roughnessKs = 0;         // эквивалентная шероховатость, м (печать LW-ASA)
    std::optional<double> forcedTransitionXc;  // принудительный переход (доля хорды), если задан
    std::optional<SurfaceStructure> structure; // силовой набор (v0.8); нет — решатели structure/flutter его не считают
};

// Тело: фюзеляж, гондола. Поперечные сечения — восьмигранник со скосами (как в чертежах).
struct BodyStation {
    double x = 0;        // м
    double halfWidth = 0;
    double zTop = 0, zBottom = 0;
    double chamfer = 0;  // скос 45°, м
};

// Форма поперечного сечения тела.
enum class SectionShape {
    Octagon,       // halfWidth, zTop, zBottom, chamfer (скосы 45°)
    Ellipse,       // halfWidth, zTop, zBottom
    SuperEllipse,  // + exponent
    Revolution,    // тело вращения: радиус = halfWidth, ось на высоте (zTop+zBottom)/2
};

struct Body {
    std::string id;                     // "fuselage", "nacelle_r", "pod"
    Vec3 origin;                        // сдвиг станций
    SectionShape shape = SectionShape::Octagon;
    double superEllipseExponent = 2.5;
    std::optional<TiltJoint> tilt;      // гондола, поворачивающаяся вместе с винтом
    std::string tiltWithRotor;          // id ротора, если тело поворачивается вместе с ним
    std::vector<BodyStation> stations;
    bool mirrorY = false;
    std::string meshFile;               // опционально: STL для панельного метода/CFD
};

// Распределение лопасти: r/R, хорда/R, угол установки сечения (градусы).
struct BladeStation {
    double rR = 0, chordR = 0, twistDeg = 0;
    std::string airfoil;  // имя из библиотеки профилей
};

// Назначение ротора — для GUI и отчётов.
enum class RotorRole { Lift, Cruise, LiftAndCruise, Tail, Other };

// Винт/ротор/импеллер. Неподвижный винт = tiltMinDeg == tiltMaxDeg.
struct Rotor {
    std::string id;                 // любые: "front_r", "lift_3", "pusher"
    RotorRole role = RotorRole::Other;
    bool ducted = false;            // импеллер / кольцевой винт
    double ductChord = 0;           // м, если ducted
    bool variablePitch = false;     // изменяемый шаг (коллектив в RotorState::collectiveDeg)
    std::string coaxialWith;        // id второго ротора соосной пары
    Vec3 hub;                       // центр диска при tilt = 0 (крейсер)
    Vec3 thrustAxisCruise{-1, 0, 0};// направление тяги при tilt = 0 (тянущий вперёд: -x)
    Vec3 tiltPivot;                 // точка оси наклона
    Vec3 tiltAxis{0, 1, 0};         // ось наклона (поворот по правилу правой руки)
    double tiltMinDeg = 0, tiltMaxDeg = 90;  // 0 = крейсер, 90 = висение
    double diameter = 0;            // м
    int blades = 2;
    int spin = +1;                  // +1 — CCW для наблюдателя за винтом, смотрящего по направлению тяги
                                    // (в висении — снизу вверх; вид сверху тогда CW); -1 — CW
    double pitchInch = 0;           // номинальный шаг (для генерации лопасти)
    std::vector<BladeStation> blade;// пусто => генерировать по diameter/pitch
    std::string motorId;
    // Крепление к несущей поверхности (v0.6): id поверхности; пусто — не задано (решатель может
    // определить по геометрии). mountedSide: +1 — правая половина, −1 — левая (зеркальная),
    // 0 — по знаку y втулки.
    std::string mountedOn;
    int mountedSide = 0;
    // Момент инерции вращающейся части (винт + ротор мотора) относительно оси вращения, кг·м²
    // (v0.7); 0 — не задан (решатель может оценить по массам attachedTo "rotor:<id>").
    // Кинетический момент h = inertiaKgM2·Ω·spin·(−n), n — направление тяги (spin +1 = CCW при
    // взгляде по тяге = вращение вокруг −n).
    double inertiaKgM2 = 0;
};

struct Motor {
    std::string id;           // "V6215-210KV"
    double kv = 0;            // об/мин/В
    double r0 = 0;            // Ом
    double i0 = 0;            // А
    double maxCurrent = 0;    // А
    double mass = 0;          // кг
};

struct Battery {
    std::string id;
    double nominalVoltage = 0, maxVoltage = 0, minVoltage = 0;
    double energyWh = 0;
    double internalResistance = 0;
};

// Точечная масса (одна строка развесовки).
struct MassItem {
    std::string name;
    double mass = 0;     // кг (на одну штуку)
    int count = 1;
    Vec3 position;       // м
    std::string group;   // "propulsion", "structure", "battery", "payload", "avionics"...
    // Подвижная часть, с которой масса поворачивается: "rotor:<id>", "surface:<id>",
    // "gear:px,py,pz:ax,ay,az" (см. CONTRACT, соглашения). Пусто — масса неподвижна.
    std::string attachedTo;
    std::optional<Mat3> inertiaOwn;  // собственный тензор, кг·м²
};

struct Aircraft {
    std::string name;
    std::string revision;           // "7.4"
    std::string configuration;      // свободный текст для людей: "tilt-tri", "conventional", "quad+pusher"...
    double refArea = 0;             // S, м²
    double refChord = 0;            // САХ, м
    double refSpan = 0;             // b, м
    Vec3 refPoint;                  // точка моментов по умолчанию (номинальный ЦТ)
    std::vector<LiftingSurface> surfaces;
    std::vector<Body> bodies;
    std::vector<Rotor> rotors;
    std::vector<Motor> motors;
    std::vector<Battery> batteries;
    std::vector<MassItem> masses;
    std::vector<StructuralMaterial> materials;  // v0.8
};

}  // namespace vtol
