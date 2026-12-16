#include "Templates.h"

#include "ContractInit.h"

#include <QObject>

namespace vtol::gui {

namespace {
WingSection sec(Vec3 le, double chord, double inc, const char* af) {
    WingSection w;
    w.leadingEdge = le;
    w.chord = chord;
    w.incidenceDeg = inc;
    w.airfoil.name = af;
    return w;
}
LiftingSurface surface(const char* id, SurfaceRole role, std::vector<WingSection> s, bool mirror = true) {
    LiftingSurface x;
    x.id = id;
    x.role = role;
    x.sections = std::move(s);
    x.mirrorY = mirror;
    return x;
}
Rotor rotor(const char* id, RotorRole role, Vec3 hub, Vec3 axis, double D, int spin, double tmin = 0, double tmax = 0) {
    Rotor r;
    r.id = id;
    r.role = role;
    r.hub = hub;
    r.thrustAxisCruise = axis;
    r.tiltPivot = hub;
    r.diameter = D;
    r.spin = spin;
    r.tiltMinDeg = tmin;
    r.tiltMaxDeg = tmax;
    r.blades = 2;
    // Шаг ≈ 0,5·D — типичный для подъёмных и тянущих винтов малых БВС; без шага (или распределения
    // лопасти) физика винт не считает. Уточняется пользователем по своему винту.
    r.pitchInch = 0.5 * D / 0.0254;
    return r;
}
MassItem mass(const char* n, double m, Vec3 p, const char* g, const char* att = "") {
    MassItem x;
    x.name = n;
    x.mass = m;
    x.position = p;
    x.group = g;
    x.attachedTo = att;
    return x;
}
RunCase alphaCase(const char* id, const char* solver, double V) {
    RunCase rc;
    rc.id = id;
    rc.solverId = solver;
    rc.base.label = "крейсер";
    rc.base.airspeed = V;
    rc.base.atm = Atmosphere::isa(0);
    rc.sweeps = {sweep(Sweep::Param::Alpha, "", -4, 12, 1)};
    rc.options = {{"derivatives", "1"}};
    return rc;
}
Body fuselage(double len, double w, double h, SectionShape shape) {
    Body b;
    b.id = "fuselage";
    b.shape = shape;
    b.stations = {station(0, 0, h * 0.5, h * 0.5, 0),           station(len * 0.1, w * 0.8, h, 0.05 * h, 0),
                  station(len * 0.35, w, h, 0, 0),               station(len * 0.7, w * 0.7, h * 0.85, 0.15 * h, 0),
                  station(len, w * 0.15, h * 0.6, h * 0.45, 0)};
    return b;
}
}  // namespace

std::vector<ProjectTemplate> projectTemplates() {
    std::vector<ProjectTemplate> out;
    {  // Пустой
        Project p;
        p.aircraft.name = "Новый аппарат";
        out.push_back({QObject::tr("Пустой проект"), QObject::tr("Без узлов: добавьте поверхности, тела и роторы сами."), p});
    }
    {  // Обычный самолёт: крыло, стабилизатор, киль, тянущий винт.
        Project p;
        auto& ac = p.aircraft;
        ac.name = "Самолёт (шаблон)";
        ac.configuration = "обычный самолёт, тянущий винт";
        ac.refArea = 0.5; ac.refChord = 0.25; ac.refSpan = 2.0;
        ac.refPoint = {0.46, 0, 0.06};
        ac.surfaces = {surface("wing", SurfaceRole::Wing, {sec({0.4, 0, 0.06}, 0.25, 2, "NACA 2412"), sec({0.4, 1.0, 0.09}, 0.25, 0, "NACA 2412")}),
                       surface("htail", SurfaceRole::HorizontalTail, {sec({1.15, 0, 0.05}, 0.15, -1, "NACA 0012"), sec({1.18, 0.35, 0.05}, 0.11, -1, "NACA 0012")}),
                       surface("fin", SurfaceRole::VerticalTail, {sec({1.12, 0, 0.08}, 0.18, 0, "NACA 0012"), sec({1.22, 0, 0.32}, 0.10, 0, "NACA 0012")}, false)};
        ac.surfaces[0].controls = {control("aileron", 0.75, 0.55, 0.95, -20, 20, 0, 1)};
        ac.surfaces[1].controls = {control("elevator", 0.7, 0, 1, -25, 25, 1, 0)};
        ac.surfaces[2].controls = {control("rudder", 0.7, 0, 1, -25, 25, 1, 0)};
        ac.bodies = {fuselage(1.3, 0.06, 0.12, SectionShape::Ellipse)};
        ac.rotors = {rotor("prop", RotorRole::Cruise, {-0.02, 0, 0.06}, {-1, 0, 0}, 0.3, 1)};
        ac.rotors[0].pitchInch = 6;
        ac.masses = {mass("мотор", 0.18, {0.02, 0, 0.06}, "propulsion", "rotor:prop"), mass("АКБ", 0.6, {0.3, 0, 0.05}, "battery"),
                     mass("планер", 1.1, {0.5, 0, 0.06}, "structure"), mass("авионика", 0.15, {0.25, 0, 0.06}, "avionics")};
        p.cases = {alphaCase("cruise", "vlm", 18)};
        out.push_back({QObject::tr("Обычный самолёт"), QObject::tr("Крыло, стабилизатор, киль, фюзеляж, тянущий винт."), p});
    }
    {  // Квадрокоптер X.
        Project p;
        auto& ac = p.aircraft;
        ac.name = "Квадрокоптер (шаблон)";
        ac.configuration = "квадрокоптер X";
        ac.refArea = 0.2; ac.refChord = 0.2; ac.refSpan = 0.5;  // условные опорные величины
        ac.refPoint = {0, 0, 0.03};
        Body hub;
        hub.id = "body";
        hub.shape = SectionShape::Revolution;
        hub.stations = {station(-0.08, 0, 0.03, 0.03, 0), station(-0.06, 0.05, 0.06, 0, 0), station(0.06, 0.05, 0.06, 0, 0), station(0.08, 0, 0.03, 0.03, 0)};
        ac.bodies = {hub};
        const double a = 0.18;
        const Vec3 up{0, 0, 1};
        ac.rotors = {rotor("m1", RotorRole::Lift, {-a, a, 0.06}, up, 0.254, 1), rotor("m2", RotorRole::Lift, {a, -a, 0.06}, up, 0.254, 1),
                     rotor("m3", RotorRole::Lift, {-a, -a, 0.06}, up, 0.254, -1), rotor("m4", RotorRole::Lift, {a, a, 0.06}, up, 0.254, -1)};
        for (auto& r : ac.rotors) r.pitchInch = 4.5;
        ac.masses = {mass("рама", 0.35, {0, 0, 0.03}, "structure"), mass("АКБ", 0.5, {0, 0, 0.0}, "battery"),
                     mass("мотор", 0.06, {0, 0, 0.05}, "propulsion")};
        ac.masses[2].count = 4;
        RunCase hover;
        hover.id = "hover";
        hover.solverId = "bemt";
        hover.base.label = "висение";
        hover.base.atm = Atmosphere::isa(0);
        for (auto& r : ac.rotors) hover.base.rotors[r.id] = rotorState(0, 0, 1.09 * 9.80665 / 4, 0, true);
        RunCase fwd = hover;
        fwd.id = "forward";
        fwd.base.label = "полёт вперёд";
        fwd.base.alphaDeg = -8;
        fwd.sweeps = {sweep(Sweep::Param::Airspeed, "", 0, 12, 2)};
        p.cases = {hover, fwd};
        out.push_back({QObject::tr("Квадрокоптер"), QObject::tr("Четыре подъёмных винта на раме X, без крыла."), p});
    }
    {  // Tilt-rotor: два поворотных винта на концах крыла с гондолами, хвостовой подъёмный винт.
        Project p;
        auto& ac = p.aircraft;
        ac.name = "Tilt-rotor (шаблон)";
        ac.configuration = "tilt-rotor: 2 поворотных винта + хвостовой подъёмный";
        ac.refArea = 0.6; ac.refChord = 0.25; ac.refSpan = 2.4;
        ac.refPoint = {0.55, 0, 0.1};
        ac.surfaces = {surface("wing", SurfaceRole::Wing, {sec({0.45, 0, 0.1}, 0.26, 2, "NACA 4412"), sec({0.47, 1.2, 0.1}, 0.24, 1, "NACA 4412")}),
                       surface("vtail", SurfaceRole::VTail, {sec({1.35, 0, 0.12}, 0.18, 0, "NACA 0010"), sec({1.42, 0.25, 0.36}, 0.11, 0, "NACA 0010")})};
        ac.surfaces[0].controls = {control("aileron", 0.75, 0.5, 0.95, -20, 20, 0, 1)};
        ac.surfaces[1].controls = {control("ruddervator", 0.7, 0, 1, -25, 25, 1, 1)};
        ac.bodies = {fuselage(1.4, 0.07, 0.16, SectionShape::Octagon)};
        ac.bodies[0].stations[2].chamfer = ac.bodies[0].stations[3].chamfer = 0.03;
        for (const char* side : {"r", "l"}) {
            const double y = side[0] == 'r' ? 0.6 : -0.6;
            Rotor r = rotor(side[0] == 'r' ? "tilt_r" : "tilt_l", RotorRole::LiftAndCruise, {0.25, y, 0.12}, {-1, 0, 0}, 0.45,
                            side[0] == 'r' ? 1 : -1, 0, 95);
            r.tiltPivot = {0.45, y, 0.12};
            ac.rotors.push_back(r);
            Body n;
            n.id = std::string("nacelle_") + side;
            n.shape = SectionShape::Revolution;
            n.origin = {0.28, y, 0.12};
            n.stations = {station(0, 0.0, 0, 0, 0), station(0.04, 0.035, 0, 0, 0), station(0.16, 0.035, 0, 0, 0), station(0.2, 0.0, 0, 0, 0)};
            n.tiltWithRotor = r.id;
            ac.bodies.push_back(n);
        }
        ac.rotors.push_back(rotor("tail", RotorRole::Lift, {1.55, 0, 0.12}, {0, 0, 1}, 0.4, 1));
        ac.masses = {mass("мотор tilt_r", 0.25, {0.3, 0.6, 0.12}, "propulsion", "rotor:tilt_r"),
                     mass("мотор tilt_l", 0.25, {0.3, -0.6, 0.12}, "propulsion", "rotor:tilt_l"),
                     mass("мотор tail", 0.2, {1.55, 0, 0.1}, "propulsion", "rotor:tail"), mass("АКБ", 1.2, {0.4, 0, 0.06}, "battery"),
                     mass("планер", 2.0, {0.6, 0, 0.1}, "structure")};
        RunCase hover;
        hover.id = "hover";
        hover.solverId = "bemt";
        hover.base.label = "висение";
        hover.base.atm = Atmosphere::isa(0);
        hover.base.rotors = {{"tilt_r", rotorState(90, 0, 15, 0, true)}, {"tilt_l", rotorState(90, 0, 15, 0, true)}, {"tail", rotorState(0, 0, 9, 0, true)}};
        RunCase trans = hover;
        trans.id = "transition";
        trans.solverId = "coupled";
        trans.base.label = "переход";
        trans.base.airspeed = 12;
        trans.sweeps = {sweep(Sweep::Param::Tilt, "", 90, 0, -10)};  // знак шага ведёт от from к to (контракт ядра)
        trans.sweeps[0].target = "";
        p.cases = {hover, trans, alphaCase("cruise", "vlm", 20)};
        p.cases[2].base.rotors = {{"tilt_r", rotorState(0, 0, 0, 0, true)}, {"tilt_l", rotorState(0, 0, 0, 0, true)}, {"tail", rotorState(0, 0, 0, 0, false)}};
        out.push_back({QObject::tr("Tilt-rotor"), QObject::tr("Крыло, V-оперение, два поворотных винта с гондолами, хвостовой подъёмный винт."), p});
    }
    return out;
}

}  // namespace vtol::gui
