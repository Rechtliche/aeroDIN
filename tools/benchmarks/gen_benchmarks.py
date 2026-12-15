#!/usr/bin/env python3
"""Генератор независимых эталонов aeroDIN (интеграция).

Эталоны получаются из аналитики и классических теорий, а не из данных пользователя или AVL:
  * joukowski.json   — точное решение для профиля Жуковского (конформное отображение);
  * thin_airfoil.json — теория тонкого профиля для NACA 4-цифровой серии;
  * llt.json         — несущая линия Прандтля, решение Глауэрта (много членов, сходимость проверена);
  * momentum.json    — теория импульса (идеальный диск) в висении и осевом полёте;
  * isa.json         — стандартная атмосфера ISO 2533 (опорные точки таблицы).

Каждый файл несёт источник, формулы, допуск и самопроверку генератора (поле selfCheck).
Запуск: python3 -I tools/benchmarks/gen_benchmarks.py tests/benchmarks
Нужен только numpy.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "tests/benchmarks")
OUT.mkdir(parents=True, exist_ok=True)


def dump(name, obj):
    (OUT / name).write_text(json.dumps(obj, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


def rel(a, b):
    return abs(a - b) / abs(b)


# ---------------------------------------------------------------- Жуковский
def joukowski(mu, alpha_deg, n=361):
    """Профиль Жуковского z = ζ + 1/ζ, окружность центра mu через ζ = 1 (задняя кромка)."""
    a = math.radians(alpha_deg)
    R = abs(1 - mu)
    V = 1.0
    th0 = np.angle(1 - mu)  # угол точки ζ=1 на окружности
    th = th0 + np.linspace(0, 2 * np.pi, n)[1:-1]  # без точки ЗК (там 0/0)
    zeta = mu + R * np.exp(1j * th)
    # Кутта: dW/dζ(ζ=1) = 0  →  Γ
    s = 1 - mu
    base = V * (np.exp(-1j * a) - R**2 * np.exp(1j * a) / s**2)
    Gam = float(np.real(-base * 2 * np.pi * s / 1j))
    dW = V * (np.exp(-1j * a) - R**2 * np.exp(1j * a) / (zeta - mu) ** 2) + 1j * Gam / (2 * np.pi * (zeta - mu))
    dz = 1 - 1 / zeta**2
    z = zeta + 1 / zeta
    with np.errstate(divide="ignore", invalid="ignore"):
        u = dW / dz
    cp = 1 - np.abs(u) ** 2 / V**2
    x, y = z.real, z.imag
    # Хорда: от ЗК (z = 2, образ ζ = 1) до самой далёкой точки контура (носок).
    zte = 2.0 + 0j
    zle = z[np.argmax(np.abs(z - zte))]
    c = abs(zte - zle)
    phi = np.angle(zte - zle)  # наклон хорды к оси x модели
    # Подъёмная сила по Кутта–Жуковскому: L' = ρVΓ; член +iΓ/(2π(ζ−μ)) в dW/dζ — циркуляция по часовой, Γ > 0 даёт подъём.
    # Проверка тремя способами: Γ из условия Кутты, формула CL = 8πR·sin(α+β)/c, интеграл давления.
    CL = 2 * Gam / (V * c)
    CL_formula = 8 * math.pi * R * math.sin(a + math.asin(mu.imag / R)) / c
    ok = np.isfinite(cp)
    xs, ys, cps = x[ok], y[ok], cp[ok]
    dx, dy = np.diff(xs), np.diff(ys)
    cpm = 0.5 * (cps[1:] + cps[:-1])
    Fx = np.sum(-cpm * dy)
    Fy = np.sum(cpm * dx)
    L = -Fx * math.sin(a) + Fy * math.cos(a)
    CLp = L / c
    # Контур в системе хорды: носок (0,0), ЗК (1,0). Поворот на −φ: α относительно хорды = α_модели − φ
    w = (z[ok] - zle) * np.exp(-1j * phi) / c
    xc, yc = w.real, w.imag
    alpha_chord = alpha_deg - math.degrees(phi)
    pts = list(zip(xc, yc, cps))
    return {"alphaDeg": alpha_chord, "alphaDegModel": alpha_deg, "chordTiltDeg": math.degrees(phi), "chord_model": c, "CL_exact": CL, "CL_formula": CL_formula, "CL_pressureIntegral": CLp,
            "points": [[round(p[0], 6), round(p[1], 6), round(p[2], 6)] for p in pts]}


mu = complex(-0.1, 0.1)
_tilt = joukowski(mu, 0.0)["chordTiltDeg"]
jk = [joukowski(mu, a + _tilt) for a in (0.0, 4.0, 8.0)]  # α относительно хорды ровно 0, 4, 8°
for j in jk:
    assert abs(j["alphaDeg"] - round(j["alphaDeg"])) < 1e-9
for j in jk:
    assert rel(j["CL_pressureIntegral"], j["CL_exact"]) < 0.005 and rel(j["CL_formula"], j["CL_exact"]) < 1e-9, j["alphaDeg"]
# Контур профиля (Selig, x/c от ЗК по верхней к ПК и назад) — один и тот же для всех α
xy = [[p[0], p[1]] for p in jk[0]["points"]]
mid = len(xy) // 4
if xy[mid][1] < xy[3 * mid][1]:  # гарантировать обход ЗК → верх → ПК → низ (Selig)
    xy = xy[::-1]
    for j in jk:
        j["points"] = j["points"][::-1]
assert xy[len(xy) // 4][1] > xy[3 * len(xy) // 4][1]
xy = [[1.0, 0.0]] + [q for q in xy if q[0] < 0.9995] + [[1.0, 0.0]]  # без микропанелей у острой ЗК
dump("joukowski.json", {
    "id": "joukowski_mu-0.1+0.1i",
    "source": "Точное решение: конформное отображение z = ζ + 1/ζ, условие Кутты. Anderson, Fundamentals of Aerodynamics, гл. 4; Katz & Plotkin, Low-Speed Aerodynamics, §6.7.",
    "use": "panel2d, viscous=0: задать профиль контуром airfoil.xy, сравнить CL и Cp(x/c). Контур уже в системе хорды (носок (0,0), ЗК (1,0)), α отсчитывается от хорды; нормализация контура ничего не меняет.",
    "tolerance": {"CL_rel": 0.02,
                  "Cp_abs": "max(0.02, 0.03*|Cp|) при >= 400 панелях, кроме x/c < 0.005 (пик у носка) и x/c > 0.95 (острая ЗК)",
                  "convergence": "ошибка пика Cp у носка должна убывать при 160 → 400 → 800 панелях; это и есть проверка носка"},
    "airfoil": {"name": "Joukowski mu=-0.1+0.1i", "xy": xy},
    "chordTiltInModelDeg": round(_tilt, 5),
    "cases": [{"alphaDeg": round(j["alphaDeg"], 9), "CL": round(j["CL_exact"], 6),
               "cp": j["points"]} for j in jk],
    "selfCheck": [{"alphaDeg": j["alphaDeg"], "CL_KuttaJoukowski": round(j["CL_exact"], 6),
                   "CL_formula_8piRsin": round(j["CL_formula"], 6),
                   "CL_pressureIntegral": round(j["CL_pressureIntegral"], 6)} for j in jk],
})


# ---------------------------------------------------------------- Тонкий профиль
def naca4_thin(m, p):
    th = np.linspace(0, np.pi, 20001)
    x = (1 - np.cos(th)) / 2
    dz = np.where(x < p, 2 * m / p**2 * (p - x), 2 * m / (1 - p) ** 2 * (p - x))
    trap = np.trapezoid
    aL0 = -1 / np.pi * trap(dz * (np.cos(th) - 1), th)
    A1 = 2 / np.pi * trap(dz * np.cos(th), th)
    A2 = 2 / np.pi * trap(dz * np.cos(2 * th), th)
    cm = np.pi / 4 * (A2 - A1)
    return aL0, cm


thin = []
for code, m, p in (("0012", 0.0, 0.4), ("2412", 0.02, 0.4), ("4412", 0.04, 0.4), ("6412", 0.06, 0.4), ("4415", 0.04, 0.4)):
    aL0, cm = naca4_thin(m, p) if m > 0 else (0.0, 0.0)
    thin.append({"airfoil": "NACA " + code, "alphaL0Deg": round(math.degrees(aL0), 4), "Cm_c4": round(cm, 5), "CLalpha_perRad": round(2 * math.pi, 6)})
# Самопроверка: для NACA 4412 известное значение αL0 ≈ −4.15°, Cm ≈ −0.106 (Anderson, пример 4.6/4.7)
n4412 = next(t for t in thin if t["airfoil"] == "NACA 4412")
assert abs(n4412["alphaL0Deg"] + 4.15) < 0.05 and abs(n4412["Cm_c4"] + 0.106) < 0.002
dump("thin_airfoil.json", {
    "id": "thin_airfoil_naca4",
    "source": "Теория тонкого профиля (Глауэрт): αL0 = −(1/π)∫dz/dx(cosθ−1)dθ, Cm_c/4 = π/4(A2−A1). Anderson, §4.8, примеры для NACA 2412/4412.",
    "use": "panel2d, viscous=0 при толщине → 0 даёт эти значения; для реальной толщины 12 % невязкий CLα выше 2π примерно на 0.8·t/c (≈10 %), а αL0 совпадает в пределах ±0.3°.",
    "tolerance": {"alphaL0Deg_abs": 0.3, "Cm_c4_abs": 0.01, "note": "сравнивать с невязким панельным решением; вязкое даёт меньший |Cm|"},
    "cases": thin,
})


# ---------------------------------------------------------------- LLT Глауэрта
def glauert(AR, chord_fn, a0=2 * math.pi, N=81):
    """Несущая линия Прандтля. b = 1 (по размаху); chord_fn(eta), eta = |2y/b| ∈ [0,1].
    Симметричная нагрузка: нечётные n. Возвращает CLα (1/рад) и e."""
    b = 1.0
    ns = np.arange(1, 2 * N, 2)
    th = np.linspace(np.pi / (4 * N), np.pi / 2, N)
    eta = np.cos(th)
    c = np.array([chord_fn(e) for e in eta])
    # нормировать площадь, чтобы AR = b²/S
    ee = np.linspace(0, 1, 20001)
    S_unit = 2 * np.trapezoid([chord_fn(e) for e in ee], ee) * (b / 2)
    scale = (b**2 / AR) / S_unit
    c = c * scale
    muv = c * a0 / (4 * b)
    M = np.sin(np.outer(th, ns)) * (np.sin(th)[:, None] + np.outer(muv, ns))
    rhs = muv * np.sin(th)  # α − αL0 = 1 рад
    A = np.linalg.solve(M, rhs)
    CLa = math.pi * AR * A[0]
    delta = float(np.sum(ns[1:] * (A[1:] / A[0]) ** 2))
    return CLa, 1 / (1 + delta)


ell = lambda e: math.sqrt(max(0.0, 1 - e * e))
rect = lambda e: 1.0
taper = lambda lam: (lambda e: 1 - (1 - lam) * e)

llt_cases = []
for AR in (4, 6, 8, 10, 12, 20, 50):
    for name, fn in (("elliptic", ell), ("rect", rect), ("taper0.5", taper(0.5)), ("taper0.25", taper(0.25))):
        CLa, e = glauert(AR, fn)
        CLa2, e2 = glauert(AR, fn, N=161)
        assert rel(CLa, CLa2) < 1e-3 and abs(e - e2) < 2e-3, (AR, name)  # сходимость по числу членов
        llt_cases.append({"planform": name, "AR": AR, "taper": {"elliptic": None, "rect": 1.0, "taper0.5": 0.5, "taper0.25": 0.25}[name],
                          "CLalpha_perRad": round(CLa2, 5), "e": round(e2, 4),
                          "CLalpha_Helmbold_perRad": round(2 * math.pi * AR / (2 + math.sqrt(AR * AR + 4)), 5)})
# Самопроверка: эллиптическое крыло — точная формула
for cse in llt_cases:
    if cse["planform"] == "elliptic":
        exact = 2 * math.pi / (1 + 2 / cse["AR"])
        assert rel(cse["CLalpha_perRad"], exact) < 1e-3 and abs(cse["e"] - 1) < 2e-3
# Крыло аппарата-примера (λ = 9.47, сужение 0.651) как дополнительный случай
lam_w = 0.25 / 0.384
AR_w = 3.0**2 / 0.951
CLa_w, e_w = glauert(AR_w, taper(lam_w), N=161)
dump("llt.json", {
    "id": "llt_glauert",
    "source": "Несущая линия Прандтля, решение Глауэрта рядом Фурье (81 и 161 член, сходимость < 0.1 %). Anderson §5.3; Glauert, The Elements of Aerofoil and Airscrew Theory. Helmbold — приближение для малых λ (Helmbold 1942).",
    "use": "Только для решателя по теории несущей линии Прандтля (если появится) и для e. Для vlm и llt (Вайсингер) эталон — lifting_surface.json: Прандтль завышает CLα при малых λ (−10 % у VLM при λ 4). Отсюда для VLM — лишь тенденция: при λ ≥ 20 VLM ниже Прандтля не более чем на 2,5 % и разница убывает с ростом λ.",
    "tolerance": {"CLalpha_rel_prandtl_solver": 0.01, "e_abs": 0.02,
                  "vlm_trend": "0 < (LLT − VLM)/LLT < 0.025 при λ ≥ 20, убывает с ростом λ"},
    "a0_perRad": round(2 * math.pi, 6),
    "cases": llt_cases,
    "exampleWing": {"note": "крыло tilt-tri (λ 9.46, сужение 0.651), теория — не AVL",
                    "AR": round(AR_w, 4), "taper": round(lam_w, 4), "CLalpha_perRad_a0_2pi": round(CLa_w, 4), "e": round(e_w, 4)},
})


# ---------------------------------------------------------------- Теория несущей поверхности (VLM интеграции)
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vlm_ref import vlm  # noqa: E402


def richardson(vals):
    """vals при ns, 2ns, 4ns → (экстраполяция, порядок, оценка погрешности самой мелкой сетки)."""
    d1, d2 = vals[1] - vals[0], vals[2] - vals[1]
    p = math.log2(d1 / d2) if d1 * d2 > 0 and abs(d2) > 1e-12 else 1.0
    ext = vals[2] + d2 / (2**p - 1)
    return ext, p, abs(ext - vals[2])


# Проверка 1: Bertin & Cummings, Aerodynamics for Engineers, пример VLM: AR 5, λ 1, Λc/4 45°, 4 панели на полуразмах, 1 по хорде
_t45 = math.tan(math.radians(45))
bertin = float(vlm(lambda y: 0.2, lambda y: abs(y) * _t45, 1.0, 1, 8, uniform=True)[0])
assert abs(bertin - 3.443) < 0.005, bertin
# Проверка 2: круглое крыло (AR 4/π), теория несущей поверхности (Kinner 1937): CLα ≈ 1,790
_circ = [float(vlm(lambda y: math.sqrt(max(0.0, 1 - (2 * y) ** 2)), lambda y: 0.0, 1.0, 16, ns)[0]) for ns in (40, 80, 160)]
circ_ext = richardson(_circ)[0]
assert rel(circ_ext, 1.790) < 0.015, circ_ext

ls_cases = []
shapes = (("elliptic", None), ("rect", 1.0), ("taper0.5", 0.5), ("taper0.25", 0.25))
for AR in (4, 6, 8, 10, 12, 20):
    for name, lam in shapes:
        if lam is None:
            c0 = 4 / (math.pi * AR)
            ch = (lambda c0: (lambda y: c0 * math.sqrt(max(0.0, 1 - (2 * y) ** 2))))(c0)
        else:
            cr = 2 / (AR * (1 + lam))
            ch = (lambda cr, lam: (lambda y: cr * (1 - (1 - lam) * abs(2 * y))))(cr, lam)
        surf = [float(vlm(ch, lambda y: 0.0, 1.0, 8, ns)[0]) for ns in (40, 80, 160)]
        weis = [float(vlm(ch, lambda y: 0.0, 1.0, 1, ns)[0]) for ns in (40, 80, 160)]
        e1, p1, u1 = richardson(surf)
        e2, p2, u2 = richardson(weis)
        pr = next(c["CLalpha_perRad"] for c in llt_cases if c["planform"] == name and c["AR"] == AR)
        ls_cases.append({"planform": name, "AR": AR, "taper": lam,
                         "CLalpha_perRad": round(e1, 4), "uncertainty_perRad": round(max(u1, 1e-4), 4),
                         "CLalpha_Weissinger_perRad": round(e2, 4),
                         "grid_ns_40_80_160_nc8": [round(v, 4) for v in surf],
                         "vsPrandtl_pct": round(100 * (e1 / pr - 1), 2)})
dump("lifting_surface.json", {
    "id": "lifting_surface_vlm_ref",
    "source": "Теория несущей поверхности: независимый VLM интеграции (tools/benchmarks/vlm_ref.py), подковы на 1/4 панели, точки на 3/4, косинусное разбиение по размаху, nc = 8, экстраполяция Ричардсона по ns = 40/80/160. Проверен на примере Bertin & Cummings и на круглом крыле Kinner.",
    "use": "vlm и llt, viscous=0, bodies=0: плоское крыло без крутки и V, линия 1/4 хорд прямая и без стреловидности; CLα на рад от нулевой подъёмной силы. Для llt (Вайсингер, одна панель по хорде) — поле CLalpha_Weissinger_perRad.",
    "tolerance": {"CLalpha_rel_default_grid": 0.03, "CLalpha_rel_converged": 0.01,
                  "note": "VLM сходится по размаху примерно с первым порядком; на сетке по умолчанию решатель может быть выше эталона на 1–2 %. Дополнительно проверять, что ошибка убывает при удвоении nSpan."},
    "validation": {"BertinCummings_AR5_sweep45_4x1": {"ours": round(bertin, 4), "book": 3.443},
                   "circularWing_Kinner": {"ours_extrapolated": round(circ_ext, 4), "theory": 1.790}},
    "cases": ls_cases,
})

def isa(h):
    T0, p0, L, R, g0 = 288.15, 101325.0, 0.0065, 287.05287, 9.80665
    T = T0 - L * h
    p = p0 * (T / T0) ** (g0 / (L * R))
    return p / (R * T), T, p


rho0 = isa(0)[0]
mom = []
for D, T in ((0.5613, 54.7), (0.5613, 30.0), (0.3048, 10.0), (1.0, 100.0)):
    A = math.pi * D * D / 4
    vi = math.sqrt(T / (2 * rho0 * A))
    P = T * vi
    row = {"diameter_m": D, "thrust_N": T, "rho": round(rho0, 5), "vi_hover_mps": round(vi, 4), "Pideal_hover_W": round(P, 3)}
    # осевой полёт V = 5 и 10 м/с: vi = −V/2 + sqrt((V/2)² + T/(2ρA))
    for V in (5.0, 10.0):
        v = -V / 2 + math.sqrt((V / 2) ** 2 + T / (2 * rho0 * A))
        row[f"Pideal_climb_V{int(V)}_W"] = round(T * (V + v), 3)
    mom.append(row)
dump("momentum.json", {
    "id": "momentum_theory",
    "source": "Теория идеального диска (Рэнкин–Фруд): vi = √(T/2ρA), P = T·vi; осевой подъём vi = −V/2 + √((V/2)² + T/2ρA). Leishman, Principles of Helicopter Aerodynamics, гл. 2.",
    "use": "bemt: идеальная мощность — нижняя граница. Проверки: P_bemt ≥ P_ideal; FM = P_ideal/P_bemt в 0.5–0.8 для малых винтов; при cd = 0, без концевых потерь и с идеальной круткой (θ·r = const, равномерная индуктивная скорость) BEMT → теория импульса в пределах 2 %. У лопасти с постоянным шагом (как bladeStations) коэффициент индуктивных потерь κ больше на 5–15 %, там проверяется только P ≥ P_ideal.",
    "tolerance": {"P_ideal_limit_rel": 0.02, "FM_range": [0.5, 0.8]},
    "cases": mom,
})

# ---------------------------------------------------------------- ISA
isa_rows = []
for h in (0, 1000, 2000, 5000, 11000):
    r, T, p = isa(h)
    isa_rows.append({"h_m": h, "T_K": round(T, 3), "p_Pa": round(p, 1), "rho": round(r, 5)})
# Таблица ISO 2533: ρ(0)=1.2250, ρ(1000)=1.1117, ρ(5000)=0.73612, ρ(11000)=0.36392
for h, rr in ((0, 1.2250), (1000, 1.1117), (5000, 0.73612), (11000, 0.36392)):
    assert rel(next(x["rho"] for x in isa_rows if x["h_m"] == h), rr) < 5e-4
dump("isa.json", {"id": "isa", "source": "ISO 2533 / ГОСТ 4401-81, тропосфера", "tolerance": {"rho_rel": 0.0005}, "cases": isa_rows})

print("benchmarks written to", OUT)
print("Bertin", bertin, "circular", circ_ext)
for c in ls_cases:
    if c["planform"] == "rect":
        print("LS", c)
for c in llt_cases:
    if c["AR"] in (6, 10):
        print(c)
print("example wing", AR_w, lam_w, CLa_w, e_w)
for j in jk:
    print("Joukowski", j["alphaDeg"], j["CL_exact"], j["CL_pressureIntegral"], j["chord_model"])
print(thin)
print(mom[0])
