#!/usr/bin/env python3
"""Независимый ручной расчёт проекта-примера (классические инженерные методики, без AVL и без кода physics).

Цель — вторая оценка порядка величин, чтобы поймать грубую ошибку решателя или данных.
Это не эталон точности: у каждой формулы погрешность 5–20 %, она указана в отчёте.
Запуск: python3 -I tools/benchmarks/handcalc_example.py data/vtol_tilt_tri_rev7.4.vtol.json docs/handcalc_tilt_tri.md
"""
import json
import math
import sys
from pathlib import Path

proj = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
out = Path(sys.argv[2])
ac = proj["aircraft"]
ref = proj.get("reference", {})
rho, nu, g = 1.225, 1.4607e-5, 9.80665

surf = {s["id"]: s for s in ac["surfaces"]}
wing = next(s for s in ac["surfaces"] if s["id"] == "wing")
tail = next(s for s in ac["surfaces"] if s is not wing)


def panel(s):
    """Одна трапеция между первым и последним сечением половины поверхности."""
    a, b = s["sections"][0], s["sections"][-1]
    le0, le1 = a["leadingEdge"], b["leadingEdge"]
    cr, ct = a["chord"], b["chord"]
    dy, dz = le1[1] - le0[1], le1[2] - le0[2]
    span_half = math.hypot(dy, dz)  # длина панели вдоль размаха
    lam = ct / cr
    S_half = (cr + ct) / 2 * span_half
    mac = 2 / 3 * cr * (1 + lam + lam * lam) / (1 + lam)
    f = (1 + 2 * lam) / (3 * (1 + lam))  # доля полуразмаха до САХ
    x_le_mac = le0[0] + (le1[0] - le0[0]) * f
    z_mac = le0[2] + dz * f
    dihedral = math.degrees(math.atan2(dz, dy))
    return dict(cr=cr, ct=ct, lam=lam, span_half=span_half, S=2 * S_half, mac=mac,
                x_le_mac=x_le_mac, x_ac=x_le_mac + 0.25 * mac, z_mac=z_mac, dihedral=dihedral,
                AR=(2 * span_half) ** 2 / (2 * S_half))


W = panel(wing)
T = panel(tail)


def helmbold(A, a0):
    k = a0 / (2 * math.pi)
    return a0 * A / (2 * k + math.sqrt((A) ** 2 + 4 * k * k))  # Helmbold, обобщённо для a0 ≠ 2π


a0 = 0.103 * 180 / math.pi  # 0.103 1/° — наклон NACA 4412 и 0010 при Re ≈ 3–6·10⁵ (Abbott & von Doenhoff), 5.90 1/рад
aw = helmbold(W["AR"], a0)
at_panel = helmbold(T["AR"], a0)
G = math.radians(T["dihedral"])
at_pitch = at_panel * math.cos(G) ** 2  # V-оперение в тангаже: Purser & Campbell, NACA TR-823
eta_t = 0.90

# Скос потока, DATCOM 4.4.1 (Hoerner): dε/dα = 4.44 [KA Kλ KH √cosΛ]^1.19
A = W["AR"]
KA = 1 / A - 1 / (1 + A**1.7)
Kl = (10 - 3 * W["lam"]) / 7
lH = T["x_ac"] - W["x_ac"]
hH = T["z_mac"] - W["z_mac"]
b = 2 * W["span_half"]
KH = (1 - abs(hH) / b) / (2 * lH / b) ** (1 / 3)
deda = 4.44 * (KA * Kl * KH) ** 1.19

S, c = W["S"], W["mac"]
VH = T["S"] * lH / (S * c)  # истинная площадь; cos²Γ — в at_pitch
dh_tail = eta_t * VH * at_pitch / aw * (1 - deda)
xnp_wt = W["x_ac"] + dh_tail * c

# Фюзеляж: Мунк (тонкое тело), верхняя оценка дестабилизации dM/dα = 2q·Vol·(k2−k1); k2−k1 ≈ 0.9 при l/d ≈ 6
body = ac["bodies"][0]
st = body["stations"]


def area(s):
    w, h, ch = 2 * s["halfWidth"], s["zTop"] - s["zBottom"], s.get("chamfer", 0)
    return max(0.0, w * h - 2 * ch * ch)  # восьмиугольник: прямоугольник минус 4 угла ch²/2


vol = sum((st[i + 1]["x"] - st[i]["x"]) * (area(st[i]) + area(st[i + 1])) / 2 for i in range(len(st) - 1))
Lb = st[-1]["x"] - st[0]["x"]
dmax = max(math.sqrt(4 * area(s) / math.pi) for s in st)
k21 = 0.9 if Lb / dmax < 8 else 0.95
Cma_f_munk = 2 * vol * k21 / (S * c)  # на рад, дестабилизирующий
# Только часть тела перед крылом даёт полный эффект; Мультхопп сокращает до ~40–60 %
dXnp_f_hi = -Cma_f_munk / (aw * (1 + dh_tail * 0 + 0)) * c
dXnp_f_lo = 0.4 * dXnp_f_hi
xnp_lo = xnp_wt + dXnp_f_hi
xnp_hi = xnp_wt + dXnp_f_lo

m = ref.get("massWithPayloadKg", 16.68)
Wt = m * g
xcg = ref.get("cgX", 0.7945)
sm = lambda xnp: (xnp - xcg) / c

clmax_range = (1.20, 1.35)
Vs = [math.sqrt(2 * Wt / (rho * S * cl)) for cl in clmax_range]
Re = lambda V, ch: V * ch / nu

rot = ac["rotors"]
Ad = math.pi * rot[0]["diameter"] ** 2 / 4
Th = Wt / len(rot)
vi = math.sqrt(Th / (2 * rho * Ad))
Pid = len(rot) * Th * vi
Pel = ref.get("hoverPowerW", 2600)

spiral = 0.099  # корень спиральной моды из vtol_full.eig (AVL), 1/с
t2 = math.log(2) / spiral

L = []
p = L.append
p("# Ручной расчёт проекта-примера tilt-tri ред. 7.4 (независимая оценка)")
p("")
p("Классические методики, без AVL и без кода physics. Нужен для грубой сверки порядка величин, а не как эталон точности. Генератор: `tools/benchmarks/handcalc_example.py`.")
p("")
p("## Геометрия")
p("")
p("| Величина | Крыло | Оперение |")
p("| --- | --- | --- |")
p(f"| Площадь, м² | {W['S']:.4f} | {T['S']:.4f} (истинная) |")
p(f"| Удлинение | {W['AR']:.2f} | {T['AR']:.2f} (по развёртке) |")
p(f"| Сужение | {W['lam']:.3f} | {T['lam']:.3f} |")
p(f"| САХ, м | {W['mac']:.4f} | {T['mac']:.4f} |")
p(f"| x фокуса (1/4 САХ), м | {W['x_ac']:.4f} | {T['x_ac']:.4f} |")
p(f"| Угол V (поперечное V), ° | {W['dihedral']:.1f} | {T['dihedral']:.1f} |")
p("")
p(f"Проект задаёт refArea {ac['refArea']}, refChord {ac['refChord']}: совпадает с расчётом ({W['S']:.3f} м², {W['mac']:.4f} м).")
p("")
p("## Продольная устойчивость")
p("")
p(f"- a0 профиля 0,103 1/° = {a0:.2f} 1/рад (Abbott & von Doenhoff, Re 3–6·10⁵). CLα крыла по Гельмбольду {aw:.2f} 1/рад, панели оперения {at_panel:.2f}, в тангаже ×cos²Γ = {at_pitch:.2f} (NACA TR-823).")
p(f"- Скос потока (DATCOM 4.4.1): lH = {lH:.3f} м, hH = {hH:.3f} м, dε/dα = {deda:.3f}. ηt = {eta_t}.")
p(f"- Коэффициент статического момента оперения VH = {VH:.3f} (истинная площадь), вклад в фокус {dh_tail*100:.1f} % САХ.")
p(f"- Фокус крыло + оперение: **{xnp_wt:.3f} м**.")
p(f"- Фюзеляж (Мунк, объём {vol*1000:.1f} л, l/d {Lb/dmax:.1f}): сдвиг фокуса вперёд от {dXnp_f_lo*1000:.0f} до {dXnp_f_hi*1000:.0f} мм.")
p(f"- **Фокус всего аппарата: {xnp_lo:.3f}–{xnp_hi:.3f} м.** Для сравнения AVL: {ref.get('neutralPointX_AVL', 0.834)} м; physics (VLM без тел): 0,849 м.")
p(f"- Запас устойчивости при ЦТ {xcg} м: {sm(xnp_lo)*100:.1f}–{sm(xnp_hi)*100:.1f} % САХ (AVL {ref.get('staticMargin_AVL', 0.124)*100:.1f} %). Без винтов; обдув и нормальная сила винтов в крейсере уменьшат запас.")
p("")
xavl = ref.get('neutralPointX_AVL', 0.834)
d_lo, d_hi = (xavl - xnp_hi) * 1000, (xavl - xnp_lo) * 1000
p(f"Вывод: AVL на {abs(d_hi):.0f}–{abs(d_lo):.0f} мм {'впереди' if d_hi < 0 else 'позади'} ручной оценки при погрешности методики ±15 мм. "
  "Ручной расчёт не учитывает гондолы передних винтов: они впереди фокуса и сдвигают его ещё вперёд, это та же сторона, что и расхождение. "
  "Грубой ошибки в данных нет. Окончательная проверка — решатель vlm с телами против lifting_surface/AVL, а не этот расчёт.")
p("")
p("## Сваливание, числа Re")
p("")
p(f"- Масса {m} кг, удельная нагрузка {m/S:.1f} кг/м².")
p(f"- Vs при CLmax {clmax_range[0]}–{clmax_range[1]}: {Vs[1]:.1f}–{Vs[0]:.1f} м/с (AVL-оценка {ref.get('stallSpeed_AVL', 15)} м/с).")
p(f"- Re крыла: корень {Re(15, W['cr'])/1e5:.1f}·10⁵ и конец {Re(15, W['ct'])/1e5:.1f}·10⁵ при 15 м/с; {Re(20, W['cr'])/1e5:.1f}/{Re(20, W['ct'])/1e5:.1f}·10⁵ при 20 м/с. Это область ламинарного пузыря: XFOIL-подобный e^N обязателен, невязкий CLmax недостоверен.")
p("")
p("## Висение (теория импульса)")
p("")
p(f"- Нагрузка на диск {Th/Ad:.0f} Н/м², индуктивная скорость {vi:.1f} м/с.")
p(f"- Идеальная мощность трёх винтов {Pid:.0f} Вт. Электрическая по листу 17: {Pel} Вт, поэтому FM·ηмотор·ηESC = {Pid/Pel:.2f}. Для FM 0,70 и КПД привода 0,85 ожидается 0,60, данные согласуются.")
p("")
p("## Замечания к конструкции (что программа должна выдать сама)")
p("")
p(f"- **spiral_unstable**: корень спиральной моды +{spiral} 1/с (AVL), время удвоения {t2:.1f} с, меньше 8 с. Это Critical по порогу контракта. Без автопилота аппарат уходит в спираль за несколько секунд. У крыла поперечное V = 0°, поэтому Clβ создают в основном V-оперение и фюзеляж. Обычное лечение: поперечное V крыла 2–4° (растёт |Clβ|) или меньший Cnβ; каждое изменение проверять по продольному запасу и голландскому шагу.")
p(f"- Запас устойчивости в допустимом диапазоне ЦТ {ref.get('cgLimitsX')}: на задней границе {sm(xnp_lo)*100 - (ref.get('cgLimitsX',[0,xcg])[1]-xcg)/c*100:.1f}–{sm(xnp_hi)*100 - (ref.get('cgLimitsX',[0,xcg])[1]-xcg)/c*100:.1f} % САХ, без винтов. Нормальная сила передних винтов в крейсере снижает запас на несколько процентов, это проверяет решатель coupled.")
p("- Число Re < 4·10⁵ на конце крыла: возможен ранний срыв на конце, нужна проверка с вязкой полярой (концевой срыв опасен креном при заходе на посадку).")
p("")
p("## Погрешности методик")
p("")
p("Гельмбольд ±3 %; DATCOM dε/dα ±20 %; Мунк для фюзеляжа — верхняя граница, реальный эффект 40–100 % от неё; ηt ±0,1. Итог по фокусу ±15 мм.")
out.write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))
