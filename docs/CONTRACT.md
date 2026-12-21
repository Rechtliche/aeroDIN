# Контракт модулей aeroDIN (v0.6, документ ред. 2026-12-15b)

Программа универсальная: самолёт любой схемы, мультиротор, VTOL любого вида (tilt-rotor, tilt-wing, lift+cruise, tailsitter, tilt-tri), планер. Ни один модуль не зашивает конкретный аппарат: число поверхностей, тел и роторов любое, имена берутся из данных, роли (`SurfaceRole`, `RotorRole`) только для GUI и отчётов. Tilt-tri ред. 7.4 — первый тестовый проект, а не цель.

Владелец контракта — тред интеграции. Код модулей зависит только от `interfaces/` и друг от друга так, как показано ниже.

## Папки и владельцы

| Папка | Владелец (тред) | Что внутри | CMake-цель |
| --- | --- | --- | --- |
| `interfaces/` | интеграция | заголовки контракта `vtol/*.hpp`, без внешних зависимостей | `vtol::interfaces` (INTERFACE) |
| `core/geom/` | ядро | профили NACA/.dat, сплайны, VLM-решётка из `LiftingSurface`, генерация лопасти и поза ротора при tilt, поверхностные сетки, STL, .msh, запись VTU/VTP/PVD, `Atmosphere::isa` | `vtol::geom` (STATIC) |
| `physics/` | физика и массы | решатели (`ISolver`), анализ профилей (`IAirfoilAnalyzer`), массы (`computeMassProperties`) | `vtol::physics` (STATIC) |
| `core/` | ядро | `IEngine`: проект, JSON, реестр решателей, запуск sweep в потоках, экспорт CSV/VTK/AVL, `Atmosphere::isa` | `vtol::core` (STATIC) |
| `gui/` | интерфейс | Qt 6 Widgets + OpenGL 3.3, работает только через `IEngine` | `vtol_gui` (exe) |
| `app/` | интеграция | `vtol_cli` (пакетный запуск), интеграционные тесты | `vtol_cli` (exe) |
| `data/` | интеграция | проект аппарата, чертежи, CAD, параметры | — |

Зависимости: `geom → interfaces`; `physics → interfaces, geom`; `core → interfaces, geom, physics`; `gui → interfaces, core`; `app → всё`. GUI не включает заголовки physics.

## Правила

1. Единицы в API — СИ, углы в радианах внутри решателей; в структурах `FlightCondition`, JSON и GUI — градусы (поля `...Deg`).
2. Система координат геометрии: x назад от носка, y вправо, z вверх (как в чертежах и AVL). Моменты — относительно `Aircraft::refPoint`, если решатель не получил `options["ref"]="cg"`.
3. Решатель не бросает исключений наружу: ошибки через `PointResult::status` и `messages`. Проверяет `ProgressSink::isCancelled()` хотя бы раз в 0,2 с.
4. Пустое поле результата = «не считалось». GUI показывает только заполненное.
5. `id` решателей: `panel2d`, `llt`, `vlm`, `bemt`, `coupled` (винт + крыло), `trim`, `performance` (лётные характеристики), `loads` (нагрузки и V–n), `noise` (шум винтов), `panel3d`, `ns2d` (Навье–Стокс 2D, ламинарный), `rans2d`. Новые id — сообщить интеграции.
6. Изменение контракта: добавлять поля можно в любой момент (минорная версия). Поэтому структуры контракта не инициализировать позиционно (`Airfoil{"NACA 4412", {}}`): с `-Wextra` новое поле ломает сборку. Писать по полям или с назначенными инициализаторами (`{.name = "NACA 4412"}`), переименование или удаление — только через интеграцию (мажорная версия, `kContractVersionMajor`).
7. Внешние библиотеки: JSON — собственный парсер ядра (порядок и неизвестные ключи сохраняются, BOM читается), Qt 6.4+ (gui; 3D — собственный OpenGL 3.3, VTK не обязателен, файлы VTU/VTP пишет geom для ParaView), GoogleTest (тесты). Подключение через vcpkg (`vcpkg.json` в корне) или `find_package`; без найденной библиотеки модуль должен собираться с понятной ошибкой CMake.
8. Сборка: `cmake -S . -B build && cmake --build build && ctest --test-dir build`. Цель — MSVC 2022 на Windows; Linux GCC 13 — для проверки в облаке. Без предупреждений на `/W4` и `-Wall -Wextra`.

## Универсальность (v0.3)

- **Поверхности:** `LiftingSurface.role` (Wing, HorizontalTail, VerticalTail, VTail, Canard, Fin, Winglet, Other), `tilt` — поворотное крыло или стабилизатор (`TiltJoint`: pivot, axis, minDeg, maxDeg, controlName; угол в `controlsDeg[controlName]`).
- **Тела:** `Body.shape` (Octagon, Ellipse, SuperEllipse с `superEllipseExponent`, Revolution), `tilt` или `tiltWithRotor` для поворотной гондолы.
- **Роторы:** `role` (Lift, Cruise, LiftAndCruise, Tail, Other), `ducted` + `ductChord`, `variablePitch` (шаг в `RotorState.collectiveDeg`), `coaxialWith`. Неподвижный винт: `tiltMinDeg == tiltMaxDeg`.
- **Массы:** `attachedTo` = `rotor:<id>`, `surface:<id>`, `gear:px,py,pz:ax,ay,az` или пусто.
- **Sweep:** параметры `altitude` и `geometry` (`target` — путь в проекте, например `surfaces/vtail/sections/1/chord`) для параметрических исследований конструкции.
- **Запрещено в коде модулей:** сравнения с конкретными id (`"front_r"`, `"vtail"`), фиксированное число роторов или поверхностей, константы аппарата. Всё — из `Aircraft`.

## Эталоны и проверка конструкции (v0.3)

- **Данные пользователя не истина.** Проект tilt-tri и результаты AVL — это проверка совпадения на одинаковых входных данных, а не доказательство правильности. Сам аппарат тоже не идеален.
- **Правильность методов** проверяется только по независимым эталонам: аналитика (Жуковский, эллиптическое крыло, теория импульса), XFOIL, опубликованные эксперименты (NACA TR/TN, продувки UIUC, данные винтов APC/UIUC). Совпадение с AVL — вторая ступень: проверка, что мы читаем ту же геометрию.
- **Программа сама указывает на слабые места.** Решатели кладут замечания в `PointResult.findings`, ядро сливает их в `CaseResult.findings` (без дублей по code + where, с худшим value) (`DesignFinding`: severity, code, category, text, where, value, threshold, unit, suggestion), `IEngine::reviewDesign` собирает их по всем кейсам. GUI показывает их отдельным списком «Замечания к конструкции».

| code | Условие (по умолчанию) | Severity |
| --- | --- | --- |
| `static_margin_low` / `static_margin_negative` | запас (Xnp − Xcg)/САХ < 5 % / < 0 | Warning / Critical |
| `spiral_unstable` | Re λ спиральной моды > 0, время удвоения < 20 с — Warning, < 8 с — Critical | Warning / Critical |
| `dutch_roll_damping_low` | ζ голландского шага < 0,08 | Warning |
| `short_period_damping_low` | ζ короткопериодической < 0,35 | Warning |
| `cnb_negative` | Cnβ < 0 | Critical |
| `stall_margin_low` | CL крейсера > 0,8·CLmax | Warning |
| `hover_thrust_margin_low` | T_max/W < 1,3 в висении | Warning |
| `oei_uncontrollable` | при отказе ротора: в висении ACAI ≤ 0 (нет баланса сил и моментов), в полёте вперёд нет баланса ни в горизонте, ни в планировании (решатель `oei`); у решателя `transition` с `failRotor` — потеря управления или касание земли после отказа (category control; потеря высоты после отказа больше `heightLossWarn` — `transition_height_loss`) | Critical |
| `oei_control_margin_low` | в висении при отказе ротора 0 < ACAI < `marginLow` (0,05) (решатель `oei`, category control) | Warning |
| `oei_no_level_flight` | без мотора нет горизонтального полёта, возможно только планирование (решатель `oei`, category performance) | Warning |
| `transition_not_completed` | Critical — касание земли, переход вперёд не завершён (не набрана AIRSPEED_MIN или не хватило времени), обратный переход не закончился остановкой; Warning — AIRSPEED_WAIT дольше Q_TRANS_FAIL (ArduPilot прервёт переход) (решатель `transition`) | Critical / Warning |
| `transition_height_loss` | потеря высоты при переходе > `heightLossWarn` (3 м) (решатель `transition`) | Warning |
| `transition_height_gain` | набор высоты при переходе > `heightGainWarn` (5 м), обычно «вспухание» при обратном переходе (решатель `transition`) | Warning |
| `transition_motor_saturation` | моторы VTOL на пределе оборотов (Q_M_SPIN_MAX) дольше `satWarn` (0,5 с) (решатель `transition`) | Warning |
| `motor_overload` | ток или мощность мотора > паспорта в любом кейсе | Warning |
| `local_stall` | местный cl > 0,9·clmax хотя бы на одной полосе | Warning |
| `trim_infeasible` | балансировка не найдена в пределах рулей и оборотов | Critical |
| `transition_corridor_gap` | в коридоре перехода есть V без баланса | Critical |
| `root_bending_over_limit` | расчётный корневой изгиб (× `safetyFactor`, по умолчанию 1,5) > `maxRootBending_Nm` (решатель `loads`) | Critical |
| `strength_reserve_low` | коэффициент запаса прочности элемента набора RF = допускаемое/расчётное < 1 — Critical, < 1,15 — Warning (решатель `structure`) | Critical / Warning |
| `flutter_margin_low` | скорость флаттера < 1,2·V_D (CS-VLA/CS-23 629; решатель `flutter`) | Critical |
| `divergence_margin_low` | скорость дивергенции < 1,2·V_D (решатель `flutter`) | Critical |
| `vortex_ring_risk` | Critical — режим или спуск в области вихревого кольца по Newman; Warning — в ранней зоне Yeates (решатель `vrs`, category hover) | Critical / Warning |
| `cruise_rotor_set_suboptimal` | при `rotorSet=auto` выбран набор без части роторов, и со всеми роторами мощность больше более чем на 15 % (сопротивление остановленных винтов учтено; решатель `trim`, threshold 0,15) | Info |
| `cruise_propeller_efficiency_low` | у активного ротора в точке сетки, ближайшей к скорости режима, η_винта = T·V/P_вала < 0,4 (винт висения в крейсере работает у нулевой тяги; решатель `performance`, threshold 0,4) | Warning |
| `gust_exceeds_maneuver` | n порыва при VC (Пратт, с ограничением CLmax/CLmin) > n манёвра (`nPos`, по умолчанию 3,8) | Warning |

Пороги — значения по умолчанию, пользователь меняет их в проекте (`designChecks` в JSON). Новые коды — сообщить интеграции.

## Определения величин

- Винт: CT = T/(ρn²D⁴), CP = P/(ρn³D⁵), n — об/с (как APC и UIUC); J = Va/(nD), Va — осевая составляющая скорости воздуха через диск; КПД = T·Va/P; FM = T^1,5/(√(2ρA)·P).
- Моменты в `PointResult.coeffs`/`total` — относительно `Aircraft::refPoint`, при `ref=cg` — относительно ЦТ по массам. Производные устойчивости и балансировка всегда относительно ЦТ.
- `staticMarginMac` = (Xnp − Xcg)/refChord. Xnp = Xm − Cmα/CLα·refChord, где Xm — точка, относительно которой взят Cmα. Производные всегда относительно ЦТ, поэтому Xnp = Xcg − Cmα/CLα·refChord и staticMarginMac = −Cmα/CLα.
- Внешние поляры: `Airfoil.polars` (`MeasuredPolar`), ядро читает файл (`xfoil` .pol или `csv` alpha_deg,cl,cd,cm) в `rows`; physics использует их вместо своей поляры, интерполируя по Re, и пишет в `messages`, какая поляра взята.

## Опции решателей (`RunCase.options`, строки)

Ключи чувствительны к регистру. Значения по умолчанию задаёт physics и выдаёт в `SolverInfo.options`; GUI строит форму из них, а не из этой таблицы.

| id | Ключи |
| --- | --- |
| `panel2d` | `surface`, `section` (индекс) или `airfoil` (имя), `Re`, `Mach`, `nCrit`, `viscous` (0/1). α — из `FlightCondition.alphaDeg`, поляра — через `Sweep` по `alpha`. Результат: `polars[0]` (одна точка), `fields`/`lines` с Cp(x), `coeffs` CL/CD/Cm. `field` (по умолчанию 1): поле невязкого течения `fields` «flow_field» (сетка O-типа в плоскости y = 0, м; `Cp`, `V/V∞`) и линии `streamline` (scalar — Cp); `fieldRadius` — радиус области, хорд |
| `panel3d` | `nAround` (20), `nAxial` (36), `nChord` (16), `nSpan` (12), `wings` (1), `bodies` (1), `ref` (`ref`/`cg`), `thin` (`auto`; список id или `none`), `shortenTail` (1), `strict` (1). Корень крыла в теле обрезается по поверхности тела; крыло сквозь гондолу — станции по границам пересечения; хвост тела у самой ЗК укорачивается до 10 % хорды перед ней (предупреждение), иначе отказ. Крылья с толщиной и тела панелями (Дирихле, след по потоку). Результат: `fields` «panel3d:<id>» (Cp по ячейкам и узлам), `coeffs` CL/CD/CY/Cl/Cm/Cn, линии `wake_<id>`, `scalars` panel3d_*. Пересекающиеся части с крыльями или след вплотную к другой части — `NotConverged` без коэффициентов (при `strict=0` — числа с предупреждением) |
| `ns2d` | `case` (`cylinder` / `cavity`), `Re` (40; пусто — ρ·V·size/μ по режиму), `size` (0.1 м: диаметр цилиндра или сторона каверны), `n` (цилиндр 128 ячеек по полуокружности, каверна 64 по стороне), `rOut` (100 радиусов), `fieldRadius` (5 D). Ламинарное несжимаемое течение; цилиндр — установившееся симметричное (Re > 47 — предупреждение, Re > 200 — отказ), каверна до Re 3200. Результат: `fields` «ns2d_flow» в плоскости x–z, м (Cp, V/V∞, ω·D/V∞, ψ; вектор V/V∞) и «cylinder_cp» (Cp на поверхности), линии `streamline`, `coeffs` CD (цилиндр, на ½ρV²·D), `scalars` Re, ns2d_cd, ns2d_cd_pressure, ns2d_cd_friction, ns2d_wake_length_D, ns2d_separation_deg (от задней точки), ns2d_vortex_a_D, ns2d_vortex_b_D, ns2d_cp_front, ns2d_cp_base, ns2d_iterations, ns2d_residual; каверна — ns2d_psi_min, ns2d_vortex_x/y, ns2d_div_max, ns2d_steps |
| `llt` | как `vlm`, одна панель по хорде (Вайсингер) |
| `vlm` | `nSpanWing`, `nSpanOther`, `nChord`, `bodies`, `viscous`, `derivatives`, `modes`, `ref` (`ref`/`cg`), `dragAreaExtra_m2`, `groundEffect` |
| `bemt` | `nPsi`, `driveEfficiency` (0,8); привод: `drive` (`auto`/`eta`/`electric`), `escEfficiency`, `soc`, `maxDuty`, `batteryMaxCurrent`, `extraCurrent_A`, `stoppedRotorCd` (1,0; флюгер ≈ 0,05 — сопротивление остановленного винта, scalars `rotor_<id>_stopped_drag_N`, компонент `rotor_stopped:<id>`) (общие для всех решателей с роторами, после physics/solvers-v1 @482d2d6); роторы и `rpm`/`thrustN` — из `FlightCondition.rotors` |
| `coupled` | опции `vlm` + `slipstream` |
| `trim` | `full6`, `oei`, `corridor`, `mass`, `freeControls` (через запятую), `rotorSet` (`all` по умолчанию; `auto` — при V ≥ 5 м/с набор роторов с наименьшей мощностью, зеркальные пары вместе; id через запятую; scalars `trim_rotor_on_<id>`, `trim_rotor_sets_tried`, `trim_power_all_rotors_W`) |
| `performance` | `vMin` (пусто — 1,1·Vs), `vMax`, `vStep`, `alphaMaxDeg`, `reserve` (доля энергии АКБ), `mass`, `motorPowerMaxW` (предел электрической мощности мотора; пусто — паспортный `Motor.maxCurrent` по току мотора), `driveEfficiency`, `nSpanWing`, `nChord`, `nPsi`. Результат: `polars[0]` — сбалансированная поляра CL–CD по V; `lines` `P_electric_W(V)` и `climbRate_mps(V)` (x = V, значение в `scalar`); scalars `perf_*`: `CLmax` (сбалансированный: Cm(ЦТ) = 0 рулём тангажа оперения), `CLmax_untrimmed`, `CLmax_trimmed` (1/0), `CLmax_trim_limited`, `Vs_mps`, `CD0`, `k`, `oswald_e`, `Kmax`, `V_Kmax_mps`, `Kmax_fit`, `V_Kmax_fit_mps`, `V_minP_mps`, `Pmin_W`, `V_bestRange_mps`, `endurance_min`, `range_km`, `rocMax_mps`, `V_roc_mps`, `sin_gamma_max`, `excess_thrust_to_weight_max`, `vertical_climb_possible`, `V_vertical_from_mps`, `P_at_V_W`, `CL_at_V`, `energy_usable_Wh`, по ротору `prop_eta_<id>` и `prop_J_<id>` (КПД винта и поступь в точке сетки, ближайшей к скорости режима). Подъём: sinγ = (T − D(L = W·cosγ))/W на полном газе (предел оборотов модели electric и предел мотора); при (T−D)/W ≥ 1 `rocMax_mps` не выводится, `vertical_climb_possible` = 1 |
| `loads` | `n` (число, `design`, `design-`), `mode` (`point`/`alpha`/`trim`), `rotorMounts` (`auto`/`none`/`rotor:surface,…`), `elasticAxis` (доля хорды, 0,25), `rootStation` (м или `body`), `safetyFactor` (1,5), `maxRootBending_Nm`, `nPos` (3,8), `nNeg` (−1,5), `VC`, `VD` (1,25·VC), `Ude`, `CLmax`, `CLmin`, `massRelief`, `vn`, `mass`, `nSpanWing`, `nChord`. Результат: `spanLoads` (shear, bendingMoment, torsion), линии `loads_shear|bending|torsion:<поверхность>[:left]`, `vn_maneuver`, `vn_gust_pos`, `vn_gust_neg`; scalars `loads_root_*`, `loads_station_*`, `vn_*`. Изгиб «конец вверх» и кручение «на кабрирование» положительны на обеих половинах |
| `noise` | `distance` (10 м), `harmonics` (10), `sum` (`energy`), `broadband` (1), `peggHighCL` (0), `dirStep` (10°), `ground` (1), `height` (10 м), `groundHalfWidth` (30 м), `groundN` (21), `fields`, `nPsi` (24), `driveEfficiency`. Без оборотов и тяг — балансировка (нужны массы). Результат: scalars `noise_OASPL_dB`, `noise_dBA`, `noise_tonal_dB`, `noise_broadband_dB` (наблюдатель на `distance` под центром роторов), `noise_OASPL_dB_phi<φ>` (плоскость x–z: 0° вниз, 90° вперёд, 180° вверх), `noise_OASPL_max_dB`, `noise_OASPL_max_phi_deg`, `noise_h<m>_<rotor>_dB`, `BPF_<rotor>_Hz`, `noise_CL_<rotor>`, `noise_distance_m`, `noise_ground_height_m`; линии `noise_directivity` (точки наблюдателя, scalar = OASPL), `noise_spectrum` (тоны) и `noise_spectrum_broadband` (1/3-октавы) — points.x = f, Гц, points.z = scalar = SPL, дБ, это не геометрия; сетка `noise_ground` (pointScalars `OASPL_dB`, `dBA`) |
| `sim6dof` | `start` (`trim` — балансировка по 6 уравнениям, допуск 0,01 Н / 0,001 Н·м; `state` — условие как есть, θ = α), `inputs` (строка `ctl:<руль>=t:δ,…;rpm:<ротор>=…;tilt:<ротор>=…;on:<ротор>=…;fx=…;fz=…`), `relative` (1 — приращения к начальным входам), `windN`, `windE`, `windD`, `height`, `groundEffect`, `stopAtGround`. Результат: линии `ts:<величина>` с точками (t, значение, 0) — `airspeed_mps`, `alpha_deg`, `beta_deg`, `phi_deg`, `theta_deg`, `psi_deg`, `height_m`, `p_dps`, `q_dps`, `r_dps`, `power_W`, `rpm_<ротор>`, `ctl_<руль>_deg`; это графики, не геометрия; линия `sim_trajectory` в осях геометрии (x = −север, y = восток, z = высота; scalar = t); scalars `sim_ok`, `sim_hit_ground`, `sim_evaluations`, `sim_t_end_s`, `sim_*_end`, `sim_height_min_m`, `sim_height_max_m`, `sim_phi_absmax_deg`, `trim_converged`, `trim_alpha_deg`, `trim_residual_max` |
| `vrs` | `descentRate`, `pitchDeg`, `k` (0,65), `critical`, `wpSpdDn`, `pilotSpdDn`, `landFinalSpd` (спуски ArduPilot, м/с), `earlyOnset` (0,23), `earlyExit` (1,25), `earlyVxMax` (0,67) — ранняя зона Yeates в долях v_h, `vStep`, `mass`. Результат: линии `vrs_boundary_onset`, `vrs_boundary_exit` и `vrs_boundary_onset_early` (x — горизонтальная скорость, y — скорость снижения, м/с; не геометрия), scalars `vrs_*`. Модель: индуктивная скорость по Johnson (NASA TP-2005-213477), граница по скорости уноса следа √(k²V_x² + (V_z+v)²) < 0,74·v_h (Newman); ранний критерий — лётные данные Yeates: −V_z/v_h от `earlyOnset` до `earlyExit` при V_x/v_h ≤ `earlyVxMax`; тяга при снижении = тяге висения, винты не взаимодействуют |
| `oei` | `mode` (`auto`/`hover`/`forward`), `vHoverMax` (3 м/с — граница висения при `auto`), `failed` (`all` или список роторов), `tiltAuthorityDeg` (±10°, векторное управление наклоном), `thrustMaxFraction` (1), `marginLow` (0,05), `trimCheck` (1 — сверка балансировкой), `gammaMaxDeg` (25), `bankMaxDeg` (5), `rotorSet` (`all`), `mass`, `drive` (`auto`), `driveEfficiency` (0,8), `nSpanWing`, `nChord`, `nPsi`. Результат: scalars `oei_*`. Висение — индекс ACAI (Du et al., JGCD 2015) по зонотопу достижимых F_z, M_x, M_y, M_z без отказавшего ротора и сверка балансировкой; полёт вперёд — trim по 6 уравнениям с креном без скольжения, иначе наименьший угол снижения γ |
| `structure` | `cases` (`design,design-` — расчётные n по V–n из `loads`, или числа), `safetyFactor` (1,5), `reserveWarn` (1,15), `nModes` (6), `surfaces` (пусто — все с `structure`), `maxElementLength`, `VC`, `VD` (м/с EAS), `nPos` (3,8), `nNeg` (−1,5), `CLmax`, `CLmin`, `mode`, `mass`, `nSpanWing` (20), `nChord` (4). Нужен `LiftingSurface.structure`, иначе InvalidInput. Результат: линии вдоль оси балки в осях геометрии — `struct_deflection:<половина>` (прогиб, scalar = w, м), `struct_rf:<половина>` (наименьший запас по полосам), `struct_mode<k>:<половина>` (форма k в масштабе 10 % длины); scalars `struct_rf_min`, `struct_rf_min_<половина>`, `struct_rf_<элемент>`, `struct_rf_s_m_<половина>`, `struct_sigma_MPa_<…>`, `struct_tau_MPa_<…>`, `struct_tip_deflection_m_<…>`, `struct_tip_twist_deg_<…>`, `struct_max_twist_deg_<…>`, `struct_mode<k>_Hz_<…>`, `struct_mode<k>_torsion_fraction_<…>`, `struct_case_n_<…>`, `struct_half_mass_kg_<…>`, контроль `struct_root_bending_vs_loads_rel_<…>`, `struct_check_root_bending_rel_err_<…>`. Балка Эйлера–Бернулли + кручение Сен-Венана, корень заделан. Элементы сечения работают вместе: общая нейтральная ось по E·A с членами Штейнера, σ = E·(κ₁·Δz + κ₂·Δx) в крайних точках каждого элемента. τ — от кручения по доле GJ элемента и от поперечной силы по виду сечения. RF = допускаемое/(напряжение·safetyFactor). Устойчивость сжатых элементов (местная потеря, обшивка) не проверяется (в `messages` всегда есть сообщение уровня Warning; допуск один на растяжение и сжатие) |
| `flutter` | `nModes` (6), `VD` (м/с EAS), `vMax`, `vStep` (м/с TAS), `clAlpha` (`both` — худшее из 2π и поправки по VLM; `2pi`; `vlm`), `structuralDamping` (g, 0), `surfaces`, `maxElementLength`, `nSpanWing` (20), `nChord` (4). Результат: линии `flutter_zeta:<половина>:<вариант>:<форма>` и `flutter_freq:<половина>:<вариант>:<форма>` (points.x = V TAS, м/с, points.y = ζ или f, Гц; это графики V–g и V–f, не геометрия); scalars `flutter_V_TAS`, `flutter_V_EAS`, `flutter_V_min_EAS`, `flutter_freq_Hz`, `flutter_k`, `flutter_mode`, `flutter_VD_EAS`, `flutter_vmax_TAS`, `flutter_none_below_V_TAS`, `flutter_clalpha_factor_mean_<…>`, `divergence_V_TAS`, `divergence_V_EAS`, `divergence_V_min_EAS`. Метод p-k (Хассиг) с полосовой теорией Теодорсена, дивергенция по K⁻¹A₀; сверка — крыло Goland |
| `transition` | `profile` (`forward` — висение → крейсер, `back` — крейсер → висение, `both`), `paramFile` (`.param` ArduPilot), `params` (переопределения `ИМЯ=значение`), `height` (30 м над землёй), `hoverHold` (1 с), `cruiseHold` (4 с), `hoverAfter` (3 с), `tMax` (90 с), `dt` (0,02 с), `outputEvery` (2), `heightLossWarn` (3 м), `heightGainWarn` (5 м), `satWarn` (0,5 с), `windN`, `windE`, `groundEffect` (0), `jointQuantDeg` (1°), `failRotor` (id ротора с отказом мотора; пусто — без отказа), `failTime` (с от начала расчёта, в любой фазе), `mass`, `nSpanWing`, `nChord`, `nPsi`. Результат: линии `ts:*` (как у `sim6dof`, плюс `ts:phase`, `ts:tilt_<ротор>_deg`) и `sim_trajectory`; scalars `trans_ok`, `trans_forward_done`, `trans_back_done`, `trans_fail_timeout`, `trans_t_hover_s`, `trans_t_forward_start_s`, `trans_t_timer_s`, `trans_t_done_s`, `trans_t_back_start_s`, `trans_fwd_*` и `trans_back_*` (`duration_s`, `distance_m`, `energy_Wh`, `power_max_W`, `height_loss_m`, `height_gain_m`, `pitch_max_deg`, `alpha_max_deg`, `rpm_limit_s`; у прямого ещё `airspeed_wait_s`, `pitch_min_deg`), `trans_t_assist_s` (начало помощи VTOL по скорости, Q_ASSIST_SPEED), `trans_t_angle_assist_s` (начало помощи по углу: отклонение крена или тангажа больше Q_ASSIST_ANGLE дольше Q_ASSIST_DELAY, как VTOL_Assist::should_assist), `trans_assist_s` (время помощи в AIRSPEED_WAIT), `trans_roll_absmax_deg`, `trans_surface_limit_s`, `sim_evaluations`; при `failRotor` — `oei_t_fail_s`, `oei_fail_phase`, `oei_lost_control` (1 — |φ| > 90° или |θ| > 80°), `oei_fail_roll_max_deg`, `oei_fail_pitch_dev_deg`, `oei_fail_height_loss_m`, `oei_fail_airspeed_min_mps`. 6DOF под моделью автопилота с логикой ArduPilot QuadPlane 4.7 (фазы AIRSPEED_WAIT → TIMER → DONE, Q_TILT_*, Q_TRANSITION_MS, Q_TRANS_DECEL, Q_BACKTRANS_MS, помощь VTOL Q_ASSIST_SPEED, Q_ASSIST_ANGLE, Q_ASSIST_DELAY — из `paramFile`/`params`); регуляторы — ПИД вместо TECS и AC_AttitudeControl, датчики идеальные, приводы без задержки |

Результат с роторами (physics ed29d50): `coeffs` — силы аппарата вместе с винтами; планер без винтов — scalars `airframe_CL`, `airframe_CD`, `airframe_CY`, `airframe_Cl`, `airframe_Cm`, `airframe_Cn`; `CDp` — от планера.

## Данные аппарата

- `data/vtol_tilt_tri_rev7.4.vtol.json` — проект tilt-tri ред. 7.4 (геометрия, роторы, кейсы, эталонные значения и список допущений).
- `data/vtol_tilt_tri_chertezhi_rev6-7.4.pdf` (+ текст `chertezhi_text.txt`) — чертежи, 19 листов.
- `data/cad/VTOL_rev7_maket_shrinkwrap_1-1.stl` — оболочка всего аппарата, мм, в системе геометрии (грунт z = −142,4). Для 3D-панелей и CFD.
- `data/cad/VTOL_rev6_sborka.stp` — сборка ред. 6 (STEP). Полные STL ред. 6 и печатный макет 1:9,3 — в корне `/mnt/project-files/`.
- `data/params/VTOL_rev7_ArduPilot.param`, `VTOL_rev7_komplektaciya.xlsx` — параметры автопилота и комплектация с массами.

## Соглашения (v0.2)

- **Рули.** `controlsDeg`: `"<имя>_sym"` и `"<имя>_anti"`; просто `"<имя>"` идёт в anti при `gainSym = 0`, иначе в sym. δ_прав = gS·sym + gA·anti, δ_лев = gS·sym − gA·anti. Плюс — задняя кромка вниз (от нормали поверхности).
- **Шасси.** Массы группы `gear` хранятся в убранном положении, `attachedTo = "gear:px,py,pz:ax,ay,az"` (точка и ось выпуска), `controlsDeg["gear"]` — угол выпуска, градусы (135 = выпущено).
- **Знаки моментов и угловых скоростей** — как в AVL: Cl + при правом крыле вниз, Cn + при носе вправо. `omega` (p, q, r) — в связанных осях полёта; в систему геометрии переводится как (−p, q, −r).
- **Линейная алгебра в physics** — собственный LU, без Eigen.
- **Оси STL из Inventor** (`1_Model\STL`, `Sborka_STEP_STL`) совпадают с осями геометрии: x назад, y вправо, z вверх, мм.

## История

- Документ ред. 2026-12-20 (контракт v0.8, структуры не менялись): решатель `transition`, коды `transition_not_completed`, `transition_height_loss`, `transition_height_gain`, `transition_motor_saturation`; отказ мотора в переходе (`failRotor`, `failTime`, `oei_*`, находка `oei_uncontrollable`).
- v0.8 (2026-12-16): силовой набор для решателей `structure` и `flutter`: `StructuralMaterial` (СИ), `Aircraft.materials`, `LiftingSurface.structure` (`SurfaceStructure`: `members` — `StructuralMember` Tube/RectTube/Skin/Explicit на участке s полуразмаха, `elasticAxisXc`, `massFromMembers`). Ядро читает, пишет и проверяет (материал существует и уникален, E, G > 0, 0 ≤ sStart < sEnd, размеры сечения по виду, EI/GJ > 0 у Explicit). Коды `strength_reserve_low`, `flutter_margin_low`, `divergence_margin_low`. Решатели `sim6dof`, `vrs`, `oei`, `structure` и `flutter` в таблице опций, коды `vortex_ring_risk`, `oei_control_margin_low`, `oei_no_level_flight`, уточнён `oei_uncontrollable`.
- v0.7 (2026-12-16): `Rotor.inertiaKgM2` — момент инерции вращающейся части (винт + ротор мотора) относительно оси, кг·м², 0 = не задан; для гироскопического момента в 6DOF (h = I·Ω·spin·(−n), n — направление тяги). Ядро читает, пишет и проверяет (≥ 0).
- Документ ред. 2026-12-15b (контракт v0.6, структуры не менялись): решатели `performance` и `loads` в таблице опций, опции привода electric и `trim rotorSet`, решатель `noise`, коды `root_bending_over_limit`, `gust_exceeds_maneuver`, `cruise_rotor_set_suboptimal`, `cruise_propeller_efficiency_low`, `coeffs` и `airframe_*` с роторами.
- v0.6 (2026-12-15): `Rotor.mountedOn` и `Rotor.mountedSide` — явное крепление ротора к поверхности (для нагрузок `loads`: опция `rotorMounts=auto` берёт их первыми, геометрия — только для незаданных). Ядро читает, пишет и проверяет (поверхность существует, сторона −1/0/+1).
- v0.5 (2026-12-15): `MeasuredPolar` и `Airfoil.polars` (внешние поляры XFOIL/продувок, читает ядро); определения CT/CP/J/FM, опорной точки моментов и запаса; коды `local_stall`, `trim_infeasible`.
- v0.4 (2026-12-15): `Coefficients.filled` (биты посчитанных полей, 0 = решатель до v0.4); таблица опций решателей; VTK в GUI не обязателен.
- v0.3 (2026-12-15): универсальная модель аппарата (роли поверхностей и роторов, `TiltJoint` для tilt-wing, формы сечений тел, ducted/variablePitch/coaxial, `collectiveDeg`, Sweep по высоте и геометрии, `Aircraft.configuration`); `DesignFinding`, `CaseResult.findings`, `PointResult.findings`, `IEngine::reviewDesign` (с реализацией по умолчанию, v0.2-код собирается). Только добавления, мажорная версия прежняя.
- v0.2 (2026-12-15): цель `vtol::geom` (core/geom) до physics; полный набор операторов `Vec3` и макрос `VTOL_VEC3_FULL_OPS`; JSON без nlohmann.
