# Контракт модулей VTOL aero solver (v0.2, 2026-12-15)

Владелец контракта — тред интеграции. Код модулей зависит только от `interfaces/` и друг от друга так, как показано ниже.

## Папки и владельцы

| Папка | Владелец (тред) | Что внутри | CMake-цель |
| --- | --- | --- | --- |
| `interfaces/` | интеграция | заголовки контракта `vtol/*.hpp`, без внешних зависимостей | `vtol::interfaces` (INTERFACE) |
| `core/geom/` | ядро | профили NACA/.dat, сплайны, VLM-решётка из `LiftingSurface`, генерация лопасти и поза ротора при tilt, поверхностные сетки, STL, .msh, запись VTU/VTP/PVD, `Atmosphere::isa` | `vtol::geom` (STATIC) |
| `physics/` | физика и массы | решатели (`ISolver`), анализ профилей (`IAirfoilAnalyzer`), массы (`computeMassProperties`) | `vtol::physics` (STATIC) |
| `core/` | ядро | `IEngine`: проект, JSON, реестр решателей, запуск sweep в потоках, экспорт CSV/VTK/AVL, `Atmosphere::isa` | `vtol::core` (STATIC) |
| `gui/` | интерфейс | Qt 6 Widgets + VTK, работает только через `IEngine` | `vtol_gui` (exe) |
| `app/` | интеграция | `vtol_cli` (пакетный запуск), интеграционные тесты | `vtol_cli` (exe) |
| `data/` | интеграция | проект аппарата, чертежи, CAD, параметры | — |

Зависимости: `geom → interfaces`; `physics → interfaces, geom`; `core → interfaces, geom, physics`; `gui → interfaces, core`; `app → всё`. GUI не включает заголовки physics.

## Правила

1. Единицы в API — СИ, углы в радианах внутри решателей; в структурах `FlightCondition`, JSON и GUI — градусы (поля `...Deg`).
2. Система координат геометрии: x назад от носка, y вправо, z вверх (как в чертежах и AVL). Моменты — относительно `Aircraft::refPoint`, если решатель не получил `options["ref"]="cg"`.
3. Решатель не бросает исключений наружу: ошибки через `PointResult::status` и `messages`. Проверяет `ProgressSink::isCancelled()` хотя бы раз в 0,2 с.
4. Пустое поле результата = «не считалось». GUI показывает только заполненное.
5. `id` решателей: `panel2d`, `llt`, `vlm`, `bemt`, `coupled` (винт + крыло), `trim`, `panel3d`, `rans2d`. Новые id — сообщить интеграции.
6. Изменение контракта: добавлять поля можно в любой момент (минорная версия), переименование или удаление — только через интеграцию (мажорная версия, `kContractVersionMajor`).
7. Внешние библиотеки: JSON — собственный парсер ядра (порядок и неизвестные ключи сохраняются, BOM читается), Qt 6.5+ и VTK 9.3 (gui), GoogleTest (тесты). Подключение через vcpkg (`vcpkg.json` в корне) или `find_package`; без найденной библиотеки модуль должен собираться с понятной ошибкой CMake.
8. Сборка: `cmake -S . -B build && cmake --build build && ctest --test-dir build`. Цель — MSVC 2022 на Windows; Linux GCC 13 — для проверки в облаке. Без предупреждений на `/W4` и `-Wall -Wextra`.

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

- v0.2 (2026-12-15): цель `vtol::geom` (core/geom) до physics; полный набор операторов `Vec3` и макрос `VTOL_VEC3_FULL_OPS`; JSON без nlohmann.
