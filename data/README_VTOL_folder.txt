VTOL tilt-tri — ВЕСЬ ПРОЕКТ В ОДНОЙ ПАПКЕ (с 13.11.2026, ред. 7.4)
====================================================================
Рабочий стол\VTOL — единственная рабочая папка. Правила Inventor читают и пишут только сюда.
Чтобы отправить проект кому-то — заархивировать папку VTOL целиком (без _Arhiv, если нужно меньше).

1_Model\                 Inventor: VTOL_rev6_sborka.iam + все .ipt
   pravila\              правила iLogic (цепочка — zapusk.txt: build → parts2 → tail → wing → servo → shassi)
   STL\                  STL из Inventor в осях самолёта (x назад, y вправо, z вверх) — для проверок, не для печати
   Sborka_STEP_STL\      вся сборка STEP/STL (правило vtol_eksport.vb)
2_Pechat\                115 STL для Bambu Lab P1S, уже уложены на стол + README_pechat.txt (настройки, сборка, ArduPilot)
   _Probnyi_styk\        пробный стык S3 + Ш3 + S4 — печатать первым
3_DXF\                   DXF, CSV, точки для Inventor
4_Chertezhi\             чертежи PDF (19 листов), рендеры
   Razvesovka\           развесовка (масса, ЦТ)
5_Elektronika\           VTOL_rev7_komplektaciya.xlsx (что купить), VTOL_rev7_ArduPilot.param
6_AVL\                   avl352.exe и все расчёты AVL (README_AVL.txt); .bat запускают avl352.exe из этой же папки
_Arhiv\                  старые версии (_red6.x…7.3), комплект 6.6, устаревшие STL — ничего не удалено

Как работать
• Правка модели: открыть 1_Model\VTOL_rev6_sborka.iam, в iLogic → «Внешние правила» → правило из 1_Model\pravila → «Выполнить».
• Печать: только из 2_Pechat (README_pechat.txt — таблица деталей и настройки).
• Старые папки (Документы\VTOL_rev6, Загрузки\vtol_tilt_tri_rev6_STL_pechat, Загрузки\vtol_tilt_tri_rev6_detali_DXF,
  Загрузки\VTOL_rev7_komplekt, Загрузки\VTOL_rev6.6_komplekt, Загрузки\VTOL_AVL, avl352.exe на столе) после проверки
  можно удалить — всё скопировано сюда (журнал копирования — pereezd_log.txt).
