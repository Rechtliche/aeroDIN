# Эталонные поляры XFOIL

Независимый эталон для `airfoil2d` (вязко-невязкий метод с полным взаимодействием).

- Программа: XFOIL 6.99 (пакет Ubuntu `xfoil 6.99.dfsg+1-3`), запуск без графики через `xvfb-run`.
- Профили NACA 4412 и 0012, генерация встроенная (`NACA xxxx`), `PPAR N 200`.
- `VISC Re`, `Mach 0`, `Ncrit 9`, свободный переход, `ITER 300`.
- `ASEQ 0 20 1`, затем `INIT` и `ASEQ -1 -8 1` (отрицательные углы — с нуля, без истории).

Команда для одного файла (Re = 1e6):

```
printf "NACA 4412\nPPAR\nN 200\n\n\nOPER\nVISC 1e6\nITER 300\nPACC\nnaca4412_1e6.pol\n\nASEQ 0 20 1\nINIT\nASEQ -1 -8 1\nPACC\n\nQUIT\n" | xvfb-run -a xfoil
```

Файлы: `naca4412_{2e5,4e5,1e6,3e6}.pol`, `naca0012_{1e6,3e6}.pol`.
