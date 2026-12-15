#!/usr/bin/env bash
# Полная проверка перед PR: чистая сборка всех модулей, предупреждения = ошибки, все тесты.
# Использование: tools/check.sh [build-dir]   (GUI собирается, если найдены Qt 6 и VTK)
set -euo pipefail
B=${1:-build-check}
rm -rf "$B"
GUI=OFF
if cmake --find-package -DNAME=Qt6 -DCOMPILER_ID=GNU -DLANGUAGE=CXX -DMODE=EXIST >/dev/null 2>&1; then GUI=ON; fi
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DVTOL_BUILD_GUI=$GUI -DCMAKE_COMPILE_WARNING_AS_ERROR=ON
cmake --build "$B" --parallel
ctest --test-dir "$B" --output-on-failure
echo "check.sh: OK (GUI=$GUI)"
