#!/usr/bin/env bash
# Полная проверка перед PR: чистая сборка всех модулей, предупреждения = ошибки, все тесты.
# Использование: tools/check.sh [build-dir]   (GUI собирается, если найден Qt 6; VTOL_BUILD_GUI=ON|OFF задаёт явно)
set -euo pipefail
B=${1:-build-check}
rm -rf "$B"
# GUI: явно через VTOL_BUILD_GUI=ON/OFF, иначе пробный configure с find_package(Qt6)
if [[ -n "${VTOL_BUILD_GUI:-}" ]]; then
  GUI=$VTOL_BUILD_GUI
else
  GUI=OFF
  P=$(mktemp -d)
  printf 'cmake_minimum_required(VERSION 3.21)\nproject(p CXX)\nfind_package(Qt6 6.4 REQUIRED COMPONENTS Widgets OpenGLWidgets)\n' > "$P/CMakeLists.txt"
  if cmake -S "$P" -B "$P/b" >/dev/null 2>&1; then GUI=ON; fi
  rm -rf "$P"
fi
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DVTOL_BUILD_GUI=$GUI -DCMAKE_COMPILE_WARNING_AS_ERROR=ON
cmake --build "$B" --parallel
ctest --test-dir "$B" --output-on-failure
echo "check.sh: OK (GUI=$GUI)"
