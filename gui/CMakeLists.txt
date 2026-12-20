# vtol_gui — графический интерфейс (frontend) софта аэроанализа VTOL.
# Собирается сам по себе или через add_subdirectory(gui) из корневого CMakeLists.
cmake_minimum_required(VERSION 3.21)
project(vtol_gui VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_AUTOMOC ON)

find_package(Qt6 6.2 REQUIRED COMPONENTS Widgets OpenGL OpenGLWidgets)  # PDF отчёта — QPdfWriter из Qt6::Gui

# Общие интерфейсы (контракт v0.1). Если корневой проект уже объявил цель vtol::interfaces — берём её.
if(TARGET vtol::interfaces)
    set(VTOL_IFACE vtol::interfaces)
else()
    add_library(vtol_gui_interfaces INTERFACE)
    target_include_directories(vtol_gui_interfaces INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/../interfaces/include)
    set(VTOL_IFACE vtol_gui_interfaces)
endif()

# Вся логика и виджеты — в библиотеке, чтобы тесты проверяли их без main().
add_library(vtol_gui_lib STATIC
    src/MainWindow.cpp          src/MainWindow.h
    src/ProjectModel.cpp        src/ProjectModel.h
    src/MeshBuilder.cpp         src/MeshBuilder.h
    src/Templates.cpp           src/Templates.h
    src/ContractInit.h
    src/CpuState.cpp            src/CpuState.h
    src/ReportExport.cpp        src/ReportExport.h
    src/HelpTips.cpp            src/HelpTips.h
    src/widgets/AnalysisPage.cpp  src/widgets/AnalysisPage.h
    src/widgets/FindingsPanel.cpp src/widgets/FindingsPanel.h
    src/widgets/GeometryPage.cpp  src/widgets/GeometryPage.h
    src/widgets/CasePage.cpp      src/widgets/CasePage.h
    src/widgets/AirfoilPage.cpp   src/widgets/AirfoilPage.h
    src/widgets/ResultsPage.cpp   src/widgets/ResultsPage.h
    src/widgets/PlotWidget.cpp    src/widgets/PlotWidget.h
    src/widgets/Viewer3D.cpp      src/widgets/Viewer3D.h
    src/widgets/TableUtil.h
)
target_include_directories(vtol_gui_lib PUBLIC src)
target_link_libraries(vtol_gui_lib PUBLIC ${VTOL_IFACE} Qt6::Widgets Qt6::OpenGL Qt6::OpenGLWidgets)
# Viewer3D вызывает glPolygonMode (GL 1.1) напрямую: на Windows он экспортируется только из opengl32.dll
if(WIN32)
    target_link_libraries(vtol_gui_lib PUBLIC opengl32)
endif()

# Движок: настоящее ядро, если цель vtol::core есть в сборке; иначе — заглушка GUI (данные не физические).
option(VTOL_GUI_FORCE_STUB "Собрать GUI с заглушкой вместо ядра" OFF)
if(TARGET vtol::core AND NOT VTOL_GUI_FORCE_STUB)
    target_link_libraries(vtol_gui_lib PUBLIC vtol::core)
    target_compile_definitions(vtol_gui_lib PUBLIC VTOL_GUI_HAVE_CORE=1)
else()
    message(STATUS "vtol_gui: ядро не подключено — сборка с заглушкой движка")
    # Отчёт (vtol/core/report.hpp) зависит только от контракта и JSON ядра — берём их исходники напрямую.
    target_sources(vtol_gui_lib PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../core/src/report.cpp ${CMAKE_CURRENT_SOURCE_DIR}/../core/src/json.cpp)
    target_include_directories(vtol_gui_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../core/include)
endif()
# Заглушка собирается всегда (нужна тестам GUI); Atmosphere::isa она определяет только без ядра.
target_sources(vtol_gui_lib PRIVATE src/stub/StubEngine.cpp src/stub/StubEngine.h)

if(MSVC)
    target_compile_options(vtol_gui_lib PUBLIC /utf-8 /W4)
else()
    target_compile_options(vtol_gui_lib PUBLIC -Wall -Wextra -Wpedantic)
endif()

add_executable(vtol_gui WIN32 src/main.cpp)
target_link_libraries(vtol_gui PRIVATE vtol_gui_lib)

# Тесты логики без окна (платформа offscreen).
if(NOT DEFINED VTOL_BUILD_TESTS OR VTOL_BUILD_TESTS)
    find_package(Qt6 REQUIRED COMPONENTS Test)
    enable_testing()
    add_executable(vtol_gui_tests tests/test_gui.cpp)
    target_link_libraries(vtol_gui_tests PRIVATE vtol_gui_lib Qt6::Test)
    target_compile_definitions(vtol_gui_tests PRIVATE VTOL_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../data")
    add_test(NAME vtol_gui_tests COMMAND vtol_gui_tests)
    set_tests_properties(vtol_gui_tests PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen" TIMEOUT 120)
endif()

# Windows: скопировать Qt DLL рядом с exe (windeployqt), чтобы запускалось двойным щелчком.
if(WIN32)
    find_program(WINDEPLOYQT windeployqt HINTS "${Qt6_DIR}/../../../bin")
    if(WINDEPLOYQT)
        add_custom_command(TARGET vtol_gui POST_BUILD
            COMMAND "${WINDEPLOYQT}" --no-translations "$<TARGET_FILE:vtol_gui>")
    endif()
endif()
