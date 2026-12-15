# vtol::physics — расчётные модули: профили (панели + погранслой), поляры 360°, BEMT, VLM/LLT,
# винт + крыло, балансировка, устойчивость, массы. Зависит только от vtol::interfaces.
# все src/*.cpp: новый модуль добавляется файлами, без правки этого списка
file(GLOB VTOL_PHYSICS_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)
add_library(vtol_physics STATIC ${VTOL_PHYSICS_SOURCES})
add_library(vtol::physics ALIAS vtol_physics)
target_include_directories(vtol_physics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(vtol_physics PUBLIC vtol::interfaces)
target_compile_features(vtol_physics PUBLIC cxx_std_20)

if(VTOL_BUILD_TESTS)
  file(GLOB VTOL_PHYSICS_TESTS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_*.cpp)
  # test_avl читает файлы .avl через core::readAvl — только если модуль core есть в дереве
  set(VTOL_PHYSICS_HAVE_CORE OFF)
  if(EXISTS ${PROJECT_SOURCE_DIR}/core/CMakeLists.txt)
    set(VTOL_PHYSICS_HAVE_CORE ON)
  else()
    list(FILTER VTOL_PHYSICS_TESTS EXCLUDE REGEX "test_avl\\.cpp$")
  endif()
  foreach(t ${VTOL_PHYSICS_TESTS})
    get_filename_component(n ${t} NAME_WE)
    add_executable(physics_${n} ${t})
    target_link_libraries(physics_${n} PRIVATE vtol::physics)
    target_compile_definitions(physics_${n} PRIVATE VTOL_DATA_DIR="${PROJECT_SOURCE_DIR}/data"
                               VTOL_PHYSICS_REF_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/ref")
    target_include_directories(physics_${n} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    if(n STREQUAL "test_avl")
      target_link_libraries(physics_${n} PRIVATE vtol::core)
    endif()
    add_test(NAME physics.${n} COMMAND physics_${n})
  endforeach()
endif()
