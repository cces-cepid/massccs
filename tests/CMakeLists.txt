add_executable(test_core test_core.cpp)
target_link_libraries(test_core PRIVATE massccs_core)
add_test(NAME core COMMAND test_core ${PROJECT_SOURCE_DIR})

find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_FOUND)
  foreach(group examples formats invalid options iterations reference threads)
    add_test(NAME ${group}
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_cli.py $<TARGET_FILE:massccs> ${group})
    set_tests_properties(${group} PROPERTIES PROCESSORS 2 TIMEOUT 600)
  endforeach()
else()
  message(WARNING "Python 3 was not found: only the core test is available.")
endif()
