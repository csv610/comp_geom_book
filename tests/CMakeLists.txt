cmake_minimum_required(VERSION 3.28)

include(FetchContent)
FetchContent_Declare(
  googletest
  URL https://github.com/google/googletest/archive/v1.15.2.tar.gz
)
set(FETCHCONTENT_QUIET OFF)
FetchContent_MakeAvailable(googletest)

file(GLOB TEST_SOURCES *.cpp)
foreach(testfile ${TEST_SOURCES})
  get_filename_component(testname ${testfile} NAME_WE)
  add_executable(${testname} ${testfile})
  target_link_libraries(${testname} PRIVATE geom GTest::gtest_main GTest::gtest GTest::gmock)
  add_test(NAME ${testname} COMMAND ${testname})
endforeach()
