add_executable(test_stencil test_stencil.cpp)
target_link_libraries(test_stencil PRIVATE fd GTest::gtest_main)
gtest_discover_tests(test_stencil)