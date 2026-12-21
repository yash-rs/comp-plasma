#include <gtest/gtest.h>
#include "fd/grid2d.hpp"

TEST(Grid2D, PeriodicWrap){
    // Nx != Ny, so a mixed-up x/y wrapper gets caught
    fd::Grid2D grid(0.0, 1.0, 0.0, 1.0, 16, 8);

    EXPECT_EQ(grid.periodicWrapperx(0), 0);
    EXPECT_EQ(grid.periodicWrapperx(15), 15);
    EXPECT_EQ(grid.periodicWrapperx(16), 0);
    EXPECT_EQ(grid.periodicWrapperx(-1), 15);
    EXPECT_EQ(grid.periodicWrapperx(-17), 15);
    EXPECT_EQ(grid.periodicWrapperx(33), 1);

    EXPECT_EQ(grid.periodicWrappery(0), 0);
    EXPECT_EQ(grid.periodicWrappery(7), 7);
    EXPECT_EQ(grid.periodicWrappery(8), 0);
    EXPECT_EQ(grid.periodicWrappery(-1), 7);
    EXPECT_EQ(grid.periodicWrappery(-8), 0);
}