#include <gtest/gtest.h>
#include "fd/grid2d.hpp"
#include "fd/staggered_grid2d.hpp"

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

TEST(StaggeredGrid2D, NodeLayout){
    // Nx != Ny and a non-trivial domain, so x/y mix-ups and offset errors show up
    const double xa = 0.0, xb = 2.0, ya = -1.0, yb = 3.0;
    const int Nx = 16, Ny = 8;
    fd::StaggeredGrid2D grid(xa, xb, ya, yb, Nx, Ny);

    const double hx = (xb - xa) / Nx;
    const double hy = (yb - ya) / Ny;
    EXPECT_DOUBLE_EQ(grid.hx(), hx);
    EXPECT_DOUBLE_EQ(grid.hy(), hy);

    // same node count as Grid1D: N+1 entries
    EXPECT_EQ(grid.primalnodesx().size(), Nx + 1);
    EXPECT_EQ(grid.dualnodesx().size(), Nx + 1);
    EXPECT_EQ(grid.primalnodesy().size(), Ny + 1);
    EXPECT_EQ(grid.dualnodesy().size(), Ny + 1);

    // primal starts at the domain start, last real cell is one h before the end
    EXPECT_DOUBLE_EQ(grid.primalnodesx()(0), xa);
    EXPECT_DOUBLE_EQ(grid.primalnodesx()(Nx - 1), xb - hx);
    EXPECT_DOUBLE_EQ(grid.primalnodesy()(0), ya);
    EXPECT_DOUBLE_EQ(grid.primalnodesy()(Ny - 1), yb - hy);

    // dual is shifted by half a cell
    EXPECT_DOUBLE_EQ(grid.dualnodesx()(0), xa + hx / 2);
    EXPECT_DOUBLE_EQ(grid.dualnodesx()(Nx - 1), xb - hx / 2);
    EXPECT_DOUBLE_EQ(grid.dualnodesy()(0), ya + hy / 2);
    EXPECT_DOUBLE_EQ(grid.dualnodesy()(Ny - 1), yb - hy / 2);
}

TEST(StaggeredGrid2D, PeriodicWrap){
    fd::StaggeredGrid2D grid(0.0, 1.0, 0.0, 1.0, 16, 8);

    EXPECT_EQ(grid.periodicWrapperx(0), 0);
    EXPECT_EQ(grid.periodicWrapperx(16), 0);
    EXPECT_EQ(grid.periodicWrapperx(-1), 15);
    EXPECT_EQ(grid.periodicWrapperx(33), 1);

    EXPECT_EQ(grid.periodicWrappery(0), 0);
    EXPECT_EQ(grid.periodicWrappery(8), 0);
    EXPECT_EQ(grid.periodicWrappery(-1), 7);
    EXPECT_EQ(grid.periodicWrappery(-8), 0);
}
