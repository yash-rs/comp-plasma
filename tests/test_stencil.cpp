#include <gtest/gtest.h>
#include "fd/stencil.hpp"
#include <Eigen/Dense>

TEST(Stencil, SecondDerivativeCentral){
    Eigen::VectorXd offsets(3);
    offsets << -1, 0, 1;
    Eigen::VectorXd w = fd::stencilWeights(offsets, 2);
    ASSERT_EQ(w.size(), 3);
    EXPECT_NEAR(w(0), 1.0, 1e-12);
    EXPECT_NEAR(w(1), -2.0, 1e-12);
    EXPECT_NEAR(w(2), 1.0, 1e-12);

}