#pragma once

#include <Eigen/Dense>

namespace fd{
    class Grid2D{
        double xa_;
        double xb_;
        double ya_;
        double yb_;
        double hx_;
        double hy_;
        double Nx_;
        double Ny_;
        Eigen::MatrixXd nodes;
        public:
            Grid2D(double xa, double xb, double ya, double yb, double Nx, double Ny);
    };

    class StaggeredGrid2D{};
}