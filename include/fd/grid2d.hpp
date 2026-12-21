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
        int Nx_;
        int Ny_;
        Eigen::VectorXd nodesx_;
        Eigen::VectorXd nodesy_;
        public:
            Grid2D(double xa, double xb, double ya, double yb, int Nx, int Ny);
            double xa() const {return xa_;}
            double xb() const {return xb_;}
            double ya() const {return ya_;}
            double yb() const {return yb_;}
            double hx() const {return hx_;}
            double hy() const {return hy_;}
            int Nx() const {return Nx_;}
            int Ny() const {return Ny_;}
            const Eigen::VectorXd& nodesx() const {return nodesx_;}
            const Eigen::VectorXd& nodesy() const {return nodesy_;}
            int periodicWrapperx(int i) const;
            int periodicWrappery(int i) const;
    };

}