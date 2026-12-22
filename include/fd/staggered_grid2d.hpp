#pragma once

#include "fd/grid1d.hpp"
#include <Eigen/Dense>

namespace fd {
    class StaggeredGrid2D{
        double xa_;
        double xb_;
        double ya_;
        double yb_;
        int Nx_;
        int Ny_;
        Grid1D primalx_;
        Grid1D primaly_;
        Grid1D dualx_;
        Grid1D dualy_;
        
        public:
            StaggeredGrid2D(double xa, double xb, double ya, double yb, int Nx, int Ny);
            double xa() const {return xa_;}
            double xb() const {return xb_;}
            double ya() const {return ya_;}
            double yb() const {return yb_;}
            double hx() const {return primalx_.h();}
            double hy() const {return primaly_.h();}
            int Nx() const {return Nx_;}
            int Ny() const {return Ny_;}
            const Eigen::VectorXd& primalnodesx() const {return primalx_.nodes();}
            const Eigen::VectorXd& primalnodesy() const {return primaly_.nodes();}
            const Eigen::VectorXd& dualnodesx() const {return dualx_.nodes();}
            const Eigen::VectorXd& dualnodesy() const {return dualy_.nodes();}
            int periodicWrapperx(int i) const;
            int periodicWrappery(int i) const;
    };
}