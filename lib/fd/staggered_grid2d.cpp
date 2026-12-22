#include "fd/grid1d.hpp"
#include "fd/staggered_grid2d.hpp"

#include <Eigen/Dense>

namespace fd {
    StaggeredGrid2D::StaggeredGrid2D(double xa, double xb, double ya, double yb, int Nx, int Ny):
    xa_(xa), xb_(xb), ya_(ya), yb_(yb), Nx_(Nx), Ny_(Ny),
    primalx_(xa_, xb_, Nx_),
    primaly_(ya_, yb_, Ny_),
    dualx_(xa_ + (xb_ - xa_)/Nx_/2, xb_ + (xb_ - xa_)/Nx_/2, Nx_),
    dualy_(ya_ + (yb_ - ya_)/Ny_/2, yb_ + (yb_ - ya_)/Ny_/2, Ny_){
    }

    int StaggeredGrid2D::periodicWrapperx(int i) const{
        if (i % Nx_ < 0){
            return (i%Nx_)+Nx_;
        }
        else {
            return i%Nx_;
        }
    }
    int StaggeredGrid2D::periodicWrappery(int i) const{
        if (i % Ny_ < 0){
            return (i%Ny_)+Ny_;
        }
        else {
            return i%Ny_;
        }
    }
    
}
