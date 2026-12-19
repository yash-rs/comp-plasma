#include "fd/grid2d.hpp"

namespace fd{
    Grid2D::Grid2D(double xa, double xb, double ya, double yb, double Nx, double Ny):
    xa_(xa), xb_(xb), ya_(ya), yb_(yb), Nx_(Nx), Ny_(Ny){
        hx_ = (xb_ - xa_) / Nx_;
        hy_ = (yb_ - ya_) / Ny_;
        
    }
}