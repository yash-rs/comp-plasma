#include "fd/grid2d.hpp"

namespace fd{
    Grid2D::Grid2D(double xa, double xb, double ya, double yb, int Nx, int Ny):
    xa_(xa), xb_(xb), ya_(ya), yb_(yb), Nx_(Nx), Ny_(Ny){
        if (xb_ <= xa_){
            throw std::invalid_argument("Grid2D: requires xb > xa");
        }
        if (yb_ <= ya_){
            throw std::invalid_argument("Grid2D: requires yb > ya");
        }
        if (Nx_ < 1 || Ny_ < 1){
            throw std::invalid_argument("Grid2D: requires both Nx and Ny to be >= 1");
        }
        hx_ = (xb_ - xa_) / Nx_;
        hy_ = (yb_ - ya_) / Ny_;
        nodesx_.resize(Nx_+1);
        nodesy_.resize(Ny_ + 1);
        for (int i=0;i<=Nx_;i++){
            nodesx_(i) = xa_+i*hx_;
        }
        for (int i=0;i<=Ny_;i++){
            nodesy_(i) = ya_+i*hy_;
        }
        
    }
    int Grid2D::periodicWrapperx(int i) const{
        if (i % Nx_ < 0){
            return (i%Nx_)+Nx_;
        }
        else {
            return i%Nx_;
        }
    }
    int Grid2D::periodicWrappery(int i) const{
        if (i % Ny_ < 0){
            return (i%Ny_)+Ny_;
        }
        else {
            return i%Ny_;
        }
    }
}