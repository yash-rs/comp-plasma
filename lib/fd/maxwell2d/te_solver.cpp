#include "fd/grid2d.hpp"
#include "fd/maxwell2d/te_solver.hpp"
#include <Eigen/Dense>
#include <cmath>

namespace fd::maxwell2d {
    TESolver2D::TESolver2D(const Grid2D& grid, const Eigen::MatrixXd& Ex0, const Eigen::MatrixXd& Ey0, const Eigen::MatrixXd& Bz0_5):
    grid_(grid), Ex_(Ex0), Ey_(Ey0), Bz_(Bz0_5), Bz_prev(Bz0_5){
        dt_ = 0; //placeholder, actual dt is taken from solve arg
        // testing grid size agrees with dimensions of E0 and B0
        if (Ex_.cols() != grid_.Nx() || Bz_.cols() != grid_.Nx() || Ey_.cols() != grid_.Nx()){
            throw std::invalid_argument("Grid2D Nx should match the number of columns in E0");
        }
        if (Ex_.rows() != grid_.Ny() || Bz_.rows() != grid_.Ny() || Ey_.rows() != grid_.Ny()){
            throw std::invalid_argument("Grid2D Ny should match the number of rows in E0");
        }
        dx_ = Eigen::MatrixXd::Zero(Ex_.rows(), Ex_.cols());
        dy_ = Eigen::MatrixXd::Zero(Ey_.rows(), Ey_.cols());
    }

    void TESolver2D::solve(double T_end, double dt){
        dt_ = dt;
        int steps = std::lround(T_end / dt);
        energy_.resize(steps);
        time_.resize(steps);
        for (int i=0; i<steps;i++){
            // electric field update
            TESolver2D::ddy_(Bz_);
            TESolver2D::ddx_(Bz_);
            TESolver2D::step_(true, false);
            
            // B update
            Bz_prev = Bz_;
            TESolver2D::ddx_(Ey_);
            TESolver2D::ddy_(Ex_);
            TESolver2D::step_(false, true);
             
            energy_(i) = TESolver2D::calc_energy_();
            time_(i) = (i+1)*dt_;   
        }

    }

    void TESolver2D::step_(bool E, bool B){
        if (E == true){
            Ex_ = Ex_ + dt_ * (dy_);
            Ey_ = Ey_ + dt_ * (-dx_);
        }
        else if (B == true){
            Bz_ = Bz_ + dt_ * (dy_ - dx_);
        }

    }

    void TESolver2D::ddx_(const Eigen::MatrixXd& input){ // centered FD scheme for spatial derivatives
       double hx = grid_.hx();
       int rows = input.rows();
       int cols = input.cols();
       for (int i=0;i<rows;i++){
        for(int j=0;j<cols;j++){
            dx_(i, j) = (input(i, grid_.periodicWrapperx(j+1)) - input(i, grid_.periodicWrapperx(j-1))) / (2*hx);

        }
       }
    }

    void TESolver2D::ddy_(const Eigen::MatrixXd& input){
        double hy = grid_.hy();
        int rows = input.rows();
        int cols = input.cols();
        for (int i=0;i<cols;i++){
            for (int j=0;j<rows;j++){
                dy_(j, i) = (input(grid_.periodicWrappery(j+1), i) - input(grid_.periodicWrappery(j-1), i)) / (2*hy);
            }
        }    
    }

    double TESolver2D::calc_energy_() const{
        double energy = Ex_.squaredNorm() + Ey_.squaredNorm() + ((Bz_prev + Bz_)/2).squaredNorm();
        energy *= (grid_.hx()*grid_.hy());

        return energy;
    }

    // YEE solver
    TEYeeSolver2D::TEYeeSolver2D(const StaggeredGrid2D& grid, const Eigen::MatrixXd& Ex0, const Eigen::MatrixXd& Ey0, const Eigen::MatrixXd& Bz0_5):
    grid_(grid), Ex_(Ex0), Ey_(Ey0), Bz_(Bz0_5), Bz_prev_(Bz0_5){
        dt_ = 0; //placeholder, actual dt is taken from solve arg
        // testing grid size agrees with dimensions of E0 and B0
        if (Ex_.cols() != grid_.Nx() || Bz_.cols() != grid_.Nx() || Ey_.cols() != grid_.Nx()){
            throw std::invalid_argument("Grid2D Nx should match the number of columns in E0");
        }
        if (Ex_.rows() != grid_.Ny() || Bz_.rows() != grid_.Ny() || Ey_.rows() != grid_.Ny()){
            throw std::invalid_argument("Grid2D Ny should match the number of rows in E0");
        }
        dx_ = Eigen::MatrixXd::Zero(Ex_.rows(), Ex_.cols());
        dy_ = Eigen::MatrixXd::Zero(Ey_.rows(), Ey_.cols());
        divE_ = Eigen::MatrixXd::Zero(Ey_.rows(), Ey_.cols());
    }

    void TEYeeSolver2D::solve(double T_end, double dt){
        dt_ = dt;
        int steps = std::lround(T_end / dt);
        energy_.resize(steps);
        time_.resize(steps);
        for (int i=0; i<steps;i++){
            // electric field update
            TEYeeSolver2D::dBdy_(Bz_);
            TEYeeSolver2D::dBdx_(Bz_);
            TEYeeSolver2D::step_(true, false);
            
            // B update
            Bz_prev_ = Bz_;
            TEYeeSolver2D::dEydx_(Ey_);
            TEYeeSolver2D::dExdy_(Ex_);
            TEYeeSolver2D::step_(false, true);
             
            energy_(i) = TEYeeSolver2D::calc_energy_();
            time_(i) = (i+1)*dt_;   
        }

    }

    void TEYeeSolver2D::step_(bool E, bool B){
        if (E == true){
            Ex_ = Ex_ + dt_ * (dy_);
            Ey_ = Ey_ + dt_ * (-dx_);
        }
        else if (B == true){
            Bz_ = Bz_ + dt_ * (dy_ - dx_);
        }

    }

    void TEYeeSolver2D::dEydx_(const Eigen::MatrixXd& input){ // centered FD scheme for spatial derivatives
       double hx = grid_.hx();
       int rows = input.rows();
       int cols = input.cols();
       for (int i=0;i<rows;i++){
        for(int j=0;j<cols;j++){
            dx_(i, j) = (input(i, grid_.periodicWrapperx(j+1)) - input(i, j)) / hx;

        }
       }
    }

    void TEYeeSolver2D::dExdy_(const Eigen::MatrixXd& input){
        double hy = grid_.hy();
        int rows = input.rows();
        int cols = input.cols();
        for (int i=0;i<rows;i++){
            for (int j=0;j<cols;j++){
                dy_(i, j) = (input(grid_.periodicWrappery(i+1), j) - input(i, j)) / hy;
            }
        }    
    }

    void TEYeeSolver2D::dBdy_(const Eigen::MatrixXd& input){
        double hy = grid_.hy();
        int rows = input.rows();
        int cols = input.cols();
        for (int i=0;i<rows;i++){
            for (int j=0;j<cols;j++){
                dy_(i, j) = (input(i, j) - input(grid_.periodicWrappery(i-1), j)) / hy;
            }
        }

    }

    void TEYeeSolver2D::dBdx_(const Eigen::MatrixXd& input){
        double hx = grid_.hx();
        int rows = input.rows();
        int cols = input.cols();
        for (int i=0;i<rows;i++){
            for (int j=0;j<cols;j++){
                dx_(i, j) = (input(i, j) - input(i, grid_.periodicWrapperx(j-1))) / hx;
            }
        }

    }

    double TEYeeSolver2D::calc_energy_() const{
        double energy = Ex_.squaredNorm() + Ey_.squaredNorm() + ((Bz_prev_ + Bz_)/2).squaredNorm();
        energy *= (grid_.hx()*grid_.hy());

        return energy;
    }

    Eigen::MatrixXd TEYeeSolver2D::divE(const Eigen::MatrixXd& Ex, const Eigen::MatrixXd& Ey){
        double hx = grid_.hx();
        double hy = grid_.hy();
        int rows = Ex.rows();
        int cols = Ex.cols();
        for (int i=0;i<rows;i++){
            for (int j=0;j<cols;j++){
                divE_(i, j) = (Ex(i, j) - Ex(i, grid_.periodicWrapperx(j-1))) / hx + (Ey(i, j) - Ey(grid_.periodicWrappery(i-1), j)) / hy;
            }
        }

        return divE_;

    }

}