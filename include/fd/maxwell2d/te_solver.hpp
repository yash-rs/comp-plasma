#pragma once

#include "fd/grid2d.hpp"
#include "fd/staggered_grid2d.hpp"
#include <Eigen/Dense>

namespace fd::maxwell2d{

    class TESolver2D{
        const Grid2D grid_;
        double dt_;
        Eigen::MatrixXd Ex_;
        Eigen::MatrixXd Ey_;
        Eigen::MatrixXd Bz_;
        Eigen::MatrixXd Bz_prev; // B matrix for n - 1/2 time step for energy calculation
        Eigen::VectorXd energy_;
        Eigen::VectorXd time_;
        void step_(bool E, bool B);
        Eigen::MatrixXd dx_;
        Eigen::MatrixXd dy_;
        void ddx_(const Eigen::MatrixXd&); // calculates spatial x derivative for any input matrix
        void ddy_(const Eigen::MatrixXd&); // cslculates spatial y derivative for any input matrix
        double calc_energy_() const; 
        public:
            TESolver2D(const Grid2D&, const Eigen::MatrixXd&, const Eigen::MatrixXd&, const Eigen::MatrixXd&);
            void solve(double, double);

            const Eigen::MatrixXd& Ex(){return Ex_;}
            const Eigen::MatrixXd& Ey(){return Ey_;}
            const Eigen::MatrixXd& Bz(){return Bz_;}
            const Eigen::VectorXd& energy(){return energy_;}
            const Eigen::VectorXd& time(){return time_;}
    };

    class TEYeeSolver2D{
        const StaggeredGrid2D grid_;
        double dt_;
        Eigen::MatrixXd divE_;
        Eigen::MatrixXd Ex_;
        Eigen::MatrixXd Ey_;
        Eigen::MatrixXd Bz_;
        Eigen::MatrixXd Bz_prev_; // B matrix for n - 1/2 time step for energy calculation
        Eigen::VectorXd energy_;
        Eigen::VectorXd time_;
        void step_(bool E, bool B);
        Eigen::MatrixXd dx_;
        Eigen::MatrixXd dy_;
        void dEydx_(const Eigen::MatrixXd&); // cslculates spatial derivatives in a staggered way
        void dExdy_(const Eigen::MatrixXd&);
        void dBdx_(const Eigen::MatrixXd&);
        void dBdy_(const Eigen::MatrixXd&);
        double calc_energy_() const;
        public:
            TEYeeSolver2D(const StaggeredGrid2D&, const Eigen::MatrixXd&, const Eigen::MatrixXd&, const Eigen::MatrixXd&);
            void solve(double, double);
            const Eigen::MatrixXd& Ex(){return Ex_;}
            const Eigen::MatrixXd& Ey(){return Ey_;}
            const Eigen::MatrixXd& Bz(){return Bz_;}
            const Eigen::VectorXd& energy(){return energy_;}
            const Eigen::VectorXd& time(){return time_;}
            Eigen::MatrixXd divE(const Eigen::MatrixXd&, const Eigen::MatrixXd& Ey);
    };

}