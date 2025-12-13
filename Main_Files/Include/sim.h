#ifndef SIM_H
#define SIM_H


#include<armadillo>


class Sim {
public:
    //variables
    int M;
    double dt, T, h;
    arma::sp_cx_mat A_, B_; //FN iterating matrices
    //methods
    Sim(int in_M, double in_T, double in_dt, double in_h); //initialization

    int index(int i, int j); //translates to index in vector

    std::pair<arma::sp_cx_mat, arma::sp_cx_mat> gen_AB(double r, arma::cx_vec a, arma::cx_vec b);
};




#endif