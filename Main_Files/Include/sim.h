#ifndef SIM_H
#define SIM_H


#include<armadillo>


class Sim {
public:
    //variables
    int M;
    int T;

    //methods
    Sim(int M, int T); //initialization

    int index(int i, int j); //translates to index in vector

    std::pair<arma::sp_cx_mat, arma::sp_cx_mat> gen_AB(double r, arma::cx_vec a, arma::cx_vec b);
};




#endif