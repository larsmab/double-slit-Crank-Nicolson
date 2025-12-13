#ifndef SIM_H
#define SIM_H


#include<armadillo>


class Sim {
public:
    //variables
    int M;
    double dt, T, h;
    arma::sp_cx_mat A, B; //FN iterating matrices
    arma::cx_mat u, u_next; //sikkert nyttig med current og neste state lagret
    arma::mat V;

    //methods
    Sim(int in_M, double in_T, double in_dt, double in_h); //initialization

    int index(int i, int j); //translates to index in vector

    std::pair<arma::sp_cx_mat, arma::sp_cx_mat> gen_AB();
};




#endif