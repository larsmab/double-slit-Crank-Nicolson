#include <armadillo>
#include <iostream>
#include "sim.h"


Sim::Sim(int in_M, double in_T, double in_dt, double in_h)
{
    M = in_M;
    T = in_T;
    dt = in_dt;
    h = in_h;
}

int Sim::index(int i, int j) {
    int k = i + (M-2)*j;
    return k;
}


std::pair<arma::sp_cx_mat, arma::sp_cx_mat> Sim::gen_AB(const double r, const arma::cx_vec a, const arma::cx_vec b){
    int dim = (M-2)*(M-2);
    arma::sp_cx_mat A(dim, dim);
    A.diag(0) = a;
    A.diag(1).fill(-r);
    A.diag(-1).fill(-r);
    A.diag(M-2).fill(-r);
    A.diag(-(M-2)).fill(-r);
    arma::sp_cx_mat B(dim, dim);
    B.diag(0) = b;
    B.diag(1).fill(r);
    B.diag(-1).fill(r);
    B.diag(M-2).fill(r);
    B.diag(-(M-2)).fill(r);

    for (int j = 1; j < M-2; j++)
    {
        int jdx = j*(M-2);
        A(jdx, jdx-1) = 0.0;
        A(jdx-1, jdx) = 0.0;
        B(jdx, jdx-1) = 0.0;
        B(jdx-1, jdx) = 0.0;
    }
    //clean up because we use sp_cx_mat
    A.clean(0.0);
    B.clean(0.0);

    return {A,B};
}