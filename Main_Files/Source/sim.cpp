#include <armadillo>
#include <iostream>
#include "sim.h"


Sim::Sim(int in_M, double in_T, double in_dt, double in_h)
{
    M = in_M;
    T = in_T;
    dt = in_dt;
    h = in_h;

    //init state...
    //init potential...
    gen_AB();
}

int Sim::index(int i, int j) { //i and j should be inner indexes: not 0, or M-1
    int k = (i-1) + (M-2)*(j-1);
    return k;
}


std::pair<arma::sp_cx_mat, arma::sp_cx_mat> Sim::gen_AB(){
    int dim_inr = (M-2)*(M-2);
    arma::cx_double r(0, dt/(2*h*h));
    arma::cx_vec a(dim_inr),b(dim_inr);
    arma::cx_double I(0, 1.0); //imaginary number
    arma::cx_double ar = 1.0 + 4.0*r;
    arma::cx_double br = 1.0 - 4.0*r;
    for (int i = 1; i < M-1 ; i++){
        for (int j = 1; j < M-1; j++){
            int k = index(i,j);
            double Vij = V(i,j);
            a(k) = ar + I*(dt/2.0)*Vij;
            b(k) = br - I*(dt/2.0)*Vij;
        }
    }

    arma::sp_cx_mat A(dim_inr, dim_inr);
    A.diag(0) = a;
    A.diag(1).fill(-r);
    A.diag(-1).fill(-r);
    A.diag(M-2).fill(-r);
    A.diag(-(M-2)).fill(-r);
    arma::sp_cx_mat B(dim_inr, dim_inr);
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