#ifndef FUN_H
#define FUN_H


#include <armadillo>
#include <iostream>
#include "initialisation.h"




// Build Crank-Nicolson matrices A and B
void build_CN_matrices(const Params& p, arma::sp_cx_mat& A, arma::sp_cx_mat& B);
// Run the simulation
void run_simulation(const Params& p,
                    const arma::cx_mat& V,
                    arma::cx_mat& U_0,
                    const arma::sp_cx_mat& A,
                    const arma::sp_cx_mat& B);


#endif FUN_H