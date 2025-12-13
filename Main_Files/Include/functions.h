#include <armadillo>
#include <iostream>


struct Params {
    double h, dt, T;
    double xc, sigma_x, px;
    double yc, sigma_y, py;
    double v0;
};

// Function declarations

// Read parameters from file
Params read_params(const std::string& filename);
// Initialise the wavefunction state
void init_state(const Params& params, arma::cx_mat& u, arma::vec& x, arma::vec& y);
// Initialise the potential with double-slit barrier(s)
void init_potential(const Params& params, arma::cx_mat& V, arma::vec& x, arma::vec& y);
// Build Crank-Nicolson matrices A and B
void build_CN_matrices(const Params& p, arma::sp_cx_mat& A, arma::sp_cx_mat& B);
// Run the simulation
void run_simulation(const Params& p,
                    const arma::cx_mat& V,
                    arma::cx_mat& U_0,
                    const arma::sp_cx_mat& A,
                    const arma::sp_cx_mat& B);
