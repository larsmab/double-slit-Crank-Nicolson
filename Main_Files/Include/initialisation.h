#include <armadillo>
#include <iostream>

struct Params {
    double h, dt, T;
    double xc, sigma_x, px;
    double yc, sigma_y, py;
    double v0;
};

// Read parameters from file
Params read_params(const std::string& filename);
// Initialise the wavefunction state
void init_state(const Params& params, arma::cx_mat& u, arma::vec& x, arma::vec& y);
// Initialise the potential with double-slit barrier(s)
void init_potential(const Params& params, arma::cx_mat& V, arma::vec& x, arma::vec& y);