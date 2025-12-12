#include <armadillo>
#include <iostream>

// Parameters

struct Params {
    double h, dt, T;
    double xc, sigma_x, px;
    double yc, sigma_y, py;
    double v0;
};

// Function declarations (Maybe we add this to a header file later?)
Params read_params(const std::string& filename);
void init_state(const Params& params, arma::cx_mat& u, arma::vec& x, arma::vec& y);
void init_potential(const Params& params, arma::cx_mat& V, arma::vec& x, arma::vec& y);

void build_CN_matrices(const Params& p, arma::cx_mat& A, arma::cx_mat& B);
void run_simulation(const Params& p,
                    const arma::cx_mat& V,
                    const arma::cx_mat& A,
                    const arma::cx_mat& B);

// Main
int main(int argc, char** argv) {
    Params p = read_params("params.txt");
    // Example usage of initialization functions - must be implemented though
    arma::cx_mat V = init_potential(p);
    arma::cx_mat u = init_state(p);
    arma::cx_mat A, B;
    build_CN_matrices(p, A, B);
    run_simulation(p, V, A, B);
}