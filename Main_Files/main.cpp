#include <armadillo>
#include <iostream>
#include "functions.h"
#include "Source/Initialisation.cpp"

// Parameters
struct Params {
    double h, dt, T;
    double xc, sigma_x, px;
    double yc, sigma_y, py;
    double v0;
};


// Main
int main(int argc, char** argv) {
    Params p = read_params("params.txt");
    
    // Initialize vectors for spatial coordinates
    arma::vec x, y;
    
    // Initialize potential V and initial state U_0
    arma::cx_mat V, U_0;
    init_potential(p, V, x, y); 
    init_state(p, U_0, x, y); 
    
    // Build Crank-Nicolson matrices
    arma::cx_mat A, B;
    build_CN_matrices(p, A, B);
    
    // Run simulation
    void run_simulation(const Params& p,
                        const arma::cx_mat& V,
                        arma::cx_mat& U_0,
                        const arma::cx_mat& A,
                        const arma::cx_mat& B) {
        // Number of time steps
        int num_steps = static_cast<int>(p.T / p.dt);
        // Time evolution loop
        for (int n = 0; n < num_steps; n++) {
            // Implement the Crank-Nicolson time-stepping here

            // Output results at desired intervals to a file
        }
    };


    run_simulation(p, V, U_0, A, B);
}