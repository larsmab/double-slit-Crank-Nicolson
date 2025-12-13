#include <armadillo>
#include <iostream>
#include <fstream>
#include "functions.h"
#include "Source/Initialisation.cpp"

// Run simulation function
void run_simulation(const Params& p,
                    const arma::cx_mat& V,
                    arma::cx_mat& u,
                    const arma::sp_cx_mat& A,
                    const arma::sp_cx_mat& B) {
    
    arma::cx_vec b;
    arma::cx_mat u_next;
    // Number of time steps
    int num_steps = static_cast<int>(p.T / p.dt);

    // Helper function to export u at time steps
    auto output = [](const arma::cx_mat& u) {
        std::ofstream outfile("Time_Evolution.txt", std::ios::app);
        outfile << u << std::endl;
        outfile.close();
    };

    // Output initial state
    output(u);
    
    // Time evolution loop
    for (int n = 0; n < num_steps; n++) {
        // Implement the Crank-Nicolson time-stepping here
        // First perform the matrix multiplication
        b = B * u;
        // Now solve Au^{n+1}=b for u^{n+1}
        u_next = arma::spsolve(A, b);

        // Output results at desired intervals to a file
        if (n % 100 == 0) {
            output(u_next);
        }
    }
}

// Main
int main(int argc, char** argv) {
    Params p = read_params("init_params.txt");
    
    // Initialize vectors for spatial coordinates
    arma::vec x, y;
    
    // Initialize potential V and initial state u
    arma::cx_mat V, u;
    init_state(u, x, y, p); 
    init_potential(V, x, y, p.v0); 
    
    // Build Crank-Nicolson matrices (sparse)
    arma::sp_cx_mat A, B;
    build_CN_matrices(p, A, B);
    
    // Run simulation
    run_simulation(p, V, u, A, B);
}