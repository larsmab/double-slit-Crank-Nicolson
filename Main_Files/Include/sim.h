#ifndef SIM_H
#define SIM_H


#include<armadillo>

struct Params {
    double h, dt, T;
    double xc, sigma_x, px;
    double yc, sigma_y, py;
    double v0;
};


class Sim {
public:
    //variables
    int M;
    int num_slits; // Number of slits in the barrier
    double dt, T, h;
    arma::sp_cx_mat A, B; //FN iterating matrices
    arma::cx_mat u, u_next; //sikkert nyttig med current og neste state lagret
    arma::mat V;
    arma::vec x, y; // Spatial coordinate grids
    Params params; // Store parameters

    //methods
    Sim(const std::string& filename, int number_of_slits); //initialization from parameter file

    int index(int i, int j); //translates to index in vector

    std::pair<arma::sp_cx_mat, arma::sp_cx_mat> gen_AB();

    // Initialise the wavefunction state
    void init_state();
    // Initialise the potential with double-slit barrier(s)
    void init_potential(int number_of_slits);

    // Run the simulation
    void run_simulation(std::string output_file_path="Results/evolution.bin");

private:
    // Read parameters from file (helper function)
    Params read_params(const std::string& filename);
};


#endif