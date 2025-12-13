#include <armadillo>
#include <iostream>
#include "initialisation.h"
    
Params read_params(const std::string& filename) {
    Params params;
    std::ifstream infile(filename);
    // If no file found, return error and exit
    if (!infile) {
        std::cerr << "Error opening parameter file: " << filename << std::endl;
        exit(1);
    }
    // Read parameters from file
    infile >> params.h >> params.dt >> params.T;
    infile >> params.xc >> params.sigma_x >> params.px;
    infile >> params.yc >> params.sigma_y >> params.py;
    infile >> params.v0;
    infile.close();
    return params;
}

void init_state(arma::cx_mat& u, arma::vec& x, arma::vec& y,
                      Params params) {
    
    // The length of the vectors
    int N = x.n_elem;

    // Extract parameters
    double x_c = params.xc;
    double y_c = params.yc;
    double sigma_x = params.sigma_x;
    double sigma_y = params.sigma_y;
    double p_x = params.px;
    double p_y = params.py;

    // Loop over all elements to initialise the wavefunciton
    for (int i = 0; i < N; i ++) {
        for (int j = 0; j < N; j ++) {

            // Exponential for an initial unnormalised Gaussian wavepacket
            // Calculate distances from the center
            double dx = x(i) - x_c;
            double dy = y(j) - y_c;

            // Real part of the exponent
            double real_exp =
                - (dx*dx) / (2.0*sigma_x*sigma_x)
                - (dy*dy) / (2.0*sigma_y*sigma_y);

            // Imaginary part of the exponent
            double phase = p_x * x(i) + p_y * y(j);

            // Combine to form the complex exponent
            std::complex<double> exponent =
                std::exp(std::complex<double>(real_exp, phase));
            
            // Enforce boundary conditions (wavefunction is zero at the edges)
            if (i == 0 || i == N-1 || j == 0 || j == N-1) {
                u(i, j) = 0;
            } else {
                u(i, j) = exponent; // Update the matrix element
            }
        }
    }

    // Normalise the wavefunction
    double norm = std::sqrt(arma::accu(arma::abs(u) % arma::abs(u)));
    u /= norm;
}

void init_potential(arma::mat& V, arma::vec& x, arma::vec& y,
                              double V0) {
    
    // Read in barrier parameters from file
    std::ifstream infile("../Include/init_potential.txt");
    double x_wall, wall_thickness;
    double y_centre, slit_aperture, separation;
    infile >> x_wall >> wall_thickness;
    infile >> y_centre >> slit_aperture >> separation;
    infile.close();

    int N = x.n_elem; // Length of the vectors
    // Derive geometry
    double wall_x_min = x_wall - wall_thickness/2.0;
    double wall_x_max = x_wall + wall_thickness/2.0;

    double mid_y_min = y_centre - separation/2.0;
    double mid_y_max = y_centre + separation/2.0;

    double upper_slit_y_min = mid_y_max;
    double upper_slit_y_max = mid_y_max + slit_aperture;

    double lower_slit_y_max = mid_y_min;
    double lower_slit_y_min = mid_y_min - slit_aperture;
    
    // Loop over all elements to initialise the potential
    for (int i = 0; i < N; i ++) {
        for (int j = 0; j < N; j ++) {
            
            // Check if the point is inside the barrier region
            bool in_wall_x = (x(i) >= wall_x_min) && (x(i) <= wall_x_max);
            // bool in_middle_piece = (y(j) >= mid_y_min) && (y(j) <= mid_y_max);

            // Check if in either slit
            bool in_upper_slit = (y(j) >= upper_slit_y_min) && (y(j) <= upper_slit_y_max);
            bool in_lower_slit = (y(j) >= lower_slit_y_min) && (y(j) <= lower_slit_y_max);

            bool in_slit = (in_upper_slit || in_lower_slit);
            // Set potential
            if (in_wall_x && !in_slit) {
                V(i, j) = V0; // Inside the barrier
            } else {
                V(i, j) = 0.0; // Outside the barrier
            }
        }
    }
}