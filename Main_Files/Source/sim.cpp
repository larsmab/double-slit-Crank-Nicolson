#include <armadillo>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <vector>
#include "../Include/sim.h"

Sim::Sim(const std::string& filename, int number_of_slits)
{
    // Store number of slits
    num_slits = number_of_slits;
    
    // Read parameters from file
    params = read_params(filename);
    
    // Set class variables from params
    h = params.h;
    dt = params.dt;
    T = params.T;
    
    // Calculate M (total grid points including boundaries)
    M = static_cast<int>(1.0 / h) + 1;
    
    // Initialize spatial coordinate vectors - M points including boundaries
    x = arma::linspace(0, 1, M);
    y = arma::linspace(0, 1, M);
    
    // Initialize matrices to correct size
    u.set_size(M, M);
    u_next.set_size(M, M);
    V.set_size(M, M);

    init_state(); // Initialise the state
    init_potential(number_of_slits); // Initialise the potential
    std::tie(A, B) = gen_AB(); // Generate Crank-Nicolson matrices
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

Params Sim::read_params(const std::string& filename) {
    Params params;
    std::ifstream infile(filename);
    // If no file found, return error and exit
    if (!infile) {
        std::cerr << "Error opening parameter file: " << filename << std::endl;
        exit(1);
    }
    
    // Read parameters from file in "key = value" format
    std::string line, key, equals;
    infile >> key >> equals >> params.h;
    infile >> key >> equals >> params.dt;
    infile >> key >> equals >> params.T;
    infile >> key >> equals >> params.xc;
    infile >> key >> equals >> params.sigma_x;
    infile >> key >> equals >> params.px;
    infile >> key >> equals >> params.yc;
    infile >> key >> equals >> params.sigma_y;
    infile >> key >> equals >> params.py;
    infile >> key >> equals >> params.v0;
    
    infile.close();
    
    std::cout << "Parameters read: h=" << params.h << ", dt=" << params.dt 
              << ", T=" << params.T << ", M will be " << static_cast<int>(1.0/params.h) + 1 << std::endl;
    std::cout << "Initial wavepacket center: (" << params.xc << ", " << params.yc << ")" << std::endl;
    std::cout << "Initial wavepacket widths: sigma_x=" << params.sigma_x 
              << ", sigma_y=" << params.sigma_y << std::endl;
    std::cout << "Initial wavepacket momenta: px=" << params.px << ", py=" << params.py << std::endl;
    std::cout << "Barrier potential: v0=" << params.v0 << std::endl;
    
    return params;
}


void Sim::init_state() {
    // Extract parameters from class member
    double x_c = params.xc;
    double y_c = params.yc;
    double sigma_x = params.sigma_x;
    double sigma_y = params.sigma_y;
    double p_x = params.px;
    double p_y = params.py;

    // Loop over all M grid points (0 to M-1)
    // Boundaries are at i=0, i=M-1, j=0, j=M-1
    // Interior points are i=1 to M-2, j=1 to M-2 (total M-2 interior points)
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < M; j++) {
            // Calculate distances from the center
            double dx = x(i) - x_c;
            double dy = y(j) - y_c;

            // Real part of the exponent
            double real_exp =
                - (dx*dx) / (2.0*sigma_x*sigma_x)
                - (dy*dy) / (2.0*sigma_y*sigma_y);

            // Imaginary part of the exponent (phase)
            double phase = p_x * x(i) + p_y * y(j);

            // Combine to form the complex exponent
            std::complex<double> exponent =
                std::exp(std::complex<double>(real_exp, phase));
            
            // Enforce boundary conditions (wavefunction is zero at boundaries)
            // Boundaries: i=0, i=M-1, j=0, j=M-1
            if (i == 0 || i == M-1 || j == 0 || j == M-1) {
                u(i, j) = 0;
            } else {
                u(i, j) = exponent; // Interior points
            }
        }
    }

    // Normalise the wavefunction
    // Project requirement: sum(|u|^2) = 1 (probability, not density)
    double norm = std::sqrt(arma::accu(arma::abs(u) % arma::abs(u)));
    u /= norm;
}

void Sim::init_potential(int number_of_slits) {
    // Read in barrier parameters from file
    std::ifstream infile("Main_Files/Include/init_potential.txt");
    if (!infile) {
        std::cerr << "Error opening potential file!" << std::endl;
        exit(1);
    }
    
    double x_wall, wall_thickness;
    double y_centre, slit_aperture, separation;
    
    // Read parameters in "key = value" format
    std::string key, equals;
    infile >> key >> equals >> x_wall;
    infile >> key >> equals >> wall_thickness;
    infile >> key >> equals >> y_centre;
    infile >> key >> equals >> slit_aperture;
    infile >> key >> equals >> separation;
    infile.close();

    // Derive wall geometry
    double wall_x_min = x_wall - wall_thickness/2.0;
    double wall_x_max = x_wall + wall_thickness/2.0;

    // Generate slit positions based on number_of_slits
    std::vector<std::pair<double, double>> slits;
    
    if (number_of_slits == 1) {
        // Single slit centered at y_centre
        double slit_y_min = y_centre - slit_aperture/2.0;
        double slit_y_max = y_centre + slit_aperture/2.0;
        slits.push_back({slit_y_min, slit_y_max});
    }
    else if (number_of_slits == 2) {
        // Two slits symmetrically placed around y_centre
        double mid_y_min = y_centre - separation/2.0;
        double mid_y_max = y_centre + separation/2.0;
        
        double lower_slit_y_min = mid_y_min - slit_aperture;
        double lower_slit_y_max = mid_y_min;
        
        double upper_slit_y_min = mid_y_max;
        double upper_slit_y_max = mid_y_max + slit_aperture;
        
        slits.push_back({lower_slit_y_min, lower_slit_y_max});
        slits.push_back({upper_slit_y_min, upper_slit_y_max});
    }
    else if (number_of_slits == 3) {
        // Three slits: one centered, two symmetrically above and below
        // Center slit
        double center_slit_y_min = y_centre - slit_aperture/2.0;
        double center_slit_y_max = y_centre + slit_aperture/2.0;
        slits.push_back({center_slit_y_min, center_slit_y_max});
        
        // Lower and upper slits at distance (separation + slit_aperture) from center
        double offset = separation + slit_aperture;
        
        double lower_slit_y_min = y_centre - offset - slit_aperture/2.0;
        double lower_slit_y_max = y_centre - offset + slit_aperture/2.0;
        slits.push_back({lower_slit_y_min, lower_slit_y_max});
        
        double upper_slit_y_min = y_centre + offset - slit_aperture/2.0;
        double upper_slit_y_max = y_centre + offset + slit_aperture/2.0;
        slits.push_back({upper_slit_y_min, upper_slit_y_max});
    }
    
    // Loop over all M grid points (0 to M-1)
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < M; j++) {
            // Check if the point is inside the barrier region
            bool in_wall_x = (x(i) >= wall_x_min) && (x(i) <= wall_x_max);

            // Check if point is in any slit
            bool in_any_slit = false;
            for (const auto& slit : slits) {
                if (y(j) > slit.first && y(j) < slit.second) {
                    in_any_slit = true;
                    break;
                }
            }
            
            // Set potential using class member params.v0
            if (in_wall_x && !in_any_slit) {
                V(i, j) = params.v0; // Inside the barrier
            } else {
                V(i, j) = 0.0; // Outside the barrier
            }
        }
    }
}

// Run simulation function
void Sim::run_simulation(std::string simulation_nr) {
    int dim_inr = (M-2) * (M-2); // Number of interior points
    arma::cx_vec u_vec(dim_inr);
    arma::cx_vec b_vec(dim_inr);
    
    // Convert initial state u (matrix) to vector for interior points only
    for (int i = 1; i < M-1; i++) {
        for (int j = 1; j < M-1; j++) {
            int k = index(i, j);
            u_vec(k) = u(i, j);
        }
    }
    
    // Number of time steps
    int num_steps = static_cast<int>(T / dt);
    
    // Generate output filename with number of slits
    std::string output_file = "Results/evolution_" + simulation_nr + "_" + std::to_string(num_slits) + "slits.bin";
    std::string param_file = "Results/parameters_" + simulation_nr + "_" + std::to_string(num_slits) + "slits.bin";
    
    // Open binary file for writing all timesteps
    std::ofstream outfile(output_file, std::ios::binary);
    if (!outfile) {
        std::cerr << "Error: Could not open output file!" << std::endl;
        exit(1);
    }
    
    // Write initial state to binary file
    outfile.write(reinterpret_cast<const char*>(u.memptr()), u.n_elem * sizeof(std::complex<double>));
    
    // Create time vector
    arma::vec times(num_steps + 1);
    times(0) = 0.0;
    
    // Save parameters as a vector for Python analysis
    arma::vec param_vec = {static_cast<double>(M), h, dt, T, 
                           params.xc, params.yc, params.sigma_x, 
                           params.sigma_y, params.px, params.py, params.v0};
    param_vec.save(param_file);
    
    std::cout << "Starting simulation with " << num_steps << " time steps..." << std::endl;
    std::cout << "Output will be saved to " << output_file << std::endl;
    
    // Time evolution loop
    for (int n = 0; n < num_steps; n++) {
        // Perform matrix multiplication: b = B * u
        b_vec = B * u_vec;
        
        // Solve: A * u_next = b
        u_vec = arma::spsolve(A, b_vec, "superlu");
        
        // Progress bar - update every 1% or at least every step if num_steps < 100
        int update_interval = std::max(1, num_steps / 100);
        if ((n + 1) % update_interval == 0 || n == 0 || n == num_steps - 1) {
            double progress = 100.0 * (n + 1) / num_steps;
            int barWidth = 50;
            int pos = static_cast<int>(barWidth * progress / 100.0);

            std::cout << "\r[";
            for (int i = 0; i < barWidth; ++i) {
                if (i < pos) std::cout << "=";
                else if (i == pos) std::cout << ">";
                else std::cout << " ";
            }
            std::cout << "] " << std::fixed << std::setprecision(1)
                      << progress << " %" << std::flush;
        }

        // Convert vector back to matrix
        u_next.zeros();
        for (int i = 1; i < M-1; i++) {
            for (int j = 1; j < M-1; j++) {
                int k = index(i, j);
                u_next(i, j) = u_vec(k);
            }
        }
        
        // Write matrix to binary file (appended sequentially)
        outfile.write(reinterpret_cast<const char*>(u_next.memptr()), u_next.n_elem * sizeof(std::complex<double>));
        
        double current_time = (n + 1) * dt;
        times(n + 1) = current_time;
    }
    
    outfile.close();
    std::cout << std::endl; // New line after progress bar
    
    // Save time vector to binary file
    times.save("Results/times_" + simulation_nr + ".bin");
    
    // Store final state in u
    u.zeros();
    for (int i = 1; i < M-1; i++) {
        for (int j = 1; j < M-1; j++) {
            int k = index(i, j);
            u(i, j) = u_vec(k);
        }
    }
    
    std::cout << "Simulation complete!" << std::endl;
}