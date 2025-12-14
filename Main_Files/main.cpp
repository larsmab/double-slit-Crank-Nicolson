#include <armadillo>
#include <iostream>
#include <fstream>
#include "Include/sim.h"

// Main
int main(int argc, char** argv) {
    // Check for parameter file and number of slits arguments
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <parameter_file> <number_of_slits>" << std::endl;
        return 1;
    }
    
    std::string param_file = argv[1];
    int num_slits = std::stoi(argv[2]);
    
    // Validate number of slits
    if (num_slits < 1 || num_slits > 3) {
        std::cerr << "Error: number_of_slits must be 1, 2, or 3" << std::endl;
        return 1;
    }
    
    // Initialize simulation with parameters from file and number of slits
    Sim simulation(param_file, num_slits);
    
    // Run the simulation
    simulation.run_simulation("8"); // Rename to whatever name you want appended to output files
    
    return 0;
}