#include <armadillo>
#include <iostream>
#include <fstream>
#include "Include/sim.h"

// Main
int main(int argc, char** argv) {
    // Check for parameter file argument
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <parameter_file>" << std::endl;
        return 1;
    }
    
    std::string param_file = argv[1];
    
    // Initialize simulation with parameters from file
    Sim simulation(param_file);
    
    // Run the simulation with output every 100 time steps
    simulation.run_simulation("TEST"); // Rename to whatever name you want appended to output files
    
    return 0;
}