#include <armadillo>
#include <iostream>
#include <fstream>
#include <string>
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
    
    // Extract preset name from parameter file path
    // Input: "Main_Files/Include/init_params_preset8.txt" -> Output: "preset8"
    std::string preset_name = param_file;
    
    // Remove directory path if present
    size_t last_slash = preset_name.find_last_of("/\\");
    if (last_slash != std::string::npos) {
        preset_name = preset_name.substr(last_slash + 1);
    }
    
    // Remove "init_params_" prefix if present
    size_t prefix_pos = preset_name.find("init_params_");
    if (prefix_pos == 0) {
        preset_name = preset_name.substr(12); // length of "init_params_"
    }
    
    // Remove file extension if present
    size_t dot_pos = preset_name.find_last_of(".");
    if (dot_pos != std::string::npos) {
        preset_name = preset_name.substr(0, dot_pos);
    }
    
    // Initialize simulation with parameters from file and number of slits
    Sim simulation(param_file, num_slits);
    
    // Run the simulation with extracted preset name
    simulation.run_simulation(preset_name);
    
    return 0;
}