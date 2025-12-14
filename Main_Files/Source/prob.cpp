#include "../Include/sim.h"
#include <vector>
#include <string>

int main(){
    Sim sim("Main_Files/Include/init_params.txt");
    sim.run_simulation("Results/evolution.bin");
    return 0;
}


