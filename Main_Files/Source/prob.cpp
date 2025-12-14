#include "../Include/sim.h"
#include <vector>
#include <string>

int main(){
    Sim sim("../Include/init.params.txt");
    sim.run_simulation();
    return 0;
}


