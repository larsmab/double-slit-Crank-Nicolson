#include <armadillo>
#include <iostream>
#include "sim.h"


Sim::Sim(int in_M, int in_T)
{
    M = in_M;
    T = in_T;
}

int Sim::index(int i, int j) {
    int k = i + (M-2)*j;
    return k;
}