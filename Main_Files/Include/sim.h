#ifndef SIM_H
#define SIM_H


#include<armadillo>


class Sim {
public:
    //variables
    int M;
    int T;

    //methods
    Sim(int M, int T); //initialization

    int index(int i, int j); //translates to index in vector
};




#endif