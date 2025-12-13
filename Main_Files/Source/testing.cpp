#include "sim.h"
#include <vector>
#include <string>

void print_sp_matrix_structure(const arma::sp_cx_mat& A)
{
    using namespace std;
    using namespace arma;

    // Declare a C-style 2D array of strings.
    string S[A.n_rows][A.n_cols];  

    // Initialise all the strings to " ".
    for (int i =0; i < A.n_rows; i++)
    {
        for (int j = 0; j < A.n_cols; j++)
        {
            S[i][j] = " ";
        }
    }

    // Next, we want to set the string to a dot at each non-zero element.
    // To do this we use the special loop iterator from the sp_cx_mat class
    // to help us loop over only the non-zero matrix elements.
    sp_cx_mat::const_iterator it     = A.begin();
    sp_cx_mat::const_iterator it_end = A.end();

    int nnz = 0;
    for(it; it != it_end; ++it)
    {
        S[it.row()][it.col()] = "•";
        nnz++;
    }

    // Finally, print the matrix to screen.
    cout << endl;
    for (int i =0; i < A.n_rows; i++)
    {
        cout << "| ";
        for (int j = 0; j < A.n_cols; j++)
        {
            cout << S[i][j] << " ";
        }
        cout <<  "|\n";
    }

    cout << endl;
    cout << "matrix size: " << A.n_rows << "x" << A.n_cols << endl;
    cout << "non-zero elements: " << nnz << endl ;
    cout << endl;
}

int main(){
    int M = 6;
    Sim model(M, 10);
    arma::cx_vec a = arma::conv_to<arma::cx_vec>::from(arma::regspace(1, (M-2)*(M-2)));
    arma::cx_vec b = a;
    auto AB = model.gen_AB(4.0,a,b);
    auto A = AB.first;
    auto B = AB.second;
    print_sp_matrix_structure(A);
    print_sp_matrix_structure(B);
}


//g++-12 source/sim.cpp -o testing.bin -Iinclude Source/testing.cpp -I/opt/homebrew/include -L/opt/homebrew/lib -std=c++20 -larmadillo