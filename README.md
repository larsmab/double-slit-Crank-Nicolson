# Simulating the Double-Slit Experiment With the Crank-Nicolson Method
---

## Description

In this project we solve the time-dependent Schrödinger equation, using the Crank-Nicolson method, to simulate the double-slit experiment. We especially analyse the probability density, detection probability (interference pattern), and the deviation in total probability from 1.

Here you will find instructions on how to clone, install and run neccessary files, a structured overview of the folders and files used, as well as in-depth descriptions on some of the specific elements. 


## Table of Contents
- [Project prerequisites](#project-prerequisites)
- [Installation](#installation)
- [Folder Structure](#folder-structure)
- [Description of Crucial Files](#description-of-crucial-files)
- [Workflow](#workflow)

## Project Prerequisites
Before installation, make sure you have:
- Python 3.10 or higher
- pip 22+
- Git
- Armadillo library
- SuperLU

### SuperLU
To use SuperLU, Armadillo must be rebuilt with this enabled (if not enabled already).
To do so, one can run the following commands (given that Armadillo is installed).

```bash
brew install superlu
brew reinstall armadillo --build-from-source
```
SuerLU should now be avaliable. If you do not want to use SuperLU, you are free to change the solver in `Main_Files/Source/sim.cpp` in the function `run_simulation`.

## Installation

1. Clone the repository:
   ```bash
   git clone https://github.uio.no/willism/Simulating-the-Double-Slit-Experiment-With-the-Crank-Nicolson-Method.git
   ```

2. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```

3. Run the project (see [workflow](#workflow)):
   All files should be run from the project folder.

   Running `.py` files:
   ```bash
   python Main_Files/Plotting/
   ```

   Running `.cpp` files:
   
   Compiling:
   ```bash
   g++ Main_Files/main.cpp Main_Files/Source/sim.cpp -o main.bin -O3 -I/opt/homebrew/include -L/opt/homebrew/lib -larmadillo -lsuperlu
   ```
   Running:
   ```bash
   ./main.bin Main_files/Include/[Initial parameter file] [Number of slits]
   ```


## Folder Structure

### `Main_Files/`
- **Purpose:** Contains folders `/Include`, `/Plotting` and `/Source`, in addition to a `main.cpp` file which is used to generate result files.
- **You can add:** Another file containing a main function for running other experiments.
- **Avoid:** Removing the main.cpp from this folder and the three folders, as they are necessary for generating results.

---

### `Main_Files/Include/`
- **Purpose:** Contains the header file `sim.h` used in `sim.cpp`, as well as `.txt` files for parsing initial parameters. 
- **You can add:** New `.h` files for new classes and extended functionality, or add new/modify parameter files.
- **Avoid:** Removing files from this folder, as they are necessary for running other files.

---

### `Main_Files/Plotting/`
- **Purpose:** Contains all `.py` files that are used for plotting results from the file `main.cpp`.
- **You can add:** New `.py` with new plotting functions to create other plots.
- **Avoid:** Deleting files without knowing you no longer need the plots they generate.
---
### `Main_Files/Source/`
- **Purpose:** Folder including the main source file `sim.cpp`, implementing all methods to simulate the Double Slit Experiment.
- **You can add:** New methods in `Isim.cpp` or other source files with helper functions.
- **Avoid:** Deleting any files as they are essential for generating results.
---
### `Results`
- **Purpose:** Folder including output figures in form of `.pdf` files. `.bin` files from `main.cpp` are also saved here.
- **You can add:** New results from new files you generate.
- **Avoid:** Deleting files without knowing you no longer need the results.
---
### `README.md`
- **Purpose:** This file provides project context and documentation.
- **You can add:** Setup instructions, usage examples, or contribution guidelines.
- **Avoid:** Leaving it outdated when major changes are made.
---

### `Simulating_the_Double_Slit_Experiment_With_the_Crank-Nicolson_Method.pdf`
- **Purpose:** The written report based on this repository
- **You can:** Read it for a detailed explanation of the implementation and findings
- **Avoid:** Using the contents of this file without citing it properly
---

## Description of Crucial Files
### Files in `Source/`
- `sim.cpp` - Contains the `Sim` class, implementing all methods necessary to simulate the Double Slit Experiment.
- `Read_From_Binary.py` - Contains a helper function to read the binary files, returns the evolution and parameters.

### Files in `Main_files/`
- `main.cpp`- Main file that implements the `Sim` class. This file can be compiled with
```bash
g++ Main_Files/main.cpp Main_Files/Source/sim.cpp -o main.bin -O3 -I/opt/homebrew/include -L/opt/homebrew/lib -larmadillo -lsuperlu
```
and then run with
```bash
./main.bin Main_files/Include/[Initial parameter file] [Number of slits]
```
  
### Files in `Plotting/`
- `Prob_colourmap.py` - Plots a colourmap of the probability density, real, and imaginary parts of the wave function for specified time steps. This file takes the file path to two output files generated by the `main.cpp` file as command line arguments. Use the following command to run this file:
```bash
python Main_files/Plotting/Prob_colourmap.py Results/[Evolution file] Results/[Parameter file]
```
- `Prob_detector.py` - Plots the detection probability at a certain $x$-value for a certain time step. This file takes the file path to two output files generated by the `main.cpp` file, as well as two parameters, as command line arguments. The two parameters are the $x$-value where the detector is placed, and the time at which the measurement should be made. Use the following command to run this file:
```bash
python Main_files/Plotting/Prob_detector.py Results/[Evolution file] Results/[Parameter file] [x-value] [time]
```
- `Prob_deviation.py`- Plots the deviation in the total probability from 1, over the full simulated time. This file takes the file path to two output files generated by the `main.cpp` file as command line arguments. Use the following command to run this file:
```bash
python Main_files/Plotting/Prob_deviation.py Results/[Evolution file] Results/[Parameter file]
```


## Workflow
All files should be run from the Project folder (outermost)
1. Choose a parameter file from `Main_Files/Source` and a number of slits (1-3), then run the main file with these as command line arguments (see [installation](#installation)).
2. Run the Python file `Prob_colourmap.py` to see how the wave function evolves in time.
3. Run the Python file `Prob_detector.py` to see the interference pattern for a detector placed at a chosen $x$-value at a specific time.
4. Run the Python file `Prob_deviation.py` to see how the deviation in the total probability evolves in time.

5. Add your own initial parameters file to `Main_Files/Include/`, and use this to do experiments.
6. Play around with the number of different slits (1-3) and different initialisations to the potential and barriers, and see how the wave function responds to these new changes.


## Authors
Yang Liu, Lars-Martin Brubæk Gihle & William Schjerve Moe
