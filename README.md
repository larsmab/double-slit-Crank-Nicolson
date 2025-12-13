# Title
---

## Note to self
To use SuperLU, armadillo must be rebuilt with this enabled.
Run the following commands (Given that armadillo is installed)

```bash
brew install superlu
brew reinstall armadillo --build-from-source
```
SuerLU should now be avaliable, and the code should run with (From Main Files directory)
```bash
g++ main.cpp Source/sim.cpp -o main.bin -O3 -I/opt/homebrew/include -L/opt/homebrew/lib -larmadillo -lsuperlu
./main.bin Include/init_params.txt
```

## Description

Description of project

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
- OpenMP-enabled C++ compiler (We used GNU)

## Installation

1. Clone the repository:
   ```bash
   git clone [LINK_TO_REPOSITORY]
   ```

2. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```

3. Run the project (see [workflow](#workflow)):
   
   Running `.py` files:
   ```bash
   
   ```

   Running `.cpp` files:
   
   Compiling:
   ```bash

   ```
   Running:
   ```bash

   ```


## Folder Structure

### `Main_Files/`
- **Purpose:** Contains folders `/include`, `/plotting` and `/source`, in addition to a `main.cpp` file which is used to run all experiments.
- **You can add:** Another file containing a main function for running other experiments.
- **Avoid:** Removing the main.cpp from this folder and the three folders, as they are necessary for generating results.

---

### `Main_Files/include`
- **Purpose:** Contains the header files `Ising.h` and `functions.h` used in the simulations. 
- **You can add:** New `.h` files for new classes and extended functionality.
- **Avoid:** Removing files from this folder, as they are necessary for running the other files.

---

### `Main_Files/Plotting/`
- **Purpose:** Contains all `.py` files that are used for plotting results in the file `main.cpp`.
- **You can add:** New `.py` with new plotting functions to create other plots.
- **Avoid:** Deleting files without knowing you no longer need the plots they generate.
---
### `Main_Files/Source/`
- **Purpose:** Folder including the main source files, `Ising.cpp`, implementing all  methods for the Ising model and `functions.cpp` containing supporting function imp implementations.
- **You can add:** New methods in `Ising.cpp` or additional helper functions in `functions.cpp`.
- **Avoid:** Deleting any files as they are essential for generating results.
---
### `Results`
- **Purpose:** Folder including output plots and `.csv` results for longer simulations.
- **You can add:** New results from new files you generate.
- **Avoid:** Deleting files without knowing you no longer need the results.
---
### `README.md`
- **Purpose:** This file provides project context and documentation.
- **You can add:** Setup instructions, usage examples, or contribution guidelines.
- **Avoid:** Leaving it outdated when major changes are made.
---

### `GeniusTitle.pdf`
- **Purpose:** The written report based on this repository
- **You can:** Read it for a detailed explanation of the implementation and findings
- **Avoid:** Using the contents of this file without citing it properly
---

## Description of Crucial Files
### Files in `source/`


### Files in `Main_files/`
- `main.cpp`- Main file that runs code from other files and generates results. 
  
### Files in `Plotting/`

## Workflow

## Authors
Yang Liu, Lars-Martin Brubæk Gihle & William Schjerve Moe
