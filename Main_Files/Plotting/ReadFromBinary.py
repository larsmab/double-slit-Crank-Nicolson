import numpy as np

# Read parameters saved by Armadillo
# Armadillo binary format has ASCII header followed by binary data
def read_from_binary(param_file, evolution_file):
    with open(param_file, 'rb') as f:
        # Read header line
        header_line = f.readline().decode('ascii').strip()
        # Read dimensions line
        dims_line = f.readline().decode('ascii').strip()
        n_rows, n_cols = map(int, dims_line.split())
        # Read binary data
        params = np.fromfile(f, dtype=np.float64, count=n_rows * n_cols)

    M = int(params[0])
    h = params[1]
    dt = params[2]
    T = params[3]
    num_steps = int(T / dt)

    print(f"Grid size: {M}x{M}")
    print(f"Time steps: {num_steps + 1}")
    print(f"dt: {dt}, T: {T}")

    # Read evolution.bin
    # Note: Armadillo stores matrices in column-major order (Fortran-style)
    # When we reshape in NumPy (row-major/C-style), dimensions get swapped
    # So we need to transpose to get correct (time, x, y) order
    evolution = np.memmap(evolution_file, 
                          dtype=np.complex128, 
                          mode='r', 
                          shape=(num_steps + 1, M, M))
    
    # Transpose to convert from (time, y, x) to (time, x, y)
    evolution = np.transpose(evolution, (0, 2, 1))
    
    return params, evolution

# Example usage
params, evolution = read_from_binary("Results/parameters_8.bin", "Results/evolution_8.bin")
