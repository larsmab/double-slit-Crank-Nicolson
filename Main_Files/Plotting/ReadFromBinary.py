import numpy as np

# Example of reading binary files produced by the C++ simulation

# Read parameters saved by Armadillo
# Armadillo binary format has ASCII header followed by binary data
with open('../../Results/parameters.bin', 'rb') as f:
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
evolution = np.memmap('../../Results/evolution.bin', 
                      dtype=np.complex128, 
                      mode='r', 
                      shape=(num_steps + 1, M, M))

# Access specific timestep, e.g., timestep 100:
u_100 = evolution[100]
print(f"\nTimestep 100 shape: {u_100.shape}")
print(f"Probability (should be ~1): {np.sum(np.abs(u_100)**2) * h * h}")