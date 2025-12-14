import numpy as np
import matplotlib.pyplot as plt

with open('Results/parameters.bin', 'rb') as f:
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
evolution = np.memmap('Results/evolution.bin', 
                      dtype=np.complex128, 
                      mode='r', 
                      shape=(num_steps + 1, M, M))

# Access timesteps 0, 0.001 and 0.002
u_0 = evolution[0]
u_1 = evolution[1]
u_2 = evolution[2]
print(f"\nTimestep 0 shape: {u_0.shape}")

# Plot probability density at timestep 100
plt.subplots(1, 3, 1)
plt.imshow(np.abs(u_0)**2, extent=[0, 1, 0, 1], origin='lower', cmap='viridis')
plt.colorbar(label='Probability Density')
plt.title('Probability Density at T = 0')
plt.xlabel('x')
plt.ylabel('y')
plt.show()

plt.subplots(1, 3, 2)
plt.imshow(np.abs(u_1)**2, extent=[0, 1, 0, 1], origin='lower', cmap='viridis')
plt.colorbar(label='Probability Density')
plt.title('Probability Density at T = 0.001')
plt.xlabel('x')
plt.ylabel('y')
plt.show()

plt.subplots(1, 3, 3)
plt.imshow(np.abs(u_2)**2, extent=[0, 1, 0, 1], origin='lower', cmap='viridis')
plt.colorbar(label='Probability Density')
plt.title('Probability Density at T = 0.002')
plt.xlabel('x')
plt.ylabel('y')
plt.show()