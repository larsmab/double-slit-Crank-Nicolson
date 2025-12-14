import numpy as np
import matplotlib.pyplot as plt
import os


def plot_prob_colourmap(evolution_file, param_file, times_to_plot=[0.0, 0.001, 0.002], title=None, save=False):
    """
    Plot probability density colormaps at specified times.
    
    Parameters:
    - evolution_file: path to evolution.bin file
    - param_file: path to parameters.bin file
    - times_to_plot: list of times to plot (default [0.0, 0.001, 0.002])
    - title: optional title for the figure
    - save: whether to save the figure as PDF
    """
    # Read parameters with Armadillo format
    with open(param_file, 'rb') as f:
        header_line = f.readline().decode('ascii').strip()
        dims_line = f.readline().decode('ascii').strip()
        n_rows, n_cols = map(int, dims_line.split())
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
    evolution = np.memmap(evolution_file, 
                          dtype=np.complex128, 
                          mode='r', 
                          shape=(num_steps + 1, M, M))

    # Calculate timestep indices for desired times
    timesteps = [int(t / dt) for t in times_to_plot]
    
    print(f"\nTimestep indices:")
    for t, idx in zip(times_to_plot, timesteps):
        print(f"For t = {t}: timestep index = {idx}")

    # Extract wavefunctions at specified timesteps
    u_list = [evolution[idx] for idx in timesteps]
    
    # Calculate actual times
    actual_times = [idx * dt for idx in timesteps]
    print(f"\nActual times:")
    for idx, t in zip(timesteps, actual_times):
        print(f"Timestep {idx}: t = {t:.6f}")

    # Set matplotlib style to match LaTeX document
    plt.rcParams.update({
        "font.family": "serif", # match LaTeX document
        "font.size": 12, # document font size
        "axes.labelsize": 12,
        "legend.fontsize": 12,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
    })

    COLUMNWIDTH_PT = 246.0 # LaTeX \columnwidth
    INCHES_PER_PT = 1/72.27
    FIG_WIDTH = COLUMNWIDTH_PT * INCHES_PER_PT * 1.75
    FIG_HEIGHT = FIG_WIDTH * 1.0    # Square aspect ratio for single plots
    
    # Plot probability density for each timestep
    for i, (u, t) in enumerate(zip(u_list, actual_times)):
        fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT*0.8))
        
        im = ax.imshow(np.abs(u)**2, extent=[0, 1, 0, 1], origin='lower', cmap='magma', aspect='equal')
        cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, format='%.1e')
        cbar.set_label('Probability Density', rotation=270, labelpad=15)
        ax.set_title(f't = {t:.3f}', fontsize=12)
        ax.set_xlabel('x', fontsize=12)
        ax.set_ylabel('y', fontsize=12)
        
        if title:
            ax.set_title(f'{title} - t = {t:.3f}', fontsize=12)
        
        plt.tight_layout()
        
        if save:
            base = os.path.splitext(os.path.basename(evolution_file))[0]
            pdf_name = f"Results/{base}_prob_t{i}.pdf"
            plt.savefig(pdf_name)
            print(f"Saved figure to {pdf_name}")
        
        plt.show()

    # Plot real part for each timestep
    for i, (u, t) in enumerate(zip(u_list, actual_times)):
        fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT*0.8))
        
        real_data = np.abs(np.real(u))
        real = ax.imshow(real_data, extent=[0, 1, 0, 1], origin='lower', cmap='magma', 
                        aspect='equal')
        cbar = plt.colorbar(real, ax=ax, fraction=0.046, pad=0.04, format='%.1e')
        cbar.set_label('Re(u)', rotation=270, labelpad=15)
        ax.set_title(f't = {t:.3f}', fontsize=12)
        ax.set_xlabel('x', fontsize=12)
        ax.set_ylabel('y', fontsize=12)
        
        if title:
            ax.set_title(f'{title} Real - t = {t:.3f}', fontsize=12)
        
        plt.tight_layout()
        
        if save:
            base = os.path.splitext(os.path.basename(evolution_file))[0]
            pdf_name = f"Results/{base}_real_t{i}.pdf"
            plt.savefig(pdf_name)
            print(f"Saved figure to {pdf_name}")
        
        plt.show()

    # Plot imaginary part for each timestep
    for i, (u, t) in enumerate(zip(u_list, actual_times)):
        fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT*0.8))
        
        imag_data = np.abs(np.imag(u))
        imag = ax.imshow(imag_data, extent=[0, 1, 0, 1], origin='lower', cmap='magma', 
                        aspect='equal')
        cbar = plt.colorbar(imag, ax=ax, fraction=0.046, pad=0.04, format='%.1e')
        cbar.set_label('Im(u)', rotation=270, labelpad=15)
        ax.set_title(f't = {t:.3f}', fontsize=12)
        ax.set_xlabel('x', fontsize=12)
        ax.set_ylabel('y', fontsize=12)
        
        if title:
            ax.set_title(f'{title} Imag - t = {t:.3f}', fontsize=12)
        
        plt.tight_layout()
        
        if save:
            base = os.path.splitext(os.path.basename(evolution_file))[0]
            pdf_name = f"Results/{base}_imag_t{i}.pdf"
            plt.savefig(pdf_name)
            print(f"Saved figure to {pdf_name}")
        
        plt.show()

plot_prob_colourmap('Results/evolution_8.bin', 
                      'Results/parameters_8.bin', 
                      times_to_plot=[0.0, 0.001, 0.002], 
                      title = None, 
                      save=True)