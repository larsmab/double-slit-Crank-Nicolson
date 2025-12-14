import numpy as np
import matplotlib.pyplot as plt
import os


def plot_prob_derivation(evolution_file, time_file, param_file, title, save):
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

    psi = np.memmap(evolution_file, 
                      dtype=np.complex128, 
                      mode='r', 
                      shape=(num_steps + 1, M, M))
    times = np.linspace(0, T, num_steps + 1)

    # Compute total probability at each time
    P = np.sum(np.abs(psi)**2, axis=(1, 2))

    # Deviation from 1
    deviation = np.abs(P - 1.0)
    #Create plot
    plt.rcParams.update({
            "font.family": "serif",    # match LaTeX document
            "font.size": 12,           # document font size
            "axes.labelsize": 12,
            "legend.fontsize": 12,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
        })

    COLUMNWIDTH_PT = 246.0           # LaTeX \columnwidth
    INCHES_PER_PT = 1/72.27
    FIG_WIDTH = COLUMNWIDTH_PT * INCHES_PER_PT * 1.75
    FIG_HEIGHT = FIG_WIDTH * 1.0    # adjust aspect ratio
    # Plot
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))
    ax.plot(times, deviation, label="|P(t)-1|")
    ax.set_xlabel("Time", fontsize = 12)
    ax.set_ylabel("Deviation", fontsize = 12)
    if title:
        ax.set_title(title)
    if save:
        pdf_name = save
        plt.savefig(f"{pdf_name}")
    ax.legend()
    plt.show()

#plot_prob_derivation("Results/evolution_7.bin","Results/times_7.bin","Results/parameters_7.bin", title = None,save = "test.pdf" )
plot_prob_derivation("Results/evolution_7_2.bin","Results/times_7_2.bin","Results/parameters_7_2.bin", title = None,save = "test2.pdf" )