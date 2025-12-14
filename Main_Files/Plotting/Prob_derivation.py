import numpy as np
import matplotlib.pyplot as plt
import os


def plot_prob_derivation(evolution_file, time_file, param_file, title, save=False):
    params = np.fromfile(param_file)
    M = int(params[0])
    # Load time vector
    times = np.fromfile(time_file)

    # Load wavefunction data
    psi = np.fromfile(evolution_file, dtype=np.complex128)

    num_steps = len(times)
    psi = psi.reshape((num_steps, M, M))

    # Compute total probability at each time
    P = np.sum(np.abs(psi)**2, axis=(1, 2))

    # Deviation from 1
    deviation = abs(P - 1.0)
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
    ax.plot(times, deviation)
    ax.set_xlabel("Time", fontsize = 12)
    ax.set_ylabel("P(t) - 1", fontsize = 12)
    if title:
        ax.set_title(title)
    if save:
        base = os.path.splitext(os.path.basename(file))[0]
        pdf_name = f"../Results/{base}.pdf"
        plt.savefig(f"{pdf_name}")
    ax.legend()
    plt.show()