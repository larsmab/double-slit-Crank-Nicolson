import numpy as np
import matplotlib.pyplot as plt
import os
import sys
# Add Source directory to path
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Source'))
from ReadFromBinary import read_from_binary
import sys

def plot_prob_derivation(evolution_file, param_file, title, save):

    params, psi = read_from_binary(param_file, evolution_file) # Read from binary file
    dt = params[2]
    T = params[3]
    num_steps = int(T / dt)


    times = np.linspace(0, T, num_steps + 1)

    # Compute total probability at each time
    P = np.sum(np.abs(psi)**2, axis = (1,2))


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
    ax.plot(times*1e3, deviation)
    ax.set_xlabel(r"Time $10^{-3}$", fontsize = 12)
    ax.set_ylabel("$|P(t)-1|$", fontsize = 12)
    if title:
        ax.set_title(title)
    if save:
        pdf_name = save
        plt.savefig(f"{pdf_name}")
    plt.show()

# Example usage
# Add command line argument for file names
evolution_file_path = sys.argv[1]
param_file_path = sys.argv[2]

if len(sys.argv) != 3:
    print("Usage: python Prob_detector.py <evolution_file> <param_file>")
    sys.exit(1)

plot_prob_derivation(evolution_file_path, param_file_path, title = None, save = "Results/Deviation.pdf" )
