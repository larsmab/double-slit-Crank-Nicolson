import numpy as np
import sys
import os
# Add Source directory to path
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'Source'))
from ReadFromBinary import read_from_binary
import matplotlib.pyplot as plt
import os
import sys

def plot_prob_detector(evolution_file, param_file, x_pos, t, title=None, save=False):
    """
    Pllot detection probability at a specific x position and time.

    Parameters: 
    - evolution_file: path to evolution.bin file
    - param_file: path to parameters.bin file
    - x_pos: x position of the detector
    - t: time at which to evaluate the probability
    - title: optional title for the figure
    - save: whether to save the figure as PDF
    """

    params, evolution = read_from_binary(evolution_file, param_file) # Read from binary file

    M = int(params[0])
    h = params[1]
    dt = params[2]

    # Determine the x index for the detector position
    x_index = int(x_pos / h)
    t_index = int(t / dt)

    # Extract the wavefunction at time t_index and x position x_index
    # evolution is (time, y, x) due to column-major storage
    psi_at_detector = evolution[t_index, :, x_index]

    # Calculate probability density at the detector position
    prob_density = np.abs(psi_at_detector)**2
    
    # Normalize to get conditional probability p(y|x=0.8)
    prob_density /= np.sum(prob_density)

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

    # Plot the probability density at the chosen time t and x position
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT*0.8))
    
    y_coords = np.linspace(0, 1, M)
    ax.plot(y_coords, prob_density, linewidth=2)
    ax.set_xlabel('y', fontsize=12)
    ax.set_ylabel('p(y | x={:.2f})'.format(x_pos), fontsize=12)

    
    if title:
        ax.set_title(f'{title} - x = {x_pos:.2f}, t = {t:.3f}', fontsize=12)
    else:
        ax.set_title(f'Probability at x = {x_pos:.2f}, t = {t:.3f}', fontsize=12)
    
    plt.tight_layout()
    
    if save:
        base = os.path.splitext(os.path.basename(evolution_file))[0]
        pdf_name = f"Results/{base}_prob_at_detector_x={x_pos}_t={t:.3f}.pdf"
        plt.savefig(pdf_name)
        print(f"Saved figure to {pdf_name}")
    
    plt.show()

    return prob_density, t

# Add command line argument for file names
evolution_file_path = sys.argv[1]
param_file_path = sys.argv[2]
x_pos = sys.argv[3]  # e.g., 0.8
t = sys.argv[4] # e.g., 0.002

if len(sys.argv) != 5:
    print("Usage: python Prob_detector.py <evolution_file> <param_file> <x_pos> <t>")
    sys.exit(1)

prob_density, time = plot_prob_detector(evolution_file_path, param_file_path, x_pos=float(x_pos), t=float(t), title=None, save=True)