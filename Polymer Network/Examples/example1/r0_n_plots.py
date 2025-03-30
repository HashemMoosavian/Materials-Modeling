# -*- coding: utf-8 -*-
"""
Equilibrium End-to-End Distance vs. Kuhn Segments
===================================================

This code calculates and plots the normalized equilibrium end-to-end distance (r0/b)
, b being the Kuhn length, against the number of Kuhn segments (n) for various 
values of N, the number of Kuhn segments of the unwound coil. 
Additionally, it plots the normalized maximum end-to-end distance (rmax/b) 
vs the normalized equilibrium end-to-end distance (r0/b) for various N.

Parameters:
- xi: Value associated with the contribution of volume element (must be 1).
- alpha: The ratio of one segment in the length of one segment in the rod-part 
         to its true length of that segment.
- Nmin: Minimum N
- Nmax: Maximum N
- Nstep: Step for N increments

Created on: Tue Sep 5 13:41:12 2023
Author: Hashem Moosavian
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm

# Get the current script's directory
script_dir = os.path.dirname(os.path.realpath(__file__))
# Adjust the parent directory to import from
parent_dir = os.path.abspath(os.path.join(script_dir, '..', '..'))
# Add the adjusted parent directory to the Python path
os.sys.path.insert(0, parent_dir)

style_path = os.path.join(parent_dir, "my_custom_style.mplstyle")
plt.style.use(style_path)

from Resources import Initials_Int as Initials2

# Define parameters
alpha = 0.5  # Ratio of one segment length to its true length
Nmin, Nmax, Nstep = 10, 100, 10  # Range and step for N

# Initialize arrays to store rb0vec values for different N
rb0vec_collection, rb0vec_collection2 = [], []
Nvec = np.arange(Nmin, Nmax + 1, Nstep)

# Iterate over different values of N
for N in Nvec:
    rb0vec = np.zeros(N + 1)
    lambda_lock = np.copy(rb0vec)

    for nn in range(0, N + 1):
        rb0vec[nn] = N * alpha if nn == 0 else Initials2(nn, alpha, N, 'coilrod')
        lambda_lock[nn] = ((N - nn) * alpha + nn)
    
    rb0vec_collection.append(rb0vec)
    rb0vec_collection2.append(lambda_lock)

# Define the plot file names
plot_rmax_vs_r0_filename = os.path.join(script_dir,f'rmaxvsr0_Nmin{Nmin}_Nmax{Nmax}_alpha{alpha}.pdf')
plot_r0_vs_n_filename = os.path.join(script_dir,f'r0vsn_Nmin{Nmin}_Nmax{Nmax}_alpha{alpha}.pdf')

# Get the Turbo colormap
cmap = cm.get_cmap('turbo', len(Nvec))
colors = cmap(np.linspace(0, 1, len(Nvec)))

# 🎨 Plot rmax vs. r0
fig, ax = plt.subplots()
for rb0vec, lambda_lock, N, color in zip(rb0vec_collection, rb0vec_collection2, Nvec, colors):
    # Remove the line plot and only keep the scatter plot
    ax.scatter(rb0vec, lambda_lock, s=10, color=color, alpha=0.7)

# Reference line
x_line = np.linspace(0, Nmax, Nstep)
y_line = 1.07 * x_line
ax.plot(x_line, y_line, label='$r_{max}=1.070r_0$', linestyle='--', color='red', linewidth=1.5)

ax.set_ylim(0, Nmax)
ax.set_xlim(0, Nmax * alpha)
ax.set_xlabel(r'$r_0/b$')
ax.set_ylabel(r'$r_{\mathrm{max}}/b$')

# Custom legend with dots only, remove the lines from the legend
from matplotlib.lines import Line2D
custom_legend = [Line2D([0], [0], marker='o', color='w', markerfacecolor=color, markersize=8) 
                 for color in colors]
ax.legend(custom_legend, [f'$N$={N}' for N in Nvec])

# ax.grid(True, linestyle='--', alpha=0.5)
plt.savefig(plot_rmax_vs_r0_filename, format='pdf', bbox_inches='tight')
plt.show()

# 🎨 Plot r0 vs. n
fig, ax = plt.subplots()
for rb0vec, N, color in zip(rb0vec_collection, Nvec, colors):
    # Remove the line plot and only keep the scatter plot
    ax.scatter(range(len(rb0vec)), rb0vec, s=20, edgecolor=color, facecolor = 'none', alpha=1)

x_line = np.linspace(0, Nmax, 100)
y_line = np.sqrt(x_line)
ax.plot(x_line, y_line, linestyle='-.', color='black', linewidth=1.5)

ax.set_ylim(0, Nmax * alpha)
ax.set_xlim(0, Nmax)
ax.set_xlabel(r'$n$')
ax.set_ylabel(r'$r_0/b$')

# Custom legend with dots only, remove the lines from the legend
custom_legend = [Line2D([0], [0], marker='o', color='w', markeredgecolor=color, markerfacecolor = 'none', markersize=8) 
                 for color in colors]
ax.legend(custom_legend, [f'$N$={N}' for N in Nvec])

# ax.grid(True, linestyle='--', alpha=0.5)
plt.savefig(plot_r0_vs_n_filename, format='pdf', bbox_inches='tight')
plt.show()

