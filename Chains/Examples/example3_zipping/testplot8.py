# -*- coding: utf-8 -*-
"""
Created on Thu Dec 14 16:35:40 2023

@author: moosavia

Testing the Fig 8 in 
"Moosavian, H. and Tang, T., 2023. Statistical mechanics of coil–rod structure
in biopolymer gels. Journal of the Mechanics and Physics of Solids, 175, p.105272."
"""
import os
import numpy as np
import matplotlib.pyplot as plt

# Get the current script's directory
script_dir = os.path.dirname(os.path.realpath(__file__))
# Adjust the parent directory to import from
parent_dir = os.path.abspath(os.path.join(script_dir, '..', '..'))
# Add the adjusted parent directory to the Python path
os.sys.path.insert(0, parent_dir)

style_path = os.path.join(parent_dir, "science.mplstyle")


from Resources import ChainForce as Force

def save_figure(filename):
    """Save the figure in the script's directory with a custom filename."""
    filepath = os.path.join(script_dir, f"{filename}.jpg")
    plt.savefig(filepath, dpi=300)
    plt.close()
    
N = 20

alpha = 0.8
nmin = 5
nmax = 19
epsilonB = 5
nrange = 20
params_on = {'zipping': 'on', 'n_min': nmin, 'n_max': nmax, 'alpha': alpha, 'epsilonB': epsilonB, 'N': N,
             'nrange': nrange}

            
# Generate rb values
rb_values = np.arange(0, 20, 0.01)

# Calculate force for each rb value
Chain_data = [Force('coilrod', rb, **params_on) for rb in rb_values]

force_values, n_values,  w_values = zip(*Chain_data)

# n = 5
# zeta = (N -n) * alpha
# force_values = [Force(rb, 'coilrod', **params_off) for rb in rb_values]
# Plot the force values
plt.style.use(style_path)
plt.plot(np.array(rb_values), np.array(force_values))
plt.title('Force vs. rb for coilrod chain model (zipping off)')
plt.xlabel('$r/b$')
plt.ylabel('$fb/k_BT$')
plt.grid(True)
plt.xlim([0, 20])  
plt.ylim([-20, 90])  
# plt.xticks(np.arange(0, 20, 1))
save_figure("force_vs_rb")


plt.plot(np.array(rb_values), np.array(n_values))
plt.title('Force vs. rb for coilrod chain model (zipping off)')
plt.xlabel('$r/ab$')
plt.ylabel('$n$')
plt.grid(True)
plt.xlim([0, 20])  
save_figure("n_values_vs_rb")

