# -*- coding: utf-8 -*-
"""
Created on Thu Dec 14 16:35:40 2023

@author: Hashem Moosavian

Testing the Fig 5 in 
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



def save_figure():
    """Save the figure in the current subfolder with the same name as the script."""
    figure_name = os.path.splitext(os.path.basename(__file__))[0]  # Get the script's name without the extension
    plt.savefig(os.path.join(script_dir, f'{figure_name}.jpg'))


zeta = 5

params_off0 = {'zipping': 'off', 'zeta': zeta, 'n': 5}
params_off1 = {'zipping': 'off', 'zeta': zeta, 'n': 10}
params_off2 = {'zipping': 'off', 'zeta': zeta, 'n': 25}
            
# Generate rb values
rb_values = np.arange(0, 22, 0.1)
ra_values = rb_values/zeta
# Calculate force for each rb value
force_values = np.array([Force('coilrod', rb, **params_off0)[0] for rb in rb_values])
forceA_values0 = force_values * zeta
force_values = np.array([Force('coilrod', rb, **params_off1)[0] for rb in rb_values])
forceA_values1 = force_values * zeta
force_values = np.array([Force('coilrod', rb, **params_off2)[0] for rb in rb_values])
forceA_values2 = force_values * zeta
# Plot the force values
plt.style.use(style_path)
plt.plot(np.array(ra_values), np.array(forceA_values0),np.array(ra_values), np.array(forceA_values1),np.array(ra_values), np.array(forceA_values2))
plt.title('Force vs. rb for coilrod chain model (zipping off)')
plt.xlabel('$r/a$')
plt.ylabel('$fa/k_BT$')
plt.grid(True)
# Set the x-axis and y-axis ranges
plt.xlim([0, 5])  # Adjust as needed
plt.ylim([-15, 30])  # Adjust as needed
plt.xticks(np.arange(0, 5, 0.5))

# Save the figure
save_figure()
plt.show()

