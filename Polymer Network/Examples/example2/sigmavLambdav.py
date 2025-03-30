# -*- coding: utf-8 -*-
"""
Volumetric Cauchy stress vs. volumetric stretch
===================================================

This code calculates and plots the normalized Cauchy stress (sigma_v/G)
, G being the shear modulus, against the volumetric stretch (lambda_v) for the
eight-chain network model and various values of n, the number of Kuhn segments 
in the coil and fixed N, the number of Kuhn length of the unwound coil. 

Parameters:
- xi: Value associated with the contribution of volume element (must be 1).
- alpha: The ratio of one segment in the length of one segment in the rod-part 
         to its true length of that segment.
- B: The bulk modulus of the entropic part.
Created on Mon Feb 12 18:31:55 2024

@Author: Hashem Moosavian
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
plt.style.use(style_path)

from Resources import Initials_SF8 as Initials2
from Resources import ChainForce as Force
from Resources import Sigma8


# Physical data for network structure
chainmodel = 'coilrod'
N = 150 
alpha = 0.05
G = 1   # Shear modulus
eta = 1
# Incremental setup
d_lambda = 1e-2 # The stretch rate
ld_min = 1
ld_max = 1.6
x = np.arange(ld_min, ld_max + d_lambda, d_lambda)

n = 10
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
rb0_10 = Initials2(n, alpha, N, 'coilrod')
Str10 = np.array([Sigma8(x0, x0, x0, chainmodel, rb0_10, G, eta, **params)[0] for x0 in x])

n = 15
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
rb0_15 = Initials2(n, alpha, N, 'coilrod')
Str15 = np.array([Sigma8(x0, x0, x0, chainmodel, rb0_15, G, eta, **params)[0] for x0 in x])
n = 30
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
rb0_30 = Initials2(n, alpha, N, 'coilrod')
Str30 = np.array([Sigma8(x0, x0, x0, chainmodel, rb0_30, G, eta, **params)[0] for x0 in x])

n = 50
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
rb0_50 = Initials2(n, alpha, N, 'coilrod')
Str50 = np.array([Sigma8(x0, x0, x0, chainmodel, rb0_50, G, eta, **params)[0] for x0 in x])

########################################################

plt.figure()
plt.plot( x, Str10, x, Str15, x, Str30, x, Str50)
plt.ylim(-0.6, 0.6)
plt.xlim(ld_min, ld_max)
plt.xlabel('$\lambda_v$')
plt.ylabel('$\sigma_{v}/G$')
plt.grid(True)
plt.show()
