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

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import fsolve, bisect
# Get the current script's directory
script_dir = os.path.dirname(os.path.realpath(__file__))
# Adjust the parent directory to import from
parent_dir = os.path.abspath(os.path.join(script_dir, '..'))
# Add the adjusted parent directory to the Python path
os.sys.path.insert(0, parent_dir)
from Resources import ChainForce as Force
from Resources import Sigma8
from coil_rod_functions import CRLN2



# Physical data for network structure
chainmodel = 'coilrod'
N = 50 
alpha = 0.1 
G = 1   # Shear modulus
xi = 1
n = 5
B =  N
enthalpy_term = 5
eta = None
# Incremental setup
d_lambda = 1e-2 # The stretch rate
ld_min = 1
ld_max = 17
x = np.arange(ld_min, ld_max + d_lambda, d_lambda)
# Calculation of rb0
rb0 = np.zeros(N + 1)
# Iterate for nn from 0 to N
for nn in range(0, N + 1):
    if nn == 0:
        rb0[nn] = N * alpha
    else:
        # Define a function for root finding
        def Func(rb):
            return rb * CRLN2(rb, (N - nn) * alpha, nn)[0] - 3 * xi
        # Determine upper and lower bounds for root finding
        if Func((N - nn) * alpha) < 0:
            lower = (N-nn) * alpha
            upper = (N - nn) * alpha + nn
            sb = 0.5 * (upper + lower) 
            while Func(sb) < 0:
                sb = 0.5* (sb + upper)
            upper = sb    
        else:
            upper = (N-nn) * alpha
            lower = max(0, (N - nn) * alpha - nn)
            sb = 0.5 * (upper + lower) 
            while Func(sb) > 0:
                sb = 0.5* (sb + lower)
            lower = sb 
        
        # Use bisect method for root finding
        sol = bisect(Func, lower, upper)
        rb0[nn] = sol
        # Check for the reliability of the solution
        if abs(Func(sol)) > 0.01 or np.isnan(Func(sol)):
            n_guess = upper
            sol = fsolve(Func, n_guess, xtol=1e-6)[0]
            rb0[nn] = sol
            print('Solution not reliable', N, nn, Func(sol), Func(lower), Func(upper), upper, lower, sol)

lambda_principal = np.array([x,x,x])  
n = 10
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
Str10 = Sigma8(lambda_principal, chainmodel, rb0[n], G, B, enthalpy_term, **params)[0]
n = 15
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
Str15 = Sigma8(lambda_principal, chainmodel, rb0[n], G, B, enthalpy_term, **params)[0]
n = 30
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
Str30 = Sigma8(lambda_principal, chainmodel, rb0[n], G, B, enthalpy_term, **params)[0]
n = 50
params = {'zipping': 'off', 'zeta': (N - n) * alpha, 'n': n}
Str50 = Sigma8(lambda_principal, chainmodel, rb0[n], G, B, enthalpy_term, **params)[0]

########################################################
# Stack the data horizontally, including Str5 and Str15 as they are
data = np.column_stack((x, *Str10, *Str15, *Str30, *Str50))  # Unpack the arrays
# Save as a CSV file
np.savetxt('data2.csv', data, delimiter=',')
# plt.style.use('my_custom_style.mplstyle')
plt.figure()
plt.plot( x, Str10, x, Str15, x, Str30, x, Str50)
# plt.ylim(0, 50)
plt.xlim(ld_min, ld_max)
plt.xlabel('$\lambda_v$')
plt.ylabel('$S_{v}/G$')
plt.show()