# -*- coding: utf-8 -*-
"""
Created on Thu Jun 13 11:29:28 2024

@author: moosavia
"""

import numpy as np
from Resources import  ChainForce
import matplotlib.pyplot as plt
import os


n_min = 10
epsilonB = 5  # The normalized energy of releasing one unit
nf = 30
nrange = 15
rb_min = 0
rb_max = 50
dr_lambda = 0.01
method = 'coilrod'
alpha = 0.1
N = 50



rb = np.arange(rb_min, rb_max, dr_lambda)
s = len(rb)
force1 = np.zeros(s)
force2 = np.zeros(s)
force3 = np.zeros(s)

params1 = {'n_min': n_min, 'n_max': nf, 'N': N, 'alpha': alpha, 'nrange': nrange, 'epsilonB': epsilonB, 'zipping':'on'}
params2 = {'n_min': nf, 'n_max': nf, 'N': N, 'alpha': alpha, 'nrange': nrange, 'epsilonB': epsilonB, 'zipping':'on'}
params3 = {'n': n_min, 'zeta': (N-n_min)*alpha, 'zipping':'off'}
params4 = {'n': nf, 'zeta': (N-nf)*alpha, 'zipping':'off'}


for kk in range(s):
    l1 = rb[kk]
    force1[kk] = ChainForce(method, l1, **params1)[0]
    force2[kk] = ChainForce(method, l1, **params2)[0]
    force3[kk] = ChainForce(method, l1, **params3)[0]

plt.style.use(os.path.join(os.path.dirname(__file__), 'science.mplstyle'))
plt.figure()
plt.plot( rb, force1, rb, force2, rb, force3)
plt.ylim(-10, 50)
plt.xlim(0, 30)
plt.xlabel('$r/b$')
plt.ylabel('Normalized force')
plt.show()
