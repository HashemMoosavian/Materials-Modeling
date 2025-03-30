# -*- coding: utf-8 -*-
"""
Created on Sun May 26 21:05:52 2024

@author: moosavia
"""
import numpy as np
from . import BltzmnAvrg
from . import polymer_chain


def ChainForce(method, rb, **params):
    
    zipping = params['zipping']
    
    if zipping == 'on':
        n_min = params['n_min']
        n_max = params['n_max']
        epsilonB = params['epsilonB']
        nrange = params['nrange']
        alpha = params['alpha']
        N = params['N']
        Y = BltzmnAvrg.WightGrand(rb, method, n_min, n_max, alpha, epsilonB, N, nrange)
        if sum(Y[0]) == 0 or rb > N:
            force = np.inf
            W = np.zeros_like(Y[0]) 
        else:
            W = np.array([(x / sum(Y[0]))  for x in Y[0]])

            fn = Y[1]
            # Replace inf with a large number in Y[1]
            fn  = np.where(np.isinf(fn), 1e200, fn ) 
            force = np.sum(fn * W)
        n0 = Y[2]
        if np.isnan(force):
            print("force is Nan: ", "r/b=", rb, "w=", Y[1], "f_n=", Y[0], "n0=", Y[2])

    elif zipping == 'off':
        zeta = params['zeta']
        n = params['n']
        Y = polymer_chain.Chain (rb, n, zeta, method)
        force = Y.force()[0]
        n0 = n
        W = [1]
        
    return force, n0, W
