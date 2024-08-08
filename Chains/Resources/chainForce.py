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
        if sum(Y[0]) == 0:
            force = np.inf
            W = Y[0]
        else:
            W = np.array([(x / sum(Y[0]))  for x in Y[0]])
            # Check if all elements of fn are inf
            if np.all(np.isinf(Y[1])):
                force = np.inf
            # Check if at least one element of fn is inf
            else:
                fn = Y[1]
                # Replace inf with a large number in Y[1]
                fn  = np.where(np.isinf(fn), 1e200, fn ) 
                force = np.sum(fn * W)
        n0 = Y[2]
        if np.isnan(force):
            print("force is Nan: ", "r/b=", rb, "w=", Y[1], "f_n=", Y[0])

    elif zipping == 'off':
        zeta = params['zeta']
        n = params['n']
        Y = polymer_chain.Chain (rb, n, zeta, method)
        force = Y.force()[0]
        n0 = n
        W = [1]
        
    return force, n0, W
