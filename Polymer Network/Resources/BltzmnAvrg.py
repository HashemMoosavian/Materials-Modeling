# -*- coding: utf-8 -*-
"""
Created on Thu May 23 18:59:35 2024

@author: moosavia
"""


import numpy as np
from scipy.optimize import minimize_scalar
from .polymer_chain import Chain




def WightGrand(rb, chainmodel, n_min, n_max, alpha, epsilonB, N, nrange = None):
    """
    Calculation of the weight of each probability W_n(r) for Boltzmann averaging.
    For more information, 
    
    
    Parameters:
    - rb: The normalized end-to-end distance of the chains.
    - n_min : minimum allowable number in the summation.
    - N : maximum allowable numberin the summation.
    - alpha : ratio of the unassociated segment to the trapped one.
    - epsilonB : The energy of liberation of one unit
    - nrange: The range of effective contribution for Boltzmann averaging around (n00)
    being the maximum contributor among all terms. If it is skipped, all range is considered.

    Returns:
    - w: The calculated weight of each chain as a result of given end-to-end distance
        where k_B is the Boltzmann constant, and T is temperature.
    - fn: The normalized force for each number of n
    - n00: the maximum contribution


    If nrange is defined, then the maximum contribution (n00) needs to be determined
    to provide (n00-nrange, n00+nrange)
    """
    def Prob(rb, nn):
        Y = Chain(rb, nn, (N-nn)*alpha, chainmodel)
        return Y.logW()
    
    def Z(nn):
        return -Prob(rb, nn) + nn * epsilonB
    

    
    # def Z(nn):
    #     value = -Prob(rb, nn) + nn * epsilonB

    #     if not np.isfinite(value):  
    #         print(f"Warning: Invalid value at Z({nn}) = {value}, and rb = {rb}")

    #     return value

    # Finding the n with maximum contribution
    result = minimize_scalar(Z, bounds=(n_min, n_max), method='bounded', options={'xatol': 1e-7})
    n0 = np.floor(result.x[0])
    n00 = result.x[0]


    if nrange is not None:
        n_min = max(n0 - nrange, n_min)
        n_max = min(n0 + nrange, n_max, N)
        
    
    state = np.arange(n_min, n_max + 1)
    no_state = len(state)
    

    H = np.zeros(no_state)
    fn = np.zeros(no_state)
    # w = np.zeros(no_state)

    for ss, nn in enumerate(state):  
        zeta = (N-nn) * alpha
        chain = Chain(rb, nn, zeta, chainmodel)
        fn[ss] = chain.force()
        logp_avrg = chain.logW()


        H[ss] = logp_avrg + (n0 - nn) * epsilonB

        # check if fn is inf or H = -inf 
        # fn[np.isinf(fn) & (H == -np.inf)] = 121.0

        # w[ss] = np.exp(H[ss])
        # if np.isnan(w[ss]):
        #     print("H(ss) is also nan", rb, nn, N, n_max, state)
        

    H0 = max(H)


    if H0 == -np.inf:
        w = np.zeros_like(H)
    else:
        w = np.exp(H - H0)    
    # A = np.sum(w)
    
    # if A != 0:
    #     w = w/ A



    return w, fn, n00





