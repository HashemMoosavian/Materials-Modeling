# -*- coding: utf-8 -*-
"""
Created on Thu Dec 14 14:06:39 2024

@author: Hashem Moosavian

This function calculates the initial end-to-end distance of the coil-rod structures.
"""


# Import necessary libraries
import numpy as np
from .polymer_chain import Chain
from scipy.optimize import fsolve, bisect
from scipy.integrate import quad
from .chainForce import ChainForce as Force

def Initials_SF8(nn, alpha, N, method, eta = 0):
    """
    Calculate the initial end-to-end distance of the coil-rod structure in the stress-free state of eight-chain network model.
    
    Parameters:
    - nn (integer): The number of Kuhn segments in the coil
    - N : maximum allowable numberin the summation.
    - alpha : ratio of the unassociated segment to the trapped one.
    - method (str):
        - 'coilrod': Evaluates coil-rod structure with a fixed rod. Refer to coil-rod functions, CRLN2.
        - 'coilrodzip': Evaluates coil-rod structure with zipping. Refer to coil-rod functions, ForceZip.
    - eta (float): The swelling parameter which is zero for no swelling state.
    For more information, please refer to Eq. (18) in 
    "Moosavian, H. and Tang, T., 2024. A multiscale mechanics model for disordered biopolymer gels containing junction zones with variable length. 
    Journal of the Mechanics and Physics of Solids, 192, p.105792.."
    
    
    Returns:
    - rb0 (float): The end-to-end distance of the chains in the stress-free state.
    """
    params_off = {'zipping': 'off', 'zeta': (N-nn) * alpha, 'n': nn}
    if nn == 0:
        rb0 = N * alpha
    else:
        # Define a function for root finding
        def Func(rb):   
            return rb * Force(method, rb, **params_off)[0]  - 3 * (1 + eta)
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
        rb0 = sol
        
        # Check for the reliability of the solution
        if abs(Func(sol)) > 0.01 or np.isnan(Func(sol)):
            r0_guess = upper
            sol = fsolve(Func, r0_guess, xtol=1e-6)[0]
            rb0 = sol
            print('Solution not reliable', N, nn, Func(sol), Func(lower), Func(upper), upper, lower, sol)
            
            
            
            
        return rb0
    



def Initials_Int(n, alpha, N, method):
    """
    Calculate the initial end-to-end distance of the coil-rod structure based on root-mean square average .
    
    Parameters:
    - nn (integer): The number of Kuhn segments in the coil
    - N : maximum allowable numberin the summation.
    - alpha : ratio of the unassociated segment to the trapped one.
    - method (str):
        - 'coilrod': Evaluates coil-rod structure with a fixed rod. Refer to coil-rod functions, CRLN2.
        - 'coilrodzip': Evaluates coil-rod structure with zipping. Refer to coil-rod functions, ForceZip.
    
    Returns:
    - rb0 (float): The end-to-end distance of the chains in the stress-free state.
    """
    integrand1 = lambda rb: np.exp(Chain(rb, n, (N-n) * alpha, method).logW())*(4*np.pi*rb**2)
    # integrand2 = lambda rb: np.exp(Chain(rb, n, (N-n) * alpha, method).logW())*(4*np.pi*rb**3)
    integrand3 = lambda rb: np.exp(Chain(rb, n, (N-n) * alpha, method).logW())*(4*np.pi*rb**4)
    # integrand4 = lambda rb: np.exp(Chain(rb, n, (N-n) * alpha, method).logW())*(4*np.pi*rb**5)
    A1 , error = quad(integrand1, 0, n + (N-n) * alpha)
    # A2 , error = quad(integrand2, 0, np.inf)
    A3 , error = quad(integrand3, 0, n + (N-n) * alpha)
    # A4 , error = quad(integrand3, 0, np.inf)
    rb0 = np.sqrt(A3 / A1)
    
    return  rb0

