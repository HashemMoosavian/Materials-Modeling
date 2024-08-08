#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Inverse Langevin function Approximation
======================================

This code calculates the inverse Langevine function using different methods.

For more information, refer to:
(Jedynak, Radosław. "Approximation of the inverse Langevin function revisited."
Rheologica Acta 54.1 (2015): 29-39.)

The approximation methods are:
    'Treloar' (Treloar ,1975)
    'KuhnGrun'  (Kuhn and Grün, 1942)
    'Cohen' (Cohen, 1991)


Created on Tue Aug 8 12:09:06 2023
@author: Hashem Moosavian
"""

import numpy as np

def InvLangApp(y, method):
    """
    Calculate the inverse Langevine function approximately.
    
    Parameters:
    - y: The argument of the inverse Langevin function.
    - method: 'Treloar', 'KuhnGrun', or 'Cohen' (chosen approximation method).
    
    Returns:
    - f: The inverse Langevin function value.
    """
    if method == 'Treloar':  
        f = 3 * y / (1 - (3 * y**2 / 5 + 36 * y**4 / 175 + 108 * y**6 / 875))
    elif method == 'KuhnGrun':  
        f = 3 * y + 9 * y**3 / 5 + 297 * y**5 / 175 + 1539 * y**7 / 875 + \
            126117 * y**9 / 67375 + 43733439 * y**11 / 21896875 + \
            231321177 * y**13 / 109484375 + 20495009043 * y**15 / 9306171875 + \
            1073585186448381 * y**17 / 476522530859375
    elif method == 'Cohen':  
        f = y * (3 - 36 * y**2 / 35) / (1 - 33 * y**2 / 35)
    
    return f

def LangNumSolve(y0, rnb, tol):
    """
    Numerical solution of inverse Langevin function y0 = L^(-1)(rnb).

    Parameters:
    - y0: Initial guess.
    - rnb: The argument of the inverse Langevin function, r/(nb) for chains.
    - tol: Tolerance of the convergence.

    Returns:
    - f: The calculated inverse Langevin function value.
    """
    if y0 == 0:
        y0 == 0.1* np.sign(rnb)
    elif np.isinf(y0):
        y0 = 1000 * np.sign(rnb)
    if np.abs(rnb) >= 1:
        f = np.inf * np.sign(rnb)
    elif rnb == 0:
        f = 0
    else:
        f0 = 1e4
        while abs(f0) > tol:
            f0 = (1 / np.tanh(y0) - y0**(-1)) - rnb
            # Avoid overflow errors when computing the derivative
            if np.abs(y0) > 710:  # np.isinf(np.sinh(y0))
                fprime = y0**(-2) 
            elif np.abs(y0) < 1e-7:
                fprime = 1/3
            else:
                fprime = y0**(-2) - (1 / np.sinh(y0))**2
            f = y0 - f0 / fprime
            y0 = f
    
    return f

                    
# A = LangNumSolve(0.1, 0.4, 1e-4)                          