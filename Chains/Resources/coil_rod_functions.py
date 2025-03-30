#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug  8 11:49:32 2023

@author: Hashem Moosavian
"""

import numpy as np
from .Inverse_Langevin import InvLangApp 
from .Inverse_Langevin import LangNumSolve


def CRGS(rb, zeta, n):
    """
    Calculation of the logarithm of probability distribution and the exerted 
    force for the Gaussian coil-rod structure under fixed end-to-end distance.
    For more information, see Eq. (27) in the work of
    "Moosavian, H. and Tang, T., 2023. Statistical mechanics of coil–rod structure
    in biopolymer gels. Journal of the Mechanics and Physics of Solids, 175, p.105272."
    
    By setting zeta = 0, the result corresponds to the Gaussian coil structure with
    fixed end-to-end distance.
    
    Parameters:
    - rb: The normalized end-to-end distance of the chains (r/b), r being 
    the end-to-end displacement and  b being the Kuhn length.
    - n: The number of Kuhn segments.
    - zeta: The ration of rod length (a) to Kuhn length (b)


    Returns:
    - f: The calculated normalized force fb/k_BT as a result of given end-to-end distance
        where f is the force, k_B is the Boltzmann constant, and T is temperature.
    - logp_avrg: The calculated logarithm of the probability distribution.
    """
    # Calculation of probability and average force for coil-rod structure
    rb = np.abs(rb)
    if np.isscalar(rb):
        rb = [rb]  # Convert scalar rb to a list
        
    z0 = len(rb)
    logp_avrg = np.full(z0,0.)
    R0 = rb
    f_avrg = np.zeros(z0)
    for ii, r in enumerate(R0):
        if zeta != 0:
            if rb[ii] ==0:
                f_avrg[ii] = 0
                logp_avrg[ii] = - 1.5 * r **2 / n 
            else:
                temp_val = 3 * zeta /n
                f_avrg[ii] = rb[ii] * temp_val/zeta - temp_val * (1/np.tanh(temp_val * rb[ii])-1/(temp_val*rb[ii]))
                logp_avrg[ii] = - 1.5 * rb[ii] **2 / n - np.log(rb[ii]) + np.log(np.sinh(temp_val * rb[ii]))
        else:   
            f_avrg[ii] = 3 * rb[ii] / n
            logp_avrg[ii] = - 1.5 * rb[ii] **2 / n - 1.5 * np.log(n)

    return f_avrg, logp_avrg



def CRLN2(rb, zeta, n, inverseLangevinappmethod = 'Treloar'):
    """
    Calculation of the logarithm of probability distribution and the exerted 
    force for the non-Gaussian coil-rod structure under fixed end-to-end distance.
    For more information, see Eq. (30) in the work of
    "Moosavian, H. and Tang, T., 2023. Statistical mechanics of coil–rod structure
    in biopolymer gels. Journal of the Mechanics and Physics of Solids, 175, p.105272."
    
    By setting zeta = 0, the result corresponds to the non-Gaussian coil structure with
    fixed end-to-end distance.
    
    Parameters:
    - rb: The normalized end-to-end distance of the chains (r/b), r being 
    the end-to-end displacement and  b being the Kuhn length.
    - n: The number of Kuhn segments.
    - zeta: The ration of rod length (a) to Kuhn length (b)
    - inverseLangevinappmethod: The approximation method for initial guess of the
      inverse Langevin function. The methods are:
        'Treloar' (Treloar ,1975)
        'KuhnGrun'  (Kuhn and Grün, 1942)
        'Cohen' (Cohen, 1991).
        The default method is 'Treloar'.

    Returns:
    - f: The calculated normalized force fb/k_BT as a result of given end-to-end distance
        where f is the force, k_B is the Boltzmann constant, and T is temperature.
    - logp_avrg: The calculated logarithm of the probability distribution.
    """
    if zeta < 0:
        print("The rod length is negative!")
        
    inf_num = np.inf
    rb = np.abs(rb)
    if np.isscalar(rb):
        rb = [rb]  # Convert scalar rb to a list
        
    z0 = len(rb)
    logp_avrg = np.full(z0,0.)
    R0 = rb
    f_avrg = np.zeros(z0)
    f = f_avrg.copy()
    for ii, r in enumerate(R0):
        if zeta != 0:
            # Calculation of probability and average force for coil-rod structure
            if rb[ii] > (zeta - n) and rb[ii] < (zeta + n):
                if rb[ii]==0:
                    f_avrg[ii] = 0
                else:
                    """
                    For more information on the logp_avrg, and f please refer to 
                    Eq.(35) and (32), respectively in 
                    "Moosavian, H. and Tang, T., 2023. Statistical mechanics of coil–rod structure
                    in biopolymer gels. Journal of the Mechanics and Physics of Solids, 175, p.105272.
                    """
                    # if rb[ii] == 0:
                    #     logp_avrg[ii] = 0
                    # else:
                    f1, df1 = LangProbX((rb[ii] - zeta), n, inverseLangevinappmethod)
                    f2, df2 = LangProbX(rb[ii] + zeta, n, inverseLangevinappmethod)
                    # Eq. (35) in the JMPS paper 
                    logp_avrg[ii] = -np.log(rb[ii] * zeta) + f1 + np.log(1 - np.exp(f2 - f1))
                    expf1, expf2 = np.exp(f1), np.exp(f2)
    
                    if expf1 == 0 and expf2 == 0:
                        xi1 = InvLangApp((rb[ii] - zeta) / n, inverseLangevinappmethod)
                        xi1 = LangNumSolve(xi1, (rb[ii] - zeta) / n, 1e-6)
                        xi2 = InvLangApp((rb[ii] + zeta) / n, inverseLangevinappmethod)
                        xi2 = LangNumSolve(xi1, (rb[ii] + zeta) / n, 1e-6)
                        if not np.isinf(xi1) and np.isinf(xi2):
                            # This case only happens if zeta > n, then we always have xi2 = +inf 
                            # and xi1 is negative for (zeta - n) < rb < zeta
                            f_avrg[ii] = 1 / rb[ii] + xi1
                        elif not np.isinf(xi1) and not np.isinf(xi2):
                            if f1 > f2:
                                f_avrg[ii] = 1 / rb[ii] +  (xi1 - xi2 * np.exp(f2-f1)) / (1 - np.exp(f2 - f1))
                            else:
                                f_avrg[ii] = 1 / rb[ii] +  (xi2 * np.exp(f1-f2) - xi2) / (np.exp(f1 - f2) - 1)
                    else:
                        # Eq. (32) in the JMPS paper 
                        f_avrg[ii] = 1 / rb[ii] - (df1 - df2) / (expf1 - expf2)
    
                    # if np.isnan(logp_avrg[ii]) or np.isnan(f_avrg[ii]):
                    #     raise ValueError("Logp is NaN or Inf")
            elif abs(rb[ii]) > zeta + n:
                logp_avrg[ii] = -inf_num
                f_avrg[ii] = inf_num
            else:
                logp_avrg[ii] = -inf_num
                f_avrg[ii] = -inf_num
        else:
            
            if rb[ii] == 0:
                f_avrg[ii] = 0
            elif abs(rb[ii]) < n:
                """
                For more information on the dpdr, please refer to Eq. (35)
                in "Moosavian, H. and Tang, T., 2023. A critical examination of
                force–extension relationship for freely jointed chain model. 
                Extreme Mechanics Letters, 60, p.101987.
                """
                f1, _ = LangProbX(rb[ii], n, inverseLangevinappmethod)
                y0 = InvLangApp(rb[ii] / n, inverseLangevinappmethod)
                y0 = LangNumSolve(y0, rb[ii] / n, 1e-6)
                logp_avrg[ii] = np.log(y0) - np.log(rb[ii]) + f1
                if np.abs(y0) < 710:
                    f_avrg[ii] = 1 / rb[ii] + y0 - y0 / n / (1 - (y0 / np.sinh(y0))**2)
                else:
                    f_avrg[ii] = 1 / rb[ii] + y0 - y0 / n 
            else:
                logp_avrg[ii] = -inf_num
                f_avrg[ii] = inf_num
    
    f = f_avrg


    return f, logp_avrg





def LangProbX(rb, n, inverseLangevinappmethod):
    """
    Calculation of the logarithm of probability distribution of the non-Gaussian 
    chain under fixed displacement (not end-to-end distance). For more information,
    see Eq. (30) in the work of
    "Moosavian, H. and Tang, T., 2023. A critical examination of force–extension
    relationship for freely jointed chain model. Extreme Mechanics Letters, 60, p.101987."

    Parameters:
    - n: The number of Kuhn segments.
    - rb: The normalized end-to-end displacements of the chains (r/b), r being 
    the end-to-end displacement and  b being the Kuhn length.
    - inverseLangevinappmethod: The approximation method for initial guess of the
      inverse Langevin function. The methods are:
        'Treloar' (Treloar ,1975)
        'KuhnGrun'  (Kuhn and Grün, 1942)
        'Cohen' (Cohen, 1991).

    Returns:
    - logp: The calculated logarithm of the probability distribution.
    - dpdr: The calculated derivative of the probability distribution with respect to rb.
    """

    if np.abs(rb) < n:
        xi = InvLangApp(rb / n, inverseLangevinappmethod)
        xi = LangNumSolve(xi, rb / n, 1e-6)   
        if np.isinf(xi):
            logp = -np.inf
            dpdr = 0
        elif np.abs(xi) > 710:  #np.isinf(np.sinh(xi))
            # For very large positive and negative xi, sinh(xi)/xi is equivalent to 0.5 * exp(abs(xi))/abs(xi)
            logp = -xi * rb + n * (np.abs(xi) - np.log(2 * np.abs(xi))) - 0.5 * np.log(n)
        elif xi == 0:
            logp = - 0.5 * np.log(n)
        else:
            # Calculate logp based on Eq. (33) in JMPS 
            logp = -xi * rb + n * np.log(np.sinh(xi) / xi) - 0.5 * np.log(n)
        # Calculate dpdr based on Eq. (33) in EML    
        
        dpdr = -xi * np.exp(logp)
        
        if np.isnan(logp) or np.isinf(logp):
            print(rb, n, xi)
            raise ValueError("Logp is NaN or Inf")

    else:
        logp = -np.inf
        dpdr = 0
    
    return logp, dpdr






