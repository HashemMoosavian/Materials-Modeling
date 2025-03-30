# -*- coding: utf-8 -*-
"""
Created on Thu Dec 14 14:06:39 2023

@author: Hashem Moosavian
"""
import numpy as np
from .chainForce import ChainForce as Force


def Sigma8(lambda1, lambda2, lambda3, chainmodel, rb0, G, eta = 0, lambda_s = 1, **params):
    
    """
    Calculate the principal stresses for an eight-chain network model and compressible material.
    
    Parameters:
    - lambda_principal (tuple): The vector of principal stretches (lambda1, lambda2, lambda3).
    - chainmodel (str):
        - 'coilrod': Evaluates coil-rod structure with a fixed rod. Refer to coil-rod functions, CRLN2.
        - 'coilrodzip': Evaluates coil-rod structure with zipping. Refer to coil-rod functions, ForceZip.
    - rb0 (float): The end-to-end distance of the chains in the stress-free state.
    - G (float): Shear modulus.
    - eta (float) : The swelling parameter which is zero for no swelling.
    - lambda_s (float) : swelling ratio which is 1 for no swelling and depends on eta. 
    
    For more information on B, enthalpy_term, and eta, please refer to Eq. (46) in 
    "Bischoff, J.E., Arruda, E.M. and Grosh, K., 2001. A new constitutive model for the
     compressibility of elastomers at finite deformations. Rubber chemistry and technology,
     74(4), pp.541-559."
    
    - params: Additional parameters for the chain model.
    
    Returns:
    - Cauchy (numpy.ndarray): The principal values of the Cauchy stress tensor.
    - First_Piola (numpy.ndarray): The principal values of the first Piola-Kirchhoff tensor (nominal) stress tensor.
    """

    # Calculate deformation parameters
    J = lambda1 * lambda2 * lambda3
    lambda_ch = lambda_s * np.sqrt((lambda1**2 + lambda2**2 + lambda3**2) / 3)

    # Compute force value once to avoid redundant calls
    force_val = Force(chainmodel, rb0 * lambda_ch, **params)[0]

    # Compute principal stresses
    sigma = (1/ J / lambda_s **3) * np.array([
        (lambda1**2 * lambda_s * rb0 * force_val / (3 * lambda_ch) - (1 + eta)), 
        (lambda2**2 * lambda_s * rb0 * force_val / (3 * lambda_ch)- (1 + eta)), 
        (lambda3**2 * lambda_s * rb0 * force_val / (3 * lambda_ch)- (1 + eta)) 
    ])

    # Compute stress tensors
    sigma1, sigma2, sigma3 = G * sigma
    P1, P2, P3  = sigma * J / np.array([lambda1, lambda2, lambda3])

    return sigma1, sigma2, sigma3, P1, P2, P3


