# -*- coding: utf-8 -*-
"""
Created on Thu Dec 14 14:06:39 2023

@author: Hashem Moosavian
"""
import numpy as np
from .chainForce import ChainForce as Force


def Sigma8(lambda_principal_vec, chainmodel, rb0, G, **params):
    
    """
    Calculate the principal stresses for an eight-chain network model and compressible material.
    
    Parameters:
    - lambda_principal (tuple): The vector of principal stretches (lambda1, lambda2, lambda3).
    - chainmodel (str):
        - 'coilrod': Evaluates coil-rod structure with a fixed rod. Refer to coil-rod functions, CRLN2.
        - 'coilrodzip': Evaluates coil-rod structure with zipping. Refer to coil-rod functions, ForceZip.
    - rb0 (float): The end-to-end distance of the chains in the stress-free state.
    - G (float): Shear modulus.
    
    For more information on B, enthalpy_term, and eta, please refer to Eq. (46) in 
    "Bischoff, J.E., Arruda, E.M. and Grosh, K., 2001. A new constitutive model for the
     compressibility of elastomers at finite deformations. Rubber chemistry and technology,
     74(4), pp.541-559."
    
    - params: Additional parameters for the chain model.
    
    Returns:
    - Cauchy (numpy.ndarray): The principal values of the Cauchy stress tensor.
    - First_Piola (numpy.ndarray): The principal values of the first Piola-Kirchhoff tensor (nominal) stress tensor.
    """
    
    # Initialize variables
    sigma = np.zeros(3)
    # Calculate the deformation parameters
    J = np.prod(lambda_principal_vec)
    lambda_ch = np.sqrt(np.sum(lambda_principal_vec**2) / 3)

    # Calculate principal stresses
    sigma = (lambda_principal_vec**2 * rb0 * Force(rb0 * lambda_ch, chainmodel, **params)[0] / (3 * lambda_ch)) / J + 1 / J

        
        
    Cauchy = G * sigma 
    First_Piola = sigma * J / lambda_principal_vec
    
    
    return Cauchy, First_Piola

