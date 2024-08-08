# -*- coding: utf-8 -*-
"""
Created on Thu May 23 19:18:48 2024

@author: moosavia
"""

from . import coil_rod_functions

class Chain:
    def __init__(self, rb, n, zeta, chainmodel):
        """
        Initialize the Chain object with the given parameters.

        Parameters:
        - rb: The end-to-end distance
        - n: A parameter for the chain (could be the number of monomers)
        - chainmodel: The model used for the chain ('coilrod', 'coilrodG')
        - zeta:The ratio of rod length to base length
        """
        self.rb = rb
        self.n = n
        self.chainmodel = chainmodel
        self.zeta = zeta
    
    def _calculate(self, index):
        """
        Generic method to calculate a value from the chain model functions.

        Parameters:
        - index: The index of the value to extract from the result (0 for force, 1 for logW)

        Returns:
        - The calculated value (force or logW) based on the provided index
        """
        if self.chainmodel == 'coilrod':
            result = coil_rod_functions.CRLN2(self.rb, self.zeta, self.n)
        elif self.chainmodel == 'coilrodG':
            result = coil_rod_functions.CRGS(self.rb, self.zeta, self.n)
        else:
            raise ValueError(f"Unknown chainmodel: {self.chainmodel}")
        
        return result[index]
    
    def force(self):
        """
        Calculate the normalized force fb/k_BT for the chain using the specified model.

        Returns:
        - The calculated normalized force fb/k_BT
        """
        return self._calculate(0)
    
    def logW(self):
        """
        Calculate another property of the chain (logW) using the specified model.

        Returns:
        - The calculated property logW
        """
        return self._calculate(1)
    


