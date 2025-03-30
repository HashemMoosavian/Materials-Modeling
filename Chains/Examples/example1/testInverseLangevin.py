# -*- coding: utf-8 -*-
"""
Created on Thu Jan 23 16:35:40 2024

@author: Hashem Moosavian

Testing inverse Langevin functions with different approximations
"""
import os
import numpy as np
import matplotlib.pyplot as plt

# Get the current script's directory
script_dir = os.path.dirname(os.path.realpath(__file__))
# Adjust the parent directory to import from
parent_dir = os.path.abspath(os.path.join(script_dir, '..', '..'))
# Add the adjusted parent directory to the Python path
os.sys.path.insert(0, parent_dir)

style_path = os.path.join(parent_dir, "science.mplstyle")
plt.style.use(style_path)

from Resources import InvLangApp, LangNumSolve

def save_figure():
    """Save the figure in the current subfolder with the same name as the script."""
    figure_name = os.path.splitext(os.path.basename(__file__))[0]  # Get the script's name without the extension
    plt.savefig(os.path.join(script_dir, f'{figure_name}.jpg'))

def main():
    """Main function to plot and save the Inverse Langevin function curves."""
    # Define the range of y values
    y_values = np.linspace(0.01, 1.1, 100)

    # Choose approximation methods
    methods = ['Treloar', 'KuhnGrun', 'Cohen', 'Exact']

    # Plot Langevin function curves for each method
    for method in methods:
        if method == 'Exact':
            initial_guess = 0.5  # Adjust the initial guess as needed
            lang_values = [LangNumSolve(initial_guess, y, 1e-6) for y in y_values]
            plt.plot(y_values, lang_values, label='Exact Method')
        else:
            lang_values = [InvLangApp(y, method) for y in y_values]
            plt.plot(y_values, lang_values, label=f'{method} Approximation')

    # Add labels and legend
    plt.title('Inverse Langevin Function with Different Approximations')
    plt.xlabel('x')
    plt.ylabel('Inverse Langevin Function')
    plt.legend()

    # Save the figure
    save_figure()


if __name__ == "__main__":
    main()