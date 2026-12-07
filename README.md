Metropolis MC of a surface step

Monte Carlo simulation of the growth of a step on a Kossel (100) surface (SOS model), with Metropolis, n-fold way and particle-number-changing dynamics.

Files

- simulation_step.f90: fortran module with the Monte Carlo engine (moves, Metropolis variants, n-fold way, autocorrelation, block averaging) compiled via f2py_jit.
- mc_edge.ipynb: runs the simulation for a chosen (L, T, N, move), plots the time evolution and saves the results to a .npz file.
- analisi_mc.ipynb: loads one or more saved runs and produces the analysis plots.

REQUIREMENTS:

Python and a fortran compiler

sudo apt install gfortran

f2py_jit to compile the fortran module from the notebook

Create a virtual environment:

python -m venv env 
. env/bin/activate                                             
pip install -r requirements.txt


Run mc_edge.ipynb first to generate data, then analisi_mc.ipynb to analyze it.
