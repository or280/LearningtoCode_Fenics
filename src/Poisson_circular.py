#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jun 18 12:08:26 2020

@author: Ollie

Title: Solving the Poisson eqn for a circualr domain.
"""

from fenics import *
import numpy as np
from mshr import *

# Create mesh and define function space
domain = Circle(Point(0, 0), 1) 
mesh = generate_mesh(domain, 16)
V = FunctionSpace(mesh, 'P', 1)

# Define boundary condition
u_D = Constant(0) 
def boundary(x, on_boundary):
    return on_boundary
bc = DirichletBC(V, u_D, boundary)

# Define variational problem
u = TrialFunction(V)
v = TestFunction(V)
f = Constant(-6.0)
a = dot(grad(u), grad(v))*dx 
L = f*v*dx

# Compute solution
u = Function(V)
solve(a == L, u, bc)

# Compute field based on potential u found above. E = - del(u)
E = - grad(u)

# Plot solution and mesh
plot(E)
#plot(mesh)

# Save solution to file in VTK format
vtkfile = File('Poisson_soln2.pvd')
vtkfile << u

