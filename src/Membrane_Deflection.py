#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jun 18 19:53:35 2020

@author: ollie

Title: Solving Poisson eqn for a membrane under a force.
"""

from fenics import *

# Set mesh
from mshr import *
domain = Circle(Point(0, 0), 1) 
mesh = generate_mesh(domain, 64)
V = FunctionSpace(mesh, 'P', 1)

# Define problem and BC's
beta = 10
R0 = 0.7
p = Expression('4*exp(-pow(beta, 2)*(pow(x[0], 2) + pow(x[1] - R0, 2)))',
               degree=1, beta=beta, R0=R0)
pp = interpolate(p, V)

w_D = Constant(0)
def boundary(x, on_boundary):
    return on_boundary
bc = DirichletBC(V, w_D, boundary)

w = TrialFunction(V)
v = TestFunction(V)
a = dot(grad(w), grad(v))*dx
L = p*v*dx

# Solve problem
w = Function(V)
solve(a == L, w, bc)

# Plot
plot(w, title='Deflection')
plot(pp, title='Load')

# Save
vtkfile_w = File('Deflection.pvd') 
vtkfile_w << w
vtkfile_p = File('Load.pvd') 
vtkfile_p << pp