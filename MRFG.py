# -*- coding: utf-8 -*-
"""
Created on Wed Oct 12 17:21:53 2022

@author: Santy
"""

import sympy as sy

x,xi,L,EI,EA,t=sy.symbols('x,xi,L,EI,EA,t')

psi1=1 - x/L
psi2=1 - 3*x**2/L**2 + 2*x**3/L**3
psi3=x - 2*x**2/L + x**3/L**2
psi4=x/L
psi5=3*x**2/L**2 - 2*x**3/L**3
psi6=-x**2/L + x**3/L**2

Gyy1=L**3/(6*EI)*(-(  x/L)**3*psi2.subs(x,xi)+3*(  x/L)**2*psi3.subs(x,xi)/L)
Gyy2=L**3/(6*EI)*(-(1-x/L)**3*psi5.subs(x,xi)-3*(1-x/L)**2*psi6.subs(x,xi)/L)

Gxx1=L/EA*psi1.subs(x,xi)*psi4
Gxx2=L/EA*psi1*psi4.subs(x,xi)

K=sy.zeros(6)

K[0,0]=K[3,3]= EA/L
K[0,3]=K[3,0]=-EA/L
K[1,1]=K[4,4]= 12*EI/L**3
K[1,4]=K[4,1]=-12*EI/L**3
K[1,2]=K[2,1]=K[1,5]=K[5,1]= 6*EI/L**2
K[2,4]=K[4,2]=K[4,5]=K[5,4]=-6*EI/L**2
K[2,2]=K[5,5]=4*EI/L
K[2,5]=K[5,2]=2*EI/L

tr=sy.Matrix([[sy.cos(t),sy.sin(t),0,0,0,0],
              [-sy.sin(t),sy.cos(t),0,0,0,0],
              [0,0,1,0,0,0],
              [0,0,0,sy.cos(t),sy.sin(t),0],
              [0,0,0,-sy.sin(t),sy.cos(t),0],
              [0,0,0,0,0,1]])
