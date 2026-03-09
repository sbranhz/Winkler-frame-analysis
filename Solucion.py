# -*- coding: utf-8 -*-
"""
Created on Wed Oct 12 17:41:12 2022

@author: Santy
"""

import MRFG as R
import MRFGff as Rf
import sympy as sy
import numpy as np

x,L,EI,EA,lm,t=sy.symbols('x,L,EI,EA,lambda,t')

E=2e7
ks=34e3
pi=float(np.pi)

n=np.array([[0,0],
            [0,4],
            [4,6],
            [7,4],
            [7,0]])

c=np.array([[0,1],
            [4,3],
            [1,3],
            [1,2],
            [2,3]])

Li=np.zeros(5)
ti=np.zeros(5)
for i in range(5):
    Li[i]=np.hypot(n[c[i,0],0]-n[c[i,1],0],n[c[i,0],1]-n[c[i,1],1])
    ti[i]=np.arcsin((n[c[i,1],1]-n[c[i,0],1])/Li[i])

#%% Elementos
# A
LA=Li[0]
tA=ti[0]
AA=pi*.45**2
IA=pi*.45**4/4

lmA=(ks*2*.45/(4*E*IA))**.25
KA=sy.transpose(R.tr.subs(t,tA))*Rf.K.subs({EI:E*IA,EA:E*AA,lm:lmA,L:LA})*R.tr.subs(t,tA)

# B
LB=Li[1]
tB=ti[1]
AB=AA
IB=IA

lmB=(ks*2*.45/(4*E*IB))**.25
KB=sy.transpose(R.tr.subs(t,tB))*Rf.K.subs({EI:E*IB,EA:E*AB,lm:lmB,L:LB})*R.tr.subs(t,tB)

# C
LC=Li[2]
tC=ti[2]
AC=.6*.2
IC=(.6*.2**3)/12

lmC=(ks*.6/(4*E*IC))**.25
KC=sy.transpose(R.tr.subs(t,tC))*Rf.K.subs({EI:E*IC,EA:E*AC,lm:lmC,L:LC})*R.tr.subs(t,tC)

# D
LD=Li[3]
tD=ti[3]
AD=.35*.45
ID=(.35*.45**3)/12
KD=sy.transpose(R.tr.subs(t,tD))*R.K.subs({EI:E*ID,EA:E*AD,L:LD})*R.tr.subs(t,tD)

Gxx1D=R.Gxx1.subs({EA:E*AD,L:LD})
Gxx2D=R.Gxx1.subs({EA:E*AD,L:LD})
Gyy1D=R.Gyy1.subs({EI:E*ID,L:LD})
Gyy2D=R.Gyy2.subs({EI:E*ID,L:LD})

qD=2*20*(x/LD-1)*abs(sy.cos(tD))*sy.cos(tD)
pD=2*20*(x/LD-1)*abs(sy.cos(tD))*sy.sin(tD)
FempD=-sy.Matrix([sy.integrate(R.psi1*pD,(x,L/2,L)),
                  sy.integrate(R.psi2*qD,(x,L/2,L)),
                  sy.integrate(R.psi3*qD,(x,L/2,L)),
                  sy.integrate(R.psi4*pD,(x,L/2,L)),
                  sy.integrate(R.psi5*qD,(x,L/2,L)),
                  sy.integrate(R.psi6*qD,(x,L/2,L))]).subs(L,LD)
FempDG=sy.transpose(R.tr.subs(t,tD))*FempD

# E
LE=Li[4]
tE=ti[4]
AE=AD
IE=ID
KE=sy.transpose(R.tr.subs(t,tE))*R.K.subs({EI:E*IE,EA:E*AE,L:LE})*R.tr.subs(t,tE)

Gxx1E=R.Gxx1.subs({EA:E*AE,L:LE})
Gxx2E=R.Gxx1.subs({EA:E*AE,L:LE})
Gyy1E=R.Gyy1.subs({EI:E*IE,L:LE})
Gyy2E=R.Gyy2.subs({EI:E*IE,L:LE})

qE=-30*(x/LE-1)*abs(sy.sin(tE))*sy.sin(tE)
pE= 30*(x/LE-1)*abs(sy.sin(tE))*sy.cos(tE)
FempE=-sy.Matrix([sy.integrate(R.psi1*pE,(x,0,L)),
                  sy.integrate(R.psi2*qE,(x,0,L)),
                  sy.integrate(R.psi3*qE,(x,0,L)),
                  sy.integrate(R.psi4*pE,(x,0,L)),
                  sy.integrate(R.psi5*qE,(x,0,L)),
                  sy.integrate(R.psi6*qE,(x,0,L))]).subs(L,LE)
FempEG=sy.transpose(R.tr.subs(t,tE))*FempE

# sy.latex(sy.Matrix(np.round(np.array(KE,dtype=float),2))).replace('\\\\','\\')
# sy.latex(FempEG.evalf(3)).replace('\\\\','\\')#.replace('\\left(t \\right)','\theta')

#%% Matriz de Rigidez Global y desplazamientos desconocidos         
#t1  u2  v2  t2  u3  v3  tD3     tE3     u4  v4  t4
K=np.array(
[[KA[0,0],KA[0,1],KA[0,2],KA[0,3],KA[0,4],KA[0,5],0,0,0,0,0,0,0,0,0,0],
 [KA[1,0],KA[1,1],KA[1,2],KA[1,3],KA[1,4],KA[1,5],0,0,0,0,0,0,0,0,0,0],
 [KA[2,0],KA[2,1],KA[2,2],KA[2,3],KA[2,4],KA[2,5],0,0,0,0,0,0,0,0,0,0],
 [KA[3,0],KA[3,1],KA[3,2],KA[3,3]+KC[0,0]+KD[0,0],KA[3,4]+KC[0,1]+KD[0,1],KA[3,5]+KC[0,2]+KD[0,2],KD[0,3],KD[0,4],KD[0,5],0,KC[0,3],KC[0,4],KC[0,5],0,0,0],
 [KA[4,0],KA[4,1],KA[4,2],KA[4,3]+KC[1,0]+KD[1,0],KA[4,4]+KC[1,1]+KD[1,1],KA[4,5]+KC[1,2]+KD[1,2],KD[1,3],KD[1,4],KD[1,5],0,KC[1,3],KC[1,4],KC[1,5],0,0,0],
 [KA[5,0],KA[5,1],KA[5,2],KA[5,3]+KC[2,0]+KD[2,0],KA[5,4]+KC[2,1]+KD[2,1],KA[5,5]+KC[2,2]+KD[2,2],KD[2,3],KD[2,4],KD[2,5],0,KC[2,3],KC[2,4],KC[2,5],0,0,0],
 [0,0,0,KD[3,0],KD[3,1],KD[3,2],KD[3,3]+KE[0,0],KD[3,4]+KE[0,1],KD[3,5],KE[0,2],KE[0,3],KE[0,4],KE[0,5],0,0,0],
 [0,0,0,KD[4,0],KD[4,1],KD[4,2],KD[4,3]+KE[1,0],KD[4,4]+KE[1,1],KD[4,5],KE[1,2],KE[1,3],KE[1,4],KE[1,5],0,0,0],
 [0,0,0,KD[5,0],KD[5,1],KD[5,2],KD[5,3],KD[5,4],KD[5,5],0,0,0,0,0,0,0],
 [0,0,0,0,0,0,KE[2,0],KE[2,1],0,KE[2,2],KE[2,3],KE[2,4],KE[2,5],0,0,0],
 [0,0,0,KC[3,0],KC[3,1],KC[3,2],KE[3,0],KE[3,1],0,KE[3,2],KB[3,3]+KC[3,3]+KE[3,3],KB[3,4]+KC[3,4]+KE[3,4],KB[3,5]+KC[3,5]+KE[3,5],KB[3,0],KB[3,1],KB[3,2]],
 [0,0,0,KC[4,0],KC[4,1],KC[4,2],KE[4,0],KE[4,1],0,KE[4,2],KB[4,3]+KC[4,3]+KE[4,3],KB[4,4]+KC[4,4]+KE[4,4],KB[4,5]+KC[4,5]+KE[4,5],KB[4,0],KB[4,1],KB[4,2]],
 [0,0,0,KC[5,0],KC[5,1],KC[5,2],KE[5,0],KE[5,1],0,KE[5,2],KB[5,3]+KC[5,3]+KE[5,3],KB[5,4]+KC[5,4]+KE[5,4],KB[5,5]+KC[5,5]+KE[5,5],KB[5,0],KB[5,1],KB[5,2]],
 [0,0,0,0,0,0,0,0,0,0,KB[0,3],KB[0,4],KB[0,5],KB[0,0],KB[0,1],KB[0,2]],
 [0,0,0,0,0,0,0,0,0,0,KB[1,3],KB[1,4],KB[1,5],KB[1,0],KB[1,1],KB[1,2]],
 [0,0,0,0,0,0,0,0,0,0,KB[2,3],KB[2,4],KB[2,5],KB[2,0],KB[2,1],KB[2,2]]]
,dtype=float)

FempG=np.array([
0,0,0,FempDG[0],FempDG[1],FempDG[2],FempDG[3]+FempEG[0],FempDG[4]+FempEG[1],FempDG[5],FempEG[2],FempEG[3],FempEG[4],FempEG[5],0,0,0
],dtype=float)
        
des=np.linalg.solve(K[2:13,2:13],-FempG[2:13])
t1,u2,v2,t2,u3,v3,tD3,tE3,u4,v4,t4=des
rea=K@np.concatenate(([0,0],des,[0,0,0]))+FempG

Fx1,Fy1,Fx5,Fy5,M5=rea[0],rea[1],rea[-3],rea[-2],rea[-1]

# sy.latex(sy.Matrix(des).evalf(3)).replace('\\\\','\\')
#%% Deformacion y Equilibrio
u,v,xi=sy.symbols('u,v,xi')

ul= u*sy.cos(t)+v*sy.sin(t)
vl=-u*sy.sin(t)+v*sy.cos(t)

uA=(R.psi4*ul).subs({u:u2,v:v2,t:tA,L:LA})
vA=(Rf.Psi3*t1+Rf.Psi5*vl+Rf.Psi6*t2).subs({u:u2,v:v2,t:tA,L:LA,lm:lmA})

uB=(R.psi4*ul).subs({u:u4,v:v4,t:tB,L:LB})
vB=(Rf.Psi5*vl+Rf.Psi6*t4).subs({u:u4,v:v4,t:tB,L:LB,lm:lmB})

uC=(R.psi1*ul.subs({u:u2,v:v2})+R.psi4*ul.subs({u:u4,v:v4})).subs({t:tC,L:LC})
vC=(Rf.Psi2*vl.subs({u:u2,v:v2})+Rf.Psi3*t2+Rf.Psi5*vl.subs({u:u4,v:v4})+Rf.Psi6*t4).subs({t:tC,L:LC,lm:lmC})

uhD=(R.psi1*ul.subs({u:u2,v:v2})+R.psi4*ul.subs({u:u3,v:v3})).subs({t:tD,L:LD})
vhD=(R.psi2*vl.subs({u:u2,v:v2})+R.psi3*t2+R.psi5*vl.subs({u:u3,v:v3})+R.psi6*tD3).subs({t:tD,L:LD})
ufD1=sy.integrate(Gxx1D*pD.subs(x,xi),(xi,LD/2,LD))
ufD2=sy.integrate(Gxx2D*pD.subs(x,xi),(xi,LD/2,x))+sy.integrate(Gxx1D*pD.subs(x,xi),(xi,x,LD))
vfD1=sy.integrate(Gyy1D*qD.subs(x,xi),(xi,LD/2,LD))
vfD2=sy.integrate(Gyy2D*qD.subs(x,xi),(xi,LD/2,x))+sy.integrate(Gyy1D*qD.subs(x,xi),(xi,x,LD))
uD1=uhD+ufD1
uD2=uhD+ufD2
vD1=vhD+vfD1
vD2=vhD+vfD2

uhE=(R.psi1*ul.subs({u:u3,v:v3})+R.psi4*ul.subs({u:u4,v:v4})).subs({t:tE,L:LE})
vhE=(R.psi2*vl.subs({u:u3,v:v3})+R.psi3*tE3+R.psi5*vl.subs({u:u4,v:v4})+R.psi6*t4).subs({t:tE,L:LE})
ufE=sy.integrate(Gxx2E*pE.subs(x,xi),(xi,0,x))+sy.integrate(Gxx1E*pE.subs(x,xi),(xi,x,LE))
vfE=sy.integrate(Gyy2E*qE.subs(x,xi),(xi,0,x))+sy.integrate(Gyy1E*qE.subs(x,xi),(xi,x,LE))
uE=uhE+ufE
vE=vhE+vfE

# sy.latex(sy.expand(vE).subs(x,sy.symbols("x'_E")).evalf(3))

SFy=Fy1+Fy5-20-sy.integrate(ks*.6*vC,(x,0,LC))
SFx = Fx1+Fx5-30-sy.integrate(ks*2*.45*-vA, (x, 0, LA)) - \
    sy.integrate(ks*2*.45*-vB, (x, 0, LB))
SM1=Fy5*LC+M5+sy.integrate(2*20*(x/4-1)*x,(x,2,4))\
    -sy.integrate(30*(x/2-1)*(6-x),(x,0,2))\
        -sy.integrate(ks*2*.45*vA*x, (x, 0, LA))\
            -sy.integrate(ks*2*.45*vB*x, (x, 0, LB))\
                -sy.integrate(ks*.6*vC*x,(x,0,LC))

#%% Graficas

import matplotlib.pyplot as plt
plt.rcParams['font.family']='Palatino Linotype'

for i in c:
    plt.plot([n[i[0],0],n[i[1],0]],[n[i[0],1],n[i[1],1]],'grey',alpha=0.2)

ug=u*sy.cos(t)-v*sy.sin(t)
vg=u*sy.sin(t)+v*sy.cos(t)

cdes=np.array([[uA,vA],
               [uB,vB],
               [uC,vC],
               [uD1,vD1],
               [uE,vE]])

fact=2000
num=11

plt.text(n[1,0]+u2*fact+.1,n[1,1]+v2*fact-0.1,(str("(%.2e"%u2)+','+str("%.2e)"%v2)),size=12,va='top')
plt.text(n[2,0]+u3*fact+.1,n[2,1]+v3*fact,(str("(%.2e"%u3)+','+str("%.2e)"%v3)),size=12)
plt.text(n[3,0]+u4*fact,n[3,1]+v4*fact-0.1,(str("(%.2e"%u4)+','+str("%.2e)"%v4)),size=12,va='top',ha='right')
plt.text(0,0,(0,0),size=12)
plt.text(7,0,(0,0),size=12)

for j in range(5):
    ui=np.linspace(0,Li[j],num)
    ud=np.zeros((num,2))
    for i in range(num):
        ut=cdes[j,0].subs(x,ui[i])*fact+ui[i]
        vt=cdes[j,1].subs(x,ui[i])*fact
        if j==3 and ui[i]>LD/2:
            ut=uD2.subs(x,ui[i])*fact+ui[i]
            vt=vD2.subs(x,ui[i])*fact
        ud[i]=ug.subs({u:ut,v:vt,t:ti[j]})+n[c[j,0],0],vg.subs({u:ut,v:vt,t:ti[j]})+n[c[j,0],1]
    plt.plot(ud[:,0],ud[:,1],'k--')
plt.title('Deformación [m]',size=15)
plt.box(False)
plt.tick_params(bottom=False,left=False)
plt.grid('on',linestyle='--')
plt.grid('on')
plt.xlabel('x [m]')
plt.ylabel('y [m]')
# plt.savefig('Imagenes\Deformación.svg',bbox_inches='tight')
# plt.tick_params(labelzise=16)

def linspace(el):
    val=np.arange(0,Li[el]+Li[el]/100,Li[el]/10)
    Y=np.zeros((len(val),6))
    for i in range(len(val)):
        Y[i,0]=val[i]
        Y[i,1]=cdes[el,0].subs(x,val[i])
        Y[i,2]=cdes[el,1].subs(x,val[i])
        Y[i,3]=fint[el,0].subs(x,val[i])
        Y[i,4]=fint[el,1].subs(x,val[i])
        Y[i,5]=fint[el,2].subs(x,val[i])
    return sy.latex(sy.Matrix(Y).evalf(3))

linspace(3)
#%% Campos de fuerzas internas

UA= E*AA*sy.diff(uA,x)
VA=-E*IA*sy.diff(vA,x,3)
MA= E*IA*sy.diff(vA,x,2)

UB= E*AB*sy.diff(uB,x)
VB=-E*IB*sy.diff(vB,x,3)
MB= E*IB*sy.diff(vB,x,2)

UC= E*AC*sy.diff(uC,x)
VC=-E*IC*sy.diff(vC,x,3)
MC= E*IC*sy.diff(vC,x,2)

UD1= E*AD*sy.diff(uD1,x)
UD2= E*AD*sy.diff(uD2,x)
VD1=-E*ID*sy.diff(vD1,x,3)
VD2=-E*ID*sy.diff(vD2,x,3)
MD1= E*ID*sy.diff(vD1,x,2)
MD2= E*ID*sy.diff(vD2,x,2)

UE= E*AE*sy.diff(uE,x)
VE=-E*IE*sy.diff(vE,x,3)
ME= E*IE*sy.diff(vE,x,2)

fint=np.array([[UA,VA,MA],
               [UB,VB,MB],
               [UC,VC,MC],
               [UD1,VD1,MD1],
               [UE,VE,ME]])
titles=('Fuerza Axial [kN]','Fuerza Cortante [kN]','Momento interno [kN m]')
for i in c:
    plt.plot([n[i[0],0],n[i[1],0]],[n[i[0],1],n[i[1],1]],'grey',alpha=0.5)

num=11
factf=0.1
fi=2
for ele in range(5):
    xn=np.linspace(0,Li[ele],num)
    ud=np.zeros((num,2))
    ut=np.zeros(num)
    for i in range(num):
        fl=fint[ele,fi].subs(x,xn[i])*factf
        if ele==3 and xn[i]>LD/2:
            fl=([UD2,VD2,MD2][fi]).subs(x,xn[i])*factf
        ut[i]=fl/factf
        ud[i]=ug.subs({u:xn[i],v:fl,t:ti[ele]})+n[c[ele,0],0],vg.subs({u:xn[i],v:fl,t:ti[ele]})+n[c[ele,0],1]
       
    plt.plot(ud[:,0],ud[:,1],'k--',linewidth=1.1)
    if fi==0:
        plt.text(ud[int(num/2),0],ud[int(num/2),1],round(ut[-1],2),size=11,va='bottom',ha='center',rotation=np.degrees(ti[ele]),rotation_mode='anchor')
    elif fi==1:
        plt.text(ud[0,0],ud[0,1],round(ut[0],2),size=11,va='top',ha='center',rotation=np.degrees(ti[ele]),rotation_mode='anchor')
        plt.text(ud[-1,0],ud[-1,1],round(ut[-1],2),size=11,ha='right',va='bottom',rotation=np.degrees(ti[ele]),rotation_mode='anchor')
    elif fi==2:
        plt.text(ud[0,0],ud[0,1],round(ut[0],2),size=11,va='top',ha='right',rotation=np.degrees(ti[ele]),rotation_mode='anchor')
        plt.text(ud[-1,0],ud[-1,1],round(ut[-1],2),size=11,va='center',rotation=np.degrees(ti[ele]),rotation_mode='anchor')
plt.title(titles[fi],size=15)
plt.box(False)
plt.tick_params(bottom=False,left=False)
plt.grid('on',linestyle='--')
plt.xlabel('x [m]')
plt.ylabel('y [m]')
# plt.savefig('Imagenes\%s.svg'%titles[fi],bbox_inches='tight')
plt.show()













