
import sympy as sy

x,xi,lm,L,EI,EA=sy.symbols('x,xi,lambda,L,EI,EA')

s =sy.sin(lm*L)
c =sy.cos(lm*L)
sh=sy.sinh(lm*L)
ch=sy.cosh(lm*L)

# Funciones de forma
Psi2=(-(s**2*ch**2+c**2*sh**2)*sy.sin(lm*x)*sy.sinh(lm*x)+(s*c+sh*ch)*sy.sin(lm*x)*sy.cosh(lm*x)-(s*c+sh*ch)*sy.cos(lm*x)*sy.sinh(lm*x)+(sh**2-s**2)*sy.cos(lm*x)*sy.cosh(lm*x))/(sh**2-s**2)
Psi3=(1/lm)*((s*c-sh*ch)*sy.sin(lm*x)*sy.sinh(lm*x)+sh**2*sy.sin(lm*x)*sy.cosh(lm*x)-s**2*sy.cos(lm*x)*sy.sinh(lm*x))/(sh**2-s**2)
Psi5=(2*s*sh*sy.sin(lm*x)*sy.sinh(lm*x)-(s*ch+c*sh)*sy.sin(lm*x)*sy.cosh(lm*x)+(s*ch+c*sh)*sy.cos(lm*x)*sy.sinh(lm*x))/(sh**2-s**2)
Psi6=(1/lm)*((c*sh-s*ch)*sy.sin(lm*x)*sy.sinh(lm*x)+s*sh*sy.sin(lm*x)*sy.cosh(lm*x)-s*sh*sy.cos(lm*x)*sy.sinh(lm*x))/(sh**2-s**2)

# Funciones de Green
Gyy1=1/EI*((sy.sinh(lm*x)*sy.cos(lm*x)-sy.sin(lm*x)*sy.cosh(lm*x))/(4*lm**3)*Psi2.subs({x:xi})+sy.sin(lm*x)*sy.sinh(lm*x)/(2*lm**2)*Psi3.subs({x:xi}))
Gyy2=1/EI*((sy.sinh(lm*(L-x))*sy.cos(lm*(L-x))-sy.sin(lm*(L-x))*sy.cosh(lm*(L-x)))/(4*lm**3)*Psi5.subs({x:xi})-sy.sin(lm*(L-x))*sy.sinh(lm*(L-x))/(2*lm**2)*Psi6.subs({x:xi}))

# Matriz de rigidez
k11=EA/L
k22=4*EI*lm**3*(s*c+sh*ch)/(sh**2-s**2)
k23=2*EI*lm**2*(s**2+sh**2)/(sh**2-s**2)
k25=-4*EI*lm**3*(s*ch+c*sh)/(sh**2-s**2)
k26=4*EI*lm**2*s*sh/(sh**2-s**2)
k33=2*EI*lm*(sh*ch-s*c)/(sh**2-s**2)
k36=2*EI*lm*(s*ch-c*sh)/(sh**2-s**2)

K=sy.zeros(6)

K[0,0]=K[3,3]= k11
K[0,3]=K[3,0]=-k11
K[1,1]=K[4,4]= k22
K[2,1]=K[1,2]= k23
K[5,4]=K[4,5]=-k23
K[4,1]=K[1,4]= k25
K[5,1]=K[1,5]= k26
K[4,2]=K[2,4]=-k26
K[2,2]=K[5,5]= k33
K[5,2]=K[2,5]= k36
