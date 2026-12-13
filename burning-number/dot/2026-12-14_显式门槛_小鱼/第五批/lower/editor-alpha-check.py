from fractions import Fraction as F
d=lambda x:F(str(x))
e=d('.00005'); E=e+F(1,10**9); R=1-e; u=d('2.001')
j=d(.0015); a=d(.3364); t=d(.969); s=1-2*e
M=lambda v:1+j/(1-v)
ma=M(a); mb=ma/R**2
A=lambda v,m:2*ma-(mb-v)*m/(v-a)
g=A(t,M(t))-M(t)
r=2-A(s,3)
tau=d(.663);c=d(1.009); lam=d(3.4); s=1-lam*e; p=2/lam; h1=d(10.24); R=1-e
print('V',float(tau*(c-c*c/4)),float(tau/2+tau*tau/2/(1+tau)-(tau-tau*tau/2)))
B=3*(2+c)*mb-4
r=2-A(s,2+p)
W=ma+(2*a+2*lam*e)*(ma*c+(mb-s)*(2+p)/(s-a)+(2+p))
L=1-(2+u*h1*(1+3/(s-a))+u)*E
b=d(5.05)+h1*d(.0054)
F1=u*b+(u*h1*p-2*b+u)**2/(8*h1*p)+lam/(2*R)
cost=(d(.992)*u+d(1.018)*F1)/L
print([float(x)for x in [lam,B,r,W,L,F1,cost]])
assert tau*(c-c*c/4)>F(1,2)
assert tau/2+tau*tau/2/(1+tau)>tau-tau*tau/2
assert a<=(1-tau)*s and R**2*3*a>M(1-a/2)
assert (d(3.065)*3*mb)/g<h1
assert 2/R<u and M(F(1,4))<3*a and 4/(F(1,2)*F(7,2))<3
assert d(2.01)*(2+lam)<13 and d(1.018)*(2+3*lam)<13
assert L>d(.9941) and W<4 and B<d(5.05) and r<d(.0054)
assert 3*u/R**2+u+lam/R<d(11.41)
assert (1+p)*(2+p)/R**2<5
assert F1<d(12.24)
CC=(d(.992)*u+d(1.018)*d(12.24))/d(.9941)
assert CC<d(14.6)
print(float(CC))

