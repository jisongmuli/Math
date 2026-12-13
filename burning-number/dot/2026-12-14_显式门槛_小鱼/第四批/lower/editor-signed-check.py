from fractions import Fraction as F
d=lambda x:F(str(x))
e=d('.00005'); E=e+F(1,10**9); R=1-e; u=d('2.001')
j=d(.0015); a=d(.3364); t=d(.969); s=1-2*e
M=lambda v:1+j/(1-v)
ma=M(a); mb=ma/R**2
A=lambda v,m:2*ma-(mb-v)*m/(v-a)
g=A(t,M(t))-M(t)
r=2-A(s,3)
assert d(1.005)/d(.995)<d(1.018)
assert d(1.016)*d(.0035)<d(.002)*2*d(.9965)
assert d(.9965)*d(.0035)>d(.003)
assert d(.005)*d(.995)>d(.003)
assert g>d(.9008)>0 and r<d(.0067)
h1=d(10.24)
B=d('3.065')*3*mb-2
assert B<d(7.22) and (B+2)/g<h1
W=ma+(2*a+4*e)*(ma*d(1.065)+(mb-s)*3/(s-a)+3)
assert W<4
b=d(7.22)+d(.0067)*h1
F1=u*b+(u*h1-2*b+u)**2/(8*h1)+d(1.0001)
L1=1-(2+u*h1*(1+3/(s-a))+u)*E
assert 9/R**2+2<d(11.01)
assert 6*u/R**2+2*u<d(16.02)
assert 1/R<d(1.0001)
assert F1<d(16.36) and L1>d(.9941)
C=(d(.992)*u+d(1.018)*d(16.36))/d(.9941)
print([float(x) for x in (g,r,B,h1,F1,L1,C)])
assert C<d(18.76)

