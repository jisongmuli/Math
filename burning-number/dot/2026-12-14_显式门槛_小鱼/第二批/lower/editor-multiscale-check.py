from fractions import Fraction as F
def f(v): return F(str(v))
def vec(*v): return tuple(map(f,v))
def display(*args): print(*(round(float(x),13) for x in args))
tau,c=vec(.64,1.065); cap=2+c
assert c>=1 and 2*tau>c and tau*(c-c*c/4)>F(1,2)
assert tau/2+tau*tau/(2*(1+tau))>tau-tau*tau/2
b=f(.85)
assert (b-tau)*tau+tau**3/2<tau*(tau-tau*tau/2)
assert tau-tau*tau/2-tau*tau/(2*(1+tau))<tau*(b-b*b/2)
e=f(.000017); k=5*10**10; E=e+F(1,k); R=1-e; u=f(2.001)
assert 1/R**2-1<u*e
assert f(.0036)+2*e<f(.003635)<f(.004)*(1-f(.004)-2*e)
assert f(.9959)<1-f(.004)-2*e
assert f(.062)/f(1.79)+4*e<f(.035)
assert f(1.001)/(R-f(.235)/2)<f(1.135)
assert f(1.562)*f(.002)+f(4.09)*e<f(.0032)
assert f(1.001)/(R-f(.0032)/2)<f(1.003)
for row in [(.035,4,.282,.87,12,59,51.6,.9958,57.5,.0011),
            (.0011,3,.336,.973,7.5,20.2,32.22,.9983,37.2,.00070),
            (.00070,3,.335,.979,7.5,19.75,32.04,.9984,36.95,None)]:
 j,p,a,t,lam,h,F0,L0,C=vec(*row[:-1])
 ma=1+j/(R-a);mt=1+j/(R-t);cut=1+j/((p-2)*a/2-e)
 assert cut<p*a and p>=3 and (p-2)*a<2
 s=1-lam*e;P=2*lam/(lam-1)
 assert a<=(1-tau)*min(t,s) and min(t,s)-a>F(1,2)
 B=cap*ma*p
 A=lambda r,m:2*ma-(ma-r)*m/(r-a)
 W=lambda r,m:ma+2*a*(ma*c+(ma-r)*m/(r-a)+m)
 g=A(t,mt)-mt
 assert g>0 and W(t,mt)<4 and W(s,P)<4
 assert min(lam,h)>4
 assert max(mt,p*u,4/g,B*u/g)<h
 assert P-A(s,P)>0
 F1=(P-A(s,P))*h+B*u+lam+f(.001)
 assert lam/R**2<lam+f(.001)
 L1=1-(2+h+P*h/(s-a)+u)*E
 C1=(f(2.01)*u+f(1.025)*F0)/L0
 J=(C+f(3.01))*E
 display(cut,g,B*u/g,W(t,mt),W(s,P),F1,L1,C1,J)
 assert max(F1,P*p*u+lam+f(.001))<F0
 assert L1>L0
 assert C1<C and C*E/f(1.025)<f(.001)
 if row[-1]: assert J<f(row[-1])
 else: assert C+f(3.01)<40
assert 530*(f(2.682)*40+f(1.67))*E<1
print('multiscale: pass')
