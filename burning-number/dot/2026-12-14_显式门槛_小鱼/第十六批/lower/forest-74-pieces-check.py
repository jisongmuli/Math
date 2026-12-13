from fractions import Fraction as F
e,eta,A=map(F,('.000300','.000161','.1855'))
q,u=F('2.0005')*e,F('2.18')*e
assert eta>=2*F('.00008001')
assert (1-e)/74-eta>F('.01334')
assert (F('.0202')-F(1,74))*(1-e)-eta>F('.00652')
assert F('.056')-F('1e-8')>F('.05599') and F('.18551')-F('1e-8')>A
assert 2*F('.05599')+6*F('.05104')<F('.42')
assert 2-3*F('.42')-2*F('.05599')-F('.05104')>F('.57')
assert (1-(1-q)*F('.976')**2)/F('.024')<2
assert q/F('.06006')<F('.010')
x=F('.010')+eta
d=(F('.976')-A)*(1-q-2*x)
h=(u/F('.35')+F('3.65')*q+A*(1-d))/(F('1.65')-2*A)
G={j:d-(14+3*A)*x-2*j*h for j in range(2,6)}
H=1/(F(3,25)/G[5]+sum((F(1,(j-1)**2)-F(1,j*j))/G[j] for j in G))
assert G[5]>F('.26647') and H>F('.38877')
print('G5,H:',float(G[5]),float(H))
C=F('.38');D=F('.0512');t=F('.00652')
assert 4*(u+F('1e-8'))<D**2
for m,micro in enumerate((40,2523,334,56,36,66,106,146)):
    a,b=F(0),F('2.45')
    if m:
        a,b=2*((2*m+1)*A-1)/(m*(m+1)),2*(m*b+F('1.225'))/(m*(m+1))
    assert A-a-b*D>=F('.06006')
    z=min(D,2*t*b/C)
    margin=(A-a-b*z)*t+C*(z*z/4-F('1e-8'))-q
    assert margin>F(micro,10**6)
    print(m,float(margin))

