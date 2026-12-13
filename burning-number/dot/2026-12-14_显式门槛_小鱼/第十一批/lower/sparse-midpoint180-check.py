"""有理复算 sparse-midpoint180.md；只依赖 Python 3 标准库。"""
from fractions import Fraction as F

a, e, D, m, cap, u, y, b = map(F,['.0613','.000180','.03875','.013','.0432','.008331','25.72','2.45'])
t = (1-e)/147 - F(2,3*10**8)
assert D**2 > 4*(F('2.082')*e+F(1,10**8))
assert a- F('2.0005')*e/t> F('.008357')>u+4*y/10**8
assert (F('.870')-25*t)/(4*t)>F('25.728')>y
assert a > F('1.525')*D and 2*a>F('3.05')*D
assert 2*a+F('5.6')*D<F('.340')
assert 4*F('.340')+8*a < 2-b*D
def qmin(p,q,r,l,h):
    x = h if not p else min(h,max(l,-q/(2*p)))
    return p*x*x+q*x+r
for slope in (F('.8625'),F('2.5')/3):
    assert qmin(y,-slope,u,0,D)>0 and cap>slope*D
for j,l in [(16,F(0)),(15,F('.006')),(14,F('.010'))]:
    assert qmin(j*y,-b,j*u-2*a,l,D)>0 and j*cap>2*a+b*D
for r,h in [(15,F('.006')),(14,F('.010')),(13,m)]:
    assert 2*r*a+F('21.65')*h<2
assert 4*(2*a+F('5.6')*m)+8*a+F('10.45')*m<2
for l,h,beta,fr,fc in [(F(0),m,F('1.5'),F('.01333'),F('.59227')),(m,D,b,F('.01110'),F('.29481'))]:
    v=[]
    for j in range(2,16):
        n=j-2
        S=n*(j+3)//2
        q=-(F('6.825')+beta*n)
        r=1-(5+2*n)*a
        v.append((qmin(S*y,q,r+S*u,l,h), r+S*cap+q*h))
    lower=min(x for x,_ in v),min(z for _,z in v)
    assert lower[0]>fr and lower[1]>fc
    print('beta =',beta, 'minima =', lower)
print('OK')

