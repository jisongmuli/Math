"""Exact rational checks for sparse-warm130.md. Uses only the standard library."""
from fractions import Fraction
def f(x): return Fraction(str(x))
def ff(*xs): return tuple(map(f,xs))
def grid(i,m,base,lam):
    g=lambda j:base-2*j*lam
    assert g(max(i,m))>0
    return (f('4.002')/(i*m)+f('2.001')/i**2)/g(m)+sum(f('2.001')/g(j)*(Fraction(1,(j-1)**2)-Fraction(1,j*j)) for j in range(2,i+1))
L=900000000
emin,e,F=ff(.000065,.000130,2.0005)
assert (F*L+2/emin)/(L-960)<f('2.000537')
assert (1-(1-F*e)*f('.984')**2)/f('.016')<f('1.999739')
q=e*f('2.001')
assert 201*q==f('.05228613')
for u,a,d0,x,limit in [
    [.014,.599,.05235,.623,94],
    [94,.564,.05328,.589,75],
    [75,.509,.05281,.535,54],
    [54,.440,.05291,.468,38],
    [38,.378,.05328,.407,17],
    [17,.270,.05281,.301,f(5.2)],
]:
    u,a,d0,x=ff(u,a,d0,x)
    U=u if u<1 else u*e
    assert a>d0>201*q and (a-d0)**2>4*f('2.31')**2*U
    assert (1-a)**2>4*f('1.155')**2*U
    assert x>=1-(f('.984')-a)*(f('.98')-q)
    if u not in [38,17]:
        g=(1-x-f('.06'))**2/(1+x-f('.06'))
        assert g>0 and f('6.003')/g<limit
        print('coarse',float(U),float(f('6.003')/g))
    else:
        m=x
        for j in range(3):
            m=(U/f('.35')+f('3.65')*q+a*m)/(f('1.65')-2*a)
        lam,gmin,top,i=ff(.05776,.18195,16.656,2) if u==38 else ff(.01286,.21035,5.102,12)
        i=int(i)
        B=1-x-f('.18')
        assert m<lam and B-2*i*lam>gmin
        value=grid(i,1,B,lam)
        assert value<top<limit
        print('inner',float(m),float(value))
for ee,u,b,a,g,P,r0,lam,gmin,top in [
    [.000130,5.2,620,.455,.128,.46,.93,.00304,.37065,2.081],
    [.000130,2.1,740,.470,.081,.47,.95,.00182,.61927,2.057],
    [.000115,2.1,830,.470,.077,.47,.95,.00160,.66514,2.050],
    [.000100,2.1,960,.470,.072,.46,.95,.00136,.71522,2.043],
]:
    ee,u,a,g,P,r0,lam,gmin,top=ff(ee,u,a,g,P,r0,lam,gmin,top)
    q=ee*f('2.001')
    Db=q*(2*b+1)
    U=ee*u
    assert a>Db and (a-Db)**2>4*U*f('2.31')**2
    assert (1-a)**2>4*U*f('1.155')**2
    assert g*g>=4*U*f('2.45')**2 and P>=g+Db
    D=(f('.984')-a)*(1-Fraction(2,b)-q)*b
    r=f('.925') if b==620 else f('.945')
    assert D>(326 if b==620 else 379) and r0*D/(D+r0)>r>2*a
    assert r0+g/2<1 and r*f('4.5')>4 and r0*f('1.5')<2
    z=(U/f('.35')+f('3.65')*q+(2*a+4*P)*q+g*(6*g/b+2*q))/(f('1.65')-3*g)
    B=1-(10+8*g)/b-2*q-lam
    assert z<lam and B-200*lam>gmin
    val=grid(100,50,B,lam)
    assert val<top
    print('fine',b,float(z),float(val))
print('PASS')
