"""Exact rational checks for sparse-warm180.md. Uses only the standard library."""
from fractions import Fraction
def f(x): return Fraction(str(x))
def ff(*xs): return tuple(map(f,xs))
def grid(i,m,base,lam):
    g=lambda j:base-2*j*lam
    assert g(max(i,m))>0
    return (f('4.002')/(i*m)+f('2.001')/i**2)/g(m)+sum(f('2.001')/g(j)*(Fraction(1,(j-1)**2)-Fraction(1,j*j)) for j in range(2,i+1))
L=300000000
emin,e,F=ff(.000065,.000180,2.0005)
assert (F*L+2/emin)/(L-960)<f('2.00061')
assert (1-(1-F*e)*f('.98')**2)/f('.02')<f('1.997292')
q=e*f('2.001')
assert 201*q==f('.07239618')
for u,a,G,d,t,limit in [
    [.017,.675,.639,.298,1.038,92],
    [92,.667,.631,.306,1.002,87],
    [87,.651,.614,.322,.934,78],
    [78,.620,.581,.352,.818,64],
    [64,.569,.526,.402,.662,48],
    [48,.502,.456,.468,.508,34],
    [34,.434,.384,.534,.387,25],
    [25,.383,.329,.584,.312,20],
    [20,.350,0,.617,0,11],
    [11,.278,0,.687,0,5.8],
]:
    u,a,G,d,t,limit=ff(u,a,G,d,t,limit)
    U=u if u<1 else u*e
    assert a>201*q and (a-201*q)**2>4*f('2.31')**2*U
    assert (1-a)**2>4*f('1.155')**2*U
    assert f('.06')<d<=(f('.98')-a)*(f('.98')-q)
    if G:
        s=1-G/2
        assert G**2>4*f('2.45')**2*U and s>a and s**2>4*f('2.25')**2*U
        assert t>=(G+201*q)/(2*s-a)
        g=(d-f('.06'))**2/(d-f('.06')+2*t*d)
        assert f('6.003')/g<limit
        print('coarse',float(U),float(f('6.003')/g))
    else:
        m=1-d
        for j in range(3):
            m=(U/f('.35')+f('3.65')*q+a*m)/(f('1.65')-2*a)
        lam,gmin,i=ff(.03752,.21187,3) if u==20 else ff(.01354,.31743,7)
        i=int(i)
        B=d-f('.18')
        assert m<lam and B-2*i*lam>gmin
        value=grid(i,1,B,lam)
        assert value<limit
        print('inner',float(m),float(value))
for ee,u,b,a,g,P,r0,lam,gmin,top,i,m in [
    [.000180,5.8,410,.454,.159,.46,.915,.00493,.27665,2.14,70,45],
    [.000180,2.14,520,.470,.097,.48,.95,.00267,.44188,2.082,100,50],
    [.000150,2.1,630,.470,.088,.47,.95,.00215,.55025,2.067,100,50],
]:
    ee,u,a,g,P,r0,lam,gmin,top=ff(ee,u,a,g,P,r0,lam,gmin,top)
    q=ee*f('2.001')
    Db=q*(2*b+1)
    U=ee*u
    assert a>Db and (a-Db)**2>4*U*f('2.31')**2
    assert (1-a)**2>4*U*f('1.155')**2
    assert g*g>=4*U*f('2.45')**2 and P>=g+Db
    D=(f('.98')-a)*(1-Fraction(2,b)-q)*b
    r=r0*D/(D+r0)
    assert D>214 and r>f('.91') and r>2*a and r*r>4*U*f('2.25')**2
    assert r0+g/2<1 and r*f('4.5')>4 and r0*f('1.5')<2
    z=(U/f('.35')+f('3.65')*q+(2*a+4*P)*q+g*(6*g/b+2*q))/(f('1.65')-3*g)
    B=1-(10+8*g)/b-2*q-lam
    assert z<lam and B-2*i*lam>gmin
    val=grid(i,m,B,lam)
    assert val<top
    print('fine',b,float(z),float(val))
print('PASS')

