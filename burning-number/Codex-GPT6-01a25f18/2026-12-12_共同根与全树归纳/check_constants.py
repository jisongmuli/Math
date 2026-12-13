"""Check only the numerical bounds in 02, using exact rational arithmetic."""
from fractions import Fraction as Q

def ten(n):
    return Q(10)**n

def main():
    k=10**200
    assert k<2**665
    eps=7*ten(-97)
    assert Q(10*665,10**100)<eps
    alpha=Q(1,64000)
    w=ten(-20)
    delta=25*ten(-17)
    assert alpha/3200000000>15*(2*w+delta)
    B=5*ten(60)
    gap=15*eps*B
    assert gap==525*ten(-37)
    assert 2*eps+41*gap<delta**2/8
    print("long diameter: integral surplus at least",float(delta**2/8-2*eps-41*gap))
    R=1-eps
    eta=5*ten(-18)
    theta=ten(-7)*eta**2
    tau=theta/1000
    assert tau>=40*eps
    H=280*sum(11200**j for j in range(4))
    assert H<4*10**14
    # exp(1)>2.718 follows from the first 7 Taylor terms
    assert Q(2718,1000)**103>1/tau
    fraction=tau/R**2/theta+(3+12*4*10**14*103)/(theta*B)
    assert fraction<Q(1,20)
    print("short diameter: kernel length bound",H,"weighted ratio at most",float(fraction))
    assert Q(99,200)*eta**2>(eta/100)**2+6*theta+2*eps
    assert (eta/100)*(1-eta/100)/2-2*eps-eta/10000>Q(4,1000)*eta>theta+theta/(eta/10000)
    xi=eta/100
    b=21*eta/1000
    assert 2*xi+200*theta<b
    assert Q(1,2)-3*xi/8>Q(11,200)+2*eps/(200*theta)
    assert (1+theta)/(R-Q(1,10)-b)<Q(6,5)
    assert 2-xi-11*theta-Q(6,5)>Q(7,10)
    for d in [0,b]:
        assert (1+theta)/(R-d-4*theta)<=1+2*(d+6*theta)
    assert min(R,(2-xi-b)/2)>1-eta/2
    loss=xi*(xi+b)/4+14*theta+2*eps+(b+6*theta)*(b+4*theta)
    assert loss<eta**2/500
    print("two branches: loss relative to eta^2 at most",float(loss/eta**2))
    assert Q(H,1)/B+2*fraction<Q(1,8)
    assert (Q(7,16)-Q(1,10))*theta*B-3>1
    ratio=61440512000000000*(Q(2,k)+2*eta)
    assert ratio<Q(615,1000)<1-Q(1,k)
    print("integer input: M*D/k at most",float(ratio))
    print("PASS")
if __name__=="__main__":
    main()
