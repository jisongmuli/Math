"""Exact checks for cut-advance.md."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
base=run_path(str(Path(__file__).with_name('cut-time-check.py')))
g=base['g']; f=base['table'](398,7)[7]
theta=Q(1,5)
for i in range(40,61):
    e=Q(i,120);t=Q(g(i),120)
    assert e+t>=1
    if i>=57:
        assert 2*e-theta>=Q(3,4) and 3*e-2*theta>=1
    else:
        assert 2*t-theta>=Q(8,9) and 3*t-2*theta>=1
        assert e+t-theta>=Q(2,3)
print([int(2*x) for x in f[374:399]])
assert f[398]==51
assert max(Q(j,120)/f[373+j] for j in range(1,25))==Q(2,505)
tau=Q('1.311')/Q('46.5')
value=Q(374,120)+(Q(1,51)+Q(2,505))/tau
assert value<Q('3.952612')<1/Q('1.311')+Q(13,4)-Q('.0601')
B,C=Q('1.182'),Q('4.8610')
assert B/Q('.48999')+C*Q('.49')+Q(1,164000)<Q('4.795')
print('PASS, cost:',float(value),'coefficient:',float(B/Q('.48999')+C*Q('.49')+Q(1,164000)))
