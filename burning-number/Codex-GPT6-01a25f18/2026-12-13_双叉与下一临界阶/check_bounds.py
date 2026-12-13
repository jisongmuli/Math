"""Independent integer checks for 01--04. Requires z3-solver. No tree enumeration."""
from z3 import Ints, Solver, Not, And, Or, If, unsat

def verify(label, conditions, claim):
    solver = Solver()
    solver.add(*conditions, Not(claim))
    result = solver.check()
    if result != unsat:
        raise AssertionError((label, result, solver.model() if str(result) == 'sat' else ''))
    print("OK", label)

r,D,m,p,b,E,f,N,t,g,L = Ints("r D m p b E f N t g L")
base=[r>=132]
# Bounds are linear after replacing each unit of additional loss by its minimum.
verify("13 discounted edges",base, 1+(r-3)*(r+2)+273<r*r+r+5)
verify("4 discounted edges in the mixed case",base, 1+(r-2)*(r+2)+84<r*r+r+5)
verify("edge lower bound",base, 1+(r-1)*(r+2)<r*r+r+5)
rank=base+[D>=0, m>=0, D+m<=12, p>=1,p<=13,b>=0,b<=p,
           r-13<=E,E<=r,N==E-2*p-b,N%2==0,t==r/2,g==N/2+p]
verify("forest and rank margins",rank,And(N>=80,D+2*m+1+b<=38,N/2>D+2*m+1+b,
       g>=40,g<=t,t-g<=13,N/2-(t-g)>=27,2*(r+1-t)>=r+2))
A,H,R,j,P = Ints("A H R j P")
normal=base+[j>=1,j<=r/2,R==r+1-j,A>=0,A<=H,H<=r+2,P==If(A<=R,R,2*R-A),H>P]
verify("ordinary residual diameter",normal,H-P-1+2*(r+2-H)<=2*j+1)
verify("two-step mixed end",normal[:-1],r+3-P<=2*j+3)
verify("first low labels",normal+[j==1],Or(r+2-P<=3,And(A==r+2,H==r+2,P==r-2)))
Z,B,e = Ints("Z B e")
cross=base+[j>=6,j<=27,R==r+1-j,A>=r-3,A<=r,B==2*r+1-A,P==2*R-A]
verify("pair heights and capacity",cross,And(R<=A,P>=r-52,B-P==2*j-1,2*R>=r+9,P>=21))
verify("all side points outside a forbidden interval",cross+[Z>=0,e>=0,e<=Z,Z<=H,H<=B,
       Or(2*j<Z-e+2,2*j>Z+e+1)],Or(H-Z+e<=P,And(Z-(j-1)+e<=j-1,(j-1)-Z+e<=j-1)))
d,q,h,u,v = Ints("d q h u v")
verify("pruning subsegment", [r>=11,h>=0,h<=r-4,d==2*r-2*h],d+h+1>=r+5)
# Two different contacts have distance >= 2r+1 before cuts.
verify("two double cuts: shift all",[r>=11,d>=2*r+1],d-4>2*(r-2))
verify("zero label transfer",[r>=11,d>=2*r+2],d-5>2*(r-2))
verify("one single and one double",[r>=11,d>=2*r+1],d-4>2*(r-2))
# 01. Grouped level lower bounds on the number of edges spanned by three choices.
i=Ints('i')[0]
verify("depth classes",[q>=2,L==q+1,i>=0,i<=1,h==(q+2+i)/2],
       And(2*L+1>2*q+1+i,L+2*h>2*q+1+i))
# 02, moving the quotient-root responsibility. x is the true distance to w.
x,y,M,H = Ints("x y M H")
old=[r>=2,0<=q,q<r,t>=0,t<=q,H>=0,d>=1,d+2*H<=2*r,
     x>=0,y>=0,x+y<=2*r,M==2*q-t+1]
verify("02 special center retains a suffix",old+[x>t],And(y+t+1<=2*r,2*(t+1)<=2*r))
verify("02 ordinary center with small t",old+[t<H],d+(t+1)+H<=2*r)
verify("02 ordinary center changes side",old+[t>=H,x>2*q-t],
       And(y+M<=2*r,M+t+1<=2*r,2*q-t+H<=2*q))
# 05, aggregate term t^2 is an arbitrary common budget K.
K,li,lj,di,dj,ui,uj=Ints("K li lj di dj ui uj")
verify("05 displacement at simultaneous insertions",
       [r>=3,K>=0,ui>=0,uj>=0,ui+uj<=K,d>=2*r-3+di+dj+li+lj+K],
       d-di-dj-li-lj-ui-uj>2*(r-2))
c,wt,a,b0 = Ints("c wt a b0")
verify("05 permitted missing label", [c>=5,r>=3*c, a>=b0,a+b0>=2*r+1,
       a<=r+c-3,b0<=wt,wt<=r+c-3,t==wt+a-2*r-1],And(t>=0,t<=2*c-7,t<=r-2))
verify("05 early side obstruction", [c>=5,a<=r+c-3,d+wt<=r+c-3,wt>=2*r-a+1-j],
       d<=j+2*c-7)
print("Arithmetic only. Structural lemmas and all combinatorial constructions require the written proofs.")
