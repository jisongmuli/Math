"""Constructive proof of note 14. Return None exactly for a canonical obstruction."""
from itertools import accumulate, permutations, combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'2026-12-12_全阶续推与反例约束'))
from verify_integer import jump

def tight(A,forbidden):
    A=sorted(A);S=sum(A);n=len(A)
    F={x for x in forbidden if 0<x<S}
    assert len(set(A))==n and all(x>0 and x%2 for x in A)
    def check(P):
        assert sorted(P)==A and F.isdisjoint(list(accumulate(P))[:-1])
        return P
    def safe(P):
        return F.isdisjoint(list(accumulate(P))[:-1])
    if n<=3:
        for P in permutations(A):
            if safe(P):return check(list(P))
        return None
    # Disjoint pairs covering all forbidden cuts. Greedy except possibly at S-1.
    starts=[]
    for x in sorted(F):
        if starts and x<=starts[-1]+1:continue
        starts.append(x)
    if starts and starts[-1]==S-1:
        i=len(starts)-1
        while i and starts[i]==starts[i-1]+2:i-=1
        for j in range(i,len(starts)):starts[j]-=1
    assert len(starts)<=n-1 and (not starts or starts[0]>=1)
    pairs=[(x,x+1) for x in starts]
    if len(starts)<n-1 or A[0]>1:
        return check(jump(A,pairs,c=2 if A[0]==1 else 1))
    H=set(x for pair in pairs for x in pair)
    L={y for a in A if a>1 for y in (a,a+1)}
    if F==L or F=={S-x for x in L}:return None
    if H==L or H=={S-x for x in L}:
        rev=H!=L
        x=min(L-({S-i for i in F} if rev else F))
        pre=[x] if x%2 else [1,x-1]
        out=pre+sorted(set(A)-set(pre),reverse=True)
        return check(out[::-1] if rev else out)
    M=A[-1];B=A[:-1]
    for rev in (False,True):
        G={S-i for i in H} if rev else H
        left=min(G)
        if M not in G or M<=left+1:
            P=tight(B,{x-M for x in G if x>left+1})
            if P is not None:
                out=[M]+P
                bad=[j for j,x in enumerate(list(accumulate(out))[:-1]) if x in G]
                if bad:
                    i=max(bad)+1
                    out[i],out[0]=out[0],out[i]
                return check(out[::-1] if rev else out)
        else:
            for a in B:
                if a in G or M+a in G:continue
                P=tight([x for x in B if x!=a],{x-M-a for x in G if x>M+a})
                if P is not None:
                    out=[a,M]+P
                    return check(out[::-1] if rev else out)
    # Sections 4 and 6 give a short prefix jumping beyond the final forbidden cut.
    for rev in (False,True):
        G={S-i for i in H} if rev else H
        bound=max(G)
        for m in range(1,min(n,4)+1):
            for pre in permutations(A,m):
                if sum(pre)>bound and G.isdisjoint(accumulate(pre)):
                    out=list(pre)+sorted(set(A)-set(pre))
                    return check(out[::-1] if rev else out)
    raise AssertionError((A,F))

if __name__=='__main__':
    tables=cases=blocked=0
    for n in range(3,7):
        for tail in combinations(range(3,16,2),n-1):
            A=(1,)+tail
            S=sum(A)
            L={y for a in tail for y in (a,a+1)}
            tables+=1
            # Independently search all potential disjoint obstructions by branching
            # on one explicit surviving order and hitting one of its cuts.
            sums=[sum(a for i,a in enumerate(A) if (1<<i)&mask) for mask in range(1<<n)]
            def survivor(F):
                live=[None]*(1<<n);live[0]=()
                for mask,total in enumerate(sums):
                    if live[mask] is None:continue
                    for i,a in enumerate(A):
                        if mask&(1<<i) or total+a in F:continue
                        nxt=mask|(1<<i)
                        if live[nxt] is None:
                            live[nxt]=live[mask]+(total+a,)
                            if nxt==len(live)-1:return live[nxt][:-1]
                return None
            stack=[frozenset()];seen=set();bad=set()
            while stack:
                F=stack.pop()
                if F in seen:continue
                seen.add(F)
                P=survivor(F)
                cases+=1
                if P is None:bad.add(F)
                if P is None or (len(F)==2*(n-1) and (cases%23==0 or n<=4)):
                    assert (tight(A,F) is None)==(P is None)
                if P is not None and len(F)<2*(n-1):
                    for v in P:
                        for a in (v-1,v):
                            if a>=1 and a+1<S and a not in F and a+1 not in F:
                                stack.append(F|{a,a+1})
            assert bad=={frozenset(L),frozenset(S-x for x in L)}
            blocked+=len(bad)
    print('14: odd tables, obstacle-search nodes, actual obstructions:',tables,cases,blocked)
