"""If any row has more than K positive tickets, put it last and test every remainder."""
from itertools import combinations_with_replacement
from abstract_search import feasible


def long_row(K):
    limit = 2*K*K - (2+K*(K+1))
    types = [(0,())]
    for n in range(1,K+1):
        for row in combinations_with_replacement(range(1,K),n):
            fee = 2*row[0]+sum(K+v for v in row[1:])
            if fee <= limit:
                types.append((fee,row))
    types.sort()
    def visit(cost,rows,index):
        if len(rows)==K-1:
            if feasible(K,rows) is None:
                raise ArithmeticError((K,cost,rows))
            return 1
        total=0
        for j in range(index,len(types)):
            fee,row=types[j]
            if cost+fee*(K-1-len(rows))>limit:break
            total+=visit(cost+fee,rows+(row,),j)
        return total
    print('long-row remainders',K,limit,visit(0,(),0),flush=True)


if __name__=='__main__':
    for K in range(2,8):long_row(K)
