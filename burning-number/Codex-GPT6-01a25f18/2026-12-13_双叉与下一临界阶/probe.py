from local_search import *
def explore(near,guards):
    S,iz,iw=base(near)
    S.add(r>=15)
    S.set(timeout=2000)
    st=list(strategies(iz,iw))
    for cond in guards:
        S.push();S.add(cond)
        calls=0
        while True:
            ok=S.check()
            if ok!=sat:
                print(cond,ok,calls,flush=True);break
            m=S.model();calls+=1
            for lab,c in st:
                if is_true(m.eval(c,model_completion=True)):
                    S.add(Not(c))
                    break
            else:
                print(cond,'candidate',calls,[m[j] for j in vars0],flush=True);break
        S.pop()
if __name__=='__main__':
    for z in (True,False):
        print('near',z,flush=True)
        explore(z,[g==1,3*g+3<=r,2*g<=r,True])
