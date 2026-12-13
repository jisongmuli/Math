"""Insert guarantees from universal spectra in each centroid branch before grouping."""
from pathlib import Path
import json
lp=Path('../../codex/proof')
jobs=[]
for name in ['certificate','extra']:
    jobs.extend(json.loads((lp/(name+'.json')).read_text(encoding='utf-8'))['tasks'])
for n,t in [(98,[0,1,2,4,6,9,11,12]),(99,[2,3,5,6,8,10,12]),(99,[2,4,5,6,8,9,12]),
            (99,[2,3,4,7,8,10,12]), (100,[0,1,3,5,6,9,10,12])]:
    jobs.append((n,sum(1<<j for j in t)))
v=[0]*(1<<14)
for row in jobs:
    if len(row)==2:
        n,s=row
        v[s]=max(v[s],n)
# Single radius, smaller squares and width one at a deleted leaf.
for j in range(14):v[1<<j]=2*j+1
for j in range(1,14):v[(1<<j)-1]=j*j
# Increase one radius, or give another ball to a leaf.
for mask in range(1,1<<14):
    for j in range(14):
        if mask>>j&1:
            v[mask]=max(v[mask],v[mask^(1<<j)]+1)
            if j and not mask>>(j-1)&1:
                v[mask]=max(v[mask],v[mask-(1<<(j-1))])
Path("universal.h").write_text('static const int universe[N]={'+','.join(map(str,v))+'};\n')
text=Path('pairs196.cpp').read_text()
text=text.replace('void setup(int start, int finish){','''#include "universal.h"
void strengthen(Row &r,int e,bool single){
 for(int s=1;s<N;++s){
     if(single && universe[s]>=e)r[s]=min<int>(r[s],0);
     if(universe[s]>=e+1){
       int t=min(__builtin_ctz((unsigned)s),universe[s]-e-1);
       r[s]=min<int>(r[s],-t-1);
     }
 }
}
void setup(int start, int finish){''')
text=text.replace('if(e<=13)chk','if(!cant[e].empty())strengthen(straight[e],e,true); if(e<=13)chk')
text=text.replace('s.push_back(v);return db.emplace(s,joined(b,straight[v])).first->second;', '''s.push_back(v);
    Row z=joined(b,straight[v]);int e=accumulate(s.begin(),s.end(),0);
    strengthen(z,e,false);
    return db.emplace(s,z).first->second;''')
text=text.replace('if(stop)continue;\n    kept++;','''if(stop)continue;
    if(t[0]>0 && t[0]<=13){
       auto testshort=[&](const Row& P,const Row& Q,int m){
          for(int sm=0;sm<N;sm++){
             if(sm>0 && universe[sm]<m+1)continue;
             if(!sm)continue;
             int r=N-1-sm;
             for(int a=r;;a=(a-1)&r){
                int u=combine(P[a],Q[r^a]);
                if(u<=0)return true;
                if(!a)break;
             }
          }
          return false;
       };
       if(testshort(A,B,t[0]))continue;
    }
    kept++;''')
Path('upgrade196.cpp').write_text(text,encoding='utf-8')
