// Adapted from the supplied Dot-Business 03/38 gen38.cpp. Single thread, order 196.
#include <immintrin.h>
#include <algorithm>
#include <map>
#include <string>
#include <cstdlib>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <numeric>
#include <vector>
#include <ctime>
double elapsed(){return double(clock())/CLOCKS_PER_SEC;}
using namespace std;
constexpr int K=14, N=(1<<K), M=N-1, LIM=98;
using I=int8_t; using Row=array<I,N>; using Rows=vector<Row>;
Rows F[LIM+1],G[LIM+1]; Row low,high;
vector<int> quick[LIM+1];
void chk(bool x,const char* msg){if(!x)throw runtime_error(msg);}
inline I combine(I a,I b){return (a+b<0)?min(a,b):max(a,b);}
inline I one(const Row& a,const Row& b,int s){
  I h=high[s];int t=s;
  while(1){I u=combine(a[t],b[s-t]);h=min(h,u);if(h==low[s]||!t)return h;t=(t-1)&s;}
}
bool peel(const Row& a,int e){
  for(int h=K-1;h>0 && 196-e<=h*h;--h) if(a[N-(1<<h)]<0)return true;
  return false;
}
bool peel(const Row& a,const Row& b,int e){
  for(int h=K-1;h>0 && 196-e<=h*h;--h)if(one(a,b,N-(1<<h))<0)return true;
  return false;
}
Row grow(const Row& a){
  Row z;
  for(int s=0;s<N;++s){
    I u=min<int>(high[s],1+a[s]);
    for(int t=s;t;t&=t-1){int b=t&-t;u=min(u,combine(a[s^b]+1,low[b]));}
    z[s]=u;
  }
  return z;
}

inline bool le(const Row& a,const Row& b){
 for(int s=0;s<N;s+=32){
   __m256i x=_mm256_loadu_si256((const __m256i*)(a.data()+s)),y=_mm256_loadu_si256((const __m256i*)(b.data()+s));
   if(_mm256_movemask_epi8(_mm256_cmpgt_epi8(x,y)))return false;
 }
 return true;
}
inline void upper(Row& a,const Row& b){
 for(int s=0;s<N;s+=32){
   __m256i x=_mm256_loadu_si256((const __m256i*)(a.data()+s)),y=_mm256_loadu_si256((const __m256i*)(b.data()+s));
   _mm256_storeu_si256((__m256i*)(a.data()+s),_mm256_max_epi8(x,y));
 }
}
bool ins(Rows& R,const Row& x,int e){
  auto& keys=quick[e];
  for(int l=(int)R.size()-1;l>=0;l--){
     auto& v=R[l]; if(v[0]<x[0])continue;
     bool ok=true;for(int s:keys)if(v[s]<x[s]){ok=false;break;}
     if(ok&&le(x,v))return false;
  }
  for(int l=(int)R.size()-1;l>=0;l--){
     auto& v=R[l]; if(v[0]>x[0])continue;
     bool ok=true;for(int s:keys)if(v[s]>x[s]){ok=false;break;}
     if(ok&&le(v,x)){if(l!=int(R.size())-1)R[l]=R.back();R.pop_back();}
  }
  R.push_back(x);return true;
}
void compress(Rows& R,int e){
  if(R.size()<15)return;
  auto& keys=quick[e]; map<unsigned long long,int> ids;
  Rows grouped;
  for(auto& a:R){
     unsigned long long h=a[0];
     for(int s:keys)h=h*31+a[s]+K;
     auto p=ids.emplace(h,(int)grouped.size());
     if(p.second)grouped.push_back(a);
     else upper(grouped[p.first->second],a);
  }
  R.clear();for(auto& a:grouped)ins(R,a,e);
}
inline bool within(const Row& a,const Row& b,int s,I target){
  if(high[s]<=target)return true;
  if(combine(a[s],b[0])<=target||combine(a[0],b[s])<=target)return true;
  for(int t=(s-1)&s;t;t=(t-1)&s)if(combine(a[t],b[s-t])<=target)return true;
  return false;
}
bool addpair(Rows& R,const Row& a,const Row& b,int e){
  int imp[N],z=0;
  Row know;know.fill(-99);
  imp[z++]=0;know[0]=one(a,b,0);
  for(int s:quick[e]){imp[z++]=s;know[s]=one(a,b,s);}
  for(int l=int(R.size())-1;l>=0;l--){
    auto& v=R[l];
    bool ok=true;for(int i=0;i<z;i++)if(know[imp[i]]>v[imp[i]]){ok=false;break;}
    if(!ok)continue;
    for(int s=0;s<N;s++){
       if(v[s]==high[s])continue;
       if(know[s]!=-99)continue;
       if(!within(a,b,s,v[s])){imp[z++]=s;know[s]=one(a,b,s);ok=false;break;}
    }
    if(ok)return false;
  }
  for(int s=0;s<N;s++)if(know[s]==-99)know[s]=one(a,b,s);
  return ins(R,know,e);
}
void number(ofstream& f,int n){for(int z=24;z>=0;z-=8)f.put((n>>z)&255);}
void write(ofstream& f,const Rows& a){number(f,a.size());for(auto& v:a)f.write((const char*)v.data(),N);}
int main(int argc,char**argv){
  if(argc!=5)return 1;
  bool banF[99]={},banG[99]={};
  ifstream bans(argv[4]);int a,b;
  while(bans>>a>>b){chk(1<=a&&a<=98&&b>=0&&b<=1,"ban");(b?banG:banF)[a]=true;}
  chk(bans.eof(),"bans");
  int from=1,wide=atoi(argv[2]),top=atoi(argv[3]);chk(top>=1&&top<=98,"top");
  for(int s=0;s<N;s++){
    low[s]=s?__builtin_clz((unsigned)s)-32:0;
    high[s]=s==M?0:32-__builtin_clz((unsigned)(M^s));
  }
  int cost[N]={};
  for(int s=1;s<N;s++)cost[s]=cost[s&(s-1)]+(2*__builtin_ctz((unsigned)s)+1);
  F[0].push_back(low);
  for(int e=0;e<=LIM;e++){
    int width=wide?wide:e<24?1:e<48?2:e<65?3:4;
    for(int s=M;s>0 && quick[e].size()<width;--s)if(cost[s]==e+1)quick[e].push_back(s);

  }
  ofstream out(argv[1],ios::binary);number(out,K);number(out,top);
  for(int e=0;e<from;e++){write(out,F[e]);write(out,G[e]);}
  long long glues=0;
  double start=elapsed();
  for(int e=from;e<=top;e++){
    if(banF[e]) {write(out,F[e]);write(out,G[e]);continue;}
    if(!banG[e])for(auto& a:F[e-1]){
      if(peel(a,e))continue;
      auto q=grow(a);if(peel(q,e))continue;
      ins(G[e],q,e);
    }
    compress(G[e],e);
    long long gs=0,active=0;
    vector<pair<int,int>> jobs;
    for(int j=1;2*j<=e;j++)if(j!=25&&e-j!=25)for(int i=0;i<(int)G[j].size();i++)jobs.emplace_back(j,i);
    vector<Rows> buffers(1,G[e]);
    for(int l=0;l<(int)jobs.size();l++){
      auto& buf=buffers[0];
      int j=jobs[l].first; const auto& b=G[j][jobs[l].second];
      for(auto& a:F[e-j]){
        gs++;
        if(peel(a,b,e))continue;
        if(addpair(buf,a,b,e)){active++;if(buf.size()>12000)throw runtime_error("generator safety cap");}
      }
    }
    F[e]=G[e];
    for(auto& buf:buffers)for(auto& row:buf)ins(F[e],row,e);
    int nf=F[e].size();compress(F[e],e);
    glues+=gs;
    write(out,F[e]);write(out,G[e]);out.flush();
    cout<<"e="<<e<<" F="<<F[e].size()<<" G="<<G[e].size()<<" exact="<<nf<<" glue="<<gs<<" inserted="<<active<<" sum="<<glues<<" seconds="<<(elapsed()-start)<<endl;
  }
}



