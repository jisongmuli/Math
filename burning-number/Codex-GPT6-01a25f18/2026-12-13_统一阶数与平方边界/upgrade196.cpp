// Adapted from the provided Dot-Business 03/38 verify38.cpp. Conditional reduction at n=196.
#include <algorithm>
#include <atomic>
#include <map>
#include <tuple>
#include <sstream>
#include <unordered_map>
#include <cstring>
#include <cstdlib>
#include <string>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <numeric>
#include <vector>
#include <ctime>
using namespace std;
int target;
constexpr int K=14, N=(1<<K), M=N-1, LIM=98;
using I=int8_t; using Row=array<I,N>; using Rows=vector<Row>;
Rows F[LIM+1],G[LIM+1]; Row low,high;
vector<int> quick[LIM+1];
void chk(bool x,const char* msg){if(!x)throw runtime_error(msg);}
unsigned num(ifstream& f){unsigned char v[4];f.read((char*)v,4);chk((bool)f,"truncated");return unsigned(v[0])<<24|unsigned(v[1])<<16|unsigned(v[2])<<8|unsigned(v[3]);}
void read(ifstream& f,Rows& R){
  unsigned n=num(f);chk(n<100000,"length");R.resize(n);
  for(Row& a:R){f.read((char*)a.data(),N);chk((bool)f,"short row");
    for(int s=0;s<N;s++)chk(a[s]>=low[s]&&a[s]<=high[s],"range");}
}
inline I combine(I a,I b){return (a+b<0)?min(a,b):max(a,b);}
inline I one(const Row& a,const Row& b,int s){
  I h=high[s];int t=s;
  while(1){I u=combine(a[t],b[s-t]);h=min(h,u);if(h==low[s]||!t)return h;t=(t-1)&s;}
}
bool peel(const Row& a,int e){
  for(int h=K-1;h>0 && target-e<=h*h;--h) if(a[N-(1<<h)]<0)return true;
  return false;
}
bool peel(const Row& a,const Row& b,int e){
  for(int h=K-1;h>0 && target-e<=h*h;--h)if(one(a,b,N-(1<<h))<0)return true;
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

using U=uint64_t;
int cost[N],base;
constexpr int D=2*K+1;
struct Table {
 int x,n,w;
 vector<U> bits;
 array<int,N> order;
 void init(int X){
   x=X;n=F[x].size();w=(n+63)/64;
   bits.assign((size_t)N*D*w,0);
   for(int s=0;s<N;s++)for(int i=0;i<n;i++){
     for(int j=0;j<K-F[x][i][s];j++)bits[(s*D+j)*w+(i>>6)]|=U(1)<<(i&63);
   }
   iota(order.begin(),order.end(),0);
   stable_sort(order.begin(),order.end(),[&](int a,int b){return abs(cost[a]*2-2*x-1)<abs(cost[b]*2-2*x-1);});
 }
 bool test(const Row& a,const Row* b,U *pending)const{
   if(!w)return true;
   fill_n(pending,w,~U(0));if(n&63)pending[w-1]=(U(1)<<(n&63))-1;
   for(int s:order){
     I y=b?one(a,*b,M^s):a[M^s];
     const U* q=bits.data()+(s*D+y+K)*w;
     U any=0;
     for(int i=0;i<w;++i){pending[i]&=~q[i];any|=pending[i];}
     if(!any)return true;
   }
   return false;
 }
} tabs[LIM+1];
Row joined(const Row& a,const Row& b){Row r;for(int s=0;s<N;s++)r[s]=one(a,b,s);return r;}


#include <set>
using Shape=vector<int>;using Sig=Shape;
constexpr int E=98, W=(1<<(K-1));
constexpr int LEFT=98;
bool banned[E+1]={};
int cheap[E+1];
vector<int> opts[E+1][W];
int8_t memo[K+1][W];
int ee[K+1],mincosts[K+1];
long long loops=0,recalled=0;

void pre(){
 for(int e=K;e<=LEFT;e++)if(!banned[e]){
   vector<int> seeds;
   bool good[W]={};
   if(F[e-1].empty())continue;
   for(int s=0;s<W;s++){
     good[s]=true;
     for(auto& row:F[e-1])if(row[s]>K-2){good[s]=false;break;}
     if(!good[s])continue;
     bool min=true;
     for(int t=s;t;t&=t-1)if(good[s-(t&-t)])min=false;
     if(min)seeds.push_back(s);
   }
   sort(seeds.begin(),seeds.end(),[](int a,int b){return cost[a]<cost[b];});
   if(seeds.empty())continue;
   cheap[e]=cost[seeds[0]];
   for(int s:seeds){
     for(int w=(W-1)^s;;w=(w-1)&((W-1)^s)){
        opts[e][s|w].push_back(s);
        if(!w)break;
     }
   }
 }
}
bool fit(int n,int w){
 if(n<1||n>K||w<0||w>=W)throw runtime_error("mask bounds");
 if(cost[w]<mincosts[n])return false;
 if(n==1)return !opts[ee[1]][w].empty();
 auto& answer=memo[n][w];
 if(answer>=0){recalled++;return answer;}
 loops++;
 for(int s:opts[ee[n]][w]){
   if(cost[s]>cost[w]-mincosts[n-1])break;
   if(fit(n-1,w-s)){answer=1;return true;}
 }
 answer=0;return false;
}
Row straight[E+1],shallow[2*K];
Rows cant[E+1];
vector<int> code[E+1];
#include "universal.h"
void strengthen(Row &r,int e,bool single){
 for(int s=1;s<N;++s){
     if(single && universe[s]>=e)r[s]=min<int>(r[s],0);
     if(universe[s]>=e+1){
       int t=min(__builtin_ctz((unsigned)s),universe[s]-e-1);
       r[s]=min<int>(r[s],-t-1);
     }
 }
}
void setup(int start, int finish){
 for(int e=start;e<=finish;e++){
   straight[e].fill(-99);
   for(int v=0;v<int(F[e-1].size());v++){
     auto& a=F[e-1][v];if(peel(a,e))continue;auto b=grow(a);if(peel(b,e))continue;
     for(int j=0;j<N;j++)straight[e][j]=max(straight[e][j],b[j]);
     cant[e].push_back(b);code[e].push_back(v);
   }
   if(!cant[e].empty())strengthen(straight[e],e,true); if(e<=13)chk(straight[e][0]>=0,"short lift");
 }
 if(start>1)return;
 // Any collection of m short branches shares the same safe envelope.
 shallow[0]=low;
 for(int m=1;m<=26;m++){
   Row& a=shallow[m];a.fill(-99);
   for(int e=1;e<=min(m,K-1);e++){
      Row b=(e==m)?straight[e]:joined(shallow[m-e],straight[e]);
      for(int j=0;j<N;j++)a[j]=max(a[j],b[j]);
   }
   Row b;b.fill(-99);
   for(auto& f:F[m])for(int j=0;j<N;j++)b[j]=max(b[j],f[j]);
   for(int j=0;j<N;j++)a[j]=min(a[j],b[j]);
 }
}
map<Sig,Row> cache;
Row baseRow(const Sig& t){
 if(t.size()==1)return shallow[t[0]];
 auto it=cache.find(t);if(it!=cache.end())return it->second;
 Sig w(t.begin(),t.end()-1);
 Row a=(w.size()==1&&w[0]==0)?straight[t.back()]:joined(baseRow(w),straight[t.back()]);
 if(cache.size()<18000)cache.emplace(t,a);
 return a;
}
struct Check{
 vector<Row> mark;
 vector<vector<int>> allowed;
 int checks=0;
 bool test(const Sig& t,int rounds){
   int n=t.size();
   mark.push_back(shallow[t[0]]);allowed.emplace_back();
   for(int j=1;j<n;j++){
      mark.push_back(straight[t[j]]);
      allowed.emplace_back(cant[t[j]].size()); iota(allowed[j].begin(),allowed[j].end(),0);
   }
   vector<Row> pre(n);
   for(int it=0;it<rounds;it++){
     bool changed=false;
     pre[0]=mark[0]; 
     for(int j=1;j<n-1;j++){
       if(!it)pre[j]=baseRow(Sig(t.begin(),t.begin()+j+1));
       else pre[j]=joined(pre[j-1],mark[j]);
     }
     Row suf;
     for(int j=n-1;j>=1;j--){
       Row Q=j==n-1?pre[j-1]:(j==1&&!t[0])?suf:joined(pre[j-1],suf);
       int e=t[j];
       if(peel(Q,195-e))return true;
       U left[512];Row r=grow(Q);
       if(peel(Q,196-e)||peel(r,196-e)||tabs[e-1].test(r,nullptr,left))return true;
       checks++;
       auto& v=allowed[j];int num=0,sz=v.size();
       for(int i:v){int k=code[e][i];if((left[k>>6]>>(k&63))&1)v[num++]=i;}
       if(num==0)return true;
       if(num<sz){
          v.resize(num);
          Row b;b.fill(-99);
          for(int i:v)for(int s=0;s<N;s++)b[s]=max(b[s],cant[e][i][s]);
          if(b!=mark[j]){mark[j]=b;changed=true;}
       }
       if(j>1)suf=j==n-1?mark[j]:joined(suf,mark[j]);
     }
     if(!changed)break;
   }
   return false;
 }
};

// usage: terminal BASE SIGNATURES [ALTERNATIVE ANCHOR USE_DUPLICATE_ANCHOR]
int main(int argc,char**argv){
 chk(argc==3||argc==4,"arguments");target=196;
 for(int s=0;s<N;s++){low[s]=s?__builtin_clz((unsigned)s)-32:0; high[s]=s==M?0:32-__builtin_clz((unsigned)(M^s));}
 for(int s=1;s<N;s++)cost[s]=cost[s&(s-1)]+(2*__builtin_ctz((unsigned)s)+1);
 ifstream f(argv[1],ios::binary);chk(num(f)==K&&num(f)==97,"wrong header");
 for(int e=0;e<=97;e++){read(f,F[e]);read(f,G[e]);chk(F[e].size()<=32768,"table width");}
 chk(f.peek()==EOF,"extra input");
 setup(1,13);
 int anchor=0,dupl=0;
 if(argc==4){
  anchor=0;dupl=0;
  ifstream extra(argv[3],ios::binary);chk(num(extra)==K,"alt table");
  int top=num(extra);chk(0<top&&top<=97,"alt length");
  for(int e=0;e<=top;e++){
   Rows r,g;read(extra,r);read(extra,g);chk(r.size()<=32768,"table width");
   if(e>=13&&(anchor<0 ? e+1==-anchor : e+1!=anchor||dupl))F[e].swap(r);
  }
  chk(extra.peek()==EOF,"extra data");
 }
 setup(14,98);

  ifstream input(argv[2]); string l;
  map<Sig,Row> db;
  auto getRow = [&](auto&& self,Sig s)->const Row&{
    if(!s.size())return low;
    if(s.size()==1)return straight[s[0]];
    auto it=db.find(s);if(it!=db.end())return it->second;
    int v=s.back(); s.pop_back(); const Row& b=self(self,s);
    s.push_back(v);
    Row z=joined(b,straight[v]);int e=accumulate(s.begin(),s.end(),0);
    strengthen(z,e,false);
    return db.emplace(s,z).first->second;
  };
  int no=0,kept=0;
  while(getline(input,l)){
    istringstream h(l); Sig t; int x; while(h>>x)t.push_back(x);
    chk(t.size()>=3&&t.size()<=14&&t[0]>=0&&t[0]<=26&&accumulate(t.begin(),t.end(),0)==195,"sig");
    int n=t.size()-1;
    bool stop=t[0]+n>26;
    for(int j=1;j<=n;++j){
        chk(t[j]>=14&&t[j]<=98,"order");
        if(t[j]<=26&&t[j]+n-1>26)stop=true;
        if(cant[t[j]].empty())stop=true;
    }
    no++;
    if(stop)continue;
    Sig a(t.begin()+1,t.end()-2),b(t.end()-2,t.end());
    auto& A=getRow(getRow,a);
    auto& B=getRow(getRow,b);
    if(peel(A,accumulate(a.begin(),a.end(),0))||peel(B,b[0]+b[1]))continue;
    // The larger surplus must also reach every short branch.
    int extras=min(t[0],13);
    for(int s=0;s<N;s++)if(A[s]+B[M^s]<0 && min(A[s],B[M^s])< -extras){stop=true;break;}
    if(stop)continue;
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
    kept++;
    cout<<l<<'\n';
  }
  cerr<<"cases "<<no<<" kept "<<kept<<" groups "<<db.size()<<endl;
}
