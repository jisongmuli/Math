// Based on Dot-Business, 04/58_fast_choice.cpp in the supplied archive.
// One or two alternative spectra. KM2=0 adds just the empty, always unsuccessful table.
// Each run checks a single order by centroid decomposition. See the accompanying proof.
#include <array>
#include <cstdio>
#include <vector>
#include <cstdint>
#include <algorithm>
#include <ctime>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <initializer_list>
using namespace std;
#ifndef KM
#define KM 6
#endif
#ifndef KM2
#define KM2 0
#endif
static_assert(KM2>=0 && KM>=KM2 && KM<=8);
constexpr int K=KM,K2=KM2,A=1<<K,B2=1<<K2,N=A+B2,L=86;
int offset(int s){return s<A?0:A;}
int comp(int s){return s<A?A-1-s:2*A+B2-1-s;}
using I=int8_t;
using R=array<I,N>;
using V=vector<R>;
int t; int lo[N],hi[N],cost[N],ax[K+K2];
V F[L+1],G[L+1];
long long ops=0,hits=0;
double sec(){return double(clock())/CLOCKS_PER_SEC;}
int mix(int a,int b){return a+b>=0?max(a,b):min(a,b);}
R grow(R const& a){
 R x;
 for(int s=0;s<N;s++){int h=min(hi[s],1+a[s]);for(int j=s-offset(s);j;j&=j-1){int b=j&-j;h=min(h,mix(1+a[s^b],lo[b+offset(s)]));}x[s]=h;}
 return x;
}
R joinr(R const&a,R const&b){
 R x;
 for(int s=0;s<N;s++){int h=hi[s];for(int j=s-offset(s);;j=(j-1)&(s-offset(s))){h=min(h,mix(a[s^j],b[j+offset(s)]));if(!j||h==lo[s])break;}x[s]=h;}
 return x;
}
bool dom(R const&a,R const&b){
 for(int s=0;s<N;s++)if(a[s]<b[s])return false;
 return true;
}
using Word=uint64_t;
constexpr int RMAX=14;
static_assert(K>=1);
#include <memory>
constexpr int BWORDS=32,BS=64*BWORDS;
using BlockBits=array<Word,BWORDS>;
struct Block {
  int n=0;
  BlockBits have{};
  vector<int> vacant;
  R rows[BS]{};
  BlockBits bucket[N][RMAX*2+1]{}; // live row values >= -RMAX+q; initially absent
  bool full(){return n==BS&&vacant.empty();}
  void add(const R&a){
    bool fresh=vacant.empty();
    int t=fresh?n++:vacant.back();if(!fresh)vacant.pop_back();
    Word flag=Word(1)<<(t&63);int j=t>>6;
    for(int s=0;s<N;s++){
      int old=fresh?-1:rows[t][s]+RMAX,v=a[s]+RMAX;
      for(int k=min(v,old)+1;k<=max(v,old);k++)bucket[s][k][j]^=flag;
    }
    rows[t]=a;have[j]|=flag;
  }
  template<bool deleting>
  bool filter(R const& a,const vector<int>& order){
    BlockBits live=have;
    for(int s:order){
      int off=a[s]+RMAX;
      if constexpr(deleting){if(a[s]==hi[s])continue;off++;}
      else if(a[s]==lo[s])continue;
      auto &v=bucket[s][off];int nlive=0;
      for(int j=0;j<BWORDS;j++){
        live[j]&=deleting?~v[j]:v[j];
        nlive+=__builtin_popcountll(live[j]);
      }
      if(!nlive)return false;
      if(nlive<=8)break;
    }
    for(int j=0;j<BWORDS;j++)for(Word q=live[j];q;q&=q-1){
      int t=j*64+__builtin_ctzll(q);
      if constexpr(deleting){
        if(dom(a,rows[t])){have[j]&=~(Word(1)<<(t&63));vacant.push_back(t);}
      }else if(dom(rows[t],a))return true;
    }
    return false;
  }
  void exportrows(V&v){
    for(int j=0;j<BWORDS;j++)for(Word q=have[j];q;q&=q-1)v.push_back(rows[64*j+__builtin_ctzll(q)]);
  }
};
struct Front{
  vector<unique_ptr<Block>> blocks;
  vector<int> order;
  Front(int e){
    for(int s=0;s<N;s++)order.push_back(s);
    stable_sort(order.begin(),order.end(),[e](int a,int b){return abs(2*cost[a]-2*e-1)<abs(2*cost[b]-2*e-1);});
  }
  void push(const R&a){
    ops++;
    for(auto& b:blocks)if(b->filter<false>(a,order))return;
    int q=-1;
    for(int i=blocks.size()-1;i>=0;i--){blocks[i]->filter<true>(a,order);if(!blocks[i]->full())q=i;}
    if(q<0){q=blocks.size();blocks.push_back(make_unique<Block>());}
    blocks[q]->add(a);hits++;
  }
  void emit(V&v){for(auto&b:blocks)b->exportrows(v);}
};
struct Tested {
 int x,m,wn;vector<Word> forbidden,live;vector<int> order;
 Tested(int x):x(x){
  m=F[x].size();wn=(m+63)/64;
  forbidden.assign((size_t)N*(2*RMAX+1)*wn,0);live.resize(wn);
  for(int s=0;s<N;s++){
   order.push_back(s);
   for(int i=0;i<m;i++)for(int d=-RMAX;d<=RMAX&&d+F[x][i][s]<0;d++)
    forbidden[(size_t(s)*(2*RMAX+1)+d+RMAX)*wn+(i>>6)]|=Word(1)<<(i&63);
  }
  stable_sort(order.begin(),order.end(),[&](int a,int b){return abs(2*cost[a]-2*x-1)<abs(2*cost[b]-2*x-1);});
 }
 bool pass(R const&c,R const*b=nullptr){
  fill(live.begin(),live.end(),~Word(0)); if(m&63)live.back()=(Word(1)<<(m&63))-1;
  for(int s: order){
   int h=comp(s);
   int d=c[h];
   if(b){d=hi[h];for(int j=h-offset(h);;j=(j-1)&(h-offset(h))){d=min(d,mix(c[h^j],b->at(j+offset(h))));if(j==0||d==lo[h])break;}}
   Word any=0;Word const* q=forbidden.data()+(size_t(s)*(2*RMAX+1)+d+RMAX)*wn;
   for(int i=0;i<wn;i++){live[i]&=~q[i];any|=live[i];}
   if(any==0)return true;
  }
  for(int i=0;i<m;i++)if(live[i>>6]>>(i&63)&1){cout<<"first left row="<<i<<endl;break;}
  return false;
 }
};
int main(int argc,char**argv){
 if(argc!=K+K2+2)return 111;
 t=atoi(argv[1]);for(int i=0;i<K+K2;i++)ax[i]=atoi(argv[2+i]); if(t>100||t<3||ax[0]<0||ax[K-1]>=RMAX||!is_sorted(ax,ax+K)||(K2>0&&(ax[K]<0||ax[K+K2-1]>=RMAX||!is_sorted(ax+K,ax+K+K2))))return 111;
 cout<<"n="<<t<<" spectrum="; for(auto x:ax)cout<<x<<",";cout<<endl;
 for(int s=1;s<N;s++)if(s!=A){int i=31-__builtin_clz(s-offset(s)),r=ax[i+(s<A?0:K)]; lo[s]=-1-r; hi[comp(s)]=1+r;cost[s]=cost[s^(1<<i)]+2*r+1;}
 R ini{};for(int s=0;s<N;s++)ini[s]=lo[s];F[0]={ini};int B=t/2;
 for(int e=1;e<=B;e++){
  Front front(e); for(auto&a:F[e-1])front.push(grow(a));
  front.emit(G[e]);
  for(int j=1;2*j<=e;j++)for(auto&b:G[j])for(auto&a:F[e-j])front.push(joinr(a,b));
  front.emit(F[e]);
  cout<<"e="<<e<<" F="<<F[e].size()<<" G="<<G[e].size()<<" ops="<<ops<<" hits="<<hits<<" time="<<sec()<<endl;
  
 }
 if(t>100||t<3||ax[0]<0||ax[K-1]>=RMAX||!is_sorted(ax,ax+K)||(K2>0&&(ax[K]<0||ax[K+K2-1]>=RMAX||!is_sorted(ax+K,ax+K+K2))))return 111;
 int m=t-1;long long cases=0;
 for(int x=m/2;x>=(m+2)/3;x--){
  int y=m-x;
  Tested tester(x);
  if(y<=B)for(auto&b:G[y]){cases+=F[x].size();if(!tester.pass(b)){cout<<"NO x="<<x<<" j="<<y<<endl;return 2;}}
  for(int j=max(1,y-x);2*j<=y;++j)for(auto&b:G[j])for(auto&c:F[y-j]){
   cases+=F[x].size();if(!tester.pass(c,&b)){cout<<"NO x="<<x<<" j="<<j<<endl;return 2;}
  }
  cout<<"x="<<x<<" cases="<<cases<<" time="<<sec()<<endl;
 }
 cout<<"PASS n="<<t<<" cases="<<cases<<endl;return 0;
}


