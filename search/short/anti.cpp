// antiparallel 4-moves only.  Per knot: stages down to a diagram with fewer crossings, breadth-first by number of 4-moves.
// anti LIST LIMIT EXTRA OUTDIR ; LIST lines: name one d1 n a...
#include "eng5.hpp"
#include <thread>
#include <mutex>
#include <atomic>
struct N1{D d;int par;short mv;u8 k,a,b;signed char s;};
static void ori(const D&x,bool*in){memset(in,0,4*MX);int d=0;do{int p=x.a[d];in[p]=true;d=opp(p);}while(d);}
static bool stage(const D&x,vector<N1>&PP,size_t lim,int extra){
 static const int S[][2]={{0,2},{1,2},{2,1},{3,1},{4,0},{5,0}};
 for(auto&q:S){if(q[0]>extra)break;int cap=x.n+q[0],mk=q[1];vector<N1>T;unordered_set<H,HH>seen;deque<int>Q;int gi=-1;
  auto add=[&](D y,int par,int mv,int k,int a,int b,int s){if(gi>=0)return;basic(y);if(y.n>cap)return;y=canon(y);if(!seen.insert(hsh(y)).second)return;T.push_back({y,par,(short)mv,(u8)k,(u8)a,(u8)b,(signed char)s});if(y.n<x.n){gi=T.size()-1;return;}if(k==9)Q.push_front(T.size()-1);else Q.push_back(T.size()-1);};
  add(x,-1,0,9,0,0,0);while(gi<0&&!Q.empty()&&T.size()<lim){int i=Q.front();Q.pop_front();D y=T[i].d;int m=T[i].mv;bool in[4*MX];ori(y,in);
   auto mv=[&](const D&w,int k,int a,int b,int s){if(in[a]==in[b])add(w,i,m+1,k,a,b,s);};if(mk>=1)moves1(y,mk,mv);else moves(y,mv);if(gi<0)passes(y,99,[&](const D&w){add(w,i,m,9,0,0,0);},q[0]?1:0);}
  if(gi>=0){vector<int>pp;for(int i=gi;i>=0;i=T[i].par)pp.push_back(i);reverse(pp.begin(),pp.end());for(size_t j=0;j<pp.size();j++){if(j==0&&!PP.empty())continue;PP.push_back(T[pp[j]]);}return true;}}
 return false;}
int main(int c,char**v){ifstream f(v[1]);size_t lim=atof(v[2]);int ex=atoi(v[3]);string od=v[4];struct J{string n;D d;};vector<J> L;string l;while(getline(f,l)){istringstream i(l);J j;int o,e;i>>j.n>>o>>e;if(!o)continue;j.d=rd(i);L.push_back(j);}
 atomic<size_t> q{0};mutex mu;map<int,int> ok,bad;map<int,int> hist;auto w=[&](){while(true){size_t i=q++;if(i>=L.size())return;vector<N1> P;D x=canon(L[i].d);bool g=true;D cur=x;while(cur.n>0){if(!stage(cur,P,lim,ex)){g=false;break;}cur=P.back().d;}
   int m=0;for(auto&p:P)m+=p.k<9;lock_guard<mutex> k(mu);if(g){ok[x.n]++;hist[m]++;ofstream o(od+"/"+L[i].n+".path");int mm=0;for(auto&p:P){if(p.k<9)mm++;o<<(int)p.k<<' '<<(int)p.a<<' '<<(int)p.b<<' '<<(int)p.s<<' '<<mm<<' '<<p.d.n;for(int j=0;j<4*p.d.n;j++)o<<' '<<(int)p.d.a[j];o<<"\n";}}
   else{bad[x.n]++;printf("STUCK %s %d at %d after %d :",L[i].n.c_str(),x.n,cur.n,m);for(int j=0;j<4*cur.n;j++)printf(" %d",cur.a[j]);puts("");fflush(stdout);}}};
 thread a(w),b(w);a.join();b.join();for(auto&p:ok)printf("solved %d: %d\n",p.first,p.second);for(auto&p:bad)printf("stuck %d: %d\n",p.first,p.second);printf("moves:");for(auto&p:hist)printf(" %d:%d",p.first,p.second);puts("");}
