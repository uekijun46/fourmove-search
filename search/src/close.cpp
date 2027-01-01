// close START cap threads maxsec maxmillion [sl [LIST]] : breadth-first closure under all 4-moves (k>=0) and re-routings (same moves as night.cpp mink=0 sl=1), diagrams with <=cap crossings
#include "eng5.hpp"
#include <thread>
#include <mutex>
#include <atomic>
typedef vector<u8> B;
int main(int c,char**v){if(c<6)return 9;ifstream f(v[1]);D x=rd(f);int cap=atoi(v[2]),T=atoi(v[3]);double ms=atof(v[4]);size_t mx=atof(v[5])*1e6;int sl=c>6?atoi(v[6]):1;const int SH=256;
 static unordered_set<H,HH> S[SH];static mutex M[SH];int W=4*cap+1;atomic<size_t>tot(0);atomic<bool>stop(false);atomic<long>cn[MX+1];for(auto&z:cn)z=0;auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 auto add=[&](D y,B&out){basic(y);if(y.n>cap)return;y=canon(y);H h=hsh(y);int s=h.b>>56;{lock_guard<mutex>l(M[s]);if(!S[s].insert(h).second)return;}cn[y.n]++;if(++tot>mx)stop=true;size_t o=out.size();out.resize(o+W);out[o]=y.n;memcpy(&out[o+1],y.a,4*y.n);};
 B cur;add(x,cur);size_t ex=0;int lv=0;
 while(!cur.empty()&&!stop){size_t N=cur.size()/W;atomic<size_t>nx(0);vector<B>out(T);vector<thread>th;atomic<size_t>dn(0);
  for(int t=0;t<T;t++)th.emplace_back([&,t]{while(!stop){size_t a=nx.fetch_add(64);if(a>=N)break;for(size_t i=a;i<min(N,a+64);i++){D y;y.n=cur[i*W];memcpy(y.a,&cur[i*W+1],4*y.n);passes(y,99,[&](const D&w){add(w,out[t]);},sl);moves(y,[&](const D&w,int,int,int,int){add(w,out[t]);});dn++;}if(el()>ms)stop=true;}});
  for(auto&t:th)t.join();ex+=dn;B n;for(auto&o:out){n.insert(n.end(),o.begin(),o.end());B().swap(o);}cur.swap(n);printf("level %d expanded %zu states %zu t %.0f\n",++lv,ex,(size_t)tot,el());fflush(stdout);}
 if(c>7){ifstream g(v[7]);int in=0,all=0;while(true){g>>ws;if(g.peek()==EOF)break;D y=rd(g);basic(y);y=canon(y);H h=hsh(y);all++;in+=S[h.b>>56].count(h);}printf("diagrams of the list inside: %d of %d\n",in,all);}
 int b=0;while(b<MX&&!cn[b])b++;printf("%s cap %d best %d states %zu expanded %zu t %.0f |",stop?"NOT FINISHED":"CLOSED",cap,b,(size_t)tot,ex,el());for(int i=0;i<=MX;i++)if(cn[i])printf(" %d:%ld",i,(long)cn[i]);puts("");return stop;}
