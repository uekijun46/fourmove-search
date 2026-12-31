// distance table: nodes = knots (fingerprints) with a diagram of at most 14 crossings, edges = one 4-move.  dist TABLE M EX OUT
#include "fp.hpp"
#include <mutex>
#include <thread>
#include <atomic>
int main(int c,char**v){ifstream f(v[1]);int M=atoi(v[2]),EX=atoi(v[3]);vector<D> nd;unordered_map<u64,int> id;auto add=[&](const D&x,u64 h){auto r=id.emplace(h,(int)nd.size());if(r.second)nd.push_back(x);return r.first->second;};
 D u;u.n=0;add(u,1);string l;int dup=0;while(getline(f,l)){istringstream i(l);D x=rd(i);int s=nd.size();add(canon(x),fpr(x).a);if((int)nd.size()==s)dup++;}fprintf(stderr,"nodes %zu, same fingerprint %d\n",nd.size(),dup);
 mutex mu;vector<pair<int,int>> E;atomic<size_t> nx{1};time_t t0=time(0);nd.reserve(3000000);
 auto work=[&](){while(true){size_t i=nx++;D x;{lock_guard<mutex> g(mu);if(i>=nd.size()){return;}x=nd[i];}
   auto T=orbit(x,M,EX);unordered_set<H,HH> s;vector<pair<u64,D>> out;unordered_set<u64> got;for(auto&y:T)moves1(y,1,[&](const D&w0,int k,int,int,int){D w=w0;basic(w);if(w.n>MX-6)return;w=canon(w);if(!s.insert(hsh(w)).second)return;u64 h=fpr(w).a;if(got.insert(h).second)out.push_back({h,w});else if(w.n<=14)for(auto&o:out)if(o.first==h&&w.n<o.second.n)o.second=w;});
   lock_guard<mutex> g(mu);for(auto&o:out){auto z=id.find(o.first);int j=-1;if(z!=id.end())j=z->second;else if(o.second.n<=14&&nd.size()<2900000)j=add(o.second,o.first);if(j>=0)E.push_back({(int)i,j});}
   if(i%5000==0){fprintf(stderr,"%zu / %zu edges %zu t %ld\n",i,nd.size(),E.size(),time(0)-t0);}}};
 thread a(work),b(work);a.join();b.join();
 vector<vector<int>> G(nd.size());for(auto&e:E){G[e.first].push_back(e.second);G[e.second].push_back(e.first);}
 vector<int> d(nd.size(),99);deque<int> q{0};d[0]=0;while(q.size()){int i=q.front();q.pop_front();for(int j:G[i])if(d[j]==99){d[j]=d[i]+1;q.push_back(j);}}
 map<int,map<int,int>> h;for(size_t i=0;i<nd.size();i++)h[nd[i].n][d[i]]++;for(auto&a:h){printf("%d:",a.first);for(auto&b:a.second)printf(" %d:%d",b.first,b.second);puts("");}
 ofstream w(v[4]);vector<u64> fpv(nd.size());for(auto&p:id)fpv[p.second]=p.first;for(size_t i=0;i<nd.size();i++){w<<fpv[i]<<" "<<d[i]<<" "<<nd[i].n;for(int j=0;j<4*nd[i].n;j++)w<<" "<<(int)nd[i].a[j];w<<"\n";}}
