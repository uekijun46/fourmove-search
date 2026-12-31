// layered beam from a diagram: layer g = knots reached by g four-moves; minimizes g + d(knot) with the table.
// fwd START TABLE OUT width=.. M=.. ex=.. cap=.. mink=.. seed=.. noise=.. det=.. depth=.. bound=..
#include "fp.hpp"
#include <mutex>
#include <thread>
#include <atomic>
struct N{D d;int par;u64 h;float s;};
static double ldet(const D&x){int n=x.n;if(n<3)return 0;int arc[4*MX];int d=0,cur=0;do{arc[d]=cur;int p=x.a[d];arc[p]=cur;int o=opp(p);if(!(p&1))cur++;d=o;}while(d);double M[MX][MX]={{0}};for(int c=0;c<n;c++){M[c][arc[4*c+1]]+=2;M[c][arc[4*c]]-=1;M[c][arc[4*c+2]]-=1;}double r=0;int m=n-1;
 for(int i=0;i<m;i++){int pz=i;for(int j=i+1;j<m;j++)if(fabs(M[j][i])>fabs(M[pz][i]))pz=j;if(fabs(M[pz][i])<1e-9)return 0;if(pz!=i)for(int j=i;j<m;j++)swap(M[pz][j],M[i][j]);r+=log2(fabs(M[i][i]));for(int j=i+1;j<m;j++)if(M[j][i]!=0){double q=M[j][i]/M[i][i];for(int k=i;k<m;k++)M[j][k]-=q*M[i][k];}}return r<0?0:r;}
int main(int c,char**v){map<string,double> o={{"width",3000},{"M",30},{"ex",1},{"cap",18},{"mink",2},{"seed",1},{"noise",1},{"det",0},{"depth",16},{"bound",19},{"nw",1},{"Mx",3000},{"bud",1.5e6},{"slack",0},{"dw",1},{"d0",4},{"th",2}};for(int i=4;i<c;i++){string s=v[i];size_t e=s.find('=');if(!o.count(s.substr(0,e)))return 9;o[s.substr(0,e)]=atof(s.c_str()+e+1);}
 unordered_map<u64,int> dt;{ifstream f(v[2]);string l;while(getline(f,l)){u64 h;int d;sscanf(l.c_str(),"%llu %d",&h,&d);if(d<99)dt[h]=d;}}
 int W=o["width"],M=o["M"],ex=o["ex"],cap=o["cap"],mink=o["mink"],bound=o["bound"];mt19937 g(o["seed"]);uniform_real_distribution<float> U(0,1);
 ifstream f(v[1]);D x=rd(f);vector<vector<N>> L(1);L[0].push_back({canon(x),-1,fpr(x).a,0});unordered_set<u64> seen{L[0][0].h};time_t t0=time(0);int best=99;
 for(int t=0;t<o["depth"]&&t+1<=bound&&best==99;t++){unordered_map<u64,N> nx;mutex mu;atomic<size_t> q{0};auto&A=L[t];M=max((int)o["M"],min((int)o["Mx"],(int)(o["bud"]/A.size())));
  auto work=[&](){while(true){size_t i=q++;if(i>=A.size())return;auto T=orbit(A[i].d,M,min(ex,max(0,cap-A[i].d.n)));unordered_set<H,HH> s;vector<N> out;unordered_map<u64,int> loc;
    for(auto&y:T)moves1(y,mink,[&](const D&w0,int k,int,int,int){D w=w0;basic(w);if(w.n>cap)return;w=canon(w);if(!s.insert(hsh(w)).second)return;u64 h=fpr(w).a;auto r=loc.emplace(h,(int)out.size());if(r.second)out.push_back({w,(int)i,h,0});else if(w.n<out[r.first->second].d.n)out[r.first->second].d=w;});
    lock_guard<mutex> gg(mu);for(auto&z:out){if(seen.count(z.h))continue;auto r=nx.emplace(z.h,z);if(!r.second&&z.d.n<r.first->second.d.n)r.first->second=z;}}};
  vector<thread> th;for(int i=0;i<o["th"];i++)th.emplace_back(work);for(auto&z:th)z.join();
  vector<N> B;map<int,int> hn;int lb=99;for(auto&p:nx){N&z=p.second;seen.insert(z.h);auto e=dt.find(z.h);int d=e==dt.end()||z.d.n>14?99:e->second;if(z.d.n==0)d=0;hn[z.d.n]++;if(d<99){lb=min(lb,t+1+d);if(z.d.n==0&&t+1<best){best=t+1;printf("REACHED U with %d four-moves\n",best);
      ofstream w(string(v[3])+"."+to_string(best));vector<D> P;P.push_back(z.d);int i=z.par;for(int u=t;u>=0;u--){P.push_back(L[u][i].d);i=L[u][i].par;}for(int j=P.size()-1;j>=0;j--){w<<P[j].n;for(int k=0;k<4*P[j].n;k++)w<<" "<<(int)P[j].a[k];w<<"\n";}}
     if(t+1+d>bound+(int)o["slack"])continue;}
    z.s=o["nw"]*z.d.n+o["det"]*(o["det"]!=0?ldet(z.d):0)+o["noise"]*U(g);if(d<99)z.s=o["d0"]+o["dw"]*d+0.1*z.d.n+0.3*U(g);B.push_back(z);}
  sort(B.begin(),B.end(),[](const N&a,const N&b){return a.s<b.s;});printf("layer %d: %zu new knots, best total here %d, t %ld |",t+1,nx.size(),lb,time(0)-t0);for(auto&p:hn)printf(" %d:%d",p.first,p.second);puts("");fflush(stdout);if((int)B.size()>W)B.resize(W);if(B.empty())break;L.push_back(B);}
 if(best<99)puts("ok");printf("END best %d t %ld\n",best,time(0)-t0);}
