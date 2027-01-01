// shortest sequence of arc moves from the diagram A to the diagram B; writes a path file
#include "eng5.hpp"
int main(int c,char**v){ifstream f(v[1]),g(v[2]);D a=canon(rd(f)),b=canon(rd(g));struct N{D d;int p;};for(int sl=0;sl<2;sl++){vector<N>T{{a,-1}};unordered_set<H,HH>s{hsh(a)};for(size_t i=0;i<T.size()&&T.size()<3e6;i++){D x=T[i].d;if(x.n==b.n&&!memcmp(x.a,b.a,4*x.n)){vector<D>p;for(int j=i;j>=0;j=T[j].p)p.push_back(T[j].d);reverse(p.begin(),p.end());for(auto&y:p){printf("9 0 0 0 0 %d",y.n);for(int j=0;j<4*y.n;j++)printf(" %d",y.a[j]);puts("");}fprintf(stderr,"%zu diagrams, sl %d\n",p.size(),sl);return 0;}
  passes(x,99,[&](const D&w0){D w=w0;if(w.n>a.n+sl)return;w=canon(w);if(s.insert(hsh(w)).second)T.push_back({w,(int)i});},sl);}}return 1;}
