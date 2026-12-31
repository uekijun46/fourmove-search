// link LAYERS PATH: joins consecutive diagrams (one 4-move, arc moves before it) with as few arc moves as possible
#include "fp.hpp"
static bool eq(const D&a,const D&b){return a.n==b.n&&!memcmp(a.a,b.a,4*a.n);}
int main(int c,char**v){ifstream f(v[1]);ofstream w(v[2]);int lim=atoi(v[3]);string l;vector<D> P;while(getline(f,l)){istringstream i(l);P.push_back(rd(i));}
 auto out=[&](int k,int a,int b,int s,int m,const D&y){w<<k<<' '<<a<<' '<<b<<' '<<s<<' '<<m<<' '<<y.n;for(int j=0;j<4*y.n;j++)w<<' '<<(int)y.a[j];w<<"\n";};
 int tot=0;D st=canon(P[0]);out(9,0,0,0,0,st);D cur=st;for(size_t t=1;t<P.size();t++){D g=canon(P[t]);bool ok=false;for(int mk=2;mk>=0&&!ok;mk--){vector<D> T{cur};vector<int> pr{-1};unordered_set<H,HH> s{hsh(cur)};
   for(size_t i=0;i<T.size()&&!ok&&(int)i<lim;i++){D y=T[i];auto fm=[&](const D&w0,int k,int a,int b,int sg){if(ok)return;D z=w0;basic(z);if(z.n!=g.n||!eq(canon(z),g))return;ok=true;vector<int> p;for(int j=i;j>0;j=pr[j])p.push_back(j);reverse(p.begin(),p.end());for(int j:p)out(9,0,0,0,t-1,T[j]);out(k,a,b,sg,t,g);tot+=p.size();printf("move %zu: k=%d, %zu arc moves, %d -> %d crossings\n",t,k,p.size(),y.n,g.n);};
     if(mk)moves1(y,mk,fm);else moves(y,fm);if(!ok)passes(y,99,[&](const D&w0){D z=w0;basic(z);if(z.n>cur.n+1)return;z=canon(z);if(s.insert(hsh(z)).second){T.push_back(z);pr.push_back(i);}},1);}}
  if(!ok){printf("no link at %zu\n",t);return 1;}cur=g;}printf("%zu four-moves, %d arc moves\n",P.size()-1,tot);}
