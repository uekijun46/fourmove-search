// for each diagram of a list: 4-moves and arc moves down to the diagram without crossings.  In every stage, a breadth-first search by
// the number of 4-moves inside a cap on the crossings, until a diagram with fewer crossings appears.
// usage: chain0 LIST LIMIT OUT       (LIST: lines "n adjacency name"; or lines with a path file name "@file name" are not used)
#include "cert.hpp"
struct N1{D d;int par;short mv;u8 k,a,b;signed char s;};
static bool stage(const D&x,vector<D>&PP,vector<array<int,4>>&mm,size_t lim,string&how){
  static const int S[][2]={{0,2},{1,2},{2,2},{2,1},{3,1},{4,0}};
  for(auto&q:S){int cap=x.n+q[0],mk=q[1];vector<N1>T;unordered_set<H,HH>seen;deque<int>Q;int gi=-1;
   auto add=[&](D y,int par,int mv,int k,int a,int b,int s){if(gi>=0)return;basic(y);if(y.n>cap)return;y=canon(y);if(!seen.insert(hsh(y)).second)return;T.push_back({y,par,(short)mv,(u8)k,(u8)a,(u8)b,(signed char)s});if(y.n<x.n){gi=T.size()-1;return;}if(k==9)Q.push_front(T.size()-1);else Q.push_back(T.size()-1);};
   add(x,-1,0,9,0,0,0);while(gi<0&&!Q.empty()&&T.size()<lim){int i=Q.front();Q.pop_front();D y=T[i].d;int m=T[i].mv;auto mv=[&](const D&w,int k,int a,int b,int s){add(w,i,m+1,k,a,b,s);};if(mk>=1)moves1(y,mk,mv);else moves(y,mv);if(gi<0)passes(y,99,[&](const D&w){add(w,i,m,9,0,0,0);},q[0]?1:0);}
   if(gi>=0){how=to_string(q[0])+","+to_string(mk);vector<int>pp;for(int i=gi;i>=0;i=T[i].par)pp.push_back(i);reverse(pp.begin(),pp.end());for(size_t j=0;j<pp.size();j++){if(j==0&&!PP.empty())continue;int i=pp[j];PP.push_back(T[i].d);mm.push_back({T[i].k,T[i].a,T[i].b,T[i].s});}return true;}}
  return false;}
int main(int c,char**v){ifstream f(v[1]);OUT=fopen(v[3],"w");size_t lim=atof(v[2]);string line;map<string,int> st;int fail=0,tot=0;clock_t t0=clock();
 while(getline(f,line)){istringstream is(line);D x=rd(is);string nm;is>>nm;vector<D>PP;vector<array<int,4>>mm;D y=x;basic(y);y=canon(y);PP.push_back(y);mm.push_back({9,0,0,0});bool ok=true;
  while(ok&&PP.back().n>0){string how;ok=stage(PP.back(),PP,mm,lim,how);st[how]++;}
  tot++;if(!ok){fail++;printf("FAIL %s at %d crossings\n",nm.c_str(),PP.back().n);continue;}fprintf(OUT,"K %s\n",nm.c_str());if(!writecert(x,PP,mm)){fail++;printf("CERTFAIL %s\n",nm.c_str());}}
 printf("total %d fail %d cpu %.1fs\n",tot,fail,double(clock()-t0)/CLOCKS_PER_SEC);for(auto&p:st)printf("  cap+%s: %d\n",p.first.c_str(),p.second);}
