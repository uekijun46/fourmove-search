#include "cert.hpp"
int main(int c,char**v){ifstream f(v[1]);string l;vector<D>P;vector<array<int,4>>mv;while(getline(f,l)){istringstream i(l);int k,a,b,s,m;i>>k>>a>>b>>s>>m;P.push_back(rd(i));mv.push_back({k,a,b,s});}
 ifstream g(v[2]);D st=rd(g);return writecert(st,P,mv)?0:1;}
