#include "eng5.hpp"
static FILE*OUT=stdout;
static void pr(const D&x){fprintf(OUT," %d",x.n);for(int i=0;i<4*x.n;i++)fprintf(OUT," %d",x.a[i]);fputc(10,OUT);}
static bool eq(const D&a,const D&b){return a.n==b.n&&!memcmp(a.a,b.a,4*a.n);}
static bool writecert(const D&st,vector<D>&P,vector<array<int,4>>&mv){
 fprintf(OUT,"S");pr(st);auto red=[&](D y){while(y.n>0&&r1r2w(y))fprintf(OUT,"R%d %d\n",R_kind,R_d);return y;};
 D y=red(st);if(!eq(canon(y),P[0])){fprintf(stderr,"start mismatch\n");return false;}fprintf(OUT,"I");pr(P[0]);
 for(size_t t=1;t<P.size();t++){D x=P[t-1];if(mv[t][0]<9){D z=x;/* plain insertion; R1/R2 by red() */ {int dj=mv[t][1],dk=mv[t][2],s=mv[t][3];fprintf(OUT,"M %d %d %d\n",dj,dk,s);
    int Pp=z.a[dj],Q=dj,R=z.a[dk],S=dk,n=z.n;static const int ps[2][4]={{0,1,2,3},{3,0,1,2}};const int*p=ps[s>0?0:1];auto L=[&](int a,int b){z.a[a]=b;z.a[b]=a;};
    for(int q=0;q<3;q++){L(4*(n+q)+p[3],4*(n+q+1)+p[0]);L(4*(n+q)+p[2],4*(n+q+1)+p[1]);}L(4*n+p[0],S);L(4*n+p[1],Pp);L(4*(n+3)+p[3],R);L(4*(n+3)+p[2],Q);z.n=n+4;}
    D w=red(z);if(!eq(canon(w),P[t])){fprintf(stderr,"4-move mismatch line %zu\n",t);return false;}}
  else{bool ok=false;for(int sl=0;sl<3&&!ok;sl++)passes(x,99,[&](const D&w){if(ok)return;D q=w;basic(q);if(q.n!=P[t].n||!eq(canon(q),P[t]))return;ok=true;fprintf(OUT,"P %d %d %d %d",W_s,W_m,W_s2,W_m2);pr(w);red(w);},sl);if(!ok){fprintf(stderr,"re-routing not found line %zu\n",t);return false;}}
  if(P[t].n){fprintf(OUT,"I");pr(P[t]);}}
 return true;}
