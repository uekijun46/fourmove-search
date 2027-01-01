// knot diagrams on S^2; dart=4*c+i, slots ccw, 0-2 under. Same convention as fm.py
#include <bits/stdc++.h>
using namespace std; typedef unsigned char u8; typedef unsigned long long u64;
#ifndef MXN
#define MXN 34
#endif
const int MX=MXN;
struct D{ int n; u8 a[4*MX+2]; };
inline int opp(int d){return d^2;} inline int rot(int d,int n4){return d>=n4? d : (d&~3)|((d+1)&3);}
inline int fnx(const D&x,int d){int p=x.a[d];return (p&~3)|((p+1)&3);}
// delete crossings with straight-through joins; ex = number of dummy darts kept (0 or 2)
static bool del(D&x,const bool*rm,int ex=0){int n4=4*x.n;int id[MX],k=0;for(int c=0;c<x.n;c++)id[c]=rm[c]?-1:k++;
 D y;y.n=k;auto mp=[&](int d){return d>=n4? 4*k+(d-n4): 4*id[d>>2]+(d&3);};
 for(int d=0;d<n4+ex;d++){if(d<n4&&rm[d>>2])continue;int p=x.a[d],g=0;while(p<n4&&rm[p>>2]){p=x.a[opp(p)];if(++g>500)return false;}y.a[mp(d)]=mp(p);}
 x=y;return true;}
static bool r1r2(D&x){ // one reducing move
 for(int d=0;d<4*x.n;d++){int p=x.a[d];if((p>>2)==(d>>2)&&(((p-d)&3)==1||((d-p)&3)==1)){bool r[MX]={0};r[d>>2]=1;del(x,r);return true;}
  int e=fnx(x,d);if(fnx(x,e)==d&&(e>>2)!=(d>>2)&&((d&1)==(p&1))){bool r[MX]={0};r[d>>2]=r[e>>2]=1;del(x,r);return true;}}
 return false;}
static int R_kind,R_d;
static bool r1r2w(D&x){for(int d=0;d<4*x.n;d++){int p=x.a[d];if((p>>2)==(d>>2)&&(((p-d)&3)==1||((d-p)&3)==1)){R_kind=1;R_d=d;bool r[MX]={0};r[d>>2]=1;del(x,r);return true;}
  int e=fnx(x,d);if(fnx(x,e)==d&&(e>>2)!=(d>>2)&&((d&1)==(p&1))){R_kind=2;R_d=d;bool r[MX]={0};r[d>>2]=r[e>>2]=1;del(x,r);return true;}}return false;}
static void basic(D&x){while(x.n>0&&r1r2(x));}
// 4-move; returns number of cancelled pairs k (0..4)
static int move4(D&x,int dj,int dk,int s){if(x.n+4>MX)return -1;int P=x.a[dj],Q=dj,R=x.a[dk],S=dk;if(P==dk)return -1;int n=x.n;
 static const int ps[2][4]={{0,1,2,3},{3,0,1,2}};const int*p=ps[s>0?0:1];int BL=p[0],BR=p[1],TR=p[2],TL=p[3];
 auto L=[&](int a,int b){x.a[a]=b;x.a[b]=a;};
 for(int t=0;t<3;t++){L(4*(n+t)+TL,4*(n+t+1)+BL);L(4*(n+t)+TR,4*(n+t+1)+BR);}
 L(4*n+BL,S);L(4*n+BR,P);L(4*(n+3)+TL,R);L(4*(n+3)+TR,Q);x.n=n+4;
 int k=0;int old=n;bool go=true;while(go&&x.n>0){go=false;for(int d=4*old;d<4*x.n&&!go;d++){for(int z=0;z<2&&!go;z++){
   int d0=z?((x.a[d])):d; // consider bigons touching new crossing
   int q=x.a[d0],e=fnx(x,d0);if(fnx(x,e)==d0&&(e>>2)!=(d0>>2)&&((d0&1)==(q&1))){int c1=d0>>2,c2=e>>2;if((c1>=old)==(c2>=old))continue;bool r[MX]={0};r[c1]=r[c2]=1;del(x,r);old--;k++;go=true;}}}}
 return k;}
static void enc(const D&x,int st,bool back,u8*o){int n=x.n;int lab[MX],org[MX];memset(lab,-1,sizeof lab);int k=1;lab[st>>2]=0;org[0]=st; // org: dart playing slot 0
 int w=0;for(int c=0;c<k;c++){for(int j=0;j<4;j++){int b=org[c];int d=(b&~3)|(back?((b-j)&3):((b+j)&3));int p=x.a[d];int c2=p>>2;
   if(lab[c2]<0){lab[c2]=k;int s=p&3;int base=back?((s&1)?s:((s+1)&3)):((s&1)?((s+3)&3):s);org[k]=(p&~3)|base;k++;}
   int b2=org[lab[c2]]&3;int j2=back?((b2-(p&3))&3):(((p&3)-b2)&3);o[w++]=4*lab[c2]+j2;}}}
static D canon(const D&x){D y;int n=x.n;y.n=n;if(!n)return y;int n4=4*n;u8 fs[4*MX];memset(fs,0,n4);
 for(int d=0;d<n4;d++)if(!fs[d]){int l=0,e=d;do{l++;e=fnx(x,e);}while(e!=d);do{fs[e]=l;e=fnx(x,e);}while(e!=d);}
 // corner between slot i-1 and i at a crossing: face fs[(c,i)] ; view from behind reverses order
 u64 v[4*MX];int st[4*MX];auto cr=[&](int d,int j){return fs[(d&~3)|((d+j)&3)];};int m=0;
 for(int b=0;b<2;b++)for(int c=0;c<n;c++)for(int t=0;t<2;t++){int d=4*c+(b?1:0)+2*t;u64 h=0;for(int j=0;j<4;j++){int e=(d&~3)|(b?((d-j)&3):((d+j)&3));int p=x.a[e];
    // corner following slot e in the view's ccw order
    int co=b?cr(e,0):cr(e,1);int par=(p&1)^(b?1:0);int o=opp(p),q=x.a[o];int par2=(q&1)^(b?1:0);h=h*1000003+co*4+par*2+par2;h=h*1000003+fs[p]*fs[(p&~3)|((p+1)&3)];}
   v[m]=h;st[m++]=b*1000+d;}
 u64 bv=0;int bc=1000;{u64 w[4*MX];memcpy(w,v,8*m);sort(w,w+m);for(int a=0;a<m;){int e=a;while(e<m&&w[e]==w[a])e++;if(e-a<bc){bc=e-a;bv=w[a];}a=e;}}
 u8 o[4*MX];bool f=true;for(int q=0;q<m;q++)if(v[q]==bv){enc(x,st[q]%1000,st[q]>=1000,o);if(f||memcmp(o,y.a,n4)<0){memcpy(y.a,o,n4);f=false;}}return y;}
struct H{u64 a,b;bool operator==(const H&o)const{return a==o.a&&b==o.b;}};struct HH{size_t operator()(const H&h)const{return h.a;}};
static H hsh(const D&x){u64 a=1469598103934665603ULL+x.n,b=0x9E3779B97F4A7C15ULL*(x.n+1);for(int i=0;i<4*x.n;i++){a=(a^x.a[i])*1099511628211ULL;b=(b+x.a[i]+1)*0xBF58476D1CE4E5B9ULL;b^=b>>29;}a^=a>>31;return{a,b};}
// all re-routings of over/under arcs: all shortest ones if shorter, else lengths m..m+sl
static thread_local int W_s,W_m,W_s2,W_m2;
struct PS{int fc[4*MX+2],nf,fs[2*MX+4],fe[2*MX+4],fl[4*MX+2],ds[2*MX+4];bool on[2*MX+4];int path[MX+4];int e1,e2;};
template<class F> static void rec(const D&y,PS&p,int g,int b,int dep,int T,int par,F&f){int N4=4*y.n;
 if(g==b){if(dep!=T)return;int c=y.n;if(c+T>MX-5)return;const int A2=4*MX,B2=4*MX+1;auto rl=[&](int v){return v==N4?A2:v==N4+1?B2:v;};D v;v.n=c+T;memcpy(v.a,y.a,N4);
   v.a[A2]=rl(y.a[N4]);v.a[B2]=rl(y.a[N4+1]);if(y.a[N4]<N4)v.a[y.a[N4]]=A2;if(y.a[N4+1]<N4)v.a[y.a[N4+1]]=B2;
   int E=par?1:0;for(int t=0;t<T;t++){int e=rl(p.path[t]);int e2=v.a[e];int X=4*(c+t);int No=X+((E+1)&3),So=X+((E+3)&3);v.a[No]=e2;v.a[e2]=No;v.a[So]=e;v.a[e]=So;}
   auto J=[&](int q,int r){v.a[q]=r;v.a[r]=q;};int pa=v.a[A2],pb=v.a[B2];
   W_m2=T;W_s2=T?4*c+E:pa;if(T==0){if(pa==B2)return;J(pa,pb);}else{for(int t=0;t+1<T;t++)J(4*(c+t)+((E+2)&3),4*(c+t+1)+E);J(pa,4*c+E);J(pb,4*(c+T-1)+((E+2)&3));}
   f((const D&)v);return;}
 if(dep>=T)return;p.on[g]=true;for(int i=p.fs[g];i<p.fe[g];i++){int e=p.fl[i],h=p.fc[y.a[e]];if(p.on[h]||p.ds[h]+dep+1>T)continue;if((dep==0&&(e==p.e1||y.a[e]==p.e1))||(h==b&&dep+1==T&&(e==p.e2||y.a[e]==p.e2)))continue;p.path[dep]=e;rec(y,p,h,b,dep+1,T,par,f);}p.on[g]=false;}
template<class F> static void passes(const D&x,int maxm,F f,int sl=0){int n=x.n,n4=4*n;static thread_local PS p;
 for(int s=0;s<n4;s++){int par=s&1;bool rm[MX]={0};int d=s;for(int m=1;m<=maxm&&m<n;m++){if((d&1)!=par||rm[d>>2])break;rm[d>>2]=true;int z=opp(d),P=x.a[s],Q=x.a[z];
   if(P!=z&&s<z&&P!=Q){W_s=s;W_m=m;D y=x;int ids[MX],kk=0;for(int q=0;q<n;q++)ids[q]=rm[q]?-1:kk++;int A=n4,B=n4+1;y.a[A]=P;y.a[P]=A;y.a[B]=Q;y.a[Q]=B;auto edg=[&](int g){int w=y.a[g];while(w<n4&&rm[w>>2])w=y.a[opp(w)];return w>=n4?4*kk+(w-n4):4*ids[w>>2]+(w&3);};p.e1=edg((s&~3)|((s+1)&3));p.e2=edg((z&~3)|((z+1)&3));if(del(y,rm,2)){int N4=4*y.n,nd=N4+2;for(int q=0;q<nd;q++)p.fc[q]=-1;int nf=0,w=0;
     for(int q=0;q<nd;q++)if(p.fc[q]<0){p.fs[nf]=w;int e=q;while(p.fc[e]<0){p.fc[e]=nf;p.fl[w++]=e;e=rot(y.a[e],N4);}p.fe[nf]=w;p.on[nf]=false;p.ds[nf]=99;nf++;}
     int a=p.fc[N4],b=p.fc[N4+1];int qu[2*MX+4],qe=0;p.ds[b]=0;qu[qe++]=b;for(int h=0;h<qe&&p.ds[a]==99;h++)for(int i=p.fs[qu[h]];i<p.fe[qu[h]];i++){int g=p.fc[y.a[p.fl[i]]];if(p.ds[g]==99){p.ds[g]=p.ds[qu[h]]+1;qu[qe++]=g;}}
     int da=p.ds[a];for(int g=0;g<nf;g++)if(p.ds[g]==99)p.ds[g]=da; // lower bound for unreached faces
     if(da<m)rec(y,p,a,b,0,da,par,f);else for(int T=max(da,m);T<=m+sl;T++)rec(y,p,a,b,0,T,par,f);}}
   d=x.a[z];}}}
static bool good(const D&x){ // planar + one component
 int n4=4*x.n;vector<char>s(n4,0);int f=0;for(int d=0;d<n4;d++){if(x.a[d]>=n4||x.a[x.a[d]]!=d)return false;if(!s[d]){f++;int e=d;while(!s[e]){s[e]=1;e=fnx(x,e);}}}
 if(f!=x.n+2)return false;int d=0,k=0;do{d=opp(x.a[d]);k++;}while(d!=0&&k<=n4);return k==2*x.n;}
static D rd(istream&i){D x;i>>x.n;for(int d=0;d<4*x.n;d++){int v;i>>v;x.a[d]=v;}return x;}
template<class F> static void moves1(const D&x,int mink,F f){ // only corner positions: all moves with k>=1
 int n4=4*x.n;for(int d=0;d<n4;d++){int e=fnx(x,d);if(e==d)continue;int e2=fnx(x,e);if(e2==d&&e<d)continue;if(mink>=2&&e2!=d)continue;/* a chain of k>=2 half twists contains a 2-gon */for(int g=1;g>=-1;g-=2){D y=x;int k=move4(y,d,e,g);if(k>=mink)f(y,k,d,e,g);}}}
template<class F> static void moves(const D&x,F f){int n4=4*x.n;vector<char>s(n4,0);for(int d=0;d<n4;d++)if(!s[d]){vector<int>v;int e=d;while(!s[e]){s[e]=1;v.push_back(e);e=fnx(x,e);}
  for(size_t i=0;i<v.size();i++)for(size_t j=i+1;j<v.size();j++)for(int g=1;g>=-1;g-=2){D y=x;int k=move4(y,v[i],v[j],g);if(k>=0)f(y,k,v[i],v[j],g);}}}

typedef unsigned __int128 U;const u64 PP=(1ULL<<61)-1;inline u64 mm(u64 a,u64 b){U c=(U)a*b;u64 r=(u64)(c&PP)+(u64)(c>>61);return r>=PP?r-PP:r;}
inline u64 ad(u64 a,u64 b){u64 r=a+b;return r>=PP?r-PP:r;}inline u64 sb(u64 a,u64 b){return a>=b?a-b:a+PP-b;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mm(r,a);a=mm(a,a);e>>=1;}return r;}
const u64 TT=1234567890123457ULL;static u64 TI=pw(TT,PP-2);
static u64 cls(const D&x){int n=x.n;if(n<3)return 1; // Delta(t)Delta(1/t) mod 2^61-1
 int arc[4*MX];bool in[4*MX]={0};int d=0;for(int i=0;i<4*n;i++)arc[i]=-1;// start right after an undercrossing: find
 d=0;int A=0;int st=0; // travel: at dart d leaving
 int cur=0;d=0;/*slot 0 leaving => just passed under*/st=d;do{arc[d]=cur;int p=x.a[d];arc[p]=cur;in[p]=true;int o=opp(p);if(!(p&1))cur++;d=o;}while(d!=st);
 int na=cur; if(na!=n)return 0;u64 res=1;
 for(int v=0;v<2;v++){u64 t=v?TI:TT;static thread_local u64 M[MX][MX];for(int i=0;i<n;i++)for(int j=0;j<n;j++)M[i][j]=0;
  for(int c=0;c<n;c++){int o=arc[4*c+1];int ui=in[4*c]?0:2,oi=in[4*c+1]?1:3;int a=arc[4*c+ui],b=arc[4*c+(ui+2)%4];bool pos=(ui==0&&oi==3)||(ui==2&&oi==1);
   if(pos){M[c][o]=ad(M[c][o],sb(1,t));M[c][a]=ad(M[c][a],t);M[c][b]=sb(M[c][b],1);}else{M[c][o]=ad(M[c][o],sb(t,1));M[c][a]=ad(M[c][a],1);M[c][b]=sb(M[c][b],t);}}
  int m=n-1;u64 det=1;for(int i=0;i<m;i++){int pz=-1;for(int r=i;r<m;r++)if(M[r][i]){pz=r;break;}if(pz<0){det=0;break;}if(pz!=i){for(int j=i;j<m;j++)swap(M[pz][j],M[i][j]);det=sb(0,det);}det=mm(det,M[i][i]);u64 iv=pw(M[i][i],PP-2);
   for(int r=i+1;r<m;r++)if(M[r][i]){u64 q=mm(M[r][i],iv);for(int j=i;j<m;j++)if(M[i][j])M[r][j]=sb(M[r][j],mm(q,M[i][j]));}}
  res=mm(res,det);}
 return res;}
