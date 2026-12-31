#include "eng5.hpp"
// Kauffman bracket mod 2^61-1 at A0 and at 1/A0, normalized; fingerprint of the knot up to mirror image
const u64 AA=987654321987651ULL;static u64 AI=pw(AA,PP-2);
struct St{u64 k,c0,c1;};
static pair<u64,u64> jon(const D&x){int n=x.n;if(!n)return{1,1};
 static thread_local vector<St> S,T;S.clear();S.push_back({0,1,1});vector<int> op;bool done[MX]={0};
 u64 A2=mm(AA,AA),I2=mm(AI,AI),dl=sb(0,ad(A2,I2));
 // orientation, writhe
 bool in[4*MX]={0};int d=0;do{int p=x.a[d];in[p]=true;d=opp(p);}while(d);int w=0;for(int c=0;c<n;c++){int u=in[4*c]?0:2,o=in[4*c+1]?1:3;w+=(o==((u+3)&3))?1:-1;}
 for(int st=0;st<n;st++){int bc=-1,bs=-1;for(int c=0;c<n;c++)if(!done[c]){int s=0;for(int j=0;j<4;j++)if(done[x.a[4*c+j]>>2])s++;if(s>bs){bs=s;bc=c;}}
  int c=bc;done[c]=true;int m=op.size();if(m+4>16)return{0,0};for(int j=0;j<4;j++)op.push_back(4*c+j);
  T.clear();for(auto&q:S)for(int z=0;z<2;z++){u64 k=q.k;const int*r;static const int R0[4]={1,0,3,2},R1[4]={3,2,1,0};r=z?R1:R0;for(int j=0;j<4;j++)k|=(u64)(m+r[j])<<(4*(m+j));T.push_back({k,mm(q.c0,z?AI:AA),mm(q.c1,z?AA:AI)});}
  // joins
  for(int j=0;j<4;j++){int e=4*c+j,f=x.a[e];if(!done[f>>2])continue;int i1=-1,i2=-1;for(size_t t=0;t<op.size();t++){if(op[t]==e)i1=t;if(op[t]==f)i2=t;}if(i1<0||i2<0)continue;if(i1>i2)swap(i1,i2);int L=op.size();
   for(auto&q:T){u8 p[16];for(int t=0;t<L;t++)p[t]=(q.k>>(4*t))&15;if(p[i1]==i2){q.c0=mm(q.c0,dl);q.c1=mm(q.c1,dl);}else{int a=p[i1],b=p[i2];p[a]=b;p[b]=a;}
     u64 k=0;int t2=0;for(int t=0;t<L;t++){if(t==i1||t==i2)continue;int v=p[t];v-=(v>i1)+(v>i2);k|=(u64)v<<(4*t2);t2++;}q.k=k;}
   op.erase(op.begin()+i2);op.erase(op.begin()+i1);}
  sort(T.begin(),T.end(),[](const St&a,const St&b){return a.k<b.k;});S.clear();for(auto&q:T){if(!S.empty()&&S.back().k==q.k){S.back().c0=ad(S.back().c0,q.c0);S.back().c1=ad(S.back().c1,q.c1);}else S.push_back(q);}}
 u64 b0=mm(S[0].c0,pw(dl,PP-2)),b1=mm(S[0].c1,pw(dl,PP-2));u64 a3=mm(A2,AA),i3=mm(I2,AI);
 #ifndef SG
 #define SG 1
 #endif
 int e=SG*w;u64 f0=pw(e>0?i3:a3,abs(e)),f1=pw(e>0?a3:i3,abs(e));if(w&1){f0=sb(0,f0);f1=sb(0,f1);}
 return{mm(b0,f0),mm(b1,f1)};}
static H fpr(const D&x){if(!x.n)return{1,2};auto j=jon(x);u64 a=j.first,b=j.second;if(a>b)swap(a,b);if(a==1&&b==1&&cls(x)==1)return{1,2};u64 c=cls(x);u64 h=c*0x9E3779B97F4A7C15ULL^(a*0xBF58476D1CE4E5B9ULL+b);h^=h>>29;h*=0x94D049BB133111EBULL;h^=h>>32;return{h,c^(a+3*b)};}
static bool eq(const D&a,const D&b);
// diagrams of the arc-move orbit; restarts at a smaller diagram; at most M, crossings at most (minimum + ex)
static vector<D> orbit(D x,int M,int ex){basic(x);x=canon(x);while(true){vector<D> T{x};unordered_set<H,HH> s{hsh(x)};bool low=false;for(size_t i=0;i<T.size()&&!low&&(int)T.size()<M;i++){D y=T[i];passes(y,99,[&](const D&w0){if(low||(int)T.size()>=M)return;D w=w0;basic(w);if(w.n>x.n+ex)return;w=canon(w);if(w.n<x.n){low=true;x=w;return;}if(s.insert(hsh(w)).second)T.push_back(w);},1);}if(!low)return T;}}
