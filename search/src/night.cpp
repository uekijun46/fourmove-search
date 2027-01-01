// best-first 4-move search on diagrams. priority = A*n + B*log2(1+expansions in Alexander class) + noise
#include "eng5.hpp"
// features: number of (reduced) bigon faces / non-alternating edges / sum over twist chains of extra weight
static void feat(const D&x,int&big,int&nal,int&trg){big=nal=trg=0;int n4=4*x.n;u8 sn[4*MX];memset(sn,0,n4);for(int d=0;d<n4;d++){if(((x.a[d]^d)&1)==0)nal++;if(!sn[d]){int l=0,e=d;do{sn[e]=1;l++;e=fnx(x,e);}while(e!=d);if(l==2)big++;else if(l==3)trg++;}}nal/=2;}
static double ldet(const D&x){int n=x.n;if(n<3)return 0;int arc[4*MX];int st=0,d=0,cur=0;do{arc[d]=cur;int p=x.a[d];arc[p]=cur;int o=opp(p);if(!(p&1))cur++;d=o;}while(d!=st);
 if(cur!=n)return 0;double M[MX][MX]={{0}};for(int c=0;c<n;c++){M[c][arc[4*c+1]]+=2;M[c][arc[4*c]]-=1;M[c][arc[4*c+2]]-=1;}double r=0;int m=n-1;
 for(int i=0;i<m;i++){int pz=i;for(int j=i+1;j<m;j++)if(fabs(M[j][i])>fabs(M[pz][i]))pz=j;if(fabs(M[pz][i])<1e-9)return 0;if(pz!=i)for(int j=i;j<m;j++)swap(M[pz][j],M[i][j]);r+=log2(fabs(M[i][i]));for(int j=i+1;j<m;j++)if(M[j][i]!=0){double q=M[j][i]/M[i][i];for(int k=i;k<m;k++)M[j][k]-=q*M[i][k];}}return r<0?0:r;}
struct Nd{u64 off;int par;float pr;int cl;unsigned short mv;u8 n,k,a,b;signed char s;};
int main(int c,char**v){map<string,double>o={{"cap",18},{"mink",2},{"sl",1},{"goal",14},{"mem",2.0},{"time",300},{"A",1},{"B",0},{"R",0},{"seed",1},{"C",0},{"rel",0},{"log",60},{"W",0},{"V",0},{"F",0},{"M",0},{"k1",-99},{"k0",-99},{"quota",0},{"RC",0},{"L",0},{"Lm",0},{"pk",1},{"picks",6}};string in=v[1],out=v[2];for(int i=3;i<c;i++){string s=v[i];size_t e=s.find('=');string key=s.substr(0,e);if(!o.count(key)){fprintf(stderr,"bad option %s\n",key.c_str());return 9;}o[key]=atof(s.c_str()+e+1);}
 int cap=o["cap"],mink=o["mink"],sl=o["sl"],goal=o["goal"],rel=o["rel"];double A=o["A"],B=o["B"],R=o["R"],C=o["C"],W=o["W"],V=o["V"],F=o["F"],Mq=o["M"];mt19937 g(o["seed"]);uniform_real_distribution<float> U01(0,1);
 size_t memb=o["mem"]*1e9;vector<u8> ar;ar.reserve(memb*0.68);vector<Nd> T;size_t maxN=memb*0.68/90;T.reserve(maxN);size_t hs=1;while(hs<maxN*1.4)hs*=2;vector<int> ht(hs,-1);vector<unsigned> hv(hs);
 unordered_map<u64,int> cid;vector<int> ce;typedef pair<float,int> pi;priority_queue<pi,vector<pi>,greater<pi>> Q;int gi=-1,best=99,bi=0;long cn[MX+1]={0};time_t t0=time(0);bool full=false;
 auto ld=[&](int i){D y;y.n=T[i].n;memcpy(y.a,&ar[T[i].off],4*y.n);return y;};
 int k1=o["k1"],k0=o["k0"];int quota=o["quota"];double RC=o["RC"],Lw=o["L"],Lm=o["Lm"];vector<float> cr;vector<int> cm;auto add=[&](D y,int par,int mv,int k,int a,int b,int s){if(full)return;basic(y);if(y.n>cap)return;y=canon(y);H h=hsh(y);size_t p=h.a&(hs-1);unsigned vv=h.b>>16;while(ht[p]>=0){if(hv[p]==vv&&T[ht[p]].n==y.n&&!memcmp(&ar[T[ht[p]].off],y.a,4*y.n))return;p=(p+1)&(hs-1);}
   if(ar.size()+4*y.n>ar.capacity()||T.size()+1>=maxN){full=true;return;}
   ht[p]=T.size();hv[p]=vv;Nd t;t.off=ar.size();t.par=par;t.mv=mv;t.n=y.n;t.k=k;t.a=a;t.b=b;t.s=s;ar.insert(ar.end(),y.a,y.a+4*y.n);
   if(1){if(k==9&&par>=0)t.cl=T[par].cl;else{u64 q=cls(y);auto r=cid.emplace(q,(int)ce.size());if(r.second){ce.push_back(0);cr.push_back(RC*U01(g)+(Lw!=0?Lw*max(0.0,ldet(y)-Lm):0));cm.push_back(-1);}t.cl=r.first->second;}}else t.cl=0;
   int fb,fn,ft;feat(y,fb,fn,ft);t.pr=A*y.n-W*fb-V*fn-F*ft+R*U01(g)+C*mv+((B||C||RC)?cr[t.cl]:0);T.push_back(t);Q.push({t.pr+(B?B*log2(1+ce[t.cl]):0),(int)T.size()-1});cn[y.n]++;if(1){int&z=cm[t.cl];if(z<0||T[z].n>y.n)z=T.size()-1;}
   if(y.n<best){best=y.n;bi=T.size()-1;printf("best %d states %zu classes %zu t %ld\n",best,T.size(),ce.size(),time(0)-t0);fflush(stdout);}if(y.n<=goal&&gi<0)gi=T.size()-1;};
 ifstream f(in);D x=rd(f);if(x.n>cap)cap=x.n;add(x,-1,0,9,0,0,0);size_t ex=0;time_t tl=t0;const char*why="CLOSED";
 while(gi<0&&!Q.empty()){auto [pr,i]=Q.top();Q.pop();if(B){float q=T[i].pr+B*log2(1+ce[T[i].cl]);if(q>pr+1e-4){Q.push({q,i});continue;}if(quota&&ce[T[i].cl]>=quota)continue;ce[T[i].cl]++;}
  if(rel>0)cap=min((int)o["cap"],best+rel);D y=ld(i);if(y.n>cap)continue;int m=T[i].mv;ex++;passes(y,99,[&](const D&w){add(w,i,m,9,0,0,0);},sl);
  int mk=y.n<=best+k0?0:y.n<=best+k1?1:mink;if(mk>=1)moves1(y,mk,[&](const D&w,int k,int a,int b,int s){add(w,i,m+1,k,a,b,s);});else moves(y,[&](const D&w,int k,int a,int b,int s){add(w,i,m+1,k,a,b,s);});
  if(full){why="MEMORY";break;}if((ex&255)==0){time_t t=time(0);if(t-t0>o["time"]){why="TIME";break;}if(t-tl>=o["log"]){tl=t;printf("t %ld states %zu expanded %zu classes %zu best %d\n",t-t0,T.size(),ex,ce.size(),best);fflush(stdout);}}}
 {long h[MX+1]={0};ofstream lw(out+".low");for(int z:cm){h[T[z].n]++;if(T[z].n<=best+2){D y=ld(z);lw<<(int)T[z].mv<<" "<<y.n;for(int j=0;j<4*y.n;j++)lw<<" "<<(int)y.a[j];lw<<"\n";}}printf("class minima:");for(int i=0;i<=MX;i++)if(h[i])printf(" %d:%ld",i,h[i]);puts("");}
 printf("%s best %d states %zu expanded %zu classes %zu t %ld |",gi>=0?"SOLVED":why,best,T.size(),ex,ce.size(),time(0)-t0);for(int i=0;i<=MX;i++)if(cn[i])printf(" %d:%ld",i,cn[i]);puts("");
 // write the path to the solution (OUT.path), or the paths to some of the best diagrams, one block for each (OUT.pool)
 auto wr=[&](ofstream&w,int e){vector<int>p;for(int i=e;i>=0;i=T[i].par)p.push_back(i);reverse(p.begin(),p.end());for(int i:p){D y=ld(i);w<<(int)T[i].k<<' '<<(int)T[i].a<<' '<<(int)T[i].b<<' '<<(int)T[i].s<<' '<<T[i].mv<<' '<<y.n;for(int j=0;j<4*y.n;j++)w<<' '<<(int)y.a[j];w<<"\n";}};
 if(gi>=0){ofstream w(out+".path");wr(w,gi);}else{ofstream w(out+".pool");vector<int> cd;for(int z:cm)if(z>=0&&T[z].n<=best+o["pk"])cd.push_back(z);if(cd.empty())cd.push_back(bi);shuffle(cd.begin(),cd.end(),g);stable_sort(cd.begin(),cd.end(),[&](int a,int b){return T[a].n<T[b].n;});int K=o["picks"];for(int i=0;i<(int)cd.size()&&i<K;i++){w<<"# "<<(int)T[cd[i]].n<<' '<<T[cd[i]].mv<<' '<<cls(ld(cd[i]))<<"\n";wr(w,cd[i]);}}
 return gi>=0?0:1;}
