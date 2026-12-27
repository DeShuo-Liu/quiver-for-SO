// General quiver monopole formula without flux cutoff (level sets).  Loops of edges allowed as long as the scales are consistent.
// Nodes: T r f loop    T in d (SO(2r)), b (SO(2r+1)), c (Sp(r)), u (U(r));  f half-hypers (flavours for u) with weights (fw)*m : contributes f*sum|m| ; loop=1: no vector multiplet (one adjoint)
// Edges: i j a b mult : mult * 1/2 sum |a w + b w'|  (u-u: mult * sum |a m - b q|)
// Shifts: Q ; s_1 .. s_n (fluxes in Z + s_i/Q)
// job line:  id | nodes , ... | edges , ... | Q | shifts ; ...
// mode "eval": values at two points mod p, x=t^2=v^M with M=1440 ; mode "ser K": power series in x through x^K (exponents may be fractional: then flagged)
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef unsigned long long u64;typedef __int128 i128;typedef unsigned __int128 u128;typedef long long i64;
static const u64 P=(1ULL<<61)-1;
static inline u64 mul(u64 a,u64 b){u128 x=(u128)a*b;u64 r=(u64)(x&P)+(u64)(x>>61);return r>=P?r-P:r;}
static inline u64 add(u64 a,u64 b){u64 r=a+b;return r>=P?r-P:r;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
static u64 inv(u64 a){return pw(a,P-2);}
static const u64 VV[2]={1234567890123456789ULL%P,987654321987654321ULL%P};
static const i64 MM=1440;                                       // x = v^MM
struct Node{char T;int r,f,loop,k=1,R=0;};   /* k: the node stands for k identical nodes that are permuted cyclically (Casimirs at x^k); R=1: reflection of an SO(2r) node (trace of the element of O(2r)) */ struct Edge{int i,j,a,b,m;};
static i64 comb2(i64 n){return n*(n-1)/2;}
struct Pow{unordered_map<i64,u64> c[2];u64 p(int a,i64 e){auto it=c[a].find(e);if(it!=c[a].end())return it->second;u64 r=pw(VV[a],e);c[a][e]=r;return r;}};
struct Prep{int n;vector<i64> s;vector<i64> per_,off;i64 per;vector<vector<array<int,2>>> St;vector<int> sz;vector<i64> stride;i64 NS;vector<i64> en;string err;};
struct Lw{int d;int a,b;};
// energies are stored in units with x = v^MM
static bool prep(const vector<Node>&N,const vector<Edge>&E,int Q,const vector<int>&sh,Prep&p,i64 maxstates){
  int n=N.size();p.n=n;vector<i64> num(n,0),den(n,1);
  for(int st=0;st<n;st++){if(num[st])continue;num[st]=1;bool ch=true;while(ch){ch=false;for(auto&x:E){i64 a=x.a,b=x.b;if(num[x.i]&&!num[x.j]){num[x.j]=num[x.i]*b;den[x.j]=den[x.i]*a;ch=true;}else if(num[x.j]&&!num[x.i]){num[x.i]=num[x.j]*a;den[x.i]=den[x.j]*b;ch=true;}else continue;}}}
  for(auto&x:E)if((i128)num[x.i]*den[x.j]*x.b!=(i128)num[x.j]*den[x.i]*x.a){p.err="scale";return false;}
  i64 L=1;for(int i=0;i<n;i++){i64 g=__gcd(num[i],den[i]);num[i]/=g;den[i]/=g;L=L/__gcd(L,den[i])*den[i];}
  p.s.resize(n);i64 g=0;for(int i=0;i<n;i++){p.s[i]=num[i]*(L/den[i]);g=__gcd(g,p.s[i]);}for(auto&x:p.s)x/=g;auto&s=p.s;
  // positions in units 1/Q of L = s m ;  node i steps at positions = s_i*sh_i mod s_i*Q
  p.per_.resize(n);p.off.resize(n);i64 gg=0;for(int i=0;i<n;i++){p.per_[i]=s[i]*Q;p.off[i]=(((i64)s[i]*sh[i])%p.per_[i]+p.per_[i])%p.per_[i];gg=__gcd(gg,__gcd(p.per_[i],p.off[i]));}
  p.per=1;for(int i=0;i<n;i++){p.per_[i]/=gg;p.off[i]/=gg;p.per=p.per/__gcd(p.per,p.per_[i])*p.per_[i];}
  p.St.assign(n,{});p.sz.resize(n);p.stride.assign(n+1,1);
  for(int i=0;i<n;i++){if(N[i].T=='u'){for(int w=0;w<=N[i].r;w++)for(int q=0;q<=w;q++)p.St[i].push_back({q,w-q});}else for(int q=0;q<=N[i].r;q++)p.St[i].push_back({q,0});p.sz[i]=p.St[i].size();}
  for(int i=n-1;i>=0;i--)p.stride[i]=p.stride[i+1]*p.sz[i];p.NS=p.stride[0];if(p.NS*(n+2)*p.per>maxstates){p.err="big";return false;}
  // 2Delta per level = (gg/Q) * sum ; exponent of v per level = MM/2 * 2Delta
  vector<vector<i64>> ne(n);for(int i=0;i<n;i++){ne[i].resize(p.sz[i]);i64 r=N[i].r;for(int z=0;z<p.sz[i];z++){auto a=p.St[i][z];i64 q=a[0]+a[1],v;
      i64 pm=N[i].loop==0?1:N[i].loop<10?0:1-(N[i].loop-10);     // loop=10+L: L loops, each giving 2 sum |m_i -+ m_j|  (adjoint for u and d, second antisymmetric for c)
      if(N[i].T=='u')v=-2*pm*(a[0]*(r-a[0])+a[1]*(r-a[1]));
      else{v=-4*pm*(comb2(r)-comb2(r-q));if(N[i].T=='c'&&N[i].loop!=1)v-=4*q;if(N[i].T=='b'&&N[i].loop!=1)v-=2*q;}
      v+=N[i].f*q;v*=N[i].k;i64 x=MM/2*v*gg;if(x%(s[i]*Q)){p.err="unit";return false;}ne[i][z]=x/(s[i]*Q);}}
  vector<vector<i64>> ee(E.size());for(size_t e=0;e<E.size();e++){auto&x=E[e];int i=x.i,j=x.j;ee[e].resize((size_t)p.sz[i]*p.sz[j]);bool uu=N[i].T=='u'&&N[j].T=='u';
    // a/s_i = b/s_j = 1/w
    for(int a=0;a<p.sz[i];a++)for(int b=0;b<p.sz[j];b++){auto A=p.St[i][a],B=p.St[j][b];i64 r=N[i].r,q=N[j].r,v=0;
      if(uu){for(int c=0;c<2;c++)v+=A[c]*(q-B[c])+(r-A[c])*B[c];}
      else{i64 qa=A[0]+A[1],qb=B[0]+B[1];v=2*(r*q-(r-qa)*(q-qb));if(N[i].T=='b')v+=qb;if(N[j].T=='b')v+=qa;}
      i64 y=MM/2*v*gg*x.m*x.a;if(y%(s[i]*Q)){p.err="unit";return false;}ee[e][(size_t)a*p.sz[j]+b]=y/(s[i]*Q);}}
  p.en.assign(p.NS,0);vector<int> z(n,0);
  for(i64 k=0;k<p.NS;k++){i64 v=0;for(int i=0;i<n;i++)v+=ne[i][z[i]];for(size_t e=0;e<E.size();e++)v+=ee[e][(size_t)z[E[e].i]*p.sz[E[e].j]+z[E[e].j]];
    p.en[k]=v;if(k&&v<=0){p.err="bad";return false;}for(int i=n-1;i>=0;i--){if(++z[i]<p.sz[i])break;z[i]=0;}}
  return true;}
// which fluxes of node i can have the absolute value of level l: bit 1 positive ones, bit 2 negative ones.  For a U(r) node with fluxes finer than half-odd, such as Z+1/4, the two differ
static vector<vector<char>> steps(const vector<Node>&N,const Prep&p){vector<vector<char>> h(p.per,vector<char>(p.n));
  for(int l=0;l<p.per;l++)for(int i=0;i<p.n;i++){bool a=((l-p.off[i])%p.per_[i]+p.per_[i])%p.per_[i]==0,b=(l+p.off[i])%p.per_[i]==0;h[l][i]=N[i].T=='u'?a+2*b:3*a;}
  return h;}
static bool fits(const Lw&w,char h){return !(w.a&&!(h&1))&&!(w.b&&!(h&2));}
static bool evalq(const vector<Node>&N,const Prep&p,array<u64,2>&out,Pow&W){
  int n=p.n;i64 per=p.per,NS=p.NS;int R=0;for(auto&x:N)R=max(R,x.r);
  auto hop=steps(N,p);
  vector<vector<vector<Lw>>> low(n);
  for(int i=0;i<n;i++){low[i].resize(p.sz[i]);for(int z=0;z<p.sz[i];z++){auto a=p.St[i][z];if(N[i].T!='u'){for(int j=1;j<=a[0];j++)low[i][z].push_back({j,j,0});}
      else for(int y=0;y<=a[0];y++)for(int w=0;w<=a[1];w++)if(y||w){int pp=a[0]-y,q=a[1]-w,t=pp+q;int idx=t*(t+1)/2+pp;low[i][z].push_back({z-idx,y,w});}}}
  for(int pt=0;pt<2;pt++){vector<vector<u64>> Fac(n),Evn(n),Geom(n),Refl(n);for(int i=0;i<n;i++){u64 x=pw(W.p(pt,MM),N[i].k);vector<u64> fac(R+1),evn(R+1),geom(R+1,0),refl(R+1,0);fac[0]=evn[0]=1;{vector<u64> xp(2*R+1);xp[0]=1;for(int q=1;q<=2*R;q++)xp[q]=mul(xp[q-1],x);
      for(int q=1;q<=R;q++){geom[q]=inv(add(1,P-xp[q]));refl[q]=inv(add(1,xp[q]));fac[q]=mul(fac[q-1],geom[q]);evn[q]=mul(evn[q-1],inv(add(1,P-xp[2*q])));}}Fac[i]=fac;Evn[i]=evn;Geom[i]=geom;Refl[i]=refl;}
    vector<vector<u64>> ws(per,vector<u64>(NS));vector<vector<vector<u64>>> T(per,vector<vector<u64>>(n+1,vector<u64>(NS)));
    vector<int> z(n,0);vector<vector<u64>> pr(per,vector<u64>(n+1));unordered_map<i64,u64> geo;
    for(i64 k=0;k<NS;k++){
      for(int l=0;l<per;l++){u64 tot=0;for(int i=0;i<n;i++){if(hop[l][i]){const u64*Ti=T[l][i].data();u128 acc=0;for(auto&w:low[i][z[i]]){if(!fits(w,hop[l][i]))continue;const auto&fac=Fac[i];u64 f=w.b?mul(fac[w.a],fac[w.b]):fac[w.a];acc+=(u128)f*Ti[k-w.d*p.stride[i+1]];if(acc>>125)acc=(acc&P)+(acc>>61);}
            u64 r=(u64)(acc&P)+(u64)((acc>>61)&P)+(u64)(acc>>122);while(r>=P)r-=P;tot=add(tot,r);}pr[l][i]=tot;}}
      i64 e=p.en[k];
      if(k==0)for(int l=0;l<per;l++)ws[l][0]=1;
      else{auto it=geo.find(e);u64 ge;if(it==geo.end()){ge=inv(add(1,P-W.p(pt,e*per)));geo[e]=ge;}else ge=it->second;vector<u64> q(per);u64 b=W.p(pt,e);q[0]=b;for(int j=1;j<per;j++)q[j]=mul(q[j-1],b);
        for(int l=0;l<per;l++){u64 w=0;for(int j=0;j<per;j++)w=add(w,mul(pr[(l+j)%per][n-1],q[j]));ws[l][k]=mul(w,ge);}}
      for(int l=0;l<per;l++){u64 w=ws[(l+1)%per][k];T[l][0][k]=w;for(int i=0;i<n;i++)T[l][i+1][k]=add(w,pr[l][i]);}
      for(int i=n-1;i>=0;i--){if(++z[i]<p.sz[i])break;z[i]=0;}}
    fill(z.begin(),z.end(),0);u64 res=0;
    for(i64 k=0;k<NS;k++){u64 f=ws[1%per][k];bool good=true;for(int i=0;i<n;i++){auto a=p.St[i][z[i]];int zb=N[i].r-a[0]-a[1];if(zb&&p.off[i]%p.per_[i])good=false;
        if(!good)break;const auto&fac=Fac[i];const auto&evn=Evn[i];const auto&geom=Geom[i];if(N[i].T=='d'){if(N[i].R)f=zb?mul(f,mul(evn[zb-1],Refl[i][zb])):0;else if(!zb)f=add(f,f);else f=mul(f,mul(evn[zb-1],geom[zb]));}else f=mul(f,N[i].T=='u'?fac[zb]:evn[zb]);}
      if(good)res=add(res,f);
      for(int i=n-1;i>=0;i--){if(++z[i]<p.sz[i])break;z[i]=0;}}
    out[pt]=res;}
  return true;}
// truncated power series, exponents in units of MM/U  (U = smallest common step)
static bool serq(const vector<Node>&N,const Prep&p,int K,int U,vector<double>&out){
  int n=p.n;i64 per=p.per,NS=p.NS;int R=0;for(auto&x:N)R=max(R,x.r);int M=K*U;i64 un=MM/U;for(auto e:p.en)if(e%un)return false;
  typedef vector<double> S;auto geo=[&](int g){S r(M+1,0);for(int i=0;i<=M;i+=g)r[i]=1;return r;};auto ml=[&](const S&a,const S&b){S r(M+1,0);for(int i=0;i<=M;i++)if(a[i])for(int j=0;i+j<=M;j++)r[i+j]+=a[i]*b[j];return r;};
  S one(M+1,0);one[0]=1;vector<S> fac(R+1,one),evn(R+1,one),geom(R+1,one);for(int q=1;q<=R;q++){geom[q]=geo(U*q);fac[q]=ml(fac[q-1],geom[q]);evn[q]=ml(evn[q-1],geo(2*U*q));}
  auto hop=steps(N,p);
  vector<vector<vector<Lw>>> low(n);for(int i=0;i<n;i++){low[i].resize(p.sz[i]);for(int z=0;z<p.sz[i];z++){auto a=p.St[i][z];if(N[i].T!='u'){for(int j=1;j<=a[0];j++)low[i][z].push_back({j,j,0});}else for(int y=0;y<=a[0];y++)for(int w=0;w<=a[1];w++)if(y||w){int pp=a[0]-y,q=a[1]-w,t=pp+q;low[i][z].push_back({z-(t*(t+1)/2+pp),y,w});}}}
  S zero(M+1,0);vector<vector<S>> ws(per,vector<S>(NS,zero));vector<vector<vector<S>>> T(per,vector<vector<S>>(n+1,vector<S>(NS,zero)));vector<int> z(n,0);vector<vector<S>> pr(per,vector<S>(n+1,zero));
  auto ad=[&](S&a,const S&b){for(int i=0;i<=M;i++)a[i]+=b[i];};
  for(i64 k=0;k<NS;k++){for(int l=0;l<per;l++){S tot=zero;for(int i=0;i<n;i++){if(hop[l][i])for(auto&w:low[i][z[i]]){if(!fits(w,hop[l][i]))continue;const S&t=T[l][i][k-w.d*p.stride[i+1]];bool nz=false;for(double y:t)if(y){nz=true;break;}if(!nz)continue;ad(tot,ml(w.b?ml(fac[w.a],fac[w.b]):fac[w.a],t));}pr[l][i]=tot;}}
    i64 e=p.en[k]/un;if(k==0)for(int l=0;l<per;l++)ws[l][0]=one;else for(int l=0;l<per;l++){S w=zero;for(int j=0;j<per;j++){i64 h=e*(j+1);for(int i=0;i+h<=M;i++)w[i+h]+=pr[(l+j)%per][n-1][i];}for(i64 i=e*per;i<=M;i++)w[i]+=w[i-e*per];ws[l][k]=w;}
    for(int l=0;l<per;l++){T[l][0][k]=ws[(l+1)%per][k];for(int i=0;i<n;i++){T[l][i+1][k]=ws[(l+1)%per][k];ad(T[l][i+1][k],pr[l][i]);}}
    for(int i=n-1;i>=0;i--){if(++z[i]<p.sz[i])break;z[i]=0;}}
  out.assign(M+1,0);fill(z.begin(),z.end(),0);
  for(i64 k=0;k<NS;k++){S f=ws[1%per][k];bool good=true;for(int i=0;i<n&&good;i++){auto a=p.St[i][z[i]];int zb=N[i].r-a[0]-a[1];if(zb&&p.off[i]%p.per_[i]){good=false;break;}
      if(N[i].T=='d'){if(!zb){for(auto&y:f)y*=2;}else f=ml(f,ml(evn[zb-1],geom[zb]));}else if(zb)f=ml(f,N[i].T=='u'?fac[zb]:evn[zb]);}
    if(good)ad(out,f);for(int i=n-1;i>=0;i--){if(++z[i]<p.sz[i])break;z[i]=0;}}
  return true;}
static vector<string> split(const string&s,char c){vector<string> o;string x;stringstream t(s);while(getline(t,x,c))o.push_back(x);return o;}
int main(int argc,char**argv){
  string mode=argc>1?argv[1]:"eval";if(mode=="points"){printf("%llu %llu %lld\n",VV[0],VV[1],MM);return 0;}int K=argc>2?atoi(argv[2]):4,U=argc>3?atoi(argv[3]):2;i64 mx=argc>4?atoll(argv[4]):400000000LL;
  vector<string> L;string l;while(getline(cin,l))if(l.size())L.push_back(l);vector<string> O(L.size());
  #pragma omp parallel
  {Pow W;
   #pragma omp for schedule(dynamic,1)
   for(size_t q=0;q<L.size();q++){auto p=split(L[q],'|');vector<Node> N;vector<Edge> E;
     for(auto&x:split(p[1],',')){stringstream t(x);string T;Node a;t>>T>>a.r>>a.f>>a.loop;a.T=T[0];{int y;if(t>>y)a.k=y;if(t>>y)a.R=y;}N.push_back(a);}
     for(auto&x:split(p[2],',')){stringstream t(x);Edge a;if(!(t>>a.i>>a.j>>a.a>>a.b>>a.m))continue;E.push_back(a);}
     int Q=atoi(p[3].c_str());string o=p[0]+" :";
     for(auto&x:split(p[4],';')){stringstream t(x);vector<int> sh;int v;while(t>>v)sh.push_back(v);Prep pr;
       if(!prep(N,E,Q,sh,pr,mx)){o+=" "+pr.err;continue;}
       if(mode=="eval"){array<u64,2> out;evalq(N,pr,out,W);o+=" "+to_string(out[0])+","+to_string(out[1]);if(W.c[0].size()>2000000){W.c[0].clear();W.c[1].clear();}}
       else{vector<double> out;if(!serq(N,pr,K,U,out)){o+=" frac";continue;}string y;for(size_t i=0;i<out.size();i++)y+=(i?",":"")+to_string((i64)llround(out[i]));o+=" "+y;}}
     O[q]=o;}}
  for(auto&o:O)puts(o.c_str());}
