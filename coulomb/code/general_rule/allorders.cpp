// ../so12_so13_all_orbits/allords.cpp with one more kind of node (loop = 2: two U(r) nodes with equal fluxes, for the exchange of two legs) and a higher limit on the size.
// Monopole formula of a tree quiver at random points of the field with p = 2^61-1 elements, without a cutoff on the fluxes (level sets, see so8_all.py).
// t^2 = v^48.  stdin, one job per line:   id | T r f loop , T r f loop , ... | i k j , ... | shifts (0/1 per node) ; ... | reflected nodes (bit mask) , ...
// A sixth field, a bit mask of nodes, puts the sign (-1)^(sum of the fluxes) of these nodes into the sum (integer fluxes on them only).
// stdout: id and, for each shift and each mask, the values at the two points v1, v2 (or "bad" if some flux has Delta <= 0)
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
struct Node{char T;int r,f,loop;};struct Edge{int i,j,k;};       // k: 0 '-',1 '=',2 '>' i long,3 '<' j long,4 '>>',5 '<<'
static const int KP[6]={1,1,2,1,3,1},KC[6]={1,1,1,2,1,3};
struct Pow{vector<u64> t[2];unordered_map<i64,u64> geo[2];Pow(){for(int a=0;a<2;a++){t[a].assign(1,1);}}
  u64 p(int a,i64 e){auto&T=t[a];while((i64)T.size()<=e)T.push_back(mul(T.back(),VV[a]));return T[e];}
  u64 g(int a,i64 e){auto it=geo[a].find(e);if(it!=geo[a].end())return it->second;u64 x=p(a,e);u64 r=inv(add(1,P-x));geo[a][e]=r;return r;}};
static i64 comb2(i64 n){return n*(n-1)/2;}
static bool eval(const vector<Node>&N,const vector<Edge>&E,const vector<int>&sh,const vector<int>&masks,vector<array<u64,2>>&out,Pow&W,int sgn=0){
  int n=N.size();
  // scales
  vector<i64> num(n,0),den(n,1);num[0]=1;vector<char> done(E.size(),0);bool ch=true;
  while(ch){ch=false;for(size_t e=0;e<E.size();e++)if(!done[e]){auto&x=E[e];i64 a=KP[x.k],b=KC[x.k];            // s_i/s_j = a/b
      if(num[x.i]){num[x.j]=num[x.i]*b;den[x.j]=den[x.i]*a;}else if(num[x.j]){num[x.i]=num[x.j]*a;den[x.i]=den[x.j]*b;}else continue;done[e]=1;ch=true;}}
  // minimum -> 1
  int m=0;for(int i=1;i<n;i++)if((i128)num[i]*den[m]<(i128)num[m]*den[i])m=i;
  vector<i64> s(n);for(int i=0;i<n;i++){i64 a=num[i]*den[m],b=den[i]*num[m];if(a%b)return false;s[i]=a/b;}
  vector<i64> per_(n),off(n);i64 g=0;for(int i=0;i<n;i++){per_[i]=2*s[i];off[i]=s[i]*sh[i];g=__gcd(g,__gcd(per_[i],off[i]));}
  i64 per=1;for(int i=0;i<n;i++){per_[i]/=g;off[i]/=g;per=per/__gcd(per,per_[i])*per_[i];}
  // states
  vector<vector<array<int,2>>> St(n);vector<int> sz(n);vector<i64> stride(n+1);stride[n]=1;
  for(int i=0;i<n;i++){if(N[i].T=='u'){for(int w=0;w<=N[i].r;w++)for(int p=0;p<=w;p++)St[i].push_back({p,w-p});}else for(int q=0;q<=N[i].r;q++)St[i].push_back({q,0});sz[i]=St[i].size();}
  for(int i=n-1;i>=0;i--)stride[i]=stride[i+1]*sz[i];i64 NS=stride[0];if(NS*(n+2)*per>1300000000LL)return false;
  // energies in units with t^2 = v^48 : 48 Delta per level (levels of L = 2 s m, grouped by g)
  vector<vector<i64>> ne(n);for(int i=0;i<n;i++){ne[i].resize(sz[i]);i64 r=N[i].r;for(int z=0;z<sz[i];z++){auto a=St[i][z];i64 q=a[0]+a[1],v;
      if(N[i].T=='u')v=N[i].loop==1?0:(N[i].loop==2?-4:-2)*(a[0]*(r-a[0])+a[1]*(r-a[1]));
      else{v=N[i].loop?0:-4*(comb2(r)-comb2(r-q));if(N[i].T=='c'&&N[i].loop!=1)v-=4*q;if(N[i].T=='b'&&!N[i].loop)v-=2*q;}
      v+=N[i].f*q;i64 x=12*v*g;if(x%s[i])return false;ne[i][z]=x/s[i];}}
  // -2 sum_{i<j}|m_i-m_j| for U(r): per level p*(r-p) for each sign
  vector<vector<i64>> ee(E.size());for(size_t e=0;e<E.size();e++){auto&x=E[e];int i=x.i,j=x.j;ee[e].resize((size_t)sz[i]*sz[j]);i64 w=min(s[i],s[j]);bool uu=N[i].T=='u'&&N[j].T=='u';
    for(int a=0;a<sz[i];a++)for(int b=0;b<sz[j];b++){auto A=St[i][a],B=St[j][b];i64 r=N[i].r,p=N[j].r,v=0;
      if(uu){for(int c=0;c<2;c++)v+=A[c]*(p-B[c])+(r-A[c])*B[c];}
      else{i64 qa=A[0]+A[1],qb=B[0]+B[1];v=2*(r*p-(r-qa)*(p-qb));if(N[i].T=='b')v+=qb;if(N[j].T=='b')v+=qa;}
      if(x.k==1)v*=2;i64 y=12*v*g;if(y%w)return false;ee[e][(size_t)a*sz[j]+b]=y/w;}}
  int R=0;for(auto&x:N)R=max(R,x.r);
  vector<vector<char>> hop(per,vector<char>(n));for(int l=0;l<per;l++)for(int i=0;i<n;i++)hop[l][i]=((l-off[i])%per_[i]+per_[i])%per_[i]==0;
  for(int i=0;i<n;i++)if(sgn>>i&1&&sh[i])return false;
  // lower states of each node state: list of (index difference, factor id)
  struct Lw{int d;int a,b;};vector<vector<vector<Lw>>> low(n);
  for(int i=0;i<n;i++){low[i].resize(sz[i]);for(int z=0;z<sz[i];z++){auto a=St[i][z];if(N[i].T!='u'){for(int j=1;j<=a[0];j++)low[i][z].push_back({j,j,0});}
      else for(int y=0;y<=a[0];y++)for(int w=0;w<=a[1];w++)if(y||w){int p=a[0]-y,q=a[1]-w,t=p+q;int idx=t*(t+1)/2+p;low[i][z].push_back({z-idx,y,w});}}}
  for(int i=0;i<n;i++)if(N[i].T=='u')for(int z=0;z<sz[i];z++){auto a=St[i][z];int t=a[0]+a[1];if(z!=t*(t+1)/2+a[0])abort();}
  vector<i64> en(NS);{vector<int> z(n,0);for(i64 k=0;k<NS;k++){i64 v=0;for(int i=0;i<n;i++)v+=ne[i][z[i]];for(size_t e=0;e<E.size();e++)v+=ee[e][(size_t)z[E[e].i]*sz[E[e].j]+z[E[e].j]];
      en[k]=v;if(k&&v<=0)return false;for(int i=n-1;i>=0;i--){if(++z[i]<sz[i])break;z[i]=0;}}}
  out.assign(masks.size(),{0,0});
  for(int pt=0;pt<2;pt++){u64 x=W.p(pt,48);vector<u64> fac(R+1),evn(R+1),geom(R+1,0),neg(R+1,0);fac[0]=evn[0]=1;{u64 y=1;vector<u64> xp(2*R+1);xp[0]=1;for(int q=1;q<=2*R;q++)xp[q]=mul(xp[q-1],x);(void)y;
      for(int q=1;q<=R;q++){geom[q]=inv(add(1,P-xp[q]));neg[q]=inv(add(1,xp[q]));fac[q]=mul(fac[q-1],geom[q]);evn[q]=mul(evn[q-1],inv(add(1,P-xp[2*q])));}}
    vector<vector<u64>> ws(per,vector<u64>(NS));vector<vector<vector<u64>>> T(per,vector<vector<u64>>(n+1,vector<u64>(NS)));
    vector<int> z(n,0);vector<u64> part(n+1);vector<vector<u64>> pr(per,vector<u64>(n+1));
    for(i64 k=0;k<NS;k++){
      for(int l=0;l<per;l++){u64 tot=0;for(int i=0;i<n;i++){if(hop[l][i]){const u64*Ti=T[l][i].data();u128 acc=0;const vector<u64>&FC=(N[i].T=='u'&&N[i].loop==2)?evn:fac;for(auto&w:low[i][z[i]]){u64 f=w.b?mul(FC[w.a],FC[w.b]):FC[w.a];acc+=(u128)f*Ti[k-w.d*stride[i+1]];if(acc>>125)acc=(acc&P)+(acc>>61);}
            u64 r=(u64)(acc&P)+(u64)((acc>>61)&P)+(u64)(acc>>122);while(r>=P)r-=P;tot=add(tot,r);}pr[l][i]=tot;}}
      i64 e=en[k];
      if(k==0)for(int l=0;l<per;l++)ws[l][0]=1;
      else if(!sgn){u64 ge=W.g(pt,e*per);for(int l=0;l<per;l++){u64 w=0;for(int j=0;j<per;j++)w=add(w,mul(pr[(l+j)%per][n-1],W.p(pt,e*(j+1))));ws[l][k]=mul(w,ge);}}
      else{vector<int> sl(per,0);int all=0;for(int l=0;l<per;l++){for(int i=0;i<n;i++)if(sgn>>i&1&&hop[l][i])sl[l]^=(St[i][z[i]][0]+St[i][z[i]][1])&1;all^=sl[l];}
        u64 y=W.p(pt,e*per),ge=all?inv(add(1,y)):W.g(pt,e*per);
        for(int l=0;l<per;l++){u64 w=0;int c=0;for(int j=0;j<per;j++){c^=sl[(l+j)%per];u64 t=mul(pr[(l+j)%per][n-1],W.p(pt,e*(j+1)));w=add(w,c&&t?P-t:t);}ws[l][k]=mul(w,ge);}}
      for(int l=0;l<per;l++){u64 w=ws[(l+1)%per][k];T[l][0][k]=w;for(int i=0;i<n;i++)T[l][i+1][k]=add(w,pr[l][i]);}
      for(int i=n-1;i>=0;i--){if(++z[i]<sz[i])break;z[i]=0;}}
    fill(z.begin(),z.end(),0);
    for(i64 k=0;k<NS;k++){u64 f=ws[1%per][k];bool good=true;static thread_local vector<int> zb;zb.resize(n);for(int i=0;i<n;i++){auto a=St[i][z[i]];zb[i]=N[i].r-a[0]-a[1];if(zb[i]&&off[i]%per_[i])good=false;}
      if(good){u64 base=f;for(int i=0;i<n;i++)if(N[i].T!='d')base=mul(base,N[i].T=='u'&&N[i].loop!=2?fac[zb[i]]:evn[zb[i]]);
        for(size_t mm=0;mm<masks.size();mm++){u64 y=base;bool zero=false;for(int i=0;i<n;i++)if(N[i].T=='d'){int q=zb[i];bool ng=masks[mm]>>i&1;if(!q){if(ng){zero=true;break;}y=add(y,y);}else y=mul(y,mul(evn[q-1],ng?neg[q]:geom[q]));}
          if(!zero)out[mm][pt]=add(out[mm][pt],y);}}
      for(int i=n-1;i>=0;i--){if(++z[i]<sz[i])break;z[i]=0;}}
  }
  return true;}
static vector<string> split(const string&s,char c){vector<string> o;string x;stringstream t(s);while(getline(t,x,c))o.push_back(x);return o;}
int main(int argc,char**argv){
  if(argc>1&&string(argv[1])=="points"){printf("%llu %llu\n",VV[0],VV[1]);return 0;}
  vector<string> L;string l;while(getline(cin,l))if(l.size())L.push_back(l);vector<string> O(L.size());
  #pragma omp parallel
  {Pow W;
   #pragma omp for schedule(dynamic,1)
   for(size_t q=0;q<L.size();q++){auto p=split(L[q],'|');vector<Node> N;vector<Edge> E;
     for(auto&x:split(p[1],',')){stringstream t(x);string T;Node a;t>>T>>a.r>>a.f>>a.loop;a.T=T[0];N.push_back(a);}
     if(p.size()>2)for(auto&x:split(p[2],',')){stringstream t(x);string k;Edge a;if(!(t>>a.i>>k>>a.j))continue;static const vector<string> KS={"-","=",">","<",">>","<<"};a.k=find(KS.begin(),KS.end(),k)-KS.begin();E.push_back(a);}
     vector<int> masks;if(p.size()>4)for(auto&x:split(p[4],',')){stringstream t(x);int m;if(t>>m)masks.push_back(m);}if(masks.empty())masks={0};
     int sgn=p.size()>5?atoi(p[5].c_str()):0;
     string o=p[0]+" :";
     for(auto&x:split(p.size()>3?p[3]:string(),';')){stringstream t(x);vector<int> sh;int v;while(t>>v)sh.push_back(v);if(sh.empty())sh.assign(N.size(),0);vector<array<u64,2>> out;
       if(!eval(N,E,sh,masks,out,W,sgn)){o+=" bad";continue;}for(auto&v2:out)o+=" "+to_string(v2[0])+","+to_string(v2[1]);}
     O[q]=o;}
  }
  for(auto&o:O)puts(o.c_str());
}
