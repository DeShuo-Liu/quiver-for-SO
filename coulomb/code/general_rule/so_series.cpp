// Monopole formula of the so(N) chain of quiver.py, through x^K, x = t^2, exact modulo p = 2^61-1.
// The energy is the same function for every orbit:  2 Delta = sum over levels v >= 1 of sum_{n=1}^{N-1} (c_{n+1}(v)-c_n(v))^2,  c_n(v) = number of fluxes of node n with |m| >= v  (c_1 = c_N = 0).
// Only the ranks r_n and the Casimir factors depend on the orbit.
// input lines:  K N  then for n = 2..N-1:  r_n type    type: 0 = Sp(r) or SO(2r+1) or a single O(2r) node, 1 = SO(2r), 2+j = SO(2r) node of the j-th string with a common reflection (consecutive numbers of nodes n,n+2,..)
// output: coefficients of x^0..x^K
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef unsigned long long u64; typedef __uint128_t u128; static const u64 P=(1ull<<61)-1;
static inline u64 red(u128 x){u64 r=(u64)(x&P)+(u64)((x>>61)&P)+(u64)(x>>122);while(r>=P)r-=P;return r;}
static inline u64 mul(u64 a,u64 b){return red((u128)a*b);} static inline u64 add(u64 a,u64 b){u64 r=a+b;return r>=P?r-P:r;} static inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+P-b;}
typedef vector<u64> S;
int main(){string line;vector<string> in;while(getline(cin,line))if(line.size())in.push_back(line);vector<string> out(in.size());
 #pragma omp parallel for schedule(dynamic,1)
 for(size_t q=0;q<in.size();q++){istringstream ss(in[q]);int K,N;ss>>K>>N;vector<int> r(N+1,0),ty(N+1,0);for(int n=2;n<N;n++)ss>>r[n]>>ty[n];
  // partitions of size <= K as conjugate partitions c(1)>=c(2)>=... (level counts)
  vector<vector<int>> A;{vector<int> cur;function<void(int,int)> go=[&](int left,int mx){A.push_back(cur);for(int a=min(left,mx);a>=1;a--){cur.push_back(a);go(left-a,a);cur.pop_back();}};go(K,K);}
  int M=A.size();vector<int> size(M);for(int i=0;i<M;i++)size[i]=accumulate(A[i].begin(),A[i].end(),0);
  // pair energies
  auto en=[&](int i,int j){int e=0;size_t L=max(A[i].size(),A[j].size());for(size_t v=0;v<L;v++){int a=v<A[i].size()?A[i][v]:0,b=v<A[j].size()?A[j][v]:0;e+=(a-b)*(a-b);}return e;};
  vector<S> gl(M);for(int i=0;i<M;i++){S s(K+1,0);s[0]=1;for(size_t v=0;v<A[i].size();v++){int m=A[i][v]-(v+1<A[i].size()?A[i][v+1]:0);for(int d=1;d<=m;d++)for(int y=d;y<=K;y++)s[y]=add(s[y],s[y-d]);}gl[i]=s;}
  // state: energies in units of t (2Delta), series in x with offset: exponent of t = off + 2k.  We store by full t exponent 0..2K
  int T=2*K;typedef vector<S> V;V cur(M);cur[0]=S(T+1,0);cur[0][0]=1;V alt;bool two=false;int open=-1;
  auto step=[&](const V&a,int n){V b(M);for(int j=0;j<M;j++){int c=A[j].empty()?0:A[j][0];if(c>r[n])continue;S s(T+1,0);bool any=false;for(int i=0;i<M;i++)if(a[i].size()){int e=en(i,j);if(e+size[j]>T)continue;for(int y=0;y+e<=T-size[j];y++)if(a[i][y]){s[y+e]=add(s[y+e],a[i][y]);any=true;}}if(any)b[j]=s;}return b;};
  auto dress=[&](V&a,int n,int sg){for(int j=0;j<M;j++)if(a[j].size()){int z=r[n]-(A[j].empty()?0:A[j][0]);S f=gl[j];for(int d=1;d<=z;d++)for(int y=2*d;y<=K;y++)f[y]=add(f[y],f[y-2*d]);
     if(sg&&r[n]){S g=f;for(int y=z;y<=K;y++)g[y]=sg>0?add(g[y],f[y-z]):sub(g[y],f[y-z]);f=g;}
     S s(T+1,0);for(int y=0;y<=T;y++)if(a[j][y])for(int k=0;2*k+y<=T;k++)if(f[k])s[y+2*k]=add(s[y+2*k],mul(a[j][y],f[k]));a[j]=s;}};
  for(int n=2;n<N;n++){
    if(ty[n]>=2&&open!=ty[n]){alt=cur;two=true;open=ty[n];}
    V nx=step(cur,n);V na;if(two)na=step(alt,n);
    if(ty[n]>=2){dress(nx,n,1);dress(na,n,-1);}else{dress(nx,n,ty[n]==1?1:0);if(two)dress(na,n,ty[n]==1?1:0);}
    cur=nx;alt=na;
    bool last=true;for(int m=n+1;m<N;m++)if(ty[m]==open&&open>=2)last=false;
    if(two&&last){u64 h=(P+1)/2;for(int j=0;j<M;j++){if(cur[j].empty()&&alt[j].empty())continue;S s(T+1,0);for(int y=0;y<=T;y++){u64 u=cur[j].size()?cur[j][y]:0,w=alt[j].size()?alt[j][y]:0;s[y]=mul(h,add(u,w));}cur[j]=s;}two=false;open=-1;}
  }
  S tot(T+1,0);for(int i=0;i<M;i++)if(cur[i].size()){int e=en(i,0);for(int y=0;y+e<=T;y++)tot[y+e]=add(tot[y+e],cur[i][y]);}
  ostringstream o;for(int y=0;y<=T;y++){if(y%2){if(tot[y]){o<<" ODD";}}else o<<(y?" ":"")<<tot[y];}out[q]=o.str();}
 for(auto&o:out)puts(o.c_str());}
