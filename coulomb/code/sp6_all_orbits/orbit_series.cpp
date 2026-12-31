// orb: Hilbert series of nilpotent orbit closures of sp(n) (normalisation) and of the isotypic parts of their covers, from the localisation formula on G x^P g_{>=2}
// input lines:  name n h1..hn mu1..mun npts x1..xk     output: name v1..vk   (values of sum_{W/W_L} w( e^mu / prod_{g>=2}(1-x e^a) prod_{u}(1-e^-a) ), without the factor x^deg)
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef unsigned long long u64; typedef __uint128_t u128; typedef long long i64;
static const u64 P=(1ull<<61)-1;
static inline u64 red(u128 x){u64 r=(u64)(x&P)+(u64)((x>>61)&P)+(u64)(x>>122);while(r>=P)r-=P;return r;}   // any x < 2^128
static inline u64 mul(u64 a,u64 b){return red((u128)a*b);} static inline u64 add(u64 a,u64 b){u64 r=a+b;return r>=P?r-P:r;} static inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+P-b;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;} static u64 inv(u64 a){return pw(a,P-2);}
int main(){string line;while(getline(cin,line)){istringstream q(line);string nm;int n;q>>nm>>n;vector<int> h(n),mu(n);for(int&x:h)q>>x;for(int&x:mu)q>>x;int k;q>>k;vector<u64> X(k);for(u64&x:X)q>>x;
  vector<vector<int>> R,g2,u;for(int i=0;i<n;i++){for(int s:{2,-2}){vector<int> v(n,0);v[i]=s;R.push_back(v);}for(int j=0;j<i;j++)for(int a:{1,-1})for(int b:{1,-1}){vector<int> v(n,0);v[i]=a;v[j]=b;R.push_back(v);}}
  for(auto&a:R){int v=0;for(int i=0;i<n;i++)v+=a[i]*h[i];if(v>=2)g2.push_back(a);if(v>0)u.push_back(a);}
  const int N=u.size();vector<u64> iv(N+3,1);for(int i=1;i<N+3;i++)iv[i]=inv(i);
  // f(u)=-log(1-x e^u): f' = x e^u/(1-x e^u) ; g(v)=log(v/(1-e^{-v}))
  vector<vector<u64>> F(k,vector<u64>(N+1,0));vector<u64> F0(k),fi(N+3,1);for(int i=1;i<N+3;i++)fi[i]=mul(fi[i-1],iv[i]);
  for(int p=0;p<k;p++){vector<u64> a(N+1),b(N+1),c(N+1);for(int i=0;i<=N;i++){a[i]=mul(X[p],fi[i]);b[i]=sub(i==0,a[i]);}u64 b0=inv(b[0]);for(int i=0;i<=N;i++){u64 s=a[i];for(int j=1;j<=i;j++)s=sub(s,mul(b[j],c[i-j]));c[i]=mul(s,b0);}for(int i=1;i<=N;i++)F[p][i]=mul(c[i-1],iv[i]);F0[p]=pw(inv(sub(1,X[p])),g2.size());}
  vector<u64> G(N+1,0);{vector<u64> d(N+1),l(N+1);for(int i=0;i<=N;i++)d[i]=(i&1)?sub(0,fi[i+1]):fi[i+1];  // (1-e^{-v})/v ; log
    for(int i=1;i<=N;i++){u64 s=mul(i,d[i]);for(int j=1;j<i;j++)s=sub(s,mul(mul(j,l[j]),d[i-j]));l[i]=mul(s,iv[i]);G[i]=sub(0,l[i]);}}
  vector<u64> eps(n);for(int i=0;i<n;i++)eps[i]=(pw(3,i+1)%1000003)+7*i+1000*(i*i+1);
  // cosets: distinct images of h
  vector<pair<vector<int>,vector<int>>> C;{set<vector<int>> seen;vector<int> pm(n);iota(pm.begin(),pm.end(),0);do{for(int s=0;s<(1<<n);s++){vector<int> im(n);for(int i=0;i<n;i++)im[pm[i]]=(s>>i&1)?-h[i]:h[i];if(seen.insert(im).second){vector<int> sg(n);for(int i=0;i<n;i++)sg[i]=(s>>i&1)?-1:1;C.push_back({pm,sg});}}}while(next_permutation(pm.begin(),pm.end()));}
  vector<u64> tot(k,0);
  #pragma omp parallel
  {vector<u64> t(k,0),p2(N+1),pu(N+1),s(N+1),E(N+1),pp;
   #pragma omp for schedule(dynamic,64)
   for(size_t z=0;z<C.size();z++){auto&pm=C[z].first;auto&sg=C[z].second;auto w=[&](const vector<int>&a){i64 v=0;for(int i=0;i<n;i++)v+=(i64)sg[i]*a[i]*(i64)eps[pm[i]];return v<0?P-(u64)(-v):(u64)v;};
     fill(p2.begin(),p2.end(),0);fill(pu.begin(),pu.end(),0);u64 den=1;
     for(auto&a:g2){u64 c=w(a),y=1;for(int i=1;i<=N;i++){y=mul(y,c);p2[i]=add(p2[i],y);}}
     for(auto&a:u){u64 c=w(a),y=1;den=mul(den,c);for(int i=1;i<=N;i++){y=mul(y,c);pu[i]=add(pu[i],y);}}
     den=inv(den);u64 m=w(mu);
     for(int p=0;p<k;p++){for(int i=1;i<=N;i++)s[i]=mul(i,add(mul(F[p][i],p2[i]),mul(G[i],pu[i])));s[1]=add(s[1],m);E[0]=1;for(int i=1;i<=N;i++){u128 ac=0;for(int j=1;j<=i;j++){ac+=(u128)s[j]*E[i-j];if(ac>>125)ac=red(ac);}E[i]=mul(red(ac),iv[i]);}t[p]=add(t[p],mul(E[N],den));}}
   #pragma omp critical
   for(int p=0;p<k;p++)tot[p]=add(tot[p],t[p]);}
  printf("%s",nm.c_str());for(int p=0;p<k;p++)printf(" %llu",(unsigned long long)mul(tot[p],F0[p]));printf("\n");fflush(stdout);}}
