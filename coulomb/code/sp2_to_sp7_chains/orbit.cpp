// Hilbert series, with all sp(n) charges, of the closure of a nilpotent orbit of sp(n) (of its normalisation if it is not normal), from the resolution G x^P g_(>=2) by localisation.  No quiver is used.
// usage: orbit n K x_1 .. x_n part_1 part_2 ...    prints the coefficients of t^0 .. t^K at the fugacities x_i, modulo p = 2^61-1
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef __uint128_t u128; static const u64 P=(1ull<<61)-1;
static inline u64 red(u128 x){u64 r=(u64)(x&P)+(u64)((x>>61)&P)+(u64)(x>>122);while(r>=P)r-=P;return r;}
static inline u64 mul(u64 a,u64 b){return red((u128)a*b);} static inline u64 add(u64 a,u64 b){u64 r=a+b;return r>=P?r-P:r;} static inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+P-b;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;} static u64 inv(u64 a){return pw(a,P-2);}
int main(int c,char**v){int n=atoi(v[1]),K=atoi(v[2]);vector<u64> x(n),xi(n);for(int i=0;i<n;i++){x[i]=strtoull(v[3+i],0,10);xi[i]=inv(x[i]);}
 vector<int> w;for(int i=3+n;i<c;i++){int a=atoi(v[i]);for(int y=a-1;y>-a;y-=2)w.push_back(y);}sort(w.rbegin(),w.rend());vector<int> h(w.begin(),w.begin()+n);   // weights of the neutral element
 vector<u64> tot(K+1,0);set<vector<int>> seen;vector<int> p(n);iota(p.begin(),p.end(),0);
 do for(int sg=0;sg<(1<<n);sg++){vector<int> im(n);for(int i=0;i<n;i++)im[p[i]]=(sg>>i&1)?-h[i]:h[i];if(!seen.insert(im).second)continue;                        // fixed points = Weyl images of h
   vector<u64> y(n),yi(n);for(int i=0;i<n;i++){y[i]=(sg>>i&1)?xi[p[i]]:x[p[i]];yi[i]=(sg>>i&1)?x[p[i]]:xi[p[i]];}
   u64 d=1;vector<u64> g2;auto R=[&](int hv,u64 val,u64 ival){if(hv>0)d=mul(d,sub(1,ival));if(hv>=2)g2.push_back(val);};
   for(int i=0;i<n;i++){R(2*h[i],mul(y[i],y[i]),mul(yi[i],yi[i]));R(-2*h[i],mul(yi[i],yi[i]),mul(y[i],y[i]));for(int j=0;j<i;j++){R(h[i]+h[j],mul(y[i],y[j]),mul(yi[i],yi[j]));R(-h[i]-h[j],mul(yi[i],yi[j]),mul(y[i],y[j]));R(h[i]-h[j],mul(y[i],yi[j]),mul(yi[i],y[j]));R(h[j]-h[i],mul(y[j],yi[i]),mul(yi[j],y[i]));}}
   vector<u64> s(K+1,0);s[0]=inv(d);for(u64 z:g2)for(int i=2;i<=K;i++)s[i]=add(s[i],mul(z,s[i-2]));
   for(int i=0;i<=K;i++)tot[i]=add(tot[i],s[i]);}
 while(next_permutation(p.begin(),p.end()));
 for(auto a:tot)printf("%llu ",a);puts("");}
