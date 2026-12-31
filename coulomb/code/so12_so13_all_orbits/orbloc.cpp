// Hilbert series of the functions on G x_P n_2 for a nilpotent orbit of so(N) (closure, or its normalisation), at several points x = t^2 of the field with p = 2^61-1
// elements, by the fixed points of the torus on G/P.  The torus element is exp(e v) with a fixed integer vector v; every fixed point is a Laurent series in e with a
// pole of order dim G/P, and the coefficient of e^0 of the sum is the value at the identity.
// usage: orbloc N number_of_points first_point < partitions (one per line, parts separated by blanks);  output: partition | values at x = first_point, first_point+1, ...
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef unsigned long long u64;typedef long long i64;typedef unsigned __int128 u128;
static const u64 P=(1ULL<<61)-1;
static inline u64 mul(u64 a,u64 b){u128 x=(u128)a*b;u64 r=(u64)(x&P)+(u64)(x>>61);return r>=P?r-P:r;}
static inline u64 add(u64 a,u64 b){u64 r=a+b;return r>=P?r-P:r;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
static u64 inv(u64 a){return pw(a,P-2);}
static u64 md(i64 a){a%=(i64)P;return a<0?a+P:a;}
int main(int argc,char**argv){int N=atoi(argv[1]),np=atoi(argv[2]);u64 x0=strtoull(argv[3],0,10);int r=N/2;bool odd=N&1;
  vector<vector<int>> R;for(int i=0;i<r;i++){for(int j=i+1;j<r;j++)for(int s=-1;s<=1;s+=2)for(int t=-1;t<=1;t+=2){vector<int> v(r,0);v[i]=s;v[j]=t;R.push_back(v);}if(odd)for(int s=-1;s<=1;s+=2){vector<int> v(r,0);v[i]=s;R.push_back(v);}}
  string line;while(getline(cin,line)){if(line.empty())continue;istringstream ss(line);vector<int> lam;int a;while(ss>>a)lam.push_back(a);
    vector<int> h;for(int a:lam)for(int i=0;i<a;i++)h.push_back(a-1-2*i);sort(h.rbegin(),h.rend());h.resize(r);
    vector<int> neg,n2;for(size_t k=0;k<R.size();k++){int s=0;for(int i=0;i<r;i++)s+=R[k][i]*h[i];if(s>0)neg.push_back(k);if(s>=2)n2.push_back(k);}
    int M=neg.size();                                                   // order of the pole
    // log(y/(e^y-1)) = sum beta_k y^k,  -log(1-x e^y) = g_0 + sum_{k>0} g_k y^k
    vector<u64> fi(M+2);fi[0]=1;for(int k=1;k<=M+1;k++)fi[k]=mul(fi[k-1],inv(k));
    auto lg=[&](const vector<u64>&f){vector<u64> l(M+1,0);for(int k=1;k<=M;k++){u64 s=mul(k,f[k]);for(int j=1;j<k;j++)s=add(s,P-mul(mul(j,l[j]),f[k-j]));l[k]=mul(s,inv(k));}return l;};      // log of a series with f_0 = 1
    vector<u64> f(M+1);for(int k=0;k<=M;k++)f[k]=fi[k+1];auto be=lg(f);for(auto&y:be)y=y?P-y:0;                                                                                  // (e^y-1)/y
    vector<vector<u64>> ga(np);vector<u64> g0(np);for(int p=0;p<np;p++){u64 x=x0+p,c=inv(add(1,P-x));for(int k=0;k<=M;k++)f[k]=k?P-mul(mul(x,fi[k]),c):1;auto l=lg(f);for(auto&y:l)y=y?P-y:0;ga[p]=l;g0[p]=pw(c,n2.size());}
    vector<u64> iv(M+1);for(int k=1;k<=M;k++)iv[k]=inv(k);
    // fixed points: signed permutations of h, one for each different vector w h (even number of signs for N even)
    map<vector<int>,pair<vector<int>,vector<int>>> F;{vector<int> p(r);iota(p.begin(),p.end(),0);do{for(int s=0;s<1<<r;s++){if(!odd&&__builtin_popcount(s)%2)continue;vector<int> w(r);for(int i=0;i<r;i++)w[p[i]]=(s>>i&1)?-h[i]:h[i];if(!F.count(w)){vector<int> sg(r);for(int i=0;i<r;i++)sg[i]=(s>>i&1)?-1:1;F[w]={p,sg};}}}while(next_permutation(p.begin(),p.end()));}
    vector<pair<vector<int>,vector<int>>> W;for(auto&k:F)W.push_back(k.second);
    static const int VT[8]={1,5,17,53,163,499,1511,4561};
    vector<u64> tot(np,0);
    #pragma omp parallel
    {vector<u64> my(np,0),pn(M+1),pp(M+1),e(M+1);
      #pragma omp for schedule(static)
      for(size_t q=0;q<W.size();q++){auto&pe=W[q].first;auto&sg=W[q].second;auto val=[&](int k){i64 s=0;for(int i=0;i<r;i++)s+=(i64)R[k][i]*sg[i]*VT[pe[i]];return s;};
        fill(pn.begin(),pn.end(),0);fill(pp.begin(),pp.end(),0);u64 pr=1;
        for(int k:neg){u64 b=md(val(k)),z=b;pr=mul(pr,b);for(int j=1;j<=M;j++){pn[j]=add(pn[j],z);z=mul(z,b);}}
        for(int k:n2){u64 b=md(-val(k)),z=b;for(int j=1;j<=M;j++){pp[j]=add(pp[j],z);z=mul(z,b);}}
        u64 c=inv(pr);if(M&1)c=P-c;                                     // 1/(1-e^y) = -(1/y) y/(e^y-1)
        for(int p=0;p<np;p++){e[0]=1;vector<u64>&G=ga[p];u64 L[80];for(int k=1;k<=M;k++)L[k]=mul(k,add(mul(be[k],pn[k]),mul(G[k],pp[k])));
          for(int k=1;k<=M;k++){u128 s=0;for(int j=1;j<=k;j++){s+=(u128)L[j]*e[k-j];if(s>>125)s=(s&P)+(s>>61);}u64 y=(u64)(s&P)+(u64)((s>>61)&P)+(u64)(s>>122);while(y>=P)y-=P;e[k]=mul(y,iv[k]);}
          my[p]=add(my[p],mul(c,e[M]));}}
      #pragma omp critical
      for(int p=0;p<np;p++)tot[p]=add(tot[p],my[p]);}
    for(size_t i=0;i<lam.size();i++)printf("%s%d",i?".":"",lam[i]);printf(" |");for(int p=0;p<np;p++)printf(" %llu",mul(tot[p],g0[p]));printf("\n");fflush(stdout);}
}
