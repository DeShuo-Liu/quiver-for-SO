// Values of the Hilbert series of an orbit closure of so(N) or sp(N/2) (of its normalisation) at points x = t^2 of F_p, p = 2^61-1, from the torus fixed points of the resolution G x_P n_2.
// The fixed points (the different vectors u in the Weyl orbit of the neutral element h) are listed directly, and type C is included.
// usage: orbit_series so|sp N number_of_points first_point < partitions ;  output: partition | values
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef unsigned long long u64;typedef long long i64;typedef unsigned __int128 u128;
static const u64 P=(1ULL<<61)-1;
static inline u64 mul(u64 a,u64 b){u128 x=(u128)a*b;u64 r=(u64)(x&P)+(u64)(x>>61);return r>=P?r-P:r;}
static inline u64 add(u64 a,u64 b){u64 r=a+b;return r>=P?r-P:r;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
static u64 inv(u64 a){return pw(a,P-2);}
static u64 md(i64 a){a%=(i64)P;return a<0?a+P:a;}
int main(int argc,char**argv){bool sp=string(argv[1])=="sp";int N=atoi(argv[2]),np=atoi(argv[3]);u64 x0=strtoull(argv[4],0,10);int r=N/2;bool odd=N&1;
  vector<vector<int>> R;for(int i=0;i<r;i++){for(int j=i+1;j<r;j++)for(int s=-1;s<=1;s+=2)for(int t=-1;t<=1;t+=2){vector<int> v(r,0);v[i]=s;v[j]=t;R.push_back(v);}if(odd||sp)for(int s=-1;s<=1;s+=2){vector<int> v(r,0);v[i]=sp?2*s:s;R.push_back(v);}}
  static const i64 VT[10]={1,5,17,53,163,499,1511,4561,13693,41087};vector<i64> rv(R.size());for(size_t k=0;k<R.size();k++){i64 s=0;for(int i=0;i<r;i++)s+=R[k][i]*VT[i];rv[k]=s;}
  string line;while(getline(cin,line)){if(line.empty())continue;istringstream ss(line);vector<int> lam;int a;while(ss>>a)lam.push_back(a);
    vector<int> h;for(int a:lam)for(int i=0;i<a;i++)h.push_back(a-1-2*i);sort(h.rbegin(),h.rend());h.resize(r);
    int M=0,n2=0;for(auto&v:R){int s=0;for(int i=0;i<r;i++)s+=v[i]*h[i];M+=s>0;n2+=s>=2;}
    vector<u64> fi(M+2);fi[0]=1;for(int k=1;k<=M+1;k++)fi[k]=mul(fi[k-1],inv(k));
    auto lg=[&](const vector<u64>&f){vector<u64> l(M+1,0);for(int k=1;k<=M;k++){u64 s=mul(k,f[k]);for(int j=1;j<k;j++)s=add(s,P-mul(mul(j,l[j]),f[k-j]));l[k]=mul(s,inv(k));}return l;};
    vector<u64> f(M+1);for(int k=0;k<=M;k++)f[k]=fi[k+1];auto be=lg(f);for(auto&y:be)y=y?P-y:0;
    vector<vector<u64>> ga(np);vector<u64> g0(np);for(int p=0;p<np;p++){u64 x=x0+p,c=inv(add(1,P-x));for(int k=0;k<=M;k++)f[k]=k?P-mul(mul(x,fi[k]),c):1;auto l=lg(f);for(auto&y:l)y=y?P-y:0;ga[p]=l;g0[p]=pw(c,n2);}
    vector<u64> iv(M+1);for(int k=1;k<=M;k++)iv[k]=inv(k);
    vector<int> ab(r);for(int i=0;i<r;i++)ab[i]=abs(h[i]);sort(ab.begin(),ab.end());bool zero=ab[0]==0;int par=0;for(int x:h)par^=x<0;
    vector<vector<int>> perms;do perms.push_back(ab);while(next_permutation(ab.begin(),ab.end()));
    vector<u64> tot(np,0);
    #pragma omp parallel
    {vector<u64> my(np,0),pn(M+1),pp(M+1),e(M+1);vector<u64> L(M+1);
      #pragma omp for schedule(dynamic,64)
      for(size_t q=0;q<perms.size();q++){auto&pe=perms[q];int nz=0;vector<int> ix;for(int i=0;i<r;i++)if(pe[i])ix.push_back(i);nz=ix.size();
       for(int s=0;s<1<<nz;s++){if(!sp&&!odd&&!zero&&(__builtin_popcount(s)&1)!=par)continue;vector<int> u(pe);for(int i=0;i<nz;i++)if(s>>i&1)u[ix[i]]=-u[ix[i]];
        fill(pn.begin(),pn.end(),0);fill(pp.begin(),pp.end(),0);u64 pr=1;
        for(size_t k=0;k<R.size();k++){int w=0;for(int i=0;i<r;i++)w+=R[k][i]*u[i];if(w<=0)continue;u64 b=md(rv[k]),z=b;pr=mul(pr,b);for(int j=1;j<=M;j++){pn[j]=add(pn[j],z);if(w>=2){if(j&1)pp[j]=add(pp[j],P-z);else pp[j]=add(pp[j],z);}z=mul(z,b);}}
        u64 c=inv(pr);if(M&1)c=P-c;
        for(int p=0;p<np;p++){e[0]=1;vector<u64>&G=ga[p];for(int k=1;k<=M;k++)L[k]=mul(k,add(mul(be[k],pn[k]),mul(G[k],pp[k])));
          for(int k=1;k<=M;k++){u128 s=0;for(int j=1;j<=k;j++){s+=(u128)L[j]*e[k-j];if(s>>125)s=(s&P)+(s>>61);}u64 y=(u64)(s&P)+(u64)((s>>61)&P)+(u64)(s>>122);while(y>=P)y-=P;e[k]=mul(y,iv[k]);}
          my[p]=add(my[p],mul(c,e[M]));}}}
      #pragma omp critical
      for(int p=0;p<np;p++)tot[p]=add(tot[p],my[p]);}
    for(size_t i=0;i<lam.size();i++)printf("%s%d",i?".":"",lam[i]);printf(" |");for(int p=0;p<np;p++)printf(" %llu",mul(tot[p],g0[p]));printf("\n");fflush(stdout);}
}
