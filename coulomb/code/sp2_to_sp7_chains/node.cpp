// The function T_k(t; x; s) of an Sp(k) node with 4k half-hypermultiplets, taken at one of the two most singular points of its Coulomb branch, with background flux s of SO(4k):
//   s = (s_1 >= s_2 >= ... >= s_(2k-1) >= |s_2k|) integers (the fluxes of the neighbouring SO nodes, and zeros).
// It is the Hall-Littlewood formula for the theory T_rho[SO(4k)] with rho = (2k,2k):
//   T_k = t^(2 sum_i (2k-i) s_i) (1-t^2)^(2k) K(x) sum_w w[ a^s prod_(roots alpha > 0) (1 - t^2 a^-alpha)/(1 - a^-alpha) ] ,   a_i = x t^(2k+1-2i) ,  i = 1..2k   (for odd k with s_2k -> -s_2k),
//   K(x) = prod_(i=1..k) 1/[ (1-t^(4i)) (1-x^2 t^(4i-2)) (1-t^(4i-2)) (1-x^-2 t^(4i-2)) ] ,   w in the Weyl group of so(4k); only 2^(2k-1) of its elements give a term that is not zero.
// T_k = t^e (prod_i chi_(s_(2i-1)-s_2i)(x) + O(t^2)) with e = (2k-1) s_1 + (2k-3)(s_2+s_3) + ... + (s_(2k-2)+s_(2k-1)) - s_2k .
// usage: node x_1 x_2 ...    numbers modulo p = 2^61-1 ;  input lines "j k K s_1 .. s_2k" ;  output "e c_0 .. c_K" with T_k(t; x_j; s) = t^e sum_i c_i t^i modulo p   (j counts from 0)
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef __uint128_t u128; static const u64 P=(1ull<<61)-1;
static inline u64 red(u128 x){u64 r=(u64)(x&P)+(u64)((x>>61)&P)+(u64)(x>>122);while(r>=P)r-=P;return r;}
static inline u64 mul(u64 a,u64 b){return red((u128)a*b);} static inline u64 add(u64 a,u64 b){u64 r=a+b;return r>=P?r-P:r;} static inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+P-b;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;} static u64 inv(u64 a){return pw(a,P-2);}
int main(int ac,char**av){vector<u64> XS;for(int i=1;i<ac;i++)XS.push_back(strtoull(av[i],0,10)); vector<string> in;string line;while(getline(cin,line))if(!line.empty())in.push_back(line);vector<string> out(in.size());
 #pragma omp parallel for schedule(dynamic,1)
 for(size_t z=0;z<in.size();z++){istringstream q(in[z]);int j0,k,K;q>>j0>>k>>K;int N=2*k;vector<int> s(N);for(int&v:s)q>>v;
  int e0=0,delta=0;for(int i=0;i<N;i++)e0+=(2*k-1-2*((i+1)/2))*s[i]; if(k%2)s[N-1]=-s[N-1]; for(int i=0;i<N;i++)delta+=2*(N-1-i)*s[i];
  u64 x=XS[j0],xi=inv(x);const int R=2*(abs(s[0])*N+8)+64;vector<u64> px(2*R+1);px[R]=1;for(int e=1;e<=R;e++){px[R+e]=mul(px[R+e-1],x);px[R-e]=mul(px[R-e+1],xi);}
  vector<u64> om(9),iom(9);for(int e=-4;e<=4;e++)if(e){om[e+4]=sub(1,px[R+e]);iom[e+4]=inv(om[e+4]);}
  vector<array<int,2>> den;for(int i=1;i<=k;i++){for(int e:{2,0,-2})den.push_back({4*i-2,e});den.push_back({4*i,0});}
  vector<u64> tot(K+1,0);const int EM=8*k+8;vector<int> cnt((2*EM+1)*5);auto C=[&](int E,int X)->int&{return cnt[(E+EM)*5+X/2+2];};         // multiplicity of the factor (1 - t^E x^X)
  for(int m=0;m<(1<<N);m++){if(__builtin_popcount(m)&1)continue;                                                                                 // the entries at the positions in m are a_1^-1, a_2^-1, ..., the others a_2k, a_(2k-1), ...
    int ra=0,rb=0;vector<array<int,2>> v(N);for(int p=0;p<N;p++){if(m>>p&1){ra++;v[p]={-1,-(2*k+1-2*ra)};}else{rb++;v[p]={1,-(2*k+1-2*rb)};}}
    int ve=delta,xe=0;for(int p=0;p<N;p++){ve+=v[p][1]*s[p];xe+=v[p][0]*s[p];}
    fill(cnt.begin(),cnt.end(),0);C(2,0)+=N;for(auto&d:den)C(d[0],d[1])--;
    for(int p=0;p<N;p++)for(int r=p+1;r<N;r++)for(int g=-1;g<=1;g+=2){int X=-(v[p][0]+g*v[r][0]),E=-(v[p][1]+g*v[r][1]);C(E+2,X)++;C(E,X)--;}
    u64 c=px[R+xe];bool zero=false;vector<array<int,3>> fac;
    for(int E=-EM;E<=EM&&!zero;E++)for(int X=-4;X<=4;X+=2){int mu=cnt[(E+EM)*5+X/2+2];if(!mu)continue;
      if(E==0){if(X==0){if(mu>0)zero=true;continue;}u64 f=mu>0?om[X+4]:iom[X+4];for(int i=0;i<abs(mu);i++)c=mul(c,f);continue;}
      if(E<0){ve+=mu*E;u64 f=mu>0?px[R+X]:px[R-X];for(int i=0;i<abs(mu);i++)c=mul(c,sub(0,f));fac.push_back({-E,-X,mu});} else fac.push_back({E,X,mu});}
    if(zero)continue;int L=K-(ve-e0)+1;if(L<=0)continue;vector<u64> S(L,0);S[0]=c;
    for(auto&f:fac){u64 y=px[R+f[1]];int E=f[0];if(E>=L)continue;for(int i=0;i<abs(f[2]);i++){if(f[2]>0)for(int j=L-1;j>=E;j--)S[j]=sub(S[j],mul(y,S[j-E]));else for(int j=E;j<L;j++)S[j]=add(S[j],mul(y,S[j-E]));}}
    for(int j=0;j<L;j++){int o=ve-e0+j;if(o>=0)tot[o]=add(tot[o],S[j]);}}
  ostringstream o;o<<e0;for(auto a:tot)o<<" "<<a;out[z]=o.str();}
 for(auto&l:out)printf("%s\n",l.c_str());}
