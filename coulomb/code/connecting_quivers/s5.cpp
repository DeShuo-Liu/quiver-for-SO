// S5 through t^N for fixed m, n (given as 2m, 2n).  Left: A,B,C,D (Sp(1) fluxes), y in Sp(2) without the roots y1+-y2; right: f in U(4) with 2 flavours, Y in Sp(2)
#include <bits/stdc++.h>
using namespace std; typedef long long i64;
int N,NY; typedef vector<i64> S;
static void cas(S&p,int d){for(size_t i=2*d;i<p.size();i++)p[i]+=p[i-2*d];}
static int a0(int x){return abs(x);}
int main(int c,char**v){int m=atoi(v[1]),n=atoi(v[2]);N=atoi(v[3]);NY=3*N+a0(m)+a0(n);              // all fluxes doubled, exponents doubled
  auto a=[](int x){return abs(x);};
  // right: r=(m+n,m-n)/2 -> doubled r1=m+n, r2=m-n
  S R(N+1,0),Lh(N+1,0); int r1=m+n,r2=m-n,L=2*NY+4;
  // for given SO(6)-type flux (n1,n2,n3): sum over Y.  doubled quantities
  auto Ysum=[&](int n1,int n2,int n3,S&out,int base,map<array<int,3>,S>&memo)->S&{array<int,3> k={a(n1),a(n2),a(n3)};sort(k.begin(),k.end());auto it=memo.find(k);if(it!=memo.end())return it->second;S p0(NY+1,0);
      vector<S> g(5,S(NY+1,0)); int cls=((r1%2)+2)%2;
      for(int y1=cls;y1<=L;y1+=2)for(int y2=cls;y2<=y1;y2+=2){int e=-4*y1-4*y2-2*(y1+y2)-2*(y1-y2);for(int y:{y1,y2})for(int q:{k[0],k[1],k[2],a(r1),a(r2)})e+=2*max(y,q);
          if(e>2*NY)continue; if(e&1){puts("odd");exit(1);} int t=y1==y2?(y1?1:2):(y2?0:3);g[t][e/2]++;}
      // stabilisers: generic (1,1); y1=y2>0: U(2) (1,2); 0,0: Sp(2) (2,4); y2=0: (1,2)
      cas(g[0],1);cas(g[0],1);cas(g[1],1);cas(g[1],2);cas(g[2],2);cas(g[2],4);cas(g[3],1);cas(g[3],2);for(int t=0;t<4;t++)for(int i=0;i<=NY;i++)p0[i]+=g[t][i];return memo[k]=p0;};
  map<array<int,3>,S> memo;S dummy; int F=N/2+a(m)+a(n)+2;
  map<vector<int>,S> acc;
  // f integer or half-odd?  f doubled; class: n(f)=f1+f2-f3-f4 must be = r1 mod 1 : integer for both classes, so r must be integer; f in Z/2 common class
  for(int cl=0;cl<1;cl++)for(int f1=-2*F+cl;f1<=2*F;f1+=2)for(int f2=-2*F+cl;f2<=f1;f2+=2)for(int f3=-2*F+cl;f3<=f2;f3+=2)for(int f4=-2*F+cl;f4<=f3;f4+=2){
     int e=2*(a(f1)+a(f2)+a(f3)+a(f4))-2*((f1-f2)+(f1-f3)+(f1-f4)+(f2-f3)+(f2-f4)+(f3-f4)); int n1=f1+f2-f3-f4,n2=f1-f2+f3-f4,n3=f1-f2-f3+f4; if(((n1%2)+2)%2!=((r1%2)+2)%2)continue;
     // lower bound for the Y sum is taken from its first nonzero order
     S&p=Ysum(n1,n2,n3,dummy,0,memo); int lo=0;while(lo<=NY&&!p[lo])lo++; if(lo>NY)continue; if(e&1){puts("odd f");return 1;} if(e/2+lo>N)continue;
     vector<int> mult;int u=1;int fs[4]={f1,f2,f3,f4};for(int i=1;i<4;i++)if(fs[i]==fs[i-1])u++;else{mult.push_back(u);u=1;}mult.push_back(u);sort(mult.begin(),mult.end());auto&A=acc[mult];if(A.empty())A.assign(N+1,0);
     for(int i=lo;i<=NY;i++)if(i+e/2>=0&&i+e/2<=N)A[i+e/2]+=p[i];}
  for(auto&x:acc){S p=x.second;for(int u:x.first)for(int d=1;d<=u;d++)cas(p,d);for(int i=0;i<=N;i++)R[i]+=p[i];}
  // left.  M=m/2, N=n/2 fixed; A,B,C,D>=0 (doubled a,b,c,d); M sees A+-C, N sees B+-D; y sees A+-B, C+-D
  int G=N+a(m)+a(n)+2; map<array<int,4>,S> gy;                                      // y-sum per (|A+B|,|A-B|,|C+D|,|C-D|): product over y1,y2 with type e: sum over y1>=y2 with weight, only -2|2y|
  auto Y2=[&](int p,int q,int r,int s)->S&{array<int,4> k={p,q,r,s};sort(k.begin(),k.end());auto it=gy.find(k);if(it!=gy.end())return it->second;S g0(NY+1,0),g1(NY+1,0),g2(NY+1,0),g3(NY+1,0);int cls=p%2;
     for(int y1=cls;y1<=2*NY+2;y1+=2)for(int y2=cls;y2<=y1;y2+=2){int e=-4*y1-4*y2;for(int y:{y1,y2})for(int x:k)e+=2*max(y,x);if(e>2*NY)continue;S&g=y1==y2?(y1?g1:g2):(y2?g0:g3);g[e/2]++;}
     cas(g0,1);cas(g0,1);cas(g1,1);cas(g1,2);cas(g2,2);cas(g2,4);cas(g3,1);cas(g3,2);for(int i=0;i<=NY;i++)g0[i]+=g1[i]+g2[i]+g3[i];return gy[k]=g0;};
  vector<S> acL(5,S(N+1,0)); int M=a(m),Nn=a(n);
  for(int A=0;A<=G;A++)for(int C=0;C<=G;C++){if((A+C+M)%2)continue;int e1=2*max(M,A+C)+2*max(M,a(A-C))-4*A-4*C;for(int B=0;B<=G;B++){for(int D=0;D<=G;D++){if((B+D+Nn)%2)continue;if((A+B+C+D)%2)continue;
      int e=e1+2*max(Nn,B+D)+2*max(Nn,a(B-D))-4*B-4*D;S&p=Y2(A+B,a(A-B),C+D,a(C-D));int lo=0;while(lo<=NY&&!p[lo])lo++;if(lo>NY||e/2+lo>N)continue;if(e&1){puts("odd L");return 1;}int z=(A==0)+(B==0)+(C==0)+(D==0);for(int i=lo;i<=NY;i++)if(i+e/2>=0&&i+e/2<=N)acL[z][i+e/2]+=p[i];}}}
  for(int z=0;z<5;z++){for(int i=0;i<4-z;i++)cas(acL[z],1);for(int i=0;i<z;i++)cas(acL[z],2);for(int i=0;i<=N;i++)Lh[i]+=acL[z][i];}
  bool ok=Lh==R;printf("2m=%d 2n=%d through t^%d: %s",m,n,N,ok?"equal":"DIFFERENT");puts("");}
