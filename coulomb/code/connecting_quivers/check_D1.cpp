// step D' of section 3 (the next flux has rank one, here the double edge appears):  sum_{z,u} K(x,z)V(z)A(z,u)V_SO(4)(u) t^(|u_i+-m|) = sum_{l'} B(l,l')V(l') t^(sum |2x'_i+-m|)   (all l')
#include <bits/stdc++.h>
using namespace std; typedef long long ll; const int T=37; typedef array<ll,T> S;
S geo(int d){S s{};for(int i=0;i<T;i+=d)s[i]=1;return s;} S mul(const S&a,const S&b){S c{};for(int i=0;i<T;i++)if(a[i])for(int j=0;i+j<T;j++)c[i+j]+=a[i]*b[j];return c;}
S casB(int a,int b){ if(a==0)return mul(geo(4),geo(8)); if(b==0||a==b)return mul(geo(2),geo(4)); return mul(geo(2),geo(2));}
S casD(int a,int b){ S s; if(a==0)return mul(geo(4),geo(4)); if(a==b)s=mul(geo(2),geo(4)); else s=mul(geo(2),geo(2)); if(b)for(auto&x:s)x*=2; return s;}
S casU(const vector<int>&l){S s{};s[0]=1;int i=0,n=l.size();while(i<n){int j=i;while(j<n&&l[j]==l[i]){j++;s=mul(s,geo(2*(j-i)));}i=j;}return s;}
int A2(int a,int b){return abs(a+b)+abs(a-b);}
int main(){int R=24; map<vector<int>,S> cU;
 auto add=[&](S&r,const S&p,int e){if(e<0){printf("neg\n");exit(1);}for(int i=0;i+e<T;i++)r[i+e]+=p[i];};
 vector<array<int,4>> L={{0,0,0,0},{1,0,0,0},{1,1,0,0},{1,1,1,0},{2,0,0,0},{2,1,0,0},{2,1,1,0},{2,2,1,0},{3,1,0,0},{3,2,1,0}};
 for(auto l:L)for(int m0=0;m0<=4;m0++){int X[3]={l[0]+l[1]-l[2]-l[3],l[0]-l[1]+l[2]-l[3],l[0]-l[1]-l[2]+l[3]}; S a{},b{};
  for(int z1=0;z1<=R;z1++)for(int z2=0;z2<=z1;z2++){int V1=z1+z2,V2=z1-z2; if(((V1-X[0])&1))continue; int e=0;for(int i=0;i<3;i++)e+=A2(X[i],V1)+A2(X[i],V2); e=e/2-6*z1-2*z2; S c=casB(z1,z2);
   for(int p=0;p<=R;p++)for(int q=0;q<=p;q++){int f=e+A2(z1,p)+A2(z1,q)+A2(z2,p)+A2(z2,q)-4*p+A2(p,m0)+A2(q,m0); if(f<T)add(a,mul(c,casD(p,q)),f);}}
  const int W=12; for(int m1=-W;m1<=W;m1++)for(int m2=-W;m2<=m1;m2++)for(int m3=-W;m3<=m2;m3++)for(int m4=-W;m4<=m3;m4++){
   int m[4]={m1,m2,m3,m4},e=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)e+=abs(l[i]-m[j]); e-=2*(3*m1+m2-m3-3*m4); int x[3]={m1+m2-m3-m4,m1-m2+m3-m4,m1-m2-m3+m4};for(int i=0;i<3;i++)e+=A2(x[i],m0);
   if(e<T){vector<int> key={m1-m2?1:0,m2-m3?1:0,m3-m4?1:0};auto it=cU.find(key);if(it==cU.end())it=cU.emplace(key,casU({m1,m2,m3,m4})).first;add(b,it->second,e);}}
  printf("l=%d%d%d%d m=%d %s  ",l[0],l[1],l[2],l[3],m0,a==b?"equal":"DIFFERENT"); int n=0; for(int i=0;i<T&&n<5;i++)if(a[i]||b[i]){printf(" t^%d:%lld/%lld",i,a[i],b[i]);n++;} puts("");}
}
