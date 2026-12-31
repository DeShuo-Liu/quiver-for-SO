// ../so5_to_so11_all_orbits/serz.cpp with two more kinds of nodes: 'e r' is an SO(2r) node with a reflection (O(2r)^-), 'v r' is a U(r) node with the sign (-1)^(sum of its fluxes).
// Series of a tree quiver through t^(2K) with topological fugacities, modulo p = 2^31-1.  One job per line on stdin:
//   nodes | edges | shifts ; shifts ... | w_1 w_2 ...          (w_i = square root of the fugacity of node i, 1 if the node has none)      output: coefficients of t^0, t^1, ..., t^(2K)
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef long long i64;static const i64 MP=2147483647LL;static int K,M;
static i64 pw(i64 a,i64 e){a%=MP;if(e<0)return pw(pw(a,MP-2),-e);i64 r=1;while(e){if(e&1)r=r*a%MP;a=a*a%MP;e>>=1;}return r;}
struct Nd{char T;int r,f;i64 w;bool R=false,S=false;};struct Ed{int i,j,k;};static const int KA[6]={1,1,2,1,3,1},KB[6]={1,1,1,2,1,3},RV[6]={0,1,3,2,5,4};
struct P{int n=0;vector<vector<int>> x;vector<int> V,F;vector<vector<i64>> D;};
static P pts(const Nd&N,int cut2,int s){char T=N.T;bool R=N.R;int r=N.r;P p;bool U=T=='u'||T=='a';vector<int> v;for(int a=s;a<=cut2;a+=2){v.push_back(a);if(U&&a)v.push_back(-a);}vector<int> c;function<void(int)> rec=[&](int i){if((int)c.size()==r){p.x.push_back(c);return;}for(int j=i;j<(int)v.size();j++){c.push_back(v[j]);rec(j);c.pop_back();}};rec(0);p.n=p.x.size();
  if(R){vector<vector<int>> y;for(auto&x:p.x)if(find(x.begin(),x.end(),0)!=x.end())y.push_back(x);p.x=y;p.n=y.size();}
  for(auto&x:p.x){int V=0,F=0,S=0;bool z=false;for(int i=0;i<r;i++){F+=abs(x[i]);S+=x[i];z|=!x[i];for(int j=i+1;j<r;j++)V-=U?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}if(T=='c')V-=4*F;if(T=='b')V-=2*F;if(T=='a')V=0;p.V.push_back(V/2);p.F.push_back(F);
    i64 w=1;if(U){w=pw(N.w,S);if(N.S&&(S/2)%2)w=(MP-w)%MP;}else if(T=='d'&&!z)w=r==1?(pw(N.w,S)+pw(N.w,-S))%MP:2;
    map<int,int> cnt;for(int a:x)cnt[U?a:abs(a)]++;vector<i64> d(M+1,0);d[0]=w;auto mul=[&](int g){for(int i=2*g;i<=M;i++)d[i]=(d[i]+d[i-2*g])%MP;};for(auto&k:cnt){int c=k.second;if(U||k.first)for(int j=1;j<=c;j++)mul(j);else if(T=='d'){for(int j=1;j<c;j++)mul(2*j);if(R)for(int i=2*c;i<=M;i++)d[i]=(d[i]+MP-d[i-2*c])%MP;else mul(c);}else for(int j=1;j<=c;j++)mul(2*j);}p.D.push_back(d);}return p;}
int main(int argc,char**argv){K=atoi(argv[1]);M=2*K;vector<string> L;string l;while(getline(cin,l))if(l.size())L.push_back(l);vector<string> O(L.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t w=0;w<L.size();w++){vector<string> p;{string x;stringstream s(L[w]);while(getline(s,x,'|'))p.push_back(x);}vector<Nd> N;{istringstream s(p[0]);string t;while(s>>t){Nd n;n.T=t[0];n.f=0;n.w=1;if(n.T=='e'){n.T='d';n.R=true;}if(n.T=='v'){n.T='u';n.S=true;}n.r=atoi(t.c_str()+1);auto q=t.find('[');if(q!=string::npos)n.f=atoi(t.c_str()+q+1);N.push_back(n);}}int n=N.size();
    vector<Ed> E;{istringstream s(p[1]);string t;while(s>>t){size_t a=t.find_first_of("-=<>"),b=t.find_last_of("-=<>");string k=t.substr(a,b-a+1);static const vector<string> KS={"-","=",">","<",">>","<<"};E.push_back({atoi(t.c_str()),atoi(t.c_str()+b+1),(int)(find(KS.begin(),KS.end(),k)-KS.begin())});}}
    vector<vector<int>> SH;{string x;stringstream s(p[2]);while(getline(s,x,';')){istringstream y(x);vector<int> v;int a;while(y>>a)v.push_back(a);if(v.size())SH.push_back(v);}}{istringstream s(p[3]);for(int i=0;i<n;i++)s>>N[i].w;}
    // scale of every node: levels per unit of flux
    vector<vector<pair<int,int>>> nb(n);for(auto&e:E){nb[e.i].push_back({e.j,e.k});nb[e.j].push_back({e.i,RV[e.k]});}vector<double> sc(n,0);sc[0]=1;vector<int> st={0};while(st.size()){int i=st.back();st.pop_back();for(auto&x:nb[i])if(!sc[x.first]){sc[x.first]=sc[i]*KB[x.second]/KA[x.second];st.push_back(x.first);}}double mn=*min_element(sc.begin(),sc.end()),mx=0;for(auto&x:sc){x/=mn;mx=max(mx,x);}
    vector<i64> tot(M+1,0);for(auto&sh:SH){struct R{vector<int> B;vector<vector<i64>> c;P p;};
      function<R(int,int)> rec=[&](int i,int par){R o;int cut=(int)floor(2*K*mx/sc[i]+1e-9);if((cut&1)!=sh[i])cut--;if(cut<sh[i])cut=sh[i];o.p=pts(N[i],cut,sh[i]);o.B.resize(o.p.n);o.c=o.p.D;for(int a=0;a<o.p.n;a++)o.B[a]=2*o.p.V[a]+N[i].f*o.p.F[a];          // twice the exponent
        for(auto&x:nb[i])if(x.first!=par){int j=x.first,k=x.second;R c=rec(j,i);bool uu=(N[i].T=='u'||N[i].T=='a')&&(N[j].T=='u'||N[j].T=='a');
          vector<int> e(c.p.n);for(int a=0;a<o.p.n;a++){int m=INT_MAX;for(int b=0;b<c.p.n;b++){int v=0;for(int y:o.p.x[a])for(int z:c.p.x[b])v+=uu?abs(KA[k]*y-KB[k]*z):abs(KA[k]*y+KB[k]*z)+abs(KA[k]*y-KB[k]*z);if(N[i].T=='b')for(int z:c.p.x[b])v+=KB[k]*abs(z);if(N[j].T=='b')for(int y:o.p.x[a])v+=KA[k]*abs(y);v*=k==1?2:1;e[b]=c.B[b]+v;m=min(m,e[b]);}
            vector<i64> s(2*M+1,0);for(int b=0;b<c.p.n;b++){int d=e[b]-m;if(d<=2*M){if(d&1)continue;for(int q=0;2*q+d<=2*M;q++)s[2*q+d]=(s[2*q+d]+c.c[b][q])%MP;}}vector<i64> t(M+1,0);for(int u=0;u<=M;u++)if(s[2*u])for(int v=0;u+v<=M;v++)t[u+v]=(t[u+v]+s[2*u]*o.c[a][v])%MP;o.c[a]=t;o.B[a]+=m;}}
        return o;};R o=rec(0,-1);for(int a=0;a<o.p.n;a++){if(o.B[a]&1){tot[0]=-1;break;}for(int q=0;q+o.B[a]/2<=M;q++)if(q+o.B[a]/2>=0)tot[q+o.B[a]/2]=(tot[q+o.B[a]/2]+o.c[a][q])%MP;}}
    for(auto v:tot)O[w]+=to_string(v)+" ";}
  for(auto&o:O)puts(o.c_str());}
