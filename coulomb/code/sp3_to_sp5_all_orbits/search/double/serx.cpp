// Series of the candidates of tree2 through t^(2K), sector by sector, and comparison with the orbits: only candidates for which some subgroup of sectors agrees are kept.
// usage: ser K targets.txt < candidates > survivors
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef long long i64;
// base type and number of loops of a node type: a A B C D = U(r) with 1..5 adjoints, e E F G H = Sp(r) with 1..5 second antisymmetrics, h I J K M = SO(2r) with 1..5 adjoints
static char bs(char T){return strchr("uaABCD",T)?'u':strchr("ceEFGH",T)?'c':'d';}static int lp(char T){for(const char*s:{"uaABCD","ceEFGH","dhIJKM"}){const char*q=strchr(s,T);if(q)return q-s;}return 0;}
static int K,M;                                                 // exponents of t up to M=2K
struct P{int n=0;vector<vector<int>> x;vector<int> V,F,w;vector<vector<i64>> D;};
static map<tuple<char,int,int,int>,P> PT;static map<tuple<string,int,int>,vector<int>> EM;static omp_lock_t L1,L2;
static const P& pts(char T,int r,int sh,int s){                 // sh=1: short side
  omp_set_lock(&L1);auto it=PT.find({T,r,sh,s});if(it!=PT.end()){auto&q=it->second;omp_unset_lock(&L1);return q;}
  P p;bool U=bs(T)=='u';int top=sh?4*K:(s?2*K-1:2*K);vector<int> v;for(int a=s;a<=top;a+=2){v.push_back(a);if(U&&a)v.push_back(-a);}vector<int> c;function<void(int)> rec=[&](int i){if((int)c.size()==r){p.x.push_back(c);return;}for(int j=i;j<(int)v.size();j++){c.push_back(v[j]);rec(j);c.pop_back();}};rec(0);p.n=p.x.size();
  for(auto&x:p.x){int V=0,F=0;bool z=false;for(int i=0;i<r;i++){F+=abs(x[i]);z|=!x[i];for(int j=i+1;j<r;j++)V-=U?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}V*=1-lp(T);if(bs(T)=='c')V-=4*F;p.V.push_back(V/2);p.F.push_back(F);p.w.push_back(bs(T)=='d'&&!z?2:1);
    map<int,int> cnt;for(int a:x)cnt[U?a:abs(a)]++;vector<i64> d(M+1,0);d[0]=1;auto mul=[&](int g){for(int i=2*g;i<=M;i++)d[i]+=d[i-2*g];};for(auto&k:cnt){int c=k.second;if(U||k.first)for(int j=1;j<=c;j++)mul(j);else if(bs(T)=='d'){for(int j=1;j<c;j++)mul(2*j);mul(c);}else for(int j=1;j<=c;j++)mul(2*j);}p.D.push_back(d);}
  auto&q=PT[{T,r,sh,s}]=p;omp_unset_lock(&L1);return q;}
static const int KA[7]={1,1,2,1,2,1,1},KB[7]={1,1,1,2,1,2,1},KM[7]={1,2,1,1,2,2,4},KR[7]={0,1,3,2,5,4,6};static int ksym(char c){return string("-=><RLQ").find(c);}
struct Nd{char T;int r,f;};struct Ed{int i,j,k;};               // k 0 '-',1 '=',2 '>',3 '<' seen from i
static string kname(const Nd&a,const Nd&b,int k){return string(1,a.T)+to_string(a.r)+"_"+string(1,b.T)+to_string(b.r)+"_"+to_string(k);}
static const vector<int>& em(const Nd&a,int sa,int ha,const Nd&b,int sb,int hb,int k){const P&A=pts(a.T,a.r,sa,ha),&B=pts(b.T,b.r,sb,hb);omp_set_lock(&L2);auto key=make_tuple(kname(a,b,k),sa*2+sb,ha*2+hb);auto it=EM.find(key);if(it!=EM.end()){auto&q=it->second;omp_unset_lock(&L2);return q;}
  omp_unset_lock(&L2);vector<int> m((size_t)A.n*B.n);bool uu=bs(a.T)=='u'&&bs(b.T)=='u';int ka=KA[k],kb=KB[k],m2=KM[k];for(int i=0;i<A.n;i++)for(int j=0;j<B.n;j++){int e=0;for(int x:A.x[i])for(int y:B.x[j])e+=uu?abs(ka*x-kb*y):abs(ka*x+kb*y)+abs(ka*x-kb*y);m[(size_t)i*B.n+j]=e*m2/2;}
  omp_set_lock(&L2);auto&q=EM[key];if(q.empty())q=m;omp_unset_lock(&L2);return q;}
static bool ODD=false;
int main(int argc,char**argv){ODD=argc>3;K=atoi(argv[1]);M=2*K;omp_init_lock(&L1);omp_init_lock(&L2);map<string,vector<i64>> TG;{ifstream f(argv[2]);string l;while(getline(f,l)){istringstream s(l);string n;s>>n;i64 v;while(s>>v)TG[n].push_back(v);}}
  vector<string> L;string l;while(getline(cin,l))if(l.size())L.push_back(l);vector<char> keep(L.size(),0);
  #pragma omp parallel for schedule(dynamic,4)
  for(size_t w=0;w<L.size();w++){size_t a=L[w].find('|'),b=L[w].find('|',a+1);string who=L[w].substr(0,a);vector<Nd> N;vector<vector<pair<int,int>>> nb;{istringstream s(L[w].substr(a+1,b-a-1));string t;while(s>>t){Nd n;n.T=t[0];n.f=0;n.r=atoi(t.c_str()+1);auto q=t.find('[');if(q!=string::npos)n.f=atoi(t.c_str()+q+1);N.push_back(n);}}
    int n=N.size();nb.resize(n);vector<int> col(n,0),comp(n);iota(comp.begin(),comp.end(),0);function<int(int)> fd=[&](int x){while(comp[x]!=x)x=comp[x];return x;};vector<Ed> E;{istringstream s(L[w].substr(b+1));string t;while(s>>t){size_t q=t.find_first_of("-=<>RLQ");Ed e;e.i=atoi(t.c_str());e.j=atoi(t.c_str()+q+1);e.k=ksym(t[q]);E.push_back(e);if(KA[e.k]==KB[e.k])comp[fd(e.j)]=fd(e.i);nb[e.i].push_back({e.j,e.k});nb[e.j].push_back({e.i,KR[e.k]});}}
    set<int> sh,odd;for(auto&e:E){if(KA[e.k]>KB[e.k])sh.insert(fd(e.j));if(KB[e.k]>KA[e.k])sh.insert(fd(e.i));}for(int i=0;i<n;i++)if(N[i].f&1)odd.insert(fd(i));vector<int> fr;for(int i=0;i<n;i++)if(fd(i)==i&&!sh.count(i)&&!odd.count(i))fr.push_back(i);
    for(int i=0;i<n;i++)col[i]=sh.count(fd(i));int S=1<<fr.size();vector<vector<i64>> H(S);
    for(int m=0;m<S;m++){vector<int> hs(n,0);for(int i=0;i<n;i++)for(size_t q=0;q<fr.size();q++)if(fr[q]==fd(i))hs[i]=m>>q&1;
      // B: minimal exponents may be negative inside a branch, so keep series relative to a per-point offset
      struct R{vector<int> B;vector<vector<i64>> c;};function<R(int,int)> rec=[&](int i,int p){const P&Q=pts(N[i].T,N[i].r,col[i],hs[i]);R o;o.B.resize(Q.n);o.c=Q.D;for(int a=0;a<Q.n;a++){o.B[a]=Q.V[a]+N[i].f*Q.F[a]/2;for(auto&v:o.c[a])v*=Q.w[a];}
        for(auto&x:nb[i])if(x.first!=p){int j=x.first;R c=rec(j,i);const P&J=pts(N[j].T,N[j].r,col[j],hs[j]);const auto&E=em(N[i],col[i],hs[i],N[j],col[j],hs[j],x.second);
          for(int a=0;a<Q.n;a++){int mn=INT_MAX;const int*e=&E[(size_t)a*J.n];for(int b=0;b<J.n;b++)mn=min(mn,c.B[b]+e[b]);vector<i64> s(M+1,0);for(int b=0;b<J.n;b++){int d=c.B[b]+e[b]-mn;if(d<=M)for(int q=0;q+d<=M;q++)s[q+d]+=c.c[b][q];}
            vector<i64> t(M+1,0);for(int u=0;u<=M;u++)if(s[u])for(int v=0;u+v<=M;v++)t[u+v]+=s[u]*o.c[a][v];o.c[a]=t;o.B[a]+=mn;}}
        return o;};
      R o=rec(0,-1);vector<i64> h(M+1,0);bool bad=false;for(size_t a=0;a<o.B.size();a++){if(o.B[a]<0){bad=true;break;}for(int q=0;q+o.B[a]<=M;q++)h[q+o.B[a]]+=o.c[a][q];}
      if(!bad){for(int q=1;q<=M&&!ODD;q+=2)if(h[q])bad=true;if(h[0]!=(m==0))bad=true;}if(!bad)H[m]=h;else if(m==0)break;}
    if(H[0].empty())continue;istringstream ws(who);string t;while(getline(ws,t,',')){while(t.size()&&t.back()==' ')t.pop_back();auto&T=TG[t];
      // subgroups: spans of subsets of generators
      set<vector<int>> G;G.insert({0});bool ch=true;while(ch){ch=false;vector<vector<int>> B(G.begin(),G.end());for(auto&g:B)for(int x=1;x<S;x++){if(find(g.begin(),g.end(),x)!=g.end())continue;set<int> h(g.begin(),g.end());for(int y:g)h.insert(y^x);if(G.insert(vector<int>(h.begin(),h.end())).second)ch=true;}}
      for(auto&g:G){bool ok=true;for(int x:g)if(H[x].empty())ok=false;if(!ok)continue;for(int q=0;q<=K&&ok;q++){i64 v=0;for(int x:g)v+=H[x][2*q];if(v!=T[q])ok=false;}if(ok)keep[w]=1;}}}
  size_t k=0;for(size_t w=0;w<L.size();w++)if(keep[w]){puts(L[w].c_str());k++;}fprintf(stderr,"%zu of %zu agree through t^%d\n",k,L.size(),2*K);}
