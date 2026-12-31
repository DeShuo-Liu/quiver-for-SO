// coefficients of t^2 and t^4 for trees of U(r) nodes with one box or none, as printed by unitary.cpp ("D=.. l2[1](l1 l2(s1))").   usage: t4 LACE < lines
// 2 Delta is additive for the positive and the negative part of a flux, also with an adjoint, so with N2, N4 = number of positive fluxes with 2 Delta = 2, 4 and p1 = number of different entries (zero included) summed over the nodes
// Without a box the lattice is Z^N modulo the common shift (1 on long, LACE on short nodes) and the sum has a factor 1-t^2 less in the denominator: the least entry of the first node, which is long, is set to 0;
//   positive parts then leave a 0 in the first node, negative parts do not touch it.
// With a box:  c2 = n + 2 N2,   c4 = p2(0) + 2 sum_{2 Delta = 2} p1 + 2 N4 + number of pairs (positive, negative) with 2 Delta = 2 each that fit into the ranks,   p2(0) = n(n+1)/2 + number of nodes with r >= 2
#include <bits/stdc++.h>
using namespace std;typedef long long ll;static int LA;
struct Nd{int c,g,r,f,par,mult;vector<int> ch;};static vector<Nd> T;static string S;static size_t pos_;
static int num(){int x=0;while(pos_<S.size()&&isdigit(S[pos_]))x=10*x+S[pos_++]-'0';return x;}
static void parse(int par){int mult=1;if(isdigit(S[pos_])){mult=num();if(S[pos_]!='*')throw 1;pos_++;}Nd d{S[pos_]=='s',0,0,0,par,mult,{}};pos_++;if(S[pos_]=='a'){d.g=1;pos_++;}d.r=num();if(pos_<S.size()&&S[pos_]=='['){pos_++;d.f=num();pos_++;}int me=T.size();T.push_back(d);if(par>=0)T[par].ch.push_back(me);
  if(pos_<S.size()&&S[pos_]=='('){pos_++;while(S[pos_]!=')'){if(S[pos_]==' '){pos_++;continue;}parse(me);if(pos_<S.size()&&S[pos_]=='{')while(S[pos_++]!='}');}pos_++;}}
static const int W=5;struct Pol{int B;ll a[W],b[W];};                     // t^B (a_0+..+a_4 t^4), a: number, b: sum of p1
static Pol zero(){Pol p;p.B=9999;memset(p.a,0,sizeof p.a);memset(p.b,0,sizeof p.b);return p;}
static void add(Pol&x,const Pol&y,int sh){if(y.B>=9999)return;int B=y.B+sh;if(x.B>=9999){x=y;x.B=B;return;}if(B<x.B){Pol z=x;int d=x.B-B;for(int i=0;i<W;i++){x.a[i]=y.a[i]+(i>=d?z.a[i-d]:0);x.b[i]=y.b[i]+(i>=d?z.b[i-d]:0);}x.B=B;}else{int d=B-x.B;for(int i=d;i<W;i++){x.a[i]+=y.a[i-d];x.b[i]+=y.b[i-d];}}}
static Pol mul(const Pol&x,const Pol&y){Pol z=zero();if(x.B>=9999||y.B>=9999)return z;z.B=x.B+y.B;for(int i=0;i<W;i++)for(int j=0;i+j<W;j++){z.a[i+j]+=x.a[i]*y.a[j];z.b[i+j]+=x.a[i]*y.b[j]+x.b[i]*y.a[j];}return z;}
struct FS{vector<vector<int>> x;vector<int> V,F,p1;};static map<array<int,3>,FS> FF;
static const FS&fs(int c,int g,int r){auto it=FF.find({c,g,r});if(it!=FF.end())return it->second;FS&s=FF[{c,g,r}];const int M=c?2*LA:2;vector<int> n(M+1,0);
  function<void(int,int)> go=[&](int k,int left){if(k>M){n[0]=left;int V=0,F=0,p=0;for(int i=0;i<=M;i++){F+=i*n[i];p+=n[i]>0;for(int j=i+1;j<=M;j++)V-=2*n[i]*n[j]*(j-i);}s.x.push_back(n);s.V.push_back(g?0:V);s.F.push_back(F);s.p1.push_back(p);return;}for(int v=0;v<=left;v++){n[k]=v;go(k+1,left-v);}n[k]=0;};
  go(1,r);return s;}
static vector<vector<Pol>> Br;static vector<vector<Pol>> Own;                // Br[v][x of the parent]: branch v;  Own[v][x]: node v with its branches, without the edge to the parent
static int edge(const Nd&p,const vector<int>&x,const Nd&q,const vector<int>&y){const int f1=(p.c!=q.c&&p.c==0)?LA:1,f2=(p.c!=q.c&&q.c==0)?LA:1;int e=0;for(size_t a=0;a<x.size();a++)if(x[a])for(size_t b=0;b<y.size();b++)if(y[b])e+=x[a]*y[b]*abs(f1*(int)a-f2*(int)b);return e*q.mult;}
static void up(int v){Nd&d=T[v];const FS&s=fs(d.c,d.g,d.r);for(int c:d.ch)up(c);auto&O=Own[v];O.assign(s.x.size(),zero());for(size_t i=0;i<s.x.size();i++){Pol p=zero();p.B=s.V[i]+d.f*s.F[i];p.a[0]=1;p.b[0]=s.p1[i];for(int c:d.ch)p=mul(p,Br[c][i]);O[i]=p;}
  if(d.par>=0){const Nd&q=T[d.par];const FS&t=fs(q.c,q.g,q.r);auto&R=Br[v];R.assign(t.x.size(),zero());for(size_t i=0;i<t.x.size();i++)for(size_t j=0;j<s.x.size();j++)add(R[i],O[j],edge(q,t.x[i],d,s.x[j]));}}
static vector<vector<int>> L2;static vector<int> cur;static vector<int> order_;
static void enu(size_t k,int e){                                            // e: energy of the nodes that are fixed plus the least energy of the open branches
  if(e>2)return;if(k==order_.size()){if(e==2)L2.push_back(cur);return;}int v=order_[k];const Nd&d=T[v];const Nd&q=T[d.par];const FS&s=fs(d.c,d.g,d.r),&t=fs(q.c,q.g,q.r);const int i=cur[d.par];for(size_t j=0;j<s.x.size();j++){int ne=e-Br[v][i].B+Own[v][j].B+edge(q,t.x[i],d,s.x[j]);if(ne<=2){cur[v]=j;enu(k+1,ne);}}}
int main(int argc,char**argv){LA=atoi(argv[1]);string l;while(getline(cin,l)){if(l.empty())continue;const bool nb=l.find("no box")!=string::npos;size_t a=l.find(' ');if(nb)a=l.find(' ',l.find("t^2 ")+4);S=l.substr(a+1);pos_=0;T.clear();parse(-1);const int n=T.size();Br.assign(n,{});Own.assign(n,{});up(0);const FS&s=fs(T[0].c,T[0].g,T[0].r);Pol z=zero(),zb=Own[0][0];if(nb&&(T[0].c||T[0].r<2)){printf("%s : first node must be long with r >= 2\n",l.c_str());continue;}
    int i0=-1;for(size_t i=0;i<s.x.size();i++){if(s.x[i][0]==T[0].r)i0=i;if(!nb||s.x[i][0])add(z,Own[0][i],0);}zb=Own[0][i0];
    if(z.B!=0||z.a[0]!=1){printf("%s : not good\n",l.c_str());continue;}ll p2=n*(n+1)/2;for(auto&d:T)p2+=d.r>=2;
    L2.clear();cur.assign(n,0);order_.clear();for(int i=1;i<n;i++)order_.push_back(i);for(size_t i=0;i<s.x.size();i++)if(!nb||s.x[i][0]){cur[0]=i;enu(0,Own[0][i].B);}
    ll pr=0;for(auto&x:L2)for(auto&y:L2){if(nb&&y[0]!=i0)continue;bool ok=true;for(int v=0;v<n&&ok;v++){const FS&f=fs(T[v].c,T[v].g,T[v].r);const int r=T[v].r;ok=(r-f.x[x[v]][0])+(r-f.x[y[v]][0])<=r;}pr+=ok;}
    if((ll)L2.size()!=z.a[2])printf("ERROR %zu %lld ",L2.size(),z.a[2]);
    if(nb){const ll c=n+z.a[2]+zb.a[2];printf("%s : t^2 %lld t^4 %lld odd %lld %lld\n",l.c_str(),c-1,p2+z.b[2]+zb.b[2]+z.a[4]+zb.a[4]+pr-c,z.a[1]+zb.a[1],z.a[3]+zb.a[3]);}
    else printf("%s : t^2 %lld t^4 %lld odd %lld %lld\n",l.c_str(),n+2*z.a[2],p2+2*z.b[2]+2*z.a[4]+pr,2*z.a[1],2*z.a[3]);}}
