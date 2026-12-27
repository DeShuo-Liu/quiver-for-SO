// trunc12 K < lines "names | nodes | edges" (edges may be double): coefficients of t^0..t^K for every choice of half-odd copies of the long components
// nodes d SO(2r), c Sp(r), u U(r), s SU(r); a h k with an adjoint, e Sp(r) with an antisymmetric hypermultiplet, A K E with two; edges - = > < R L Q T V W X Y Z P N ("a>b": a long).  Output: line, then for every sheet " ; mask:c0,c1,..,cK" (mask over the long components whose boxes are even)
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef long long i64;static int K,NC;static const int MX=12;
struct Val{int B;double c[MX];};static const int INF=99999;
static inline Val zero(){Val v;v.B=INF;for(int i=0;i<NC;i++)v.c[i]=0;return v;}
static inline void add(Val&a,const Val&b0){if(b0.B>=INF||a.B<=-9000)return;if(a.B>=INF||b0.B<=-9000){a=b0;return;}Val b=b0;if(b.B<a.B)swap(a,b);int d=b.B-a.B;for(int i=d;i<NC;i++)a.c[i]+=b.c[i-d];}
static inline Val mul(const Val&a,const Val&b){if(a.B<=-9000)return a;if(b.B<=-9000)return b;if(a.B>=INF||b.B>=INF)return zero();Val r;r.B=a.B+b.B;for(int i=0;i<NC;i++){double s=0;for(int j=0;j<=i;j++)s+=a.c[j]*b.c[i-j];r.c[i]=s;}return r;}
struct Pts{vector<vector<int>> x;vector<int> F;vector<Val> P;};static map<array<int,4>,Pts> CA;
static const Pts& pts(char T,int r,int s,int sh){array<int,4> k={T,r,s,sh};{Pts*q=nullptr;
  #pragma omp critical(p)
  {auto it=CA.find(k);if(it!=CA.end())q=&it->second;}
  if(q)return *q;}Pts p;bool U=strchr("uaAs",T),lp=strchr("eahEAK",T),Sp=strchr("ceE",T),So=strchr("dhK",T);int top=sh?2*K:K;vector<int> vals;for(int v=s;v<=top;v+=2){vals.push_back(v);if(U&&v)vals.push_back(-v);}vector<int> cur;
  int nl=strchr("EAK",T)?2:lp?1:0;
  function<void(int)> rec=[&](int i){if((int)cur.size()==r){if(T!='s'||accumulate(cur.begin(),cur.end(),0)==0)p.x.push_back(cur);return;}for(int j=i;j<(int)vals.size();j++){cur.push_back(vals[j]);rec(j);cur.pop_back();}};rec(0);
  for(auto&x:p.x){int V=0,F=0;bool z=false;for(int i=0;i<r;i++){F+=abs(x[i]);z|=x[i]==0;for(int j=i+1;j<r;j++)V-=U?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}V*=1-nl;if(Sp)V-=4*F;
    vector<int> dg;map<int,int> cnt;for(int v:x)cnt[U?v:abs(v)]++;for(auto&kv:cnt){int v=kv.first,c=kv.second;if(U||v)for(int j=1;j<=c;j++)dg.push_back(j);else if(So){for(int j=1;j<c;j++)dg.push_back(2*j);dg.push_back(c);}else for(int j=1;j<=c;j++)dg.push_back(2*j);}
    if(T=='s')dg.erase(find(dg.begin(),dg.end(),1));Val q=zero();q.B=V/2;q.c[0]=So&&!z?2:1;for(int d:dg)for(int i=2*d;i<NC;i++)q.c[i]+=q.c[i-2*d];p.F.push_back(F);p.P.push_back(q);}
  const Pts*r_;
  #pragma omp critical(p)
  r_=&CA.emplace(k,p).first->second;
  return *r_;}
struct Q{vector<char> T;vector<int> r,f,col;struct E{int a,b,ka,kb,m;};vector<E> e;};
static Val evalQ(const Q&q,const vector<int>&sh){int n=q.T.size();vector<const Pts*> P(n);for(int v=0;v<n;v++)P[v]=&pts(q.T[v],q.r[v],sh[v],q.col[v]);
  vector<vector<pair<int,int>>> nb(n);for(size_t i=0;i<q.e.size();i++){nb[q.e[i].a].push_back({q.e[i].b,i});nb[q.e[i].b].push_back({q.e[i].a,i});}
  vector<int> cut,elim,par(n,-1),pe(n,-1);vector<char> gone(n,0);
  while(true){vector<int> dg(n,0);vector<char> in(n);for(int v=0;v<n;v++)in[v]=!gone[v];for(int v=0;v<n;v++)if(in[v])for(auto&x:nb[v])if(!gone[x.first])dg[v]++;vector<int> st;for(int v=0;v<n;v++)if(in[v]&&dg[v]<=1)st.push_back(v);
    while(!st.empty()){int v=st.back();st.pop_back();if(!in[v])continue;in[v]=0;for(auto&x:nb[v])if(in[x.first]&&--dg[x.first]==1)st.push_back(x.first);}
    int b=-1;for(int v=0;v<n;v++)if(in[v]&&(b<0||P[v]->x.size()<P[b]->x.size()||(P[v]->x.size()==P[b]->x.size()&&dg[v]>dg[b])))b=v;if(b<0)break;gone[b]=1;cut.push_back(b);}
  vector<char> seen(n,0);for(int r=0;r<n;r++){if(gone[r]||seen[r])continue;vector<int> st={r},o;seen[r]=1;while(!st.empty()){int v=st.back();st.pop_back();o.push_back(v);for(auto&x:nb[v])if(!gone[x.first]&&!seen[x.first]){seen[x.first]=1;par[x.first]=v;pe[x.first]=x.second;st.push_back(x.first);}}reverse(o.begin(),o.end());for(int v:o)elim.push_back(v);}
  vector<vector<int>> M(q.e.size());bool frac=false;for(size_t i=0;i<q.e.size();i++){int a=q.e[i].a,b=q.e[i].b;auto un=[](char c){return strchr("uaAs",c)!=nullptr;};bool uu=un(q.T[a])&&un(q.T[b]);M[i].resize(P[a]->x.size()*P[b]->x.size());
    for(size_t x=0;x<P[a]->x.size();x++)for(size_t y=0;y<P[b]->x.size();y++){int e=0;for(int u:P[a]->x[x])for(int w:P[b]->x[y]){int p=q.e[i].ka*u,s=q.e[i].kb*w;e+=uu?abs(p-s):abs(p-s)+abs(p+s);}e*=q.e[i].m;if(e&1)frac=true;M[i][x*P[b]->x.size()+y]=e/2;}}
  if(frac){Val z=zero();z.B=-10000;return z;}
  auto E=[&](int i,int v,int xv,int xw){size_t w=P[q.e[i].b]->x.size();return q.e[i].a==v?M[i][xv*w+xw]:M[i][xw*w+xv];};
  vector<int> cp(n,0);Val tot=zero();vector<vector<Val>> cur(n);
  while(true){Val T=zero();T.B=0;T.c[0]=1;for(size_t i=0;i<cut.size();i++){int v=cut[i];Val x=P[v]->P[cp[v]];x.B+=q.f[v]*P[v]->F[cp[v]]/2;T=mul(T,x);for(auto&y:nb[v])if(gone[y.first]&&y.first>v)T.B+=E(y.second,v,cp[v],cp[y.first]);}
    for(int v:elim){int m=P[v]->x.size();cur[v].resize(m);for(int x=0;x<m;x++){cur[v][x]=P[v]->P[x];cur[v][x].B+=q.f[v]*P[v]->F[x]/2;for(auto&y:nb[v])if(gone[y.first])cur[v][x].B+=E(y.second,v,x,cp[y.first]);}}
    for(int v:elim){int p=par[v],m=P[v]->x.size();if(p<0){Val s=zero();for(int x=0;x<m;x++)add(s,cur[v][x]);T=mul(T,s);}else for(size_t y=0;y<P[p]->x.size();y++){Val s=zero();for(int x=0;x<m;x++){Val z=cur[v][x];z.B+=E(pe[v],v,x,y);add(s,z);}cur[p][y]=mul(cur[p][y],s);}}
    add(tot,T);size_t i=0;while(i<cut.size()){int v=cut[i];if(++cp[v]<(int)P[v]->x.size())break;cp[v]=0;i++;}if(i==cut.size())break;}
  return tot;}
int main(int c,char**v){K=atoi(v[1]);NC=K+1;vector<string> L;string l;while(getline(cin,l))if(!l.empty())L.push_back(l);vector<string> O(L.size());const string S="-=><RLQTVWXYZPN";const int KA[]={1,1,2,1,2,1,1,1,1,1,1,1,1,1,1},KB[]={1,1,1,2,1,2,1,1,1,1,1,1,1,1,1},KM[]={1,2,1,1,2,2,4,3,5,6,7,8,9,10,11};
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t i=0;i<L.size();i++){string s=L[i];size_t a=s.rfind('|'),b=s.rfind('|',a-1);istringstream N(s.substr(b+1,a-b-1)),E(s.substr(a+1));Q q;string w;while(N>>w){int r=0,f=0;size_t j=1;while(j<w.size()&&isdigit(w[j]))r=10*r+w[j++]-'0';if(j<w.size())f=atoi(w.c_str()+j+1);q.T.push_back(w[0]);q.r.push_back(r);q.f.push_back(f);}
    int n=q.T.size();q.col.assign(n,0);vector<int> cm(n);iota(cm.begin(),cm.end(),0);function<int(int)> fd=[&](int x){while(cm[x]!=x)x=cm[x];return x;};vector<pair<int,int>> sh;
    while(E>>w){size_t j=0;int x=0,y=0;while(isdigit(w[j]))x=10*x+w[j++]-'0';int k=S.find(w[j++]);while(j<w.size())y=10*y+w[j++]-'0';q.e.push_back({x,y,KA[k],KB[k],KM[k]});if(KA[k]==KB[k])cm[fd(x)]=fd(y);else sh.push_back({KA[k]>KB[k]?y:x,0});}
    set<int> shc;for(auto&p:sh)shc.insert(fd(p.first));for(int x=0;x<n;x++)q.col[x]=shc.count(fd(x));set<int> odd;for(int x=0;x<n;x++)if(q.f[x]&1)odd.insert(fd(x));vector<int> fr;for(int x=0;x<n;x++)if(fd(x)==x&&!shc.count(x)&&!odd.count(x))fr.push_back(x);
    string o;for(int m=0;m<(1<<fr.size());m++){vector<int> h(n,0);for(int x=0;x<n;x++)for(size_t g=0;g<fr.size();g++)if(fr[g]==fd(x)&&(m>>g&1))h[x]=1;Val z=evalQ(q,h);if(z.B<-8999){o+=" ; "+to_string(m)+":frac";continue;}vector<i64> r(K+1,0);bool neg=z.B<0;for(int k=0;k<NC;k++)if(z.B+k>=0&&z.B+k<=K)r[z.B+k]=llround(z.c[k]);o+=" ; "+to_string(m)+":";if(neg)o+="neg";else for(int k=0;k<=K;k++)o+=(k?",":"")+to_string(r[k]);}
    O[i]=o;}
  for(size_t i=0;i<L.size();i++)cout<<L[i]<<O[i]<<"\n";}
