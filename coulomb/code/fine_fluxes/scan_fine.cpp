// Search over tree quivers whose flux lattice has classes finer than Z+1/2.
//   nodes  SO(2r), Sp(r), U(r), U(r) with a loop (SO(2r+1)[f] has the formula of Sp(r)[f+2]);  edges  ordinary, x2, double, triple.
// Same enumeration as so8_all_orbits/search/scan.cpp: a centre node and branches of rank <= R/2.
// A class is an element of (Z/N)^nodes, flux of node i in Z + s_i/N.  It is allowed if every root and every weight of the edges and boxes is an integer.
// A box f also takes s = 1/2 if f is even and s = 1/3, 2/3 at a U node if f is a multiple of 3: flavours at the end of a double or triple edge.
// Tested are the trees that allow a class of order > 2.  Let e be the exponent of the group of classes.  A run with N tests the trees whose e divides N and
// none of the numbers in skip=..., with every subgroup of classes that has an element of order > 2.  rest=... writes out the trees whose e divides none of
// the numbers given; rest.py tests them.  So the runs N=24, N=36 skip=24, N=48 skip=24,36, N=54 skip=24,36,48 and rest=24,36,48,54 cover all fractions.
// Exponents are 2 Delta, the power of t.  Filters: t^2, t^4, t^6.  At t^(2k) all fluxes up to 2k are used, and larger ones at nodes of rank 1 and 2.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef int16_t i16; typedef int32_t i32; typedef int64_t i64; typedef uint64_t u64; typedef uint8_t u8; typedef int8_t i8;
static int N=24; static const int KM=12;static vector<int> SKIP,REST;static atomic<i64> OVER{0};
struct TypeInfo{char T;int r;int need;int adj;string name;};
static vector<TypeInfo> TY;
struct Pts{int n=0;vector<vector<int>> x;vector<int> V,F;vector<array<i32,KM+1>> P;};
struct Level{int K;vector<int> Bs;int SM;vector<vector<Pts>> pts;vector<atomic<vector<i16>*>> em;};
static Level LV[5];static int LMAX=3;
static const int KP[6]={1,2,1,1,3,1},KC[6]={1,1,2,1,1,3};
static const char*KSYM[6]={"-",">","<","=",">>","<<"};
static bool multi(int k){return k==1||k==2||k==4||k==5;}
static bool isU(int t){return TY[t].T=='u';}
static bool isSO(int t){return TY[t].T=='d';}
static int dimv(int a,int b){return (isU(a)&&isU(b))?TY[b].r:2*TY[b].r;}
static bool classOK(int t,int s){return isU(t)||s==0||2*s==N;}
static bool boxOK(int f,int s){if(f==0||s==0)return true;if(2*s%N==0)return f%2==0;if(3*s%N==0)return f%3==0;return false;}
static bool compat(int a,int sa,int b,int sb,int k){int p=KP[k]*sa,q=KC[k]*sb;if(((p-q)%N+N)%N)return false;if(isU(a)&&isU(b))return true;return (p+q)%N==0;}
static void makepts(Pts&p,int t,int s,int B,int K,int SM){
  char T=TY[t].T;int r=TY[t].r;vector<int> vals;
  if(T=='u'){for(int v=B*N;v>=-B*N;v--)if(((v-s)%N+N)%N==0)vals.push_back(v);}
  else for(int v=B*N;v>=0;v--)if((v-s)%N==0)vals.push_back(v);
  vector<int> cur;
  function<void(int)> rec=[&](int i){
    if((int)cur.size()==r){p.x.push_back(cur);if(T=='d'&&cur.back()>0){auto c=cur;c.back()=-c.back();p.x.push_back(c);}return;}
    for(int j=i;j<(int)vals.size();j++){int sm=abs(vals[j]);for(int v:cur)sm+=abs(v);if(sm>SM*N+N)continue;cur.push_back(vals[j]);rec(j);cur.pop_back();}};
  rec(0);p.n=p.x.size();
  for(auto&x:p.x){
    int V=0,F=0;for(int i=0;i<r;i++){F+=abs(x[i]);for(int j=i+1;j<r;j++)V-=(T=='u')?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}
    if(T=='c')V-=4*F;if(TY[t].adj)V=0;assert(V%N==0);p.V.push_back(V/N);p.F.push_back(F);
    vector<int> degs;map<int,int> cnt;for(int v:x)cnt[T=='u'?v:abs(v)]++;
    for(auto&kv:cnt){int v=kv.first,c=kv.second;
      if(T=='u'||v!=0)for(int j=1;j<=c;j++)degs.push_back(j);
      else if(T=='d'){for(int j=1;j<c;j++)degs.push_back(2*j);degs.push_back(c);}
      else for(int j=1;j<=c;j++)degs.push_back(2*j);}
    array<i32,KM+1> P;P.fill(0);P[0]=1;
    for(int d:degs)for(int i=2*d;i<=K;i++)P[i]+=P[i-2*d];
    p.P.push_back(P);}
}
static int eidx(int a,int sa,int b,int sb,int k){int n=TY.size();return (((a*N+sa)*n+b)*N+sb)*6+k;}
static void initlevel(Level&L,int K,vector<int> Bs,int SM){
  L.K=K;L.Bs=Bs;L.SM=SM;int n=TY.size();L.pts.assign(n,vector<Pts>(N));
  #pragma omp parallel for schedule(dynamic)
  for(int t=0;t<n;t++)for(int s=0;s<N;s++)if(classOK(t,s))makepts(L.pts[t][s],t,s,Bs[min(TY[t].r,(int)Bs.size())-1],K,TY[t].r==1?1000:SM);
  L.em=vector<atomic<vector<i16>*>>((size_t)n*N*n*N*6);for(auto&x:L.em)x=nullptr;}
static const vector<i16>& getem(Level&L,int a,int sa,int b,int sb,int k){
  int ix=eidx(a,sa,b,sb,k);auto*p=L.em[ix].load(memory_order_acquire);if(p)return *p;
  const Pts&A=L.pts[a][sa];const Pts&Bp=L.pts[b][sb];auto*Mp=new vector<i16>((size_t)A.n*Bp.n);auto&M=*Mp;bool uu=isU(a)&&isU(b);
  for(int i=0;i<A.n;i++)for(int j=0;j<Bp.n;j++){int e=0;
    for(int xa:A.x[i])for(int yb:Bp.x[j]){int p=KP[k]*xa,q=KC[k]*yb;e+=uu?abs(p-q):abs(p+q)+abs(p-q);}
    if(k==3)e*=2;assert(e%N==0);M[(size_t)i*Bp.n+j]=e/N;}
  vector<i16>*ex=nullptr;if(L.em[ix].compare_exchange_strong(ex,Mp))return *Mp;delete Mp;return *ex;}
struct Child{i32 open;u8 kind;i8 e;};
struct Entry{i16 s;bool fine;vector<i16> vec;vector<i16> gb;vector<i32> gc;};
struct Open{u8 tau,rank,nd,ex;i16 slack;vector<Child> ch;u64 h;vector<Entry> en;};
static vector<Open> OP;static vector<vector<int>> byrank;
static int R,RMAX,EMAX,ETOT,DMAX;static bool FULL=false,TRIP=false,SAMEO=false,FULLU=false,ADJ=false,ALL=false;static int RU=4;
static u64 mix(u64 x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
static u64 childhash(int open,int kind,int e){return mix(OP[open].h*0x9E3779B97F4A7C15ULL+kind*1000003ULL+e*7919ULL+12345);}
static bool allowed(int a,int b,int k){
  if(k==0){if(isU(a)||isU(b))return true;if(isSO(a)!=isSO(b))return true;return SAMEO;}
  if(k==3)return (isU(a)||isU(b))?FULLU:FULL;if(k==4||k==5)return TRIP;return true;}
static int fOf(const Open&o,int par,int kind,int e){return o.slack+e-KC[kind]*(kind==3?2:1)*dimv(o.tau,par);}
static int seen(int par,int ch,int kind){return KP[kind]*(kind==3?2:1)*dimv(par,ch);}
struct CF{const Entry*en;vector<i16> fb;vector<i32> fc;};
// one entry of a branch, closed onto a parent of type par and class sp
static void closeE(Level&L,int tau,const Entry&E,int par,int sp,int kind,int f,vector<i16>&fb,vector<i32>&fc){
  int K=L.K,W=K+1;const Pts&PP=L.pts[par][sp];const Pts&Q=L.pts[tau][E.s];int n=PP.n,m=Q.n;const i16*M=getem(L,par,sp,tau,E.s,kind).data();
  fb.resize(n);fc.assign((size_t)n*W,0);vector<int> b1(m);for(int j=0;j<m;j++)b1[j]=E.gb[j]+f*Q.F[j]/N;
  for(int i=0;i<n;i++){const i16*mi=M+(size_t)i*m;int mn=INT_MAX;for(int j=0;j<m;j++){int e=b1[j]+mi[j];if(e<mn)mn=e;}
    fb[i]=mn;i32*D=&fc[(size_t)i*W];for(int j=0;j<m;j++){int d=b1[j]+mi[j]-mn;if(d<=K){const i32*S=&E.gc[(size_t)j*W];for(int c=0;c+d<=K;c++)D[c+d]+=S[c];}}}}
static bool two(const vector<i16>&v){for(int s:v)if(2*s%N)return false;return true;}
struct Cache{unordered_map<int,vector<Entry>> G;};
static const vector<Entry>& entriesOf(Level&L,int id,Cache*C);
// all entries of node type tau with children ch
static void nodeE(Level&L,int tau,const vector<Child>&ch,Cache*C,vector<Entry>&out,u64 only=~0ULL){
  int K=L.K,W=K+1;
  for(int s=0;s<N;s++){if(!classOK(tau,s)||!(only>>s&1))continue;const Pts&P=L.pts[tau][s];
    vector<Entry> cur(1);cur[0].s=s;cur[0].vec={(i16)s};cur[0].gb.resize(P.n);cur[0].gc.resize((size_t)P.n*W);
    for(int i=0;i<P.n;i++){cur[0].gb[i]=P.V[i];for(int k=0;k<W;k++)cur[0].gc[(size_t)i*W+k]=P.P[i][k];}
    for(auto&k:ch){const Open&o=OP[k.open];const vector<Entry>&en=entriesOf(L,k.open,C);int f=fOf(o,tau,k.kind,k.e);vector<Entry> nx;
      for(auto&E:en){if(!compat(tau,s,o.tau,E.s,k.kind)||!boxOK(f,E.s))continue;vector<i16> fb;vector<i32> fc;closeE(L,o.tau,E,tau,s,k.kind,f,fb,fc);
        for(auto&c:cur){Entry e;e.s=s;e.vec=c.vec;e.vec.insert(e.vec.end(),E.vec.begin(),E.vec.end());e.gb.resize(P.n);e.gc.assign((size_t)P.n*W,0);
          for(int i=0;i<P.n;i++){e.gb[i]=c.gb[i]+fb[i];const i32*A=&c.gc[(size_t)i*W],*B=&fc[(size_t)i*W];i32*D=&e.gc[(size_t)i*W];
            for(int x=0;x<=K;x++)if(A[x])for(int y=0;x+y<=K;y++)D[x+y]+=A[x]*B[y];}
          nx.push_back(move(e));}}
      cur.swap(nx);if(cur.empty())break;}
    for(auto&e:cur){e.fine=!two(e.vec);out.push_back(move(e));}}
}
static const vector<Entry>& entriesOf(Level&L,int id,Cache*C){
  if(!C)return OP[id].en;auto it=C->G.find(id);if(it!=C->G.end())return it->second;
  vector<Entry> v;nodeE(L,OP[id].tau,OP[id].ch,C,v);return C->G[id]=move(v);}
struct Target{string name;vector<i64> t;};static vector<Target> TG;static vector<i64> T2;
struct Sec{vector<i16> vec;vector<i64> h;bool ok;};
// all classes of a closed tree with their series
static bool evalTree(Level&L,int nu,const vector<Child>&ch,int f,Cache*C,vector<Sec>&S){
  int K=L.K,W=K+1;u64 only=0;for(int s=0;s<N;s++)if(boxOK(f,s))only|=1ULL<<s;vector<Entry> en;nodeE(L,nu,ch,C,en,only);S.clear();
  for(auto&E:en){const Pts&P=L.pts[nu][E.s];Sec z;z.vec=E.vec;z.h.assign(W,0);z.ok=true;
    for(int i=0;i<P.n;i++){int e=E.gb[i]+f*P.F[i]/N;if(e<0){z.ok=false;break;}if(e<=K)for(int k=0;k+e<=K;k++)z.h[k+e]+=E.gc[(size_t)i*W+k];}
    bool zero=true;for(int v:z.vec)if(v)zero=false;
    if(z.ok){for(int k=1;k<=K;k+=2)if(z.h[k])z.ok=false;if(z.h[0]!=(zero?1:0))z.ok=false;}
    if(zero){if(!z.ok)return false;S.insert(S.begin(),move(z));}else S.push_back(move(z));}
  return S.size()&&S[0].h[0]==1;}
typedef vector<int> Sub;
// subgroups (as sorted index lists) inside the allowed classes, with a class of order > 2 (or all), whose t^2 coefficient is a target
static void subgroups(const vector<Sec>&S,vector<Sub>&out,i64 mx){
  int n=S.size();map<vector<i16>,int> ix;for(int i=0;i<n;i++)ix[S[i].vec]=i;
  auto add=[&](int a,int b){vector<i16> v(S[a].vec);for(size_t i=0;i<v.size();i++)v[i]=(v[i]+S[b].vec[i])%N;auto it=ix.find(v);return it==ix.end()?-1:it->second;};
  set<Sub> seen;vector<Sub> q;q.push_back({0});seen.insert({0});
  for(size_t a=0;a<q.size();a++){if(q.size()>=200000){OVER++;break;}Sub g=q[a];
    for(int x=1;x<n;x++){if(!S[x].ok||binary_search(g.begin(),g.end(),x))continue;
      set<int> h(g.begin(),g.end());vector<int> cyc;int y=x;bool good=true;while(y>0){cyc.push_back(y);y=add(y,x);}if(y<0)continue;
      for(int c:cyc){for(int z:g){int w=add(c,z);if(w<0||!S[w].ok){good=false;break;}h.insert(w);}if(!good)break;}
      if(!good)continue;i64 s=0;for(int z:h)s+=S[z].h[2];if(s>mx)continue;Sub v(h.begin(),h.end());if(seen.insert(v).second)q.push_back(v);}}
  for(auto&g:q){bool fine=ALL;for(int x:g)if(!two(S[x].vec))fine=true;if(!fine)continue;i64 s=0;for(int z:g)s+=S[z].h[2];if(binary_search(T2.begin(),T2.end(),s))out.push_back(g);}
}
static void treeStr(int tau,const vector<Child>&ch,int f,string&nodes,string&edges,int&cnt,int par,int kind){
  int me=cnt++;nodes+=(me?" ":"")+TY[tau].name+(f?"["+to_string(f)+"]":"");
  if(par>=0)edges+=" "+to_string(par)+KSYM[kind]+to_string(me);
  for(auto&k:ch)treeStr(OP[k.open].tau,OP[k.open].ch,fOf(OP[k.open],tau,k.kind,k.e),nodes,edges,cnt,me,k.kind);}
static FILE*LOG;
static void collect(int tau,const vector<Child>&ch,int f,int par,int kind,vector<array<int,3>>&nd,vector<array<int,3>>&ed){
  int me=nd.size();nd.push_back({tau,f,0});if(par>=0)ed.push_back({par,kind,me});
  for(auto&k:ch)collect(OP[k.open].tau,OP[k.open].ch,fOf(OP[k.open],tau,k.kind,k.e),me,k.kind,nd,ed);}
// exponent of the group of classes from the Smith normal form of all weights; 0 if the group is infinite (all nodes U and no box).
// A box counts with its weakest condition (2s, 3s or 6s integer), so the result is a multiple of the order of every allowed class.
static int exponent(int nu,const vector<Child>&ch,int f){
  vector<array<int,3>> nd,ed;collect(nu,ch,f,-1,0,nd,ed);int n=nd.size();
  vector<vector<i64>> A;auto row=[&](int i,i64 a,int j,i64 b){vector<i64> v(n,0);v[i]=a;if(j>=0)v[j]=b;A.push_back(v);};
  for(int i=0;i<n;i++){if(!isU(nd[i][0]))row(i,2,-1,0);int F=nd[i][1];if(F)row(i,F%6==0?6:F%2==0?2:F%3==0?3:1,-1,0);}
  for(auto&e:ed){int a=KP[e[1]],b=KC[e[1]];row(e[0],a,e[2],-b);if(!(isU(nd[e[0]][0])&&isU(nd[e[2]][0])))row(e[0],a,e[2],b);}
  int m=A.size(),t=0;i64 last=1;
  while(t<n){int pi=-1,pj=-1;i64 pv=0;for(int i=t;i<m;i++)for(int j=t;j<n;j++)if(A[i][j]&&(!pv||llabs(A[i][j])<pv)){pv=llabs(A[i][j]);pi=i;pj=j;}
    if(!pv)return 0;
    swap(A[t],A[pi]);for(auto&r:A)swap(r[t],r[pj]);i64 p=A[t][t];bool done=true;
    for(int i=t+1;i<m;i++){i64 q=A[i][t]/p;if(q)for(int j=t;j<n;j++)A[i][j]-=q*A[t][j];if(A[i][t])done=false;}
    for(int j=t+1;j<n;j++){i64 q=A[t][j]/p;if(q)for(int i=t;i<m;i++)A[i][j]-=q*A[i][t];if(A[t][j])done=false;}
    if(!done)continue;bool bad=false;for(int i=t+1;i<m&&!bad;i++)for(int j=t+1;j<n;j++)if(A[i][j]%p){for(int z=t;z<n;z++)A[t][z]+=A[i][z];bad=true;break;}
    if(bad)continue;last=llabs(p);t++;}
  return (int)last;}
static bool inAny(int e,const vector<int>&L){for(int n:L)if(n%e==0)return true;return false;}
struct Ctx{Cache C[5];i64 tree=0,rel=0,inf=0,left=0,tested=0,good=0,t2=0,t4=0,t6=0;int maxord=1;size_t maxcl=1;};
static void test(int nu,const vector<Child>&ch,int f,Ctx&X){
  if(!ALL){int e=exponent(nu,ch,f);if(!e){X.inf++;return;}
    if(REST.size()){if(inAny(e,REST))return;X.tested++;string nodes,edges;int cnt=0;treeStr(nu,ch,f,nodes,edges,cnt,-1,0);
      #pragma omp critical
      fprintf(LOG,"TREE %d : %s |%s\n",e,nodes.c_str(),edges.c_str());
      return;}
    if(inAny(e,SKIP))return;if(N%e){X.left++;return;}}
  X.tested++;
  vector<Sec> S;if(!evalTree(LV[0],nu,ch,f,nullptr,S))return;
  if(S[0].h[2]>T2.back())return;X.good++;X.maxcl=max(X.maxcl,S.size());
  for(auto&z:S)for(int v:z.vec)if(v)X.maxord=max(X.maxord,N/std::__gcd(N,v));
  vector<Sub> G;subgroups(S,G,T2.back());if(G.empty())return;X.t2++;
  struct Al{int g;vector<vector<vector<i16>>> gr;int lev;};vector<Al> al;
  for(size_t g=0;g<TG.size();g++){Al a;a.g=g;a.lev=1;for(auto&s:G){i64 v=0;for(int z:s)v+=S[z].h[2];if(v==TG[g].t[1]){vector<vector<i16>> w;for(int z:s)w.push_back(S[z].vec);a.gr.push_back(w);}}if(a.gr.size())al.push_back(a);}
  for(int l=1;l<LMAX;l++){
    if(X.C[l].G.size()>3000)X.C[l].G.clear();
    if(!evalTree(LV[l],nu,ch,f,&X.C[l],S))return;map<vector<i16>,int> ix;for(size_t i=0;i<S.size();i++)ix[S[i].vec]=i;bool any=false;
    for(auto&a:al){if(a.lev<l)continue;vector<vector<vector<i16>>> keep;const auto&T=TG[a.g].t;
      for(auto&g:a.gr){bool ok=true;for(auto&v:g)if(!S[ix[v]].ok){ok=false;break;}
        for(int i=0;2*i<=LV[l].K&&ok&&i<(int)T.size();i++){i64 v=0;for(auto&w:g)v+=S[ix[w]].h[2*i];if(v!=T[i])ok=false;}if(ok)keep.push_back(g);}
      a.gr=keep;if(keep.size()){a.lev=l+1;any=true;}}
    if(!any)return;if(l==1)X.t4++;if(l==2)X.t6++;}
  string nodes,edges;int cnt=0;treeStr(nu,ch,f,nodes,edges,cnt,-1,0);string msg;
  for(auto&a:al)if(a.lev==LMAX){for(auto&g:a.gr){msg+="HIT t"+to_string(LV[LMAX-1].K)+" "+TG[a.g].name+" : "+nodes+" |"+edges+" ; copies "+to_string(g.size())+" of "+to_string(S.size())+" ; N="+to_string(N);
      for(auto&v:g){msg+=" (";for(size_t i=0;i<v.size();i++)msg+=(i?",":"")+to_string(v[i]);msg+=")";}msg+="\n";}}
  #pragma omp critical
  {fputs(msg.c_str(),LOG);fflush(LOG);}
}
struct Closed{i32 open;u8 kind;i8 e;u8 rank,con,ex,nd;u64 A,B;};
struct Group{int rank,con,ex,nd;int a,b;};
int main(int argc,char**argv){
  // scan_fine D RMAX EMAX ETOT DMAX targets.txt log.txt [types=dcu ru= full fullu adj trip sameo lmax= N= skip= rest= all]
  //   D total rank, RMAX largest rank of a node, EMAX largest over-balance of one node, ETOT total over-balance, DMAX number of double and triple edges;
  //   types: SO(2r), Sp(r), U(r); ru: largest U(r); full, fullu: edges x2 between Sp nodes and at U nodes; adj: loops; trip: triple edges;
  //   sameo: edges SO-SO and Sp-Sp; all: also the trees and lattices without fine classes (control run, reproduces scan.cpp)
  R=atoi(argv[1]);RMAX=atoi(argv[2]);EMAX=atoi(argv[3]);ETOT=atoi(argv[4]);DMAX=atoi(argv[5]);string TYPES="dcu";auto list=[](string t){vector<int> v;stringstream z(t);string w;while(getline(z,w,','))v.push_back(stoi(w));return v;};
  for(int i=8;i<argc;i++){string o=argv[i];if(o=="full")FULL=true;else if(o=="trip")TRIP=true;else if(o=="sameo")SAMEO=true;else if(o=="fullu")FULLU=true;else if(o=="adj")ADJ=true;else if(o=="all")ALL=true;else if(o.substr(0,5)=="skip=")SKIP=list(o.substr(5));else if(o.substr(0,5)=="rest=")REST=list(o.substr(5));
    else if(o.substr(0,5)=="lmax=")LMAX=atoi(o.c_str()+5);else if(o.substr(0,6)=="types=")TYPES=o.substr(6);else if(o.substr(0,3)=="ru=")RU=atoi(o.c_str()+3);else if(o.substr(0,2)=="N=")N=atoi(o.c_str()+2);else{fprintf(stderr,"unknown option %s\n",o.c_str());return 1;}}
  assert(N<=60&&N%2==0);
  for(char T:TYPES)for(int r=1;r<=(T=='u'?RU:RMAX);r++){if(T=='d'&&r==1)continue;int need=T=='d'?4*r-2:T=='c'?4*r+2:2*r;TY.push_back({T,r,need,0,string(1,T)+to_string(r)});}
  if(ADJ)for(int r=2;r<=RU;r++)TY.push_back({'u',r,2,1,"a"+to_string(r)});
  int nt=TY.size();
  {ifstream f(argv[6]);string line;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);Target t;s>>t.name;i64 v;while(s>>v)t.t.push_back(v);TG.push_back(t);T2.push_back(t.t[1]);}}
  sort(T2.begin(),T2.end());T2.erase(unique(T2.begin(),T2.end()),T2.end());
  LOG=fopen(argv[7],"a");double t0=omp_get_wtime();
  initlevel(LV[0],2,{8,4,2,2,2,2,2,2,2,2,2,2},1000);
  if(REST.empty()){initlevel(LV[1],4,{12,8,4,4,4,4,4,4,4,4,4,4},1000);if(LMAX>=3)initlevel(LV[2],6,{16,10,6,6,6,6,6,6,6,6,6,6},10);if(LMAX>=4)initlevel(LV[3],8,{16,12,8,8,8,8,8,8},11);}
  int HR=R/2;byrank.resize(R+1);i64 nent=0;
  for(int r=1;r<=HR;r++){
    vector<Open> fresh;
    for(int t=0;t<nt;t++){int rho=TY[t].r;if(rho>r)continue;
      struct CC{int open,kind,e,rank,con,ex,nd;};vector<CC> cc;
      for(int q=1;q<=r-rho;q++)for(int id:byrank[q]){const Open&o=OP[id];
        for(int k=0;k<6;k++){if(!allowed(t,o.tau,k))continue;int nd=o.nd+multi(k);if(nd>DMAX)continue;int con=seen(t,o.tau,k);if(con>TY[t].need+EMAX-1)continue;
          for(int e=0;e<=EMAX&&o.ex+e<=ETOT;e+=2){int f=fOf(o,t,k,e);if(f<0)continue;if(isSO(o.tau)&&(f&1))continue;cc.push_back({id,k,e,q,con,o.ex+e,nd});}}}
      vector<Child> cur;
      function<void(size_t,int,int,int,int,u64)> rec=[&](size_t i,int rem,int con,int ex,int nd,u64 hs){
        if(rem==0){Open o;o.tau=t;o.rank=r;o.nd=nd;o.ex=ex;o.slack=TY[t].need-con;o.ch=cur;o.h=mix(hs+1000*(t+1));fresh.push_back(o);return;}
        for(size_t j=i;j<cc.size();j++){auto&c=cc[j];if(c.rank>rem)break;if(con+c.con>TY[t].need+EMAX-1||ex+c.ex>ETOT||nd+c.nd>DMAX)continue;
          cur.push_back({c.open,(u8)c.kind,(i8)c.e});rec(j,rem-c.rank,con+c.con,ex+c.ex,nd+c.nd,hs+childhash(c.open,c.kind,c.e));cur.pop_back();}};
      rec(0,r-rho,0,0,0,0);}
    #pragma omp parallel for schedule(dynamic,64) reduction(+:nent)
    for(size_t i=0;i<fresh.size();i++){nodeE(LV[0],fresh[i].tau,fresh[i].ch,nullptr,fresh[i].en);fresh[i].en.shrink_to_fit();nent+=fresh[i].en.size();}
    for(auto&o:fresh){byrank[r].push_back(OP.size());OP.push_back(std::move(o));}
    fprintf(stderr,"open branches of rank %d: %zu, classes so far %lld (%.1fs)\n",r,byrank[r].size(),(long long)nent,omp_get_wtime()-t0);}
  u64 allm=N==64?~0ULL:((1ULL<<N)-1),N2=allm;N2&=~1ULL;N2&=~(1ULL<<(N/2));
  i64 nTree=0,nRel=0,nInf=0,nLeft=0,nTest=0,nGood=0,nT2=0,nT4=0,nT6=0;int maxord=1;size_t maxcl=1;
  for(int nu=0;nu<nt;nu++){int rho=TY[nu].r;if(rho>R)continue;u64 cen=0;for(int s=0;s<N;s++)if(classOK(nu,s))cen|=1ULL<<s;
    vector<Closed> CL;int mr=min(HR,R-rho);
    for(int q=1;q<=mr;q++)for(int id:byrank[q]){const Open&o=OP[id];
      for(int k=0;k<6;k++){if(!allowed(nu,o.tau,k))continue;int nd=o.nd+multi(k);if(nd>DMAX)continue;int con=seen(nu,o.tau,k);if(con>TY[nu].need+EMAX)continue;
        for(int e=0;e<=EMAX&&o.ex+e<=ETOT;e+=2){int f=fOf(o,nu,k,e);if(f<0)continue;if(isSO(o.tau)&&(f&1))continue;
          Closed c;c.open=id;c.kind=k;c.e=e;c.rank=q;c.con=con;c.ex=o.ex+e;c.nd=nd;c.A=c.B=0;
          for(auto&E:o.en)if(boxOK(f,E.s))for(int s=0;s<N;s++)if((cen>>s&1)&&compat(nu,s,o.tau,E.s,k)){c.A|=1ULL<<s;if(E.fine)c.B|=1ULL<<s;}
          CL.push_back(c);}}}
    auto key=[](const Closed&c){return make_tuple(c.rank,c.con,c.ex,c.nd);};
    stable_sort(CL.begin(),CL.end(),[&](const Closed&a,const Closed&b){return key(a)<key(b);});
    vector<Group> GR;for(size_t i=0;i<CL.size();){size_t j=i;while(j<CL.size()&&key(CL[j])==key(CL[i]))j++;GR.push_back({CL[i].rank,CL[i].con,CL[i].ex,CL[i].nd,(int)i,(int)j});i=j;}
    struct Job{int g,i;};vector<Job> jobs;for(size_t g=0;g<GR.size();g++)for(int i=GR[g].a;i<GR[g].b;i++)jobs.push_back({(int)g,i});
    i64 a0=nTree,a1=nRel,a6=nTest,a2=nGood,a3=nT2,a4=nT4,a5=nT6;u64 bx[4];
    for(int f=0;f<4;f++)bx[f]=0;auto boxmask=[&](int f){u64 m=0;for(int s=0;s<N;s++)if(boxOK(f,s))m|=1ULL<<s;return m&cen;};
    vector<u64> BM(TY[nu].need+EMAX+1);for(size_t f=0;f<BM.size();f++)BM[f]=boxmask(f);
    #pragma omp parallel
    {Ctx X;
      #pragma omp for schedule(dynamic,16)
      for(size_t jb=0;jb<jobs.size();jb++){
        vector<int> chosen;
        auto last=[&](int g,int from,int con,int ex,int nd,u64 A,u64 B,u64 hs,int to){
          const Group&G=GR[g];int tc=con+G.con;if(tc>TY[nu].need+EMAX)return;
          for(int e=0;e<=EMAX&&ex+G.ex+e<=ETOT;e+=2){int f=TY[nu].need+e-tc;if(f<0)continue;if(isSO(nu)&&(f&1))continue;u64 hA=mix(hs+1000*(nu+1)),bm=BM[f];
            for(int i=from;i<to;i++){const Closed&c=CL[i];
              if(2*G.rank==R){const Open&o=OP[c.open];if(hA>o.h||(hA==o.h&&e>c.e))continue;if(hA==o.h&&e==c.e&&(c.kind==2||c.kind==5))continue;}
              X.tree++;if(!ALL&&!((A&c.A&bm)&(N2|B|c.B)))continue;
              X.rel++;
              vector<Child> ch;for(int z:chosen)ch.push_back({CL[z].open,CL[z].kind,CL[z].e});ch.push_back({c.open,c.kind,c.e});test(nu,ch,f,X);}}};
        function<void(int,int,int,int,int,int,u64,u64,u64)> dfs=[&](int g0,int i0,int rem,int con,int ex,int nd,u64 A,u64 B,u64 hs){
          for(int g=g0;g<(int)GR.size();g++){const Group&G=GR[g];if(G.rank>rem)break;if(con+G.con>TY[nu].need+EMAX||ex+G.ex>ETOT||nd+G.nd>DMAX)continue;
            int from=(g==g0)?i0:G.a;if(G.rank==rem){last(g,from,con,ex,nd,A,B,hs,G.b);continue;}if(2*G.rank>rem)continue;
            for(int i=from;i<G.b;i++){const Closed&c=CL[i];chosen.push_back(i);dfs(g,i,rem-G.rank,con+G.con,ex+G.ex,nd+G.nd,A&c.A,B|c.B,hs+childhash(c.open,c.kind,c.e));chosen.pop_back();}}};
        {const Group&G=GR[jobs[jb].g];int i=jobs[jb].i;const Closed&c=CL[i];int rem=R-rho;
          if(G.rank<=rem&&G.con<=TY[nu].need+EMAX&&G.ex<=ETOT&&G.nd<=DMAX){
            if(G.rank==rem)last(jobs[jb].g,i,0,0,0,cen,0,0,i+1);
            else if(2*G.rank<=rem){chosen.push_back(i);dfs(jobs[jb].g,i,rem-G.rank,G.con,G.ex,G.nd,cen&c.A,c.B,childhash(c.open,c.kind,c.e));chosen.pop_back();}}}
      }
      #pragma omp critical
      {nTree+=X.tree;nRel+=X.rel;nTest+=X.tested;nInf+=X.inf;nLeft+=X.left;nGood+=X.good;nT2+=X.t2;nT4+=X.t4;nT6+=X.t6;maxord=max(maxord,X.maxord);maxcl=max(maxcl,X.maxcl);}
    }
    printf("centre %s: closed branches %zu, trees %lld, with finer classes %lld, tested %lld, good %lld, t2 %lld, t4 %lld, t6 %lld (%.0fs)\n",TY[nu].name.c_str(),CL.size(),(long long)(nTree-a0),(long long)(nRel-a1),(long long)(nTest-a6),(long long)(nGood-a2),(long long)(nT2-a3),(long long)(nT4-a4),(long long)(nT6-a5),omp_get_wtime()-t0);fflush(stdout);
  }
  string opt;for(int i=8;i<argc;i++)opt+=string(" ")+argv[i];char buf[700];
  snprintf(buf,700,"#TOTAL D=%d rmax=%d emax=%d etot=%d dmax=%d%s : trees %lld, with finer classes %lld, tested %lld, left for other N %lld, infinite group %lld, good %lld, pass t2 %lld, pass t4 %lld, pass t6 %lld, largest order %d, most classes %zu, too many subgroups %lld, %.0fs\n",R,RMAX,EMAX,ETOT,DMAX,opt.c_str(),(long long)nTree,(long long)nRel,(long long)nTest,(long long)nLeft,(long long)nInf,(long long)nGood,(long long)nT2,(long long)nT4,(long long)nT6,maxord,maxcl,(long long)OVER.load(),omp_get_wtime()-t0);
  fputs(buf,stdout);fputs(buf,LOG);fclose(LOG);
}
