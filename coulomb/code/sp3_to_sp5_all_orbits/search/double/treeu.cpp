// treey: as treex, but with the exact number of codimension-two singularities (lim=) and the rule for unitary clusters (every cluster of U nodes and SO(2) nodes has exactly one
// attachment: one edge to another node or one box).
// Search over tree quivers of total rank D whose monopole formula agrees with a given orbit through t^4, through classes of branches.
// Pass 1: branches are merged if they agree in everything that decides goodness and the coefficient of t^2.  Classes that cannot be completed to a tree with the
// right coefficient are dropped.  Pass 2: the same enumeration for the remaining classes with the data for t^4.  Matches are expanded to explicit quivers.
// Node types: SO(2r) 'd', Sp(r) 'c', U(r) 'u', U(r) with an adjoint 'a'.  Edges: '-', '=' (twice), '>' and '<' (double, long to short).
// Colours: 0 = long side of the double edges (or a tree without double edges), 1 = short side.  Units: exponents of t; fluxes are stored doubled.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
// base type and number of loops of a node type: a A B C D = U(r) with 1..5 adjoints, e E F G H = Sp(r) with 1..5 second antisymmetrics, h I J K M = SO(2r) with 1..5 adjoints
static char bs(char T){return strchr("uaABCD",T)?'u':strchr("ceEFGH",T)?'c':'d';}static int lp(char T){for(const char*s:{"uaABCD","ceEFGH","dhIJKM"}){const char*q=strchr(s,T);if(q)return q-s;}return 0;}
typedef int16_t i16;typedef int32_t i32;typedef int64_t i64;typedef uint64_t u64;
struct Type{char T;int r,need;string name;};
static vector<Type> TY;static int nt,nc;
static int D,H,EMAX=2,ETOT=2,DMAX=0,UMAX=6,AMAX=0,BMAX=0,RU=6;static bool FULL=false,ADJ=false,NOD=false;static int cst(int e){return NOD?(e?2:0):e;}static double T0;
static const int NK=7;   // 0 "-",1 "=",2 ">",3 "<",4 "2>",5 "2<",6 "4-" ; KA parent factor, KB child factor, KM multiplicity, KD 0 same colour 1 parent long 2 child long
static bool TRI=false;   // tri: the arrows are triple edges.  3a+-m is an integer for a and m half-odd together, so there is one half-odd copy for the whole tree
static bool QUA=false;   // qua: the arrows are quadruple edges (rules for the half-odd copies as for double edges)
static int KA[NK]={1,1,2,1,2,1,1},KB[NK]={1,1,1,2,1,2,1};static const int KM[NK]={1,2,1,1,2,2,4},KD[NK]={0,0,1,2,1,2,0},KR[NK]={0,1,3,2,5,4,6};static bool KU[NK]={1,0,1,1,0,0,0};static bool EXT=false;static vector<vector<char>> BOX,BOX1;static bool boxok(int t,int f,int col){auto&B=col?BOX1:BOX;return f>=0&&(B.empty()||(f<(int)B[t].size()&&B[t][f]));}   // BOX1: short side, integer fluxes only
struct Target{string name;int t2,t4,rk;};static vector<Target> TG;
static int UF=0;static bool ANYS=false;      // uf: number of U(1) symmetries on the Higgs side (0 for orbits, 1 for some double covers); ANYS: slices not restricted
static bool NOML=false;static int ES=2;                         // ES=1: odd powers of t allowed (slices)
static bool isU(int t){return bs(TY[t].T)=='u';}
static bool isAb(int t){return isU(t)||(TY[t].r==1&&TY[t].T=='d');}
static int dimv(int a,int b){return isU(a)&&isU(b)?TY[b].r:2*TY[b].r;}
static const i16 INF=9999;static const i64 CM=1000000;
struct Pts{int n=0;vector<vector<int>> x;vector<int> V,F,w,mx,W2,P2;int P4=0;};     // W2 = 2 W(m), see trunc
static vector<Pts> PT[3];                                                             // PT[n][t*4+2*col+s]
static const Pts& pts(int n,int t,int col,int s){return PT[n][t*4+2*col+s];}
static void makepts(Pts&p,int n,int t,int col,int s){
  char T=TY[t].T;int r=TY[t].r;vector<int> vals;bool U=isU(t);if(col==1&&s==1&&!TRI)return;
  int top=col==1?(TRI?(s?6*n-1:6*n):QUA?8*n:4*n):(s?2*n-1:2*n);for(int v=s;v<=top;v+=2){vals.push_back(v);if(U&&v)vals.push_back(-v);}
  vector<int> cur;function<void(int)> rec=[&](int i){if((int)cur.size()==r){p.x.push_back(cur);return;}for(int j=i;j<(int)vals.size();j++){cur.push_back(vals[j]);rec(j);cur.pop_back();}};rec(0);
  p.n=p.x.size();
  for(auto&x:p.x){int V=0,F=0,mx=0;bool z=false;for(int i=0;i<r;i++){F+=abs(x[i]);mx=max(mx,abs(x[i]));z|=x[i]==0;for(int j=i+1;j<r;j++)V-=U?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}
    V*=1-lp(T);if(bs(T)=='c')V-=4*F;p.V.push_back(V/2);p.F.push_back(F);p.w.push_back(bs(T)=='d'&&!z?2:1);p.mx.push_back(mx);
    int W=0;for(int l=1;l<=mx;l++){int P=0,N=0;for(int v:x){P+=v>=l;N+=v<=-l;}W+=max(P,N);}p.W2.push_back(W);
    vector<int> degs;map<int,int> cnt;for(int v:x)cnt[U?v:abs(v)]++;
    for(auto&kv:cnt){int v=kv.first,c=kv.second;if(U||v)for(int j=1;j<=c;j++)degs.push_back(j);else if(bs(T)=='d'){for(int j=1;j<c;j++)degs.push_back(2*j);degs.push_back(c);}else for(int j=1;j<=c;j++)degs.push_back(2*j);}
    int d1=0,d2=0;for(int d:degs){d1+=d==1;d2+=d==2;}p.P2.push_back(d1);if(F==0)p.P4=d1*(d1+1)/2+d2;}
}
static vector<atomic<vector<i16>*>> EM;
// value of an edge for (parent point, child point); kind 0 '-', 1 '=', 2 '>' parent long, 3 '<' child long; s = sheet of the common or long side; colp colour of the parent
static const vector<i16>& edgeM(int n,int kind,int colp,int s,int tp,int tc){
  size_t ix=((((size_t)(n-1)*NK+kind)*2+colp)*2+s)*nt*nt+(size_t)tp*nt+tc;auto*q=EM[ix].load(memory_order_acquire);if(q)return *q;
  int colc=KD[kind]==0?colp:1-colp,sp=KD[kind]==2&&!TRI?0:s,sc=KD[kind]==1&&!TRI?0:s,ka=KA[kind],kb=KB[kind],m2=KM[kind];const Pts&A=pts(n,tp,colp,sp),&B=pts(n,tc,colc,sc);bool uu=isU(tp)&&isU(tc);
  auto*M=new vector<i16>((size_t)A.n*B.n);for(int i=0;i<A.n;i++)for(int j=0;j<B.n;j++){int e=0;for(int x:A.x[i])for(int y:B.x[j])e+=uu?abs(ka*x-kb*y):abs(ka*x+kb*y)+abs(ka*x-kb*y);(*M)[(size_t)i*B.n+j]=e*m2/2;}
  vector<i16>*ex=nullptr;if(EM[ix].compare_exchange_strong(ex,M))return *M;delete M;return *ex;}
static u64 mix(u64 x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
struct Key{u64 a,b;bool operator==(const Key&o)const{return a==o.a&&b==o.b;}};struct KH{size_t operator()(const Key&k)const{return k.a;}};
struct Hs{u64 a=1,b=2;void f(i64 v){a=mix(a^(u64)v)+0x9E3779B97F4A7C15ULL;b=mix(b+(u64)v*0xff51afd7ed558ccdULL)^(b<<7);}Key k(){return{a,b};}};
// sparse values: point, minimal exponent, its coefficient, coefficient two orders higher (pass 2 only)
struct Val{i16 i,B;i32 c0,c2;};typedef vector<Val> Sheet;
struct Head{i16 slack=0,con=0,ex=0,nd=0,nU=0,np=1;i32 a=0,b=0;bool hasU=false;i16 uc=0,a1=0,n4=0,am=0,bg=0,xu=0;};static int LA1=0,LBG=0,LAM=1;static vector<vector<char>> BK,BK1;   // BK[t][f]: 0 smooth, 1 A1, 2 c with box 4, 3 ambiguous (depends on the half-odd copies), 4 the large slice
       // slack used for open branches, con for closed ones
struct Open{Head h;vector<Sheet> g;};struct Closed{Head h;vector<Sheet> f;};
static Key keyO(const Open&o,i64 extra=0){Hs h;for(i64 v:{(i64)o.h.slack,(i64)o.h.ex,(i64)o.h.nd,(i64)o.h.nU,(i64)o.h.np,(i64)o.h.a,(i64)o.h.b,(i64)o.h.hasU,(i64)o.h.uc,(i64)o.h.a1,(i64)o.h.n4,(i64)o.h.am,(i64)o.h.bg,(i64)o.h.xu,extra})h.f(v);for(auto&x:o.g){h.f(-77);for(auto&v:x){h.f(v.i);h.f(v.B);h.f(v.c0);h.f(v.c2);}}return h.k();}
static Key keyC(const Closed&o,i64 extra=0){Hs h;for(i64 v:{(i64)o.h.con,(i64)o.h.ex,(i64)o.h.nd,(i64)o.h.nU,(i64)o.h.np,(i64)o.h.a,(i64)o.h.b,(i64)o.h.hasU,(i64)o.h.uc,(i64)o.h.a1,(i64)o.h.n4,(i64)o.h.am,(i64)o.h.bg,(i64)o.h.xu,extra})h.f(v);for(auto&x:o.f){h.f(-77);for(auto&v:x){h.f(v.i);h.f(v.B);h.f(v.c0);h.f(v.c2);}}return h.k();}
static Open root(int n,int t,int col){Open o;o.h.slack=TY[t].need;o.h.nU=isAb(t)?1:0;o.h.uc=isAb(t)?-1:0;o.h.a1=lp(TY[t].T)==1;o.h.bg=lp(TY[t].T)>1;o.g.resize(2);for(int s=0;s<2;s++){const Pts&P=pts(n,t,col,s);for(int i=0;i<P.n;i++)o.g[s].push_back({(i16)i,(i16)P.V[i],P.w[i],n==2?P.w[i]*P.P2[i]:0});}
  const Pts&P=pts(n,t,col,0);o.h.a=P.P2[0];o.h.b=n==2?P.P4:0;return o;}
static bool addChild(const Open&S,const Closed&c,Open&N,int n){        // product at the root; false if some coefficient is already too large
  N.h=S.h;N.h.slack-=c.h.con;N.h.ex+=c.h.ex;N.h.nd+=c.h.nd;N.h.nU+=c.h.nU;N.h.np=S.h.np*c.h.np;N.h.a=S.h.a+c.h.a;N.h.b=n==2?S.h.b+c.h.b+S.h.a*c.h.a:0;N.h.hasU=S.h.hasU||c.h.hasU;N.h.uc=S.h.uc+c.h.uc;N.h.a1=S.h.a1+c.h.a1;N.h.n4=S.h.n4+c.h.n4;N.h.am=S.h.am+c.h.am;N.h.bg=S.h.bg+c.h.bg;N.h.xu=S.h.xu+c.h.xu;if(N.h.uc+N.h.xu>UF||(!ANYS&&(N.h.a1+N.h.n4>LA1||N.h.bg>LBG||N.h.am>LAM)))return false;if(N.h.a>AMAX||N.h.b>BMAX)return false;
  N.g.assign(2*N.h.np,{});
  for(int p1=0;p1<S.h.np;p1++)for(int p2=0;p2<c.h.np;p2++)for(int s=0;s<2;s++){auto&x=S.g[2*p1+s];auto&y=c.f[2*p2+s];if(x.empty()||y.empty())continue;auto&g=N.g[2*(p1+S.h.np*p2)+s];size_t i=0,j=0;
    while(i<x.size()&&j<y.size()){if(x[i].i<y[j].i)i++;else if(x[i].i>y[j].i)j++;else{g.push_back({x[i].i,(i16)(x[i].B+y[j].B),(i32)min<i64>(CM,(i64)x[i].c0*y[j].c0),(i32)min<i64>(CM,(i64)x[i].c0*y[j].c2+(i64)x[i].c2*y[j].c0)});i++;j++;}}}
  return true;}
static bool goodSoFar(const Open&o,int t,int col,int n){const Pts&P=pts(n,t,col,0);int e=NOD?(o.h.ex+2<=ETOT?EMAX:0):min(EMAX,ETOT-o.h.ex);for(auto&v:o.g[0])if(P.F[v.i]&&v.B+(o.h.slack+e)*P.F[v.i]/2<2)return false;return true;}
static void trunc_(Open&o,int t,int col,int n){bool U=isU(t);
  for(int p=0;p<o.h.np;p++)for(int s=0;s<2;s++){auto&G=o.g[2*p+s];if(G.empty())continue;const Pts&Q=pts(n,t,col,s);size_t k=0;
    for(auto v:G){int R=0;if(Q.F[v.i]){R=col==0?2*Q.mx[v.i]:TRI?2*Q.mx[v.i]/3:QUA?Q.mx[v.i]/2:Q.mx[v.i];if(U)R-=(o.h.slack+EMAX)*Q.W2[v.i];}else if(p==0&&s==0){G[k++]=v;continue;}
      int e=2*v.B+R;if(e>4*n)continue;if(n==2&&e>4)v.c2=0;G[k++]=v;}
    G.resize(k);}}
static bool closeB(const Open&o,int t,int col,int tp,int colp,int kind,int f,Closed&c,int n){
  bool newp=KD[kind]==2&&!TRI;int np=o.h.np*(newp?2:1);c.f.assign(2*np,{});c.h=o.h;c.h.np=np;
  static thread_local vector<int> eb;
  for(int p=0;p<o.h.np;p++)for(int s=0;s<2;s++){auto&G=o.g[2*p+s];if(G.empty())continue;if(s==1&&(f&1))continue;const Pts&Q=pts(n,t,col,s);eb.resize(G.size());for(size_t j=0;j<G.size();j++)eb[j]=G[j].B+f*Q.F[G[j].i]/2;
    for(int sp=0;sp<2;sp++){if((KD[kind]==0||TRI)&&sp!=s)continue;if(KD[kind]==2&&!TRI&&sp!=0)continue;const Pts&A=pts(n,tp,colp,sp);if(!A.n)continue;const i16*M=edgeM(n,kind,colp,KD[kind]==1&&!TRI?sp:s,tp,t).data();
      int q=newp?p+o.h.np*s:p;auto&F=c.f[2*q+sp];F.clear();
      for(int i=0;i<A.n;i++){const i16*mi=M+(size_t)i*Q.n;int mn=INF;
        if(q==0&&sp==0&&i==0){i64 a=o.h.a,b=o.h.b;for(size_t j=0;j<G.size();j++){if(!Q.F[G[j].i])continue;int e=eb[j]+mi[G[j].i];if(e<2)return false;if(e==2){a+=G[j].c0;b+=G[j].c2;}else if(e==4)b+=G[j].c0;}
          if(n==1)b=0;if(a>AMAX||b>BMAX)return false;c.h.a=a;c.h.b=b;F.push_back({0,0,1,n==2?(i32)a:0});continue;}
        for(size_t j=0;j<G.size();j++){int e=eb[j]+mi[G[j].i];if(e<mn)mn=e;}
        if(mn>=INF)continue;i64 c0=0,c2=0;for(size_t j=0;j<G.size();j++){int d=eb[j]+mi[G[j].i]-mn;if(d==0){c0+=G[j].c0;c2+=G[j].c2;}else if(d==2)c2+=G[j].c0;}
        F.push_back({(i16)i,(i16)mn,(i32)min(CM,c0),n==2?(i32)min(CM,c2):0});}}}
  return true;}
struct Att{int zp,kind,e,f,con;};
// counts of the special nodes and the rule for unitary clusters when a branch is closed with box f and joined to tp
static bool boxcount(Head&h,int t,int col,int f){int k=(col?BK1:BK)[t][f];if(k==1)h.a1++;if(k==2)h.n4++;if(k==3)h.am++;if(k==4)h.bg++;if(isAb(t)&&f>0)h.uc++;return h.uc+h.xu<=UF&&(ANYS||(h.a1+h.n4<=LA1&&h.am<=LAM&&h.bg<=LBG));}
static bool joint(Head&h,int t,int tp,int kind){if(KM[kind]==2)h.a1++;if(KM[kind]==4)h.bg++;if(!ANYS&&(h.a1+h.n4>LA1||h.bg>LBG))return false;bool a=isAb(t),b=isAb(tp);if(a&&b){h.uc+=(isU(t)&&isU(tp))?1:2;return h.uc+h.xu<=UF+1;}if(a){if(h.uc<-1)return false;h.xu+=h.uc+1;h.uc=0;return h.xu<=UF;}h.uc=b?1:0;return h.xu<=UF;}                                                       // ways to attach an open branch to a parent
static void attach(const Head&h,int t,int col,vector<Att>&A){A.clear();
  for(int colp=0;colp<nc;colp++)for(int kind=0;kind<NK;kind++){if(!KU[kind])continue;if(KD[kind]==0&&colp!=col)continue;if(KD[kind]==1&&!(colp==0&&col==1))continue;if(KD[kind]==2&&!(colp==1&&col==0))continue;if(h.nd+(KD[kind]>0)>DMAX)continue;
    for(int tp=0;tp<nt;tp++){if(TY[t].T=='u'&&TY[t].r==1&&!h.hasU&&!isU(tp))continue;int con=KM[kind]*KA[kind]*dimv(tp,t);if(con>TY[tp].need+EMAX)continue;int cc=KM[kind]*KB[kind]*dimv(t,tp);
      for(int e=0;e<=EMAX&&h.ex+cst(e)<=ETOT;e+=ES){int f=h.slack+e-cc;if(boxok(t,f,col)){Head g=h;if(boxcount(g,t,col,f)&&joint(g,t,tp,kind))A.push_back({tp+nt*colp,kind,e,f,con});}}}}}
static bool closeH(const Open&o,int t,int col,const Att&A,Closed&c,int n){if(!closeB(o,t,col,A.zp%nt,A.zp/nt,A.kind,A.f,c,n))return false;c.h.slack=0;c.h.con=A.con;c.h.ex=o.h.ex+cst(A.e);c.h.nd=o.h.nd+(KD[A.kind]>0);c.h.hasU=isU(t);boxcount(c.h,t,col,A.f);joint(c.h,t,A.zp%nt,A.kind);return true;}
static bool finalok(const Head&a,const Head&b,int t,int col,int f){Head h=a;h.uc+=b.uc;h.a1+=b.a1;h.n4+=b.n4;h.am+=b.am;h.bg+=b.bg;h.xu+=b.xu;if(!boxcount(h,t,col,f))return false;if(isAb(t)?(h.uc<0||h.uc+h.xu!=UF):h.xu!=UF)return false;return ANYS||(h.a1+h.n4<=LA1&&LA1<=h.a1+2*h.n4+h.am&&h.bg<=LBG&&LBG<=h.bg+h.am);}
// pass 1 tables
struct Tab{vector<Closed> C;unordered_map<Key,int,KH> ix;vector<char> use;};static vector<vector<Tab>> CL;       // [z][rank]
struct OTab{vector<Open> O;unordered_map<Key,int,KH> ix;vector<char> use;};static vector<vector<OTab>> OP;        // [z][rank]
// all multisets of closed branches of total rank rem at the root z; only: use only useful ones
template<class FN> static void enumOpen(int z,int r,bool only,FN fn){int t=z%nt,col=z/nt,rho=TY[t].r;if(rho>r)return;vector<int> ch;
  function<void(int,int,int,const Open&)> rec=[&](int q0,int j0,int rem,const Open&S){
    if(rem==0){Open o=S;trunc_(o,t,col,1);fn(ch,o);return;}
    for(int q=q0;q<=rem;q++){int nr=rem-q;if(nr&&nr<q)continue;auto&T=CL[z][q];for(int j=(q==q0?j0:0);j<(int)T.C.size();j++){if(only&&!T.use[j])continue;auto&c=T.C[j];
        if(S.h.slack-c.h.con+EMAX-1<0||S.h.ex+c.h.ex>ETOT||S.h.nd+c.h.nd>DMAX||S.h.nU+c.h.nU>UMAX||S.h.a+c.h.a>AMAX)continue;Open N;if(!addChild(S,c,N,1)||!goodSoFar(N,t,col,1))continue;
        ch.push_back(q);ch.push_back(j);rec(q,j,nr,N);ch.pop_back();ch.pop_back();}}};
  rec(1,0,r-rho,root(1,t,col));}
// centre: partial products
struct Part{Open o;vector<array<i32,4>> from;bool use=false;};                          // from: rank and index of the smaller product, rank and index of the child
struct PTab{vector<Part> P;unordered_map<Key,int,KH> ix;vector<int> upto;};              // upto[q]: size of the list when children up to rank q were in
// sheets of a full tree: value of E at each point; returns T2 (and T4) of every sector, -1 if the sector is not allowed; false if the integer sector is not good
static bool sectors(const Open&S,const Closed&y,int f,int t,int col,int n,vector<array<i64,2>>&T){int np=S.h.np*y.h.np;T.assign(2*np,{0,0});
  for(int p1=0;p1<S.h.np;p1++)for(int p2=0;p2<y.h.np;p2++)for(int s=0;s<2;s++){int ix=2*(p1+S.h.np*p2)+s;auto&a=S.g[2*p1+s];auto&b=y.f[2*p2+s];const Pts&P=pts(n,t,col,s);if(s==1&&((col==1&&!TRI)||(f&1))){T[ix]={-1,-1};continue;}
    if(ix==0)T[0]={S.h.a+y.h.a,n==2?S.h.b+y.h.b+S.h.a*y.h.a:0};size_t i=0,j=0;bool bad=false;
    while(i<a.size()&&j<b.size()){if(a[i].i<b[j].i)i++;else if(a[i].i>b[j].i)j++;else{auto&u=a[i];auto&v=b[j];i++;j++;if(ix==0&&!P.F[u.i])continue;int e=u.B+v.B+f*P.F[u.i]/2;if(e<2||(ES==2&&e&1&&e<=2*n)){bad=true;break;}
        if(e==2){T[ix][0]+=(i64)u.c0*v.c0;if(n==2)T[ix][1]+=(i64)u.c0*v.c2+(i64)u.c2*v.c0;}else if(e==4&&n==2)T[ix][1]+=(i64)u.c0*v.c0;}}
    if(bad){if(ix==0)return false;T[ix]={-1,-1};}}
  return true;}
static vector<vector<int>> SUBG[7];
static void initsub(int n){int N=1<<n;set<vector<int>> A;A.insert({0});bool ch=true;while(ch){ch=false;vector<vector<int>> B(A.begin(),A.end());for(auto&g:B)for(int x=1;x<N;x++){if(find(g.begin(),g.end(),x)!=g.end())continue;set<int> h(g.begin(),g.end());for(int y:g)h.insert(y^x);vector<int> v(h.begin(),h.end());if(A.insert(v).second)ch=true;}}SUBG[n].assign(A.begin(),A.end());}
static int lg(int n){int b=0;while((1<<b)<n)b++;return b;}
// pass 2 tables
struct Open4{int z,r,j;Open o;vector<vector<int>> der;};struct Closed4{int z,q,j;Closed c;struct Src{int o;i16 kind,e;};vector<Src> src;};
static deque<Open4> O4;static deque<Closed4> C4;static vector<vector<vector<vector<int>>>> C4of,O4of;                                    // [z][rank][class of pass 1] -> list
struct Part4{Open o;vector<array<int,2>> from;};
struct TreeS{int t;vector<pair<int,TreeS>> ch;vector<int> e;};                          // explicit tree: children with (kind, subtree), e of the child
static string nodeKey(const TreeS&T){vector<string> v;for(size_t i=0;i<T.ch.size();i++)v.push_back("("+to_string(T.ch[i].first)+","+to_string(T.e[i])+nodeKey(T.ch[i].second)+")");sort(v.begin(),v.end());string s=TY[T.t].name;for(auto&x:v)s+=x;return s;}
static void expandO(int o,vector<TreeS>&out,size_t cap);
static void expandC(int c,vector<tuple<int,int,TreeS>>&out,size_t cap){for(auto&s:C4[c].src){vector<TreeS> v;expandO(s.o,v,cap);for(auto&x:v){if(out.size()>=cap)return;out.push_back({s.kind,s.e,x});}}}
static void combine(int t,const vector<int>&ys,vector<TreeS>&out,size_t cap){vector<TreeS> cur(1);cur[0].t=t;for(int y:ys){vector<tuple<int,int,TreeS>> v;expandC(y,v,cap);vector<TreeS> nx;for(auto&a:cur)for(auto&b:v){if(nx.size()>=cap)break;TreeS c=a;c.ch.push_back({get<0>(b),get<2>(b)});c.e.push_back(get<1>(b));nx.push_back(c);}cur.swap(nx);}for(auto&x:cur)if(out.size()<cap)out.push_back(x);}
static void expandO(int o,vector<TreeS>&out,size_t cap){for(auto&d:O4[o].der){combine(O4[o].z%nt,d,out,cap);if(out.size()>=cap)return;}}
static const char*KS[NK]={"-","=",">","<","R","L","Q"};static const char*KT[NK]={"-","=",">>","<<","R","L","Q"};static const char*KQ[NK]={"-","=",">>>","<<<","R","L","Q"};
static void show(const TreeS&T,int par,int kind,int e,int up,string&N,string&E,int&cnt){int me=cnt++;int con=up;for(auto&c:T.ch)con+=KM[c.first]*KA[c.first]*dimv(T.t,c.second.t);int f=TY[T.t].need+e-con;N+=(me?" ":"")+TY[T.t].name+(f?"["+to_string(f)+"]":"");if(par>=0)E+=" "+to_string(par)+(TRI?KT:QUA?KQ:KS)[kind]+to_string(me);
  for(size_t i=0;i<T.ch.size();i++){int k=T.ch[i].first;show(T.ch[i].second,me,k,T.e[i],KM[k]*KB[k]*dimv(T.ch[i].second.t,T.t),N,E,cnt);}}
static string canonTree(const TreeS&T,int e0){vector<int> ty,ex;vector<array<int,3>> ed;function<int(const TreeS&,int)> rec=[&](const TreeS&X,int e)->int{int me=ty.size();ty.push_back(X.t);ex.push_back(e);for(size_t i=0;i<X.ch.size();i++){int c=rec(X.ch[i].second,X.e[i]);ed.push_back({me,X.ch[i].first,c});}return me;};rec(T,e0);
  int n=ty.size();vector<vector<pair<int,int>>> nb(n);for(auto&x:ed){nb[x[0]].push_back({x[1],x[2]});nb[x[2]].push_back({KR[x[1]],x[0]});}
  function<string(int,int)> st=[&](int i,int p)->string{vector<string> v;for(auto&x:nb[i])if(x.second!=p)v.push_back(to_string(x.first)+st(x.second,i));sort(v.begin(),v.end());string s="("+TY[ty[i]].name+"."+to_string(ex[i]);for(auto&x:v)s+=x;return s+")";};
  string best;vector<int> deg(n),q;for(int i=0;i<n;i++)deg[i]=nb[i].size();int left=n;vector<char> gone(n,0);for(int i=0;i<n;i++)if(deg[i]<=1)q.push_back(i);while(left>2){vector<int> nx;for(int i:q){gone[i]=1;left--;for(auto&x:nb[i])if(!gone[x.second]&&--deg[x.second]==1)nx.push_back(x.second);}q=nx;}for(int i=0;i<n;i++)if(!gone[i]){string s=st(i,-1);if(best.empty()||s<best)best=s;}return best;}
static void B9(vector<char>&B,int f){B[f]=0;}
static string SL="*";                                              // slices, e.g. s=A1,A3 ; s=* : no restriction of the boxes
int main(int argc,char**argv){
  // tree2 D EMAX ETOT DMAX targets out [full adj ru= um=]
  D=atoi(argv[1]);EMAX=atoi(argv[2]);ETOT=atoi(argv[3]);DMAX=atoi(argv[4]);H=D/2;T0=omp_get_wtime();bool verbose=false,onlycount=false;
  for(int i=7;i<argc;i++){string o=argv[i];if(o=="full")FULL=true;else if(o=="noml")NOML=true;else if(o=="qua"){QUA=true;KA[2]=KB[3]=4;}else if(o=="tri"){TRI=true;KA[2]=KB[3]=3;}else if(o=="odd")ES=1;else if(o=="adj")ADJ=true;else if(o=="nod")NOD=true;else if(o=="v")verbose=true;else if(o=="pass1")onlycount=true;else if(o.substr(0,3)=="ru=")RU=atoi(o.c_str()+3);else if(o=="ext")EXT=true;else if(o.substr(0,2)=="s=")SL=o.substr(2);else if(o.substr(0,3)=="am=")LAM=atoi(o.c_str()+3);else if(o.substr(0,3)=="uf=")UF=atoi(o.c_str()+3);}ANYS=false;
  {stringstream ss(SL);string x;while(getline(ss,x,',')){if(x=="A1")LA1++;else if(x!="none")LBG++;}}
  KU[1]=FULL;
  {ifstream f(argv[5]);string line;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);Target t;i64 one;s>>t.name>>one>>t.t2>>t.t4;int d=t.t2,N=3;while(N*(N-1)/2<d)N++;t.rk=N/2;TG.push_back(t);AMAX=max(AMAX,t.t2);BMAX=max(BMAX,t.t4);}}
  UMAX=0;for(auto&t:TG)UMAX=max(UMAX,t.rk);if(DMAX>6){fprintf(stderr,"at most 6 double edges\n");return 2;}for(int n=0;n<=6;n++)initsub(n);
  for(char T:string("dcu"))for(int r=1;r<=(T=='u'?min(RU,D):D);r++)TY.push_back({T,r,T=='d'?4*r-2:T=='c'?4*r+2:2*r,string(1,T)+to_string(r)});
  if(ADJ)for(int r=2;r<=min(RU,D);r++)TY.push_back({'a',r,2,"a"+to_string(r)});
  if(EXT)for(int r=2;r<=D;r++){TY.push_back({'e',r,6,"e"+to_string(r)});TY.push_back({'h',r,2,"h"+to_string(r)});}

  {string big;stringstream ss(SL);string x;while(getline(ss,x,','))if(x!="A1"&&x!="none"&&x!="*")big=x;int L=big=="A3"?2:big.size()&&big[0]=='D'?atoi(big.c_str()+1)-1:0;   // nodes with L loops: local type D_{L+1}
    if(L>=2&&L<=5&&!NOML){for(int r=2;r<=min(RU,D);r++)TY.push_back({"uaABCD"[L],r,0,string(1,"uaABCD"[L])+to_string(r)});for(int r=2;r<=min(RU,D);r++)TY.push_back({"ceEFGH"[L],r,0,string(1,"ceEFGH"[L])+to_string(r)});for(int r=3;r<=min(RU,D);r++)TY.push_back({"dhIJKM"[L],r,0,string(1,"dhIJKM"[L])+to_string(r)});}}
  nt=TY.size();nc=DMAX>0?2:1;int nz=nt*nc;
  if(SL!="*"){set<string> S;{stringstream s(SL);string x;while(getline(s,x,','))S.insert(x);}auto has=[&](string x){return S.count(x)>0;};BOX.assign(nt,vector<char>(41,0));BOX1=BOX;
    if(EXT){KU[4]=KU[5]=has("A1")&&!TRI&&!QUA;KU[6]=has("A3");}if(!has("A1"))KU[1]=false;
    for(int t=0;t<nt;t++){auto&B=BOX[t];char T=TY[t].T;if(bs(T)=='c'){B[0]=B[2]=1;if(has("A1"))B[4]=1;if(has("A3"))B[6]=1;for(int k=4;k<=20;k++)if(has("D"+to_string(k)))B[2*k]=1;BOX1[t]=B;/* half-odd copies: box 4(k-1) is D_k, A3=D3 */if(has("A3"))B[8]=1;for(int k=4;k<=10;k++)if(has("D"+to_string(k)))B[4*(k-1)]=1;}
      else{B[0]=B[1]=B[2]=1;for(int k=2;k<=20;k++)if(has("A"+to_string(k-1))){B[k]=1;if(2*k<41)B[2*k]=1;}}
      auto&C=BOX1[t];if(bs(T)!='c'){C[0]=1;C[1]=bs(T)=='u';for(int k=2;k<=20;k++)if(has("A"+to_string(k-1)))C[k]=1;}}
    if(TRI)BOX1=BOX;BK.assign(nt,vector<char>(41,0));BK1=BK;string big;for(auto&x:S)if(x!="A1"&&x!="none")big=x;
    for(int t=0;t<nt;t++){char T=TY[t].T;auto&K=BK[t];auto&K1=BK1[t];int bA=big.size()&&big[0]=='A'?atoi(big.c_str()+1)+1:0,bD=big.size()&&big[0]=='D'?2*atoi(big.c_str()+1):big=="A3"?6:0;
      if(bs(T)=='c'){K[4]=2;if(bD)K[bD]=4;K1=K;if(bD)K[2*bD-4]=3;}
      else{for(int f=2;f<41;f++)K[f]=f%2?(f==bA?4:9):3;for(int f=2;f<41;f++)K1[f]=f==2?1:f==bA?4:9;if(TRI)K1=K;
        for(int f=2;f<41;f++){if(K[f]==9)B9(BOX[t],f);if(K1[f]==9)B9(BOX1[t],f);}}}
    // nodes with loops give A1
    if(!has("A1")){vector<Type> U;vector<vector<char>> V,V1,W,W1;for(int t=0;t<nt;t++)if(TY[t].T!='a'&&TY[t].T!='e'&&TY[t].T!='h'){U.push_back(TY[t]);V.push_back(BOX[t]);V1.push_back(BOX1[t]);W.push_back(BK[t]);W1.push_back(BK1[t]);}TY=U;BOX=V;BOX1=V1;BK=W;BK1=W1;nt=TY.size();nz=nt*nc;}}
  else{if(EXT)KU[4]=KU[5]=!TRI&&!QUA;ANYS=true;BK.assign(nt,vector<char>(4*D+EMAX+3,0));BK1=BK;}
  for(int n=1;n<=2;n++){PT[n].resize(nt*4);
    #pragma omp parallel for schedule(dynamic)
    for(int z=0;z<nt*4;z++){int t=z/4,c=z/2%2,s=z%2;if(c>=nc)continue;makepts(PT[n][z],n,t,c,s);}}
  EM=vector<atomic<vector<i16>*>>((size_t)2*NK*2*2*nt*nt);for(auto&x:EM)x=nullptr;
  CL.assign(nz,vector<Tab>(H+1));OP.assign(nz,vector<OTab>(H+1));
  // ---- pass 1, up
  for(int r=1;r<=H;r++){i64 der=0,no=0,ncl=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:der,no)
    for(int zz=0;zz<nz;zz++){int z=nz-1-zz;auto&T=OP[z][r];enumOpen(z,r,false,[&](const vector<int>&,Open&o){der++;Key k=keyO(o);if(T.ix.count(k))return;T.ix[k]=T.O.size();T.O.push_back(o);});T.use.assign(T.O.size(),0);no+=T.O.size();}
    // closing: collect per parent
    vector<vector<vector<pair<Key,Closed>>>> loc(omp_get_max_threads(),vector<vector<pair<Key,Closed>>>(nz));
    vector<pair<int,int>> jobs;for(int z=0;z<nz;z++)for(size_t j=0;j<OP[z][r].O.size();j++)jobs.push_back({z,(int)j});
    #pragma omp parallel
    {auto&L=loc[omp_get_thread_num()];vector<unordered_set<Key,KH>> seen(nz);vector<Att> A;
      #pragma omp for schedule(dynamic,64)
      for(size_t w=0;w<jobs.size();w++){int z=jobs[w].first;const Open&o=OP[z][r].O[jobs[w].second];attach(o.h,z%nt,z/nt,A);for(auto&a:A){if(TY[a.zp%nt].r>D-r)continue;Closed c;if(!closeH(o,z%nt,z/nt,a,c,1))continue;Key k=keyC(c);if(seen[a.zp].insert(k).second)L[a.zp].push_back({k,std::move(c)});}}}
    #pragma omp parallel for schedule(dynamic) reduction(+:ncl)
    for(int z=0;z<nz;z++){auto&T=CL[z][r];for(auto&L:loc)for(auto&x:L[z])if(!T.ix.count(x.first)){T.ix[x.first]=T.C.size();T.C.push_back(std::move(x.second));}T.use.assign(T.C.size(),0);ncl+=T.C.size();}
    fprintf(stderr,"pass 1 rank %2d: open %9lld (from %11lld)  closed %9lld  %.1fs\n",r,(long long)no,(long long)der,(long long)ncl,omp_get_wtime()-T0);}
  // ---- centre: root with children of ranks q_1 <= ... <= q_k, all at most D/2.  Small products (at least two children missing) are stored; products with one child
  // missing are only kept if some last child gives the right coefficient of t^2.
  vector<vector<PTab>> PA(nz,vector<PTab>(D+1));vector<vector<Part>> US(nz);i64 np1=0,nder=0,nus=0;
  vector<vector<vector<vector<int>>>> LY(nz,vector<vector<vector<int>>>(H+1));                     // closed classes grouped by everything except a
  #pragma omp parallel for collapse(2) schedule(dynamic)
  for(int z=0;z<nz;z++)for(int q=1;q<=H;q++){unordered_map<Key,int,KH> gy;auto&L=LY[z][q];for(int i=0;i<(int)CL[z][q].C.size();i++){Closed&x=CL[z][q].C[i];int a=x.h.a;x.h.a=0;Key k=keyC(x);x.h.a=a;auto it=gy.find(k);if(it==gy.end()){gy[k]=L.size();L.push_back({i});}else L[it->second].push_back(i);}}
  // for a product S with total rank D-q: calls fn(group of last children, e, sums) for every group that can be good.  The groups are sorted by their exponents: the
  // points with total exponent 2 depend only on these, and are remembered for each pair of exponent patterns.
  struct YG{int g;vector<i32> c;};struct YE{Head h;vector<vector<pair<i16,i16>>> sh;vector<YG> G;};vector<vector<vector<YE>>> YX(nz,vector<vector<YE>>(H+1));
  #pragma omp parallel for collapse(2) schedule(dynamic)
  for(int z=0;z<nz;z++)for(int q=1;q<=H;q++){unordered_map<Key,int,KH> m;auto&X=YX[z][q];for(int g=0;g<(int)LY[z][q].size();g++){const Closed&y=CL[z][q].C[LY[z][q][g][0]];Hs h;for(i64 v:{(i64)y.h.con,(i64)y.h.ex,(i64)y.h.nd,(i64)y.h.nU,(i64)y.h.np,(i64)y.h.hasU,(i64)y.h.uc,(i64)y.h.a1,(i64)y.h.n4,(i64)y.h.am,(i64)y.h.bg,(i64)y.h.xu})h.f(v);
      YG G;G.g=g;for(auto&f:y.f){h.f(-77);for(auto&v:f){h.f(v.i);h.f(v.B);G.c.push_back(v.c0);}}auto it=m.find(h.k());if(it==m.end()){m[h.k()]=X.size();YE e;e.h=y.h;for(auto&f:y.f){e.sh.push_back({});for(auto&v:f)e.sh.back().push_back({v.i,v.B});}X.push_back(std::move(e));it=m.find(h.k());}X[it->second].G.push_back(std::move(G));}}
  struct Tm{i16 sec,is,iy;};struct PI{int y;i16 e;i16 nsec;vector<Tm> t;};struct SC{int z=-1,q=-1;size_t sz=0;unordered_map<Key,vector<PI>,KH> m;};
  auto partners=[&](int z,int q,const Open&S,auto fn){static thread_local SC C;int t=z%nt,col=z/nt;if(C.z!=z||C.q!=q||C.sz>4000000){C.m.clear();C.z=z;C.q=q;C.sz=0;}
    static thread_local vector<i32> cs;cs.clear();Hs h;for(i64 v:{(i64)S.h.slack,(i64)S.h.ex,(i64)S.h.nd,(i64)S.h.nU,(i64)S.h.np,(i64)S.h.hasU,(i64)S.h.uc,(i64)S.h.a1,(i64)S.h.n4,(i64)S.h.am,(i64)S.h.bg,(i64)S.h.xu})h.f(v);for(auto&g:S.g){h.f(-77);for(auto&v:g){h.f(v.i);h.f(v.B);cs.push_back(v.c0);}}
    auto it=C.m.find(h.k());
    if(it==C.m.end()){vector<PI> L;for(int yi=0;yi<(int)YX[z][q].size();yi++){auto&Y=YX[z][q][yi];int sl=S.h.slack-Y.h.con;if(sl+EMAX<0||S.h.ex+Y.h.ex>ETOT||S.h.nd+Y.h.nd>DMAX||S.h.nU+Y.h.nU>UMAX)continue;if(TY[t].T=='u'&&TY[t].r==1&&!S.h.hasU&&!Y.h.hasU)continue;
        for(int e=0;e<=EMAX&&S.h.ex+Y.h.ex+cst(e)<=ETOT;e+=ES){int f=sl+e;if(!boxok(t,f,col)||!finalok(S.h,Y.h,t,col,f))continue;PI p;p.y=yi;p.e=e;p.nsec=2*S.h.np*Y.h.np;bool good=true;int os=0;
          vector<int> ofs(S.g.size()),ofy(Y.sh.size());for(size_t i=0;i<S.g.size();i++){ofs[i]=os;os+=S.g[i].size();}os=0;for(size_t i=0;i<Y.sh.size();i++){ofy[i]=os;os+=Y.sh[i].size();}
          for(int p1=0;p1<S.h.np&&good;p1++)for(int p2=0;p2<Y.h.np&&good;p2++)for(int s=0;s<2;s++){if(s==1&&((col==1&&!TRI)||(f&1)))continue;auto&a=S.g[2*p1+s];auto&b=Y.sh[2*p2+s];const Pts&P=pts(1,t,col,s);int ix=2*(p1+S.h.np*p2)+s;size_t i=0,j=0,t0=p.t.size();bool bad=false;
              while(i<a.size()&&j<b.size()){if(a[i].i<b[j].first)i++;else if(a[i].i>b[j].first)j++;else{int F=P.F[a[i].i];if(!(ix==0&&!F)){int E=a[i].B+b[j].second+f*F/2;if(E<2){bad=true;break;}if(E==2)p.t.push_back({(i16)ix,(i16)(ofs[2*p1+s]+i),(i16)(ofy[2*p2+s]+j)});}i++;j++;}}
              if(bad){if(ix==0){good=false;break;}p.t.resize(t0);}}
          if(good){C.sz+=1+p.t.size()/4;L.push_back(std::move(p));}}}
      it=C.m.emplace(h.k(),std::move(L)).first;}
    for(auto&p:it->second){auto&Y=YX[z][q][p.y];i64 T[128];for(auto&G:Y.G){for(int i=0;i<p.nsec;i++)T[i]=0;for(auto&x:p.t)T[x.sec]+=(i64)cs[x.is]*G.c[x.iy];if(T[0]>AMAX)continue;bitset<128> sums;sums[T[0]]=1;for(int i=1;i<p.nsec;i++)if(T[i]>0&&T[i]<=AMAX)sums|=sums<<T[i];fn(G.g,(int)p.e,sums,S.h.nU+Y.h.nU);}}};
  #pragma omp parallel for schedule(dynamic) reduction(+:np1)
  for(int z=0;z<nz;z++){int t=z%nt,col=z/nt,rho=TY[t].r;if(rho>=D)continue;auto&P=PA[z];{Open o=root(1,t,col);P[rho].ix[keyO(o)]=0;Part x;x.o=o;P[rho].P.push_back(x);}
    for(int r=0;r<=D;r++)P[r].upto.assign(H+1,0);
    for(int q=1;q<=H;q++){
      for(int r=rho+q;r<=D-2*q;r++)for(int i=0;i<(int)P[r-q].P.size();i++)for(int j=0;j<(int)CL[z][q].C.size();j++){const Open&S=P[r-q].P[i].o;auto&c=CL[z][q].C[j];
            if(S.h.slack-c.h.con+EMAX-1<0||S.h.ex+c.h.ex>ETOT||S.h.nd+c.h.nd>DMAX||S.h.nU+c.h.nU>UMAX||S.h.a+c.h.a>AMAX)continue;Open N;if(!addChild(S,c,N,1)||!goodSoFar(N,t,col,1))continue;
            Key k=keyO(N);auto it=P[r].ix.find(k);if(it==P[r].ix.end()){P[r].ix[k]=P[r].P.size();Part x;x.o=std::move(N);x.from.push_back({r-q,i,q,j});P[r].P.push_back(std::move(x));}else P[r].P[it->second].from.push_back({r-q,i,q,j});}
      for(int r=0;r<=D;r++)P[r].upto[q]=P[r].P.size();}
    for(int r=0;r<=D;r++){P[r].ix.clear();np1+=P[r].P.size();}}
  fprintf(stderr,"centre: small products %lld  %.1fs\n",(long long)np1,omp_get_wtime()-T0);
  {struct Job{int z,q2,r,i;};vector<Job> jobs;                                                     // S = P[r][i] + child of rank q2, last child of rank D-r-q2 >= q2 ; q2 = 0: S = root
    for(int z=0;z<nz;z++){int rho=TY[z%nt].r;if(rho>=D)continue;if(D-rho<=H)jobs.push_back({z,0,rho,0});for(int q2=1;q2<=H;q2++)for(int r=max(rho,D-q2-H);r<=D-2*q2;r++)for(int i=0;i<PA[z][r].upto[q2];i++)jobs.push_back({z,q2,r,i});}
    stable_sort(jobs.begin(),jobs.end(),[&](const Job&a,const Job&b){return make_pair(a.z,a.r+a.q2)<make_pair(b.z,b.r+b.q2);});
    vector<omp_lock_t> lk(nz);for(auto&l:lk)omp_init_lock(&l);vector<unordered_map<Key,int,KH>> ux(nz);
    #pragma omp parallel
    {vector<vector<unordered_map<Key,bitset<128>,KH>>> cache(nz,vector<unordered_map<Key,bitset<128>,KH>>(H+1));
      #pragma omp for schedule(dynamic,4) reduction(+:nder)
      for(size_t w=0;w<jobs.size();w++){auto J=jobs[w];int z=J.z,t=z%nt,col=z/nt,q=D-J.r-J.q2;const Open&S0=PA[z][J.r].P[J.i].o;int nj=J.q2?CL[z][J.q2].C.size():1;
        for(int j=0;j<nj;j++){Open N;if(J.q2){auto&c=CL[z][J.q2].C[j];if(S0.h.slack-c.h.con+EMAX-1<0||S0.h.ex+c.h.ex>ETOT||S0.h.nd+c.h.nd>DMAX||S0.h.nU+c.h.nU>UMAX||S0.h.a+c.h.a>AMAX)continue;if(!addChild(S0,c,N,1)||!goodSoFar(N,t,col,1))continue;}else N=S0;
          nder++;int a=N.h.a;N.h.a=0;Key k=keyO(N);N.h.a=a;auto&K=cache[z][q];auto it=K.find(k);
          if(it==K.end()){bitset<128> ok;partners(z,q,N,[&](int g,int,const bitset<128>&sums,int nU){for(int i:LY[z][q][g]){int ay=CL[z][q].C[i].h.a;for(auto&T:TG)if(nU<=T.rk)for(int v=0;v+ay<=T.t2;v++)if(sums[T.t2-ay-v])ok[v]=1;}});it=K.emplace(k,ok).first;}
          if(!it->second[a])continue;
          Key kk=keyO(N,q);array<i32,4> fr={J.r,J.i,J.q2,j};omp_set_lock(&lk[z]);auto jt=ux[z].find(kk);if(jt==ux[z].end()){ux[z][kk]=US[z].size();Part x;x.o=std::move(N);x.from.push_back(fr);x.use=true;US[z].push_back(std::move(x));}else US[z][jt->second].from.push_back(fr);omp_unset_lock(&lk[z]);}}}
    // last children, then everything below
    vector<pair<int,int>> uj;for(int z=0;z<nz;z++)for(int i=0;i<(int)US[z].size();i++)uj.push_back({z,i});nus=uj.size();stable_sort(uj.begin(),uj.end(),[&](auto&a,auto&b){auto&x=US[a.first][a.second].from[0];auto&y=US[b.first][b.second].from[0];return make_pair(a.first,x[0]+x[2])<make_pair(b.first,y[0]+y[2]);});
    #pragma omp parallel for schedule(dynamic,16)
    for(size_t w=0;w<uj.size();w++){int z=uj[w].first;auto&U=US[z][uj[w].second];int q=D-U.from[0][0]-U.from[0][2];partners(z,q,U.o,[&](int g,int,const bitset<128>&sums,int nU){for(int i:LY[z][q][g]){int v=CL[z][q].C[i].h.a+U.o.h.a;for(auto&T:TG)if(nU<=T.rk&&v<=T.t2&&sums[T.t2-v])CL[z][q].use[i]=1;}});
      for(auto&f:U.from){PA[z][f[0]].P[f[1]].use=true;if(f[2])CL[z][f[2]].use[f[3]]=1;}}
    #pragma omp parallel for schedule(dynamic)
    for(int z=0;z<nz;z++)for(int r=D;r>=0;r--)for(auto&x:PA[z][r].P)if(x.use)for(auto&f:x.from){PA[z][f[0]].P[f[1]].use=true;CL[z][f[2]].use[f[3]]=1;}}
  {i64 u=0,a=0;for(auto&v:CL)for(auto&T:v)for(char c:T.use){u+=c;a++;}fprintf(stderr,"centre: products with one child missing %lld, of them completed to the right t^2 %lld, closed classes in them %lld of %lld  %.1fs\n",(long long)nder,(long long)nus,(long long)u,(long long)a,omp_get_wtime()-T0);}
  if(onlycount)return 0;
  // ---- pass 1, down: which classes occur in such a tree
  for(int r=H;r>=1;r--){vector<pair<int,int>> jobs;for(int z=0;z<nz;z++)for(size_t j=0;j<OP[z][r].O.size();j++)jobs.push_back({z,(int)j});
    #pragma omp parallel
    {vector<Att> A;
      #pragma omp for schedule(dynamic,64)
      for(size_t w=0;w<jobs.size();w++){int z=jobs[w].first,j=jobs[w].second;const Open&o=OP[z][r].O[j];attach(o.h,z%nt,z/nt,A);for(auto&a:A){if(TY[a.zp%nt].r>D-r)continue;Closed c;if(!closeH(o,z%nt,z/nt,a,c,1))continue;auto it=CL[a.zp][r].ix.find(keyC(c));if(it!=CL[a.zp][r].ix.end()&&CL[a.zp][r].use[it->second]){OP[z][r].use[j]=1;break;}}}}
    #pragma omp parallel for schedule(dynamic)
    for(int zz=0;zz<nz;zz++){int z=nz-1-zz;auto&T=OP[z][r];bool any=false;for(char c:T.use)any|=c;if(!any)continue;enumOpen(z,r,false,[&](const vector<int>&ch,Open&o){auto it=T.ix.find(keyO(o));if(it!=T.ix.end()&&T.use[it->second])for(size_t i=0;i<ch.size();i+=2)CL[z][ch[i]].use[ch[i+1]]=1;});}}
  {i64 u=0,a=0,v=0,b=0;for(auto&x:CL)for(auto&T:x)for(char c:T.use){u+=c;a++;}for(auto&x:OP)for(auto&T:x)for(char c:T.use){v+=c;b++;}fprintf(stderr,"needed: open %lld of %lld, closed %lld of %lld  %.1fs\n",(long long)v,(long long)b,(long long)u,(long long)a,omp_get_wtime()-T0);}
  // ---- pass 2, up
  C4of.assign(nz,vector<vector<vector<int>>>(H+1));for(int z=0;z<nz;z++)for(int q=1;q<=H;q++)C4of[z][q].resize(CL[z][q].C.size());
  for(int r=1;r<=H;r++){size_t o0=O4.size(),c0=C4.size();
    #pragma omp parallel for schedule(dynamic)
    for(int zz=0;zz<nz;zz++){int z=nz-1-zz,t=z%nt,col=z/nt;auto&T=OP[z][r];bool any=false;for(char c:T.use)any|=c;if(!any)continue;unordered_map<Key,int,KH> ix;vector<Open4> L;
      enumOpen(z,r,true,[&](const vector<int>&ch,Open&o1){auto it=T.ix.find(keyO(o1));if(it==T.ix.end()||!T.use[it->second])return;int j1=it->second,k=ch.size()/2;vector<int> pick(k);vector<int> pos(k);
        function<void(int,const Open&)> rec=[&](int i,const Open&S){
          if(i==k){Open o=S;trunc_(o,t,col,2);Key key=keyO(o,j1);auto jt=ix.find(key);if(jt==ix.end()){ix[key]=L.size();Open4 x;x.z=z;x.r=r;x.j=j1;x.o=std::move(o);x.der.push_back(pick);L.push_back(std::move(x));}else L[jt->second].der.push_back(pick);return;}
          auto&V=C4of[z][ch[2*i]][ch[2*i+1]];int st=(i&&ch[2*i]==ch[2*i-2]&&ch[2*i+1]==ch[2*i-1])?pos[i-1]:0;
          for(int p=st;p<(int)V.size();p++){Open N;if(!addChild(S,C4[V[p]].c,N,2)||!goodSoFar(N,t,col,2))continue;pos[i]=p;pick[i]=V[p];rec(i+1,N);}};
        rec(0,root(2,t,col));});
      #pragma omp critical
      for(auto&x:L)O4.push_back(std::move(x));}
    size_t o1=O4.size();vector<unordered_map<Key,int,KH>> ix(nz);vector<omp_lock_t> lk(nz);for(auto&l:lk)omp_init_lock(&l);vector<deque<Closed4>> loc(nz);
    #pragma omp parallel
    {vector<Att> A;
      #pragma omp for schedule(dynamic,16)
      for(size_t w=o0;w<o1;w++){auto&X=O4[w];int z=X.z,t=z%nt,col=z/nt;const Open&p1=OP[z][r].O[X.j];attach(p1.h,t,col,A);for(auto&a:A){if(TY[a.zp%nt].r>D-r)continue;Closed c;if(!closeH(p1,t,col,a,c,1))continue;auto it=CL[a.zp][r].ix.find(keyC(c));if(it==CL[a.zp][r].ix.end()||!CL[a.zp][r].use[it->second])continue;int j=it->second;Closed d;if(!closeH(X.o,t,col,a,d,2))continue;Key k=keyC(d,j);
          omp_set_lock(&lk[a.zp]);auto jt=ix[a.zp].find(k);if(jt==ix[a.zp].end()){ix[a.zp][k]=loc[a.zp].size();Closed4 y;y.z=a.zp;y.q=r;y.j=j;y.c=std::move(d);y.src.push_back({(int)w,(i16)a.kind,(i16)a.e});loc[a.zp].push_back(std::move(y));}else loc[a.zp][jt->second].src.push_back({(int)w,(i16)a.kind,(i16)a.e});omp_unset_lock(&lk[a.zp]);}
        X.o.g.clear();X.o.g.shrink_to_fit();}}
    for(auto&L:loc)for(auto&y:L){C4of[y.z][r][y.j].push_back(C4.size());C4.push_back(std::move(y));}
    fprintf(stderr,"pass 2 rank %2d: open %9zu  closed %9zu  %.1fs\n",r,O4.size()-o0,C4.size()-c0,omp_get_wtime()-T0);}
  // ---- pass 2, centre
  set<string> seen;FILE*out=fopen(argv[6],"w");i64 n4=0,nt4=0,nhit=0,capped=0;
  vector<vector<vector<vector<int>>>> of(nz);vector<deque<Part4>> L(nz);
  #pragma omp parallel for schedule(dynamic) reduction(+:n4)
  for(int zz=0;zz<nz;zz++){int z=zz,t=z%nt,col=z/nt,rho=TY[t].r;if(rho>=D||US[z].empty())continue;auto&P=PA[z];of[z].resize(D+1);
    for(int r=0;r<=D;r++){of[z][r].resize(P[r].P.size());for(int i=0;i<(int)P[r].P.size();i++){auto&x=P[r].P[i];if(!x.use)continue;unordered_map<Key,int,KH> ix;
        if(r==rho&&x.from.empty()){Part4 y;y.o=root(2,t,col);of[z][r][i].push_back(L[z].size());L[z].push_back(y);continue;}
        for(auto&f:x.from)for(int s:of[z][f[0]][f[1]])for(int c:C4of[z][f[2]][f[3]]){Open N;if(!addChild(L[z][s].o,C4[c].c,N,2)||!goodSoFar(N,t,col,2))continue;Key k=keyO(N);auto it=ix.find(k);if(it==ix.end()){ix[k]=L[z].size();of[z][r][i].push_back(L[z].size());Part4 y;y.o=std::move(N);y.from.push_back({s,c});L[z].push_back(std::move(y));}else L[z][it->second].from.push_back({s,c});}}}
    n4+=L[z].size();}
  {vector<pair<int,int>> uj;for(int z=0;z<nz;z++)for(int i=0;i<(int)US[z].size();i++)uj.push_back({z,i});stable_sort(uj.begin(),uj.end(),[&](auto&a,auto&b){auto&x=US[a.first][a.second].from[0];auto&y=US[b.first][b.second].from[0];return make_pair(a.first,x[0]+x[2])<make_pair(b.first,y[0]+y[2]);});
  #pragma omp parallel for schedule(dynamic,1) reduction(+:nt4,capped)
  for(size_t w=0;w<uj.size();w++){int z=uj[w].first,t=z%nt,col=z/nt;auto&U=US[z][uj[w].second];auto&LL=L[z];vector<Part4> Q;unordered_map<Key,int,KH> ix;                             // products with one child missing, now with the data for t^4
    for(auto&f:U.from)for(int s:of[z][f[0]][f[1]]){if(!f[2]){Part4 y;y.o=LL[s].o;y.from.push_back({s,-1});Q.push_back(y);continue;}
        for(int c:C4of[z][f[2]][f[3]]){Open N;if(!addChild(LL[s].o,C4[c].c,N,2)||!goodSoFar(N,t,col,2))continue;Key k=keyO(N);auto it=ix.find(k);if(it==ix.end()){ix[k]=Q.size();Part4 y;y.o=std::move(N);y.from.push_back({s,c});Q.push_back(std::move(y));}else Q[it->second].from.push_back({s,c});}}
    if(Q.empty())continue;int q=D-U.from[0][0]-U.from[0][2];vector<array<i64,2>> T;
    function<void(int,vector<vector<int>>&,size_t)> ways=[&](int s,vector<vector<int>>&w,size_t cap){if(LL[s].from.empty()){w.push_back({});return;}for(auto&f:LL[s].from){vector<vector<int>> v;ways(f[0],v,cap);for(auto&x:v){if(w.size()>=cap)return;x.push_back(f[1]);w.push_back(x);}}};
    partners(z,q,U.o,[&](int g,int e,const bitset<128>&sums,int nU){for(int i:LY[z][q][g]){int v=CL[z][q].C[i].h.a+U.o.h.a;vector<char> tg(TG.size());bool any=false;for(size_t h=0;h<TG.size();h++){tg[h]=nU<=TG[h].rk&&v<=TG[h].t2&&sums[TG[h].t2-v];any|=tg[h];}if(!any)continue;
        for(int c:C4of[z][q][i])for(auto&S4:Q){const Open&S=S4.o;const Closed&y=C4[c].c;nt4++;int f=S.h.slack-y.h.con+e;if(!sectors(S,y,f,t,col,2,T))continue;string who;
          for(size_t h=0;h<TG.size();h++)if(tg[h]){bool ok=false;const int k2=col==1&&!TRI?2:1;   /* a short root has integer fluxes */ for(auto&G:SUBG[lg(T.size()/k2)]){i64 a=0,b=0;bool good=true;for(int x0:G){const int x=k2*x0;if(T[x][0]<0){good=false;break;}a+=T[x][0];b+=T[x][1];}if(good&&a==TG[h].t2&&b==TG[h].t4){ok=true;break;}}if(ok)who+=(who.size()?",":"")+TG[h].name;}
          if(who.empty())continue;const size_t cap=200000;vector<vector<int>> w;for(auto&fr:S4.from){vector<vector<int>> v;ways(fr[0],v,cap);for(auto&x:v){if(fr[1]>=0)x.push_back(fr[1]);w.push_back(x);}}vector<TreeS> trees;for(auto&x:w){x.push_back(c);combine(t,x,trees,cap);if(trees.size()>=cap)break;}if(trees.size()>=cap||w.size()>=cap)capped++;
          for(auto&x:trees){string N,E;int cnt=0;show(x,-1,0,e,0,N,E,cnt);string key=canonTree(x,e);
            #pragma omp critical
            if(seen.insert(key).second){fprintf(out,"%s | %s |%s\n",who.c_str(),N.c_str(),E.c_str());nhit++;}}}}});}}
  fclose(out);fprintf(stderr,"centre: products %lld, trees of classes tested at t^4 %lld, quivers that agree through t^4 %lld%s  %.1fs\n",(long long)n4,(long long)nt4,(long long)nhit,capped?" (some lists cut)":"",omp_get_wtime()-T0);(void)verbose;}
