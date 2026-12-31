// exact12p: every quiver without double or triple edges for a given rank D and a given dimension h and flavour algebra of the Higgs branch
//   all connected quivers without closed loops or with one closed loop (cy=2: also with two closed loops that share at most one node); nodes SO(n), Sp(r), U(r), also with one or two hypermultiplets in the
//   adjoint or antisymmetric representation; ordinary edges of any multiplicity; flavour boxes; no bound on the over-balance or on the size of the legs
// usage: exact12p D h targets out t1= a1= bg= [options, see gauge.sh]
//   ab=n: at most n nodes U(r) or SO(2), abx=1: exactly n;  rm= um=: largest rank of SO, Sp and of U;  cy=: closed loops;  su=N: one more node SU(N);  xs=n: only quivers with at least D-n nodes
//   kids=n pr=j: n child processes, j at a time, that share the tables;  tl= time limit in seconds, mmin= free memory in MB that a new child needs
//   t1, a1: number of u(1) and su(2) factors of the flavour algebra;  bg=N: a factor so(N), N>=5;  bg=100+k: a factor sp(k), k>=3
// method: a tree is cut at its centre, a quiver with a loop also at two nodes of the loop.  Branches and arcs are described by their values (the first coefficients of their part of the monopole formula for each
//   relevant flux of the node they hang on).  Those with equal values are stored once together with their number, so that the coefficient of t^2 is computed only once for each group of such quivers.
//   The quivers with the right coefficient are built one by one and tested through t^4.
// Fluxes are stored doubled, exponents are 2 Delta.  A quiver is kept if its monopole formula agrees with a target through t^4 for integer fluxes or for both copies.
#include <bits/stdc++.h>
#include <omp.h>
#include <sys/wait.h>
#include <unistd.h>
using namespace std;typedef int16_t i16;typedef int32_t i32;typedef int64_t i64;
static char bs(char T){return strchr("uaABCDsv",T)?'u':strchr("ceEFGH",T)?'c':'d';}
static int lp(char T){for(const char*s:{"uaABCD","ceEFGH","dhIJKM"}){const char*q=strchr(s,T);if(q)return q-s;}return 0;}
struct Type{char T;int r,need;string name;};static vector<Type> TY;static int nt;static map<pair<char,int>,int> TI;
static int D,N,M=2,EMAX=8,ETOT=12,ATT=2,RM=4,LA1=0,LBG=0,LAM=1,CMAX=6,AMAX=0,NBOX=2;static bool LOOP=false,NODBL=false,NOU=false;static int O2=1;static double T0;
static const int NK=15;   // 0 "-",1 "=",2 ">",3 "<",4 "R",5 "L",6 "Q": KA factor of the first node, KB of the second, KM multiplicity, KD 0 same colour 1 first long 2 second long
static const int KA[NK]={1,1,2,1,2,1,1,1,1,1,1,1,1,1,1},KB[NK]={1,1,1,2,1,2,1,1,1,1,1,1,1,1,1},KM[NK]={1,2,1,1,2,2,4,3,5,6,7,8,9,10,11},KD[NK]={0,0,1,2,1,2,0,0,0,0,0,0,0,0,0};static const char*KS[NK]={"-","=",">","<","R","L","Q","T","V","W","X","Y","Z","P","N"};
static const int MK[12]={0,0,1,7,6,8,9,10,11,12,13,14};   // edge kind of multiplicity m
static vector<vector<signed char>> BK[2];                                              // BK[col][t][f]: -1 not allowed, 0 smooth, 1 A1, 2 c with box 4, 3 ambiguous, 4 large slice
struct Target{string name;int t2,t4;};static vector<Target> TG;
static bool isU(int t){return bs(TY[t].T)=='u';}static bool isAb(int t){return isU(t)||(TY[t].r==1&&TY[t].T=='d');}
static int dimv(int a,int b){return isU(a)&&isU(b)?TY[b].r:2*TY[b].r;}                 // what b contributes to a
static const int INF=9999;struct Val{i32 B;i32 c0,c2,c4,c1=0,c3=0;};static const i32 CM=1000000;static inline i32 cl(i64 x){return x>CM?CM:(i32)x;}
static inline void add(Val&a,Val b){if(b.B>=INF)return;if(a.B>=INF){a=b;return;}if(a.B<=-900)return;if(b.B<=-900){a=b;return;}if(b.B<a.B)swap(a,b);int d=b.B-a.B;
  if(d==0){a.c0=cl((i64)a.c0+b.c0);a.c1=cl((i64)a.c1+b.c1);a.c2=cl((i64)a.c2+b.c2);a.c3=cl((i64)a.c3+b.c3);a.c4=cl((i64)a.c4+b.c4);}
  else if(d==1){a.c1=cl((i64)a.c1+b.c0);a.c2=cl((i64)a.c2+b.c1);a.c3=cl((i64)a.c3+b.c2);a.c4=cl((i64)a.c4+b.c3);}
  else if(d==2){a.c2=cl((i64)a.c2+b.c0);a.c3=cl((i64)a.c3+b.c1);a.c4=cl((i64)a.c4+b.c2);}
  else if(d==3){a.c3=cl((i64)a.c3+b.c0);a.c4=cl((i64)a.c4+b.c1);}else if(d==4)a.c4=cl((i64)a.c4+b.c0);}
static inline Val mul(const Val&a,const Val&b){if(a.B<=-900)return a;if(b.B<=-900)return b;if(a.B>=INF||b.B>=INF)return{INF,0,0,0};
  return{a.B+b.B,cl((i64)a.c0*b.c0),cl((i64)a.c0*b.c2+(i64)a.c1*b.c1+(i64)a.c2*b.c0),cl((i64)a.c0*b.c4+(i64)a.c1*b.c3+(i64)a.c2*b.c2+(i64)a.c3*b.c1+(i64)a.c4*b.c0),
    cl((i64)a.c0*b.c1+(i64)a.c1*b.c0),cl((i64)a.c0*b.c3+(i64)a.c1*b.c2+(i64)a.c2*b.c1+(i64)a.c3*b.c0)};}
struct Pts{int n=0;vector<vector<int>> x;vector<int> F;vector<Val> P;};static vector<Pts> PT[2];static vector<atomic<int>> PR[2];
static void makepts(Pts&p,int L,int t,int col,int s){if(col==1&&s==1)return;char T=TY[t].T;int r=TY[t].r;bool U=isU(t);int top=col==1?(L?8:4):(s?(L?3:1):(L?4:2));
  vector<int> vals;for(int v=s;v<=top;v+=2){vals.push_back(v);if(U&&v)vals.push_back(-v);}
  vector<int> cur;function<void(int)> rec=[&](int i){if((int)cur.size()==r){if(T=='s'){int S=0;for(int v:cur)S+=v;if(S)return;}p.x.push_back(cur);return;}for(int j=i;j<(int)vals.size();j++){cur.push_back(vals[j]);rec(j);cur.pop_back();}};rec(0);p.n=p.x.size();
  for(auto&x:p.x){int V=0,F=0;bool z=false;for(int i=0;i<r;i++){F+=abs(x[i]);z|=x[i]==0;for(int j=i+1;j<r;j++)V-=U?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}V*=1-lp(T);if(bs(T)=='c')V-=4*F;
    vector<int> degs;map<int,int> cnt;for(int v:x)cnt[U?v:abs(v)]++;for(auto&kv:cnt){int v=kv.first,c=kv.second;if(U||v)for(int j=1;j<=c;j++)degs.push_back(j);else if(bs(T)=='d'){for(int j=1;j<c;j++)degs.push_back(2*j);degs.push_back(c);}else for(int j=1;j<=c;j++)degs.push_back(2*j);}
    int d1=0,d2=0;for(int d:degs){d1+=d==1;d2+=d==2;}if(T=='s')d1--;int w=bs(T)=='d'&&!z?2:1;p.F.push_back(F);p.P.push_back({V/2,w,w*d1,w*(d1*(d1+1)/2+d2)});}}
static const Pts& pts(int L,int t,int col,int s){int z=t*4+2*col+s;if(PR[L][z].load(memory_order_acquire)!=2){
  #pragma omp critical(pts)
  if(PR[L][z].load()!=2){makepts(PT[L][z],L,t,col,s);PR[L][z].store(2,memory_order_release);}}
  return PT[L][z];}
static vector<atomic<vector<i16>*>> EM[2];
static const vector<i16>& edgeM(int L,int kind,int cola,int s,int ta,int tb){size_t ix=((((size_t)kind*2+cola)*2+s)*nt+ta)*nt+tb;auto*q=EM[L][ix].load(memory_order_acquire);if(q)return *q;
  int colb=KD[kind]==0?cola:1-cola,sa=KD[kind]==2?0:s,sb=KD[kind]==1?0:s,ka=KA[kind],kb=KB[kind],m2=KM[kind];const Pts&A=pts(L,ta,cola,sa),&B=pts(L,tb,colb,sb);bool uu=isU(ta)&&isU(tb);
  auto*M2=new vector<i16>((size_t)A.n*B.n);for(int i=0;i<A.n;i++)for(int j=0;j<B.n;j++){int e=0;for(int x:A.x[i])for(int y:B.x[j])e+=uu?abs(ka*x-kb*y):abs(ka*x+kb*y)+abs(ka*x-kb*y);(*M2)[(size_t)i*B.n+j]=e*m2/2;}
  vector<i16>*ex=nullptr;if(EM[L][ix].compare_exchange_strong(ex,M2))return *M2;delete M2;return *ex;}
static vector<vector<int>> SUBG[8];
static void initsub(int n){int K=1<<n;set<vector<int>> A;A.insert({0});bool ch=true;while(ch){ch=false;vector<vector<int>> B(A.begin(),A.end());for(auto&g:B)for(int x=1;x<K;x++){if(find(g.begin(),g.end(),x)!=g.end())continue;set<int> h(g.begin(),g.end());for(int y:g)h.insert(x^y);vector<int> w(h.begin(),h.end());if(A.insert(w).second)ch=true;}}SUBG[n].assign(A.begin(),A.end());}
static const int MXN=48,MXE=64;   // room for the nodes and edges of a quiver
struct Quiver{int n=0;int t[MXN],f[MXN],col[MXN];int ne=0;struct Ed{int a,b,k;}e[MXE];};     // edge kinds with a the node with the factor KA
struct Graph{int n=0;vector<vector<pair<int,int>>> nb;vector<int> cut,elim,par,parE;vector<char> isCut;
  void build(const Quiver&q){n=q.n;nb.assign(n,{});for(int i=0;i<q.ne;i++){nb[q.e[i].a].push_back({q.e[i].b,i});nb[q.e[i].b].push_back({q.e[i].a,i});}cut.clear();elim.clear();isCut.assign(n,0);vector<char> gone(n,0);
    while(true){vector<int> dg(n,0);vector<char> in(n);for(int v=0;v<n;v++)in[v]=!gone[v];for(int v=0;v<n;v++)if(in[v])for(auto&x:nb[v])if(!gone[x.first])dg[v]++;vector<int> st;for(int v=0;v<n;v++)if(in[v]&&dg[v]<=1)st.push_back(v);
      while(!st.empty()){int v=st.back();st.pop_back();if(!in[v])continue;in[v]=0;for(auto&x:nb[v])if(in[x.first]&&--dg[x.first]==1)st.push_back(x.first);}
      int b=-1;for(int v=0;v<n;v++)if(in[v]&&(b<0||dg[v]>dg[b]||(dg[v]==dg[b]&&TY[q.t[v]].r<TY[q.t[b]].r)))b=v;if(b<0)break;gone[b]=1;isCut[b]=1;cut.push_back(b);}
    par.assign(n,-1);parE.assign(n,-1);vector<char> seen(n,0);for(int r=0;r<n;r++){if(isCut[r]||seen[r])continue;vector<int> st={r},o;seen[r]=1;while(!st.empty()){int v=st.back();st.pop_back();o.push_back(v);for(auto&x:nb[v])if(!isCut[x.first]&&!seen[x.first]){seen[x.first]=1;par[x.first]=v;parE[x.first]=x.second;st.push_back(x.first);}}reverse(o.begin(),o.end());for(int v:o)elim.push_back(v);}}};
static Val evalQ(const Graph&G,const Quiver&q,const char*sh,int L){int n=G.n;static thread_local vector<vector<Val>> cur;static thread_local vector<int> cp;if((int)cur.size()<n)cur.resize(n);cp.assign(n,0);
  const Pts*P[MXN];for(int v=0;v<n;v++){P[v]=&pts(L,q.t[v],q.col[v],sh[v]);if(!P[v]->n)return{-1000,0,0,0};}
  struct ER{const i16*M;int w;};ER R[MXE];for(int i=0;i<q.ne;i++){int a=q.e[i].a,b=q.e[i].b,k=q.e[i].k;int s=KD[k]==2?sh[b]:sh[a];R[i]={edgeM(L,k,q.col[a],s,q.t[a],q.t[b]).data(),P[b]->n};}
  auto E=[&](int i,int v,int xv,int xw)->int{auto&r=R[i];return q.e[i].a==v?r.M[(size_t)xv*r.w+xw]:r.M[(size_t)xw*r.w+xv];};
  Val tot{INF,0,0,0};int nc=G.cut.size();
  while(true){Val T{0,1,0,0};
    for(int i=0;i<nc;i++){int v=G.cut[i];Val x=P[v]->P[cp[v]];x.B+=q.f[v]*P[v]->F[cp[v]]/2;T=mul(T,x);for(auto&y:G.nb[v])if(G.isCut[y.first]&&y.first>v)T.B+=E(y.second,v,cp[v],cp[y.first]);}
    for(int v:G.elim){int m=P[v]->n;auto&c=cur[v];c.resize(m);for(int x=0;x<m;x++){c[x]=P[v]->P[x];c[x].B+=q.f[v]*P[v]->F[x]/2;for(auto&y:G.nb[v])if(G.isCut[y.first])c[x].B+=E(y.second,v,x,cp[y.first]);}}
    for(int v:G.elim){int p=G.par[v],m=P[v]->n;auto&c=cur[v];if(p<0){Val s{INF,0,0,0};for(int x=0;x<m;x++)add(s,c[x]);T=mul(T,s);}
      else{int w=P[p]->n;auto&cpv=cur[p];for(int y=0;y<w;y++){Val s{INF,0,0,0};for(int x=0;x<m;x++){Val z=c[x];z.B+=E(G.parE[v],v,x,y);add(s,z);}cpv[y]=mul(cpv[y],s);}}}
    add(tot,T);if(tot.B<=-900||tot.B<0)return tot;
    int i=0;while(i<nc){int v=G.cut[i];if(++cp[v]<P[v]->n)break;cp[v]=0;i++;}if(i==nc)break;}
  return tot;}
static string show(const Quiver&q){string s;for(int v=0;v<q.n;v++)s+=(v?" ":"")+TY[q.t[v]].name+(q.f[v]?"["+to_string(q.f[v])+"]":"");s+=" |";for(int i=0;i<q.ne;i++)s+=" "+to_string(q.e[i].a)+KS[q.e[i].k]+to_string(q.e[i].b);return s;}

struct Stat{i64 comb=0,ev=0,good=0,p2=0,p4=0;};
struct T3{string name;int t2,t3,t4;};static vector<T3> TT;
static i64 co(const Val&y,int k){int j=k-y.B;return j<0?0:j==0?y.c0:j==1?y.c1:j==2?y.c2:j==3?y.c3:j==4?y.c4:0;}
static bool test(const Quiver&q,Stat&st,vector<string>&out){static thread_local Graph G;G.build(q);st.ev++;char sh[MXN]={0};Val z=evalQ(G,q,sh,0);if(z.B!=0||z.c0!=1||z.c1!=0||z.c2>AMAX)return false;st.good++;
  int n=q.n;bool half=true;for(int v=0;v<n;v++)if(q.f[v]&1)half=false;i64 S[2][5]={{1,0,z.c2,0,0},{0,0,0,0,0}};
  if(half){for(int v=0;v<n;v++)sh[v]=1;Val y=evalQ(G,q,sh,0);if(y.B<2||y.B>=INF)half=false;else S[1][2]=co(y,2);}
  bool c0=false,c1=false;for(auto&T:TT){c0|=S[0][2]==T.t2;c1|=half&&S[0][2]+S[1][2]==T.t2;}if(!c0&&!c1)return false;st.p2++;
  for(int m=0;m<(c1?2:1);m++){for(int v=0;v<n;v++)sh[v]=m;Val y=evalQ(G,q,sh,1);if(y.B<=-900||(m==0&&(y.B!=0||y.c0!=1||y.c1!=0))||(m==1&&y.B<2))return false;for(int k=2;k<=4;k++)S[m][k]=co(y,k);}
  string who;for(auto&T:TT){string gs;if(c0&&S[0][2]==T.t2&&S[0][3]==T.t3&&S[0][4]==T.t4)gs+="{0}";if(c1&&S[0][2]+S[1][2]==T.t2&&S[0][3]+S[1][3]==T.t3&&S[0][4]+S[1][4]==T.t4)gs+="{0,1}";if(!gs.empty())who+=(who.empty()?"":",")+T.name+gs;}
  if(who.empty())return false;st.p4++;out.push_back(who+" | "+show(q));return true;}

// ---- node types, flavour algebras, budgets ----
struct ET{char T;int r,dim,need,ev,N;char K='c';bool odd=false;int off=0,la=0,lb=0,xb=0;};   // K: c Sp, o SO, u U, s SU;  off: 4h of the node at balance, la: number of su(2) from a loop, xb: boxes that the evaluator adds
static vector<ET> ty;static int net;   // r rank, dim of the vector representation (2N for unitary nodes), need: matter for balance, ev: type index of the evaluator
static int CNT=0;static int T1=0,A1=0,BG=0,H4=0,NAB=5,RMX=6,UMX=4,SUN=0,MM=11,CY=1,PART=0,NPT=1;static int XSM=-1;   // xs=n: only quivers whose nodes have a total rank above one of at most n, so at least D-n nodes
static int CNN=0;static long long NCN=0;   // cnn=n: also count the quivers with at least n nodes
static int ABX=0;   // ABX: only quivers with exactly NAB nodes U(r) or SO(2)
static double TL=1e18;static bool late=false;static int ONLY=0,QP=0,NQ=1;   // only=1: only the quivers rooted on a cycle, only=2: all others

struct Fl{int t1=0,a1=0,bg=0;bool ok=true;};
static inline bool so_(int t){return ty[t].K=='o';}static inline bool isab(int t){return ty[t].K=='u';}static inline bool un(int t){return ty[t].K=='u'||ty[t].K=='s';}
static bool eok(int a,int b,int m){if(un(a)||un(b))return true;return so_(a)!=so_(b)||m%2==0;}
static void soN(Fl&r,int N){if(N!=BG)r.ok=false;r.bg=1;}
static void spN(Fl&r,int k){if(100+k!=BG)r.ok=false;r.bg=1;}                        // bg=100+k: one factor sp(k), k>=3
static Fl fle(int a,int b,int m){Fl r;if(un(a)||un(b)){r.t1=1;if(m==2)r.a1=1;else if(m==4)soN(r,6);else if(m!=1)r.ok=false;}
  else if(so_(a)!=so_(b)){if(m==2)r.t1=1;else if(m==3)r.a1=1;else if(m==4)r.a1=2;else if(m>4)soN(r,m);}else{if(m==2)r.a1=1;else if(m==4)soN(r,5);else if(m%2==0)spN(r,m/2);else r.ok=false;}return r;}
static Fl flb(int t,int f){Fl r;if(!f)return r;if(un(t)){r.t1=1;if(f==2)r.a1=1;else if(f==4)soN(r,6);else if(f!=1)r.ok=false;}
  else if(ty[t].K=='c'){if(f==2)r.t1=1;else if(f==3)r.a1=1;else if(f==4)r.a1=2;else if(f>4)soN(r,f);}else{if(f==2)r.a1=1;else if(f==4)soN(r,5);else if(f%2==0)spN(r,f/2);else r.ok=false;}return r;}
static inline int giv(int from,int to,int m){return m*(un(from)&&un(to)?ty[from].N:ty[from].dim);}
static inline bool par(int t,int w){return ty[t].K!='c'||!(w&1);}
struct B{short w=0,R=0,h=0;signed char t1=0,a1=0,bg=0,cy=0,ns=0,ab=0,xs=0;};
static inline B operator+(B a,const B&b){a.w+=b.w;a.R+=b.R;a.h+=b.h;a.t1+=b.t1;a.a1+=b.a1;a.bg+=b.bg;a.cy+=b.cy;a.ns+=b.ns;a.ab+=b.ab;a.xs+=b.xs;return a;}
static inline B operator-(B a,const B&b){a.w-=b.w;a.R-=b.R;a.h-=b.h;a.t1-=b.t1;a.a1-=b.a1;a.bg-=b.bg;a.cy-=b.cy;a.ns-=b.ns;a.ab-=b.ab;a.xs-=b.xs;return a;}
static inline bool nonneg(const B&a){return a.w>=0&&a.R>=0&&a.h>=0&&a.a1>=0&&a.bg>=0&&a.cy>=0&&a.ns>=0&&a.ab>=0&&a.xs>=0;}
static inline void af(B&b,const Fl&f){b.t1+=f.t1;b.a1+=f.a1;b.bg+=f.bg;}static inline void nodeB(B&b,int t){b.R+=ty[t].r;if(XSM>=0)b.xs+=ty[t].r-1;b.h+=ty[t].off;b.a1+=ty[t].la;b.bg+=ty[t].lb;if(isab(t)){b.t1--;b.ab++;}if(ty[t].K=='s')b.ns++;}
static inline bool okb(const B&b,int sl){return b.R<=D&&b.h<=H4&&b.t1<=T1+sl&&b.a1<=A1&&b.bg<=(BG?1:0)&&b.cy<=CY&&b.ns<=(SUN?1:0)&&b.ab<=NAB&&(XSM<0||b.xs<=XSM);}
static inline u_int64_t pk(const B&b){return (u_int64_t)(b.w&511)|(u_int64_t)(b.R&63)<<9|(u_int64_t)(b.h&511)<<15|(u_int64_t)((b.t1+16)&63)<<24|(u_int64_t)(b.a1&7)<<30|(u_int64_t)(b.bg&3)<<33|(u_int64_t)(b.cy&3)<<35|(u_int64_t)(b.ns&3)<<37|(u_int64_t)(b.ab&15)<<39|(u_int64_t)(b.xs&31)<<59;}
typedef u_int64_t u64;struct HH{size_t operator()(u64 x)const{x^=x>>31;x*=0x9E3779B97F4A7C15ull;x^=x>>29;x*=0xBF58476D1CE4E5B9ull;return x^(x>>32);}};
static bool over(){if(!late&&omp_get_wtime()-T0>TL)late=true;return late;}
// ---- attachments of a node: box and branches; classes, and explicit lists on demand ----
struct Mem{int ai;short s,m;};                              // branch: child type s, its attachment AT[s].v[rank of the branch - rank of s][ai], multiplicity m
struct Loop{int st;};                                       // closed path: frontier state in the arc table of the node type
struct Opt{B b;vector<Mem> br;vector<int> lp;};
struct ATab{vector<vector<B>> v;unordered_set<u64,HH> in;};static vector<ATab> AT;static vector<vector<Opt>> OPT;static vector<vector<pair<int,B>>> BOXES;   // BOXES[t]: f and its state
// arcs
struct Fr{int s;short wX;B b;vector<pair<int,int>> pre;int dir=0;};       // frontier: every node before is closed, the next node has type s and gets b.w; pre: (open state, multiplicity); dir: multiplicity of the direct edge
struct Op{int s;short wX;B b;vector<pair<int,B>> pre;};                    // open state: node s with matter b.w so far; pre: (frontier, attachment)
struct Arcs{vector<Fr> F;vector<Op> O;};static vector<Arcs> LA;            // LA[t]: arcs from t back to t, for the closed loops
static void arcs(int tX,int cap,bool restr,int cyIn,Arcs&Z){unordered_map<u64,int,HH> fi,oi;vector<vector<int>> FR(cap+1),OR(cap+1);const int sx=isab(tX),wmax=ty[tX].need+H4/ty[tX].dim;
  auto key=[&](int s,int wX,const B&b){return pk(b)|(u64)s<<43|(u64)wX<<50;};
  auto addF=[&](int s,int wX,const B&b,int o,int m){u64 k=key(s,wX,b);auto it=fi.find(k);int id;if(it==fi.end()){id=Z.F.size();fi[k]=id;Fr f;f.s=s;f.wX=wX;f.b=b;Z.F.push_back(f);FR[b.R].push_back(id);}else id=it->second;if(o<0)Z.F[id].dir=m;else Z.F[id].pre.push_back({o,m});};
  for(int s=restr?tX:0;s<net;s++)for(int m=1;m<=MM;m++){if(!eok(tX,s,m))continue;Fl f=fle(tX,s,m);if(!f.ok)continue;int wX=giv(s,tX,m);if(wX>wmax)continue;B b;af(b,f);b.w=giv(tX,s,m);if(okb(b,sx+isab(s))&&b.w<=ty[s].need+H4/ty[s].dim)addF(s,wX,b,-1,m);}
  for(int R=0;R<=cap;R++){if(over())return;
    for(size_t q=0;q<OR[R].size();q++){int o=OR[R][q];const Op O=Z.O[o];int s=O.s;for(int s2=restr?tX:0;s2<net;s2++)for(int m=1;m<=MM;m++){if(!eok(s,s2,m))continue;int W=O.b.w+giv(s2,s,m),e=W-ty[s].need;if(e<0||!par(s,W))continue;if(O.b.h+e*ty[s].dim>H4)break;Fl f=fle(s,s2,m);if(!f.ok)continue;
          B b=O.b;b.h+=e*ty[s].dim;af(b,f);b.w=giv(s,s2,m);if(!okb(b,sx+isab(s2))||b.w>ty[s2].need+(H4-b.h)/ty[s2].dim)continue;addF(s2,O.wX,b,o,m);}}
    for(size_t q=0;q<FR[R].size();q++){int fid=FR[R][q];const int s=Z.F[fid].s;const B b0=Z.F[fid].b;const int wX=Z.F[fid].wX;for(int Ra=0;R+ty[s].r+Ra<=cap;Ra++)for(const B&a:AT[s].v[Ra]){if(a.cy>cyIn)continue;B b=b0+a;nodeB(b,s);if(b.cy>cyIn||!okb(b,sx)||b.w>=ty[s].need+(H4-b.h)/ty[s].dim+0)continue;
          u64 k=key(s,wX,b);auto it=oi.find(k);int id;if(it==oi.end()){id=Z.O.size();oi[k]=id;Op o;o.s=s;o.wX=wX;o.b=b;Z.O.push_back(o);OR[b.R].push_back(id);}else id=it->second;Z.O[id].pre.push_back({fid,a});}}}}
static void prune(Arcs&Z,int t){vector<char> f(Z.F.size(),0),o(Z.O.size(),0);vector<int> st;for(size_t i=0;i<Z.F.size();i++)if(Z.F[i].s==t&&!Z.F[i].pre.empty()){f[i]=1;st.push_back(i);}
  while(!st.empty()){int i=st.back();st.pop_back();for(auto&p:Z.F[i].pre)if(!o[p.first]){o[p.first]=1;for(auto&q:Z.O[p.first].pre)if(!f[q.first]){f[q.first]=1;st.push_back(q.first);}}}
  vector<int> nf(f.size(),-1),no(o.size(),-1);Arcs Y;for(size_t i=0;i<f.size();i++)if(f[i]){nf[i]=Y.F.size();Y.F.push_back(move(Z.F[i]));}for(size_t i=0;i<o.size();i++)if(o[i]){no[i]=Y.O.size();Y.O.push_back(move(Z.O[i]));}
  for(auto&x:Y.F){vector<pair<int,int>> k;for(auto&p:x.pre)if(no[p.first]>=0)k.push_back({no[p.first],p.second});k.shrink_to_fit();x.pre.swap(k);}for(auto&x:Y.O){vector<pair<int,B>> k;for(auto&p:x.pre)if(nf[p.first]>=0)k.push_back({nf[p.first],p.second});k.shrink_to_fit();x.pre.swap(k);}
  Y.F.shrink_to_fit();Y.O.shrink_to_fit();swap(Z,Y);}
static void buildAT(int half,int cyMax){AT.assign(net,{});OPT.assign(net,{});for(int t=0;t<net;t++){AT[t].v.assign(D,{});for(auto&x:BOXES[t]){AT[t].v[0].push_back(x.second);AT[t].in.insert(pk(x.second));}}
  for(int rho=1;rho<=half;rho++){vector<int> first(net);
    #pragma omp parallel for schedule(dynamic,1)
    for(int t=0;t<net;t++){first[t]=OPT[t].size();unordered_map<u64,int,HH> ix;auto put=[&](const B&b)->Opt&{u64 k=pk(b);auto it=ix.find(k);if(it==ix.end()){ix[k]=OPT[t].size();OPT[t].push_back({b,{},{}});return OPT[t].back();}return OPT[t][it->second];};
      for(int s=0;s<net;s++){int Ra=rho-ty[s].r;if(Ra<0)continue;for(size_t ai=0;ai<AT[s].v[Ra].size();ai++)for(int m=1;m<=MM;m++){const B&a=AT[s].v[Ra][ai];if(!eok(t,s,m))continue;int W=giv(t,s,m)+a.w,e=W-ty[s].need;if(e<0||!par(s,W))continue;if(a.h+e*ty[s].dim>H4)break;Fl f=fle(t,s,m);if(!f.ok)continue;
            B b=a;b.h+=e*ty[s].dim;nodeB(b,s);af(b,f);b.w=giv(s,t,m);if(b.cy>cyMax||!okb(b,isab(t))||b.w>ty[t].need+(H4-b.h)/ty[t].dim)continue;put(b).br.push_back({(int)ai,(short)s,(short)m});}}
      if(cyMax&&!LA.empty())for(size_t i=0;i<LA[t].F.size();i++){const Fr&f=LA[t].F[i];if(f.s!=t||f.b.R!=rho||f.pre.empty())continue;B b=f.b;b.w+=f.wX;b.cy++;if(b.cy>cyMax||!okb(b,isab(t))||b.w>ty[t].need+(H4-b.h)/ty[t].dim)continue;put(b).lp.push_back(i);}
      for(size_t i=first[t];i<OPT[t].size();i++){const B o=OPT[t][i].b;for(int R=0;R+rho<D&&R+rho+ty[t].r<=D;R++)for(size_t q=0;q<AT[t].v[R].size();q++){B y=AT[t].v[R][q]+o;if(y.cy>cyMax||!okb(y,isab(t))||y.w>ty[t].need+(H4-y.h)/ty[t].dim)continue;if(AT[t].in.insert(pk(y)).second)AT[t].v[R+rho].push_back(y);}
        if((i&63)==0&&omp_get_wtime()-T0>TL)late=true;if(late)break;}}
    if(late)return;}}
// values through t^2 as functions of the flux of the parent node, for integer fluxes (copy 0) and half-odd fluxes (copy 1).  Exponents in units of 1/2; po: box that an SO(odd) node adds to its neighbour, h: half-odd copy allowed
struct V{i32 B,c0,c2,c1=0;};static const int MP=64;
static inline void add2(V&a,V b){if(b.B>=INF)return;if(a.B>=INF){a=b;return;}if(b.B<a.B)swap(a,b);int d=b.B-a.B;if(d&1){a.B=-100000;return;}if(d==0){a.c0=min(a.c0+b.c0,CM);a.c1=min(a.c1+b.c1,CM);a.c2=min(a.c2+b.c2,CM);}else if(d==2){a.c1=min(a.c1+b.c0,CM);a.c2=min(a.c2+b.c1,CM);}else if(d==4)a.c2=min(a.c2+b.c0,CM);}
static inline V mul2(const V&a,const V&b){return{a.B+b.B,cl((i64)a.c0*b.c0),cl((i64)a.c0*b.c2+(i64)a.c1*b.c1+(i64)a.c2*b.c0),cl((i64)a.c0*b.c1+(i64)a.c1*b.c0)};}
static inline const Pts& pt(int t,int c){return pts(0,ty[t].ev,0,c);}
static const vector<i16>& ED(int c,int a,int b,int m){static vector<vector<i16>> T((size_t)2*100*100*12);auto&v=T[(((size_t)c*100+a)*100+b)*12+m];if(v.empty()){const Pts&A=pt(a,c),&B=pt(b,c);const vector<i16>&M=edgeM(0,MK[m],0,c,ty[a].ev,ty[b].ev);v.resize((size_t)A.n*B.n);
    for(int i=0;i<A.n;i++)for(int j=0;j<B.n;j++)v[i*B.n+j]=2*M[i*B.n+j]+(ty[b].odd?m*A.F[i]:0)+(ty[a].odd?m*B.F[j]:0);}return v;}
static inline V node0(int t,int c,int x,int f){const Pts&A=pt(t,c);return{2*A.P[x].B+f*A.F[x],A.P[x].c0,A.P[x].c2};}
// ---- value classes: branches and attachments with equal values are handled together; a group is only expanded when it has the right t^2 coefficient ----
static void step(int c,int a,int b,int m,const V*in,V*out){const vector<i16>&E=ED(c,a,b,m);const int na=pt(a,c).n,nb=pt(b,c).n;for(int y=0;y<nb;y++){V r{INF,0,0};for(int x=0;x<na;x++){V z=in[x];z.B+=E[x*nb+y];add2(r,z);}out[y]=r;}}   // sum over the flux of a
// decision at t^2: z0, z1 values of the two copies
static set<pair<i64,i64>> T23;static i64 NP2=0;
static set<i64> T2S;static inline bool pass2(const V&z0,bool h,const V&z1){if(z0.B!=0||z0.c0!=1||z0.c1!=0||z0.c2>AMAX)return false;if(T2S.count(z0.c2))return true;if(!h||z1.B<4||(z1.B&1))return false;return T2S.count(z0.c2+(z1.B==4?z1.c0:0))>0;}
static u64 mix(u64 x){x+=0x9E3779B97F4A7C15ull;x=(x^(x>>30))*0xBF58476D1CE4E5B9ull;x=(x^(x>>27))*0x94D049BB133111EBull;return x^(x>>31);}
struct P8{i16 B,c0,c2,c1;};static inline V up(const P8&p){return{p.B,p.c0,p.c2,p.c1};}
static inline P8 dn(const V&v){if(v.B>=INF)return{9999,0,0,0};if(v.B<=-20000)return{-30000,0,0,0};auto c=[](i32 x){return(i16)min(x,30000);};return{(i16)v.B,c(v.c0),c(v.c2),c(v.c1)};}
template<class T> struct Chunk{static const size_t BS=1<<15;vector<unique_ptr<T[]>> b;size_t n=0;void push_back(const T&x){if(n==b.size()*BS)b.emplace_back(new T[BS]);b[n/BS][n%BS]=x;n++;}T&operator[](size_t i){return b[i/BS][i%BS];}size_t size()const{return n;}void clear(){b.clear();n=0;}};
// values of a fixed length, each stored once
struct Intern{int len=0,n=0;vector<unique_ptr<P8[]>> d;struct Sl{unsigned tag;int id;};vector<Sl> H;
  int put(const V*v){static vector<P8> b;b.resize(max(len,1));u64 h=0x243F6A8885A308D3ull;for(int i=0;i<len;i++){b[i]=dn(v[i]);u64 w;memcpy(&w,&b[i],8);h=mix(h^w)+i;}const unsigned tag=(unsigned)(h>>32)^(unsigned)h;
    if(H.empty())H.assign(1024,{0,-1});if((size_t)n*5>=H.size()*3){vector<Sl> G(H.size()*2,{0,-1});for(auto&s:H)if(s.id>=0){size_t i=s.tag&(G.size()-1);while(G[i].id>=0)i=(i+1)&(G.size()-1);G[i]=s;}H.swap(G);}
    size_t i=tag&(H.size()-1);while(H[i].id>=0){if(H[i].tag==tag&&!memcmp(at(H[i].id),b.data(),len*sizeof(P8)))return H[i].id;i=(i+1)&(H.size()-1);}
    if((n&4095)==0)d.emplace_back(new P8[(size_t)4096*max(len,1)]);H[i]={tag,n};memcpy(&d[n>>12][(size_t)(n&4095)*len],b.data(),len*sizeof(P8));return n++;}
  const P8*at(int id)const{return &d[id>>12][(size_t)(id&4095)*len];}};
struct Memo{struct Sl{u64 k;int v;};vector<Sl> H;size_t n=0;int*find(u64 k){if(H.empty())return nullptr;size_t i=mix(k)&(H.size()-1);while(H[i].v>=0){if(H[i].k==k)return&H[i].v;i=(i+1)&(H.size()-1);}return nullptr;}
  void put(u64 k,int v){if((n+1)*5>=H.size()*3){vector<Sl> G(max<size_t>(1024,H.size()*2),{0,-1});for(auto&s:H)if(s.v>=0){size_t i=mix(s.k)&(G.size()-1);while(G[i].v>=0)i=(i+1)&(G.size()-1);G[i]=s;}H.swap(G);}size_t i=mix(k)&(H.size()-1);while(H[i].v>=0)i=(i+1)&(H.size()-1);H[i]={k,v};n++;}};
static vector<Intern> PW,PN;                                  // PW[t]: branch or closed path as a function of the flux of its parent t;  PN[t]: node t with its attachment.  First copy 0, then copy 1
static i64 MS(i64 n,int k){__int128 r=1;for(int i=1;i<=k;i++)r=r*(n+i-1)/i;return(i64)r;}      // number of multisets of size k
struct OG{i64 n;int w,off,k;bool h;signed char po;};           // group of options of a node: k sources OSRC[off..]: (s, attachment group, multiplicity) or (-1, path, 0)
struct AS{int f,off,k;};struct AG{i64 n;int nv,off,k;bool h;signed char pr;};      // group of attachments: k sources ASRC[off..]: box f and picks (option group, number) PK[off..]
struct GP{i64 n;int m0,off,k;};                               // path: multiplicity of the first edge, nodes GN[off..]: (type, attachment group, multiplicity of the next edge)
static Chunk<OG> OGS;static Chunk<AG> AGS;static Chunk<GP> GPS;static Chunk<array<int,3>> OSRC,GN;static Chunk<AS> ASRC;static Chunk<pair<int,int>> PK;static vector<unordered_map<u64,vector<int>,HH>> AM;
static i64 picksN(const pair<int,int>*p,int np){i64 n=1;for(int i=0;i<np;i++)n*=MS(OGS[p[i].first].n,p[i].second);return n;}
static i64 asN(const AS&s){i64 n=1;for(int i=0;i<s.k;i++){auto&p=PK[s.off+i];n*=MS(OGS[p.first].n,p.second);}return n;}
static i64 osN(const array<int,3>&s){return s[0]>=0?AGS[s[1]].n:GPS[s[1]].n;}
static int newpath(int m0,const vector<array<int,3>>&nd,i64 n){GP g;g.n=n;g.m0=m0;g.off=GN.size();g.k=nd.size();for(int i=(int)nd.size()-1;i>=0;i--)GN.push_back(nd[i]);GPS.push_back(g);return GPS.size()-1;}
static vector<vector<vector<int>>> OL;static vector<vector<char>> OD;static vector<vector<vector<i32>>> OMN;static vector<vector<vector<i64>>> OCN;   // OMN: smallest exponent of the class at every flux; OCN: numbers of members, summed
struct CT{unordered_map<u64,int,HH> id;vector<B> b;vector<vector<pair<int,int>>> suc;vector<char> done;};static vector<CT> CL;   // attachment classes of a node type; suc: options i that can be taken away, with the class that is left, i decreasing
static const vector<pair<int,int>>& succ(int t,int c){CT&C=CL[t];if(C.done[c])return C.suc[c];C.done[c]=1;const B r=C.b[c];vector<pair<int,int>> S;for(int i=(int)OPT[t].size()-1;i>=0;i--){const B&o=OPT[t][i].b;if(o.R>r.R)continue;const B y=r-o;if(!nonneg(y))continue;auto it=C.id.find(pk(y));if(it!=C.id.end())S.push_back({i,it->second});}S.shrink_to_fit();C.suc[c].swap(S);return C.suc[c];}
static const vector<int>& grpO(int t,int i);static vector<char> T2F;static size_t GMAX=60000000,GNUM=0;
static const vector<int>& grpA(int t,const B&k){const u64 kk=pk(k);{auto it=AM[t].find(kk);if(it!=AM[t].end())return it->second;}
  const int n0=pt(t,0).n,n1=pt(t,1).n,nn=n0+n1;vector<int> R;unordered_map<u64,int,HH> ix;vector<pair<int,int>> pick,TP_;vector<AG> G;vector<array<int,4>> TS;vector<vector<V>> S(1,vector<V>(nn,V{0,1,0}));vector<V> v(nn);
  function<void(int,int,int,int,bool,int)> rec=[&](int rc,int d,int mi,int mg,bool h,int po){if(late)return;const B r=CL[t].b[rc];
    if(r.R==0){const u64 q=pk(r);for(auto&x:BOXES[t])if(pk(x.second)==q){const int f=x.first+ty[t].xb;for(int y=0;y<n0;y++)v[y]=mul2(node0(t,0,y,f),S[d][y]);for(int y=0;y<n1;y++)v[n0+y]=mul2(node0(t,1,y,f),S[d][n0+y]);
        const int nv=PN[t].put(v.data()),pr=(po+f)&1;const i64 n=picksN(pick.data(),pick.size());const u64 key=(u64)nv*4+h*2+pr;auto it=ix.find(key);int id;
        if(it==ix.end()){id=G.size();AG g;g.n=0;g.nv=nv;g.h=h;g.pr=pr;g.off=g.k=0;G.push_back(g);ix[key]=id;}else id=it->second;
        G[id].n+=n;G[id].k++;TS.push_back({id,x.first,(int)TP_.size(),(int)pick.size()});TP_.insert(TP_.end(),pick.begin(),pick.end());if(++GNUM>GMAX||((GNUM&4095)==0&&over()))late=true;}
      return;}
    const vector<pair<int,int>>&SU=succ(t,rc);for(auto se=lower_bound(SU.begin(),SU.end(),mi,[](const pair<int,int>&a,int v){return a.first>v;});se!=SU.end();++se){const int i=se->first,y=se->second;const vector<int>&L=grpO(t,i);if((int)S.size()<=d+1)S.push_back(vector<V>(nn));
      for(int g=i==mi?min(mg,(int)L.size()-1):(int)L.size()-1;g>=0;g--){const int og=L[g];const bool gh=OGS[og].h;const int gp=OGS[og].po;const P8*w=PW[t].at(OGS[og].w);for(int x=0;x<nn;x++)S[d+1][x]=mul2(S[d][x],up(w[x]));
        const bool same=!pick.empty()&&pick.back().first==og;if(same)pick.back().second++;else pick.push_back({og,1});rec(y,d+1,i,g,h&&gh,po+gp);if(same)pick.back().second--;else pick.pop_back();}}};
  rec(CL[t].id.at(kk),0,(int)OPT[t].size()-1,1<<30,true,0);
  stable_sort(TS.begin(),TS.end(),[](const array<int,4>&a,const array<int,4>&b){return a[0]<b[0];});size_t j=0;for(size_t i=0;i<G.size();i++){G[i].off=ASRC.size();for(;j<TS.size()&&TS[j][0]==(int)i;j++){ASRC.push_back({TS[j][1],(int)PK.size(),TS[j][3]});for(int q=0;q<TS[j][3];q++)PK.push_back(TP_[TS[j][2]+q]);}R.push_back(AGS.size());AGS.push_back(G[i]);}
  return AM[t][kk]=R;}
static Memo SM;
static int stepM(int t,int s,int m,int nv){const u64 k=(u64)nv<<24|(u64)t<<16|(u64)s<<8|(u64)m;if(const int*q=SM.find(k))return *q;V in[2*MP],r[2*MP];const int s0=pt(s,0).n,s1=pt(s,1).n,t0=pt(t,0).n;const P8*p=PN[s].at(nv);for(int x=0;x<s0+s1;x++)in[x]=up(p[x]);
  step(0,s,t,m,in,r);step(1,s,t,m,in+s0,r+t0);const int w=PW[t].put(r);SM.put(k,w);return w;}
// all paths from a node of type tX to a node of type tY that end in the frontier state fid.  Nodes are added from the end; W: value of the part so far as a matrix (flux of its first node) x (flux of Y).  loop: only the diagonal of the result is needed
struct PV{int m0;vector<V> M[2];bool h;int pX,pY;i64 n;};typedef function<void(const PV&,const vector<array<int,3>>&)> PCB;
static void mprod(int c,int a,int z,int m,int nY,const vector<V>*W,vector<V>&O){const vector<i16>&E=ED(c,a,z,m);const int na=pt(a,c).n,nz=pt(z,c).n;O.assign((size_t)na*nY,V{INF,0,0});
  if(!W){for(size_t i=0;i<O.size();i++)O[i]={E[i],1,0};return;}for(int v=0;v<na;v++)for(int k=0;k<nz;k++){const int e=E[v*nz+k];const V*w=&(*W)[(size_t)k*nY];V*o=&O[(size_t)v*nY];for(int y=0;y<nY;y++){V x=w[y];x.B+=e;add2(o[y],x);}}}
static void walkG(const Arcs&Z,int fid,int tX,int tY,bool loop,vector<array<int,3>>&nd,const vector<V>*W,bool h,int pc,int pY,i64 n,const PCB&cb){if(late||over())return;const Fr&f=Z.F[fid];const int z=f.s;const bool st=nd.empty();
  if(f.dir&&!(loop&&nd.size()<2)){PV R;R.m0=f.dir;R.h=h&&(st||((pc+(ty[tX].odd?f.dir:0))&1)==0);R.pX=ty[z].odd?(f.dir&1):0;R.pY=st?(ty[tX].odd?(f.dir&1):0):pY;R.n=n;for(int c=0;c<2;c++)mprod(c,tX,z,f.dir,pt(tY,c).n,st?nullptr:&W[c],R.M[c]);cb(R,nd);}
  for(auto&p:f.pre){const Op&o=Z.O[p.first];const int s=o.s,m=p.second;vector<V> W1[2],W2[2];for(int c=0;c<2;c++)mprod(c,s,z,m,pt(tY,c).n,st?nullptr:&W[c],W1[c]);const int pY2=st?(ty[s].odd?(m&1):0):pY;const bool h1=h&&(st||((pc+(ty[s].odd?m:0))&1)==0);
    for(auto&q:o.pre){const vector<int>&A=grpA(s,q.second);for(int a:A){const int n0=pt(s,0).n;const bool gh=AGS[a].h;const int gp=AGS[a].pr;const i64 gn=AGS[a].n;for(int c=0;c<2;c++){const int ns=pt(s,c).n,nY=pt(tY,c).n;const P8*N=PN[s].at(AGS[a].nv)+(c?n0:0);W2[c].resize(W1[c].size());for(int v=0;v<ns;v++){const V u=up(N[v]);for(int y=0;y<nY;y++)W2[c][(size_t)v*nY+y]=mul2(u,W1[c][(size_t)v*nY+y]);}}
        nd.push_back({s,a,m});walkG(Z,q.first,tX,tY,loop,nd,W2,h1&&gh,gp+(ty[z].odd?m:0),pY2,n*gn,cb);nd.pop_back();}}}}
static const vector<int>& grpO(int t,int i){vector<int>&L=OL[t][i];if(OD[t][i])return L;OD[t][i]=1;const int n0=pt(t,0).n,n1=pt(t,1).n;unordered_map<u64,int,HH> ix;vector<int> R;vector<OG> Q;vector<pair<int,array<int,3>>> TS;
  auto add=[&](int w,bool h,int po,i64 n,const array<int,3>&s){const u64 key=(u64)w*4+h*2+po;auto it=ix.find(key);int id;if(it==ix.end()){id=Q.size();OG g;g.n=0;g.w=w;g.h=h;g.po=po;g.off=g.k=0;Q.push_back(g);ix[key]=id;}else id=it->second;Q[id].n+=n;Q[id].k++;TS.push_back({id,s});if(++GNUM>GMAX)late=true;};
  const int rb=OPT[t][i].b.R;for(const Mem&m:OPT[t][i].br){const vector<int>&A=grpA(m.s,AT[m.s].v[rb-ty[m.s].r][m.ai]);for(int a:A){const int pr=AGS[a].pr+(ty[t].odd?m.m:0);const bool h=AGS[a].h&&!(pr&1);const i64 n=AGS[a].n;add(stepM(t,m.s,m.m,AGS[a].nv),h,ty[m.s].odd?(m.m&1):0,n,{m.s,a,m.m});}}
  for(int l:OPT[t][i].lp){vector<array<int,3>> nd;walkG(LA[t],l,t,t,true,nd,nullptr,true,0,0,1,[&](const PV&P,const vector<array<int,3>>&nd){V r[2*MP];for(int x=0;x<n0;x++)r[x]=P.M[0][(size_t)x*n0+x];for(int x=0;x<n1;x++)r[n0+x]=P.M[1][(size_t)x*n1+x];
      const int gp=newpath(P.m0,nd,P.n);add(PW[t].put(r),P.h,(P.pX+P.pY)&1,P.n,{-1,gp,0});});}
  stable_sort(TS.begin(),TS.end(),[](const pair<int,array<int,3>>&a,const pair<int,array<int,3>>&b){return a.first<b.first;});{size_t j=0;for(size_t i=0;i<Q.size();i++){Q[i].off=OSRC.size();for(;j<TS.size()&&TS[j].first==(int)i;j++)OSRC.push_back(TS[j].second);R.push_back(OGS.size());OGS.push_back(Q[i]);}}
  sort(R.begin(),R.end(),[&](int a,int b){return PW[t].at(OGS[a].w)[0].c2<PW[t].at(OGS[b].w)[0].c2;});vector<i32> mn(n0,INF);vector<i64> cn;i64 s=0;for(int g:R){const P8*w=PW[t].at(OGS[g].w);for(int x=0;x<n0;x++)mn[x]=min(mn[x],(i32)w[x].B);cn.push_back(s);s+=OGS[g].n;}cn.push_back(s);
  OMN[t][i]=mn;OCN[t][i]=cn;L=R;return L;}
static i64 NEV=0;
// sums over the flux of the root for the groups of the last pick
static void streamG(int t,const B&k,i64&cnt,const function<void(int,const vector<pair<int,int>>&)>&cb){const int n0=pt(t,0).n,n1=pt(t,1).n,nn=n0+n1;vector<pair<int,int>> pick;vector<vector<V>> S(1,vector<V>(nn,V{0,1,0}));vector<V> A0(n0),A1(n1);
  auto dec=[&](const V*a0,const vector<int>&rel,const P8*w,bool h,const V*a1)->bool{NEV++;i64 e0=0,e2=0,e4=0;for(int x:rel){const V z=w?mul2(a0[x],up(w[x])):a0[x];if(z.B>4)continue;if(z.B<0||(z.B&1))return false;if(z.B==0){e0+=z.c0;e2+=z.c1;e4+=z.c2;}else if(z.B==2){e2+=z.c0;e4+=z.c1;}else e4+=z.c0;}
    if(e0!=1||e2||e4>AMAX)return false;if(T2F[e4])return true;if(!h||!n1)return false;i64 f4=0;for(int x=0;x<n1;x++){const V z=w?mul2(a1[x],up(w[n0+x])):a1[x];if(z.B<4)return false;if(z.B==4)f4+=z.c0;}return e4+f4<=AMAX&&T2F[e4+f4];};
  function<void(int,int,int,int,bool,int,i64,i64,bool)> rec=[&](int rc,int d,int mi,int mg,bool h,int po,i64 wo,i64 wl,bool dead){if(late)return;const B r=CL[t].b[rc];
    if(r.R==0){if(d)return;vector<int> all(n0);iota(all.begin(),all.end(),0);for(auto&x:BOXES[t])if(pk(x.second)==pk(r)){cnt++;const int f=x.first+ty[t].xb;for(int y=0;y<n0;y++)A0[y]=node0(t,0,y,f);for(int y=0;y<n1;y++)A1[y]=node0(t,1,y,f);if(dec(A0.data(),all,nullptr,!(f&1),A1.data()))cb(x.first,pick);}return;}
    const vector<pair<int,int>>&SU=succ(t,rc);for(auto se=lower_bound(SU.begin(),SU.end(),mi,[](const pair<int,int>&a,int v){return a.first>v;});se!=SU.end();++se){const int i=se->first,yc=se->second;const B y=CL[t].b[yc];const vector<int>&L=grpO(t,i);if(late)return;if(L.empty())continue;const bool sm=d&&i==mi;const int top=sm?mg:(int)L.size()-1;
      if(y.R==0){const u64 q=pk(y);for(auto&bx:BOXES[t])if(pk(bx.second)==q){cnt+=sm?wo*wl*OCN[t][i][top]+wo*MS(OGS[L[top]].n,pick.back().second+1):wo*wl*OCN[t][i][top+1];if(dead)continue;const int f=bx.first+ty[t].xb;
          vector<int> rel;for(int x=0;x<n0;x++){A0[x]=mul2(node0(t,0,x,f),S[d][x]);if(A0[x].B+OMN[t][i][x]<=4)rel.push_back(x);}bool have1=false;const bool hr=h&&n1;const V z=A0[0];
          for(int g=0;g<=top;g++){const OG&G=OGS[L[g]];const P8*w=PW[t].at(G.w);if(z.c2+w[0].c2>AMAX)break;const bool hh=hr&&G.h&&((po+G.po+f)&1)==0;if(hh&&!have1){have1=true;for(int x=0;x<n1;x++)A1[x]=mul2(node0(t,1,x,f),S[d][n0+x]);}
            if(!dec(A0.data(),rel,w,hh,A1.data()))continue;const bool same=!pick.empty()&&pick.back().first==L[g];if(same)pick.back().second++;else pick.push_back({L[g],1});cb(bx.first,pick);if(same)pick.back().second--;else pick.pop_back();}
          if(over())return;}
        continue;}
      if((int)S.size()<=d+1)S.push_back(vector<V>(nn));
      for(int g=top;g>=0;g--){const int og=L[g];const bool gh=OGS[og].h;const int gp=OGS[og].po;const i64 gn=OGS[og].n;bool dd=dead;if(!dd){const P8*w=PW[t].at(OGS[og].w);for(int x=0;x<nn;x++)S[d+1][x]=mul2(S[d][x],up(w[x]));dd=S[d+1][0].c2>AMAX;}
        const bool same=!pick.empty()&&pick.back().first==og;if(same)pick.back().second++;else pick.push_back({og,1});rec(yc,d+1,i,g,h&&gh,po+gp,same?wo:wo*wl,same?MS(gn,pick.back().second):gn,dd);if(same)pick.back().second--;else pick.pop_back();if(late)return;}}};
  rec(CL[t].id.at(pk(k)),0,(int)OPT[t].size()-1,1<<30,true,0,1,1,false);}
struct QB{Quiver q;int t[MXN];bool ok=true;QB(){q.n=0;q.ne=0;}int node(int x,int f){if(q.n>=MXN){ok=false;return 0;}int i=q.n++;t[i]=x;q.t[i]=ty[x].ev;q.f[i]=f+ty[x].xb;q.col[i]=0;return i;}
  void edge(int a,int b,int m){if(q.ne>=MXE){ok=false;return;}q.e[q.ne++]={a,b,MK[m]};if(ty[t[b]].odd)q.f[a]+=m;if(ty[t[a]].odd)q.f[b]+=m;}
  // members of a group by number
  void opt(int me,int og,i64 k){const OG&g=OGS[og];int j=0;for(;;j++){const i64 n=osN(OSRC[g.off+j]);if(k<n)break;k-=n;}const auto s=OSRC[g.off+j];if(s[0]>=0){const int y=node(s[0],0);edge(me,y,s[2]);att(y,s[1],k);}else path(me,me,GPS[s[1]],k);}
  void att(int me,int ag,i64 k){const AG&a=AGS[ag];int j=0;for(;;j++){const i64 n=asN(ASRC[a.off+j]);if(k<n)break;k-=n;}const AS s=ASRC[a.off+j];q.f[me]+=s.f;vector<pair<int,int>> p;for(int i=0;i<s.k;i++)p.push_back(PK[s.off+i]);picks(me,p.data(),s.k,k);}
  void picks(int me,const pair<int,int>*p,int np,i64 k){for(int i=0;i<np&&ok;i++){const i64 m=MS(OGS[p[i].first].n,p[i].second);multi(me,p[i].first,p[i].second,k%m);k/=m;}}
  void multi(int me,int og,int c,i64 r){while(c>0&&ok){i64 lo=0,hi=OGS[og].n-1;while(lo<hi){const i64 md=(lo+hi+1)/2;if(MS(md,c)<=r)lo=md;else hi=md-1;}opt(me,og,lo);r-=MS(lo,c);c--;}}
  void path(int x,int y,const GP&g,i64 k){int p=x,m=g.m0;for(int i=0;i<g.k;i++){const array<int,3> v=GN[g.off+i];const i64 n=AGS[v[1]].n;const int me=node(v[0],0);edge(p,me,m);att(me,v[1],k%n);k/=n;p=me;m=v[2];if(!ok)return;}edge(p,y,m);}};
static u64 canon(const Quiver&q){u64 c[MXN],d[MXN];for(int i=0;i<q.n;i++)c[i]=mix(q.t[i]*1000+q.f[i]);for(int r=0;r<14;r++){for(int i=0;i<q.n;i++)d[i]=mix(c[i]*3+1);for(int i=0;i<q.ne;i++){d[q.e[i].a]+=mix(c[q.e[i].b]*5+q.e[i].k+7);d[q.e[i].b]+=mix(c[q.e[i].a]*5+q.e[i].k+7);}for(int i=0;i<q.n;i++)c[i]=mix(d[i]);}u64 s=0;for(int i=0;i<q.n;i++)s+=mix(c[i]);return mix(s+q.n+100*q.ne);}
static vector<u64> SEEN;static double TP=0;static vector<Quiver> BQ;static vector<string> OUT;static Stat ST;static i64 NG=0,NU=0;
static string LIVE;static void flush(){vector<Quiver> Q;Q.swap(BQ);i64 a=0,b=0,c=0,d=0;const size_t o0=OUT.size();
  #pragma omp parallel reduction(+:a,b,c,d)
  {Stat st;vector<string> loc;
    #pragma omp for schedule(dynamic,64)
    for(size_t i=0;i<Q.size();i++)if(!late){test(Q[i],st,loc);if((i&63)==0&&omp_get_wtime()-T0>TL)late=true;}
    a+=st.ev;b+=st.good;c+=st.p2;d+=st.p4;
    #pragma omp critical(o)
    for(auto&s:loc)OUT.push_back(s);}
  ST.ev+=a;ST.good+=b;ST.p2+=c;ST.p4+=d;if(OUT.size()>o0){ofstream f(LIVE,ios::app);for(size_t i=o0;i<OUT.size();i++)f<<OUT[i]<<"\n";}}   // the candidates found so far are kept in a file

static i64 NBIG=0;static void push(const QB&Q){NG++;if(CNN&&Q.ok&&Q.q.n>=CNN)NCN++;if(!Q.ok){NBIG++;return;}bool pure=true;for(int i=0;i<Q.q.n;i++)if(ty[Q.t[i]].K!='u'||Q.q.f[i])pure=false;if(pure)return;if(SEEN.empty())SEEN.assign(1ull<<24,0);u64 hv=canon(Q.q);if(!hv)hv=1;u64&hs=SEEN[(hv*0x9E3779B97F4A7C15ull)>>40];if(hs==hv)return;hs=hv;NU++;BQ.push_back(Q.q);if(BQ.size()>=20000){flush();if(omp_get_wtime()-TP>30){TP=omp_get_wtime();printf("  %lld quivers built, %lld tested, %lld good, %lld agree through t^4, %.0fs\n",(long long)NG,(long long)NU,(long long)ST.good,(long long)ST.p4,TP-T0);fflush(stdout);}}}
// kids=n pr=j: the tables are built once; then child processes that share them do the tasks, n parts for the trees and n parts for every smallest node on a cycle, at most j at the same time
static int KIDN=0,KJ=1,NKID=0,KFAIL=0,KMIN=2500;static map<pid_t,int> KIDS;static string OUTN;static i64 cnt[4]={0,0,0,0};static double TLOC=0;
static long availMB(){FILE*f=fopen("/proc/meminfo","r");char b[200];long v=1<<30;while(f&&fgets(b,200,f))if(sscanf(b,"MemAvailable: %ld",&v)==1){v/=1024;break;}if(f)fclose(f);return v;}
static void waitone(){int st;const pid_t p=wait(&st);if(p<=0)return;const int id=KIDS[p];KIDS.erase(p);const string b=OUTN+".k"+to_string(id);ifstream f(b+".res");long long c0,c1,c2,c3,nu,g,p2,p4,nb;int lt;size_t no;
  if(st||!(f>>c0>>c1>>c2>>c3>>nu>>g>>p2>>p4>>nb>>lt>>no)||lt){printf("  child %d FAILED status %d\n",id,st);KFAIL++;fflush(stdout);return;}
  cnt[0]+=c0;cnt[1]+=c1;cnt[2]+=c2;cnt[3]+=c3;NU+=nu;ST.good+=g;ST.p2+=p2;ST.p4+=p4;NBIG+=nb;string l;getline(f,l);while(no--&&getline(f,l))OUT.push_back(l);f.close();remove((b+".res").c_str());remove((b+".log").c_str());remove((b+".live").c_str());}
static bool spawn(){while((int)KIDS.size()>=KJ||(!KIDS.empty()&&availMB()<KMIN)){if((int)KIDS.size()>=KJ)waitone();else{int st=0;siginfo_t si;si.si_pid=0;if(waitid(P_ALL,0,&si,WEXITED|WNOHANG|WNOWAIT)==0&&si.si_pid)waitone();else usleep(300000);(void)st;}}
  fflush(stdout);const int id=NKID++;const pid_t p=fork();if(p<0){puts("fork failed");exit(1);}if(p){KIDS[p]=id;return false;}
  omp_set_num_threads(1);LIVE=OUTN+".k"+to_string(id)+".live";if(!freopen((OUTN+".k"+to_string(id)+".log").c_str(),"w",stdout))_exit(4);NKID=id;KIDS.clear();for(auto&x:cnt)x=0;NU=0;ST=Stat();NBIG=0;OUT.clear();BQ.clear();return true;}
static void endkid(){flush();ofstream f(OUTN+".k"+to_string(NKID)+".res");f<<cnt[0]<<' '<<cnt[1]<<' '<<cnt[2]<<' '<<cnt[3]<<' '<<NU<<' '<<ST.good<<' '<<ST.p2<<' '<<ST.p4<<' '<<NBIG<<' '<<(late?1:0)<<' '<<OUT.size()<<"\n";for(auto&x:OUT)f<<x<<"\n";f.close();fflush(stdout);_exit(0);}
int main(int argc,char**argv){D=atoi(argv[1]);H4=4*atoi(argv[2]);OUTN=argv[4];LIVE=string(argv[4])+".live";remove(LIVE.c_str());T0=omp_get_wtime();string kinds="dcbu";
  for(int i=5;i<argc;i++){string o=argv[i];auto v=[&](const char*k,int&x){string s=k;if(o.compare(0,s.size(),s)==0)x=atoi(o.c_str()+s.size());};v("rm=",RMX);v("ab=",NAB);v("abx=",ABX);v("xs=",XSM);v("cnn=",CNN);v("um=",UMX);v("t1=",T1);v("a1=",A1);v("bg=",BG);v("su=",SUN);v("cnt=",CNT);int gm=0;v("gm=",gm);if(gm)GMAX=(size_t)gm*1000000;v("mm=",MM);v("cy=",CY);v("part=",PART);v("np=",NPT);v("qp=",QP);v("nq=",NQ);v("only=",ONLY);v("kids=",KIDN);v("pr=",KJ);v("mmin=",KMIN);int tl=0;v("tl=",tl);if(tl)TL=tl;if(o.substr(0,2)=="t=")kinds=o.substr(2);}
  if(SUN)H4+=2*(SUN-2);                                     // an SU(N) node contributes (N(e+f)-N+2)/2 to h
  {ifstream f(argv[3]);string line;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);T3 t;i64 one;s>>t.name>>one>>t.t2>>t.t3>>t.t4;TT.push_back(t);AMAX=max(AMAX,t.t2);T23.insert({t.t2,t.t3});T2S.insert(t.t2);}}
  for(int n=0;n<=5;n++)initsub(n);
  auto addT=[&](char T,int r){char b=bs(T);int need=b=='d'?4*r-2:b=='c'?4*r+2:2*r;TI[{T,r}]=TY.size();TY.push_back({T,r,need,string(1,T)+to_string(r)});};
  for(char T:string("dcueahEA"))for(int r=1;r<=RMX;r++)addT(T,r);if(SUN)addT('s',SUN);nt=TY.size();
  for(int L=0;L<2;L++){PT[L].resize(nt*4);PR[L]=vector<atomic<int>>(nt*4);for(auto&x:PR[L])x=0;EM[L]=vector<atomic<vector<i16>*>>((size_t)4*NK*nt*nt);for(auto&x:EM[L])x=nullptr;}
  if(SUN)ty.push_back({'s',SUN-1,2*SUN,2*SUN-1,TI[{'s',SUN}],SUN,'s'});
  // node types: name, group (c Sp, o SO, u U), loops: hypermultiplets in the traceless antisymmetric (e E: Sp) or in the adjoint representation (a A: U, h: SO(2r), k K: Sp, l: SO(2r+1)); one loop gives su(2), two give sp(2)=so(5)
  for(char T:kinds)for(int r=1;r<=RMX;r++){int R2=2*r,nl=strchr("eahkl",T)?1:strchr("EAK",T)?2:0;if(r==1&&strchr("deEaAh",T))continue;bool U=strchr("uaA",T)!=nullptr;if(U&&r>UMX)continue;if(nl==2&&BG!=5)continue;if(nl==1&&!A1)continue;
    ET x;x.T=T;x.r=r;x.N=r;x.K=U?'u':strchr("dbhl",T)?'o':'c';x.odd=T=='b'||T=='l';x.dim=R2+x.odd;x.la=nl==1;x.lb=nl==2;int G=U?r*r:x.K=='o'&&!x.odd?r*(R2-1):r*(R2+1),L=nl*(strchr("eE",T)?r*(R2-1)-1:U?r*r-1:G);
    // 2 Delta of the flux (1,0,..,0) without matter from edges and boxes
    int v=U?-2*(r-1)+nl*2*(r-1):x.K=='o'?-4*(r-1)-(x.odd?2:0)+nl*(4*(r-1)+(x.odd?2:0)):-4*(r-1)-4+nl*(4*(r-1)+(strchr("kK",T)?4:0));x.need=2-v;if(x.need<0)x.need=0;x.off=4*(L-G)+x.dim*x.need;
    char ev=nl==0?(T=='b'?'c':T):U?(nl==1?'a':'A'):T=='h'?'h':r==1?'c':(nl==1?'e':'E');x.xb=T=='b'?2:nl*(strchr("kK",T)?4:0)+(T=='l'?4:0);x.ev=TI[{ev,r}];ty.push_back(x);}net=ty.size();
  BOXES.resize(net);for(int t=0;t<net;t++)for(int f=0;f*ty[t].dim<=H4;f++){if(so_(t)&&(f&1))continue;Fl z=flb(t,f);if(!z.ok)continue;B b;b.w=f;b.h=f*ty[t].dim;af(b,z);if(okb(b,isab(t)))BOXES[t].push_back({f,b});}
  const int half=D/2;for(int c=0;c<=(ONLY==1?0:CY)&&!late;c++){if(c){vector<Arcs> L(net);
      #pragma omp parallel for schedule(dynamic,1)
      for(int t=0;t<net;t++){arcs(t,half,false,c-1,L[t]);prune(L[t],t);}
      if(late)break;LA.swap(L);}
    buildAT(half,c);size_t na=0,no=0;for(int t=0;t<net;t++){na+=AT[t].in.size();no+=OPT[t].size();}printf("up to %d loops: classes of attachments %zu, of branches %zu, %.1fs\n",c,na,no,omp_get_wtime()-T0);fflush(stdout);}
  AM.assign(net,{});OL.resize(net);OD.resize(net);OMN.resize(net);OCN.resize(net);PW.resize(net);PN.resize(net);for(int t=0;t<net;t++){OL[t].resize(OPT[t].size());OMN[t].resize(OPT[t].size());OCN[t].resize(OPT[t].size());OD[t].assign(OPT[t].size(),0);PW[t].len=PN[t].len=pt(t,0).n+pt(t,1).n;if(pt(t,0).n>MP||pt(t,1).n>MP){printf("too many points\n");return 1;}}
  CL.resize(net);for(int t=0;t<net;t++){CT&C=CL[t];for(auto&v:AT[t].v)for(const B&b:v)if(C.id.emplace(pk(b),(int)C.b.size()).second)C.b.push_back(b);C.suc.resize(C.b.size());C.done.assign(C.b.size(),0);}
  if(net>=100){printf("too many node types\n");return 1;}
  T2F.assign(AMAX+1,0);for(i64 x:T2S)T2F[x]=1;
  auto fin=[&](const B&b){return b.R==D&&b.h==H4&&b.t1==T1&&b.a1==A1&&b.bg==(BG?1:0)&&b.ns==(SUN?1:0)&&b.cy<=CY&&b.ab<=NAB&&(!ABX||b.ab==NAB)&&(XSM<0||b.xs<=XSM);};
  auto stat=[&](){{long a=0,b=0;FILE*f=fopen("/proc/self/statm","r");if(f){if(fscanf(f,"%ld %ld",&a,&b)!=2)b=0;fclose(f);}printf("  memory %.2f GB\n",b*4096/1e9);}size_t mw=0,mn=0;for(int t=0;t<net;t++){mw+=PW[t].n;mn+=PN[t].n;}printf("  groups: %zu of branches, %zu of attachments, %zu paths, %zu sources; %zu and %zu different values; %lld evaluated\n",OGS.size(),AGS.size(),GPS.size(),GNUM,mw,mn,(long long)NEV);};
  i64 task=0;bool kid=false;if(KIDN&&ONLY!=1)for(int m=0;m<KIDN;m++)if(spawn()){kid=true;PART=m;NPT=KIDN;break;}
  for(int t=0;t<net&&!late&&ONLY!=1&&(!KIDN||kid);t++){int R=D-ty[t].r;if(R<0)continue;for(const B&a:AT[t].v[R]){int e=a.w-ty[t].need;if(e<0||!par(t,a.w))continue;B b=a;nodeB(b,t);b.h+=e*ty[t].dim;if(!fin(b))continue;if(task++%NPT!=PART)continue;i64 c=0;
      streamG(t,a,c,[&](int bf,const vector<pair<int,int>>&ch){i64 M=1;for(auto&p:ch)M*=MS(OGS[p.first].n,p.second);NP2+=M;for(i64 k=0;k<M&&!late;k++){QB Q;int r=Q.node(t,bf);Q.picks(r,ch.data(),ch.size(),k);push(Q);if((k&255)==0)over();}});
      cnt[(int)a.cy]+=c;if(omp_get_wtime()-TP>30){TP=omp_get_wtime();printf("  %lld trees, %lld with a loop in a branch, %lld with the right t^2, %.0fs\n",(long long)cnt[0],(long long)cnt[1],(long long)NP2,TP-T0);stat();fflush(stdout);}if(over())break;}}
  if(kid)endkid();
  printf("%srooted at a node: %lld + %lld + %lld, different %lld, %.1fs\n",late?"NOT FINISHED ":"",(long long)cnt[0],(long long)cnt[1],(long long)cnt[2],(long long)NU,omp_get_wtime()-T0);stat();fflush(stdout);
  // rooted at a cycle: X of the smallest type on the cycle, both arcs from X to Y have at most half of the remaining rank
  struct PG{vector<P8> M[2];bool h,direct;int pX,pY;i64 n=0;vector<int> src;};
  double TA=0,TB=0,TW=0;if(CY&&ONLY!=2)for(int tX=0;tX<net&&!late;tX++){if(ty[tX].r>D-2)continue;const double ta0=omp_get_wtime();Arcs Z;arcs(tX,(D-ty[tX].r)/2,true,CY-1,Z);if(late)break;TA+=omp_get_wtime()-ta0;vector<vector<int>> LY(net);for(size_t i=0;i<Z.F.size();i++)LY[Z.F[i].s].push_back(i);
    struct En{int S;B a,b;};auto ends=[&](int t){vector<En> E;for(int R=0;R+ty[t].r<D;R++)for(const B&a:AT[t].v[R]){if(a.cy>CY-1)continue;B b=a;nodeB(b,t);b.w=0;for(int W=max(ty[t].need,a.w+2);a.h+(W-ty[t].need)*ty[t].dim<=H4;W++){if(!par(t,W))continue;B c=b;c.h+=(W-ty[t].need)*ty[t].dim;if(okb(c,2))E.push_back({W-a.w,a,c});}}return E;};
    // ends with the same free matter S and the same budget are taken together
    struct Un{int S;B b;vector<B> a;vector<int> A;vector<i32> mn;i64 n=0;bool done=false;};auto uni=[&](const vector<En>&E){vector<Un> U;unordered_map<u64,int,HH> ix;for(auto&e:E){const u64 k=pk(e.b)|(u64)e.S<<43;auto it=ix.find(k);int id;if(it==ix.end()){id=U.size();ix[k]=id;Un u;u.S=e.S;u.b=e.b;U.push_back(u);}else id=it->second;U[id].a.push_back(e.a);}return U;};
    auto fill=[&](int t,Un&u){if(u.done)return;u.done=true;const int n0=pt(t,0).n;u.mn.assign(n0,INF);for(auto&a:u.a){const vector<int>&A=grpA(t,a);u.A.insert(u.A.end(),A.begin(),A.end());}for(int a:u.A){const P8*p=PN[t].at(AGS[a].nv);u.n+=AGS[a].n;for(int x=0;x<n0;x++)u.mn[x]=min(u.mn[x],(i32)p[x].B);}sort(u.A.begin(),u.A.end(),[&](int a,int b){return PN[t].at(AGS[a].nv)[0].c2<PN[t].at(AGS[b].nv)[0].c2;});};
    vector<Un> EX=uni(ends(tX));
    if(KIDN){size_t ny=0;for(int tY=tX;tY<net;tY++)ny+=!LY[tY].empty();const int K=min((size_t)KIDN,ny);for(int m=0;m<K;m++)if(spawn()){kid=true;PART=m;NPT=K;task=0;break;}if(!kid)continue;}
    for(int tY=tX;tY<net&&!late;tY++){auto&L=LY[tY];if(L.empty())continue;if(task++%NPT!=PART)continue;vector<Un> EY=uni(ends(tY));
      B tot;tot.R=D;tot.h=H4;tot.t1=T1;tot.a1=A1;tot.bg=BG?1:0;tot.ns=SUN?1:0;const int x0=pt(tX,0).n,x1=pt(tX,1).n,y0=pt(tY,0).n,y1=pt(tY,1).n;
      unordered_map<int,vector<PG>> CP;auto getP=[&](int p)->const vector<PG>&{auto it=CP.find(p);if(it!=CP.end())return it->second;vector<PG> R;unordered_map<u64,int,HH> ix;vector<array<int,3>> nd;
        walkG(Z,p,tX,tY,false,nd,nullptr,true,0,0,1,[&](const PV&P,const vector<array<int,3>>&nd){const bool dir=nd.empty();u64 h=P.h*8+dir*4+(P.pX&1)*2+(P.pY&1);h=mix(h);for(int c=0;c<(P.h?2:1);c++)for(const V&v:P.M[c])h=mix(h^((u64)(uint32_t)v.B|(u64)(uint32_t)v.c0<<32))^mix((u64)(uint32_t)v.c2|(u64)(uint32_t)v.c1<<32);
          auto it=ix.find(h);int id;if(it==ix.end()){id=R.size();ix[h]=id;PG g;g.h=P.h;g.direct=dir;g.pX=P.pX&1;g.pY=P.pY&1;for(int c=0;c<(P.h?2:1);c++){g.M[c].reserve(P.M[c].size());for(const V&v:P.M[c])g.M[c].push_back(dn(v));}R.push_back(move(g));}else id=it->second;PG&g=R[id];g.src.push_back(newpath(P.m0,nd,P.n));g.n+=P.n;});return CP[p]=move(R);};
      struct RE{int k,l;V v;};vector<RE> rel;
      // first half: X with its attachment and the arc p, second half: Y and q; key: what X still needs from q, what Y gets from p, the budget of the first half.  Both halves are sorted by the key
      struct Ha{u64 k;int e,p;};vector<Ha> H1,H2;struct Bk{B b;vector<pair<int,int>> v;};
      auto buck=[&](size_t n,const function<const B&(size_t)>&get){vector<Bk> R;unordered_map<u64,int,HH> ix;for(size_t i=0;i<n;i++){B b=get(i);const int h=b.h;b.h=b.w=0;const u64 k=pk(b);auto it=ix.find(k);int id;if(it==ix.end()){id=R.size();ix[k]=id;R.push_back({b,{}});}else id=it->second;R[id].v.push_back({h,(int)i});}for(auto&x:R)sort(x.v.begin(),x.v.end());return R;};
      const vector<Bk> BL=buck(L.size(),[&](size_t i)->const B&{return Z.F[L[i]].b;}),BX=buck(EX.size(),[&](size_t i)->const B&{return EX[i].b;}),BY=buck(EY.size(),[&](size_t i)->const B&{return EY[i].b;});
      auto key=[&](int n,int g,B b){b.w=n;b.cy=b.ab=b.xs=0;return pk(b)|(u64)g<<43;};
      for(auto&x:BX)for(auto&l:BL){B b=x.b+l.b;if(2*l.b.R>D-x.b.R||b.cy>CY-1||!okb(b,isab(tY)))continue;for(auto&e:x.v)for(auto&f:l.v){if(e.first+f.first>H4)break;const Fr&F=Z.F[L[f.second]];const int n=EX[e.second].S-F.wX;if(n<1)continue;b.h=e.first+f.first;H1.push_back({key(n,F.b.w,b),e.second,L[f.second]});}}
      if(H1.empty())continue;
      for(auto&y:BY)for(auto&l:BL){B b=y.b+l.b;if(!okb(b,isab(tX))||b.cy>CY-1)continue;B r=tot-b;r.w=r.cy=r.ab=r.xs=0;if(!nonneg(r))continue;for(auto&e:y.v)for(auto&f:l.v){if(e.first+f.first>H4)break;const Fr&F=Z.F[L[f.second]];const int n=EY[e.second].S-F.b.w;if(n<1)continue;r.h=H4-e.first-f.first;H2.push_back({key(F.wX,n,r),e.second,L[f.second]});}}
      if(over())break;auto les=[](const Ha&a,const Ha&b){return a.k<b.k;};sort(H1.begin(),H1.end(),les);sort(H2.begin(),H2.end(),les);
      for(size_t u1=0,u2=0;u1<H1.size()&&u2<H2.size()&&!late;){if(H1[u1].k<H2[u2].k){u1++;continue;}if(H2[u2].k<H1[u1].k){u2++;continue;}size_t v1=u1,v2=u2;const u64 kk=H1[u1].k;while(v1<H1.size()&&H1[v1].k==kk)v1++;while(v2<H2.size()&&H2[v2].k==kk)v2++;
          for(size_t h2=u2;h2<v2&&!late;h2++){const int j=H2[h2].e,q=H2[h2].p;const Fr&g=Z.F[q];const B b=EY[j].b+g.b;
            for(size_t h1=u1;h1<v1&&!late;h1++){const pair<int,int> w(H1[h1].e,H1[h1].p);const int p=w.second;const Fr&f=Z.F[p];if(p>q||2*g.b.R>D-EX[w.first].b.R||b.cy+EX[w.first].b.cy+f.b.cy>CY-1||b.ab+EX[w.first].b.ab+f.b.ab>NAB||(ABX&&b.ab+EX[w.first].b.ab+f.b.ab!=NAB)||(XSM>=0&&b.xs+EX[w.first].b.xs+f.b.xs>XSM))continue;
              if(NQ>1&&(EX[w.first].b.R>=EY[j].b.R?w.first:j)%NQ!=QP)continue;fill(tX,EX[w.first]);fill(tY,EY[j]);const vector<int>&AA=EX[w.first].A,&CC=EY[j].A;if(AA.empty()||CC.empty())continue;
              const double tw=omp_get_wtime();const vector<PG>&P=getP(p);const vector<PG>&G=getP(q);if(late||over())break;TW+=omp_get_wtime()-tw;const double tb=omp_get_wtime();const vector<i32>&mA=EX[w.first].mn,&mC=EY[j].mn;const i64 nAC=EX[w.first].n*EY[j].n;
              for(size_t x=0;x<P.size();x++)for(size_t y=p==q?x:0;y<G.size();y++){const PG&u=P[x],&v=G[y];if(u.direct&&v.direct)continue;const bool eq=p==q&&x==y;const i64 np=eq?u.n*(u.n+1)/2:u.n*v.n;cnt[3]+=np*nAC;const int c2=u.M[0][0].c2+v.M[0][0].c2;if(c2>AMAX)continue;
                rel.clear();for(int k=0;k<x0;k++)for(int l=0;l<y0;l++){const V z=mul2(up(u.M[0][(size_t)k*y0+l]),up(v.M[0][(size_t)k*y0+l]));if(z.B+mA[k]+mC[l]<=4)rel.push_back({k,l,z});}
                const bool hh=u.h&&v.h&&x1>0&&y1>0;vector<V> M1;
                for(int c:CC){const P8*NC=PN[tY].at(AGS[c].nv);if(c2+NC[0].c2>AMAX)break;V U0[MP],U1[MP];for(int k=0;k<x0;k++)U0[k]={INF,0,0};for(auto&e:rel){const V z=mul2(e.v,up(NC[e.l]));if(z.B+mA[e.k]<=4)add2(U0[e.k],z);}
                  const bool hc=hh&&AGS[c].h&&((AGS[c].pr+u.pY+v.pY)&1)==0;bool have1=false;
                  for(int a:AA){const P8*NA=PN[tX].at(AGS[a].nv);if(c2+NC[0].c2+NA[0].c2>AMAX)break;NEV++;V z0{INF,0,0};for(int k=0;k<x0;k++){V z=mul2(U0[k],up(NA[k]));if(z.B<=4)add2(z0,z);}if(z0.B!=0||z0.c0!=1||z0.c1||z0.c2>AMAX)continue;
                    if(!T2F[z0.c2]){if(!(hc&&AGS[a].h&&((AGS[a].pr+u.pX+v.pX)&1)==0))continue;if(M1.empty()){M1.resize((size_t)x1*y1);for(size_t k=0;k<M1.size();k++)M1[k]=mul2(up(u.M[1][k]),up(v.M[1][k]));}
                      if(!have1){have1=true;for(int k=0;k<x1;k++){V r{INF,0,0};for(int l=0;l<y1;l++)add2(r,mul2(M1[(size_t)k*y1+l],up(NC[y0+l])));U1[k]=r;}}V z1{INF,0,0};for(int k=0;k<x1;k++)add2(z1,mul2(U1[k],up(NA[x0+k])));if(z1.B!=4||z0.c2+z1.c0>AMAX||!T2F[z0.c2+z1.c0])continue;}
                    const i64 na=AGS[a].n,nc=AGS[c].n;NP2+=np*na*nc;auto mem=[&](const PG&g,i64 k,int&gp,i64&in){size_t s=0;while(k>=GPS[g.src[s]].n)k-=GPS[g.src[s++]].n;in=k;gp=g.src[s];};
                    for(i64 kp=0;kp<np&&!late;kp++){i64 k1,k2_;if(eq){i64 lo=0,hi=u.n-1;while(lo<hi){i64 md=(lo+hi+1)/2;if(md*(md+1)/2<=kp)lo=md;else hi=md-1;}k1=lo;k2_=kp-lo*(lo+1)/2;}else{k1=kp%u.n;k2_=kp/u.n;}int g1,g2;i64 i1,i2;mem(u,k1,g1,i1);mem(v,k2_,g2,i2);
                      for(i64 ka=0;ka<na;ka++)for(i64 kc=0;kc<nc;kc++){QB Q;int X=Q.node(tX,0),Y=Q.node(tY,0);Q.att(X,a,ka);Q.att(Y,c,kc);Q.path(X,Y,GPS[g1],i1);Q.path(X,Y,GPS[g2],i2);push(Q);}over();}}}}TB+=omp_get_wtime()-tb;}}u1=v1;u2=v2;if(over())break;}
      if(omp_get_wtime()-TP>30){TP=omp_get_wtime();printf("  on the cycle: %lld, %lld with the right t^2, %.0fs\n",(long long)cnt[3],(long long)NP2,TP-T0);stat();fflush(stdout);}}
    if(kid)endkid();}
  while(!KIDS.empty())waitone();if(KFAIL)late=true;
  printf("  on the cycle: %.1fs arcs, %.1fs paths, %.1fs pairs\n",TA,TW,TB);flush();stat();if(CNN)printf("built %lld, with at least %d nodes %lld\n",(long long)NG,CNN,NCN);if(NBIG)printf("%lld quivers with more than %d nodes left out\n",(long long)NBIG,MXN);sort(OUT.begin(),OUT.end());OUT.erase(unique(OUT.begin(),OUT.end()),OUT.end());{ofstream f(argv[4]);for(auto&s:OUT)f<<s<<"\n";}remove(LIVE.c_str());
  printf("%s trees %lld with a loop in a branch %lld two loops %lld on the cycle %lld different quivers %lld good %lld t2 %lld t4 %lld candidates %zu, %.1fs\n",late?"NOT FINISHED":"finished",(long long)cnt[0],(long long)cnt[1],(long long)cnt[2],(long long)cnt[3],(long long)NU,(long long)ST.good,(long long)ST.p2,(long long)ST.p4,OUT.size(),omp_get_wtime()-T0);}
