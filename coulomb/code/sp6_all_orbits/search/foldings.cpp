// foldings: every quiver with double edges that is the folding of a larger quiver without double edges, for given data of the larger quiver
//   The double edges separate a long part (rank DL) from a short part (rank D-DL).  The larger quiver has the long part once and the short part twice, with ordinary edges, and rank 2*D-DL.
//   All connected foldings that are trees, or with cy=1 also those with one closed loop; nodes SO(n), Sp(r), U(r), also with one or two hypermultiplets in the adjoint or antisymmetric representation;
//   ordinary edges of any multiplicity, double edges counted once or twice; flavour boxes; no bound on the over-balance or on the size of the legs
// usage: foldings D cases targets out [options, see fold.sh]
//   D: rank of the foldings;  cases: output of parents.py, one line for each larger quiver: its rank, the dimension h of its Higgs branch, the flavour algebra and the largest number of nodes U(r) or SO(2).
//   All cases with this D are done in one run.
//   part=i np=n: only the parts of the search (see list=1) with number i modulo n
//   gr=1: groups of foldings are tested together, trees only.  It gives the same candidates and is much faster for the largest cases, but it does not count the foldings:
//   list=1 prints the exact number of foldings of every part of the search (one line for each root type and data of its branches), from generating functions and without a test;
//   only=0-99,120: only these parts;  ns=48 sl=0-9,12: only these slices, 48 ranges of the largest branches;  pr=4: one process for every slice, four at a time, that share the tables,
//   with log and output of slice j in out_sj.log and out_sj.  The largest cases were run in such slices, see fold_parts.sh
// lattice: integer fluxes, or integer fluxes and one more copy that is half-odd on one or more of the long parts, every choice
// method: as in exact12.cpp, but the classes of attachments are tables of bits, one bit for every pair (w,h) of matter and budget, so that a branch is added to all of them with a few shifts.  Node types have a colour c: 0 short, 1 long with integer fluxes, 2 long with half-odd fluxes in the second copy.  A part of a quiver is dropped as soon as no case allows its data.
// Fluxes are stored doubled, exponents are 2 Delta.  A quiver is kept if its monopole formula agrees with a target through t^4.
#include <bits/stdc++.h>
#include <malloc.h>
#include <omp.h>
#include <sys/wait.h>
#include <unistd.h>
using namespace std;typedef int16_t i16;typedef int32_t i32;typedef int64_t i64;
static char bs(char T){return strchr("uaABCDsv",T)?'u':strchr("ceEFGH",T)?'c':'d';}
static int lp(char T){for(const char*s:{"uaABCD","ceEFGH","dhIJKM"}){const char*q=strchr(s,T);if(q)return q-s;}return 0;}
struct Type{char T;int r,need;string name;};static vector<Type> TY;static int nt;static map<pair<char,int>,int> TI;
static int MODE=0,D,N,M=2,EMAX=8,ETOT=12,ATT=2,RM=4,LA1=0,LBG=0,LAM=1,CMAX=6,AMAX=0,NBOX=2;static bool LOOP=false,NODBL=false,NOU=false;static int O2=1;static double T0;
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
struct Quiver{int n=0;int t[MXN],f[MXN],col[MXN],lab[MXN];int ne=0;struct Ed{int a,b,k;}e[MXE];};     // edge kinds with a the node with the factor KA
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
  int n=q.n;bool half=false;for(int v=0;v<n;v++)half|=q.lab[v];const bool pure=!half;i64 S[2][5]={{1,0,z.c2,0,0},{0,0,0,0,0}};
  if(half){for(int v=0;v<n;v++)sh[v]=q.lab[v];Val y=evalQ(G,q,sh,0);if(y.B<2||y.B>=INF)half=false;else S[1][2]=co(y,2);}
  bool c0=false,c1=false;for(auto&T:TT){c0|=pure&&S[0][2]==T.t2;c1|=half&&S[0][2]+S[1][2]==T.t2;}if(!c0&&!c1)return false;st.p2++;
  for(int m=0;m<(c1?2:1);m++){for(int v=0;v<n;v++)sh[v]=m?q.lab[v]:0;Val y=evalQ(G,q,sh,1);if(y.B<=-900||(m==0&&(y.B!=0||y.c0!=1||y.c1!=0))||(m==1&&y.B<2))return false;for(int k=2;k<=4;k++)S[m][k]=co(y,k);}
  string who;for(auto&T:TT){string gs;if(c0&&S[0][2]==T.t2&&S[0][3]==T.t3&&S[0][4]==T.t4)gs+="{0}";if(c1&&S[0][2]+S[1][2]==T.t2&&S[0][3]+S[1][3]==T.t3&&S[0][4]+S[1][4]==T.t4)gs+="{0,1}";if(!gs.empty())who+=(who.empty()?"":",")+T.name+gs;}
  if(who.empty())return false;st.p4++;out.push_back(who+" | "+show(q));return true;}

// ---- node types, flavour algebras, budgets ----
struct ET{char T;int r,dim,need,ev,N;char K='c';bool odd=false;int off=0,la=0,lb=0,xb=0,c=1,mu=1,hd=0;};   // c: 0 short, 1 long with integer fluxes, 2 long with half-odd fluxes in the second copy;  mu: 2 for short nodes, which the larger quiver has twice;  hd=dim*mu
   // K: c Sp, o SO, u U, s SU;  off: 4h of the node at balance, la: number of su(2) from a loop, xb: boxes that the evaluator adds
static vector<ET> ty;static int net;   // r rank, dim of the vector representation (2N for unitary nodes), need: matter for balance, ev: type index of the evaluator
static int CAPM=0;static int CNT=0;static int T1=0,A1=0,BG=0,H4=0,NAB=5,RMX=6,UMX=4,SUN=0,MM=11,CY=1,PART=0,NPT=1;static double TL=1e18;static bool late=false;static int ABX=0;static int DL=0,SR=0;   // largest rank of the long part and of the short part
// the cases: data of the larger quivers.  bg: number of the set of its larger flavour factors in FS; 63: not a subset of any of them
struct Case{string name;int DL,h,t1,a1,bg,ab;i64 n[4]={0,0,0,0};};static vector<Case> CS;static vector<vector<int>> FS;static signed char ADDT[64][64],DIFT[64][64];
static int fid(vector<int> v){sort(v.begin(),v.end());for(size_t i=0;i<FS.size();i++)if(FS[i]==v)return i;return 63;}
static vector<short> CAP;static inline size_t capi(int x,int bg,int a,int t,int S,int L){return((((((size_t)x*64+bg)*8+a)*8+t)*32+S)*32+L);}   // largest h that a part with these data can have
static unordered_map<u_int64_t,int> CIX;static inline u_int64_t cix(int L,int h,int t1,int a1,int bg){return((((u_int64_t)L*1024+h)*64+t1)*8+a1)*64+bg;}   // case of a complete quiver
struct Fl{int t1=0,a1=0,bg=0,ns=0;bool ok=true;};
static inline bool so_(int t){return ty[t].K=='o';}static inline int isab(int t){return ty[t].K=='u'?ty[t].mu:0;}static inline bool un(int t){return ty[t].K=='u'||ty[t].K=='s';}
static inline int xc(int from,int to){return ty[from].c==0&&ty[to].c!=0?2:1;}                       // a long node sees both copies of a short one
static bool eok(int a,int b,int m){if(ty[a].c!=ty[b].c){if(ty[a].c&&ty[b].c)return false;if(m>2)return false;}if(un(a)||un(b))return true;return so_(a)!=so_(b)||m%2==0;}
static void big(Fl&r,int c){const int i=fid({c});r.bg=i==63?63:ADDT[r.bg][i];if(r.bg==63)r.ok=false;}      // codes of the larger factors: N for so(N), N>=5;  100+k for sp(k), k>=3;  -m for su(m), m=3 or m>=5
static void suN(Fl&r,int N){big(r,N==4?6:-N);}static void soN(Fl&r,int N){big(r,N);}static void spN(Fl&r,int k){big(r,k==2?5:100+k);}
static void two(Fl&r){r.t1*=2;r.a1*=2;if(r.bg)r.ok=false;}
static Fl fle(int a,int b,int m){Fl r;if(un(a)||un(b)){r.t1=1;if(m==2)r.a1=1;else if(m>2)suN(r,m);}
  else if(so_(a)!=so_(b)){if(m==2)r.t1=1;else if(m==3)r.a1=1;else if(m==4)r.a1=2;else if(m>4)soN(r,m);}else{if(m==2)r.a1=1;else if(m%2==0)spN(r,m/2);else r.ok=false;}if(ty[a].mu*ty[b].mu>1)two(r);return r;}
static Fl flb(int t,int f){Fl r;if(!f)return r;if(un(t)){r.t1=1;if(f==2)r.a1=1;else if(f>2)suN(r,f);}
  else if(ty[t].K=='c'){if(f==2)r.t1=1;else if(f==3)r.a1=1;else if(f==4)r.a1=2;else if(f>4)soN(r,f);}else{if(f==2)r.a1=1;else if(f%2==0)spN(r,f/2);else r.ok=false;}if(ty[t].mu>1)two(r);return r;}
static inline int giv(int from,int to,int m){return xc(from,to)*m*(un(from)&&un(to)?ty[from].N:ty[from].dim);}
static inline bool par(int t,int w){return ty[t].K!='c'||!(w&1);}
struct B{short w=0,R=0,h=0;signed char t1=0,a1=0,bg=0,cy=0,ns=0,ab=0,L=0;};   // L: rank of the long part, ns: the factor su(S2)
static inline B operator+(B a,const B&b){a.w+=b.w;a.R+=b.R;a.h+=b.h;a.t1+=b.t1;a.a1+=b.a1;a.bg=ADDT[a.bg][b.bg];a.cy+=b.cy;a.ab+=b.ab;a.L+=b.L;return a;}
static inline B operator-(B a,const B&b){a.w-=b.w;a.R-=b.R;a.h-=b.h;a.t1-=b.t1;a.a1-=b.a1;a.bg=DIFT[a.bg][b.bg];a.cy-=b.cy;a.ab-=b.ab;a.L-=b.L;return a;}
static inline bool nonneg(const B&a){return a.w>=0&&a.R>=0&&a.h>=0&&a.a1>=0&&a.bg!=63&&a.cy>=0&&a.ab>=0&&a.L>=0&&a.R>=a.L;}
static inline void af(B&b,const Fl&f){b.t1+=f.t1;b.a1+=f.a1;b.bg=ADDT[b.bg][f.bg];}static inline void nodeB(B&b,int t){b.R+=ty[t].r;if(ty[t].c)b.L+=ty[t].r;b.h+=ty[t].off;b.a1+=ty[t].la;if(ty[t].lb)b.bg=ADDT[b.bg][ty[t].lb];if(isab(t)){b.t1-=ty[t].mu;b.ab+=ty[t].mu;}}
static inline bool okb(const B&b,int sl){if(b.R>D||b.L>DL||b.R-b.L>SR||b.bg==63||b.a1>A1||b.cy>CY||b.ab>NAB)return false;int t=b.t1-sl;if(t>T1)return false;if(t<-1)t=-1;return b.h<=CAP[capi(b.ab>5,b.bg,b.a1,t+1,b.R-b.L,b.L)];}
static inline u_int64_t pk(const B&b){return (u_int64_t)(b.w&511)|(u_int64_t)(b.R&31)<<9|(u_int64_t)(b.h&255)<<14|(u_int64_t)((b.t1+24)&63)<<22|(u_int64_t)(b.a1&7)<<28|(u_int64_t)(b.bg&63)<<31|(u_int64_t)(b.cy&1)<<37|(u_int64_t)(b.L&31)<<38|(u_int64_t)(b.ab&15)<<43;}   // 47 bits
typedef u_int64_t u64;struct HH{size_t operator()(u64 x)const{x^=x>>31;x*=0x9E3779B97F4A7C15ull;x^=x>>29;x*=0xBF58476D1CE4E5B9ull;return x^(x>>32);}};
static bool over(){if(!late&&omp_get_wtime()-T0>TL)late=true;return late;}
// ---- attachments of a node: box and branches; classes, and explicit lists on demand ----
struct Mem{int ai;short s,m;};                              // branch: child type s, its attachment AT[s].v[rank of the branch - rank of s][ai], multiplicity m
struct Loop{int st;};                                       // closed path: frontier state in the arc table of the node type
// classes of attachments of a node type: groups g[R] with equal data except for w and h; m: one row of WW words for every h, bit w
static int WW=2;
struct Grp{B k;int h0=999,h1=-1;vector<u64> m;void set(int w,int h){if(m.empty())m.assign((size_t)(H4+1)*WW,0);m[(size_t)h*WW+(w>>6)]|=1ull<<(w&63);h0=min(h0,h);h1=max(h1,h);}bool has(int w,int h)const{return w>=0&&h>=h0&&h<=h1&&w<64*WW&&(m[(size_t)h*WW+(w>>6)]>>(w&63)&1);}
  size_t size()const{size_t n=0;for(u64 x:m)n+=__builtin_popcountll(x);return n;}};
struct ATab{vector<vector<B>> v;vector<vector<Grp>> g;vector<unordered_map<u64,int,HH>> gi;      // v[R]: explicit lists for the ranks that branches need
  static u64 key(const B&k){return((((((u64)(k.t1+64)*16+k.a1)*64+k.bg)*4+k.cy)*32+k.ab)*64)+k.L;}
  int grp(int R,const B&y){auto q=gi[R].emplace(key(y),(int)g[R].size());if(q.second){Grp x;x.k=y;x.k.w=x.k.h=0;g[R].push_back(x);}return q.first->second;}
  const Grp*find(const B&y)const{if(y.R<0||y.R>=(int)g.size())return nullptr;auto it=gi[y.R].find(key(y));return it==gi[y.R].end()?nullptr:&g[y.R][it->second];}
  void list(int R,vector<B>&o)const{for(const Grp&x:g[R])for(int h=x.h0;h<=x.h1;h++)for(int j=0;j<WW;j++)for(u64 z=x.m[(size_t)h*WW+j];z;z&=z-1){B y=x.k;y.h=h;y.w=64*j+__builtin_ctzll(z);o.push_back(y);}}
  size_t size()const{size_t n=0;for(auto&a:g)for(auto&x:a)n+=x.size();return n;}};
static vector<ATab> AT;static vector<vector<B>> OPT;static vector<unordered_map<int,vector<int>>> OLP;static vector<vector<pair<int,B>>> BOXES;   // OPT[t]: classes of branches; OLP[t]: closed paths of a class; BOXES[t]: f and its state
// arcs
struct Fr{int s;short wX;B b;vector<pair<int,int>> pre;int dir=0;};       // frontier: every node before is closed, the next node has type s and gets b.w; pre: (open state, multiplicity); dir: multiplicity of the direct edge
struct Op{int s;short wX;B b;vector<pair<int,B>> pre;};                    // open state: node s with matter b.w so far; pre: (frontier, attachment)
struct Arcs{vector<Fr> F;vector<Op> O;};static vector<Arcs> LA;            // LA[t]: arcs from t back to t, for the closed loops
static i64 NSH=0;
static void arcs(int tX,int cap,bool restr,int cyIn,Arcs&Z){unordered_map<u64,int,HH> fi,oi;vector<vector<int>> FR(cap+1),OR(cap+1);const int sx=isab(tX),wmax=ty[tX].need+H4/ty[tX].hd;
  auto key=[&](int s,int wX,const B&b){return pk(b)|(u64)s<<47|(u64)wX<<55;};
  auto addF=[&](int s,int wX,const B&b,int o,int m){u64 k=key(s,wX,b);auto it=fi.find(k);int id;if(it==fi.end()){id=Z.F.size();fi[k]=id;Fr f;f.s=s;f.wX=wX;f.b=b;Z.F.push_back(f);FR[b.R].push_back(id);}else id=it->second;if(o<0)Z.F[id].dir=m;else Z.F[id].pre.push_back({o,m});};
  for(int s=restr?tX:0;s<net;s++)for(int m=1;m<=MM;m++){if(!eok(tX,s,m))continue;Fl f=fle(tX,s,m);if(!f.ok)continue;int wX=giv(s,tX,m);if(wX>wmax)continue;B b;af(b,f);b.w=giv(tX,s,m);if(okb(b,sx+isab(s))&&b.w<=ty[s].need+H4/ty[s].hd)addF(s,wX,b,-1,m);}
  for(int R=0;R<=cap;R++){if(over())return;
    for(size_t q=0;q<OR[R].size();q++){int o=OR[R][q];const Op O=Z.O[o];int s=O.s;for(int s2=restr?tX:0;s2<net;s2++)for(int m=1;m<=MM;m++){if(!eok(s,s2,m))continue;int W=O.b.w+giv(s2,s,m),e=W-ty[s].need;if(e<0||!par(s,W))continue;if(O.b.h+e*ty[s].hd>H4)break;Fl f=fle(s,s2,m);if(!f.ok)continue;
          B b=O.b;b.h+=e*ty[s].hd;af(b,f);b.w=giv(s,s2,m);if(!okb(b,sx+isab(s2))||b.w>ty[s2].need+(H4-b.h)/ty[s2].hd)continue;addF(s2,O.wX,b,o,m);}}
    for(size_t q=0;q<FR[R].size();q++){int fid=FR[R][q];const int s=Z.F[fid].s;const B b0=Z.F[fid].b;const int wX=Z.F[fid].wX;for(int Ra=0;R+ty[s].r+Ra<=cap;Ra++)for(const B&a:AT[s].v[Ra]){if(a.cy>cyIn)continue;B b=b0+a;nodeB(b,s);if(b.cy>cyIn||!okb(b,sx)||b.w>=ty[s].need+(H4-b.h)/ty[s].hd+0)continue;
          u64 k=key(s,wX,b);auto it=oi.find(k);int id;if(it==oi.end()){id=Z.O.size();oi[k]=id;Op o;o.s=s;o.wX=wX;o.b=b;Z.O.push_back(o);OR[b.R].push_back(id);}else id=it->second;Z.O[id].pre.push_back({fid,a});}}}}
static void prune(Arcs&Z,int t){vector<char> f(Z.F.size(),0),o(Z.O.size(),0);vector<int> st;for(size_t i=0;i<Z.F.size();i++)if(Z.F[i].s==t&&!Z.F[i].pre.empty()){f[i]=1;st.push_back(i);}
  while(!st.empty()){int i=st.back();st.pop_back();for(auto&p:Z.F[i].pre)if(!o[p.first]){o[p.first]=1;for(auto&q:Z.O[p.first].pre)if(!f[q.first]){f[q.first]=1;st.push_back(q.first);}}}
  vector<int> nf(f.size(),-1),no(o.size(),-1);Arcs Y;for(size_t i=0;i<f.size();i++)if(f[i]){nf[i]=Y.F.size();Y.F.push_back(move(Z.F[i]));}for(size_t i=0;i<o.size();i++)if(o[i]){no[i]=Y.O.size();Y.O.push_back(move(Z.O[i]));}
  for(auto&x:Y.F){vector<pair<int,int>> k;for(auto&p:x.pre)if(no[p.first]>=0)k.push_back({no[p.first],p.second});k.shrink_to_fit();x.pre.swap(k);}for(auto&x:Y.O){vector<pair<int,B>> k;for(auto&p:x.pre)if(nf[p.first]>=0)k.push_back({nf[p.first],p.second});k.shrink_to_fit();x.pre.swap(k);}
  Y.F.shrink_to_fit();Y.O.shrink_to_fit();swap(Z,Y);}
static int finf(const B&b){if(b.R!=D||b.bg==63||b.t1<0||b.a1<0||b.h<0||b.cy>CY)return -1;auto it=CIX.find(cix(b.L,b.h,b.t1,b.a1,b.bg));return it==CIX.end()||b.ab>CS[it->second].ab||(ABX&&b.ab!=CS[it->second].ab)?-1:it->second;}
static bool canfin(int t,const B&y){const int e=y.w-ty[t].need;if(e<0||!par(t,y.w))return false;B b=y;nodeB(b,t);b.h+=e*ty[t].hd;return finf(b)>=0;}
static void buildAT(int half,int cyMax){AT.assign(net,{});OPT.assign(net,{});OLP.assign(net,{});WW=1;for(int t=0;t<net;t++)WW=max(WW,(ty[t].need+H4/ty[t].hd)/64+1);
  for(int t=0;t<net;t++){AT[t].v.assign(D,{});AT[t].g.assign(D,{});AT[t].gi.assign(D,{});for(auto&x:BOXES[t]){const B&y=x.second;AT[t].g[0][AT[t].grp(0,y)].set(y.w,y.h);}AT[t].list(0,AT[t].v[0]);}
  for(int rho=1;rho<=half;rho++){i64 nsh=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:nsh)
    for(int t=0;t<net;t++){if(late)continue;ATab&T=AT[t];const size_t first=OPT[t].size();unordered_map<u64,int,HH> ix;auto put=[&](const B&b)->int{auto q=ix.emplace(pk(b),(int)OPT[t].size());if(q.second)OPT[t].push_back(b);return q.first->second;};
      for(int s=0;s<net;s++){int Ra=rho-ty[s].r;if(Ra<0)continue;for(int m=1;m<=MM;m++){if(!eok(t,s,m))continue;const Fl f=fle(t,s,m);if(!f.ok)continue;const int g=giv(t,s,m),gb=giv(s,t,m);for(const B&a:AT[s].v[Ra]){int W=g+a.w,e=W-ty[s].need;if(e<0||!par(s,W)||a.h+e*ty[s].hd>H4)continue;
            B b=a;b.h+=e*ty[s].hd;nodeB(b,s);af(b,f);b.w=gb;if(b.cy>cyMax||!okb(b,isab(t))||b.w>ty[t].need+(H4-b.h)/ty[t].hd)continue;put(b);}}}
      if(cyMax&&!LA.empty())for(size_t i=0;i<LA[t].F.size();i++){const Fr&f=LA[t].F[i];if(f.s!=t||f.b.R!=rho||f.pre.empty())continue;B b=f.b;b.w+=f.wX;b.cy++;if(b.cy>cyMax||!okb(b,isab(t))||b.w>ty[t].need+(H4-b.h)/ty[t].hd)continue;OLP[t][put(b)].push_back(i);}
      stable_sort(OPT[t].begin()+first,OPT[t].end(),[](const B&a,const B&b){return ATab::key(a)<ATab::key(b);});
      if(cyMax&&!OLP[t].empty()){unordered_map<u64,int,HH> iy;for(size_t i=first;i<OPT[t].size();i++)iy[pk(OPT[t][i])]=i;unordered_map<int,int> mv;for(auto&x:ix)mv[x.second]=iy[x.first];unordered_map<int,vector<int>> o;for(auto&x:OLP[t])o[x.first>=(int)first?mv[x.first]:x.first]=x.second;OLP[t].swap(o);}
      // options with equal data except for w and h are added together
      const int WM=ty[t].need,hd=ty[t].hd;vector<u64> lim((size_t)(H4+1)*WW,0);for(int h=0;h<=H4;h++)for(int w=0;w<=WM+(H4-h)/hd;w++)lim[(size_t)h*WW+(w>>6)]|=1ull<<(w&63);
      for(size_t i0=first,i1;i0<OPT[t].size();i0=i1){const u64 kk=ATab::key(OPT[t][i0]);for(i1=i0;i1<OPT[t].size()&&ATab::key(OPT[t][i1])==kk;i1++);B o=OPT[t][i0];o.w=o.h=0;int omin=999;for(size_t i=i0;i<i1;i++)omin=min(omin,(int)OPT[t][i].h);
        for(int R=0;R+rho<D&&R+rho+ty[t].r<=D;R++){const int rem=D-ty[t].r-R-rho;const bool top=!CY&&R+rho>half-ty[t].r;if(top&&rem&&rem<rho)continue;const int ng=T.g[R].size();for(int gi=0;gi<ng;gi++){B y=T.g[R][gi].k+o;if(y.cy>cyMax||y.cy>CY||y.bg==63||y.a1>A1||y.a1<0||y.ab>NAB||y.L>DL||y.R-y.L>SR)continue;int tt=y.t1-isab(t);if(tt>T1)continue;if(tt<-1)tt=-1;
            const int cap=min(H4,(int)CAP[capi(y.ab>5,y.bg,y.a1,tt+1,y.R-y.L,y.L)]);if(cap<omin+T.g[R][gi].h0)continue;const int to=T.grp(R+rho,y);Grp&G=T.g[R+rho][to];const Grp&S=T.g[R][gi];if(G.m.empty())G.m.assign((size_t)(H4+1)*WW,0);
            for(size_t i=i0;i<i1;i++){const int oh=OPT[t][i].h,ow=OPT[t][i].w,ws=ow>>6,wb=ow&63,b1=min(S.h1+oh,cap),b0=S.h0+oh;if(b0>b1)continue;nsh++;const u64*p=&S.m[(size_t)S.h0*WW],*l=&lim[(size_t)b0*WW];u64*q=&G.m[(size_t)b0*WW];
              if(WW==1){if(ws)continue;for(int h=b0;h<=b1;h++,p++,q++,l++)*q|=(*p<<wb)&*l;}
              else if(WW==2){if(ws>1)continue;for(int h=b0;h<=b1;h++,p+=2,q+=2,l+=2){u64 lo=p[0],hi=p[1];if(ws){hi=lo;lo=0;}if(wb){hi=hi<<wb|lo>>(64-wb);lo<<=wb;}q[0]|=lo&l[0];q[1]|=hi&l[1];}}
              else for(int h=b0;h<=b1;h++,p+=WW,q+=WW,l+=WW)for(int j=WW-1;j>=ws;j--){u64 z=p[j-ws]<<wb;if(wb&&j>ws)z|=p[j-ws-1]>>(64-wb);q[j]|=z&l[j];}
              G.h0=min(G.h0,b0);G.h1=max(G.h1,b1);}
            if(G.h1<0){G.h0=999;}}}
        if(omp_get_wtime()-T0>TL)late=true;if(late)break;}
      if(rho+ty[t].r<=half)T.list(rho,T.v[rho]);}
    NSH+=nsh;if(late)return;}
  if(!CY)
    #pragma omp parallel for schedule(dynamic,1)
    for(int t=0;t<net;t++){const int R=D-ty[t].r;if(R<1||R>=D)continue;for(Grp&x:AT[t].g[R])for(int h=x.h0;h<=x.h1;h++)for(int j=0;j<WW;j++)for(u64 z=x.m[(size_t)h*WW+j];z;z&=z-1){B y=x.k;y.h=h;y.w=64*j+__builtin_ctzll(z);if(!canfin(t,y))x.m[(size_t)h*WW+j]&=~(z&-z);}}}
// values through t^2 as functions of the flux of the parent node, for integer fluxes (copy 0) and half-odd fluxes (copy 1).  Exponents in units of 1/2; po: box that an SO(odd) node adds to its neighbour, h: half-odd copy allowed
struct V{i32 B,c0,c2,c1=0;};static const int MP=256;
static inline void add2(V&a,V b){if(b.B>=INF)return;if(a.B>=INF){a=b;return;}if(b.B<a.B)swap(a,b);int d=b.B-a.B;if(d&1){a.B=-100000;return;}if(d==0){a.c0=min(a.c0+b.c0,CM);a.c1=min(a.c1+b.c1,CM);a.c2=min(a.c2+b.c2,CM);}else if(d==2){a.c1=min(a.c1+b.c0,CM);a.c2=min(a.c2+b.c1,CM);}else if(d==4)a.c2=min(a.c2+b.c0,CM);}
static inline V mul2(const V&a,const V&b){return{a.B+b.B,cl((i64)a.c0*b.c0),cl((i64)a.c0*b.c2+(i64)a.c1*b.c1+(i64)a.c2*b.c0),cl((i64)a.c0*b.c1+(i64)a.c1*b.c0)};}
static inline const Pts& pt(int t,int c){return pts(0,ty[t].ev,ty[t].c?0:1,ty[t].c==2?c:0);}
static inline int po1(int a,int b,int m){return ty[a].odd&&ty[a].c==ty[b].c&&ty[b].c==2?m&1:0;}static inline int pbox(int t,int x){return ty[t].c==2?x&1:0;}   // parity of the box that a gives to b; only for nodes that get half-odd fluxes
static const vector<i16>& ED(int c,int a,int b,int m){static vector<vector<i16>> T((size_t)2*250*250*12);auto&v=T[(((size_t)c*250+a)*250+b)*12+m];if(v.empty()){const Pts&A=pt(a,c),&B=pt(b,c);v.resize((size_t)A.n*B.n);const int ka=ty[a].c&&!ty[b].c?2:1,kb=ty[b].c&&!ty[a].c?2:1;const bool uu=un(a)&&un(b);
    for(int i=0;i<A.n;i++)for(int j=0;j<B.n;j++){int e=0;for(int x:A.x[i])for(int y:B.x[j])e+=uu?abs(ka*x-kb*y):abs(ka*x+kb*y)+abs(ka*x-kb*y);v[i*B.n+j]=m*e+(ty[b].odd?m*ka*A.F[i]:0)+(ty[a].odd?m*kb*B.F[j]:0);}}return v;}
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
struct OI{vector<int> L;vector<i32> mn;vector<i64> cn;};static vector<vector<int>> OX;static deque<OI> OIS;   // OX[t][i]: number of the option in OIS, -1: not yet worked out; mn: smallest exponent of the class at every flux; cn: numbers of members, summed
struct CT{unordered_map<u64,int,HH> id;deque<B> b;deque<vector<pair<int,int>>> suc;deque<char> done;vector<array<int,3>> og;};static vector<CT> CL;   // attachment classes of a node type that were visited; suc: options i that can be taken away, with the class that is left, i decreasing; og: ranges of options with equal data except for w and h
static int cls(int t,const B&y){CT&C=CL[t];auto q=C.id.emplace(pk(y),(int)C.b.size());if(q.second){C.b.push_back(y);C.suc.push_back({});C.done.push_back(0);}return q.first->second;}
static const vector<pair<int,int>>& succ(int t,int c){CT&C=CL[t];if(C.done[c])return C.suc[c];C.done[c]=1;const B r=C.b[c];vector<pair<int,int>> S;
  for(int j=(int)C.og.size()-1;j>=0;j--){B o=OPT[t][C.og[j][0]];if(o.R>r.R)continue;o.w=o.h=0;B y=r-o;if(!nonneg(y))continue;const Grp*G=AT[t].find(y);if(!G)continue;for(int i=C.og[j][1]-1;i>=C.og[j][0];i--){const int w=r.w-OPT[t][i].w,h=r.h-OPT[t][i].h;if(w<0||h<0||!G->has(w,h))continue;y.w=w;y.h=h;S.push_back({i,cls(t,y)});}}
  S.shrink_to_fit();C.suc[c].swap(S);return C.suc[c];}
static const vector<int>& grpO(int t,int i);static vector<char> T2F;static size_t GMAX=60000000,GNUM=0;
static const vector<int>& grpA(int t,const B&k){const u64 kk=pk(k);{auto it=AM[t].find(kk);if(it!=AM[t].end())return it->second;}
  const int n0=pt(t,0).n,n1=pt(t,1).n,nn=n0+n1;vector<int> R;unordered_map<u64,int,HH> ix;vector<pair<int,int>> pick,TP_;vector<AG> G;vector<array<int,4>> TS;vector<vector<V>> S(1,vector<V>(nn,V{0,1,0}));vector<V> v(nn);
  function<void(int,int,int,int,bool,int)> rec=[&](int rc,int d,int mi,int mg,bool h,int po){if(late)return;const B r=CL[t].b[rc];
    if(r.R==0){const u64 q=pk(r);for(auto&x:BOXES[t])if(pk(x.second)==q){const int f=x.first+ty[t].xb;for(int y=0;y<n0;y++)v[y]=mul2(node0(t,0,y,f),S[d][y]);for(int y=0;y<n1;y++)v[n0+y]=mul2(node0(t,1,y,f),S[d][n0+y]);
        const int nv=PN[t].put(v.data()),pr=pbox(t,po+f);const i64 n=picksN(pick.data(),pick.size());const u64 key=(u64)nv*4+h*2+pr;auto it=ix.find(key);int id;
        if(it==ix.end()){id=G.size();AG g;g.n=0;g.nv=nv;g.h=h;g.pr=pr;g.off=g.k=0;G.push_back(g);ix[key]=id;}else id=it->second;
        G[id].n+=n;G[id].k++;TS.push_back({id,x.first,(int)TP_.size(),(int)pick.size()});TP_.insert(TP_.end(),pick.begin(),pick.end());if(++GNUM>GMAX||((GNUM&4095)==0&&over()))late=true;}
      return;}
    const vector<pair<int,int>>&SU=succ(t,rc);for(auto se=lower_bound(SU.begin(),SU.end(),mi,[](const pair<int,int>&a,int v){return a.first>v;});se!=SU.end();++se){const int i=se->first,y=se->second;const vector<int>&L=grpO(t,i);if((int)S.size()<=d+1)S.push_back(vector<V>(nn));
      for(int g=i==mi?min(mg,(int)L.size()-1):(int)L.size()-1;g>=0;g--){const int og=L[g];const bool gh=OGS[og].h;const int gp=OGS[og].po;const P8*w=PW[t].at(OGS[og].w);for(int x=0;x<nn;x++)S[d+1][x]=mul2(S[d][x],up(w[x]));
        const bool same=!pick.empty()&&pick.back().first==og;if(same)pick.back().second++;else pick.push_back({og,1});rec(y,d+1,i,g,h&&gh,po+gp);if(same)pick.back().second--;else pick.pop_back();}}};
  rec(cls(t,k),0,(int)OPT[t].size()-1,1<<30,true,0);
  stable_sort(TS.begin(),TS.end(),[](const array<int,4>&a,const array<int,4>&b){return a[0]<b[0];});size_t j=0;for(size_t i=0;i<G.size();i++){G[i].off=ASRC.size();for(;j<TS.size()&&TS[j][0]==(int)i;j++){ASRC.push_back({TS[j][1],(int)PK.size(),TS[j][3]});for(int q=0;q<TS[j][3];q++)PK.push_back(TP_[TS[j][2]+q]);}R.push_back(AGS.size());AGS.push_back(G[i]);}
  return AM[t][kk]=R;}
static Memo SM;
static int stepM(int t,int s,int m,int nv){const u64 k=(u64)nv<<24|(u64)t<<16|(u64)s<<8|(u64)m;if(const int*q=SM.find(k))return *q;V in[2*MP],r[2*MP];const int s0=pt(s,0).n,s1=pt(s,1).n,t0=pt(t,0).n;const P8*p=PN[s].at(nv);for(int x=0;x<s0+s1;x++)in[x]=up(p[x]);
  step(0,s,t,m,in,r);step(1,s,t,m,in+s0,r+t0);if(MODE==2&&!ty[t].c&&ty[s].c==2)for(int y=0;y<t0;y++){add2(r[y],r[t0+y]);r[t0+y]=r[y];}const int w=PW[t].put(r);SM.put(k,w);return w;}
// all paths from a node of type tX to a node of type tY that end in the frontier state fid.  Nodes are added from the end; W: value of the part so far as a matrix (flux of its first node) x (flux of Y).  loop: only the diagonal of the result is needed
struct PV{int m0;vector<V> M[2];bool h;int pX,pY;i64 n;};typedef function<void(const PV&,const vector<array<int,3>>&)> PCB;
static void mprod(int c,int a,int z,int m,int nY,const vector<V>*W,vector<V>&O){const vector<i16>&E=ED(c,a,z,m);const int na=pt(a,c).n,nz=pt(z,c).n;O.assign((size_t)na*nY,V{INF,0,0});
  if(!W){for(size_t i=0;i<O.size();i++)O[i]={E[i],1,0};return;}for(int v=0;v<na;v++)for(int k=0;k<nz;k++){const int e=E[v*nz+k];const V*w=&(*W)[(size_t)k*nY];V*o=&O[(size_t)v*nY];for(int y=0;y<nY;y++){V x=w[y];x.B+=e;add2(o[y],x);}}}
static void walkG(const Arcs&Z,int fid,int tX,int tY,bool loop,vector<array<int,3>>&nd,const vector<V>*W,bool h,int pc,int pY,i64 n,const PCB&cb){if(late||over())return;const Fr&f=Z.F[fid];const int z=f.s;const bool st=nd.empty();
  if(f.dir&&!(loop&&nd.size()<2)){PV R;R.m0=f.dir;R.h=h&&(st||((pc+po1(tX,z,f.dir))&1)==0);R.pX=po1(z,tX,f.dir);R.pY=st?po1(tX,z,f.dir):pY;R.n=n;for(int c=0;c<2;c++)mprod(c,tX,z,f.dir,pt(tY,c).n,st?nullptr:&W[c],R.M[c]);cb(R,nd);}
  for(auto&p:f.pre){const Op&o=Z.O[p.first];const int s=o.s,m=p.second;vector<V> W1[2],W2[2];for(int c=0;c<2;c++)mprod(c,s,z,m,pt(tY,c).n,st?nullptr:&W[c],W1[c]);const int pY2=st?po1(s,z,m):pY;const bool h1=h&&(st||((pc+po1(s,z,m))&1)==0);
    for(auto&q:o.pre){const vector<int>&A=grpA(s,q.second);for(int a:A){const int n0=pt(s,0).n;const bool gh=AGS[a].h;const int gp=AGS[a].pr;const i64 gn=AGS[a].n;for(int c=0;c<2;c++){const int ns=pt(s,c).n,nY=pt(tY,c).n;const P8*N=PN[s].at(AGS[a].nv)+(c?n0:0);W2[c].resize(W1[c].size());for(int v=0;v<ns;v++){const V u=up(N[v]);for(int y=0;y<nY;y++)W2[c][(size_t)v*nY+y]=mul2(u,W1[c][(size_t)v*nY+y]);}}
        nd.push_back({s,a,m});walkG(Z,q.first,tX,tY,loop,nd,W2,h1&&gh,gp+po1(z,s,m),pY2,n*gn,cb);nd.pop_back();}}}}
static const vector<int>& grpO(int t,int i){if(OX[t][i]>=0)return OIS[OX[t][i]].L;OX[t][i]=OIS.size();OIS.push_back({});OI&oi=OIS.back();vector<int>&L=oi.L;const int n0=pt(t,0).n,n1=pt(t,1).n;unordered_map<u64,int,HH> ix;vector<int> R;vector<OG> Q;vector<pair<int,array<int,3>>> TS;
  auto add=[&](int w,bool h,int po,i64 n,const array<int,3>&s){const u64 key=(u64)w*4+h*2+po;auto it=ix.find(key);int id;if(it==ix.end()){id=Q.size();OG g;g.n=0;g.w=w;g.h=h;g.po=po;g.off=g.k=0;Q.push_back(g);ix[key]=id;}else id=it->second;Q[id].n+=n;Q[id].k++;TS.push_back({id,s});if(++GNUM>GMAX)late=true;};
  const B o=OPT[t][i];for(int s=0;s<net;s++)if(ty[s].r<=o.R)for(int m=1;m<=MM;m++){if(giv(s,t,m)!=o.w||!eok(t,s,m))continue;const Fl f=fle(t,s,m);if(!f.ok)continue;
    // the attachment of s that gives this branch
    B a=o;a.R-=ty[s].r;if(ty[s].c)a.L-=ty[s].r;if(isab(s)){a.t1+=ty[s].mu;a.ab-=ty[s].mu;}a.t1-=f.t1;a.a1-=f.a1+ty[s].la;a.bg=DIFT[a.bg][f.bg];if(a.bg==63)continue;if(ty[s].lb){a.bg=DIFT[a.bg][ty[s].lb];if(a.bg==63)continue;}a.w=a.h=0;if(!nonneg(a))continue;
    const Grp*G=AT[s].find(a);if(!G)continue;const int g=giv(t,s,m);for(int w=max(0,ty[s].need-g);;w++){const int h=o.h-ty[s].off-(g+w-ty[s].need)*ty[s].hd;if(h<0)break;if(!par(s,g+w)||!G->has(w,h))continue;a.w=w;a.h=h;
      const vector<int>&A=grpA(s,a);for(int a_:A){const int pr=AGS[a_].pr+po1(t,s,m);const bool h_=AGS[a_].h&&!(pr&1);if(MODE==2&&!h_)continue;const i64 n=AGS[a_].n;add(stepM(t,s,m,AGS[a_].nv),h_,po1(s,t,m),n,{s,a_,m});}}}
  if(CY){auto it=OLP[t].find(i);if(it!=OLP[t].end())for(int l:it->second){vector<array<int,3>> nd;walkG(LA[t],l,t,t,true,nd,nullptr,true,0,0,1,[&](const PV&P,const vector<array<int,3>>&nd){V r[2*MP];for(int x=0;x<n0;x++)r[x]=P.M[0][(size_t)x*n0+x];for(int x=0;x<n1;x++)r[n0+x]=P.M[1][(size_t)x*n1+x];
      const int gp=newpath(P.m0,nd,P.n);add(PW[t].put(r),P.h,(P.pX+P.pY)&1,P.n,{-1,gp,0});});}}
  stable_sort(TS.begin(),TS.end(),[](const pair<int,array<int,3>>&a,const pair<int,array<int,3>>&b){return a.first<b.first;});{size_t j=0;for(size_t i=0;i<Q.size();i++){Q[i].off=OSRC.size();for(;j<TS.size()&&TS[j].first==(int)i;j++)OSRC.push_back(TS[j].second);R.push_back(OGS.size());OGS.push_back(Q[i]);}}
  sort(R.begin(),R.end(),[&](int a,int b){return PW[t].at(OGS[a].w)[0].c2<PW[t].at(OGS[b].w)[0].c2;});vector<i32> mn(n0,INF);vector<i64> cn;i64 s=0;for(int g:R){const P8*w=PW[t].at(OGS[g].w);for(int x=0;x<n0;x++)mn[x]=min(mn[x],(i32)w[x].B);cn.push_back(s);s+=OGS[g].n;}cn.push_back(s);
  oi.mn=mn;oi.cn=cn;L=R;return L;}
static i64 NEV=0;
static double memGB(){long a=0,b=0;FILE*f=fopen("/proc/self/statm","r");if(f){if(fscanf(f,"%ld %ld",&a,&b)!=2)b=0;fclose(f);}return b*4096/1e9;}
// throws all groups away; they are worked out again on demand.  Only between two calls of streamG
static void forget2();static void forget(){forget2();OGS.clear();AGS.clear();GPS.clear();OSRC.clear();GN.clear();ASRC.clear();PK.clear();AM.assign(net,{});OIS.clear();SM=Memo();GNUM=0;
  for(int t=0;t<net;t++){fill(OX[t].begin(),OX[t].end(),-1);const int a=PW[t].len,b=PN[t].len;PW[t]=Intern();PN[t]=Intern();PW[t].len=a;PN[t].len=b;CT&C=CL[t];C.id.clear();C.b.clear();C.suc.clear();C.done.clear();}malloc_trim(0);}
static double LIMG=0;static int ONLY=-1,NFG=0;
// sums over the flux of the root for the groups of the last pick
static void streamG(int t,const B&k,i64&cnt,const function<void(int,const vector<pair<int,int>>&)>&cb){const int n0=pt(t,0).n,n1=pt(t,1).n,nn=n0+n1;vector<pair<int,int>> pick;vector<vector<V>> S(1,vector<V>(nn,V{0,1,0}));vector<V> A0(n0),A1(n1);
  auto dec=[&](const V*a0,const vector<int>&rel,const P8*w,bool h,const V*a1)->bool{NEV++;i64 e0=0,e2=0,e4=0;for(int x:rel){const V z=w?mul2(a0[x],up(w[x])):a0[x];if(z.B>4)continue;if(z.B<0||(z.B&1))return false;if(z.B==0){e0+=z.c0;e2+=z.c1;e4+=z.c2;}else if(z.B==2){e2+=z.c0;e4+=z.c1;}else e4+=z.c0;}
    if(e0!=1||e2||e4>AMAX)return false;if(!h||!n1)return false;i64 f4=0;for(int x=0;x<n1;x++){const V z=w?mul2(a1[x],up(w[n0+x])):a1[x];if(z.B==0)return T2F[e4];if(z.B<4)return false;if(z.B==4)f4+=z.c0;}return e4+f4<=AMAX&&T2F[e4+f4];};
  function<void(int,int,int,int,bool,int,i64,i64,bool)> rec=[&](int rc,int d,int mi,int mg,bool h,int po,i64 wo,i64 wl,bool dead){if(late)return;const B r=CL[t].b[rc];
    if(r.R==0){if(d)return;vector<int> all(n0);iota(all.begin(),all.end(),0);for(auto&x:BOXES[t])if(pk(x.second)==pk(r)){cnt++;const int f=x.first+ty[t].xb;for(int y=0;y<n0;y++)A0[y]=node0(t,0,y,f);for(int y=0;y<n1;y++)A1[y]=node0(t,1,y,f);if(dec(A0.data(),all,nullptr,!pbox(t,f),A1.data()))cb(x.first,pick);}return;}
    const vector<pair<int,int>>&SU=succ(t,rc);for(auto se=lower_bound(SU.begin(),SU.end(),mi,[](const pair<int,int>&a,int v){return a.first>v;});se!=SU.end();++se){const int i=se->first,yc=se->second;if(!d&&ONLY>=0&&i!=ONLY)break;const B y=CL[t].b[yc];const vector<int>&L=grpO(t,i);if(late)return;if(L.empty())continue;const bool sm=d&&i==mi;const int top=sm?mg:(int)L.size()-1;
      if(y.R==0){const u64 q=pk(y);for(auto&bx:BOXES[t])if(pk(bx.second)==q){cnt+=sm?wo*wl*OIS[OX[t][i]].cn[top]+wo*MS(OGS[L[top]].n,pick.back().second+1):wo*wl*OIS[OX[t][i]].cn[top+1];if(dead)continue;const int f=bx.first+ty[t].xb;
          vector<int> rel;for(int x=0;x<n0;x++){A0[x]=mul2(node0(t,0,x,f),S[d][x]);if(A0[x].B+OIS[OX[t][i]].mn[x]<=4)rel.push_back(x);}bool have1=false;const bool hr=h&&n1;const V z=A0[0];
          for(int g=0;g<=top;g++){const OG&G=OGS[L[g]];const P8*w=PW[t].at(G.w);if(z.c2+w[0].c2>AMAX)break;const bool hh=hr&&G.h&&pbox(t,po+G.po+f)==0;if(hh&&!have1){have1=true;for(int x=0;x<n1;x++)A1[x]=mul2(node0(t,1,x,f),S[d][n0+x]);}
            if(!dec(A0.data(),rel,w,hh,A1.data()))continue;const bool same=!pick.empty()&&pick.back().first==L[g];if(same)pick.back().second++;else pick.push_back({L[g],1});cb(bx.first,pick);if(same)pick.back().second--;else pick.pop_back();}
          if(over())return;}
        continue;}
      if((int)S.size()<=d+1)S.push_back(vector<V>(nn));
      for(int g=top;g>=0;g--){const int og=L[g];const bool gh=OGS[og].h;const int gp=OGS[og].po;const i64 gn=OGS[og].n;bool dd=dead;if(!dd){const P8*w=PW[t].at(OGS[og].w);for(int x=0;x<nn;x++)S[d+1][x]=mul2(S[d][x],up(w[x]));dd=S[d+1][0].c2>AMAX;}
        const bool same=!pick.empty()&&pick.back().first==og;if(same)pick.back().second++;else pick.push_back({og,1});rec(yc,d+1,i,g,h&&gh,po+gp,same?wo:wo*wl,same?MS(gn,pick.back().second):gn,dd);if(same)pick.back().second--;else pick.pop_back();if(late)return;}}};
  if(!LIMG||k.R==0){rec(cls(t,k),0,(int)OPT[t].size()-1,1<<30,true,0,1,1,false);return;}
  // with a memory limit: one first pick after the other, the groups can be thrown away in between
  vector<int> I;for(auto&x:succ(t,cls(t,k)))if(I.empty()||I.back()!=x.first)I.push_back(x.first);
  for(int i:I){if(late)return;if(memGB()>LIMG){forget();NFG++;}ONLY=i;rec(cls(t,k),0,i,1<<30,true,0,1,1,false);}ONLY=-1;}
struct QB{Quiver q;int t[MXN];bool ok=true;QB(){q.n=0;q.ne=0;}int node(int x,int f){if(q.n>=MXN){ok=false;return 0;}int i=q.n++;t[i]=x;q.t[i]=ty[x].ev;q.f[i]=f+ty[x].xb;q.col[i]=ty[x].c?0:1;q.lab[i]=ty[x].c==2;return i;}
  void edge(int a,int b,int m){if(q.ne>=MXE){ok=false;return;}const int ca=q.col[a],cb=q.col[b];q.e[q.ne++]={a,b,ca==cb?MK[m]:ca<cb?(m==1?2:4):(m==1?3:5)};if(ty[t[b]].odd)q.f[a]+=m*(cb>ca?2:1);if(ty[t[a]].odd)q.f[b]+=m*(ca>cb?2:1);}
  // members of a group by number
  void opt(int me,int og,i64 k){const OG&g=OGS[og];int j=0;for(;;j++){const i64 n=osN(OSRC[g.off+j]);if(k<n)break;k-=n;}const auto s=OSRC[g.off+j];if(s[0]>=0){const int y=node(s[0],0);edge(me,y,s[2]);att(y,s[1],k);}else path(me,me,GPS[s[1]],k);}
  void att(int me,int ag,i64 k){const AG&a=AGS[ag];int j=0;for(;;j++){const i64 n=asN(ASRC[a.off+j]);if(k<n)break;k-=n;}const AS s=ASRC[a.off+j];q.f[me]+=s.f;vector<pair<int,int>> p;for(int i=0;i<s.k;i++)p.push_back(PK[s.off+i]);picks(me,p.data(),s.k,k);}
  void picks(int me,const pair<int,int>*p,int np,i64 k){for(int i=0;i<np&&ok;i++){const i64 m=MS(OGS[p[i].first].n,p[i].second);multi(me,p[i].first,p[i].second,k%m);k/=m;}}
  void multi(int me,int og,int c,i64 r){while(c>0&&ok){i64 lo=0,hi=OGS[og].n-1;while(lo<hi){const i64 md=(lo+hi+1)/2;if(MS(md,c)<=r)lo=md;else hi=md-1;}opt(me,og,lo);r-=MS(lo,c);c--;}}
  void path(int x,int y,const GP&g,i64 k){int p=x,m=g.m0;for(int i=0;i<g.k;i++){const array<int,3> v=GN[g.off+i];const i64 n=AGS[v[1]].n;const int me=node(v[0],0);edge(p,me,m);att(me,v[1],k%n);k/=n;p=me;m=v[2];if(!ok)return;}edge(p,y,m);}};
static u64 canon(const Quiver&q){u64 c[MXN],d[MXN];for(int i=0;i<q.n;i++)c[i]=mix(q.t[i]*1000+q.f[i]+q.col[i]*1000000+(MODE?q.lab[i]*2000000:0));for(int r=0;r<14;r++){for(int i=0;i<q.n;i++)d[i]=mix(c[i]*3+1);for(int i=0;i<q.ne;i++){const int ek=q.e[i].k==3?2:q.e[i].k==5?4:q.e[i].k;d[q.e[i].a]+=mix(c[q.e[i].b]*5+ek+7);d[q.e[i].b]+=mix(c[q.e[i].a]*5+ek+7);}for(int i=0;i<q.n;i++)c[i]=mix(d[i]);}u64 s=0;for(int i=0;i<q.n;i++)s+=mix(c[i]);return mix(s+q.n+100*q.ne);}
static vector<u64> SEEN;static double TP=0;static vector<Quiver> BQ;static vector<string> OUT;static Stat ST;static i64 NG=0,NU=0;
static void flush(){vector<Quiver> Q;Q.swap(BQ);i64 a=0,b=0,c=0,d=0;
  #pragma omp parallel reduction(+:a,b,c,d)
  {Stat st;vector<string> loc;
    #pragma omp for schedule(dynamic,64)
    for(size_t i=0;i<Q.size();i++)if(!late){test(Q[i],st,loc);if((i&63)==0&&omp_get_wtime()-T0>TL)late=true;}
    a+=st.ev;b+=st.good;c+=st.p2;d+=st.p4;
    #pragma omp critical(o)
    for(auto&s:loc)OUT.push_back(s);}
  ST.ev+=a;ST.good+=b;ST.p2+=c;ST.p4+=d;}
// ---- gr=1: branches of the root with the same exponents and coefficients at the fluxes that can change the t^2 coefficient of the whole quiver form a coarse group.  Branches that cannot occur in a quiver with the right t^2 coefficient are left out ----
struct CG{i64 n;int w;signed char po;int off,k;};static Chunk<CG> CGS;static Chunk<int> CGM;struct CI{vector<int> L;vector<i32> mn,mn1;vector<i16> c2,B,C;vector<char> po;};static deque<CI> CIS;static vector<vector<int>> CX;static i32 MINB=0;static size_t NCG=0;
static const CI& grpC(int t,int i){if(CX[t].empty())CX[t].assign(OPT[t].size(),-1);if(CX[t][i]>=0)return CIS[CX[t][i]];const vector<int>&L=grpO(t,i);CX[t][i]=CIS.size();CIS.push_back({});CI&ci=CIS.back();const int n0=pt(t,0).n,n1=pt(t,1).n,nn=n0+n1;
  static vector<vector<i32>> CAPB;if(CAPB.empty())CAPB.resize(net);auto&cap=CAPB[t];if(cap.empty()){cap.assign(nn,0);for(int x=0;x<nn;x++)cap[x]=max(1,4-node0(t,x>=n0,x>=n0?x-n0:x,0).B+1);}
  unordered_map<string,int> ix;string key;struct Tm{CG g;vector<int> m;};vector<Tm> Q;ci.mn.assign(n0,INF);
  for(int og:L){const OG&G=OGS[og];if(!G.h)continue;const P8*w=PW[t].at(G.w);if(w[0].B!=0||w[0].c0!=1||w[0].c1!=0||w[0].c2>AMAX)continue;key.assign((const char*)&w[0].c2,2);key.push_back((char)G.po);
    for(int x=1;x<nn;x++){MINB=min(MINB,(i32)w[x].B);const i16 b=w[x].B>=cap[x]?(i16)cap[x]:w[x].B,c=w[x].B>=cap[x]?(i16)0:w[x].c0;key.append((const char*)&b,2);key.append((const char*)&c,2);}
    for(int x=0;x<n0;x++)ci.mn[x]=min(ci.mn[x],(i32)w[x].B);auto q=ix.emplace(key,(int)Q.size());if(q.second){Tm z;z.g={0,G.w,G.po,0,0};Q.push_back(z);}Tm&z=Q[q.first->second];z.g.n+=G.n;z.m.push_back(og);}
  stable_sort(Q.begin(),Q.end(),[&](const Tm&a,const Tm&b){return PW[t].at(a.g.w)[0].c2<PW[t].at(b.g.w)[0].c2;});for(auto&z:Q){z.g.off=CGM.size();z.g.k=z.m.size();for(int og:z.m)CGM.push_back(og);ci.L.push_back(CGS.size());CGS.push_back(z.g);}NCG+=Q.size();const size_t m=ci.L.size();ci.c2.resize(m);ci.po.resize(m);ci.B.resize(m*nn);ci.C.resize(m*nn);ci.mn1.assign(n1,INF);for(size_t c=0;c<m;c++){const CG&g=CGS[ci.L[c]];const P8*w=PW[t].at(g.w);ci.c2[c]=w[0].c2;ci.po[c]=g.po;for(int x=0;x<nn;x++){ci.B[x*m+c]=w[x].B;ci.C[x*m+c]=w[x].c0;if(x>=n0)ci.mn1[x-n0]=min(ci.mn1[x-n0],(i32)w[x].B);}}
  return ci;}
static void cmem(int cg,i64 k,int&og,i64&kk){const CG&g=CGS[cg];for(int j=0;;j++){og=CGM[g.off+j];const i64 n=OGS[og].n;if(k<n){kk=k;return;}k-=n;}}
// ---- values of the branches through t^4 as functions of the flux of the root; exponents doubled ----
struct P5{i16 B;unsigned short c[5];};struct W5{i32 B;i64 c[5];};static const i16 FAR5=30000;
static inline void add5(W5&a,const W5&b){if(b.B>=FAR5)return;if(a.B>=FAR5){a=b;return;}const int d=b.B-a.B;if(d&1){a.B=-20001;return;}if(d>=0){for(int j=d/2;j<5;j++)a.c[j]+=b.c[j-d/2];}else{W5 r=b;for(int j=-d/2;j<5;j++)r.c[j]+=a.c[j+d/2];a=r;}}
static inline W5 mul5(const W5&a,const W5&b){W5 r;if(a.B>=FAR5||b.B>=FAR5){r.B=FAR5;for(i64&x:r.c)x=0;return r;}r.B=a.B+b.B;for(int j=0;j<5;j++){i64 s=0;for(int i=0;i<=j;i++)s+=a.c[i]*b.c[j-i];r.c[j]=min<i64>(s,1000000);}return r;}
static const Pts& pt4(int t,int c){return pts(1,ty[t].ev,ty[t].c?0:1,ty[t].c==2?c:0);}
static W5 root5(int t,int c,int x,int f){const Pts&A=pt4(t,c);const Val&v=A.P[x];return{2*v.B+f*A.F[x],{v.c0,v.c1,v.c2,v.c3,v.c4}};}
static void branch5(const QB&Q,int xb,P5*out){const Quiver&q=Q.q;const int n=q.n;static vector<vector<W5>> cur;if((int)cur.size()<n)cur.resize(n);static int par_[40],pe[40];for(int i=0;i<q.ne;i++){par_[q.e[i].b]=q.e[i].a;pe[q.e[i].b]=i;}
  for(int c=0;c<2;c++){const Pts*P[MXN];char sh[MXN];for(int v=0;v<n;v++){sh[v]=c?q.lab[v]:0;P[v]=&pts(1,q.t[v],q.col[v],sh[v]);cur[v].resize(P[v]->n);for(int x=0;x<P[v]->n;x++){const Val&z=P[v]->P[x];if(v)cur[v][x]={2*z.B+q.f[v]*P[v]->F[x],{z.c0,z.c1,z.c2,z.c3,z.c4}};else cur[v][x]={(q.f[0]-xb)*P[0]->F[x],{1,0,0,0,0}};}}
    for(int v=n-1;v>0;v--){const int p=par_[v],k=q.e[pe[v]].k,s=KD[k]==2?sh[v]:sh[p],nv=P[v]->n;const i16*M=edgeM(1,k,q.col[p],s,q.t[p],q.t[v]).data();for(int y=0;y<P[p]->n;y++){W5 r;r.B=FAR5;for(i64&z:r.c)z=0;for(int x=0;x<nv;x++){W5 z=cur[v][x];z.B+=2*M[(size_t)y*nv+x];add5(r,z);}cur[p][y]=mul5(cur[p][y],r);}}
    for(int y=0;y<P[0]->n;y++,out++){const W5&z=cur[0][y];out->B=(i16)max(-30000,min(z.B,(i32)FAR5));for(int j=0;j<5;j++)out->c[j]=(unsigned short)min<i64>(z.c[j],65535);}}}
struct Blk{int n=0,len=0;vector<P5> v;vector<char> half;vector<i16> mn;};static unordered_map<int,unique_ptr<Blk>> BL5;static size_t B5=0,B5MAX=1000000000;static i64 NW5=0;
static const Blk& blk(int t,int cg){auto it=BL5.find(cg);if(it!=BL5.end())return *it->second;auto b=make_unique<Blk>();const CG&g=CGS[cg];const int len=pt4(t,0).n+pt4(t,1).n;b->n=(int)g.n;b->len=len;b->v.resize((size_t)g.n*len);b->half.resize(g.n);b->mn.assign(len,FAR5);size_t j=0;
  for(int z=0;z<g.k;z++){const int og=CGM[g.off+z];for(i64 k=0;k<OGS[og].n;k++,j++){QB Q;const int r=Q.node(t,0);Q.opt(r,og,k);if(!Q.ok){puts("branch with too many nodes");exit(1);}P5*o=&b->v[j*len];branch5(Q,ty[t].xb,o);NW5++;char hf=0;for(int v=1;v<Q.q.n;v++)hf|=Q.q.lab[v];b->half[j]=hf;for(int x=0;x<len;x++)b->mn[x]=min(b->mn[x],o[x].B);}}
  B5+=(size_t)g.n*(len*sizeof(P5)+1);return *(BL5[cg]=move(b));}
// all quivers of a pick of coarse groups: t^3 and t^4 from the values of the branches; those that agree with a target are built and tested again by test()
static i64 NX=0,NP4=0;
static void push(const QB&Q);
static void expand(int t,int f,const vector<pair<int,int>>&pk_,const vector<int>&last){if(B5>B5MAX){BL5.clear();B5=0;}const int p0=pt4(t,0).n,p1=pt4(t,1).n,len=p0+p1;static vector<pair<int,int>> sl;sl.clear();
  for(auto&p:pk_)for(int j=0;j<p.second;j++)sl.push_back({p.first,j});const int nr=sl.size();static vector<const Blk*> bk,bl;bk.clear();bl.clear();for(int i=0;i<nr;i++)bk.push_back(&blk(t,sl[i].first));for(int g:last)bl.push_back(&blk(t,g));
  // sl: the branches that are chosen first; then one more branch out of the groups in last, if there are any
  const bool two=!last.empty();const int ns=nr;static vector<vector<i32>> mr;if((int)mr.size()<ns+1)mr.resize(ns+1);mr[ns].assign(len,0);if(two){for(i32&x:mr[ns])x=FAR5;for(auto*b:bl)for(int x=0;x<len;x++)mr[ns][x]=min(mr[ns][x],(i32)b->mn[x]);}for(int i=ns-1;i>=0;i--){mr[i].assign(len,0);for(int x=0;x<len;x++)mr[i][x]=mr[i+1][x]+bk[i]->mn[x];}
  struct Pt{int x;W5 v;};static vector<vector<Pt>> A;if((int)A.size()<ns+1)A.resize(ns+1);A[0].clear();for(int x=0;x<len;x++){const W5 v=root5(t,x>=p0,x>=p0?x-p0:x,f+ty[t].xb);if(v.B+mr[0][x]<=8)A[0].push_back({x,v});}static vector<int> id;id.assign(ns+1,0);const bool rh=ty[t].c==2;
  auto check=[&](const i64 (*T)[5],bool half)->bool{if(T[0][0]!=1||T[0][1])return false;if(half&&(T[1][0]||T[1][1]))return false;for(auto&q:TT)if(half?T[0][2]+T[1][2]==q.t2&&T[0][3]+T[1][3]==q.t3&&T[0][4]+T[1][4]==q.t4:T[0][2]==q.t2&&T[0][3]==q.t3&&T[0][4]==q.t4)return true;return false;};
  auto found=[&](int lg,int k){NP4++;QB Q;const int r=Q.node(t,f);int og;i64 kk;for(int s=0;s<ns;s++){cmem(sl[s].first,id[s],og,kk);Q.opt(r,og,kk);}if(lg>=0){cmem(lg,k,og,kk);Q.opt(r,og,kk);}push(Q);};
  function<void(int,bool)> rec=[&](int i,bool hf){
    if(i==ns){if(!two){NX++;i64 T[2][5]={{0}};for(auto&a:A[i]){if(a.v.B>8)continue;if(a.v.B<0||(a.v.B&1)){if(a.x<p0)return;T[1][0]++;continue;}for(int e=a.v.B/2;e<5;e++)T[a.x>=p0][e]+=a.v.c[e-a.v.B/2];}if(check(T,rh||hf))found(-1,0);return;}
      const auto&AA=A[i];for(size_t g=0;g<bl.size();g++){const Blk&b=*bl[g];NX+=b.n;const P5*w=b.v.data();for(int k=0;k<b.n;k++,w+=len){i64 T[2][5]={{0}};bool bad=false;for(auto&a:AA){const P5&u=w[a.x];const int B2=a.v.B+u.B;if(B2>8)continue;if(B2<0||(B2&1)){if(a.x>=p0){T[1][0]++;continue;}bad=true;break;}i64*o=T[a.x>=p0];const int h=B2/2;for(int e=h;e<5;e++){i64 s=0;for(int j=0;j<=e-h;j++)s+=a.v.c[j]*u.c[e-h-j];o[e]+=s;}}
          if(!bad&&check(T,rh||hf||b.half[k]))found(last[g],k);}}
      return;}
    const Blk&b=*bk[i];const int top=sl[i].second?id[i-1]+1:b.n;for(int k=0;k<top;k++){id[i]=k;const P5*w=&b.v[(size_t)k*len];auto&N=A[i+1];N.clear();for(auto&a:A[i]){const P5&u=w[a.x];if(a.v.B+u.B+mr[i+1][a.x]>8)continue;W5 z;z.B=u.B;for(int j=0;j<5;j++)z.c[j]=u.c[j];N.push_back({a.x,mul5(a.v,z)});}rec(i+1,hf||b.half[k]);}};
  rec(0,false);over();}
// all quivers with root t and attachment k that have the right t^2 coefficient: the largest branch is chosen last, all its coarse groups are tested together
static int SLN=1,SLJ=0,SLI=1,NPR=0;static vector<int> SLL;struct Part{i64 id;B a;i64 np=0,ne=0;double s=0;};
static void streamG2(int t,vector<Part>&K){const int n0=pt(t,0).n,n1=pt(t,1).n,nn=n0+n1;vector<pair<int,int>> pick;vector<vector<V>> S(1,vector<V>(nn,V{0,1,0}));vector<V> A1(n1);const CI*F=nullptr;int FI=0,fpos=-1;static vector<i32> E4,F4;static vector<i32> bad,bad1;vector<int> good;
  function<void(int,int,int,int,int)> rec=[&](int rc,int d,int mi,int mc,int po){if(late||over())return;const B r=CL[t].b[rc];
    if(r.R==0){const u64 q=pk(r);for(auto&bx:BOXES[t])if(pk(bx.second)==q){const int f=bx.first+ty[t].xb,c2=S[d][0].c2+node0(t,0,0,f).c2,m=F->L.size(),c0=max(fpos,0),c1=c2>AMAX?0:upper_bound(F->c2.begin(),F->c2.end(),(i16)(AMAX-c2))-F->c2.begin();const int M=c1-c0;if(M<=0||!n1)continue;NEV+=M;
        if((int)E4.size()<M){E4.resize(M);F4.resize(M);bad.resize(M);bad1.resize(M);}i32*e4=E4.data(),*f4=F4.data(),*b0=bad.data(),*b1=bad1.data();const i16*q2=&F->c2[c0];for(int c=0;c<M;c++){e4[c]=c2+q2[c];f4[c]=0;b0[c]=0;b1[c]=0;}
        if(ty[t].c==2)for(int c=0;c<M;c++)b0[c]=(po+F->po[c0+c]+f)&1;
        for(int x=1;x<n0;x++){const V z=mul2(node0(t,0,x,f),S[d][x]);const i32 zB=z.B,zc=z.c0;if(zB+F->mn[x]>4)continue;const i16*B_=&F->B[(size_t)x*m+c0],*C_=&F->C[(size_t)x*m+c0];for(int c=0;c<M;c++){const i32 b=zB+B_[c];b0[c]|=b<4;e4[c]+=b==4?zc*C_[c]:0;}}
        i32 z0=99;for(int x=0;x<n1;x++){const V z=mul2(node0(t,1,x,f),S[d][n0+x]);const i32 zB=z.B,zc=z.c0;if(!x)z0=zB;if(zB+F->mn1[x]>4)continue;const i16*B_=&F->B[(size_t)(n0+x)*m+c0],*C_=&F->C[(size_t)(n0+x)*m+c0];for(int c=0;c<M;c++){const i32 b=zB+B_[c];b1[c]|=b<4;f4[c]+=b==4?zc*C_[c]:0;}}
        good.clear();const i16*Bz=&F->B[(size_t)n0*m+c0];for(int c=0;c<M;c++){if(b0[c]||e4[c]>AMAX||e4[c]<0)continue;if(z0+Bz[c]==0){if(T2F[e4[c]])good.push_back(c0+c);}else if(!b1[c]&&f4[c]>=0&&e4[c]+f4[c]<=AMAX&&T2F[e4[c]+f4[c]])good.push_back(c0+c);}
        if(good.empty())continue;i64 M0=1;for(auto&p:pick)M0*=MS(CGS[p.first].n,p.second);i64 M1=0;size_t j=0;
        if(good[0]==fpos){j=1;i64 Mx=1;pick[0].second++;for(auto&p:pick)Mx*=MS(CGS[p.first].n,p.second);NP2+=Mx;static const vector<int> none;expand(t,bx.first,pick,none);pick[0].second--;if(late)return;}
        for(size_t g=j;g<good.size();g++){good[g]=F->L[good[g]];M1+=CGS[good[g]].n;}good.erase(good.begin(),good.begin()+j);NP2+=M0*M1;if(!good.empty())expand(t,bx.first,pick,good);if(late)return;}
      return;}
    if((int)S.size()<=d+1)S.push_back(vector<V>(nn));const vector<pair<int,int>>&SU=succ(t,rc);
    for(auto se=lower_bound(SU.begin(),SU.end(),mi,[](const pair<int,int>&a,int v){return a.first>v;});se!=SU.end();++se){const int i=se->first,yc=se->second;const CI&ci=grpC(t,i);const vector<int>&L=ci.L;if(late)return;const int top=i==mi?min(mc,(int)L.size()-1):(int)L.size()-1;
      for(int c=0;c<=top;c++){const int cg=L[c];if(S[d][0].c2+ci.c2[c]>AMAX)break;const P8*w=PW[t].at(CGS[cg].w);for(int x=0;x<nn;x++)S[d+1][x]=mul2(S[d][x],up(w[x]));const bool same=d&&pick.back().first==cg;if(same)pick.back().second++;else pick.push_back({cg,1});if(!d)fpos=i==FI?c:-1;
        rec(yc,d+1,i,c,po+CGS[cg].po);if(same)pick.back().second--;else pick.pop_back();if(!d)fpos=-1;if(late)return;}}};
  // all parts K of the search with this root together: one largest branch after the other, for each of them all parts.  Slice SLJ of SLN: SLI contiguous ranges of the largest branches
  struct Tr{int i,p;B r;};vector<Tr> W;for(int p=0;p<(int)K.size();p++)for(auto&x:succ(t,cls(t,K[p].a)))W.push_back({x.first,p,CL[t].b[x.second]});   // r: what is left for the other branches; forget() drops the numbers of the classes
  stable_sort(W.begin(),W.end(),[](const Tr&a,const Tr&b){return a.i>b.i;});
  for(size_t a=0,b;a<W.size();a=b){for(b=a;b<W.size()&&W[b].i==W[a].i;b++);if((i64)((__int128)a*SLN*SLI/W.size())%SLN!=SLJ)continue;if(LIMG&&memGB()>LIMG){forget();NFG++;}FI=W[a].i;F=&grpC(t,FI);if(F->L.empty())continue;
    for(size_t c=a;c<b;c++){Part&p=K[W[c].p];const i64 n0_=NP2,e0=NEV;const double t0=omp_get_wtime();fpos=-1;rec(cls(t,W[c].r),0,FI,(int)F->L.size()-1,0);p.np+=NP2-n0_;p.ne+=NEV-e0;p.s+=omp_get_wtime()-t0;if(late)return;}}}
static void forget2(){CGS.clear();CGM.clear();CIS.clear();for(auto&x:CX)x.clear();BL5.clear();B5=0;NCG=0;}
static i64 NBIG=0;static void push(const QB&Q){NG++;if(!Q.ok){NBIG++;return;}bool pure=true;for(int i=0;i<Q.q.n;i++)if(ty[Q.t[i]].K!='u'||Q.q.f[i])pure=false;if(pure)return;if(SEEN.empty())SEEN.assign(1ull<<24,0);u64 hv=canon(Q.q);if(!hv)hv=1;u64&hs=SEEN[(hv*0x9E3779B97F4A7C15ull)>>40];if(hs==hv)return;hs=hv;NU++;BQ.push_back(Q.q);if(BQ.size()>=20000){flush();if(omp_get_wtime()-TP>30){TP=omp_get_wtime();printf("  %lld quivers built, %lld tested, %lld good, %lld agree through t^4, %.0fs\n",(long long)NG,(long long)NU,(long long)ST.good,(long long)ST.p4,TP-T0);fflush(stdout);}}}

// exact number of trees of every class by generating functions (no enumeration)
struct Num{vector<int> base;vector<double> v;};
static inline double* slot(const Grp&G,Num&N,int w,int h){if(!G.has(w,h))return nullptr;const size_t j=(size_t)h*WW+(w>>6);return &N.v[N.base[j]+__builtin_popcountll(G.m[j]&((1ull<<(w&63))-1))];}
static vector<vector<vector<Num>>> NM_;static vector<vector<double>> NB;
static void countDP(int half){NM_.assign(net,{});NB.assign(net,{});for(int t=0;t<net;t++){NM_[t].resize(D);NB[t].assign(OPT[t].size(),0);for(int R=0;R<D;R++){NM_[t][R].resize(AT[t].g[R].size());for(size_t i=0;i<AT[t].g[R].size();i++){const Grp&G=AT[t].g[R][i];Num&N=NM_[t][R][i];N.base.resize(G.m.size());int c=0;for(size_t j=0;j<G.m.size();j++){N.base[j]=c;c+=__builtin_popcountll(G.m[j]);}N.v.assign(c,0);}}
    for(auto&x:BOXES[t]){const Grp*G=AT[t].find(x.second);if(!G)continue;Num&N=NM_[t][0][G-&AT[t].g[0][0]];if(double*p=slot(*G,N,x.second.w,x.second.h))*p+=1;}}
  vector<size_t> pos(net,0);
  for(int rho=1;rho<=half;rho++){
    #pragma omp parallel for schedule(dynamic,1)
    for(int t=0;t<net;t++){ATab&T=AT[t];size_t first=pos[t],last=first;while(last<OPT[t].size()&&OPT[t][last].R==rho)last++;pos[t]=last;if(first==last)continue;
      unordered_map<u64,int,HH> ix;for(size_t i=first;i<last;i++)ix[pk(OPT[t][i])]=i;
      for(int s=0;s<net;s++){int Ra=rho-ty[s].r;if(Ra<0)continue;for(int m=1;m<=MM;m++){if(!eok(t,s,m))continue;const Fl f=fle(t,s,m);if(!f.ok)continue;const int g=giv(t,s,m),gb=giv(s,t,m);for(const B&a:AT[s].v[Ra]){int W=g+a.w,e=W-ty[s].need;if(e<0||!par(s,W)||a.h+e*ty[s].hd>H4)continue;
            B b=a;b.h+=e*ty[s].hd;nodeB(b,s);af(b,f);b.w=gb;if(!okb(b,isab(t))||b.w>ty[t].need+(H4-b.h)/ty[t].hd)continue;auto it=ix.find(pk(b));if(it==ix.end())continue;const Grp*G=AT[s].find(a);if(!G)continue;if(double*p=slot(*G,NM_[s][Ra][G-&AT[s].g[Ra][0]],a.w,a.h))NB[t][it->second]+=*p;}}}
      for(size_t i0=first,i1;i0<last;i0=i1){const u64 kk=ATab::key(OPT[t][i0]);for(i1=i0;i1<last&&ATab::key(OPT[t][i1])==kk;i1++);B o=OPT[t][i0];o.w=o.h=0;
        bool any=false;for(size_t i=i0;i<i1;i++)any|=NB[t][i]>0;if(!any)continue;
        // targets of k copies of these options, the same for all of them
        struct Tg{int R,gi,k,to;};vector<Tg> TGS;for(int R=D-ty[t].r-rho;R>=0;R--)for(size_t gi=0;gi<T.g[R].size();gi++){if(T.g[R][gi].h1<0)continue;B y=T.g[R][gi].k;for(int k=1;R+k*rho+ty[t].r<=D;k++){y=y+o;if(y.bg==63||y.a1>A1||y.a1<0||y.ab>NAB||y.L>DL||y.R-y.L>SR)break;const Grp*G=T.find(y);if(!G||G->h1<0)continue;TGS.push_back({R,(int)gi,k,(int)(G-&T.g[y.R][0])});}}
        for(size_t i=i0;i<i1;i++){const double nb=NB[t][i];if(nb<=0)continue;const int ow=OPT[t][i].w,oh=OPT[t][i].h;double cf[32];cf[0]=1;for(int k=1;k<32;k++)cf[k]=cf[k-1]*(nb+k-1)/k;
          for(const Tg&g:TGS){const Grp&S=T.g[g.R][g.gi],&G=T.g[g.R+g.k*rho][g.to];const Num&NS=NM_[t][g.R][g.gi];Num&NT=NM_[t][g.R+g.k*rho][g.to];const int kh=g.k*oh,kw=g.k*ow;const double c=cf[g.k];
            for(int h=max(S.h0,G.h0-kh),he=min(S.h1,G.h1-kh);h<=he;h++)for(int j=0;j<WW;j++){const size_t q=(size_t)h*WW+j;u64 z=S.m[q];if(!z)continue;const double*v=&NS.v[NS.base[q]];
              const int b0=64*j+kw;for(;z;z&=z-1,v++){if(*v==0)continue;const int w=b0+__builtin_ctzll(z);if(w>=64*WW)break;const size_t j2=(size_t)(h+kh)*WW+(w>>6);const u64 mm=G.m[j2],bit=1ull<<(w&63);if(mm&bit)NT.v[NT.base[j2]+__builtin_popcountll(mm&(bit-1))]+=c**v;}}}}}}
  }
}

static set<i64> ONLYT;static int GR=0,LIST=0;   // options only=, gr=, list=
int main(int argc,char**argv){D=atoi(argv[1]);T0=omp_get_wtime();string kinds="dcbu";
  for(int i=5;i<argc;i++){string o=argv[i];auto v=[&](const char*k,int&x){string s=k;if(o.compare(0,s.size(),s)==0)x=atoi(o.c_str()+s.size());};v("rm=",RMX);v("ab=",NAB);v("abx=",ABX);v("um=",UMX);v("t1=",T1);v("a1=",A1);v("bg=",BG);v("dl=",DL);v("mode=",MODE);v("cnt=",CNT);int gm=0;v("gm=",gm);if(gm)GMAX=(size_t)gm*1000000;v("mm=",MM);v("cap=",CAPM);v("cy=",CY);v("part=",PART);v("np=",NPT);int tl=0;v("tl=",tl);if(tl)TL=tl;v("gr=",GR);v("ns=",SLN);v("sl=",SLJ);v("il=",SLI);v("pr=",NPR);if(o.compare(0,3,"sl=")==0){istringstream q(o.substr(3));string x;while(getline(q,x,',')){const size_t p=x.find('-');const int a=atoi(x.c_str()),b=p==string::npos?a:atoi(x.c_str()+p+1);for(int k=a;k<=b;k++)SLL.push_back(k);}}v("list=",LIST);if(o.compare(0,5,"only=")==0){istringstream q(o.substr(5));string x;while(getline(q,x,',')){const size_t p=x.find('-');const i64 a=atoll(x.c_str()),b=p==string::npos?a:atoll(x.c_str()+p+1);for(i64 k=a;k<=b;k++)ONLYT.insert(k);}}if(o.substr(0,2)=="t=")kinds=o.substr(2);}
  if(NPR)omp_set_num_threads(1);   // a forked process cannot use the threads of its parent
  MODE=3;vector<vector<int>> sets;NAB=0;{ifstream f(argv[2]);string line;while(getline(f,line)){istringstream q(line);string nm;int df,d,h,t,a,x,y,ab;if(!(q>>nm>>df>>d>>h>>t>>a>>x>>y>>ab)||df!=D)continue;vector<int> v;if(x)v.push_back(x);if(y)v.push_back(y);sort(v.begin(),v.end());sets.push_back(v);Case c;c.name=nm;c.DL=2*D-d;c.h=4*h;c.t1=t;c.a1=a;c.ab=ab;CS.push_back(c);}}
  FS.push_back({});for(auto&v:sets){for(int x:v)if(fid({x})==63)FS.push_back({x});if(fid(v)==63)FS.push_back(v);}if(FS.size()>60||CS.empty()){puts("no cases or too many flavour factors");return 1;}
  for(int a=0;a<64;a++)for(int b=0;b<64;b++){ADDT[a][b]=DIFT[a][b]=63;if(a>=(int)FS.size()||b>=(int)FS.size())continue;vector<int> v=FS[a];v.insert(v.end(),FS[b].begin(),FS[b].end());ADDT[a][b]=fid(v);v=FS[a];bool ok=true;for(int x:FS[b]){auto it=find(v.begin(),v.end(),x);if(it==v.end()){ok=false;break;}v.erase(it);}if(ok)DIFT[a][b]=fid(v);}
  H4=T1=A1=0;for(size_t i=0;i<CS.size();i++){Case&c=CS[i];c.bg=fid(sets[i]);DL=max(DL,c.DL);SR=max(SR,D-c.DL);H4=max(H4,c.h);T1=max(T1,c.t1);A1=max(A1,c.a1);NAB=max(NAB,c.ab);auto q=CIX.emplace(cix(c.DL,c.h,c.t1,c.a1,c.bg),(int)i);if(!q.second){Case&e=CS[q.first->second];e.name+=","+c.name;e.ab=max(e.ab,c.ab);c.DL=-1;}}
  if(H4>255||T1>6||A1>7||DL>31||D>31){puts("out of range");return 1;}CAP.assign(capi(2,0,0,0,0,0),-1);
  for(auto&c:CS)if(c.DL>0)for(int x=0;x<(c.ab>5?2:1);x++)for(size_t b=0;b<FS.size();b++)if(DIFT[c.bg][b]!=63)for(int a=0;a<=c.a1;a++)for(int t=0;t<=c.t1+1;t++)for(int S=0;S<=D-c.DL;S++)for(int L=0;L<=c.DL;L++){short&v=CAP[capi(x,b,a,t,S,L)];v=max<int>(v,c.h);}

  {ifstream f(argv[3]);string line;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);T3 t;i64 one;s>>t.name>>one>>t.t2>>t.t3>>t.t4;TT.push_back(t);AMAX=max(AMAX,t.t2);T23.insert({t.t2,t.t3});T2S.insert(t.t2);}}
  for(int n=0;n<=5;n++)initsub(n);
  auto addT=[&](char T,int r){char b=bs(T);int need=b=='d'?4*r-2:b=='c'?4*r+2:2*r;TI[{T,r}]=TY.size();TY.push_back({T,r,need,string(1,T)+to_string(r)});};
  for(char T:string("dcueahEA"))for(int r=1;r<=RMX;r++)addT(T,r);nt=TY.size();
  for(int L=0;L<2;L++){PT[L].resize(nt*4);PR[L]=vector<atomic<int>>(nt*4);for(auto&x:PR[L])x=0;EM[L]=vector<atomic<vector<i16>*>>((size_t)4*NK*nt*nt);for(auto&x:EM[L])x=nullptr;}
  // node types: name, group (c Sp, o SO, u U), loops: hypermultiplets in the traceless antisymmetric (e E: Sp) or in the adjoint representation (a A: U, h: SO(2r), k K: Sp, l: SO(2r+1)); one loop gives su(2), two give sp(2)=so(5)
  for(int col=0;col<(MODE?3:2);col++)for(char T:kinds)for(int r=1;r<=RMX&&r<=(col?DL:SR);r++){int R2=2*r,nl=strchr("eahkl",T)?1:strchr("EAK",T)?2:0;if(r==1&&strchr("deEaAh",T))continue;bool U=strchr("uaA",T)!=nullptr;if(U&&r>UMX)continue;if(nl==2&&(fid({5})==63||!col))continue;if(nl==1&&A1<(col?1:2))continue;
    ET x;x.T=T;x.r=r;x.N=r;x.K=U?'u':strchr("dbhl",T)?'o':'c';x.odd=T=='b'||T=='l';x.dim=R2+x.odd;x.c=col;x.mu=col?1:2;x.la=nl==1?x.mu:0;x.lb=nl==2?fid({5}):0;int G=U?r*r:x.K=='o'&&!x.odd?r*(R2-1):r*(R2+1),L=nl*(strchr("eE",T)?r*(R2-1)-1:U?r*r-1:G);
    // 2 Delta of the flux (1,0,..,0) without matter from edges and boxes
    int v=U?-2*(r-1)+nl*2*(r-1):x.K=='o'?-4*(r-1)-(x.odd?2:0)+nl*(4*(r-1)+(x.odd?2:0)):-4*(r-1)-4+nl*(4*(r-1)+(strchr("kK",T)?4:0));x.need=2-v;if(x.need<0)x.need=0;x.off=(4*(L-G)+x.dim*x.need)*x.mu;x.hd=x.dim*x.mu;
    char ev=nl==0?(T=='b'?'c':T):U?(nl==1?'a':'A'):T=='h'?'h':r==1?'c':(nl==1?'e':'E');x.xb=T=='b'?2:nl*(strchr("kK",T)?4:0)+(T=='l'?4:0);x.ev=TI[{ev,r}];ty.push_back(x);}net=ty.size();
  BOXES.resize(net);for(int t=0;t<net;t++)for(int f=0;f*ty[t].hd<=H4;f++){if(so_(t)&&(f&1))continue;Fl z=flb(t,f);if(!z.ok)continue;B b;b.w=f;b.h=f*ty[t].hd;af(b,z);if(okb(b,isab(t)))BOXES[t].push_back({f,b});}
  const int half=D/2;for(int c=0;c<=CY&&!late;c++){if(c){vector<Arcs> L(net);
      #pragma omp parallel for schedule(dynamic,1)
      for(int t=0;t<net;t++){arcs(t,half,false,c-1,L[t]);prune(L[t],t);}
      if(late)break;LA.swap(L);}
    buildAT(half,c);size_t na=0,no=0;size_t ng=0;for(int t=0;t<net;t++){na+=AT[t].size();no+=OPT[t].size();for(auto&x:AT[t].g)ng+=x.size();}printf("up to %d loops: classes of attachments %zu in %zu groups, of branches %zu, %lld steps, %.1fs\n",c,na,ng,no,(long long)NSH,omp_get_wtime()-T0);fflush(stdout);}
  AM.assign(net,{});OX.resize(net);PW.resize(net);PN.resize(net);CL.resize(net);for(int t=0;t<net;t++){OX[t].assign(OPT[t].size(),-1);PW[t].len=PN[t].len=pt(t,0).n+pt(t,1).n;if(pt(t,0).n>MP||pt(t,1).n>MP){printf("too many points\n");return 1;}
    for(size_t i=0,j;i<OPT[t].size();i=j){for(j=i;j<OPT[t].size()&&OPT[t][j].R==OPT[t][i].R&&ATab::key(OPT[t][j])==ATab::key(OPT[t][i]);j++);CL[t].og.push_back({(int)i,(int)j,0});}}
  if(net>=250){printf("too many node types\n");return 1;}
  T2F.assign(AMAX+1,0);for(i64 x:T2S)T2F[x]=1;
  auto fin=[&](const B&b)->int{if(b.R!=D||b.bg==63||b.t1<0||b.a1<0||b.h<0||b.cy>CY)return -1;auto it=CIX.find(cix(b.L,b.h,b.t1,b.a1,b.bg));return it==CIX.end()||b.ab>CS[it->second].ab||(ABX&&b.ab!=CS[it->second].ab)?-1:it->second;};
  auto stat=[&](){{long a=0,b=0;FILE*f=fopen("/proc/self/statm","r");if(f){if(fscanf(f,"%ld %ld",&a,&b)!=2)b=0;fclose(f);}printf("  memory %.2f GB\n",b*4096/1e9);}size_t mw=0,mn=0;for(int t=0;t<net;t++){mw+=PW[t].n;mn+=PN[t].n;}printf("  groups: %zu of branches, %zu of attachments, %zu paths, %zu sources; %zu and %zu different values; %lld evaluated\n",OGS.size(),AGS.size(),GPS.size(),GNUM,mw,mn,(long long)NEV);};
  i64 cnt[4]={0,0,0,0};const double M0=memGB();int NF=0;if(CAPM)LIMG=CAPM==1?0.001:max(CAPM/10.0,M0+0.5);
  if(LIST)countDP(half);
  string outf=argv[4];
  if(NPR){   // pr=NP: at most NP processes at a time, one for every slice, share the tables made so far; log and output of slice j in out_sj.log and out_sj
    if(SLL.empty())for(int j=0;j<SLN;j++)SLL.push_back(j);int run=0,bad=0,st=0;fflush(stdout);bool child=false;
    for(int j:SLL){if(run>=NPR){if(wait(&st)>0){run--;bad+=st!=0;}}const pid_t q=fork();if(q<0){puts("fork failed");return 1;}if(!q){SLJ=j;outf+="_s"+to_string(j);if(!freopen((outf+".log").c_str(),"w",stdout))return 1;T0=TP=omp_get_wtime();child=true;break;}run++;}
    if(!child){while(run-->0)if(wait(&st)>0)bad+=st!=0;printf("%zu slices, %d without a result, %.1fs\n",SLL.size(),bad,omp_get_wtime()-T0);return bad!=0;}}
  i64 task=0;for(int t=0;t<net&&!late;t++){int R=D-ty[t].r;if(R<0||R>=D)continue;vector<B> RL;vector<Part> KP;AT[t].list(R,RL);for(const B&a:RL){int e=a.w-ty[t].need;if(e<0||!par(t,a.w))continue;B b=a;nodeB(b,t);b.h+=e*ty[t].hd;const int cs=fin(b);if(cs<0)continue;const i64 me=task++;if(LIST){const Grp*G=AT[t].find(a);const double*p=G?slot(*G,NM_[t][a.R][G-&AT[t].g[a.R][0]],a.w,a.h):nullptr;const double nn=p?*p:0;cnt[0]+=(i64)nn;CS[cs].n[0]+=(i64)nn;printf("  task %lld root %s w %d h %d: %.0f trees\n",(long long)me,TY[ty[t].ev].name.c_str(),(int)a.w,(int)a.h,nn);continue;}if(!ONLYT.empty()&&!ONLYT.count(me))continue;if(me%NPT!=PART)continue;if(GR){Part p;p.id=me;p.a=a;KP.push_back(p);continue;}const double tk0=omp_get_wtime();const i64 np0=NP2,ne0=NEV;i64 c=0;if(CAPM&&(CAPM==1||memGB()>max(CAPM/10.0,M0+0.5))){forget();NF++;}
{streamG(t,a,c,[&](int bf,const vector<pair<int,int>>&ch){i64 M=1;for(auto&p:ch)M*=MS(OGS[p.first].n,p.second);NP2+=M;for(i64 k=0;k<M&&!late;k++){QB Q;int r=Q.node(t,bf);Q.picks(r,ch.data(),ch.size(),k);push(Q);if((k&255)==0)over();}});}
      cnt[(int)a.cy]+=c;CS[cs].n[(int)a.cy]+=c;printf("  task %lld%s root %s w %d h %d: %lld trees, %lld with the right t^2, %lld evaluated, %.0fs\n",(long long)me,late?" NOT FINISHED":"",TY[ty[t].ev].name.c_str(),(int)a.w,(int)a.h,(long long)c,(long long)(NP2-np0),(long long)(NEV-ne0),omp_get_wtime()-tk0);fflush(stdout);if(omp_get_wtime()-TP>30){TP=omp_get_wtime();printf("  %lld trees, %lld with a loop in a branch, %lld with the right t^2, %.0fs\n",(long long)cnt[0],(long long)cnt[1],(long long)NP2,TP-T0);stat();fflush(stdout);}if(over())break;}
    if(KP.size()){if(CX.empty())CX.resize(net);streamG2(t,KP);for(auto&p:KP)printf("  task %lld%s root %s w %d h %d: 0 trees, %lld with the right t^2, %lld evaluated, %.0fs\n",(long long)p.id,late?" NOT FINISHED":"",TY[ty[t].ev].name.c_str(),(int)p.a.w,(int)p.a.h,(long long)p.np,(long long)p.ne,p.s);fflush(stdout);}}
  if(NF+NFG)printf("groups thrown away %d times\n",NF+NFG);if(GR)printf("  right t^2 %lld, expanded %lld, right t^4 %lld, values of branches %lld, coarse groups %zu, smallest exponent %d\n",(long long)NP2,(long long)NX,(long long)NP4,(long long)NW5,NCG,MINB);printf("%srooted at a node: %lld + %lld + %lld, different %lld, %.1fs\n",late?"NOT FINISHED ":"",(long long)cnt[0],(long long)cnt[1],(long long)cnt[2],(long long)NU,omp_get_wtime()-T0);stat();fflush(stdout);
  // rooted at a cycle: X of the smallest type on the cycle, both arcs from X to Y have at most half of the remaining rank
  struct PG{vector<P8> M[2];bool h,direct;int pX,pY;i64 n=0;vector<int> src;};
  double TA=0,TB=0,TW=0;if(CY)for(int tX=0;tX<net&&!late;tX++){if(ty[tX].r>D-2)continue;const double ta0=omp_get_wtime();Arcs Z;arcs(tX,(D-ty[tX].r)/2,true,CY-1,Z);if(late)break;TA+=omp_get_wtime()-ta0;vector<vector<int>> LY(net);for(size_t i=0;i<Z.F.size();i++)LY[Z.F[i].s].push_back(i);
    struct En{int S;B a,b;};auto ends=[&](int t){vector<En> E;for(int R=0;R+ty[t].r<D;R++){vector<B> RL;AT[t].list(R,RL);for(const B&a:RL){if(a.cy>CY-1)continue;B b=a;nodeB(b,t);b.w=0;for(int W=max(ty[t].need,a.w+2);a.h+(W-ty[t].need)*ty[t].hd<=H4;W++){if(!par(t,W))continue;B c=b;c.h+=(W-ty[t].need)*ty[t].hd;if(okb(c,4))E.push_back({W-a.w,a,c});}}}return E;};
    // ends with the same free matter S and the same budget are taken together
    struct Un{int S;B b;vector<B> a;vector<int> A;vector<i32> mn;i64 n=0;bool done=false;};auto uni=[&](const vector<En>&E){vector<Un> U;unordered_map<u64,int,HH> ix;for(auto&e:E){const u64 k=pk(e.b)|(u64)e.S<<47;auto it=ix.find(k);int id;if(it==ix.end()){id=U.size();ix[k]=id;Un u;u.S=e.S;u.b=e.b;U.push_back(u);}else id=it->second;U[id].a.push_back(e.a);}return U;};
    auto fill=[&](int t,Un&u){if(u.done)return;u.done=true;const int n0=pt(t,0).n;u.mn.assign(n0,INF);for(auto&a:u.a){const vector<int>&A=grpA(t,a);u.A.insert(u.A.end(),A.begin(),A.end());}for(int a:u.A){const P8*p=PN[t].at(AGS[a].nv);u.n+=AGS[a].n;for(int x=0;x<n0;x++)u.mn[x]=min(u.mn[x],(i32)p[x].B);}sort(u.A.begin(),u.A.end(),[&](int a,int b){return PN[t].at(AGS[a].nv)[0].c2<PN[t].at(AGS[b].nv)[0].c2;});};
    vector<Un> EX=uni(ends(tX));
    for(int tY=tX;tY<net&&!late;tY++){auto&L=LY[tY];if(L.empty())continue;if(task++%NPT!=PART)continue;vector<Un> EY=uni(ends(tY));
      const int x0=pt(tX,0).n,x1=pt(tX,1).n,y0=pt(tY,0).n,y1=pt(tY,1).n;
      unordered_map<int,vector<PG>> CP;auto getP=[&](int p)->const vector<PG>&{auto it=CP.find(p);if(it!=CP.end())return it->second;vector<PG> R;unordered_map<u64,int,HH> ix;vector<array<int,3>> nd;
        walkG(Z,p,tX,tY,false,nd,nullptr,true,0,0,1,[&](const PV&P,const vector<array<int,3>>&nd){const bool dir=nd.empty();u64 h=P.h*8+dir*4+(P.pX&1)*2+(P.pY&1);h=mix(h);for(int c=0;c<(P.h?2:1);c++)for(const V&v:P.M[c])h=mix(h^((u64)(uint32_t)v.B|(u64)(uint32_t)v.c0<<32))^mix((u64)(uint32_t)v.c2|(u64)(uint32_t)v.c1<<32);
          auto it=ix.find(h);int id;if(it==ix.end()){id=R.size();ix[h]=id;PG g;g.h=P.h;g.direct=dir;g.pX=P.pX&1;g.pY=P.pY&1;for(int c=0;c<(P.h?2:1);c++){g.M[c].reserve(P.M[c].size());for(const V&v:P.M[c])g.M[c].push_back(dn(v));}R.push_back(move(g));}else id=it->second;PG&g=R[id];g.src.push_back(newpath(P.m0,nd,P.n));g.n+=P.n;});return CP[p]=move(R);};
      struct RE{int k,l;V v;};vector<RE> rel;
      // first half: X with its attachment and the arc p, second half: Y and q; key: what X still needs from q, what Y gets from p, the budget of the first half.  Both halves are sorted by the key
      struct Ha{u64 k;int e,p;};vector<Ha> H1,H2;struct Bk{B b;vector<pair<int,int>> v;};
      auto buck=[&](size_t n,const function<const B&(size_t)>&get){vector<Bk> R;unordered_map<u64,int,HH> ix;for(size_t i=0;i<n;i++){B b=get(i);const int h=b.h;b.h=b.w=0;const u64 k=pk(b);auto it=ix.find(k);int id;if(it==ix.end()){id=R.size();ix[k]=id;R.push_back({b,{}});}else id=it->second;R[id].v.push_back({h,(int)i});}for(auto&x:R)sort(x.v.begin(),x.v.end());return R;};
      const vector<Bk> BL=buck(L.size(),[&](size_t i)->const B&{return Z.F[L[i]].b;}),BX=buck(EX.size(),[&](size_t i)->const B&{return EX[i].b;}),BY=buck(EY.size(),[&](size_t i)->const B&{return EY[i].b;});
      auto key=[&](int n,int g,B b){b.w=n;b.cy=b.ab=0;return pk(b)|(u64)g<<47;};
      for(auto&x:BX)for(auto&l:BL){B b=x.b+l.b;if(2*l.b.R>D-x.b.R||b.cy>CY-1||!okb(b,isab(tY)))continue;for(auto&e:x.v)for(auto&f:l.v){if(e.first+f.first>H4)break;const Fr&F=Z.F[L[f.second]];const int n=EX[e.second].S-F.wX;if(n<1)continue;b.h=e.first+f.first;H1.push_back({key(n,F.b.w,b),e.second,L[f.second]});}}
      if(H1.empty())continue;
      for(auto&y:BY)for(auto&l:BL){B b=y.b+l.b;if(!okb(b,isab(tX))||b.cy>CY-1)continue;for(const Case&T:CS){if(T.DL<0)continue;B tot;tot.R=D;tot.h=T.h;tot.t1=T.t1;tot.a1=T.a1;tot.bg=T.bg;tot.L=T.DL;B r=tot-b;r.w=r.cy=r.ab=0;if(!nonneg(r))continue;for(auto&e:y.v)for(auto&f:l.v){if(e.first+f.first>T.h)break;const Fr&F=Z.F[L[f.second]];const int n=EY[e.second].S-F.b.w;if(n<1)continue;r.h=T.h-e.first-f.first;H2.push_back({key(F.wX,n,r),e.second,L[f.second]});}}}
      if(over())break;auto les=[](const Ha&a,const Ha&b){return a.k<b.k;};sort(H1.begin(),H1.end(),les);sort(H2.begin(),H2.end(),les);
      for(size_t u1=0,u2=0;u1<H1.size()&&u2<H2.size()&&!late;){if(H1[u1].k<H2[u2].k){u1++;continue;}if(H2[u2].k<H1[u1].k){u2++;continue;}size_t v1=u1,v2=u2;const u64 kk=H1[u1].k;while(v1<H1.size()&&H1[v1].k==kk)v1++;while(v2<H2.size()&&H2[v2].k==kk)v2++;
          for(size_t h2=u2;h2<v2&&!late;h2++){const int j=H2[h2].e,q=H2[h2].p;const Fr&g=Z.F[q];const B b=EY[j].b+g.b;
            for(size_t h1=u1;h1<v1&&!late;h1++){const pair<int,int> w(H1[h1].e,H1[h1].p);const int p=w.second;const Fr&f=Z.F[p];if(p>q||2*g.b.R>D-EX[w.first].b.R||b.cy+EX[w.first].b.cy+f.b.cy>CY-1)continue;B zz=b+EX[w.first].b+f.b;const int cs=fin(zz);if(cs<0)continue;
              fill(tX,EX[w.first]);fill(tY,EY[j]);const vector<int>&AA=EX[w.first].A,&CC=EY[j].A;if(AA.empty()||CC.empty())continue;
              const double tw=omp_get_wtime();const vector<PG>&P=getP(p);const vector<PG>&G=getP(q);if(late||over())break;TW+=omp_get_wtime()-tw;const double tb=omp_get_wtime();const vector<i32>&mA=EX[w.first].mn,&mC=EY[j].mn;const i64 nAC=EX[w.first].n*EY[j].n;
              for(size_t x=0;x<P.size();x++)for(size_t y=p==q?x:0;y<G.size();y++){const PG&u=P[x],&v=G[y];if(u.direct&&v.direct)continue;const bool eq=p==q&&x==y;const i64 np=eq?u.n*(u.n+1)/2:u.n*v.n;cnt[3]+=np*nAC;CS[cs].n[3]+=np*nAC;const int c2=u.M[0][0].c2+v.M[0][0].c2;if(c2>AMAX)continue;
                rel.clear();for(int k=0;k<x0;k++)for(int l=0;l<y0;l++){const V z=mul2(up(u.M[0][(size_t)k*y0+l]),up(v.M[0][(size_t)k*y0+l]));if(z.B+mA[k]+mC[l]<=4)rel.push_back({k,l,z});}
                const bool hh=u.h&&v.h&&x1>0&&y1>0;vector<V> M1;
                for(int c:CC){const P8*NC=PN[tY].at(AGS[c].nv);if(c2+NC[0].c2>AMAX)break;V U0[MP],U1[MP];for(int k=0;k<x0;k++)U0[k]={INF,0,0};for(auto&e:rel){const V z=mul2(e.v,up(NC[e.l]));if(z.B+mA[e.k]<=4)add2(U0[e.k],z);}
                  const bool hc=hh&&AGS[c].h&&((AGS[c].pr+u.pY+v.pY)&1)==0;bool have1=false;
                  for(int a:AA){const P8*NA=PN[tX].at(AGS[a].nv);if(c2+NC[0].c2+NA[0].c2>AMAX)break;NEV++;V z0{INF,0,0};for(int k=0;k<x0;k++){V z=mul2(U0[k],up(NA[k]));if(z.B<=4)add2(z0,z);}if(z0.B!=0||z0.c0!=1||z0.c1||z0.c2>AMAX)continue;
                    {if(!(hc&&AGS[a].h&&((AGS[a].pr+u.pX+v.pX)&1)==0))continue;if(M1.empty()){M1.resize((size_t)x1*y1);for(size_t k=0;k<M1.size();k++)M1[k]=mul2(up(u.M[1][k]),up(v.M[1][k]));}
                      if(!have1){have1=true;for(int k=0;k<x1;k++){V r{INF,0,0};for(int l=0;l<y1;l++)add2(r,mul2(M1[(size_t)k*y1+l],up(NC[y0+l])));U1[k]=r;}}V z1{INF,0,0};for(int k=0;k<x1;k++)add2(z1,mul2(U1[k],up(NA[x0+k])));if(z1.B==0){if(!T2F[z0.c2])continue;}else if(z1.B!=4||z0.c2+z1.c0>AMAX||!T2F[z0.c2+z1.c0])continue;}
                    const i64 na=AGS[a].n,nc=AGS[c].n;NP2+=np*na*nc;auto mem=[&](const PG&g,i64 k,int&gp,i64&in){size_t s=0;while(k>=GPS[g.src[s]].n)k-=GPS[g.src[s++]].n;in=k;gp=g.src[s];};
                    for(i64 kp=0;kp<np&&!late;kp++){i64 k1,k2_;if(eq){i64 lo=0,hi=u.n-1;while(lo<hi){i64 md=(lo+hi+1)/2;if(md*(md+1)/2<=kp)lo=md;else hi=md-1;}k1=lo;k2_=kp-lo*(lo+1)/2;}else{k1=kp%u.n;k2_=kp/u.n;}int g1,g2;i64 i1,i2;mem(u,k1,g1,i1);mem(v,k2_,g2,i2);
                      for(i64 ka=0;ka<na;ka++)for(i64 kc=0;kc<nc;kc++){QB Q;int X=Q.node(tX,0),Y=Q.node(tY,0);Q.att(X,a,ka);Q.att(Y,c,kc);Q.path(X,Y,GPS[g1],i1);Q.path(X,Y,GPS[g2],i2);push(Q);}over();}}}}TB+=omp_get_wtime()-tb;}}u1=v1;u2=v2;if(over())break;}
      if(omp_get_wtime()-TP>30){TP=omp_get_wtime();printf("  on the cycle: %lld, %lld with the right t^2, %.0fs\n",(long long)cnt[3],(long long)NP2,TP-T0);stat();fflush(stdout);}}}
  printf("  on the cycle: %.1fs arcs, %.1fs paths, %.1fs pairs\n",TA,TW,TB);flush();stat();if(NBIG)printf("%lld quivers with more than %d nodes left out\n",(long long)NBIG,MXN);sort(OUT.begin(),OUT.end());OUT.erase(unique(OUT.begin(),OUT.end()),OUT.end());ofstream f(outf);for(auto&s:OUT)f<<s<<"\n";
  for(auto&c:CS)if(c.DL>0)printf("case %s trees %lld with a loop in a branch %lld on the cycle %lld\n",c.name.c_str(),(long long)c.n[0],(long long)c.n[1],(long long)c.n[3]);
  printf("%s trees %lld with a loop in a branch %lld two loops %lld on the cycle %lld different quivers %lld good %lld t2 %lld t4 %lld candidates %zu, %.1fs\n",late?"NOT FINISHED":"finished",(long long)cnt[0],(long long)cnt[1],(long long)cnt[2],(long long)cnt[3],(long long)NU,(long long)ST.good,(long long)ST.p2,(long long)ST.p4,OUT.size(),omp_get_wtime()-T0);}
