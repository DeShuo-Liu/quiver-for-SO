// exact8: like exact6, for very large numbers of quivers: the attachments of the root are not stored, and duplicates are removed with a table of fixed size (a few quivers can be tested twice)
// exact6: exhaustive search at fixed dimension h and flavour algebra of the Higgs branch
//   all connected quivers without closed loops, with one closed loop, or with two closed loops that share at most one node
//   nodes SO(n), Sp(r), U(r), SU(N); ordinary edges of any multiplicity; flavour boxes; no bound on the over-balance or on the size of the legs
// usage: exact6 D h targets out t1= a1= bg= [ab=5] [rm=6] [um=4] [su=0] [mm=11] [cy=1] [tl=0] [part=0 np=1] [t=dcbu]
//   t1, a1: number of u(1) and su(2) factors of the flavour algebra, bg: N of one factor so(N), N>=5;  su=N: exactly one SU(N) node, N>=3;  cy: number of closed loops
// Fluxes are stored doubled, exponents are 2 Delta.  A quiver is kept if its monopole formula agrees with a target through t^4 for integer fluxes or for both copies.
#include <bits/stdc++.h>
#include <omp.h>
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
static const int INF=9999;struct Val{i32 B;i32 c0,c2,c4;};static const i32 CM=1000000;static inline i32 cl(i64 x){return x>CM?CM:(i32)x;}
static inline void add(Val&a,Val b){if(b.B>=INF)return;if(a.B>=INF){a=b;return;}if(a.B<=-900)return;if(b.B<=-900){a=b;return;}if(b.B<a.B)swap(a,b);int d=b.B-a.B;if(d&1){a.B=-1000;return;}if(d==0){a.c0=cl((i64)a.c0+b.c0);a.c2=cl((i64)a.c2+b.c2);a.c4=cl((i64)a.c4+b.c4);}else if(d==2){a.c2=cl((i64)a.c2+b.c0);a.c4=cl((i64)a.c4+b.c2);}else if(d==4)a.c4=cl((i64)a.c4+b.c0);}
static inline Val mul(const Val&a,const Val&b){if(a.B<=-900)return a;if(b.B<=-900)return b;if(a.B>=INF||b.B>=INF)return{INF,0,0,0};return{a.B+b.B,cl((i64)a.c0*b.c0),cl((i64)a.c0*b.c2+(i64)a.c2*b.c0),cl((i64)a.c0*b.c4+(i64)a.c2*b.c2+(i64)a.c4*b.c0)};}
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
struct Quiver{int n=0;int t[28],f[28],col[28];int ne=0;struct Ed{int a,b,k;}e[44];};     // edge kinds with a the node with the factor KA
struct Graph{int n=0;vector<vector<pair<int,int>>> nb;vector<int> cut,elim,par,parE;vector<char> isCut;
  void build(const Quiver&q){n=q.n;nb.assign(n,{});for(int i=0;i<q.ne;i++){nb[q.e[i].a].push_back({q.e[i].b,i});nb[q.e[i].b].push_back({q.e[i].a,i});}cut.clear();elim.clear();isCut.assign(n,0);vector<char> gone(n,0);
    while(true){vector<int> dg(n,0);vector<char> in(n);for(int v=0;v<n;v++)in[v]=!gone[v];for(int v=0;v<n;v++)if(in[v])for(auto&x:nb[v])if(!gone[x.first])dg[v]++;vector<int> st;for(int v=0;v<n;v++)if(in[v]&&dg[v]<=1)st.push_back(v);
      while(!st.empty()){int v=st.back();st.pop_back();if(!in[v])continue;in[v]=0;for(auto&x:nb[v])if(in[x.first]&&--dg[x.first]==1)st.push_back(x.first);}
      int b=-1;for(int v=0;v<n;v++)if(in[v]&&(b<0||dg[v]>dg[b]||(dg[v]==dg[b]&&TY[q.t[v]].r<TY[q.t[b]].r)))b=v;if(b<0)break;gone[b]=1;isCut[b]=1;cut.push_back(b);}
    par.assign(n,-1);parE.assign(n,-1);vector<char> seen(n,0);for(int r=0;r<n;r++){if(isCut[r]||seen[r])continue;vector<int> st={r},o;seen[r]=1;while(!st.empty()){int v=st.back();st.pop_back();o.push_back(v);for(auto&x:nb[v])if(!isCut[x.first]&&!seen[x.first]){seen[x.first]=1;par[x.first]=v;parE[x.first]=x.second;st.push_back(x.first);}}reverse(o.begin(),o.end());for(int v:o)elim.push_back(v);}}};
static Val evalQ(const Graph&G,const Quiver&q,const char*sh,int L){int n=G.n;static thread_local vector<vector<Val>> cur;static thread_local vector<int> cp;if((int)cur.size()<n)cur.resize(n);cp.assign(n,0);
  const Pts*P[28];for(int v=0;v<n;v++){P[v]=&pts(L,q.t[v],q.col[v],sh[v]);if(!P[v]->n)return{-1000,0,0,0};}
  struct ER{const i16*M;int w;};ER R[44];for(int i=0;i<q.ne;i++){int a=q.e[i].a,b=q.e[i].b,k=q.e[i].k;int s=KD[k]==2?sh[b]:sh[a];R[i]={edgeM(L,k,q.col[a],s,q.t[a],q.t[b]).data(),P[b]->n};}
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
static bool test(const Quiver&q,Stat&st,vector<string>&out){static thread_local Graph G;G.build(q);st.ev++;char sh[28]={0};Val z=evalQ(G,q,sh,0);if(z.B!=0||z.c0!=1||z.c2>AMAX)return false;st.good++;
  int n=q.n;int cp[28];for(int v=0;v<n;v++)cp[v]=-1;int nc=0;for(int v=0;v<n;v++)if(q.col[v]==0&&cp[v]<0){vector<int> s={v};cp[v]=nc;while(!s.empty()){int x=s.back();s.pop_back();for(auto&y:G.nb[x])if(q.col[y.first]==0&&cp[y.first]<0){cp[y.first]=nc;s.push_back(y.first);}}nc++;}
  vector<int> fr;for(int i=0;i<nc;i++){bool ok=true;for(int v=0;v<n;v++)if(cp[v]==i&&(q.f[v]&1))ok=false;if(ok)fr.push_back(i);}
  int nf=fr.size();if(nf>5)return false;vector<i64> S2(1<<nf,-1),S3(1<<nf,0),S4(1<<nf,-1);S2[0]=z.c2;auto sheet=[&](int m){for(int v=0;v<n;v++){sh[v]=0;for(int i=0;i<nf;i++)if(cp[v]==fr[i]&&(m>>i&1))sh[v]=1;}};
  for(int m=1;m<(1<<nf);m++){sheet(m);Val y=evalQ(G,q,sh,0);if(y.B<2)continue;if(y.B&1){S2[m]=0;S3[m]=y.B==3?y.c0:0;S4[m]=0;continue;}S2[m]=y.B==2?y.c0:0;}
  vector<vector<int>> cand;for(auto&g:SUBG[nf]){i64 a=0,c=0;bool ok=true;for(int x:g){if(S2[x]<0)ok=false;a+=S2[x];c+=S3[x];}if(!ok)continue;for(auto&T:TT)if(a==T.t2&&c==T.t3){cand.push_back(g);break;}}
  if(cand.empty())return false;st.p2++;set<int> use;for(auto&g:cand)for(int x:g)use.insert(x);
  for(int m:use){if(S4[m]==0)continue;sheet(m);Val y=evalQ(G,q,sh,1);if(m==0){if(y.B!=0||y.c0!=1)return false;S4[0]=y.c4;}else{if(y.B<2||(y.B&1)){S4[m]=-1;continue;}S4[m]=y.B==2?y.c2:y.B==4?y.c0:0;}}
  string who;for(auto&T:TT){bool hit=false;string gs;for(auto&g:cand){i64 a=0,b=0,c=0;bool ok=true;for(int x:g){if(S4[x]<0)ok=false;a+=S2[x];b+=S4[x];c+=S3[x];}if(ok&&a==T.t2&&b==T.t4&&c==T.t3){hit=true;gs+="{";for(int x:g)gs+=to_string(x)+",";gs.back()='}';}}if(hit)who+=(who.empty()?"":",")+T.name+gs;}
  if(who.empty())return false;st.p4++;out.push_back(who+" | "+show(q));return true;}

// ---- node types, flavour algebras, budgets ----
struct ET{char T;int r,dim,need,ev,N;char K='c';bool odd=false;int off=0,la=0,lb=0,xb=0;};   // K: c Sp, o SO, u U, s SU;  off: 4h of the node at balance, la: number of su(2) from a loop, xb: boxes that the evaluator adds
static vector<ET> ty;static int net;   // r rank, dim of the vector representation (2N for unitary nodes), need: matter for balance, ev: type index of the evaluator
static int T1=0,A1=0,BG=0,H4=0,NAB=5,RMX=6,UMX=4,SUN=0,MM=11,CY=1,PART=0,NPT=1;static double TL=1e18;static bool late=false;
struct Fl{int t1=0,a1=0,bg=0;bool ok=true;};
static inline bool so_(int t){return ty[t].K=='o';}static inline bool isab(int t){return ty[t].K=='u';}static inline bool un(int t){return ty[t].K=='u'||ty[t].K=='s';}
static bool eok(int a,int b,int m){if(un(a)||un(b))return true;return so_(a)!=so_(b)||m%2==0;}
static void soN(Fl&r,int N){if(N!=BG)r.ok=false;r.bg=1;}
static Fl fle(int a,int b,int m){Fl r;if(un(a)||un(b)){r.t1=1;if(m==2)r.a1=1;else if(m==4)soN(r,6);else if(m!=1)r.ok=false;}
  else if(so_(a)!=so_(b)){if(m==2)r.t1=1;else if(m==3)r.a1=1;else if(m==4)r.a1=2;else if(m>4)soN(r,m);}else{if(m==2)r.a1=1;else if(m==4)soN(r,5);else r.ok=false;}return r;}
static Fl flb(int t,int f){Fl r;if(!f)return r;if(un(t)){r.t1=1;if(f==2)r.a1=1;else if(f==4)soN(r,6);else if(f!=1)r.ok=false;}
  else if(ty[t].K=='c'){if(f==2)r.t1=1;else if(f==3)r.a1=1;else if(f==4)r.a1=2;else if(f>4)soN(r,f);}else{if(f==2)r.a1=1;else if(f==4)soN(r,5);else r.ok=false;}return r;}
static inline int giv(int from,int to,int m){return m*(un(from)&&un(to)?ty[from].N:ty[from].dim);}
static inline bool par(int t,int w){return ty[t].K!='c'||!(w&1);}
struct B{short w=0,R=0,h=0;signed char t1=0,a1=0,bg=0,cy=0,ns=0,ab=0;};
static inline B operator+(B a,const B&b){a.w+=b.w;a.R+=b.R;a.h+=b.h;a.t1+=b.t1;a.a1+=b.a1;a.bg+=b.bg;a.cy+=b.cy;a.ns+=b.ns;a.ab+=b.ab;return a;}
static inline B operator-(B a,const B&b){a.w-=b.w;a.R-=b.R;a.h-=b.h;a.t1-=b.t1;a.a1-=b.a1;a.bg-=b.bg;a.cy-=b.cy;a.ns-=b.ns;a.ab-=b.ab;return a;}
static inline bool nonneg(const B&a){return a.w>=0&&a.R>=0&&a.h>=0&&a.a1>=0&&a.bg>=0&&a.cy>=0&&a.ns>=0&&a.ab>=0;}
static inline void af(B&b,const Fl&f){b.t1+=f.t1;b.a1+=f.a1;b.bg+=f.bg;}static inline void nodeB(B&b,int t){b.R+=ty[t].r;b.h+=ty[t].off;b.a1+=ty[t].la;b.bg+=ty[t].lb;if(isab(t)){b.t1--;b.ab++;}if(ty[t].K=='s')b.ns++;}
static inline bool okb(const B&b,int sl){return b.R<=D&&b.h<=H4&&b.t1<=T1+sl&&b.a1<=A1&&b.bg<=(BG?1:0)&&b.cy<=CY&&b.ns<=(SUN?1:0)&&b.ab<=NAB;}
static inline u_int64_t pk(const B&b){return (u_int64_t)(b.w&511)|(u_int64_t)(b.R&63)<<9|(u_int64_t)(b.h&511)<<15|(u_int64_t)((b.t1+16)&63)<<24|(u_int64_t)(b.a1&7)<<30|(u_int64_t)(b.bg&3)<<33|(u_int64_t)(b.cy&3)<<35|(u_int64_t)(b.ns&3)<<37|(u_int64_t)(b.ab&15)<<39;}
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
  auto key=[&](int s,int wX,const B&b){return pk(b)|(u64)s<<43|(u64)wX<<49;};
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
struct XO{int s,a,m;vector<array<int,3>> lp;};              // explicit option: branch (s, attachment a, multiplicity m) or, for s<0, a closed path with first multiplicity m and nodes (type, attachment, multiplicity of the next edge)
struct XA{int f;vector<pair<int,int>> ch;};                 // explicit attachment: box, children (option class, index in its list)
static vector<XA> XS;static vector<unordered_map<u64,vector<int>,HH>> XM;static vector<vector<vector<XO>>> OX;static vector<vector<char>> OD;static long long XCAP=20000000;
static const vector<int>& expA(int t,const B&k);
static void walk(const Arcs&Z,int fid,vector<array<int,3>>&nodes,int mnext,const function<void(int)>&cb){    // all explicit arcs that end in the frontier state fid; nodes are collected from the end to the start
  if(late)return;const Fr&f=Z.F[fid];if(f.dir)cb(f.dir);for(auto&p:f.pre){const Op&o=Z.O[p.first];for(auto&q:o.pre){const vector<int> A=expA(o.s,q.second);for(int a:A){nodes.push_back({o.s,a,p.second});walk(Z,q.first,nodes,p.second,cb);nodes.pop_back();}}}}
static const vector<XO>& expO(int t,int i){auto&L=OX[t][i];if(OD[t][i])return L;OD[t][i]=1;vector<XO> R;for(auto&m:OPT[t][i].br){const vector<int> A=expA(m.s,AT[m.s].v[OPT[t][i].b.R-ty[m.s].r][m.ai]);for(int a:A)R.push_back({m.s,a,m.m,{}});}
  for(int l:OPT[t][i].lp){vector<array<int,3>> nd;walk(LA[t],l,nd,0,[&](int m0){if(nd.size()<2)return;XO x{-1,0,m0,vector<array<int,3>>(nd.rbegin(),nd.rend())};R.push_back(x);});}
  XCAP-=R.size();if(XCAP<0)late=true;OX[t][i]=R;return OX[t][i];}
static const vector<int>& expA(int t,const B&k){u64 kk=pk(k);auto it=XM[t].find(kk);if(it!=XM[t].end())return it->second;vector<int> R;vector<pair<int,int>> pick;
  function<void(const B&,int)> rec=[&](const B&r,int mx){if(late)return;if(r.R==0){u64 q=pk(r);for(auto&x:BOXES[t])if(pk(x.second)==q){R.push_back(XS.size());XS.push_back({x.first,pick});if(--XCAP<0)late=true;}return;}
    for(int i=mx;i>=0;i--){const B&o=OPT[t][i].b;if(o.R>r.R)continue;B y=r-o;if(!nonneg(y)||!AT[t].in.count(pk(y)))continue;const vector<XO>&L=expO(t,i);int top=L.size();if(!pick.empty()&&pick.back().first==i)top=pick.back().second+1;for(int j=0;j<top;j++){pick.push_back({i,j});rec(y,i);pick.pop_back();}}};
  rec(k,(int)OPT[t].size()-1);return XM[t][kk]=R;}
static void streamA(int t,const B&k,const function<void(int,const vector<pair<int,int>>&)>&cb){vector<pair<int,int>> pick;   // like expA, without storing the result
  function<void(const B&,int)> rec=[&](const B&r,int mx){if(late)return;if(r.R==0){u64 q=pk(r);for(auto&x:BOXES[t])if(pk(x.second)==q)cb(x.first,pick);return;}
    for(int i=mx;i>=0;i--){const B&o=OPT[t][i].b;if(o.R>r.R)continue;B y=r-o;if(!nonneg(y)||!AT[t].in.count(pk(y)))continue;const vector<XO>&L=expO(t,i);int top=L.size();if(!pick.empty()&&pick.back().first==i)top=pick.back().second+1;for(int j=0;j<top;j++){pick.push_back({i,j});rec(y,i);pick.pop_back();}}};
  rec(k,(int)OPT[t].size()-1);}
struct QB{Quiver q;int t[40];bool ok=true;QB(){q.n=0;q.ne=0;}int node(int x,int f){if(q.n>=27){ok=false;return 0;}int i=q.n++;t[i]=x;q.t[i]=ty[x].ev;q.f[i]=f+ty[x].xb;q.col[i]=0;return i;}
  void edge(int a,int b,int m){if(q.ne>=43){ok=false;return;}q.e[q.ne++]={a,b,MK[m]};if(ty[t[b]].odd)q.f[a]+=m;if(ty[t[a]].odd)q.f[b]+=m;}
  void path(int x,int y,int m0,const vector<array<int,3>>&nd){int p=x,m=m0;for(auto&v:nd){int me=node(v[0],XS[v[1]].f);edge(p,me,m);att(me,v[0],v[1]);p=me;m=v[2];}edge(p,y,m);}
  void att(int me,int ty_,int a){attc(me,ty_,XS[a].ch);}
  void attc(int me,int ty_,const vector<pair<int,int>>&ch){for(auto&c:ch){const XO&o=OX[ty_][c.first][c.second];if(o.s>=0){int y=node(o.s,XS[o.a].f);edge(me,y,o.m);att(y,o.s,o.a);}else path(me,me,o.m,o.lp);}}};
static u64 mix(u64 x){x+=0x9E3779B97F4A7C15ull;x=(x^(x>>30))*0xBF58476D1CE4E5B9ull;x=(x^(x>>27))*0x94D049BB133111EBull;return x^(x>>31);}
static u64 canon(const Quiver&q){u64 c[28],d[28];for(int i=0;i<q.n;i++)c[i]=mix(q.t[i]*1000+q.f[i]);for(int r=0;r<14;r++){for(int i=0;i<q.n;i++)d[i]=mix(c[i]*3+1);for(int i=0;i<q.ne;i++){d[q.e[i].a]+=mix(c[q.e[i].b]*5+q.e[i].k+7);d[q.e[i].b]+=mix(c[q.e[i].a]*5+q.e[i].k+7);}for(int i=0;i<q.n;i++)c[i]=mix(d[i]);}u64 s=0;for(int i=0;i<q.n;i++)s+=mix(c[i]);return mix(s+q.n+100*q.ne);}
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
static void push(const QB&Q){NG++;if(!Q.ok){printf("too many nodes\n");return;}bool pure=true;for(int i=0;i<Q.q.n;i++)if(ty[Q.t[i]].K!='u'||Q.q.f[i])pure=false;if(pure)return;if(SEEN.empty())SEEN.assign(1ull<<26,0);u64 hv=canon(Q.q);if(!hv)hv=1;u64&hs=SEEN[(hv*0x9E3779B97F4A7C15ull)>>38];if(hs==hv)return;hs=hv;NU++;BQ.push_back(Q.q);if(BQ.size()>=200000){flush();if(omp_get_wtime()-TP>30){TP=omp_get_wtime();printf("  %lld quivers built, %lld tested, %lld good, %lld agree through t^4, %.0fs\n",(long long)NG,(long long)NU,(long long)ST.good,(long long)ST.p4,TP-T0);fflush(stdout);}}}
int main(int argc,char**argv){D=atoi(argv[1]);H4=4*atoi(argv[2]);T0=omp_get_wtime();string kinds="dcbu";
  for(int i=5;i<argc;i++){string o=argv[i];auto v=[&](const char*k,int&x){string s=k;if(o.compare(0,s.size(),s)==0)x=atoi(o.c_str()+s.size());};v("rm=",RMX);v("ab=",NAB);v("um=",UMX);v("t1=",T1);v("a1=",A1);v("bg=",BG);v("su=",SUN);v("mm=",MM);v("cy=",CY);v("part=",PART);v("np=",NPT);int tl=0;v("tl=",tl);if(tl)TL=tl;if(o.substr(0,2)=="t=")kinds=o.substr(2);}
  if(SUN)H4+=2*(SUN-2);                                     // an SU(N) node contributes (N(e+f)-N+2)/2 to h
  {ifstream f(argv[3]);string line;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);T3 t;i64 one;s>>t.name>>one>>t.t2>>t.t3>>t.t4;TT.push_back(t);AMAX=max(AMAX,t.t2);}}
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
  const int half=D/2;for(int c=0;c<=CY&&!late;c++){if(c){vector<Arcs> L(net);
      #pragma omp parallel for schedule(dynamic,1)
      for(int t=0;t<net;t++){arcs(t,half,false,c-1,L[t]);prune(L[t],t);}
      if(late)break;LA.swap(L);}
    buildAT(half,c);size_t na=0,no=0;for(int t=0;t<net;t++){na+=AT[t].in.size();no+=OPT[t].size();}printf("up to %d loops: classes of attachments %zu, of branches %zu, %.1fs\n",c,na,no,omp_get_wtime()-T0);fflush(stdout);}
  XM.assign(net,{});OX.resize(net);OD.resize(net);for(int t=0;t<net;t++){OX[t].resize(OPT[t].size());OD[t].assign(OPT[t].size(),0);}
  auto fin=[&](const B&b){return b.R==D&&b.h==H4&&b.t1==T1&&b.a1==A1&&b.bg==(BG?1:0)&&b.ns==(SUN?1:0)&&b.cy<=CY&&b.ab<=NAB;};
  i64 cnt[4]={0,0,0,0};
  i64 task=0;for(int t=0;t<net&&!late;t++){int R=D-ty[t].r;if(R<0)continue;for(const B&a:AT[t].v[R]){int e=a.w-ty[t].need;if(e<0||!par(t,a.w))continue;B b=a;nodeB(b,t);b.h+=e*ty[t].dim;if(!fin(b))continue;if(task++%NPT!=PART)continue;streamA(t,a,[&](int bf,const vector<pair<int,int>>&ch){QB Q;int r=Q.node(t,bf);Q.attc(r,t,ch);push(Q);cnt[(int)a.cy]++;});if(over())break;}}
  printf("rooted at a node: %lld + %lld + %lld, different %lld, %.1fs\n",(long long)cnt[0],(long long)cnt[1],(long long)cnt[2],(long long)NU,omp_get_wtime()-T0);fflush(stdout);
  // rooted at a cycle: X of the smallest type on the cycle, both arcs from X to Y have at most half of the remaining rank
  if(CY)for(int tX=0;tX<net&&!late;tX++){if(ty[tX].r>D-2)continue;Arcs Z;arcs(tX,(D-ty[tX].r)/2,true,CY-1,Z);if(late)break;vector<vector<int>> LY(net);for(size_t i=0;i<Z.F.size();i++)LY[Z.F[i].s].push_back(i);
    struct En{int S;B a,b;};auto ends=[&](int t){vector<En> E;for(int R=0;R+ty[t].r<D;R++)for(const B&a:AT[t].v[R]){if(a.cy>CY-1)continue;B b=a;nodeB(b,t);b.w=0;for(int W=max(ty[t].need,a.w+2);a.h+(W-ty[t].need)*ty[t].dim<=H4;W++){if(!par(t,W))continue;B c=b;c.h+=(W-ty[t].need)*ty[t].dim;if(okb(c,2))E.push_back({W-a.w,a,c});}}return E;};
    vector<En> EX=ends(tX);
    for(int tY=tX;tY<net&&!late;tY++){auto&L=LY[tY];if(L.empty())continue;if(task++%NPT!=PART)continue;vector<En> EY=ends(tY);
      // first half: X with its attachment and the arc p; key: what X still needs from q, what Y gets from p, the budget
      unordered_map<u64,vector<pair<int,int>>,HH> H1;auto k2=[&](int n,int g,B b){b.w=n;return pk(b)|(u64)g<<43;};
      for(size_t i=0;i<EX.size();i++)for(int p:L){const Fr&f=Z.F[p];int n=EX[i].S-f.wX;if(n<1||2*f.b.R>D-EX[i].b.R)continue;B b=EX[i].b+f.b;if(b.cy>CY-1||!okb(b,isab(tY)))continue;H1[k2(n,f.b.w,b)].push_back({(int)i,p});}
      if(over())break;
      B tot;tot.R=D;tot.h=H4;tot.t1=T1;tot.a1=A1;tot.bg=BG?1:0;tot.ns=SUN?1:0;
      for(size_t j=0;j<EY.size()&&!late;j++)for(int q:L){const Fr&g=Z.F[q];int n=EY[j].S-g.b.w;if(n<1)continue;B b=EY[j].b+g.b;if(!okb(b,isab(tX)))continue;B r=tot-b;r.w=r.cy=r.ab=0;if(!nonneg(r))continue;
          for(int cy=0;cy<=CY-1-b.cy;cy++)for(int ab=0;ab<=NAB-b.ab;ab++){r.cy=cy;r.ab=ab;auto it=H1.find(k2(g.wX,n,r));if(it==H1.end())continue;
            for(auto&w:it->second){int p=w.second;if(p>q||2*g.b.R>D-EX[w.first].b.R)continue;const vector<int> A=expA(tX,EX[w.first].a),C=expA(tY,EY[j].a);if(A.empty()||C.empty())continue;
              vector<pair<int,vector<array<int,3>>>> P,G;vector<array<int,3>> nd;walk(Z,p,nd,0,[&](int m0){P.push_back({m0,vector<array<int,3>>(nd.rbegin(),nd.rend())});});if(p==q)G=P;else walk(Z,q,nd,0,[&](int m0){G.push_back({m0,vector<array<int,3>>(nd.rbegin(),nd.rend())});});
              for(int a:A)for(int c:C)for(size_t x=0;x<P.size();x++)for(size_t y=p==q?x:0;y<G.size();y++){if(P[x].second.empty()&&G[y].second.empty())continue;if(late)break;QB Q;int X=Q.node(tX,XS[a].f),Y=Q.node(tY,XS[c].f);Q.att(X,tX,a);Q.att(Y,tY,c);Q.path(X,Y,P[x].first,P[x].second);Q.path(X,Y,G[y].first,G[y].second);push(Q);cnt[3]++;}}}
          if(over())break;}}}
  flush();sort(OUT.begin(),OUT.end());OUT.erase(unique(OUT.begin(),OUT.end()),OUT.end());ofstream f(argv[4]);for(auto&s:OUT)f<<s<<"\n";
  printf("%s trees %lld with a loop in a branch %lld two loops %lld on the cycle %lld different quivers %lld good %lld t2 %lld t4 %lld candidates %zu, %.1fs\n",late?"NOT FINISHED":"finished",(long long)cnt[0],(long long)cnt[1],(long long)cnt[2],(long long)cnt[3],(long long)NU,(long long)ST.good,(long long)ST.p2,(long long)ST.p4,OUT.size(),omp_get_wtime()-T0);}
