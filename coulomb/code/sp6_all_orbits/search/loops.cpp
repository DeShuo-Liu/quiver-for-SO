// Quivers of SO(2r) and Sp(r) nodes with exactly one closed loop, with ordinary and double edges, compared with a closure or cover through t^4.
// usage: loops D targets out [emax=8] [etot=12] [un=4] [eq=4] [nd=0] [rm=4] [bm=4] [pn=3] [bx=1] [bxm=4] [L=14] [cc=0] [tl=seconds]
//   targets  lines "name 1 c2 c3 c4": coefficients of t^0, t^2, t^3 and t^4 (t/T<D>.txt)
//   emax etot un   over-balance of a node, of all nodes together, number of nodes that are not balanced
//   eq nd          number of edges that count twice, number of double edges
//   rm L           largest rank of a node, largest number of nodes on the loop (at most 22 nodes in all)
//   pn bm          number of branches that hang on the nodes, largest rank of one of them
//   bx bxm         number of boxes, largest box (half-hypermultiplets)
//   cc=1           also single ordinary edges between two SO or two Sp nodes
// Node types d = SO(2r), c = Sp(r); SO(2r+1) is the same as an Sp(r) with the box raised by two.  Edges - = > < R L: ordinary, twice, double with the first or the second node long, the same twice.
// Fluxes are stored doubled, exponents are 2 Delta.  A quiver is kept if its monopole formula agrees with a target through t^4 for some group of half-odd copies.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef int16_t i16;typedef int32_t i32;typedef int64_t i64;
static char bs(char T){return strchr("uaABCD",T)?'u':strchr("ceEFGH",T)?'c':'d';}
static int lp(char T){for(const char*s:{"uaABCD","ceEFGH","dhIJKM"}){const char*q=strchr(s,T);if(q)return q-s;}return 0;}
struct Type{char T;int r,need;string name;};static vector<Type> TY;static int nt;static map<pair<char,int>,int> TI;
static int D,EMAX=8,ETOT=12,RM=4,LA1=0,AMAX=0;static double T0;
static const int NK=7;   // 0 "-",1 "=",2 ">",3 "<",4 "R",5 "L",6 "Q": KA factor of the first node, KB of the second, KM multiplicity, KD 0 same colour 1 first long 2 second long
static const int KA[NK]={1,1,2,1,2,1,1},KB[NK]={1,1,1,2,1,2,1},KM[NK]={1,2,1,1,2,2,4},KD[NK]={0,0,1,2,1,2,0};static const char*KS[NK]={"-","=",">","<","R","L","Q"};
struct Target{string name;int t2,t4;};static vector<Target> TG;
static bool isU(int t){return bs(TY[t].T)=='u';}
static const int INF=9999;struct Val{i32 B;i32 c0,c2,c4;};static const i32 CM=1000000;static inline i32 cl(i64 x){return x>CM?CM:(i32)x;}
static inline void add(Val&a,Val b){if(b.B>=INF)return;if(a.B>=INF){a=b;return;}if(a.B<=-900)return;if(b.B<=-900){a=b;return;}if(b.B<a.B)swap(a,b);int d=b.B-a.B;if(d&1){a.B=-1000;return;}if(d==0){a.c0=cl((i64)a.c0+b.c0);a.c2=cl((i64)a.c2+b.c2);a.c4=cl((i64)a.c4+b.c4);}else if(d==2){a.c2=cl((i64)a.c2+b.c0);a.c4=cl((i64)a.c4+b.c2);}else if(d==4)a.c4=cl((i64)a.c4+b.c0);}
static inline Val mul(const Val&a,const Val&b){if(a.B<=-900)return a;if(b.B<=-900)return b;if(a.B>=INF||b.B>=INF)return{INF,0,0,0};return{a.B+b.B,cl((i64)a.c0*b.c0),cl((i64)a.c0*b.c2+(i64)a.c2*b.c0),cl((i64)a.c0*b.c4+(i64)a.c2*b.c2+(i64)a.c4*b.c0)};}
struct Pts{int n=0;vector<vector<int>> x;vector<int> F;vector<Val> P;};static vector<Pts> PT[2];static vector<atomic<int>> PR[2];
static void makepts(Pts&p,int L,int t,int col,int s){if(col==1&&s==1)return;char T=TY[t].T;int r=TY[t].r;bool U=isU(t);int top=col==1?(L?8:4):(s?(L?3:1):(L?4:2));
  vector<int> vals;for(int v=s;v<=top;v+=2){vals.push_back(v);if(U&&v)vals.push_back(-v);}
  vector<int> cur;function<void(int)> rec=[&](int i){if((int)cur.size()==r){p.x.push_back(cur);return;}for(int j=i;j<(int)vals.size();j++){cur.push_back(vals[j]);rec(j);cur.pop_back();}};rec(0);p.n=p.x.size();
  for(auto&x:p.x){int V=0,F=0;bool z=false;for(int i=0;i<r;i++){F+=abs(x[i]);z|=x[i]==0;for(int j=i+1;j<r;j++)V-=U?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}V*=1-lp(T);if(bs(T)=='c')V-=4*F;
    vector<int> degs;map<int,int> cnt;for(int v:x)cnt[U?v:abs(v)]++;for(auto&kv:cnt){int v=kv.first,c=kv.second;if(U||v)for(int j=1;j<=c;j++)degs.push_back(j);else if(bs(T)=='d'){for(int j=1;j<c;j++)degs.push_back(2*j);degs.push_back(c);}else for(int j=1;j<=c;j++)degs.push_back(2*j);}
    int d1=0,d2=0;for(int d:degs){d1+=d==1;d2+=d==2;}int w=bs(T)=='d'&&!z?2:1;p.F.push_back(F);p.P.push_back({V/2,w,w*d1,w*(d1*(d1+1)/2+d2)});}}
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
struct Quiver{int n=0;int t[24],f[24],col[24];int ne=0;struct Ed{int a,b,k;}e[40];};     // edge kinds with a the node with the factor KA
struct Graph{int n=0;vector<vector<pair<int,int>>> nb;vector<int> cut,elim,par,parE;vector<char> isCut;
  void build(const Quiver&q){n=q.n;nb.assign(n,{});for(int i=0;i<q.ne;i++){nb[q.e[i].a].push_back({q.e[i].b,i});nb[q.e[i].b].push_back({q.e[i].a,i});}cut.clear();elim.clear();isCut.assign(n,0);vector<char> gone(n,0);
    while(true){vector<int> dg(n,0);vector<char> in(n);for(int v=0;v<n;v++)in[v]=!gone[v];for(int v=0;v<n;v++)if(in[v])for(auto&x:nb[v])if(!gone[x.first])dg[v]++;vector<int> st;for(int v=0;v<n;v++)if(in[v]&&dg[v]<=1)st.push_back(v);
      while(!st.empty()){int v=st.back();st.pop_back();if(!in[v])continue;in[v]=0;for(auto&x:nb[v])if(in[x.first]&&--dg[x.first]==1)st.push_back(x.first);}
      int b=-1;for(int v=0;v<n;v++)if(in[v]&&(b<0||dg[v]>dg[b]||(dg[v]==dg[b]&&TY[q.t[v]].r<TY[q.t[b]].r)))b=v;if(b<0)break;gone[b]=1;isCut[b]=1;cut.push_back(b);}
    par.assign(n,-1);parE.assign(n,-1);vector<char> seen(n,0);for(int r=0;r<n;r++){if(isCut[r]||seen[r])continue;vector<int> st={r},o;seen[r]=1;while(!st.empty()){int v=st.back();st.pop_back();o.push_back(v);for(auto&x:nb[v])if(!isCut[x.first]&&!seen[x.first]){seen[x.first]=1;par[x.first]=v;parE[x.first]=x.second;st.push_back(x.first);}}reverse(o.begin(),o.end());for(int v:o)elim.push_back(v);}}};
static Val evalQ(const Graph&G,const Quiver&q,const char*sh,int L){int n=G.n;static thread_local vector<vector<Val>> cur;static thread_local vector<int> cp;if((int)cur.size()<n)cur.resize(n);cp.assign(n,0);
  const Pts*P[24];for(int v=0;v<n;v++){P[v]=&pts(L,q.t[v],q.col[v],sh[v]);if(!P[v]->n)return{-1000,0,0,0};}
  struct ER{const i16*M;int w;};ER R[40];for(int i=0;i<q.ne;i++){int a=q.e[i].a,b=q.e[i].b,k=q.e[i].k;int s=KD[k]==2?sh[b]:sh[a];R[i]={edgeM(L,k,q.col[a],s,q.t[a],q.t[b]).data(),P[b]->n};}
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
static bool test(const Quiver&q,Stat&st,vector<string>&out){static thread_local Graph G;G.build(q);st.ev++;char sh[24]={0};Val z=evalQ(G,q,sh,0);if(z.B!=0||z.c0!=1||z.c2>AMAX)return false;st.good++;
  int n=q.n;int cp[24];for(int v=0;v<n;v++)cp[v]=-1;int nc=0;for(int v=0;v<n;v++)if(q.col[v]==0&&cp[v]<0){vector<int> s={v};cp[v]=nc;while(!s.empty()){int x=s.back();s.pop_back();for(auto&y:G.nb[x])if(q.col[y.first]==0&&cp[y.first]<0){cp[y.first]=nc;s.push_back(y.first);}}nc++;}
  vector<int> fr;for(int i=0;i<nc;i++){bool ok=true;for(int v=0;v<n;v++)if(cp[v]==i&&(q.f[v]&1))ok=false;if(ok)fr.push_back(i);}
  int nf=fr.size();if(nf>5)return false;vector<i64> S2(1<<nf,-1),S3(1<<nf,0),S4(1<<nf,-1);S2[0]=z.c2;auto sheet=[&](int m){for(int v=0;v<n;v++){sh[v]=0;for(int i=0;i<nf;i++)if(cp[v]==fr[i]&&(m>>i&1))sh[v]=1;}};
  for(int m=1;m<(1<<nf);m++){sheet(m);Val y=evalQ(G,q,sh,0);if(y.B<2)continue;if(y.B&1){S2[m]=0;S3[m]=y.B==3?y.c0:0;S4[m]=0;continue;}S2[m]=y.B==2?y.c0:0;}
  vector<vector<int>> cand;for(auto&g:SUBG[nf]){i64 a=0,c=0;bool ok=true;for(int x:g){if(S2[x]<0)ok=false;a+=S2[x];c+=S3[x];}if(!ok)continue;for(auto&T:TT)if(a==T.t2&&c==T.t3){cand.push_back(g);break;}}
  if(cand.empty())return false;st.p2++;set<int> use;for(auto&g:cand)for(int x:g)use.insert(x);
  for(int m:use){if(S4[m]==0)continue;sheet(m);Val y=evalQ(G,q,sh,1);if(m==0){if(y.B!=0||y.c0!=1)return false;S4[0]=y.c4;}else{if(y.B<2||(y.B&1)){S4[m]=-1;continue;}S4[m]=y.B==2?y.c2:y.B==4?y.c0:0;}}
  string who;for(auto&T:TT){bool hit=false;string gs;for(auto&g:cand){i64 a=0,b=0,c=0;bool ok=true;for(int x:g){if(S4[x]<0)ok=false;a+=S2[x];b+=S4[x];c+=S3[x];}if(ok&&a==T.t2&&b==T.t4&&c==T.t3){hit=true;gs+="{";for(int x:g)gs+=to_string(x)+",";gs.back()='}';}}if(hit)who+=(who.empty()?"":",")+T.name+gs;}
  if(who.empty())return false;st.p4++;out.push_back(who+" | "+show(q));return true;}
// ---- rings of SO and Sp nodes with small pendant trees ----
static int typeIx2(char T,int r){auto it=TI.find({T,r});return it==TI.end()?-1:it->second;}
static int BM=4,UNB=4,EQ=4,ND=0,BXN=1,BXM=4,PN=3,LMAX=14,CC=0;
struct Bud{int D=0,ex=0,un=0,eq=0,nd=0,bx=0,pn=0;void operator+=(const Bud&o){D+=o.D;ex+=o.ex;un+=o.un;eq+=o.eq;nd+=o.nd;bx+=o.bx;pn+=o.pn;}
  bool ok()const{return D<=::D&&ex<=ETOT&&un<=UNB&&eq<=EQ&&nd<=ND&&bx<=BXN&&pn<=PN;}};
struct Br{int t,f,col,k,w;Bud b;vector<int> ch;};static vector<Br> BL;static map<array<int,3>,vector<int>> BMEMO;   // branches, k: edge kind with the parent as first node
static vector<int> NODES;
static bool edgeok(int ta,int tb,int k){char a=bs(TY[ta].T),b=bs(TY[tb].T);if(a==b&&KM[k]==1&&!CC)return false;return true;}
static int colOf(int cola,int k,bool first){return KD[k]==0?cola:1-cola;}
static bool kindcol(int cola,int k){return KD[k]==0||(KD[k]==1&&cola==0)||(KD[k]==2&&cola==1);}   // node a (first) long for kind ">"
static vector<int> boxes(int t){vector<int> b={0};if(BXN<1)return b;for(int f=2;f<=BXM;f+=2)b.push_back(f);return b;}
static const vector<int>& branches(int tp,int colp,int Dm);
// attachments of a node: sets of branches and a box
struct Att{int w,f;Bud b;vector<int> ch;};static map<array<int,3>,vector<Att>> AMEMO;
static const vector<Att>& atts(int t,int col,int Dm,int wmax){array<int,3> key={t,col,Dm};auto it=AMEMO.find(key);if(it!=AMEMO.end())return it->second;
  vector<Att> R;vector<int> L=branches(t,col,Dm);for(int f:boxes(t)){Att a;a.w=f;a.f=f;if(f)a.b.bx=1;R.push_back(a);
    function<void(size_t,Att&)> rec=[&](size_t i0,Att&a){for(size_t i=i0;i<L.size();i++){Att c=a;c.b+=BL[L[i]].b;c.b.pn++;c.w+=BL[L[i]].w;if(c.b.D>Dm||!c.b.ok()||c.w>wmax)continue;c.ch.push_back(L[i]);R.push_back(c);rec(i,c);}};rec(0,a);}
  return AMEMO[key]=R;}
static const vector<int>& branches(int tp,int colp,int Dm){array<int,3> key={tp,colp,Dm};auto it=BMEMO.find(key);if(it!=BMEMO.end())return it->second;vector<int> R;
  for(int t:NODES){int r=TY[t].r;if(r>Dm)continue;for(int k=0;k<NK;k++){if(k==6)continue;if(!kindcol(colp,k)||!edgeok(tp,t,k))continue;if(KD[k]&&ND<1)continue;int col=colOf(colp,k,true);
      int wp=KM[k]*KB[k]*2*TY[tp].r;/* what the parent gives to the root: root is the second node, factor KB */int need=TY[t].need;
      vector<Att> A=atts(t,col,Dm-r,need+EMAX-wp);
      for(auto&a:A){int e=wp+a.w-need;if(e<0||e>EMAX||(e&1))continue;Br b;b.t=t;b.f=a.f;b.col=col;b.k=k;b.w=KM[k]*KA[k]*2*r;b.b=a.b;b.b.D+=r;b.b.ex+=e;b.b.un+=e>0;b.b.eq+=KM[k]==2;b.b.nd+=KD[k]!=0;b.ch=a.ch;if(!b.b.ok()||b.b.D>Dm)continue;BL.push_back(b);R.push_back(BL.size()-1);}}}
  return BMEMO[key]=R;}
struct RN{int t,col,k;const Att*a;};                       // ring node, k: edge to the next ring node with this node first
static void putBr(Quiver&q,int p,int bi){const Br&b=BL[bi];int me=q.n++;q.t[me]=b.t;q.f[me]=b.f;q.col[me]=b.col;q.e[q.ne++]={p,me,b.k};for(int c:b.ch)putBr(q,me,c);}
static int nBr(int bi){int n=1;for(int c:BL[bi].ch)n+=nBr(c);return n;}
static const int KREV[NK]={0,1,3,2,5,4,6};
int main(int argc,char**argv){D=atoi(argv[1]);T0=omp_get_wtime();double TL=1e9;
  for(int i=4;i<argc;i++){string o=argv[i];auto v=[&](const char*k,int&x){string s=k;if(o.compare(0,s.size(),s)==0)x=atoi(o.c_str()+s.size());};v("emax=",EMAX);v("etot=",ETOT);v("rm=",RM);v("bm=",BM);v("un=",UNB);v("eq=",EQ);v("nd=",ND);v("bx=",BXN);v("bxm=",BXM);v("pn=",PN);v("L=",LMAX);v("cc=",CC);v("e=",LA1);int tl=0;v("tl=",tl);if(tl)TL=tl;}
  {ifstream f(argv[2]);string line;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);T3 t;i64 one;s>>t.name>>one>>t.t2>>t.t3>>t.t4;TT.push_back(t);AMAX=max(AMAX,t.t2);}}
  for(int n=0;n<=5;n++)initsub(n);
  auto addT=[&](char T,int r){char b=bs(T);int need=lp(T)==0?(b=='d'?4*r-2:4*r+2):(b=='c'?6:2);TI[{T,r}]=TY.size();TY.push_back({T,r,need,string(1,T)+to_string(r)});};
  for(char T:string("dc"))for(int r=1;r<=RM;r++)addT(T,r);if(LA1)for(int r=2;r<=RM;r++)addT('e',r);nt=TY.size();for(int t=0;t<nt;t++)NODES.push_back(t);
  for(int L=0;L<2;L++){PT[L].resize(nt*4);PR[L]=vector<atomic<int>>(nt*4);for(auto&x:PR[L])x=0;EM[L]=vector<atomic<vector<i16>*>>((size_t)4*NK*nt*nt);for(auto&x:EM[L])x=nullptr;}
  int ncol=ND?2:1;
  // attachments of ring nodes
  vector<vector<Att>> RA(nt*2);for(int t=0;t<nt;t++)for(int c=0;c<ncol;c++){RA[2*t+c]=atts(t,c,BM,TY[t].need+EMAX-2);}
  size_t na=0;for(auto&x:RA)na=max(na,x.size());printf("node types %d, branches %zu, largest number of attachment sets of a node %zu, %.1fs\n",nt,BL.size(),na,omp_get_wtime()-T0);fflush(stdout);
  struct Task{int t0,c0;const Att*a0;int e0,k0,t1;};vector<Task> TS;
  for(int t0=0;t0<nt;t0++)for(int c0=0;c0<ncol;c0++)for(auto&a0:RA[2*t0+c0])for(int e0=0;e0<=EMAX;e0+=2){Bud b=a0.b;b.D+=TY[t0].r;b.ex+=e0;b.un+=e0>0;if(!b.ok())continue;
        for(int t1=0;t1<nt;t1++){if(TY[t1].r>TY[t0].r)continue;for(int k=0;k<6;k++){if(!kindcol(c0,k)||!edgeok(t0,t1,k)||(KD[k]&&!ND))continue;int w=KM[k]*KA[k]*2*TY[t1].r;if(w+a0.w>=TY[t0].need+e0)continue;Bud d=b;d.D+=TY[t1].r;d.eq+=KM[k]==2;d.nd+=KD[k]!=0;if(!d.ok())continue;TS.push_back({t0,c0,&a0,e0,k,t1});}}}
  printf("tasks %zu\n",TS.size());fflush(stdout);
  vector<string> out;i64 rings=0,ev=0,good=0,p2=0,p4=0;atomic<bool> late(false);atomic<size_t> done(0);set<string> seen;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:rings,ev,good,p2,p4)
  for(size_t ti=0;ti<TS.size();ti++){if(late)continue;if(omp_get_wtime()-T0>TL){late=true;continue;}Task&T=TS[ti];Stat st;vector<string> loc;vector<RN> R;R.push_back({T.t0,T.c0,T.k0,T.a0});
    Bud b0=T.a0->b;b0.D+=TY[T.t0].r;b0.ex+=T.e0;b0.un+=T.e0>0;b0.eq+=KM[T.k0]==2;b0.nd+=KD[T.k0]!=0;
    int Wl=TY[T.t0].need+T.e0-T.a0->w-KM[T.k0]*KA[T.k0]*2*TY[T.t1].r;       // still to come from the last ring node
    auto finish=[&](){int L=R.size();rings++;
      // canonical form: smallest among rotations and reflections
      static thread_local vector<vector<int>> cd;cd.assign(L,{});for(int i=0;i<L;i++){cd[i]={-TY[R[i].t].r,R[i].t,R[i].col,R[i].a->f};cd[i].insert(cd[i].end(),R[i].a->ch.begin(),R[i].a->ch.end());}
      auto less=[&](int s,int dir)->int{for(int i=0;i<L;i++){int a=i,b=((s+dir*i)%L+L)%L;if(cd[b]!=cd[a])return cd[b]<cd[a]?-1:1;int ka=R[a].k,kb=dir>0?R[b].k:KREV[R[((b-1)%L+L)%L].k];if(ka!=kb)return kb<ka?-1:1;}return 0;};
      for(int s=0;s<L;s++)for(int dir:{1,-1})if(less(s,dir)<0)return;
      Quiver q;q.n=0;q.ne=0;int tot=L;for(auto&x:R)for(int c:x.a->ch)tot+=nBr(c);if(tot>22)return;for(auto&x:R){q.t[q.n]=x.t;q.f[q.n]=x.a->f;q.col[q.n]=x.col;q.n++;}for(int i=0;i<L;i++)q.e[q.ne++]={i,(i+1)%L,R[i].k};for(int i=0;i<L;i++)for(int c:R[i].a->ch)putBr(q,i,c);
      test(q,st,loc);};
    function<void(int,int,int,Bud)> go=[&](int t,int col,int wprev,Bud b){       // ring node of type t, wprev: what the previous one gives to it
      int L=R.size();if(L>=LMAX||late)return;if(L<=3&&omp_get_wtime()-T0>TL){late=true;return;}const int need=TY[t].need;
      for(auto&a:RA[2*t+col]){Bud c=b;c+=a.b;if(!c.ok())continue;for(int e=0;e<=EMAX;e+=2){Bud d=c;d.ex+=e;d.un+=e>0;if(!d.ok())break;int W=need+e-a.w-wprev;if(W<=0)continue;
          for(int k=0;k<6;k++){if(!kindcol(col,k)||(KD[k]&&!ND))continue;int g=KM[k]*KA[k]*2;if(W%g)continue;int r=W/g;if(r>TY[T.t0].r)continue;Bud h=d;h.eq+=KM[k]==2;h.nd+=KD[k]!=0;if(!h.ok())continue;int cn=colOf(col,k,true);
            for(char X:string(LA1?"cde":"cd")){int t2=typeIx2(X,r);if(t2<0||!edgeok(t,t2,k))continue;
              R.push_back({t,col,k,&a});
              if(L>=2&&t2==T.t0&&cn==T.c0&&h.D==::D&&KM[k]*KB[k]*2*TY[t].r==Wl)finish();
              Bud n=h;n.D+=r;if(n.D<::D||(n.D==::D))if(n.ok())go(t2,cn,KM[k]*KB[k]*2*TY[t].r,n);
              R.pop_back();}}}}};
    Bud b1=b0;b1.D+=TY[T.t1].r;go(T.t1,colOf(T.c0,T.k0,true),KM[T.k0]*KB[T.k0]*2*TY[T.t0].r,b1);
    ev+=st.ev;good+=st.good;p2+=st.p2;p4+=st.p4;done++;if(!loc.empty()){
      #pragma omp critical(o)
      for(auto&s:loc)out.push_back(s);}}
  sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());ofstream f(argv[3]);for(auto&s:out)f<<s<<"\n";
  printf("%s rings %lld evaluated %lld good %lld t2 %lld t4 %lld candidates %zu, tasks %zu/%zu, %.1fs\n",late?"NOT FINISHED":"finished",(long long)rings,(long long)ev,(long long)good,(long long)p2,(long long)p4,out.size(),(size_t)done,TS.size(),omp_get_wtime()-T0);}
