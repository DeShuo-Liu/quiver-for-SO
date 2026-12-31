// Trees of U(r) nodes with one box or none, with ordinary and double (LACE 2) or triple (LACE 3) edges between long and short nodes, no bound on the over-balance: all whose t^2 has the coefficient C2.
// usage: unitary C2 RANK Dmin Dmax LACE XS OUT [free=1] [copies]
//   RANK     rank of the symmetry = number of nodes with a box, or number of nodes - 1 without one
//   XS       at most so many edges that count twice and nodes with a hypermultiplet in the adjoint
//   free=1   the trees without a box, whose long nodes all have r >= 2 (a long U(1) node is the same as a box); the output has all with t^2 >= C2
//   copies   the trees with a box that allow half-odd fluxes on at least one long part (one without the box, or with an even box), if t^2 with integer fluxes is the dimension of the
//            subalgebra of sp(RANK) that a group of 2, 4 or 8 of the copies leaves; the box is at most 4 above its least value.  Input for copies.cpp
// Notation of the output: l = long, s = short, a = adjoint, rank, [f] = box, branches in ( ), 2* = edge that counts twice, {k} = k branches with the same contribution.
// The "quivers" of the last line are cases: branches with the same contribution are evaluated together, and a quiver without a box is evaluated once for each of its long nodes.
// An edge between a long flux m and a short flux q contributes |LACE m - q|, between equal nodes |m-q|.
// 2 Delta is additive for the positive and the negative part of a flux, so t^2 needs positive fluxes only, and by the level sets of the fluxes only entries <= 1 on long and <= LACE on short nodes.
#include <bits/stdc++.h>
using namespace std;typedef long long ll;
static int C2,RK,DM,LA,XS,DMIN,FREE=0;
struct Val{int B;int c0,c1,c2;};static const int INF=9999;static const int CM=250;static inline int cl(int x){return x>CM?CM:x;}
static inline void add(Val&a,const Val&b){if(b.B>=INF)return;if(a.B>=INF){a=b;return;}int d=b.B-a.B;if(d>=0){if(d==0){a.c0+=b.c0;a.c1+=b.c1;a.c2+=b.c2;}else if(d==1){a.c1+=b.c0;a.c2+=b.c1;}else if(d==2)a.c2+=b.c0;}else{Val q=b;d=-d;if(d==1){q.c1+=a.c0;q.c2+=a.c1;}else if(d==2)q.c2+=a.c0;a=q;}a.c0=cl(a.c0);a.c1=cl(a.c1);a.c2=cl(a.c2);}
static inline Val mul(const Val&a,const Val&b){if(a.B>=INF||b.B>=INF)return{INF,0,0,0};return{a.B+b.B,cl(a.c0*b.c0),cl(a.c0*b.c1+a.c1*b.c0),cl(a.c0*b.c2+a.c1*b.c1+a.c2*b.c0)};}
struct PV{short B;unsigned char c0,c1,c2;};static inline PV pk(const Val&v){return{(short)v.B,(unsigned char)v.c0,(unsigned char)v.c1,(unsigned char)v.c2};}static inline Val up(const PV&p){return{p.B,p.c0,p.c1,p.c2};}
struct Pts{vector<array<int,4>> x;vector<int> V,F;};static vector<Pts> P[2];                       // flux sets: numbers of the entries 0..3
static void mk(Pts&p,int r,int s){for(int a=0;a<=r;a++)for(int b=0;b<=(s>1?r-a:0);b++)for(int d=0;d<=(s>2?r-a-b:0);d++){array<int,4> n={r-a-b-d,a,b,d};int V=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)V-=2*n[i]*n[j]*(j-i);p.x.push_back(n);p.V.push_back(V);p.F.push_back(a+2*b+3*d);}}
static vector<vector<short>> EMX[2][2];
static const vector<short>& em(int r1,int c1,int r2,int c2){auto&M=EMX[c1][c2][r1*64+r2];if(!M.empty())return M;const Pts&A=P[c1][r1],&B=P[c2][r2];M.resize(A.x.size()*B.x.size());const int f1=c1!=c2&&c1==0?LA:1,f2=c1!=c2&&c2==0?LA:1;
  for(size_t i=0;i<A.x.size();i++)for(size_t j=0;j<B.x.size();j++){int e=0;for(int a=0;a<4;a++)if(A.x[i][a])for(int b=0;b<4;b++)e+=A.x[i][a]*B.x[j][b]*abs(f1*a-f2*b);M[i*B.x.size()+j]=e;}return M;}
struct Open{int r,c,g,n,R,xs,slack;vector<int> ch;};                             // ch: classes of branches;  slack: flavours that are still missing
struct Mem{int open;short mult;};struct Br{short n,R,xs,fl,n1;vector<PV> W;vector<Mem> m;};      // fl: what the branch contributes to the flavours of its parent;  n1: its own roots
static deque<Open> OP;static deque<Br> BR;static map<array<int,3>,vector<int>> BL;static const int ST=4;      // branches with at most ST nodes are stored
static string nd(const Open&o){return string(1,o.c?'s':'l')+(o.g?"a":"")+to_string(o.r);}
static string show(const Open&o,const string&box,const string&ex=""){string s=nd(o)+box;if(!o.ch.empty()||ex.size()){s+="(";for(size_t i=0;i<o.ch.size();i++){const Br&b=BR[o.ch[i]];s+=(i?" ":"")+(b.m[0].mult>1?to_string(b.m[0].mult)+"*":string())+show(OP[b.m[0].open],"")+(b.m.size()>1?"{"+to_string(b.m.size())+"}":string());}s+=(o.ch.size()&&ex.size()?" ":"")+ex+")";}return s;}
static set<int> S1,S2,S3;                                              // copies: values of t^2 of the integer lattice for one and for more components with half-odd fluxes
static int comps(const Open&o){int k=0;for(int c:o.ch){const Open&q=OP[BR[c].m[0].open];k+=comps(q)+(q.c==0&&o.c==1);}return k;}   // long components below o that do not contain o
static ll quiv=0,hit=0;static ofstream out;static vector<Val> Z0;
static bool lng(const Open&o){return !(FREE&&o.c==0&&o.r<2);}
// o as the root, with the values Z of its fluxes, n1: roots of the branches alone, ex: text of a branch that is not stored
static void finish(const Open&o,const vector<Val>&Z,int n1,const string&ex){const Pts&p=P[o.c][o.r];
  if(!FREE){if(o.R<DMIN||o.R>DM)return;int f0=max(1,o.slack);for(size_t i=0;i<p.x.size();i++)if(p.F[i]&&Z[i].B<INF)f0=max(f0,(2-Z[i].B+p.F[i]-1)/p.F[i]);       // least box for which all fluxes on this node have 2 Delta >= 2
    int k=0;if(!S1.empty()){k=comps(o);vector<char> st(1,o.c?'s':'l');char last=st[0];for(char q:ex){if(q=='(')st.push_back(last);else if(q==')')st.pop_back();else if(q=='l'||q=='s'){k+=q=='l'&&st.back()=='s';last=q;}}}
    for(int f=f0;f<=f0+60;f++){Val s{INF,0,0,0};for(size_t i=0;i<p.x.size();i++){Val z=Z[i];z.B+=f*p.F[i];add(s,z);}const int c2=o.n+2*s.c2,kk=k+(o.c==0&&f%2==0);if(s.B!=0||s.c0!=1||s.c1){puts("ERROR");exit(1);}
      if(S1.empty()){quiv++;if(c2<C2)break;if(c2==C2){hit++;out<<"D="<<o.R<<" "<<show(o,"["+to_string(f)+"]",ex)<<"\n";}}
      else{if(f>f0+4)break;if(!kk)continue;quiv++;if(S1.count(c2)||(kk>1&&S2.count(c2))||(kk>2&&S3.count(c2))){hit++;out<<"D="<<o.R<<" "<<show(o,"["+to_string(f)+"]",ex)<<" ; "<<c2<<" "<<kk<<"\n";}}}
    return;}
  if(o.c||o.slack>0||o.r<2||o.R-1<DMIN||o.R-1>DM)return;quiv++;Val s{INF,0,0,0};for(size_t i=0;i<p.x.size();i++)if(p.x[i][0])add(s,Z[i]);if(s.B!=0||s.c0!=1||s.c1)return;const int c2=o.n-1+s.c2+n1;if(c2>=C2){hit++;out<<"D="<<o.R-1<<" no box, t^2 "<<c2<<" "<<show(o,"",ex)<<"\n";}}
static bool closeup(const Open&o,const vector<Val>&Z,int Rp,int cp,int mult,vector<Val>&W){     // values of o as a branch at a parent node; false if it is bad by itself
  const bool lac=o.c!=cp;const int fin=mult*(lac&&o.c==0?LA:1)*Rp;if(fin<o.slack)return false;const vector<short>&E=em(Rp,cp,o.r,o.c);const size_t no=Z.size(),np=P[cp][Rp].x.size();W.resize(np);
  for(size_t x=0;x<np;x++){Val s{INF,0,0,0};for(size_t y=0;y<no;y++){Val z=Z[y];z.B+=mult*E[x*no+y];add(s,z);}W[x]=s;if(x==0&&(s.B!=0||s.c0!=1||s.c1||s.c2>o.n*o.n))return false;}return true;}
static int flp(const Open&o,int cp,int mult){return mult*(o.c!=cp&&cp==0?LA:1)*o.r;}
typedef function<void(const Open&,const vector<Val>&,int,const string&)> CB;
static void gen(int n,const CB&cb){                                                  // all open nodes with n nodes
  for(int c=0;c<2;c++)for(int g=0;g<=(XS>0);g++)for(int r=1+g;r<=DM+FREE-(n-1);r++){
    const Pts&p=P[c][r];Open o{r,c,g,1,r,g,g?2:2*r,{}};if(!lng(o))continue;vector<Val> Z(p.x.size());for(size_t i=0;i<p.x.size();i++)Z[i]={g?0:p.V[i],1,0,0};
    vector<int> L;for(int k=1;k<n&&k<=ST;k++){auto it=BL.find({r,c,k});if(it!=BL.end())L.insert(L.end(),it->second.begin(),it->second.end());}
    function<void(size_t,Open&,const vector<Val>&,int)> rec=[&](size_t i0,Open&a,const vector<Val>&Y,int n1){if(a.n==n){cb(a,Y,n1,"");return;}
      vector<Val> X(Y.size());for(size_t i=i0;i<L.size();i++){const Br&b=BR[L[i]];if(a.n+b.n>n)break;if(a.R+b.R>DM+FREE-(n-a.n-b.n)||a.xs+b.xs>XS)continue;for(size_t x=0;x<X.size();x++)X[x]=mul(Y[x],up(b.W[x]));a.n+=b.n;a.R+=b.R;a.xs+=b.xs;a.slack-=b.fl;a.ch.push_back(L[i]);rec(i,a,X,n1+b.n1);a.ch.pop_back();a.n-=b.n;a.R-=b.R;a.xs-=b.xs;a.slack+=b.fl;}};
    rec(0,o,Z,0);}
  if(n-1>ST){vector<Val> W,X;gen(n-1,[&](const Open&q,const vector<Val>&Z,int,const string&ex){                          // one branch with n-1 nodes
      for(int c=0;c<2;c++)for(int g=0;g<=(XS>0);g++)for(int r=1+g;r+q.R<=DM+FREE;r++)for(int mult=1;mult<=2;mult++){if(q.xs+g+(mult>1)>XS)continue;Open o{r,c,g,n,r+q.R,q.xs+g+(mult>1),(g?2:2*r)-flp(q,c,mult),{}};if(!lng(o)||!closeup(q,Z,r,c,mult,W))continue;
          const Pts&p=P[c][r];X.resize(W.size());for(size_t x=0;x<W.size();x++){X[x]=W[x];if(!g)X[x].B+=p.V[x];}cb(o,X,W[0].c2,(mult>1?"2*":"")+show(q,"",ex));}});}
  if(n-2>ST){vector<Val> W,X;gen(n-2,[&](const Open&q,const vector<Val>&Z,int,const string&ex){                          // one with n-2 nodes and one node
      for(int c=0;c<2;c++)for(int g=0;g<=(XS>0);g++)for(int r=1+g;r+q.R<DM+FREE;r++)for(int mult=1;mult<=2;mult++){if(q.xs+g+(mult>1)>XS)continue;Open o{r,c,g,n,0,0,0,{0}};if(!lng(o)||!closeup(q,Z,r,c,mult,W))continue;const Pts&p=P[c][r];X.resize(W.size());
          for(int bi:BL[{r,c,1}]){const Br&b=BR[bi];if(b.R+r+q.R>DM+FREE||q.xs+g+(mult>1)+b.xs>XS)continue;o.R=r+q.R+b.R;o.xs=q.xs+g+(mult>1)+b.xs;o.slack=(g?2:2*r)-flp(q,c,mult)-b.fl;o.ch[0]=bi;for(size_t x=0;x<W.size();x++){X[x]=mul(W[x],up(b.W[x]));if(!g)X[x].B+=p.V[x];}cb(o,X,W[0].c2+b.n1,(mult>1?"2*":"")+show(q,"",ex));}}});}}
int main(int argc,char**argv){if(argc<8)return 1;C2=atoi(argv[1]);RK=atoi(argv[2]);DMIN=atoi(argv[3]);DM=atoi(argv[4]);LA=atoi(argv[5]);XS=atoi(argv[6]);out.open(argv[7]);for(int i=8;i<argc;i++){string a=argv[i];if(a.substr(0,5)=="free=")FREE=atoi(a.c_str()+5);if(a=="copies"){       // dimensions of the subalgebras of sp(RANK) that are fixed by 2-subgroups of order 2, 4, 8 of the torus of the adjoint group: sums of sp(n_i), at most 2, 4, 8 terms, or of gl(n_i), at most 1, 2, 4 terms
      function<void(int,int,int,int,int)> go=[&](int left,int mx,int k,int a,int b){if(!left){if(k<=2)S1.insert(a);if(k<=4)S2.insert(a);if(k<=8)S3.insert(a);if(k<=1)S1.insert(b);if(k<=2)S2.insert(b);if(k<=4)S3.insert(b);return;}for(int v=min(left,mx);v>=1;v--)go(left-v,v,k+1,a+v*(2*v+1),b+v*v);};go(RK,RK,0,0,0);}}
  for(int c=0;c<2;c++){P[c].resize(DM+3);for(int r=0;r<=DM+2;r++)mk(P[c][r],r,c?LA:1);for(int d=0;d<2;d++)EMX[c][d].resize(64*64);}
  const clock_t t0=clock();auto T=[&]{return double(clock()-t0)/CLOCKS_PER_SEC;};const int top=RK+FREE;
  for(int n=1;n<=min(ST,top-1);n++){vector<vector<pair<Open,vector<Val>>>> dummy;size_t no=0;map<pair<int,int>,unordered_map<string,int>> cls;vector<Val> W;
    gen(n,[&](const Open&o,const vector<Val>&Z,int,const string&){no++;OP.push_back(o);const int oi=OP.size()-1;
      for(int cp=0;cp<2;cp++)for(int Rp=1;Rp+o.R<=DM+FREE-(top-1-n);Rp++){if(FREE&&cp==0&&Rp<2)continue;for(int mult=1;mult<=2;mult++){if(o.xs+(mult>1)>XS||!closeup(o,Z,Rp,cp,mult,W))continue;
          Br b;b.n=n;b.R=o.R;b.xs=o.xs+(mult>1);b.fl=flp(o,cp,mult);b.n1=W[0].c2;for(auto&v:W)b.W.push_back(pk(v));string key((const char*)&b.n,2);key.append((const char*)&b.R,2);key.append((const char*)&b.xs,2);key.append((const char*)&b.fl,2);for(auto&v:b.W){key.append((const char*)&v.B,2);key.push_back(v.c0);key.push_back(v.c1);key.push_back(v.c2);}
          auto&C=cls[{Rp,cp}];auto it=C.find(key);if(it==C.end()){b.m={{oi,(short)mult}};BR.push_back(b);C[key]=BR.size()-1;BL[{Rp,cp,n}].push_back(BR.size()-1);}else BR[it->second].m.push_back({oi,(short)mult});}}});
    printf("%d nodes: %zu open, %zu classes of branches, %.1fs\n",n,no,BR.size(),T());fflush(stdout);}
  ll cnt=0;for(int n=FREE?top:2;n<=top;n++){if((C2-n+FREE)%2&&!FREE)continue;gen(n,[&](const Open&o,const vector<Val>&Z,int n1,const string&ex){cnt++;finish(o,Z,n1,ex);});printf("%d nodes: %lld roots, %lld quivers, %lld in the output, %.1fs\n",n,cnt,quiv,hit,T());fflush(stdout);}
  printf("finished %lld quivers, %lld in the output, %.1fs\n",quiv,hit,T());}
