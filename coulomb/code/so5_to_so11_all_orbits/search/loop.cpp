// Search over quivers with exactly one closed loop (k >= 3 nodes on it, trees may hang from every node) of total rank D whose monopole formula agrees with a target through t^4.
// Node types: SO(2r) 'd', Sp(r) 'c', U(r) 'u', U(r) with an adjoint 'a'.  Edges '-', '=' (twice), '>' and '<' (double).  Colours: 0 long side, 1 short side, as in t2/tree4.cpp.
// Exponents are 2 Delta.  Every nonzero flux must have 2 Delta >= 2.  Then 2 Delta >= 2 max|m| (m counted in units of the short side), so t^4 needs |m| <= 2 on long and <= 4 on short nodes.
// Branches are merged into classes if all their data through t^4 agree.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef int16_t i16;typedef int32_t i32;typedef int64_t i64;typedef uint64_t u64;
struct Type{char T;int r,need;string name;};static vector<Type> TY;static int nt,nc,nz;
static int D,EMAX=4,ETOT=4,DMAX=0,RU=5,UMAX=5,KMAXN=99;static bool FULL=false,ADJ=false;static double T0;
struct Target{string name;int t2,t4,rk;};static vector<Target> TG;static int AMAX=0,BMAX=0;
static bool isU(int t){return TY[t].T=='u'||TY[t].T=='a';}static bool isAb(int t){return isU(t)||(TY[t].r==1&&TY[t].T=='d');}
static int dimv(int a,int b){return isU(a)&&isU(b)?TY[b].r:2*TY[b].r;}
static const int INF=9999;
struct Val{i16 B;i32 c0,c2,c4;};
static const i32 CM=1000000;static inline i32 cl(i64 x){return x>CM?CM:(i32)x;}
static inline void add(Val&a,Val b){if(b.B>=INF)return;if(a.B>=INF){a=b;return;}if(b.B<a.B)swap(a,b);int d=b.B-a.B;if(d&1){a.B=-1000;return;}if(d==0){a.c0=cl((i64)a.c0+b.c0);a.c2=cl((i64)a.c2+b.c2);a.c4=cl((i64)a.c4+b.c4);}else if(d==2){a.c2=cl((i64)a.c2+b.c0);a.c4=cl((i64)a.c4+b.c2);}else if(d==4)a.c4=cl((i64)a.c4+b.c0);}
static inline Val mul(const Val&a,const Val&b){if(a.B>=INF||b.B>=INF)return{INF,0,0,0};return{(i16)(a.B+b.B),cl((i64)a.c0*b.c0),cl((i64)a.c0*b.c2+(i64)a.c2*b.c0),cl((i64)a.c0*b.c4+(i64)a.c2*b.c2+(i64)a.c4*b.c0)};}
struct Pts{int n=0,n1=0;vector<vector<int>> x;vector<int> F;vector<Val> P;};static vector<Pts> PT;     // points in the order: |m| small first, so the first n1 points are enough for t^2
static const Pts& pts(int t,int col,int s){return PT[t*4+2*col+s];}
static void makepts(Pts&p,int t,int col,int s){if(col==1&&s==1)return;char T=TY[t].T;int r=TY[t].r;bool U=isU(t);
  for(int part=0;part<2;part++){int top1=col==1?4:(s?1:2),top=col==1?8:(s?3:4),lim=part?top:top1;vector<int> vals;for(int v=s;v<=lim;v+=2){vals.push_back(v);if(U&&v)vals.push_back(-v);}
    vector<int> cur;function<void(int)> rec=[&](int i){if((int)cur.size()==r){int mx=0;for(int v:cur)mx=max(mx,abs(v));if(part&&mx<=top1)return;p.x.push_back(cur);return;}for(int j=i;j<(int)vals.size();j++){cur.push_back(vals[j]);rec(j);cur.pop_back();}};rec(0);if(!part)p.n1=p.x.size();}
  p.n=p.x.size();
  for(auto&x:p.x){int V=0,F=0;bool z=false;for(int i=0;i<r;i++){F+=abs(x[i]);z|=x[i]==0;for(int j=i+1;j<r;j++)V-=U?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}if(T=='c')V-=4*F;if(T=='a')V=0;
    vector<int> degs;map<int,int> cnt;for(int v:x)cnt[U?v:abs(v)]++;for(auto&kv:cnt){int v=kv.first,c=kv.second;if(U||v)for(int j=1;j<=c;j++)degs.push_back(j);else if(T=='d'){for(int j=1;j<c;j++)degs.push_back(2*j);degs.push_back(c);}else for(int j=1;j<=c;j++)degs.push_back(2*j);}
    int d1=0,d2=0;for(int d:degs){d1+=d==1;d2+=d==2;}int w=T=='d'&&!z?2:1;p.F.push_back(F);p.P.push_back({(i16)(V/2),w,w*d1,w*(d1*(d1+1)/2+d2)});}}
static vector<vector<i16>> EM;                                                       // [kind][s][tp][tc] on the colours given by the kind; colour of '-' and '=' in colp
static int eix(int kind,int colp,int s,int tp,int tc){return (((kind*2+colp)*2+s)*nt+tp)*nt+tc;}
static void makeEM(){EM.resize(16*nt*nt);
  #pragma omp parallel for schedule(dynamic)
  for(int q=0;q<16*nt*nt;q++){int tc=q%nt,tp=q/nt%nt,s=q/nt/nt%2,colp=q/nt/nt/2%2,kind=q/nt/nt/4;if(kind==1&&!FULL)continue;if(kind>=2&&DMAX==0)continue;if(colp>=nc)continue;if(kind==2&&colp!=0)continue;if(kind==3&&colp!=1)continue;if(TY[tp].r+TY[tc].r>D)continue;
    int colc=kind<=1?colp:1-colp,sp=kind==3?0:s,sc=kind==2?0:s,ka=kind==2?2:1,kb=kind==3?2:1,m2=kind==1?2:1;const Pts&A=pts(tp,colp,sp),&B=pts(tc,colc,sc);bool uu=isU(tp)&&isU(tc);
    auto&M=EM[q];M.resize((size_t)A.n*B.n);for(int i=0;i<A.n;i++)for(int j=0;j<B.n;j++){int e=0;for(int x:A.x[i])for(int y:B.x[j])e+=uu?abs(ka*x-kb*y):abs(ka*x+kb*y)+abs(ka*x-kb*y);M[(size_t)i*B.n+j]=e*m2/2;}}}
static u64 mix(u64 x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
struct Key{u64 a,b;bool operator==(const Key&o)const{return a==o.a&&b==o.b;}};struct KH{size_t operator()(const Key&k)const{return k.a;}};
struct Hs{u64 a=1,b=2;void f(i64 v){a=mix(a^(u64)v)+0x9E3779B97F4A7C15ULL;b=mix(b+(u64)v*0xff51afd7ed558ccdULL)^(b<<7);}Key k(){return{a,b};}};
typedef vector<Val> Sheet;                                                            // one value for each point, empty if the sheet is not allowed
struct Head{i16 slack=0,con=0,ex=0,nd=0,nU=0,np=1;bool hasU=false;};
struct Open{Head h;vector<Sheet> g;int z=0,r=0;vector<vector<int>> der;};struct Src{int o;i16 kind,e;};struct Closed{Head h;vector<Sheet> f;int zp=0,r=0;vector<Src> src;};
static Key keyS(const Head&h,const vector<Sheet>&g,i64 x){Hs H;for(i64 v:{(i64)h.slack,(i64)h.con,(i64)h.ex,(i64)h.nd,(i64)h.nU,(i64)h.np,(i64)h.hasU,x})H.f(v);for(auto&s:g){H.f(-7);for(auto&v:s){H.f(v.B);H.f(v.c0);H.f(v.c2);H.f(v.c4);}}return H.k();}
static vector<vector<vector<Open>>> OP;static vector<vector<vector<Closed>>> CL;      // [z][rank]
static Open root(int z){int t=z%nt,col=z/nt;Open o;o.z=z;o.r=TY[t].r;o.h.slack=TY[t].need;o.h.nU=isAb(t);for(int s=0;s<2;s++)o.g.push_back(pts(t,col,s).P);return o;}
static bool addChild(const Open&S,const Closed&c,Open&N){N.z=S.z;N.r=S.r+c.r;N.h=S.h;N.h.slack-=c.h.con;N.h.ex+=c.h.ex;N.h.nd+=c.h.nd;N.h.nU+=c.h.nU;N.h.np=S.h.np*c.h.np;N.h.hasU=S.h.hasU||c.h.hasU;N.g.assign(2*N.h.np,{});
  for(int p1=0;p1<S.h.np;p1++)for(int p2=0;p2<c.h.np;p2++)for(int s=0;s<2;s++){auto&x=S.g[2*p1+s];auto&y=c.f[2*p2+s];if(x.empty()||y.empty())continue;auto&g=N.g[2*(p1+S.h.np*p2)+s];g.resize(x.size());for(size_t i=0;i<x.size();i++)g[i]=mul(x[i],y[i]);}
  return N.g[0][0].c2<=AMAX&&N.g[0][0].c4<=BMAX;}
static bool goodSoFar(const Open&o){int t=o.z%nt,col=o.z/nt;const Pts&P=pts(t,col,0);int e=min(EMAX,ETOT-o.h.ex);for(int i=1;i<P.n;i++)if(o.g[0][i].B+(o.h.slack+e)*P.F[i]/2<2)return false;return true;}
static bool closeB(const Open&o,int zp,int kind,int f,Closed&c){int t=o.z%nt,col=o.z/nt,tp=zp%nt,colp=zp/nt;bool newp=kind==3;int np=o.h.np*(newp?2:1);c.f.assign(2*np,{});c.h=o.h;c.h.np=np;c.zp=zp;c.r=o.r;
  for(int p=0;p<o.h.np;p++)for(int s=0;s<2;s++){auto&G=o.g[2*p+s];if(G.empty())continue;if(s==1&&(f&1))continue;const Pts&Q=pts(t,col,s);
    for(int sp=0;sp<2;sp++){if(kind<=1&&sp!=s)continue;if(kind==3&&sp!=0)continue;const Pts&A=pts(tp,colp,sp);if(!A.n)continue;auto&M=EM[eix(kind,colp,kind==2?sp:s,tp,t)];
      int q=newp?p+o.h.np*s:p;Sheet F(A.n,Val{INF,0,0,0});bool bad=false;
      for(int i=0;i<A.n&&!bad;i++)for(int j=0;j<Q.n;j++){Val v=G[j];if(v.B>=INF)continue;v.B+=f*Q.F[j]/2+M[(size_t)i*Q.n+j];if(q==0&&sp==0&&i==0&&j>0&&v.B<2)return false;if(i==0&&A.F[i]==0&&!(q==0&&j==0)&&v.B<2){bad=true;break;}add(F[i],v);if(F[i].B<=-1000){bad=true;break;}}
      if(bad){if(q==0&&sp==0)return false;continue;}
      c.f[2*q+sp]=F;}}
  return c.f[0][0].c2<=AMAX&&c.f[0][0].c4<=BMAX;}
// ---------- loops
struct LN{int z;const Open*o;};
static void loopEval(const vector<LN>&v,const vector<int>&kd,const vector<int>&f,const vector<int>&sh,bool full,bool&good,i64&T2,i64&T4){      // sh: sheet index of every node; kd[i]: edge from i to i+1 (mod k)
  int k=v.size();good=true;T2=T4=0;bool zero=true;for(int x:sh)zero&=x==0;
  auto PP=[&](int i)->const Pts&{return pts(v[i].z%nt,v[i].z/nt,sh[i]%2);};auto NN=[&](int i){return full?PP(i).n:PP(i).n1;};
  auto mat=[&](int i,int j)->const vector<i16>&{int zi=v[i].z,kind=kd[i];int s=kind==3?sh[j]%2:sh[i]%2;return EM[eix(kind,zi/nt,s,zi%nt,v[j].z%nt)];};
  Val tot{INF,0,0,0};Val zp{0,1,0,0};bool havez=true;for(int i=0;i<k;i++)if(PP(i).F[0]!=0)havez=false;
  int n0=NN(0);vector<Val> X,Y;
  for(int a=0;a<n0;a++){Val g0=v[0].o->g[sh[0]][a];if(g0.B>=INF)continue;g0.B+=f[0]*PP(0).F[a]/2;bool z0=havez&&a==0;int n=NN(1);X.assign(n,{INF,0,0,0});
    {auto&M=mat(0,1);int w=PP(1).n;for(int j=0;j<n;j++){if(z0&&j==0)continue;Val x=mul(g0,v[1].o->g[sh[1]][j]);if(x.B>=INF)continue;x.B+=M[(size_t)a*w+j]+f[1]*PP(1).F[j]/2;X[j]=x;}}
    Val Z=z0?mul(g0,v[1].o->g[sh[1]][0]):Val{INF,0,0,0};
    for(int i=1;i+1<k;i++){auto&M=mat(i,i+1);const Pts&Q=PP(i+1);int m=NN(i+1),w=Q.n;Y.assign(m,{INF,0,0,0});
      for(int j=0;j<m;j++){Val s{INF,0,0,0};for(int b=0;b<n;b++){if(X[b].B>=INF)continue;Val x=X[b];x.B+=M[(size_t)b*w+j];add(s,x);if(s.B<=-1000){good=false;return;}}
        if(z0&&j>0){Val x=Z;x.B+=M[j];add(s,x);if(s.B<=-1000){good=false;return;}}
        Val y=mul(s,v[i+1].o->g[sh[i+1]][j]);if(y.B<INF)y.B+=f[i+1]*Q.F[j]/2;Y[j]=y;}
      if(z0)Z=mul(Z,v[i+1].o->g[sh[i+1]][0]);X.swap(Y);n=m;}
    auto&M=mat(k-1,0);int w=PP(0).n;for(int b=0;b<n;b++){if(X[b].B>=INF)continue;Val x=X[b];x.B+=M[(size_t)b*w+a];if(x.B<2||(x.B&1)){good=false;return;}add(tot,x);}
    if(z0){if(zero)zp=Z;else{Val x=Z;if(x.B<INF){if(x.B<2){good=false;return;}add(tot,x);}}}}
  if(havez&&zero){T2+=zp.c2;T4+=zp.c4;}
  if(tot.B==2){T2+=tot.c0;T4+=tot.c2;}else if(tot.B==4)T4+=tot.c0;}
static vector<vector<int>> SUBG[7];
static void initsub(int n){int N=1<<n;set<vector<int>> A;A.insert({0});bool ch=true;while(ch){ch=false;vector<vector<int>> B(A.begin(),A.end());for(auto&g:B)for(int x=1;x<N;x++){if(find(g.begin(),g.end(),x)!=g.end())continue;set<int> h(g.begin(),g.end());for(int y:g)h.insert(x^y);vector<int> w(h.begin(),h.end());if(A.insert(w).second)ch=true;}}SUBG[n].assign(A.begin(),A.end());}
static const char*KS[4]={"-","=",">","<"};
struct TR{int t,f;vector<pair<int,TR>> ch;};
static void allO(const Open&o,int f,vector<TR>&out,size_t cap){for(auto&d:o.der){vector<TR> cur(1);cur[0].t=o.z%nt;cur[0].f=f;for(int ci:d){int q=ci>>20,j=ci&0xfffff;const Closed&c=CL[o.z][q][j];vector<pair<int,TR>> v;for(auto&s:c.src){int zc=s.o>>24;const Open&p=OP[zc][q][s.o&0xffffff];int cc=(s.kind==1||s.kind==3?2:1)*dimv(zc%nt,o.z%nt);vector<TR> w;allO(p,p.h.slack+s.e-cc,w,cap);for(auto&x:w)v.push_back({s.kind,x});}
      vector<TR> nx;for(auto&x:cur)for(auto&y:v){if(nx.size()>=cap)break;TR z=x;z.ch.push_back(y);nx.push_back(z);}cur.swap(nx);}for(auto&x:cur)if(out.size()<cap)out.push_back(x);}}
static int put(const TR&T,vector<string>&N,vector<string>&E){int me=N.size();N.push_back(TY[T.t].name+(T.f?"["+to_string(T.f)+"]":""));for(auto&c:T.ch){int k=c.first;size_t at=E.size();E.push_back("");int h=put(c.second,N,E);E[at]=to_string(me)+KS[k]+to_string(h);}return me;}
int main(int argc,char**argv){
  // loop D EMAX ETOT DMAX targets out [full adj ru= k= RMAX=]
  D=atoi(argv[1]);EMAX=atoi(argv[2]);ETOT=atoi(argv[3]);DMAX=atoi(argv[4]);T0=omp_get_wtime();
  for(int i=7;i<argc;i++){string o=argv[i];if(o=="full")FULL=true;else if(o=="adj")ADJ=true;else if(o.substr(0,3)=="ru=")RU=atoi(o.c_str()+3);else if(o.substr(0,2)=="k=")KMAXN=atoi(o.c_str()+2);}
  {ifstream f(argv[5]);string line;UMAX=0;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);Target t;i64 one;s>>t.name>>one>>t.t2>>t.t4;int N=3;while(N*(N-1)/2<t.t2)N++;t.rk=N/2;TG.push_back(t);AMAX=max(AMAX,t.t2);BMAX=max(BMAX,t.t4);UMAX=max(UMAX,t.rk);}}
  for(int n=0;n<=5;n++)initsub(n);
  for(char T:string("dcu"))for(int r=1;r<=min(T=='u'?RU:6,D-2);r++)TY.push_back({T,r,T=='d'?4*r-2:T=='c'?4*r+2:2*r,string(1,T)+to_string(r)});
  if(ADJ)for(int r=2;r<=min(RU,D-2);r++)TY.push_back({'a',r,2,"a"+to_string(r)});
  nt=TY.size();nc=DMAX>0?2:1;nz=nt*nc;PT.resize(nt*4);for(int z=0;z<nt*4;z++)if(z/2%2<nc)makepts(PT[z],z/4,z/2%2,z%2);makeEM();
  int R=D-2;OP.assign(nz,vector<vector<Open>>(R+1));CL.assign(nz,vector<vector<Closed>>(R+1));
  for(int r=1;r<=R;r++){i64 no=0,ncl=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:no)
    for(int zz=0;zz<nz;zz++){int z=nz-1-zz;int rho=TY[z%nt].r;if(rho>r)continue;unordered_map<Key,int,KH> ix;auto&L=OP[z][r];vector<int> ch;
      function<void(int,int,int,const Open&)> rec=[&](int q0,int j0,int rem,const Open&S){if(rem==0){Key k=keyS(S.h,S.g,0);auto it=ix.find(k);if(it==ix.end()){ix[k]=L.size();L.push_back(S);L.back().der={ch};}else L[it->second].der.push_back(ch);return;}
        for(int q=q0;q<=rem;q++){if(rem-q&&rem-q<q)continue;auto&V=CL[z][q];for(int j=q==q0?j0:0;j<(int)V.size();j++){auto&c=V[j];if(S.h.slack-c.h.con+EMAX-1<0||S.h.ex+c.h.ex>ETOT||S.h.nd+c.h.nd>DMAX||S.h.nU+c.h.nU>UMAX)continue;Open N;if(!addChild(S,c,N)||!goodSoFar(N))continue;ch.push_back(q<<20|j);rec(q,j,rem-q,N);ch.pop_back();}}};
      rec(1,0,r-rho,root(z));no+=L.size();}
    if(r<=D-3||true){vector<unordered_map<Key,int,KH>> ix(nz);vector<omp_lock_t> lk(nz);for(auto&l:lk)omp_init_lock(&l);vector<pair<int,int>> jobs;for(int z=0;z<nz;z++)for(size_t j=0;j<OP[z][r].size();j++)jobs.push_back({z,(int)j});
      if(r<R)
      #pragma omp parallel for schedule(dynamic,16)
      for(size_t w=0;w<jobs.size();w++){int z=jobs[w].first,j=jobs[w].second;const Open&o=OP[z][r][j];int t=z%nt,col=z/nt;
        for(int zp=0;zp<nz;zp++){int tp=zp%nt,colp=zp/nt;if(TY[tp].r>R-r)continue;if(TY[t].T=='u'&&TY[t].r==1&&!o.h.hasU&&!isU(tp))continue;
          for(int kind=0;kind<4;kind++){if(kind==1&&!FULL)continue;if(kind<=1&&colp!=col)continue;if(kind==2&&!(colp==0&&col==1))continue;if(kind==3&&!(colp==1&&col==0))continue;if(o.h.nd+(kind>=2)>DMAX)continue;
            int con=(kind==1||kind==2?2:1)*dimv(tp,t);if(con>TY[tp].need+EMAX)continue;int cc=(kind==1||kind==3?2:1)*dimv(t,tp);
            for(int e=0;e<=EMAX&&o.h.ex+e<=ETOT;e+=2){int f=o.h.slack+e-cc;if(f<0)continue;Closed c;if(!closeB(o,zp,kind,f,c))continue;c.h.slack=0;c.h.con=con;c.h.ex=o.h.ex+e;c.h.nd=o.h.nd+(kind>=2);c.h.hasU=isU(t);Key k=keyS(c.h,c.f,1);
              omp_set_lock(&lk[zp]);auto it=ix[zp].find(k);if(it==ix[zp].end()){ix[zp][k]=CL[zp][r].size();c.src={{z<<24|j,(i16)kind,(i16)e}};CL[zp][r].push_back(std::move(c));}else CL[zp][r][it->second].src.push_back({z<<24|j,(i16)kind,(i16)e});omp_unset_lock(&lk[zp]);}}}}
      for(int z=0;z<nz;z++)ncl+=CL[z][r].size();}
    fprintf(stderr,"branches rank %2d: open %9lld closed %9lld  %.1fs\n",r,(long long)no,(long long)ncl,omp_get_wtime()-T0);}
  // decorated nodes that can lie on a loop: list by z, rank
  struct DN{int z,r,j;};vector<DN> L;for(int r=1;r<=R;r++)for(int z=0;z<nz;z++)for(size_t j=0;j<OP[z][r].size();j++){int mn=isU(z%nt)?2:4;if(OP[z][r][j].h.slack+EMAX-OP[z][r][j].h.ex<mn&&OP[z][r][j].h.slack+EMAX<mn)continue;L.push_back({z,r,(int)j});}
  vector<vector<vector<int>>> BY(nz,vector<vector<int>>(R+1));for(int i=0;i<(int)L.size();i++)BY[L[i].z][L[i].r].push_back(i);       // increasing in i
  fprintf(stderr,"decorated nodes %zu\n",L.size());
  i64 nloop=0,ng=0,n2=0,n4=0;vector<string> out;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:nloop,ng,n2,n4)
  for(int w=0;w<(int)L.size();w++){int i0=L.size()-1-w;auto&A=L[i0];const Open&oa=OP[A.z][A.r][A.j];if(A.r>D-2)continue;
    vector<LN> v={{A.z,&oa}};vector<int> id={i0},kd,con={0},ee,ff;                                                                    // con[i]: contribution of the left neighbour
    function<void(int,int,int,int)> rec=[&](int rem,int ex,int nd,int nU){int i=v.size()-1;int z=v[i].z,t=z%nt,col=z/nt;
      for(int zp=0;zp<nz;zp++){int t2=zp%nt,c2=zp/nt;
        for(int kind=0;kind<4;kind++){if(kind==1&&!FULL)continue;if(kind<=1&&c2!=col)continue;if(kind==2&&!(col==0&&c2==1))continue;if(kind==3&&!(col==1&&c2==0))continue;if(nd+(kind>=2)>DMAX)continue;
          int toMe=(kind==1||kind==2?2:1)*dimv(t,t2),toHim=(kind==1||kind==3?2:1)*dimv(t2,t);
          // close the loop with an edge to the first node
          if(rem==0){if(zp!=v[0].z||v.size()<3)continue;vector<int> k2=kd;k2.push_back(kind);int k=v.size();
            // e of every node: all choices with the total <= ETOT, f >= 0
            vector<int> base(k);for(int q=0;q<k;q++){int rt=q==k-1?toMe:0,lf=q==0?toHim:con[q];if(q<k-1){int zz=v[q].z,z3=v[q+1].z;rt=(k2[q]==1||k2[q]==2?2:1)*dimv(zz%nt,z3%nt);}base[q]=v[q].o->h.slack-lf-rt;}
            // U(1) without a U neighbour is SO(2)
            bool skip=false;for(int q=0;q<k;q++){int tt=v[q].z%nt;if(TY[tt].T=='u'&&TY[tt].r==1&&!v[q].o->h.hasU&&!isU(v[(q+1)%k].z%nt)&&!isU(v[(q+k-1)%k].z%nt))skip=true;}if(skip)continue;
            vector<int> f(k),e(k);function<void(int,int)> pick=[&](int q,int left){if(q==k){
                // canonical among rotations and reflections
                vector<array<int,3>> s0,best;auto seq=[&](int st,int dir){vector<array<int,3>> s;for(int a=0;a<k;a++){int p=((st+dir*a)%k+k)%k;int kk=dir>0?k2[p]:k2[((p-1)%k+k)%k];if(dir<0&&kk>=2)kk=5-kk;s.push_back({id[p],e[p],kk});}return s;};
                s0=seq(0,1);for(int st=0;st<k;st++)for(int dir:{1,-1}){if(id[st]!=id[0])continue;auto s=seq(st,dir);if(s>s0)return;}
                nloop++;
                // sheets: arcs of long nodes on the loop share s
                vector<int> arc(k,-1);int na=0;for(int q=0;q<k;q++)if(v[q].z/nt==0&&arc[q]<0){int st=q;while(true){int p=(st+k-1)%k;if(v[p].z/nt!=0||p==q)break;st=p;}int p=st;while(arc[p]<0&&v[p].z/nt==0){arc[p]=na;p=(p+1)%k;}na++;}
                int nb=na;vector<int> pb(k);for(int q=0;q<k;q++){pb[q]=nb;int l=0;while((1<<l)<v[q].o->h.np)l++;nb+=l;}if(nb>5)return;
                vector<i64> S2(1<<nb,-1),S4(1<<nb,-1);auto sheets=[&](int x){vector<int> sh(k);for(int q=0;q<k;q++){int s=arc[q]>=0?(x>>arc[q])&1:0;int l=0;while((1<<l)<v[q].o->h.np)l++;int p=(x>>pb[q])&((1<<l)-1);sh[q]=2*p+s;}return sh;};
                auto okSheet=[&](const vector<int>&sh){for(int q=0;q<k;q++){if(v[q].o->g[sh[q]].empty())return false;if(sh[q]%2&&(f[q]&1))return false;}return true;};
                bool good;i64 a,b;auto sh0=sheets(0);loopEval(v,k2,f,sh0,false,good,a,b);if(!good||a>AMAX)return;ng++;S2[0]=a;
                for(int x=1;x<(1<<nb);x++){auto sh=sheets(x);if(!okSheet(sh))continue;loopEval(v,k2,f,sh,false,good,a,b);if(good)S2[x]=a;}
                bool any=false;for(auto&G:SUBG[nb]){i64 T=0;bool ok=true;for(int x:G){if(S2[x]<0){ok=false;break;}T+=S2[x];}if(!ok)continue;for(auto&t:TG)if(t.t2==T&&nU<=t.rk)any=true;}if(!any)return;n2++;
                for(int x=0;x<(1<<nb);x++)if(S2[x]>=0){auto sh=sheets(x);loopEval(v,k2,f,sh,true,good,a,b);if(!good){S2[x]=-1;if(!x)return;}else S4[x]=b;}
                for(auto&G:SUBG[nb]){i64 T=0,U=0;bool ok=true;for(int x:G){if(S2[x]<0){ok=false;break;}T+=S2[x];U+=S4[x];}if(!ok)continue;for(auto&t:TG)if(t.t2==T&&t.t4==U){n4++;
                  vector<vector<TR>> W(k);for(int q=0;q<k;q++)allO(*v[q].o,f[q],W[q],200);vector<int> ix(k,0);int cnt=0;while(cnt++<3000){vector<string> N,E;vector<int> me(k);for(int q=0;q<k;q++)me[q]=put(W[q][ix[q]],N,E);for(int q=0;q<k;q++)E.push_back(to_string(me[q])+KS[k2[q]]+to_string(me[(q+1)%k]));
                    string s=t.name+" |";for(auto&n:N)s+=" "+n;s+=" |";for(auto&n:E)s+=" "+n;
                    #pragma omp critical
                    out.push_back(s);
                    int q=0;while(q<k&&++ix[q]==(int)W[q].size())ix[q++]=0;if(q==k)break;}}}
                return;}
              for(int x=0;x<=min(left,EMAX);x+=2){if(base[q]+x<0)continue;e[q]=x;f[q]=base[q]+x;pick(q+1,left-x);}};
            pick(0,ETOT-ex);continue;}
          if((int)v.size()>=KMAXN)continue;
          if(toMe+con[i]>v[i].o->h.slack+EMAX)continue;                                                                               // room at node i
          int need=max(0,(int)(con[i]+toMe-v[i].o->h.slack));if(i==0){}else if(ex+need>ETOT)continue;
          for(int r=1;r<=rem;r++){int left=rem-r;if(left==0&&v.size()<2)continue;for(int c:BY[zp][r]){if(c>i0)break;const Open&o=OP[zp][r][L[c].j];if(toHim>o.h.slack+EMAX)continue;if(ex+need*(i>0)+o.h.ex>ETOT||nd+(kind>=2)+o.h.nd>DMAX||nU+o.h.nU>UMAX)continue;
              v.push_back({zp,&o});id.push_back(c);kd.push_back(kind);con.push_back(toHim);rec(left,ex+o.h.ex,nd+(kind>=2)+o.h.nd,nU+o.h.nU);v.pop_back();id.pop_back();kd.pop_back();con.pop_back();}}}}};
    rec(D-A.r,oa.h.ex,oa.h.nd,oa.h.nU);}
  sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());ofstream g(argv[6]);for(auto&s:out)g<<s<<"\n";
  printf("#TOTAL D=%d EMAX=%d ETOT=%d DMAX=%d%s%s ru=%d : loops %lld, good %lld, pass t2 %lld, pass t4 %lld, %.0fs\n",D,EMAX,ETOT,DMAX,FULL?" full":"",ADJ?" adj":"",RU,(long long)nloop,(long long)ng,(long long)n2,(long long)n4,omp_get_wtime()-T0);
}
