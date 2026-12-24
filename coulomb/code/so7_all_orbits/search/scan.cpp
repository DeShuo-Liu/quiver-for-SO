// Fast scan of tree quivers (nodes SO(2r), SO(2r+1), Sp(r), optionally U(r); ordinary / double / triple / full edges).
// Every tree of total rank R is a centre node plus branches of rank <= R/2.  The monopole sum of each branch, as a function of
// the flux of the node it hangs from, is computed once and reused, so a tree costs about a microsecond.
// Units: u = t^(1/2);  all exponents are 2*(2 Delta) in powers of u.  Fluxes are stored doubled.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef int16_t i16; typedef int32_t i32; typedef int64_t i64; typedef uint64_t u64; typedef uint8_t u8; typedef int8_t i8;
static const int KM=24;
struct TypeInfo{char T;int r;int need;string name;int adj=0;};
static vector<TypeInfo> TY;
struct Pts{int n=0;vector<vector<int>> x;vector<int> V,F;vector<array<i32,KM+1>> P;};
struct Level{int K2;vector<array<Pts,2>> pts;mutable vector<atomic<vector<i16>*>> em;};          // em: edge matrices, index below
static Level LV[6];static int LMAX=4;
// kinds: 0 'o' (1,1); 1 'L' parent long (2,1); 2 'R' child long (1,2); 3 'e' ordinary twice; 4 'M' (3,1); 5 'N' (1,3)
static const int KP[6]={1,2,1,1,3,1},KC[6]={1,1,2,1,1,3},REV[6]={0,2,1,3,5,4};
static const char*KSYM[6]={"-",">","<","=",">>","<<"};
static bool multi(int k){return k==1||k==2||k==4||k==5;}
static bool ties(int k){return k==0||k==3;}
static int eidx(int ta,int sa,int tb,int sb,int k){int n=TY.size();return (((ta*2+sa)*n+tb)*2+sb)*6+k;}
static int dimv(int a,int b){                        // number of half-hypers (or fundamentals for U) that node a sees from one node b
  char A=TY[a].T,B=TY[b].T;int r=TY[b].r;
  if(A=='u'&&B=='u')return r;
  return B=='b'?2*r+1:2*r;}
static void makepts(Pts&p,int t,int s,int B,int K2,int SM){
  char T=TY[t].T;int r=TY[t].r;vector<int> vals;
  if(T=='u'){for(int v=2*B;v>=-2*B;v--)if(((v%2)+2)%2==s)vals.push_back(v);}
  else for(int v=2*B;v>=0;v--)if(v%2==s)vals.push_back(v);
  vector<int> cur;
  function<void(int)> rec=[&](int i){
    if((int)cur.size()==r){
      p.x.push_back(cur);
      if(T=='d'&&cur.back()>0){auto c=cur;c.back()=-c.back();p.x.push_back(c);}
      return;}
    for(int j=i;j<(int)vals.size();j++){int sm=abs(vals[j]);for(int v:cur)sm+=abs(v);if(sm+(T=='u'?0:s*(r-1-(int)cur.size()))>2*SM+(s?r:0))continue;cur.push_back(vals[j]);rec(j);cur.pop_back();}};
  rec(0);p.n=p.x.size();
  for(auto&x:p.x){
    int V=0,F=0;for(int i=0;i<r;i++){F+=abs(x[i]);for(int j=i+1;j<r;j++)V-=(T=='u')?2*abs(x[i]-x[j]):2*(abs(x[i]+x[j])+abs(x[i]-x[j]));}
    if(T=='b')V-=2*F;if(T=='c')V-=4*F;
    if(TY[t].adj)V=0;p.V.push_back(V);p.F.push_back(F);
    vector<int> degs;map<int,int> cnt;for(int v:x)cnt[T=='u'?v:abs(v)]++;
    for(auto&kv:cnt){int v=kv.first,c=kv.second;
      if(T=='u'||v!=0)for(int j=1;j<=c;j++)degs.push_back(j);
      else if(T=='d'){for(int j=1;j<c;j++)degs.push_back(2*j);degs.push_back(c);}
      else for(int j=1;j<=c;j++)degs.push_back(2*j);}
    array<i32,KM+1> P;P.fill(0);P[0]=1;
    for(int d:degs)for(int i=4*d;i<=K2;i++)P[i]+=P[i-4*d];
    p.P.push_back(P);}
}
static void initlevel(Level&L,int K2,vector<int> Bs,int SM){
  L.K2=K2;int n=TY.size();L.pts.resize(n);
  for(int t=0;t<n;t++)for(int s=0;s<2;s++)makepts(L.pts[t][s],t,s,Bs[min(TY[t].r,(int)Bs.size())-1],K2,max(SM,TY[t].r==1?1000:SM));
  L.em=vector<atomic<vector<i16>*>>(n*2*n*2*6);for(auto&x:L.em)x=nullptr;
}
static const vector<i16>& getem(const Level&L,int a,int sa,int b,int sb,int k){
  int ix=eidx(a,sa,b,sb,k);auto*p=L.em[ix].load(memory_order_acquire);if(p)return *p;
  const Pts&A=L.pts[a][sa];const Pts&Bp=L.pts[b][sb];auto*Mp=new vector<i16>((size_t)A.n*Bp.n);auto&M=*Mp;
  bool uu=TY[a].T=='u'&&TY[b].T=='u';
  for(int i=0;i<A.n;i++)for(int j=0;j<Bp.n;j++){int e=0;
    for(int xa:A.x[i])for(int yb:Bp.x[j]){int p=KP[k]*xa,q=KC[k]*yb;e+=uu?abs(p-q):abs(p+q)+abs(p-q);}
    if(TY[a].T=='b')for(int yb:Bp.x[j])e+=KC[k]*abs(yb);
    if(TY[b].T=='b')for(int xa:A.x[i])e+=KP[k]*abs(xa);
    if(k==3)e*=2;
    M[(size_t)i*Bp.n+j]=e;}
  vector<i16>*ex=nullptr;if(L.em[ix].compare_exchange_strong(ex,Mp))return *Mp;delete Mp;return *ex;}
struct Child{i32 open;u8 kind;i8 e;};
struct Open{u8 tau,rank,nd,ex,ncomp;i16 slack;vector<Child> ch;u64 h;vector<i16> gb[2];vector<i32> gc[2];};
static vector<Open> OP;static vector<vector<int>> byrank;
static int R,RMAX,EMAX,ETOT,DMAX;static bool FULL=false,TRIP=false,SAMEO=false,FULLU=false,ADJ=false;static int MINPAR=2;static string TYPES="dbc";static int RU=4;
static int S0=8,S1=7,S2=9,S3=11,S4=13;
static u64 mix(u64 x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
static u64 childhash(int open,int kind,int e){return mix(OP[open].h*0x9E3779B97F4A7C15ULL+kind*1000003ULL+e*7919ULL+12345);}
static bool allowed(int a,int b,int k){
  char A=TY[a].T,B=TY[b].T;bool so_a=(A=='d'||A=='b'),so_b=(B=='d'||B=='b');
  if(k==0){if(A=='u'||B=='u')return true;if(so_a!=so_b)return true;return SAMEO;}
  if(k==3)return (A=='u'||B=='u')?FULLU:FULL; if(k==4||k==5)return TRIP;return true;}
static bool isSO(int t){return TY[t].T=='d'||TY[t].T=='b';}
// closed branch function: F(s_par,pattern,point of parent)
static void closeF(const Level&L,const Open&o,const vector<i16>*gb,const vector<i32>*gc,int par,int kind,int f,vector<i16>&fb,vector<i32>&fc,int sp){
  int K=L.K2,W=K+1,ni=1<<o.ncomp;const Pts&PP=L.pts[par][sp];int n=PP.n;
  int nr=ties(kind)?1:2;int np=ni*nr;size_t ob=fb.size(),oc=fc.size();fb.resize(ob+(size_t)np*n);fc.resize(oc+(size_t)np*n*W,0);
  for(int q=0;q<nr;q++){int sr=ties(kind)?sp:q;const Pts&Q=L.pts[o.tau][sr];const i16*M=getem(L,par,sp,o.tau,sr,kind).data();int m=Q.n;
    vector<int> b1(m);
    for(int p=0;p<ni;p++){
      const i16*gB=gb[sr].data()+(size_t)p*m;const i32*gC=gc[sr].data()+(size_t)p*m*W;
      for(int j=0;j<m;j++)b1[j]=gB[j]+f*Q.F[j];
      int pat=ties(kind)?p:(2*p+q);
      i16*FB=fb.data()+ob+(size_t)pat*n;i32*FC=fc.data()+oc+(size_t)pat*n*W;
      for(int i=0;i<n;i++){const i16*mi=M+(size_t)i*m;int mn=INT_MAX;
        for(int j=0;j<m;j++){int e=b1[j]+mi[j];if(e<mn)mn=e;}
        FB[i]=mn;i32*D=FC+(size_t)i*W;
        for(int j=0;j<m;j++){int d=b1[j]+mi[j]-mn;if(d<=K){const i32*S=gC+(size_t)j*W;for(int c=0;c+d<=K;c++)D[c+d]+=S[c];}}}}}
}
static void mulInto(int K,int n,const vector<i16>&ab,const vector<i32>&ac,int na,const i16*bb,const i32*bc,int nb,vector<i16>&rb,vector<i32>&rc){
  int W=K+1;rb.assign((size_t)na*nb*n,0);rc.assign((size_t)na*nb*n*W,0);
  for(int q=0;q<nb;q++)for(int p=0;p<na;p++){int pat=p+na*q;
    for(int i=0;i<n;i++){size_t ia=(size_t)p*n+i,ib=(size_t)q*n+i,ir=(size_t)pat*n+i;rb[ir]=ab[ia]+bb[ib];
      const i32*A=&ac[ia*W],*B=bc+ib*W;i32*D=&rc[ir*W];
      for(int x=0;x<=K;x++)if(A[x])for(int y=0;x+y<=K;y++)D[x+y]+=A[x]*B[y];}}
}
static void initG(const Level&L,int t,int s,vector<i16>&b,vector<i32>&c){
  const Pts&P=L.pts[t][s];int W=L.K2+1;b.resize(P.n);c.resize((size_t)P.n*W);
  for(int i=0;i<P.n;i++){b[i]=P.V[i];for(int k=0;k<W;k++)c[(size_t)i*W+k]=P.P[i][k];}
}
static int fOf(const Open&o,int par,int kind,int e){return o.slack+e-KC[kind]*(kind==3?2:1)*dimv(o.tau,par);}
static int seen(int par,int ch,int kind){return KP[kind]*(kind==3?2:1)*dimv(par,ch);}
// generic evaluation at another level, with a cache
struct Cache{unordered_map<int,pair<array<vector<i16>,2>,array<vector<i32>,2>>> G;};
static void openG(const Level&L,int id,Cache&C,array<vector<i16>,2>&b,array<vector<i32>,2>&c);
static void nodeG(const Level&L,int tau,const vector<Child>&ch,Cache&C,array<vector<i16>,2>&b,array<vector<i32>,2>&c,int&np){
  np=1;for(int s=0;s<2;s++)initG(L,tau,s,b[s],c[s]);
  for(auto&k:ch){const Open&o=OP[k.open];array<vector<i16>,2> gb;array<vector<i32>,2> gc;
    auto it=C.G.find(k.open);
    if(it==C.G.end()){if(C.G.size()>20000)C.G.clear();openG(L,k.open,C,gb,gc);C.G[k.open]={gb,gc};}
    else{gb=it->second.first;gc=it->second.second;}
    int nb=(1<<o.ncomp)*(ties(k.kind)?1:2);
    for(int s=0;s<2;s++){vector<i16> fb,rb;vector<i32> fc,rc;closeF(L,o,gb.data(),gc.data(),tau,k.kind,fOf(o,tau,k.kind,k.e),fb,fc,s);
      mulInto(L.K2,L.pts[tau][s].n,b[s],c[s],np,fb.data(),fc.data(),nb,rb,rc);b[s].swap(rb);c[s].swap(rc);}
    np*=nb;}
}
static void openG(const Level&L,int id,Cache&C,array<vector<i16>,2>&b,array<vector<i32>,2>&c){int np;nodeG(L,OP[id].tau,OP[id].ch,C,b,c,np);}
static vector<vector<i64>> evalTree(const Level&L,int tau,const vector<Child>&ch,int f,Cache&C){
  array<vector<i16>,2> b;array<vector<i32>,2> c;int np;nodeG(L,tau,ch,C,b,c,np);int K=L.K2,W=K+1;
  vector<vector<i64>> H(2*np);
  for(int s=0;s<2;s++){const Pts&P=L.pts[tau][s];for(int p=0;p<np;p++){vector<i64> h(W,0);bool bad=false;
    for(int i=0;i<P.n;i++){size_t ix=(size_t)p*P.n+i;int e=b[s][ix]+f*P.F[i];if(e<0){bad=true;break;}if(e<=K)for(int k=0;k+e<=K;k++)h[k+e]+=c[s][ix*W+k];}
    if(bad)h.assign(1,-1);H[s+2*p]=h;}}
  return H;
}
struct Target{string name;vector<i64> t;};     // t[0]=1, t[1]=coefficient of t^2, ...
static vector<Target> TG;
// sectors: list of series in t^2 (only even powers); returns true if sector 0 + a subset = target up to order n
static bool subsetHit(const vector<vector<i64>>&S,const vector<int>&oth,const vector<i64>&T,int n,vector<int>*which=nullptr){
  vector<i64> rem(n+1);for(int i=0;i<=n;i++){rem[i]=T[i]-S[0][i];if(rem[i]<0)return false;}
  vector<int> cur;long cnt=0;
  function<bool(size_t)> rec=[&](size_t j)->bool{
    bool z=true;for(int i=0;i<=n;i++)if(rem[i]){z=false;break;}
    if(z){if(which)*which=cur;return true;}
    if(j==oth.size()||++cnt>200000)return false;
    const auto&v=S[oth[j]];bool ok=true;for(int i=0;i<=n;i++)if(v[i]>rem[i]){ok=false;break;}
    if(ok){for(int i=0;i<=n;i++)rem[i]-=v[i];cur.push_back(oth[j]);if(rec(j+1))return true;cur.pop_back();for(int i=0;i<=n;i++)rem[i]+=v[i];}
    return rec(j+1);};
  return rec(0);
}
static bool conv(const vector<vector<i64>>&H,int K2,vector<vector<i64>>&S,vector<int>&oth){
  int n=K2/4;S.assign(H.size(),{});oth.clear();
  for(size_t p=0;p<H.size();p++){if(H[p].size()==1){if(p==0)return false;continue;}
    bool ok=true;for(int k=0;k<=K2;k++)if(k%4&&H[p][k])ok=false;
    if(!ok){if(p==0)return false;continue;}
    S[p].resize(n+1);for(int i=0;i<=n;i++)S[p][i]=H[p][4*i];
    if(p==0){if(S[0][0]!=1)return false;}
    else{if(S[p][0]!=0)continue;bool nz=false;for(int i=1;i<=n;i++)if(S[p][i])nz=true;if(nz)oth.push_back(p);}}
  return true;
}
static void treeStr(int tau,const vector<Child>&ch,int f,string&nodes,string&edges,int&cnt,int par,int kind){
  int me=cnt++;nodes+=(me?" ":"")+TY[tau].name+(f?"["+to_string(f)+"]":"");
  if(par>=0)edges+=" "+to_string(par)+KSYM[kind]+to_string(me);
  for(auto&k:ch)treeStr(OP[k.open].tau,OP[k.open].ch,fOf(OP[k.open],tau,k.kind,k.e),nodes,edges,cnt,me,k.kind);
}
struct Closed{i32 open;u8 kind;i8 e;u8 rank,con,ex,nd,np;i64 ob[2],oc[2];};
struct Group{int rank,con,ex,nd;int a,b;};
static i64 nTree=0,nGood=0,nT2=0,nT4=0,nT6=0;static FILE*LOG;static vector<i64> T2SET;
struct Ctx{Cache C1,C2;i64 tree=0,good=0,t2=0,t4=0,t6=0;};
int NT4LIM=2000000;
static vector<vector<int>> SUBG[8];
static void initsub(int n){int N=1<<n;set<vector<int>> A;A.insert({0});bool ch=true;while(ch){ch=false;vector<vector<int>> B(A.begin(),A.end());for(auto&g:B)for(int x=1;x<N;x++){if(find(g.begin(),g.end(),x)!=g.end())continue;set<int> h(g.begin(),g.end());for(int y:g)h.insert(y^x);vector<int> v(h.begin(),h.end());if(A.insert(v).second)ch=true;}}SUBG[n].assign(A.begin(),A.end());}
// all lattices (groups of sectors) whose total agrees with T up to order n; H[p] empty/odd sectors are not allowed
static vector<vector<int>> groupHits(const vector<vector<i64>>&H,int K2,const vector<i64>&T,int n,const vector<vector<int>>*from=nullptr){
  int N=H.size(),b=0;while((1<<b)<N)b++;vector<vector<int>> out;vector<char> ok(N,1);
  for(int p=0;p<N;p++){if(H[p].size()==1){ok[p]=0;continue;}for(int k=0;k<=K2;k++)if(k%4&&H[p][k]){ok[p]=0;break;}if(ok[p]&&H[p][0]!=(p==0?1:0))ok[p]=0;}
  if(!ok[0])return out;
  for(auto&g:(from?*from:SUBG[b])){bool good=true;for(int p:g)if(!ok[p]){good=false;break;}if(!good)continue;
    for(int i=0;i<=n&&good;i++){i64 v=0;for(int p:g)v+=H[p][4*i];if(v!=T[i])good=false;}
    if(good)out.push_back(g);}
  return out;}
static void report(int nu,const vector<Child>&ch,int f,Ctx&X){
  auto H=evalTree(LV[1],nu,ch,f,X.C1);
  struct Al{int g;vector<vector<int>> gr;int lev;};vector<Al> al;
  for(size_t g=0;g<TG.size();g++){auto w=groupHits(H,LV[1].K2,TG[g].t,2);if(w.size())al.push_back({(int)g,w,2});}
  if(al.empty())return;
  X.t4++;
  H=evalTree(LV[2],nu,ch,f,X.C2);bool any=false;
  for(auto&a:al){auto w=groupHits(H,LV[2].K2,TG[a.g].t,3,&a.gr);if(w.size()){a.gr=w;a.lev=3;any=true;}}
  if(!any)return;
  X.t6++;
  for(int l=3;l<LMAX;l++){
    bool need=false;for(auto&a:al)if(a.lev==l&&(int)TG[a.g].t.size()>l+1)need=true;if(!need)break;
    Cache tmp;H=evalTree(LV[l],nu,ch,f,tmp);
    for(auto&a:al)if(a.lev==l&&(int)TG[a.g].t.size()>l+1){auto w=groupHits(H,LV[l].K2,TG[a.g].t,l+1,&a.gr);if(w.size()){a.gr=w;a.lev=l+1;}}}
  string nodes,edges;int cnt=0;treeStr(nu,ch,f,nodes,edges,cnt,-1,0);string msg;bool pr=false;
  for(auto&a:al)if(a.lev>=3){msg+="HIT t"+to_string(2*a.lev)+" "+TG[a.g].name+" : "+nodes+" |"+edges+" ; lattice";for(auto&g:a.gr){msg+=" {";for(int p:g)msg+=to_string(p)+",";msg.back()='}';}msg+="\n";if(a.lev>=4)pr=true;}
  #pragma omp critical
  {fputs(msg.c_str(),LOG);fflush(LOG);if(pr){fputs(msg.c_str(),stdout);fflush(stdout);}}
}
int main(int argc,char**argv){
  // fastscan R RMAX EMAX ETOT DMAX targets.txt log.txt [opts: types=dbcu full trip sameo ru=4 count nocheck]
  R=atoi(argv[1]);RMAX=atoi(argv[2]);EMAX=atoi(argv[3]);ETOT=atoi(argv[4]);DMAX=atoi(argv[5]);
  for(int n=0;n<=5;n++)initsub(n);bool countonly=false;int dmin=0;string centres="";
  for(int i=8;i<argc;i++){string o=argv[i];if(o=="full")FULL=true;else if(o=="trip")TRIP=true;else if(o=="sameo")SAMEO=true;else if(o=="fullu")FULLU=true;else if(o=="adj")ADJ=true;else if(o=="count")countonly=true;else if(o.substr(0,5)=="lmax=")LMAX=atoi(o.c_str()+5);else if(o.substr(0,3)=="ds="){int d=atoi(o.c_str()+3);S0+=d;S1+=d;S2+=d;S3+=d;S4+=d;}
    else if(o.substr(0,6)=="types=")TYPES=o.substr(6);else if(o.substr(0,3)=="ru=")RU=atoi(o.c_str()+3);else if(o.substr(0,5)=="dmin=")dmin=atoi(o.c_str()+5);
    else if(o.substr(0,8)=="centres=")centres=","+o.substr(8)+",";}
  bool hasu=TYPES.find('u')!=string::npos;if(hasu)MINPAR=1;
  for(char T:TYPES)for(int r=1;r<=(T=='u'?RU:RMAX);r++){if(hasu&&T=='d'&&r==1)continue;
    int need=T=='d'?4*r-2:T=='b'?4*r:T=='c'?4*r+2:2*r;TY.push_back({T,r,need,string(1,T)+to_string(r)});}
  if(ADJ)for(int r=2;r<=RU;r++)TY.push_back({'u',r,2,"a"+to_string(r),1});
  int nt=TY.size();
  {ifstream f(argv[6]);string line;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream s(line);Target t;s>>t.name;i64 v;while(s>>v)t.t.push_back(v);TG.push_back(t);T2SET.push_back(t.t[1]);}}
  sort(T2SET.begin(),T2SET.end());T2SET.erase(unique(T2SET.begin(),T2SET.end()),T2SET.end());
  LOG=fopen(argv[7],"a");
  double t0=omp_get_wtime();
  initlevel(LV[0],4,{8,4,2,2,2,2,2,2,2,2,2,2},1000);
  if(!countonly){initlevel(LV[1],8,{12,8,4,4,4,4,4,4,4,4,4,4},1000);initlevel(LV[2],12,{16,10,6,6,6,6,6,6,6,6,6,6},1000);if(LMAX>=4)initlevel(LV[3],16,{10,9,8,8,8,8,8,8},S3);if(LMAX>=5)initlevel(LV[4],20,{12,11,10,10,10,10,10,10},S4);}
  // open branches
  int HR=R/2;byrank.resize(R+1);
  const Level&L0=LV[0];int K=L0.K2,W=K+1;
  for(int r=1;r<=HR;r++){
    vector<Open> fresh;
    for(int t=0;t<nt;t++){int rho=TY[t].r;if(rho>r)continue;
      // candidate closed children of rank <= r-rho
      struct CC{int open,kind,e,rank,con,ex,nd;};vector<CC> cc;
      for(int q=1;q<=r-rho;q++)for(int id:byrank[q]){const Open&o=OP[id];
        for(int k=0;k<6;k++){if(!allowed(t,o.tau,k))continue;int nd=o.nd+multi(k);if(nd>DMAX)continue;int con=seen(t,o.tau,k);if(con>TY[t].need+EMAX-MINPAR)continue;
          for(int e=0;e<=EMAX&&o.ex+e<=ETOT;e+=2){int f=fOf(o,t,k,e);if(f<0)continue;if(isSO(o.tau)&&(f&1))continue;cc.push_back({id,k,e,q,con,o.ex+e,nd});}}}
      vector<Child> cur;
      function<void(size_t,int,int,int,int,u64)> rec=[&](size_t i,int rem,int con,int ex,int nd,u64 hs){
        if(rem==0){Open o;o.tau=t;o.rank=r;o.nd=nd;o.ex=ex;o.slack=TY[t].need-con;o.ch=cur;o.ncomp=0;for(auto&c:cur)o.ncomp+=OP[c.open].ncomp+(ties(c.kind)?0:1);
          o.h=mix(hs+1000*(t+1));fresh.push_back(o);return;}
        for(size_t j=i;j<cc.size();j++){auto&c=cc[j];if(c.rank>rem)break;if(con+c.con>TY[t].need+EMAX-MINPAR||ex+c.ex>ETOT||nd+c.nd>DMAX)continue;
          cur.push_back({c.open,(u8)c.kind,(i8)c.e});rec(j,rem-c.rank,con+c.con,ex+c.ex,nd+c.nd,hs+childhash(c.open,c.kind,c.e));cur.pop_back();}};
      rec(0,r-rho,0,0,0,0);
    }
    if(!countonly){
      #pragma omp parallel for schedule(dynamic,64)
      for(size_t i=0;i<fresh.size();i++){Open&o=fresh[i];int np=1;for(int s=0;s<2;s++){initG(L0,o.tau,s,o.gb[s],o.gc[s]);}
        for(auto&k:o.ch){const Open&c=OP[k.open];int nb=(1<<c.ncomp)*(ties(k.kind)?1:2);
          for(int s=0;s<2;s++){vector<i16> fb,rb;vector<i32> fc,rc;closeF(L0,c,c.gb,c.gc,o.tau,k.kind,fOf(c,o.tau,k.kind,k.e),fb,fc,s);
            mulInto(K,L0.pts[o.tau][s].n,o.gb[s],o.gc[s],np,fb.data(),fc.data(),nb,rb,rc);o.gb[s].swap(rb);o.gc[s].swap(rc);o.gb[s].shrink_to_fit();o.gc[s].shrink_to_fit();}
          np*=nb;}}
    }
    for(auto&o:fresh){byrank[r].push_back(OP.size());OP.push_back(std::move(o));}
    fprintf(stderr,"open branches of rank %d: %zu (%.1fs)\n",r,byrank[r].size(),omp_get_wtime()-t0);
  }
  for(int nu=0;nu<nt;nu++){int rho=TY[nu].r;if(rho>R)continue;if(centres.size()&&centres.find(","+TY[nu].name+",")==string::npos)continue;
    vector<Closed> CL;int mr=min(HR,R-rho);
    for(int q=1;q<=mr;q++)for(int id:byrank[q]){const Open&o=OP[id];
      for(int k=0;k<6;k++){if(!allowed(nu,o.tau,k))continue;int nd=o.nd+multi(k);if(nd>DMAX)continue;int con=seen(nu,o.tau,k);if(con>TY[nu].need+EMAX)continue;
        for(int e=0;e<=EMAX&&o.ex+e<=ETOT;e+=2){int f=fOf(o,nu,k,e);if(f<0)continue;if(isSO(o.tau)&&(f&1))continue;
          Closed c;c.open=id;c.kind=k;c.e=e;c.rank=q;c.con=con;c.ex=o.ex+e;c.nd=nd;c.np=(1<<o.ncomp)*(ties(k)?1:2);CL.push_back(c);}}}
    auto key=[](const Closed&c){return make_tuple(c.rank,c.con,c.ex,c.nd);};
    stable_sort(CL.begin(),CL.end(),[&](const Closed&a,const Closed&b){return key(a)<key(b);});
    vector<Group> GR;for(size_t i=0;i<CL.size();){size_t j=i;while(j<CL.size()&&key(CL[j])==key(CL[i]))j++;GR.push_back({CL[i].rank,CL[i].con,CL[i].ex,CL[i].nd,(int)i,(int)j});i=j;}
    vector<i16> FB[2];vector<i32> FC[2];
    if(!countonly){
      i64 ob[2]={0,0};for(auto&c:CL)for(int s=0;s<2;s++){c.ob[s]=ob[s];ob[s]+=(i64)c.np*L0.pts[nu][s].n;}
      for(int s=0;s<2;s++){FB[s].resize(ob[s]);FC[s].resize(ob[s]*W);}
      #pragma omp parallel for schedule(dynamic,256)
      for(size_t i=0;i<CL.size();i++){auto&c=CL[i];const Open&o=OP[c.open];for(int s=0;s<2;s++){vector<i16> fb;vector<i32> fc;closeF(L0,o,o.gb,o.gc,nu,c.kind,fOf(o,nu,c.kind,c.e),fb,fc,s);
        copy(fb.begin(),fb.end(),FB[s].begin()+c.ob[s]);copy(fc.begin(),fc.end(),FC[s].begin()+c.ob[s]*W);}}
    }
    // jobs: first child fixed (group,index) or, if a single child, slices of the last group
    struct Job{int g,i;};vector<Job> jobs;for(size_t g=0;g<GR.size();g++)for(int i=GR[g].a;i<GR[g].b;i++)jobs.push_back({(int)g,i});
    i64 trees0=nTree,g0=nGood,a0=nT2,b0=nT4,c0=nT6;
    #pragma omp parallel
    {Ctx X;
      #pragma omp for schedule(dynamic,16)
      for(size_t jb=0;jb<jobs.size();jb++){
        vector<int> chosen;
        // depth-first over multisets, first (smallest) child = jobs[jb]
        function<void(int,int,int,int,int,int,const vector<i16>*,const vector<i32>*,int,u64)> dfs;
        auto last=[&](int g,int from,int con,int ex,int nd,const vector<i16>*pb,const vector<i32>*pc,int np,u64 hs,int to){
          const Group&G=GR[g];int tc=con+G.con;if(tc>TY[nu].need+EMAX)return;if(nd+G.nd<dmin)return;
          for(int e=0;e<=EMAX&&ex+G.ex+e<=ETOT;e+=2){int f=TY[nu].need+e-tc;if(f<0)continue;if(isSO(nu)&&(f&1))continue;
            u64 hA=mix(hs+1000*(nu+1));
            for(int i=from;i<to;i++){const Closed&c=CL[i];
              if(2*G.rank==R){const Open&o=OP[c.open];if(hA>o.h||(hA==o.h&&e>c.e))continue;if(hA==o.h&&e==c.e&&(c.kind==2||c.kind==5))continue;}
              X.tree++;if(countonly)continue;
              int tp=2*np*c.np;static thread_local vector<array<i64,5>> H;static thread_local vector<char> bad;H.assign(tp,{0,0,0,0,0});bad.assign(tp,0);
              bool dead=false;
              for(int q=0;q<c.np&&!dead;q++)for(int p=0;p<np&&!dead;p++)for(int s=0;s<2;s++){const Pts&P=L0.pts[nu][s];int n=P.n;int pat=s+2*(p+np*q);
                const i16*ab=pb[s].data()+(size_t)p*n;const i32*ac=pc[s].data()+(size_t)p*n*W;const i16*bb=FB[s].data()+c.ob[s]+(size_t)q*n;const i32*bc=FC[s].data()+(c.ob[s]+(i64)q*n)*W;
                auto&h=H[pat];
                for(int j=0;j<n;j++){int ee=ab[j]+bb[j]+f*P.F[j];if(ee>K)continue;if(ee<0){bad[pat]=1;break;}
                  const i32*A=ac+(size_t)j*W,*B=bc+(size_t)j*W;
                  for(int x=0;x+ee<=K;x++)if(A[x])for(int y=0;x+y+ee<=K;y++)h[x+y+ee]+=(i64)A[x]*B[y];}
                if(pat==0&&(bad[0]||h[0]!=1||h[1]||h[2]||h[3]||h[4]>T2SET.back()))dead=true;}
              if(dead)continue;
              X.good++;
              i64 v0=H[0][4];i64 v[64];int nv=0;i64 sum=0;
              for(int p=1;p<tp;p++)if(!bad[p]&&!H[p][0]&&!H[p][1]&&!H[p][2]&&!H[p][3]&&H[p][4]>0&&nv<64){v[nv++]=H[p][4];sum+=H[p][4];}
              bool pass=false;
              for(i64 T:T2SET){i64 rem=T-v0;if(rem<0||rem>sum)continue;if(rem==0){pass=true;break;}
                // subset sum by bitset
                static thread_local vector<u64> bs;int nw=rem/64+1;bs.assign(nw,0);bs[0]=1;
                for(int a=0;a<nv;a++){i64 x=v[a];if(x>rem)continue;int ws=x/64,b=x%64;for(int w=nw-1;w>=ws;w--){u64 y=bs[w-ws]<<b;if(b&&w-ws-1>=0)y|=bs[w-ws-1]>>(64-b);bs[w]|=y;}}
                if(bs[rem/64]>>(rem%64)&1){pass=true;break;}}
              if(!pass)continue;
              X.t2++;
              vector<Child> ch;for(int z:chosen)ch.push_back({CL[z].open,CL[z].kind,CL[z].e});ch.push_back({c.open,c.kind,c.e});
              report(nu,ch,f,X);
            }}};
        dfs=[&](int g0,int i0,int rem,int con,int ex,int nd,const vector<i16>*pb,const vector<i32>*pc,int np,u64 hs){
          for(int g=g0;g<(int)GR.size();g++){const Group&G=GR[g];if(G.rank>rem)break;if(con+G.con>TY[nu].need+EMAX||ex+G.ex>ETOT||nd+G.nd>DMAX)continue;
            int from=(g==g0)?i0:G.a;
            if(G.rank==rem){last(g,from,con,ex,nd,pb,pc,np,hs,G.b);continue;}
            if(2*G.rank>rem)continue;         // the next child must be at least as large
            for(int i=from;i<G.b;i++){const Closed&c=CL[i];vector<i16> rb[2];vector<i32> rc[2];
              if(!countonly)for(int s=0;s<2;s++)mulInto(K,L0.pts[nu][s].n,pb[s],pc[s],np,FB[s].data()+c.ob[s],FC[s].data()+c.ob[s]*W,c.np,rb[s],rc[s]);
              chosen.push_back(i);dfs(g,i,rem-G.rank,con+G.con,ex+G.ex,nd+G.nd,rb,rc,np*c.np,hs+childhash(c.open,c.kind,c.e));chosen.pop_back();}
          }};
        // first child
        {const Group&G=GR[jobs[jb].g];int i=jobs[jb].i;const Closed&c=CL[i];int rem=R-rho;
          if(G.rank<=rem&&G.con<=TY[nu].need+EMAX&&G.ex<=ETOT&&G.nd<=DMAX){
            vector<i16> b[2];vector<i32> cc[2];if(!countonly)for(int s=0;s<2;s++)initG(L0,nu,s,b[s],cc[s]);
            if(G.rank==rem)last(jobs[jb].g,i,0,0,0,b,cc,1,0,i+1);
            else if(2*G.rank<=rem){vector<i16> rb[2];vector<i32> rc[2];
              if(!countonly)for(int s=0;s<2;s++)mulInto(K,L0.pts[nu][s].n,b[s],cc[s],1,FB[s].data()+c.ob[s],FC[s].data()+c.ob[s]*W,c.np,rb[s],rc[s]);
              chosen.push_back(i);dfs(jobs[jb].g,i,rem-G.rank,G.con,G.ex,G.nd,rb,rc,c.np,childhash(c.open,c.kind,c.e));chosen.pop_back();}
          }}
      }
      #pragma omp critical
      {nTree+=X.tree;nGood+=X.good;nT2+=X.t2;nT4+=X.t4;nT6+=X.t6;}
    }
    if(rho==R){/* single node */}
    printf("centre %s: closed branches %zu, trees %lld, good %lld, t2 %lld, t4 %lld, t6 %lld (%.0fs)\n",TY[nu].name.c_str(),CL.size(),(long long)(nTree-trees0),(long long)(nGood-g0),(long long)(nT2-a0),(long long)(nT4-b0),(long long)(nT6-c0),omp_get_wtime()-t0);fflush(stdout);
  }
  char buf[400];snprintf(buf,400,"#TOTAL R=%d rmax=%d emax=%d etot=%d dmax=%d types=%s full=%d trip=%d sameo=%d : trees %lld, good %lld, pass t2 %lld, pass t4 %lld, pass t6 %lld, %.0fs\n",R,RMAX,EMAX,ETOT,DMAX,TYPES.c_str(),FULL,TRIP,SAMEO,(long long)nTree,(long long)nGood,(long long)nT2,(long long)nT4,(long long)nT6,omp_get_wtime()-t0);
  fputs(buf,stdout);fputs(buf,LOG);fclose(LOG);
}
