// all connected quivers of total rank R (<=4) with nodes u,d,b,c (and s = SU) and edges of the allowed kinds, any graph, any boxes; compared with target series
// usage: smallq R targets.txt Emax [maxmult]
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long long i64;
static const int KM=28;                         // highest power of t kept
struct Tgt{string name;vector<i64> s;};
struct Nd{char T;int r;int L=0;};                        // rank r (SU(r+1) for 's')
static int dimv(const Nd&n){return n.T=='s'?n.r+1:n.r;}
typedef array<i64,KM+1> Ser;
static map<vector<int>,int> dressIdx;static vector<Ser> dress;
static int dressOf(const vector<int>&deg){auto it=dressIdx.find(deg);if(it!=dressIdx.end())return it->second;Ser s{};s[0]=1;for(int d:deg)for(int i=2*d;i<=KM;i++)s[i]+=s[i-2*d];dress.push_back(s);return dressIdx[deg]=dress.size()-1;}
// fluxes of one node, in units 1/2 (all even or all odd), |m| <= B (units 1/2)
struct Fl{vector<int> m;vector<int> deg;int V;int n;};   // V = vector contribution to 2Delta in units 1/2 ; n = sum |m| in units 1/2
static void fluxes(const Nd&nd,int B,int par,vector<Fl>&out){int k=dimv(nd);vector<int> m(k);
  function<void(int)> rec=[&](int i){
    if(i==k){Fl f;f.m=m;int r=nd.r;long V=0;
      if(nd.T=='s'){int s=0;for(int x:m)s+=x;if(s)return;}
      if(nd.T=='u'||nd.T=='s'){for(int a=0;a<k;a++)for(int b=0;b<a;b++)V-=2*(1-nd.L)*abs(m[a]-m[b]);}
      else{for(int a=0;a<k;a++)for(int b=0;b<a;b++)V-=2*(1-nd.L)*(abs(m[a]-m[b])+abs(m[a]+m[b]));if(nd.T=='c')for(int x:m)V-=4*abs(x);if(nd.T=='b')for(int x:m)V-=2*abs(x);}
      f.V=V;f.n=0;for(int x:m)f.n+=abs(x);
      map<int,int> c;if(nd.T=='u'||nd.T=='s'){for(int x:m)c[x]++;for(auto&p:c)for(int d=1;d<=p.second;d++)f.deg.push_back(d);if(nd.T=='s'){auto it=find(f.deg.begin(),f.deg.end(),1);f.deg.erase(it);}}
      else{for(int x:m)c[abs(x)]++;for(auto&p:c){if(p.first==0){if(nd.T=='d'){for(int d=1;d<p.second;d++)f.deg.push_back(2*d);f.deg.push_back(p.second);}else for(int d=1;d<=p.second;d++)f.deg.push_back(2*d);}else for(int d=1;d<=p.second;d++)f.deg.push_back(d);}}
      (void)r;out.push_back(f);return;}
    int hi=i?m[i-1]:B;int lo=(nd.T=='u'||nd.T=='s')?-B:(nd.T=='d'&&i==k-1)?(k==1?-B:-m[i-1]):0;
    for(int x=hi;x>=lo;x--){if(((x%2)+2)%2!=par)continue;m[i]=x;rec(i+1);}};
  rec(0);}
struct Ed{int i,j,a,b,m;};
static int edgeE(const Nd&A,const Fl&x,const Nd&B,const Fl&y,int a,int b){ // in units 1/2
  int s=0;bool ua=A.T=='u'||A.T=='s',ub=B.T=='u'||B.T=='s';
  if(ua&&ub){for(int p:x.m)for(int q:y.m)s+=abs(a*p-b*q);return s;}
  for(int p:x.m)for(int q:y.m)s+=abs(a*p-b*q)+abs(a*p+b*q);
  if(A.T=='b')for(int q:y.m)s+=b*abs(q);if(B.T=='b')for(int p:x.m)s+=a*abs(p);return s;}
int main(int argc,char**argv){int R=atoi(argv[1]);ifstream tf(argv[2]);int Emax=atoi(argv[3]);int mm=argc>4?atoi(argv[4]):2;bool useS=argc>5&&atoi(argv[5]);int Lmax=argc>6?atoi(argv[6]):9;int nlo=argc>7?atoi(argv[7]):1,nhi=argc>8?atoi(argv[8]):9;int maxU=argc>9?atoi(argv[9]):9;
  vector<Tgt> T;string line;while(getline(tf,line)){istringstream q(line);Tgt t;q>>t.name;i64 x;while(q>>x)t.s.push_back(x);t.s.resize(KM+1);T.push_back(t);}
  vector<Nd> SN;vector<Ed> SE;if(argc>10){string z=argv[10];string a=z.substr(0,z.find(';')),b=z.find(';')==string::npos?"":z.substr(z.find(';')+1);istringstream q(a);string w;while(getline(q,w,','))SN.push_back({w[0],atoi(w.c_str()+1)});istringstream q2(b);while(getline(q2,w,',')){int i,j;char A,B,M;sscanf(w.c_str(),"%d-%d:%c%c%c",&i,&j,&A,&B,&M);SE.push_back({i,j,A-'0',B-'0',M-'0'});}}
  bool BAL=SN.size()>0&&!getenv("NOBAL");int ns0=SN.size();for(auto&x:SN)R-=x.r;
  i64 t2max=0;for(auto&t:T)t2max=max(t2max,t.s[2]);
  // node multisets
  vector<Nd> kinds;for(int r=1;r<=R;r++){kinds.push_back({'u',r});if(r>=1)kinds.push_back({'d',r});kinds.push_back({'b',r});kinds.push_back({'c',r});if(useS&&r>=2)kinds.push_back({'s',r});}
  {int Lm=getenv("LOOPS")?atoi(getenv("LOOPS")):0;vector<Nd> k2=kinds;for(auto&x:kinds)if(x.r>=2&&x.T!='s')for(int l=1;l<=Lm;l++){Nd y=x;y.L=l;k2.push_back(y);}kinds=k2;}
  vector<vector<Nd>> sets;vector<Nd> cur;function<void(int,int)> rec=[&](int k,int left){if(!left){sets.push_back(cur);return;}for(int i=k;i<(int)kinds.size();i++)if(kinds[i].r<=left){cur.push_back(kinds[i]);rec(i,left-kinds[i].r);cur.pop_back();}};rec(0,R);
  vector<array<int,3>> kindsE={{1,1,1},{2,1,1},{1,2,1},{3,1,1},{1,3,1}};if(mm>=2){kindsE.push_back({1,1,2});kindsE.push_back({2,1,2});kindsE.push_back({1,2,2});}if(mm>=3)kindsE.push_back({1,1,3});
  // shapes
  struct Shape{vector<Nd> N;vector<Ed> E;};vector<Shape> S;
  for(auto&N0:sets){vector<Nd> N=SN;for(auto&x:N0)N.push_back(x);int n=N.size();if((int)N0.size()<nlo||(int)N0.size()>nhi)continue;{int c=0;for(auto&x:N)if(x.T=='u'||(x.T=='d'&&x.r==1))c++;if(c>maxU)continue;}vector<pair<int,int>> pr;for(int i=0;i<n;i++)for(int j=max(i+1,ns0);j<n;j++)pr.push_back({i,j});int ne=0;i64 tot=0;
    set<string> seen;(void)tot;
    // capacity of the seed nodes (half-hypers that are missing for balance), found from the vector part and the seed edges
    auto wts=[&](int i,int j)->int{ // number of half-hypers that node i sees from an ordinary edge to node j
      bool ui=N[i].T=='u'||N[i].T=='s',uj=N[j].T=='u'||N[j].T=='s';int d=N[j].T=='s'?N[j].r+1:N[j].r;if(ui&&uj)return d;return N[j].T=='b'?2*d+1:2*d;};
    vector<int> cap(n,1<<20);if(BAL)for(int i=0;i<ns0;i++){int r=N[i].r,L=N[i].L;int need=N[i].T=='u'?2*r*(1-L)+2*L:N[i].T=='c'?4*r+2-4*L*(r-1):N[i].T=='d'?4*r-2-4*L*(r-1):4*r-4*L*(r-1);for(auto&e:SE){if(e.i==i)need-=e.a*e.m*wts(i,e.j);if(e.j==i)need-=e.b*e.m*wts(i,e.i);}cap[i]=need;}
    vector<Ed> E=SE;function<void(size_t)> dfs=[&](size_t q){
      if(q<pr.size()){int i=pr[q].first,j=pr[q].second;dfs(q+1);if((int)E.size()>=n-1+Lmax)return;
        for(auto&e:kindsE){int ci=e[0]*e[2]*wts(i,j),cj=e[1]*e[2]*wts(j,i);if(ci>cap[i]||cj>cap[j])continue;cap[i]-=ci;cap[j]-=cj;E.push_back({i,j,e[0],e[1],e[2]});dfs(q+1);E.pop_back();cap[i]+=ci;cap[j]+=cj;}
        return;}
      if((int)E.size()<n-1)return;
      vector<int> cm(n);iota(cm.begin(),cm.end(),0);for(int it=0;it<n;it++)for(auto&e:E){int a=min(cm[e.i],cm[e.j]);cm[e.i]=cm[e.j]=a;}for(int x:cm)if(x)return;
      vector<int> pm(n);iota(pm.begin(),pm.end(),0);string best;do{bool g=true;for(int i=0;i<ns0;i++)if(pm[i]!=i){g=false;break;}if(g)for(int i=0;i<n;i++)if(N[pm[i]].L!=N[i].L||N[pm[i]].T!=N[i].T||N[pm[i]].r!=N[i].r){g=false;break;}if(!g)continue;vector<string> w;for(auto&e:E){int i=pm[e.i],j=pm[e.j],a=e.a,b=e.b;if(i>j){swap(i,j);swap(a,b);}w.push_back(string()+char('0'+i)+char('0'+j)+char('0'+a)+char('0'+b)+char('0'+e.m));}sort(w.begin(),w.end());string s;for(auto&x:w)s+=x;if(best.empty()||s<best)best=s;}while(next_permutation(pm.begin()+ns0,pm.end()));
      if(!seen.insert(best).second)return;S.push_back({N,E});};
    dfs(0);}
  fprintf(stderr,"%zu targets, %zu node sets, %zu shapes\n",T.size(),sets.size(),S.size());
  {vector<Fl> tmp;} // dressing table is filled below in a critical section
  int BB=argc>11?atoi(argv[11]):8,BB2=argc>12?atoi(argv[12]):14;i64 tested=0,pass4=0;int done=0;
  int BQ=getenv("BQ")?atoi(getenv("BQ")):4;i64 t2min=1<<20;for(auto&t:T)t2min=min(t2min,t.s[2]);i64 skipped=0;
  int pa=0,pb=1;if(getenv("PART"))sscanf(getenv("PART"),"%d/%d",&pa,&pb);
  #pragma omp parallel for schedule(dynamic,1) reduction(+:tested,pass4,skipped)
  for(size_t si=0;si<S.size();si++){if((int)(si%pb)!=pa)continue;auto&N=S[si].N;auto&E=S[si].E;int n=N.size();
    // shift classes: per node par 0/1 (b: 0 only; s: 0 only); edges: a*par_i + b*par_j must be even (integral weights) (for b nodes also par of the other times its factor even)
    vector<vector<int>> sh;for(int c=0;c<(1<<n);c++){vector<int> p(n);bool ok=true;for(int i=0;i<n;i++){p[i]=c>>i&1;if(p[i]&&(N[i].T=='b'||N[i].T=='s'))ok=false;}for(auto&e:E){if((e.a*p[e.i]+e.b*p[e.j])%2)ok=false;if(N[e.i].T=='b'&&(e.b*p[e.j])%2)ok=false;if(N[e.j].T=='b'&&(e.a*p[e.i])%2)ok=false;}if(ok)sh.push_back(p);}
    int ns=sh.size();
    struct Pt{int e0;array<int,8> n;int dr;};      // e0 in units 1/2
    // minimal boxes from single node fluxes: excess of node i for its smallest flux
    vector<int> base(n);for(int i=0;i<n;i++){vector<Fl> f;fluxes(N[i],2,0,f);int bmin=1<<20;for(auto&x:f){int nz=x.n;if(!nz)continue;int v=x.V;for(auto&e:E){vector<Fl> z;if(e.i==i){fluxes(N[e.j],0,0,z);v+=e.m*edgeE(N[i],x,N[e.j],z[0],e.a,e.b);}else if(e.j==i){fluxes(N[e.i],0,0,z);v+=e.m*edgeE(N[e.i],z[0],N[i],x,e.a,e.b);}}
        // smallest flux with n=2 (one unit): f counted once ; SU: (1,..,-1) has n=4
        if(N[i].T!='s'&&nz==2)bmin=min(bmin,v/2);if(N[i].T=='s'&&nz==4)bmin=min(bmin,v/2);}base[i]=bmin;}
    {bool big=false;for(int i=0;i<n;i++)if(base[i]>Emax)big=true;if(big)continue;}
    auto build=[&](int B,int K,const vector<int>&fmin,vector<vector<Pt>>&L)->bool{ // all fluxes with 2Delta(fmin) <= K ; false if bad flux
      L.assign(ns,{});for(int s=0;s<ns;s++){vector<vector<Fl>> F(n);for(int i=0;i<n;i++)fluxes(N[i],B,sh[s][i],F[i]);
        // energy tables: the smaller index first
        vector<vector<int>> TB(E.size());for(size_t x=0;x<E.size();x++){int a=E[x].i,b=E[x].j;TB[x].resize(F[a].size()*F[b].size());for(size_t p=0;p<F[a].size();p++)for(size_t q=0;q<F[b].size();q++)TB[x][p*F[b].size()+q]=E[x].m*edgeE(N[a],F[a][p],N[b],F[b][q],E[x].a,E[x].b);}
        vector<vector<int>> S1(n);for(int i=0;i<n;i++){S1[i].resize(F[i].size());for(size_t k=0;k<F[i].size();k++)S1[i][k]=F[i][k].V+fmin[i]*F[i][k].n;}
        vector<vector<int>> in(n);for(size_t x=0;x<E.size();x++)in[max(E[x].i,E[x].j)].push_back(x);
        static thread_local map<vector<int>,int> loc;
        vector<int> id(n);function<void(int,int)> go=[&](int i,int e){
            for(size_t k=0;k<F[i].size();k++){id[i]=k;int v=e+S1[i][k];for(int x:in[i])v+=TB[x][(size_t)id[E[x].i]*F[E[x].j].size()+id[E[x].j]];
              if(i<n-1){go(i+1,v);continue;}
              if(v>2*K)continue;array<int,8> nn{};int e0=v;for(int a=0;a<n;a++){nn[a]=F[a][id[a]].n;e0-=fmin[a]*nn[a];}vector<int> deg;for(int a=0;a<n;a++)for(int d:F[a][id[a]].deg)deg.push_back(d);sort(deg.begin(),deg.end());int dr;
              auto it=loc.find(deg);if(it!=loc.end())dr=it->second;else{
              #pragma omp critical
              dr=dressOf(deg);
              loc[deg]=dr;}
              L[s].push_back({e0,nn,dr});}};
        go(0,0);}
      return true;};
    vector<int> lo(n);for(int i=0;i<n;i++){int two=N[i].T=='s'?2:1;lo[i]=max(0,(2-base[i]+two-1)/two);if(base[i]+two*lo[i]<2)lo[i]++;}
    vector<int> hi(n,1<<20);bool okseed=true;for(int i=0;i<ns0;i++){if(base[i]>2)okseed=false;hi[i]=lo[i];}if(!okseed)continue;
    int nmax=0;for(auto&x:N)nmax=max(nmax,x.r);
    {vector<vector<Pt>> L2;build(BQ,2,lo,L2);vector<Ser> d2;
      #pragma omp critical
      d2=dress;
      i64 c=0;bool bad=false;for(int s=0;s<ns&&!bad;s++)for(auto&p:L2[s]){int v=p.e0;bool z=true;for(int i=0;i<n;i++){v+=lo[i]*p.n[i];if(p.n[i])z=false;}if(v<=0&&!z){bad=true;break;}if(v>4||(v&1))continue;c+=d2[p.dr][2-v/2];}
      if(bad&&0){}if(!bad&&c<t2min){skipped++;continue;}}
    vector<vector<Pt>> L4;int B4=n==1?8:12;build(BB,4,lo,L4);
    vector<vector<Pt>> L12;bool have12=false;
    vector<Ser> dl;
    #pragma omp critical
    dl=dress;
    vector<int> f=lo;
    while(true){
      bool skip=false;{int c=0;for(int i=0;i<n;i++){bool u1=N[i].T=='u'||(N[i].T=='d'&&N[i].r==1);if(u1)c++;int two=N[i].T=='s'?2:1;int e=base[i]+two*f[i];if(e==2)c+=u1?2:1;}
        if(c>t2max)skip=true;}
      if(!skip)tested++;
      // series through t^4 of every shift class
      vector<array<i64,5>> s4(ns);bool bad=skip;
      for(int s=0;s<ns&&!bad;s++){auto&a=s4[s];a.fill(0);for(auto&p:L4[s]){int v=p.e0;for(int i=0;i<n;i++)v+=f[i]*p.n[i];if(v<=0){bool z=true;for(int i=0;i<n;i++)if(p.n[i])z=false;if(!z){bad=true;break;}}if(v>8||(v&1)){if(v&1&&v<=8){a[0]+=1000000;}continue;}v/=2;const Ser&d=dl[p.dr];for(int k=v;k<=4;k++)a[k]+=d[k-v];}}
      if(!bad){
        // groups of shifts: {0}, {0,s}, {0,s,s',s+s'}, all
        vector<vector<int>> G;G.push_back({0});for(int a=1;a<ns;a++)G.push_back({0,a});auto idx=[&](const vector<int>&p){for(int i=0;i<ns;i++)if(sh[i]==p)return i;return -1;};
        for(int a=1;a<ns;a++)for(int b=a+1;b<ns;b++){vector<int> p(n);for(int i=0;i<n;i++)p[i]=sh[a][i]^sh[b][i];int c=idx(p);if(c>b)G.push_back({0,a,b,c});}if(ns==8){vector<int> g(8);iota(g.begin(),g.end(),0);G.push_back(g);}
        for(auto&g:G){array<i64,5> a{};for(int s:g)for(int k=0;k<5;k++)a[k]+=s4[s][k];
          for(size_t t=0;t<T.size();t++){bool m=true;for(int k=0;k<5;k++)if(T[t].s[k]!=a[k]){m=false;break;}if(!m)continue;pass4++;
            // longer series
            if(!have12){build(BB2,12,lo,L12);have12=true;
              #pragma omp critical
              dl=dress;
            }
            vector<i64> z(13,0);bool odd=false;for(int s:g)for(auto&p:L12[s]){int v=p.e0;for(int i=0;i<n;i++)v+=f[i]*p.n[i];if(v>24)continue;if(v<0){odd=true;break;}if(v&1){odd=true;break;}v/=2;const Ser&d=dl[p.dr];for(int k=v;k<=12;k++)z[k]+=d[k-v];}
            int ag=0;while(ag<=12&&!odd&&T[t].s[ag]==z[ag])ag++;
            if(ag>=9&&!odd){string q;for(int i=0;i<n;i++){q+=(i?" , ":"");q+=N[i].T;q+=to_string(N[i].T=='s'?N[i].r+1:N[i].r);if(N[i].L)q+="+"+to_string(N[i].L)+"A";q+="["+to_string(f[i])+"]";}q+=" | ";for(auto&e:E)q+=to_string(e.i)+"-"+to_string(e.j)+":"+to_string(e.a)+to_string(e.b)+"x"+to_string(e.m)+" ";q+="| copies";for(int s:g){q+=" ";for(int x:sh[s])q+=char('0'+x);}
              #pragma omp critical
              {printf("%s agree %d%s  %s\n",T[t].name.c_str(),ag-1,odd?" odd":"",q.c_str());fflush(stdout);}}}}}
      int i=0;for(;i<n;i++){f[i]++;int two=N[i].T=='s'?2:1;if(base[i]+two*f[i]<=Emax&&f[i]<=hi[i])break;f[i]=lo[i];}
      if(i==n)break;}
    #pragma omp critical
    {done++;if(done%2000==0)fprintf(stderr,"%d shapes\n",done);}
  }
  fprintf(stderr,"tested %lld, agree through t^4 %lld, shapes skipped by t^2 %lld\n",tested,pass4,skipped);}
