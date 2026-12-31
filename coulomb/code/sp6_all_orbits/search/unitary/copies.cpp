// t^2 of trees of U(r) nodes with one box, with half-odd fluxes on some of the long parts: reads the output of "unitary ... copies" ("D=.. l2[2](l2(s1)) ; c2 k"), prints the lines where a group of copies has C2 in total
// usage: copies LACE C2 < lines.   Long parts that may have half-odd fluxes: those without the box, and the one with the box if the box is even.  LACE = 2.
// A long part is a set of long nodes joined by ordinary edges.  The parts are numbered in the order of their first nodes, and "0101:6" is the copy with half-odd fluxes on parts 2 and 4 with 6 at t^2.
// The sum over all copies at once (function all) comes first: where it gives less than C2, no group of copies can give C2.
#include <bits/stdc++.h>
using namespace std;typedef long long ll;static int LA,C2;
struct Nd{int c,g,r,f,par,mult,part;vector<int> ch;string s;};static vector<Nd> T;static string S;static size_t pos_;
static int num(){int x=0;while(pos_<S.size()&&isdigit(S[pos_]))x=10*x+S[pos_++]-'0';return x;}
static void parse(int par){int mult=1;if(isdigit(S[pos_])){mult=num();if(S[pos_]!='*')throw 1;pos_++;}const size_t p0=pos_;Nd d{S[pos_]=='s',0,0,0,par,mult,-1,{},""};pos_++;if(S[pos_]=='a'){d.g=1;pos_++;}d.r=num();if(pos_<S.size()&&S[pos_]=='['){pos_++;d.f=num();pos_++;}int me=T.size();T.push_back(d);if(par>=0)T[par].ch.push_back(me);
  if(pos_<S.size()&&S[pos_]=='('){pos_++;while(S[pos_]!=')'){if(S[pos_]==' '){pos_++;continue;}parse(me);if(pos_<S.size()&&S[pos_]=='{')while(S[pos_++]!='}');}pos_++;}T[me].s=S.substr(p0,pos_-p0);}
// fluxes in units of a short node: short q in -2..2, long 2m in {-2,0,2} or {-1,1} (half-odd: h=1)
struct FS{vector<vector<signed char>> n;vector<int> V,F;vector<int> val;};static map<array<int,3>,FS> FF;       // key: kind (0 short, 1 long integer, 2 long half-odd), g, r
static const FS&fs(int k,int g,int r){auto it=FF.find({k,g,r});if(it!=FF.end())return it->second;FS&s=FF[{k,g,r}];if(k==0)s.val={0,1,-1,2,-2};else if(k==1)s.val={0,2,-2};else s.val={1,-1};const int M=s.val.size(),u=k?2:1;vector<signed char> n(M,0);
  function<void(int,int)> go=[&](int i,int left){if(i==0){n[0]=left;int V=0,F=0;for(int a=0;a<M;a++){F+=n[a]*abs(s.val[a]);for(int b=a+1;b<M;b++)V-=2*n[a]*n[b]*abs(s.val[a]-s.val[b])/u;}s.n.push_back(n);s.V.push_back(g?0:V);s.F.push_back(F/u);return;}for(int v=0;v<=left;v++){n[i]=v;go(i-1,left-v);}n[i]=0;};go(M-1,r);return s;}
static map<array<int,6>,vector<short>> EE;static const vector<short>& em(int k1,int g1,int r1,int k2,int g2,int r2){auto&E=EE[{k1,g1,r1,k2,g2,r2}];if(!E.empty())return E;const FS&a=fs(k1,g1,r1),&b=fs(k2,g2,r2);const int u=(k1&&k2)?2:1;E.reserve(a.n.size()*b.n.size());
  for(auto&x:a.n)for(auto&y:b.n){int e=0;for(size_t i=0;i<x.size();i++)if(x[i])for(size_t j=0;j<y.size();j++)e+=x[i]*y[j]*abs(a.val[i]-b.val[j]);E.push_back(e/u);}return E;}
struct Val{int B;ll c0,c1,c2;};static inline void add(Val&a,const Val&b,int sh){if(b.B>=9999)return;const int B=b.B+sh;if(a.B>=9999){a=b;a.B=B;return;}int d=B-a.B;if(d>=0){if(d==0){a.c0+=b.c0;a.c1+=b.c1;a.c2+=b.c2;}else if(d==1){a.c1+=b.c0;a.c2+=b.c1;}else if(d==2)a.c2+=b.c0;}else{Val q=b;q.B=B;d=-d;if(d==1){q.c1+=a.c0;q.c2+=a.c1;}else if(d==2)q.c2+=a.c0;a=q;}}
static inline Val mul(const Val&a,const Val&b){if(a.B>=9999||b.B>=9999)return{9999,0,0,0};return{a.B+b.B,a.c0*b.c0,a.c0*b.c1+a.c1*b.c0,a.c0*b.c2+a.c1*b.c1+a.c2*b.c0};}
static int H;static int kind(const Nd&d){return d.c?0:(d.part>=0&&(H>>d.part&1))?2:1;}
static vector<Val> own(int v){const Nd&d=T[v];const FS&s=fs(kind(d),d.g,d.r);vector<Val> O(s.V.size());for(size_t i=0;i<O.size();i++)O[i]={s.V[i]+d.f*s.F[i],1,0,0};
  for(int c:d.ch){const Nd&q=T[c];const FS&t=fs(kind(q),q.g,q.r);vector<Val> W=own(c);const vector<short>&E=em(kind(d),d.g,d.r,kind(q),q.g,q.r);const size_t m=t.V.size();for(size_t i=0;i<O.size();i++){Val z{9999,0,0,0};for(size_t j=0;j<m;j++)add(z,W[j],q.mult*E[i*m+j]);O[i]=mul(O[i],z);}}return O;}
static vector<Val> all(int v,int h){const Nd&d=T[v];const int kv=d.c?0:h?2:1;const FS&s=fs(kv,d.g,d.r);vector<Val> O(s.V.size());for(size_t i=0;i<O.size();i++)O[i]={s.V[i]+d.f*s.F[i],1,0,0};      // the sum over all copies at once, h: fluxes of the long part of v are half-odd
  static unordered_map<string,vector<Val>> mem;static size_t held=0;if(held>20000000){mem.clear();held=0;}                                  // contributions of branches, for a parent of the given kind and rank
  for(int c:d.ch){const Nd&q=T[c];const string key=to_string(kv)+","+to_string(d.g)+","+to_string(d.r)+","+to_string(q.mult)+q.s;auto it=mem.find(key);if(it==mem.end()){vector<Val> Z(O.size(),Val{9999,0,0,0});
      for(int hc=0;hc<2;hc++){if(q.c?hc==1:(!d.c&&hc!=h))continue;const int kq=q.c?0:hc?2:1;const FS&t=fs(kq,q.g,q.r);vector<Val> W=all(c,hc);const vector<short>&E=em(kv,d.g,d.r,kq,q.g,q.r);const size_t m=t.V.size();for(size_t i=0;i<O.size();i++)for(size_t j=0;j<m;j++)add(Z[i],W[j],q.mult*E[i*m+j]);}
      held+=Z.size()+8;it=mem.emplace(key,Z).first;}
    const vector<Val>&Z=it->second;for(size_t i=0;i<O.size();i++)O[i]=mul(O[i],Z[i]);}return O;}
int main(int argc,char**argv){setvbuf(stdout,0,_IOLBF,0);LA=atoi(argv[1]);C2=atoi(argv[2]);string l;ll nl=0,nz=0,hit=0,few=0;map<string,ll> why;while(getline(cin,l)){nl++;size_t a=l.find(' '),b=l.find(" ; ");S=l.substr(a+1,b-a-1);pos_=0;T.clear();parse(-1);const int n=T.size();int k=0;
    for(int i=0;i<n;i++){Nd&d=T[i];if(d.c)continue;if(d.par>=0&&!T[d.par].c)d.part=T[d.par].part;else if(d.par>=0)d.part=k++;else d.part=d.f%2?-1:k++;}
    {Val z{9999,0,0,0};bool bx=T[0].c==0&&T[0].f%2==0;for(auto&x:all(0,0))add(z,x,0);if(bx){vector<Val> O=all(0,1);const FS&s=fs(2,T[0].g,T[0].r);for(size_t i=0;i<O.size();i++){int tot=0;for(size_t j=0;j<s.val.size();j++)tot+=s.n[i][j];O[i].B+=T[0].f/2*tot-T[0].f*s.F[i];add(z,O[i],0);}}
      if(z.B==0&&z.c0==1&&z.c1==0&&n+z.c2<C2){few++;continue;}}                                       // all copies together give too little
    vector<ll> c(1<<k,0);vector<char> ok(1<<k,1);for(H=0;H<(1<<k);H++){Val z{9999,0,0,0};
        // the box of a long node counts f|m| = f/2 |2m|: fs.F of the half-odd kind is in units of 1/2 and is halved below
        vector<Val> O=own(0);if(kind(T[0])==2){const FS&s=fs(2,T[0].g,T[0].r);for(size_t i=0;i<O.size();i++){int tot=0;for(size_t j=0;j<s.val.size();j++)tot+=s.n[i][j];O[i].B+=T[0].f/2*tot-T[0].f*s.F[i];}}
        for(auto&x:O)add(z,x,0);if(H==0){if(z.B!=0||z.c0!=1||z.c1){why["integer part not good"]++;ok[0]=0;break;}c[0]=n+z.c2;}else{if(z.B<=1){ok[H]=0;continue;}c[H]=z.B==2?z.c0:0;}}
    if(!ok[0])continue;ll s=0;for(int h=1;h<(1<<k);h++)if(ok[h])s+=c[h];if(s)nz++;
    // subgroups of Z_2^k: closed under xor, all copies good
    set<vector<int>> done;vector<vector<int>> st={{0}};while(!st.empty()){auto g=st.back();st.pop_back();ll t=0;for(int h:g)t+=c[h];if(t==C2){hit++;printf("%s | copies",l.c_str());for(int h:g){printf(" ");for(int i=0;i<k;i++)putchar('0'+(h>>i&1));printf(":%lld",c[h]);}puts("");}
      for(int h=1;h<(1<<k);h++){if(find(g.begin(),g.end(),h)!=g.end())continue;vector<int> q=g;bool good=true;for(int x:g){q.push_back(x^h);if(!ok[x^h])good=false;}if(!good)continue;sort(q.begin(),q.end());if(done.insert(q).second)st.push_back(q);}}}
  fprintf(stderr,"%lld lines, %lld with less than %d for all copies together, %lld others with a contribution of a half-odd copy at t^2, %lld groups of copies with %d\n",nl,few,C2,nz,hit,C2);for(auto&w:why)fprintf(stderr,"  %s: %lld\n",w.first.c_str(),w.second);}
