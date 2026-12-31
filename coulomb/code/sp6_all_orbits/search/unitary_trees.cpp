// Trees of U(r) nodes without boxes, the only quivers with an SU(N) node, N >= 3, whose Higgs branch has no U(1) symmetry.
// The overall U(1) acts trivially and is removed.  If this is done by SU(r_j) at the node j, or by a quotient of it, the fluxes are restricted to (sum of the fluxes of node j) = 0 mod d for a divisor d of r_j;
// d = 1 is the usual unframed quiver.
// usage: unitary_trees C2 NODES Dmin Dmax   all trees with at most NODES nodes, total rank D+1 and at least 2r flavours at every node; prints those with the coefficient C2 of t^2, with their coefficient of t^4.
//   The Coulomb branch has a torus of rank nodes-1, so that NODES = 7 for sp(6), C2 = 78; for sp(5), sp(4), sp(3): 55 6, 36 5, 21 4.
// 2 Delta of a flux is the sum over its levels l of 2 f(b), b_i = number of fluxes >= l at node i, f(b) = -(b,r-b), (a,b) = sum a_i b_i - 1/2 sum_edges (a_i b_j + a_j b_i).  The levels form a chain r > b >= b' >= ... > 0.
// The quiver is good if f(b) >= 1 for all 0 < b < r.
#include <bits/stdc++.h>
using namespace std;typedef long long ll;typedef vector<int> V;
static string code(const vector<V>&nb,int v,int p){vector<string> s;for(int w:nb[v])if(w!=p)s.push_back(code(nb,w,v));sort(s.begin(),s.end());string r="(";for(auto&x:s)r+=x;return r+")";}
int main(int c,char**v){if(c<5)return 1;const int G=atoi(v[1]),NN=atoi(v[2]),A=atoi(v[3]),B=atoi(v[4]);ll all=0,found=0;
  for(int n=2;n<=NN;n++){set<string> seen;V pa(n,0);
    function<void(int)> tree=[&](int k){
      if(k<n){for(pa[k]=0;pa[k]<k;pa[k]++)tree(k+1);return;}
      vector<V> nb(n);for(int i=1;i<n;i++){nb[i].push_back(pa[i]);nb[pa[i]].push_back(i);}string best;for(int i=0;i<n;i++){string s=code(nb,i,-1);if(best.empty()||s<best)best=s;}if(!seen.insert(best).second)return;
      V r(n);ll tried=0,goodn=0;
      auto test=[&](){for(int x=0;x<n;x++){int e=-2*r[x];for(int y:nb[x])e+=r[y];if(e<0)return;}tried++;
        vector<V> one,two;V b(n,0);while(true){int k=0;while(k<n&&b[k]==r[k])b[k++]=0;if(k==n)break;b[k]++;if(b==r)break;
          int f=0;for(int x=0;x<n;x++)f-=2*b[x]*(r[x]-b[x]);for(int i=1;i<n;i++)f+=b[i]*(r[pa[i]]-b[pa[i]])+b[pa[i]]*(r[i]-b[i]);if(f<2)return;if(f==2)one.push_back(b);if(f==4)two.push_back(b);if((int)one.size()>4*G+400)return;}
        goodn++;int big=0;for(int x:r)big+=x>1;
        vector<pair<int,int>> Q={{0,1}};for(int j=0;j<n;j++)for(int d=2;d<=r[j];d++)if(r[j]%d==0)Q.push_back({j,d});
        for(auto&q:Q){auto in=[&](int s){return s%q.second==0;};ll c2=n-1,c4=(ll)n*(n-1)/2+big;for(auto&a:one)c2+=in(a[q.first]);if(c2!=G)continue;
          for(auto&a:one)if(in(a[q.first])){int u=-1;for(int i=0;i<n;i++)u+=(a[i]>0)+(a[i]<r[i]);c4+=u;}for(auto&a:two)c4+=in(a[q.first]);
          for(auto&a:one)for(auto&e:one){bool le=true;for(int i=0;i<n&&le;i++)le=e[i]<=a[i];if(le&&in(a[q.first]+e[q.first]))c4++;}
          found++;printf("  D=%d ranks",accumulate(r.begin(),r.end(),0)-1);for(int x:r)printf(" %d",x);printf(" edges");for(int i=1;i<n;i++)printf(" %d-%d",pa[i],i);if(q.second>1)printf(" sum of node %d = 0 mod %d",q.first,q.second);printf(": 1, %lld, %lld\n",c2,c4);}};
      function<void(int,int)> rec=[&](int i,int left){if(i==n){if(!left)test();return;}
        for(int x=1;x<=left-(n-1-i);x++){r[i]=x;bool ok=true;for(int y=0;y<=i&&ok;y++){int e=-2*r[y];bool full=true;for(int z:nb[y]){if(z>i){full=false;break;}e+=r[z];}ok=!(full&&e<0);}if(ok)rec(i+1,left-x);}};
      for(int D=A;D<=B;D++)rec(0,D+1);all+=goodn;};
    tree(1);}
  printf("finished: %lld good trees, %lld with the coefficient %d of t^2\n",all,found,G);}
