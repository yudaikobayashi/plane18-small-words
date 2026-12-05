// Exhaustive search: order-27 element, Level 2 (h-quotient, Z9) restricted to the 6 rows of one P-group.
// Row S, side s in {0,1}, u in Z9: v_S[s][u] in {0..5} = the point class R (of side s) hit by the base line y_S
// on the line m^s_u.  Conditions (see REPORT):
//  (col) for each (s,u), S -> v_S[s][u] is a bijection onto {0..5};
//  (cap) for each S,s,R and c in Z3: #{u = c mod 3 : v_S[s][u]=R} <= 2   (Cor. yle2 for k=g^3);
//  (row) for all S,T and d in 1..8: sum_s #{u : v_S[s][u] = v_T[s][u+d]} = 3.
// Symmetry: R-relabelling per side, shift of u per side, multiplier u -> a u (a in Z9^*, both sides), side swap,
// row permutation.  WLOG row 0 = orbit rep with minimal canonical form among the 6 rows.
// Rows 1..5 as a set: rows 1..4 ascending in L0, row 5 forced by (col), must be > row 4.
#include <bits/stdc++.h>
using namespace std;
typedef array<int8_t,9> Sq; typedef array<int8_t,18> Row;
const int MUL[6]={1,2,4,5,7,8};
bool capOK(const int8_t*v){int c[6][3]={};for(int u=0;u<9;u++)if(++c[v[u]][u%3]>2)return false;return true;}
void autoc(const int8_t*v,int*a){for(int d=1;d<=4;d++){a[d]=0;for(int u=0;u<9;u++)a[d]+=v[u]==v[(u+d)%9];}}
Sq relabel(const Sq&w){Sq r;int m[6];for(int i=0;i<6;i++)m[i]=-1;int n=0;for(int u=0;u<9;u++){if(m[w[u]]<0)m[w[u]]=n++;r[u]=m[w[u]];}return r;}
Sq sideCan(const int8_t*v,int a){Sq best;bool f=1;for(int sh=0;sh<9;sh++){Sq w;for(int u=0;u<9;u++)w[u]=v[(a*u+sh)%9];w=relabel(w);if(f||w<best){best=w;f=0;}}return best;}
typedef array<int8_t,18> Key;
Key rowCan(const Row&x){Key best;bool f=1;for(int a:MUL){Sq p=sideCan(&x[0],a),q=sideCan(&x[9],a);if(q<p)swap(p,q);Key k;for(int i=0;i<9;i++){k[i]=p[i];k[9+i]=q[i];}if(f||k<best){best=k;f=0;}}return best;}
bool rowOK(const Row&x){ if(!capOK(&x[0])||!capOK(&x[9]))return false; int a[5],b[5]; autoc(&x[0],a);autoc(&x[9],b); for(int d=1;d<=4;d++)if(a[d]+b[d]!=3)return false; return true;}
bool pairOK(const Row&x,const Row&y){ for(int j=0;j<18;j++)if(x[j]==y[j])return false;
  for(int d=1;d<=8;d++){int t=0;for(int s=0;s<2;s++)for(int u=0;u<9;u++)t+=x[9*s+u]==y[9*s+(u+d)%9]; if(t!=3)return false;} return true;}
long nsol=0; FILE*fsol;
int main(int argc,char**argv){
  int t=atoi(argv[1]),T=atoi(argv[2]); string tag=argv[3];
  // all labelled side sequences with cap
  vector<Sq> all; vector<array<int8_t,5>> allA;
  for(int m=0;m<10077696;m++){Sq v;int q=m;for(int u=0;u<9;u++){v[u]=q%6;q/=6;} if(!capOK(&v[0]))continue; int a[5];autoc(&v[0],a); bool ok=true;for(int d=1;d<=4;d++)if(a[d]>3)ok=false; if(!ok)continue;
    all.push_back(v); array<int8_t,5> A;for(int d=0;d<5;d++)A[d]=d?a[d]:0; allA.push_back(A);}
  fprintf(stderr,"labelled sides %zu\n",all.size());
  // side classes under relabel+shift (a=1)
  set<Sq> cls; for(auto&v:all){ if(relabel(v)!=v)continue; cls.insert(sideCan(&v[0],1)); }
  vector<Sq> C(cls.begin(),cls.end()); fprintf(stderr,"side classes %zu\n",C.size());
  map<array<int8_t,4>,vector<int>> byA; for(int i=0;i<(int)C.size();i++){int a[5];autoc(&C[i][0],a);byA[{(int8_t)a[1],(int8_t)a[2],(int8_t)a[3],(int8_t)a[4]}].push_back(i);}
  map<Key,Row> R0m;
  for(int i=0;i<(int)C.size();i++){int a[5];autoc(&C[i][0],a); array<int8_t,4> k={(int8_t)(3-a[1]),(int8_t)(3-a[2]),(int8_t)(3-a[3]),(int8_t)(3-a[4])}; auto it=byA.find(k); if(it==byA.end())continue;
    for(int j:it->second){Row x;for(int u=0;u<9;u++){x[u]=C[i][u];x[9+u]=C[j][u];} Key kk=rowCan(x); if(!R0m.count(kk))R0m[kk]=x;}}
  vector<pair<Key,Row>> R0(R0m.begin(),R0m.end()); fprintf(stderr,"row0 reps %zu\n",R0.size());
  if(getenv("DUMPREPS")){for(int i=0;i<(int)R0.size();i++){printf("%d ",i);for(int j=0;j<18;j++)printf("%d",R0[i].second[j]);printf("\n");}return 0;}
  string donef="done_"+tag+".txt"; set<int> done; {ifstream f(donef); string w; int id; while(f>>w>>id){ if(w=="done")done.insert(id); string rest; getline(f,rest);} }
  fsol=fopen(("sol_"+tag+"_"+to_string(t)+".txt").c_str(),"a");
  int only=argc>4?atoi(argv[4]):-1;
  for(int id=0;id<(int)R0.size();id++){ if(id%T!=t||done.count(id))continue; if(only>=0&&id!=only)continue;
    auto t0=chrono::steady_clock::now(); const Row&r0=R0[id].second; const Key&C0=R0[id].first; long s0=nsol;
    auto key=[&](int idx,int side,bool comp)->uint32_t{const Sq&v=all[idx];const int8_t*A=&r0[9*side];
      for(int u=0;u<9;u++)if(v[u]==A[u])return 0xFFFFFFFFu;
      uint32_t k=0;for(int d=1;d<=4;d++){int x=allA[idx][d];if(comp)x=3-x;if(x<0||x>3)return 0xFFFFFFFFu;k=k*4+x;}
      for(int d=1;d<=8;d++){int c=0;for(int u=0;u<9;u++)c+=A[u]==v[(u+d)%9]; if(comp)c=3-c; if(c<0||c>3)return 0xFFFFFFFFu; k=k*4+c;}
      return k;};
    unordered_map<uint32_t,vector<int>> H;
    for(int i=0;i<(int)all.size();i++){uint32_t k=key(i,0,false);if(k!=0xFFFFFFFFu)H[k].push_back(i);}
    vector<Row> L;
    for(int i=0;i<(int)all.size();i++){uint32_t k=key(i,1,true);if(k==0xFFFFFFFFu)continue;auto it=H.find(k);if(it==H.end())continue;
      for(int j:it->second){Row x;for(int u=0;u<9;u++){x[u]=all[j][u];x[9+u]=all[i][u];} if(rowCan(x)<C0)continue; L.push_back(x);}}
    sort(L.begin(),L.end()); int n=L.size();
    // compat adjacency (bitsets)
    vector<vector<uint64_t>> adj(n,vector<uint64_t>((n+63)/64,0)); long edges=0;
    // fast pair test: RT[i][s][d] has bit 9R+u iff v_i[s][(u+d)%9]==R ; corr_d(x,y)=sum_s popcount(RT[x][s][0] & RT[y][s][d])
    vector<array<uint64_t,18>> RT(n);
    for(int i=0;i<n;i++)for(int sd=0;sd<2;sd++)for(int d=0;d<9;d++){uint64_t m=0;for(int u=0;u<9;u++)m|=1ull<<(9*L[i][9*sd+(u+d)%9]+u);RT[i][9*sd+d]=m;}
    // L is sorted, so rows with equal 3-prefix (positions 0,1,2) are contiguous; disjoint rows differ there.
    vector<int> pst(217,n); for(int i=n-1;i>=0;i--){int k=L[i][0]*36+L[i][1]*6+L[i][2]; pst[k]=i;} for(int k=215;k>=0;k--) if(pst[k]==n) pst[k]=pst[k+1];
    for(int i=0;i<n;i++){const uint64_t X0=RT[i][0],X1=RT[i][9];
      for(int k=0;k<216;k++){ if(k/36==L[i][0]||k/6%6==L[i][1]||k%6==L[i][2])continue; int lo=max(pst[k],i+1),hi=pst[k+1];
      for(int j=lo;j<hi;j++){ const auto&Y=RT[j]; if((X0&Y[0])|(X1&Y[9]))continue; bool ok=true;
        for(int d=1;d<9;d++) if(__builtin_popcountll(X0&Y[d])+__builtin_popcountll(X1&Y[9+d])!=3){ok=false;break;}
        if(!ok)continue;
        if(!pairOK(L[i],L[j])){fprintf(stderr,"FASTPAIR MISMATCH\n");exit(3);}
        adj[i][j>>6]|=1ull<<(j&63);adj[j][i>>6]|=1ull<<(i&63);edges++;}}}
    long quads=0;
    vector<int> ch;
    function<void(int,vector<uint64_t>&)> rec=[&](int start,vector<uint64_t>&cand){
      if(ch.size()==4){ quads++; Row x; for(int j=0;j<18;j++){int used=1<<r0[j];for(int c:ch)used|=1<<L[c][j];int z=0;while(used>>z&1)z++; if(z>5)return; x[j]=z;}
        if(!(x>L[ch[3]]))return; if(!rowOK(x))return; if(!pairOK(x,r0))return; for(int c:ch)if(!pairOK(x,L[c]))return; if(rowCan(x)<C0)return;
        nsol++; fprintf(fsol,"rep %d sol ",id); for(int j=0;j<18;j++)fprintf(fsol,"%d",r0[j]); for(int c:ch){fprintf(fsol," ");for(int j=0;j<18;j++)fprintf(fsol,"%d",L[c][j]);} fprintf(fsol," ");for(int j=0;j<18;j++)fprintf(fsol,"%d",x[j]); fprintf(fsol,"\n"); fflush(fsol); return;}
      for(int i=start;i<n;i++){ if(!(cand[i>>6]>>(i&63)&1))continue; vector<uint64_t> c2(cand.size()); for(size_t w=0;w<c2.size();w++)c2[w]=cand[w]&adj[i][w]; ch.push_back(i); rec(i+1,c2); ch.pop_back(); }
    };
    vector<uint64_t> all1((n+63)/64,~0ull); rec(0,all1);
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    FILE*fd=fopen(donef.c_str(),"a"); fprintf(fd,"done %d L0 %d edges %ld quads %ld sols %ld sec %.1f\n",id,n,edges,quads,nsol-s0,sec); fclose(fd);
    fprintf(stderr,"done %d L0 %d edges %ld quads %ld sols %ld sec %.1f\n",id,n,edges,quads,nsol-s0,sec);
  }
}
