// Cyclic hyperoval case: hyperoval {P} u Z_p invariant under x->x+1.
// Exact cover: 1-factorization of K(Z_p^*) into n-1=p-2 matchings such that the pairs of edges inside each
// factor hit every translation orbit of disjoint edge pairs exactly once. One factor is a starter (fixed line).
// usage: dlxcyc p wk WK outfile [maxsol]
#include <bits/stdc++.h>
using namespace std;
int p; vector<pair<int,int>> E; int eid[64][64]; vector<vector<int>> orb; int NORB;
// ---- DLX ----
struct DLX{
  vector<int> L,R,U,D,C,S,row; int root=0; int nItems;
  void init(int n){nItems=n; L.resize(n+1);R.resize(n+1);U.resize(n+1);D.resize(n+1);C.resize(n+1);S.assign(n+1,0);row.assign(n+1,-1);
    for(int i=0;i<=n;i++){L[i]=i-1;R[i]=i+1;U[i]=D[i]=i;C[i]=i;} L[0]=n;R[n]=0;}
  void addRow(int r,const vector<int>& items){int first=-1;
    for(int it:items){int c=it+1; int x=L.size(); L.push_back(x);R.push_back(x);U.push_back(U[c]);D.push_back(c);C.push_back(c);row.push_back(r);
      D[U[c]]=x;U[c]=x;S[c]++; if(first<0)first=x; else {L[x]=L[first];R[x]=first;R[L[first]]=x;L[first]=x;}}}
  void cover(int c){L[R[c]]=L[c];R[L[c]]=R[c]; for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];S[C[j]]--;}}
  void uncover(int c){for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){S[C[j]]++;U[D[j]]=j;D[U[j]]=j;} L[R[c]]=c;R[L[c]]=c;}
  long long nodes=0,sols=0,maxsol=1; vector<int> cur, first;
  bool search(){ nodes++;
    if(R[root]==root){sols++; if(first.empty()) first=cur; return sols>=maxsol;}
    int c=-1,best=INT_MAX; for(int j=R[root];j!=root;j=R[j]) if(S[j]<best){best=S[j];c=j;}
    if(best==0) return false;
    cover(c);
    for(int r=D[c];r!=c;r=D[r]){ cur.push_back(row[r]); for(int j=R[r];j!=r;j=R[j]) cover(C[j]);
      bool stop=search(); for(int j=L[r];j!=r;j=L[j]) uncover(C[j]); cur.pop_back(); if(stop){uncover(c);return true;} }
    uncover(c); return false; }
  // Knuth estimator: one random path, returns estimated node count
  double probe(mt19937_64& rng){ double est=1,prod=1; vector<pair<int,int>> st;
    while(true){ if(R[root]==root) break;
      int c=-1,best=INT_MAX; for(int j=R[root];j!=root;j=R[j]) if(S[j]<best){best=S[j];c=j;}
      if(best==0) break;
      cover(c); int k=rng()%best; int r=D[c]; while(k--) r=D[r];
      for(int j=R[r];j!=r;j=R[j]) cover(C[j]); st.push_back({c,r}); prod*=best; est+=prod; }
    for(int i=st.size()-1;i>=0;i--){int c=st[i].first,r=st[i].second; for(int j=L[r];j!=r;j=L[j]) uncover(C[j]); uncover(c);}
    return est; }
};
vector<vector<int>> opts; vector<vector<int>> optEdges;
vector<char> edgeBan, orbBan; vector<int> curE;
void gen(unsigned mask){
  if(!mask){ vector<int> it; for(int e:curE) it.push_back(e);
    vector<int> os; for(size_t i=0;i<curE.size();i++)for(size_t j=i+1;j<curE.size();j++) os.push_back(orb[curE[i]][curE[j]]);
    opts.push_back(it); optEdges.push_back(os); return; }
  int a=__builtin_ctz(mask);
  for(int b=a+1;b<p;b++) if(mask>>b&1){ int e=eid[a][b]; if(edgeBan[e]) continue;
    bool ok=true; vector<int> added;
    for(int f:curE){int o=orb[e][f]; if(orbBan[o]){ok=false;break;} orbBan[o]=1; added.push_back(o);}
    if(ok){curE.push_back(e); gen(mask&~(1u<<a)&~(1u<<b)); curE.pop_back();}
    for(int o:added) orbBan[o]=0; }
}
int main(int argc,char**argv){
  p=atoi(argv[1]); int wk=atoi(argv[2]),WK=atoi(argv[3]); string out=argv[4]; long long maxsol=argc>5?atoll(argv[5]):1; int g=argc>6?atoi(argv[6]):1;
  vector<int> W; {int m=1; do{W.push_back(m); m=m*g%atoi(argv[1]);}while(m!=1);}
  for(int a=0;a<p;a++)for(int b=a+1;b<p;b++){eid[a][b]=eid[b][a]=E.size();E.push_back({a,b});}
  int ne=E.size(); orb.assign(ne,vector<int>(ne,-1)); map<vector<int>,int> ids;
  for(int e=0;e<ne;e++)for(int f=0;f<ne;f++){ auto [a,b]=E[e]; auto [c,d]=E[f];
    if(a==c||a==d||b==c||b==d||e==f) continue; vector<int> best;
    for(int t=0;t<p;t++){int x1=(a+t)%p,y1=(b+t)%p,x2=(c+t)%p,y2=(d+t)%p;
      vector<int> v1={min(x1,y1),max(x1,y1)},v2={min(x2,y2),max(x2,y2)}; if(v2<v1)swap(v1,v2);
      vector<int> v={v1[0],v1[1],v2[0],v2[1]}; if(best.empty()||v<best)best=v;}
    auto it=ids.find(best); int id; if(it==ids.end()){id=ids.size();ids[best]=id;} else id=it->second; orb[e][f]=id;}
  NORB=ids.size();
  // starters and classes under multipliers
  vector<vector<int>> starters; {
    function<void(unsigned,unsigned,vector<int>&)> rec=[&](unsigned mask,unsigned used,vector<int>& cur){
      if(!mask){starters.push_back(cur);return;} int a=__builtin_ctz(mask);
      for(int b=a+1;b<p;b++) if(mask>>b&1){int d=min((b-a)%p,(a-b+p)%p); if(used>>d&1) continue;
        cur.push_back(eid[a][b]); rec(mask&~(1u<<a)&~(1u<<b),used|(1u<<d),cur); cur.pop_back();}};
    unsigned mask=0; for(int v=1;v<p;v++)mask|=1u<<v; vector<int> cur; rec(mask,0,cur);}
  auto mulE=[&](int e,int m){int a=E[e].first*m%p,b=E[e].second*m%p; return eid[a][b];};
  set<vector<int>> cls;
  for(auto& st:starters){
    { vector<int> s0=st; sort(s0.begin(),s0.end()); bool inv=true;
      for(int m:W){ vector<int> v; for(int e:st) v.push_back(mulE(e,m)); sort(v.begin(),v.end()); if(v!=s0){inv=false;break;} }
      if(!inv) continue; } vector<int> best;
    for(int m=1;m<p;m++){ if(std::gcd(m,p)!=1) continue; vector<int> v; for(int e:st){int a=E[e].first*m%p,b=E[e].second*m%p; v.push_back(eid[a][b]);} sort(v.begin(),v.end()); if(best.empty()||v<best)best=v;}
    cls.insert(best);}
  vector<vector<int>> reps(cls.begin(),cls.end());
  fprintf(stderr,"p %d orbits %d starters %zu classes %zu\n",p,NORB,starters.size(),reps.size());
  set<int> done; { ifstream in(out); string line; while(getline(in,line)) if(!line.empty()) done.insert(atoi(line.c_str())); }
  for(size_t k=0;k<reps.size();k++){ if((int)k%WK!=wk||done.count(k)) continue;
    auto t0=chrono::steady_clock::now();
    edgeBan.assign(ne,0); orbBan.assign(NORB,0); auto& st=reps[k];
    for(int e:st) edgeBan[e]=1; for(int a:st)for(int b:st) if(a!=b) orbBan[orb[a][b]]=1;
    for(int e=0;e<ne;e++) if(E[e].first==0) edgeBan[e]=1;
    opts.clear(); optEdges.clear(); unsigned mask=0; for(int v=1;v<p;v++)mask|=1u<<v; gen(mask);
    { // merge into W-orbits
      map<vector<int>,int> pos; for(size_t r=0;r<opts.size();r++){ auto v=opts[r]; sort(v.begin(),v.end()); pos[v]=r; }
      vector<vector<int>> no,ne2; vector<char> seenr(opts.size(),0);
      for(size_t r=0;r<opts.size();r++){ if(seenr[r]) continue; set<vector<int>> orbm; bool ok=true;
        for(int m:W){ vector<int> v; for(int e:opts[r]) v.push_back(mulE(e,m)); sort(v.begin(),v.end());
          auto it=pos.find(v); if(it==pos.end()){ok=false;break;} seenr[it->second]=1; orbm.insert(v);}
        if(!ok) continue;
        vector<int> ae,ao; for(auto& v:orbm){ for(int e:v) ae.push_back(e); for(size_t i=0;i<v.size();i++)for(size_t j=i+1;j<v.size();j++) ao.push_back(orb[v[i]][v[j]]); }
        vector<int> se=ae,so=ao; sort(se.begin(),se.end()); sort(so.begin(),so.end());
        if(adjacent_find(se.begin(),se.end())!=se.end()||adjacent_find(so.begin(),so.end())!=so.end()) continue;
        no.push_back(ae); ne2.push_back(ao); }
      opts=no; optEdges=ne2; }
    // items: edges (index e) + orbits (ne + o); only unbanned
    vector<int> itemId(ne+NORB,-1); int ni=0;
    for(int e=0;e<ne;e++) if(!edgeBan[e]) itemId[e]=ni++;
    for(int o=0;o<NORB;o++) if(!orbBan[o]) itemId[ne+o]=ni++;
    DLX X; X.init(ni); X.maxsol=maxsol;
    for(size_t r=0;r<opts.size();r++){ vector<int> it; for(int e:opts[r]) it.push_back(itemId[e]); for(int o:optEdges[r]) it.push_back(itemId[ne+o]); X.addRow(r,it);}
    if(maxsol<0){ mt19937_64 rng(k); double sum=0; int N=-maxsol; for(int i=0;i<N;i++) sum+=X.probe(rng);
      fprintf(stderr,"%zu opts %zu est nodes %.3g\n",k,opts.size(),sum/N); continue; }
    X.search();
    double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    FILE*f=fopen(out.c_str(),"a"); fprintf(f,"%zu opts %zu nodes %lld sols %lld time %.1f",k,opts.size(),X.nodes,X.sols,sec);
    if(X.sols){ fprintf(f," start"); for(int e:st)fprintf(f," %d-%d",E[e].first,E[e].second); fprintf(f," sol");
      for(int r:X.first){fprintf(f," |"); for(int e:opts[r]) fprintf(f," %d-%d",E[e].first,E[e].second);} }
    fprintf(f,"\n"); fclose(f);
    fprintf(stderr,"%zu opts %zu nodes %lld sols %lld %.1fs\n",k,opts.size(),X.nodes,X.sols,sec);
  }
}
