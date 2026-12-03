// Second, independently written implementation of the C7-quotient search with rank bound (cf. q7rank.cpp).
// Differences from q7rank: F729 via log/exp tables of a primitive element; canonical forms by lexMAX rotation;
// rows-before-span enumerated by DFS + sorted-array (binary search) tail table; determined rows via
// Gauss-Jordan on an R x R minor computed from scratch per row; multiplier reduction via orbit-min test on row 0.
// usage: q7b infile R W w donefile solfile [maxsol] [nomult]
#include <bits/stdc++.h>
using namespace std;
typedef array<int,7> V7;
int m, n, t, cap, R;
vector<vector<int>> K;
// ---------------- F729 = F3[z]/(1+z+...+z^6) via log tables ----------------
typedef array<int,6> E6;
static int EXPT[728*2], LOGT[729];
int pack(const E6&e){int v=0;for(int i=5;i>=0;i--)v=v*3+e[i];return v;}
E6 unpack(int v){E6 e;for(int i=0;i<6;i++){e[i]=v%3;v/=3;}return e;}
E6 polymul(const E6&a,const E6&b){
  int p[13]={0};for(int i=0;i<6;i++)for(int j=0;j<6;j++)p[i+j]+=a[i]*b[j];
  // reduce degrees 11..6 using z^6 = -(z^5+...+1)
  for(int d=11;d>=6;d--){int c=p[d]%3;p[d]=0;if(!c)continue;for(int i=0;i<6;i++)p[d-6+i]-=c;}
  E6 r;for(int i=0;i<6;i++)r[i]=((p[i]%3)+3)%3;return r;
}
int fadd(int a,int b){E6 x=unpack(a),y=unpack(b);for(int i=0;i<6;i++)x[i]=(x[i]+y[i])%3;return pack(x);}
static int ADDT[729][729];
inline int fmul(int a,int b){if(!a||!b)return 0;return EXPT[LOGT[a]+LOGT[b]];}
inline int finv(int a){return EXPT[(728-LOGT[a])%728];}
inline int fneg(int a){return fmul(a,EXPT[364]);} // -1 = g^364
void initField(){
  for(int g=2;g<729;g++){ // find a primitive element
    E6 ge=unpack(g),x=unpack(1);int ord=0;
    do{x=polymul(x,ge);ord++;}while(pack(x)!=1&&ord<729);
    if(ord==728){E6 y=unpack(1);for(int k=0;k<728;k++){EXPT[k]=EXPT[k+728]=pack(y);LOGT[pack(y)]=k;y=polymul(y,ge);}break;}
  }
  for(int a=0;a<729;a++)for(int b=0;b<729;b++)ADDT[a][b]=fadd(a,b);
  if(fmul(EXPT[364],EXPT[364])!=1||ADDT[1][EXPT[364]]!=0){fprintf(stderr,"field error\n");exit(3);}
}
int nuB(const V7&x){ // sum_c x_c z^c reduced mod Phi7 over F3
  int p[7];for(int c=0;c<7;c++)p[c]=x[c];
  for(int i=0;i<6;i++)p[i]-=p[6]; E6 e;for(int i=0;i<6;i++)e[i]=((p[i]%3)+3)%3;return pack(e);
}
// ---------------- blocks ----------------
struct Blk{V7 x;int nu;};
vector<vector<Blk>> BS; // by sum
V7 rot(const V7&x,int r){V7 y;for(int c=0;c<7;c++)y[c]=x[(c+r)%7];return y;}
bool isLexMaxRot(const V7&x){for(int r=1;r<7;r++)if(rot(x,r)>x)return false;return true;}
V7 lexMaxRot(const V7&x){V7 b=x;for(int r=1;r<7;r++)b=max(b,rot(x,r));return b;}
int cor(const V7&a,const V7&b,int d){int s=0;for(int c=0;c<7;c++)s+=a[c]*b[(c+d)%7];return s;}
// ---------------- state ----------------
vector<vector<int>> X;  // chosen block index per (row,col)
const V7& XB(int i,int j){return BS[K[i][j]][X[i][j]].x;}
long long nsol=0,maxsol=1; FILE*solf;
int RB[16][32];int rdim=0; // row basis (not reduced; we recompute rank each time)
int rankOf(vector<vector<int>> A){ // gaussian elimination over F729, rows of length m
  int r=0;for(int c=0;c<m&&r<(int)A.size();c++){int p=-1;for(int i=r;i<(int)A.size();i++)if(A[i][c]){p=i;break;}if(p<0)continue;
    swap(A[p],A[r]);int iv=finv(A[r][c]);for(int j=0;j<m;j++)A[r][j]=fmul(A[r][j],iv);
    for(int i=0;i<(int)A.size();i++)if(i!=r&&A[i][c]){int f=fneg(A[i][c]);for(int j=0;j<m;j++)A[i][j]=ADDT[A[i][j]][fmul(f,A[r][j])];}r++;}
  return r;
}
vector<vector<int>> basisRows; // rows of N chosen as basis (independent)
bool columnsOK(int upto,bool exact){
  for(int j=0;j<m;j++)for(int j2=j;j2<m;j2++)for(int d=0;d<7;d++){
    int s=0;for(int i=0;i<=upto;i++)if(K[i][j]&&K[i][j2])s+=cor(XB(i,j),XB(i,j2),d);
    int tg=t+((j==j2&&d==0)?n:0); if(exact?s!=tg:s>tg)return false;}
  return true;
}
void emit(){nsol++;fprintf(solf,"SOL");for(int i=0;i<m;i++){fprintf(solf," |");for(int j=0;j<m;j++){fprintf(solf," ");for(int c=0;c<7;c++)fprintf(solf,"%d",XB(i,j)[c]);}}fprintf(solf,"\n");fflush(solf);}
void doRow(int k);
void rowComplete(int k){
  vector<int> nv(m);for(int j=0;j<m;j++)nv[j]=BS[K[k][j]][X[k][j]].nu;
  vector<vector<int>> A=basisRows;A.push_back(nv);
  int rk=rankOf(A); bool added=false;
  if(rk>(int)basisRows.size()){ if((int)basisRows.size()>=R)return; basisRows.push_back(nv);added=true;}
  if(columnsOK(k,k==m-1)){ if(k==m-1)emit(); else doRow(k+1); }
  if(added)basisRows.pop_back();
}
// row constraints: vector of length L = 4 (self d=0..3) + 7k (cross with previous rows)
struct Cand{int bi;vector<int> w;};
void rowSearch(int k,const vector<int>&cols,const vector<vector<int>>&candIdx,bool canonFirst){
  int L=4+7*k; vector<int> tg(L,t); tg[0]=t+n;
  int P=cols.size();
  vector<vector<Cand>> C(P);
  for(int p=0;p<P;p++){int j=cols[p];for(int bi:candIdx[p]){const V7&x=BS[K[k][j]][bi].x;Cand c;c.bi=bi;c.w.assign(L,0);
      for(int d=0;d<4;d++)c.w[d]=cor(x,x,d);
      for(int i=0;i<k;i++)if(K[i][j])for(int d=0;d<7;d++)c.w[4+7*i+d]=cor(XB(i,j),x,d);
      bool ok=true;for(int l=0;l<L;l++)if(c.w[l]>tg[l])ok=false; if(ok)C[p].push_back(c);}}
  // split: tail = last positions with product <= LIM (at least position 0 stays in head)
  int split=P; long long prod=1; while(split>1){long long np=prod*(long long)max<size_t>(1,C[split-1].size());if(np>300000)break;prod=np;split--;}
  // tail table: sorted vector of (key, indices)
  vector<pair<vector<int>,vector<int>>> tab;
  { vector<int> s(L,0),ix(P-split,0);
    function<void(int)> go=[&](int a){ if(a==P-split){tab.push_back({s,ix});return;}
      for(size_t q=0;q<C[split+a].size();q++){const auto&w=C[split+a][q].w;bool ok=true;for(int l=0;l<L;l++)if(s[l]+w[l]>tg[l]){ok=false;break;}if(!ok)continue;
        for(int l=0;l<L;l++)s[l]+=w[l];ix[a]=q;go(a+1);for(int l=0;l<L;l++)s[l]-=w[l];}};
    go(0); sort(tab.begin(),tab.end()); }
  vector<int> s(L,0);
  function<void(int)> head=[&](int p){
    if(nsol>=maxsol)return;
    if(p==split){ vector<int> need(L);for(int l=0;l<L;l++)need[l]=tg[l]-s[l];
      auto lo=lower_bound(tab.begin(),tab.end(),make_pair(need,vector<int>()));
      for(auto it=lo;it!=tab.end()&&it->first==need;++it){
        for(int a=0;a<P-split;a++)X[k][cols[split+a]]=C[split+a][it->second[a]].bi;
        rowComplete(k); if(nsol>=maxsol)return;}
      return; }
    for(auto&c:C[p]){
      if(p==0&&canonFirst&&!isLexMaxRot(BS[K[k][cols[0]]][c.bi].x))continue;
      bool ok=true;for(int l=0;l<L;l++)if(s[l]+c.w[l]>tg[l]){ok=false;break;}if(!ok)continue;
      X[k][cols[p]]=c.bi;for(int l=0;l<L;l++)s[l]+=c.w[l];head(p+1);for(int l=0;l<L;l++)s[l]-=c.w[l];
      if(nsol>=maxsol)return;}
  };
  head(0);
}
vector<vector<vector<int>>> BYNU; // [sum][nu]
void doRow(int k){
  int D=basisRows.size();
  if(D<R){
    // generic: canonical = first column (natural order) with K not in {0,7} holds a lexmax-rotation block
    int f=-1;for(int j=0;j<m;j++)if(K[k][j]%7){f=j;break;}
    vector<int> cols;cols.push_back(f);for(int j=0;j<m;j++)if(j!=f)cols.push_back(j);
    vector<vector<int>> ci;for(int j:cols){vector<int> v(BS[K[k][j]].size());iota(v.begin(),v.end(),0);ci.push_back(v);}
    rowSearch(k,cols,ci,true);return;
  }
  // determined: choose R columns whose R x R minor of the basis is nonsingular, minimizing product of list sizes (greedy)
  vector<int> order(m);iota(order.begin(),order.end(),0);
  sort(order.begin(),order.end(),[&](int a,int b){return BS[K[k][a]].size()<BS[K[k][b]].size();});
  vector<int> J;
  for(int j:order){ if((int)J.size()==R)break; vector<int> T=J;T.push_back(j);
    vector<vector<int>> Mx(T.size(),vector<int>(m,0)); // columns of basis restricted to T, as rows
    for(size_t a=0;a<T.size();a++)for(int r=0;r<R;r++)Mx[a][r]=basisRows[r][T[a]];
    if(rankOf(Mx)==(int)T.size())J=T; }
  if((int)J.size()<R){fprintf(stderr,"pivot failure\n");exit(4);}
  vector<int> rest;for(int j=0;j<m;j++)if(find(J.begin(),J.end(),j)==J.end())rest.push_back(j);
  vector<size_t> idx(R,0);
  while(true){
    // solve a (1xR): sum_r a_r basis[r][J[q]] = nu_q, via Gauss-Jordan on augmented system (R x (R+1))
    vector<vector<int>> A(R,vector<int>(R+1));
    for(int q=0;q<R;q++){for(int r=0;r<R;r++)A[q][r]=basisRows[r][J[q]];A[q][R]=BS[K[k][J[q]]][idx[q]].nu;}
    for(int c=0;c<R;c++){int p=c;while(!A[p][c])p++;swap(A[p],A[c]);int iv=finv(A[c][c]);for(int z=0;z<=R;z++)A[c][z]=fmul(A[c][z],iv);
      for(int q=0;q<R;q++)if(q!=c&&A[q][c]){int f2=fneg(A[q][c]);for(int z=0;z<=R;z++)A[q][z]=ADDT[A[q][z]][fmul(f2,A[c][z])];}}
    vector<int> a(R);for(int r=0;r<R;r++)a[r]=A[r][R];
    bool ok=true; vector<vector<int>> ci; vector<int> cols;
    for(int q=0;q<R;q++){cols.push_back(J[q]);ci.push_back({(int)idx[q]});}
    for(int j:rest){int tgv=0;for(int r=0;r<R;r++)tgv=ADDT[tgv][fmul(a[r],basisRows[r][j])];
      if(BYNU[K[k][j]][tgv].empty()){ok=false;break;} cols.push_back(j);ci.push_back(BYNU[K[k][j]][tgv]);}
    if(ok){
      // rotation normal form for determined rows: handled by requiring lexmax of the canonical column's block
      int f=-1;for(int j=0;j<m;j++)if(K[k][j]%7){f=j;break;}
      // filter candidates of column f to lexmax-rotation blocks
      for(size_t p=0;p<cols.size();p++)if(cols[p]==f){vector<int> v;for(int bi:ci[p])if(isLexMaxRot(BS[K[k][f]][bi].x))v.push_back(bi);ci[p]=v;}
      bool empty=false;for(auto&v:ci)if(v.empty())empty=true;
      if(!empty)rowSearch(k,cols,ci,false);
    }
    if(nsol>=maxsol)return;
    int q=0;while(q<R){idx[q]++;if(idx[q]<BS[K[k][J[q]]].size())break;idx[q]=0;q++;}if(q==R)break;
  }
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 1;}
  {ifstream in(argv[1]);in>>m>>n>>t>>cap;K.assign(m,vector<int>(m));for(int i=0;i<m;i++){string s;in>>s;for(int j=0;j<m;j++)K[i][j]=s[j]-'0';}}
  R=atoi(argv[2]);int W=atoi(argv[3]),w=atoi(argv[4]);string donef=argv[5];solf=fopen(argv[6],"a");if(argc>7)maxsol=atoll(argv[7]);
  bool mult=!(argc>8&&string(argv[8])=="nomult");
  initField();
  int mk=0;for(auto&r:K)for(int x:r)mk=max(mk,x);
  BS.assign(mk+1,{});
  { V7 x{};function<void(int,int,int)> g=[&](int c,int s,int xx){ if(s>mk||xx>t-1)return; if(c==7){BS[s].push_back({x,nuB(x)});return;}
      for(int v=0;v<=cap;v++){x[c]=v;g(c+1,s+v,xx+v*(v-1));} }; g(0,0,0); }
  BYNU.assign(mk+1,vector<vector<int>>(729));
  for(int s=0;s<=mk;s++)for(int i=0;i<(int)BS[s].size();i++)BYNU[s][BS[s][i].nu].push_back(i);
  X.assign(m,vector<int>(m,0));
  // row 0: each block lexmax under rotation; self Gram (all 7 d) exact
  vector<vector<int>> R0;
  { vector<int> cur(m);V7 acc{};
    function<void(int)> g=[&](int j){ if(j==m){for(int d=0;d<7;d++)if(acc[d]!=t+(d==0?n:0))return;R0.push_back(cur);return;}
      for(int bi=0;bi<(int)BS[K[0][j]].size();bi++){const V7&x=BS[K[0][j]][bi].x;if(!isLexMaxRot(x))continue;
        V7 c;bool ok=true;for(int d=0;d<7;d++){c[d]=cor(x,x,d);if(acc[d]+c[d]>t+(d==0?n:0))ok=false;}if(!ok)continue;
        for(int d=0;d<7;d++)acc[d]+=c[d];cur[j]=bi;g(j+1);for(int d=0;d<7;d++)acc[d]-=c[d];}};
    g(0); }
  // multiplier orbit-min test
  vector<char> keep(R0.size(),1);
  if(mult){ map<vector<V7>,int> id; for(size_t r=0;r<R0.size();r++){vector<V7> key;for(int j=0;j<m;j++)key.push_back(BS[K[0][j]][R0[r][j]].x);id[key]=r;}
    for(size_t r=0;r<R0.size();r++)for(int u=2;u<=6;u++){vector<V7> key;
      for(int j=0;j<m;j++){const V7&x=BS[K[0][j]][R0[r][j]].x;V7 y;for(int c=0;c<7;c++)y[(c*u)%7]=x[c];key.push_back(lexMaxRot(y));}
      auto it=id.find(key);if(it==id.end()){fprintf(stderr,"mult image missing\n");exit(5);} if(it->second<(int)r){keep[r]=0;break;}}
  }
  size_t nk=0;for(char c:keep)nk+=c;
  fprintf(stderr,"row0 %zu kept %zu\n",R0.size(),nk);
  set<int> done;{ifstream df(donef);int a;while(df>>a)done.insert(a);}
  auto T0=chrono::steady_clock::now();
  for(size_t r=0;r<R0.size();r++){
    if(!keep[r]||(int)(r%W)!=w||done.count(r))continue;
    for(int j=0;j<m;j++)X[0][j]=R0[r][j];
    basisRows.clear(); long long b=nsol; rowComplete(0);
    {ofstream df(donef,ios::app);df<<r<<"\n";}
    fprintf(stderr,"r0 %zu sols %lld t %.1f\n",r,nsol-b,chrono::duration<double>(chrono::steady_clock::now()-T0).count());
    if(nsol>=maxsol)break;
  }
  printf("END nsol %lld\n",nsol);fprintf(stderr,"END nsol %lld\n",nsol);
}
