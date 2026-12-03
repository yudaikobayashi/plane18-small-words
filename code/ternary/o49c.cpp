// Implementation C (agents/o49r3): complete search for C7-quotients M (m x m over Z[C7]) with
//   M_ij = sum_c x_ij(c) g^c, x in [0,cap], sum_c x_ij(c) = K_ij,
//   rows: sum_j corr(x_ij,x_kj)[d] = t + n[i=k,d=0],  cols: sum_i corr(x_ij,x_ij')[d] = t + n[j=j',d=0],
// and rank_{F729} N <= R, N = (nu(x_ij)), nu(x) = sum_c x_c z^c in F3[z]/Phi7.
// (For order 18, N N^* = 0 forces rank <= 3, so R = 3 is no restriction: this is the full quotient search.)
// Search: rows in input order. Rows are generic until the nu-span has dimension R; then every remaining row
// r has nu-row a.A (A = basis), the feasible coefficient set F_r is enumerated through R pivot columns,
// the integer rows compatible with all placed rows are listed for every remaining row at once (any empty
// list -> prune), and the remaining rows are combined from these lists (smallest first), re-filtering the
// lists after every choice (forward checking on row cross-Gram and column partial sums).
// Shift normal form: spanning forest of the bipartite graph of cells with K not = 0 mod 7, edges taken in
// row-major order; every forest cell holds the lexmin rotation of its block. Multipliers on row 0 (orbit min).
// usage: o49s infile R W w donefile solfile [maxsol]
#include <bits/stdc++.h>
using namespace std;
typedef array<int8_t,7> B7;
int m,n,t,cap,R; int K[16][16];
// ---------- F729 = F3[z]/(Phi7): element = base-3 number of coefficients of z^0..z^5 ----------
static uint16_t FM[729][729], FA[729][729], FNEG[729], FINV[729];
void initF(){
  for(int a=0;a<729;a++)for(int b=0;b<729;b++){
    int ea[6],eb[6],p[12]={0};int x=a,y=b;for(int c=0;c<6;c++){ea[c]=x%3;x/=3;eb[c]=y%3;y/=3;}
    int s=0;for(int c=5;c>=0;c--)s=s*3+(ea[c]+eb[c])%3;FA[a][b]=s;
    for(int i=0;i<6;i++)for(int j=0;j<6;j++)p[i+j]+=ea[i]*eb[j];
    for(int k=11;k>=7;k--){p[k-7]+=p[k];p[k]=0;}         // z^7 = 1
    for(int c=0;c<6;c++)p[c]-=p[6];                       // z^6 = -(1+..+z^5)
    int r=0;for(int c=5;c>=0;c--)r=r*3+((p[c]%3)+3)%3;FM[a][b]=r;}
  for(int a=0;a<729;a++){int x=a,r=0,pw=1;for(int c=0;c<6;c++){r+=((3-x%3)%3)*pw;pw*=3;x/=3;}FNEG[a]=r;}
  for(int a=1;a<729;a++)for(int b=1;b<729;b++)if(FM[a][b]==1){FINV[a]=b;break;}
}
int nuOf(const B7&x){int r=0;for(int c=5;c>=0;c--)r=r*3+(((x[c]-x[6])%3)+3)%3;return r;}
// ---------- blocks ----------
struct Blk{B7 x;int nu;int sc[7];};
vector<Blk> BL[8];
inline void corr(const B7&a,const B7&b,int*o){for(int d=0;d<7;d++){int s=0;for(int c=0;c<7;c++)s+=a[c]*b[(c+d)%7];o[d]=s;}}
bool lexminRot(const B7&x){for(int r=1;r<7;r++){for(int c=0;c<7;c++){int a=x[(c+r)%7],b=x[c];if(a<b)return false;if(a>b)break;}}return true;}
// ---------- state ----------
int X[16][16];                 // block index into BL[K[i][j]]
bool lexf[16][16];
int colS[16][16][7];           // partial column sums, j<=j2
int BAS[16][16],PIV[16],bdim=0;
long long nsol=0,maxsol=1; FILE*solf;
long long cnt[8]={0};          // statistics: [k] = rows placed at depth k
const B7& XB(int i,int j){return BL[K[i][j]][X[i][j]].x;}
inline int colT(int j,int j2,int d){return t+((j==j2&&d==0)?n:0);}
void output(){
  nsol++;fprintf(solf,"SOL");
  for(int i=0;i<m;i++){fprintf(solf," |");for(int j=0;j<m;j++){fprintf(solf," ");for(int c=0;c<7;c++)fprintf(solf,"%d",XB(i,j)[c]);}}
  fprintf(solf,"\n");fflush(solf);
}
// add (sg=+1) or remove (-1) row i to colS; return true if all partial sums <= target
bool colAdd(int i,int sg){
  bool ok=true;int cc[7];
  for(int j=0;j<m;j++){if(!K[i][j])continue;for(int j2=j;j2<m;j2++){if(!K[i][j2])continue;
    corr(XB(i,j),XB(i,j2),cc);for(int d=0;d<7;d++){colS[j][j2][d]+=sg*cc[d];if(colS[j][j2][d]>colT(j,j2,d))ok=false;}}}
  return ok;
}
bool colExact(){for(int j=0;j<m;j++)for(int j2=j;j2<m;j2++)for(int d=0;d<7;d++)if(colS[j][j2][d]!=colT(j,j2,d))return false;return true;}
// exact row check between placed rows i and k (i != k)
bool rowPair(int i,int k){int s[7]={0},cc[7];for(int j=0;j<m;j++){if(!K[i][j]||!K[k][j])continue;corr(XB(i,j),XB(k,j),cc);for(int d=0;d<7;d++)s[d]+=cc[d];}
  for(int d=0;d<7;d++)if(s[d]!=t)return false;return true;}
// ---------- row generation: all rows for row k with given per-column candidate lists, exact Gram vs rows prev[] and self ----------
long long TAILLIM=200000;
struct Gen{int k;vector<int> prev;int L;vector<int> ord;vector<vector<int>> cand;vector<vector<int16_t>> vec;vector<vector<int16_t>> suf;vector<int16_t> tot,tgt;
  int hpos;unordered_map<string,vector<int>> tail;vector<vector<int>>*out;};
void prepGen(Gen&G){
  int k=G.k;G.L=4+7*(int)G.prev.size();
  // order positions by list size
  vector<int> cols(m);iota(cols.begin(),cols.end(),0);
  stable_sort(cols.begin(),cols.end(),[&](int a,int b){return G.cand[a].size()<G.cand[b].size();});
  vector<vector<int>> c2;for(int j:cols)c2.push_back(G.cand[j]);G.cand=c2;G.ord=cols;
  G.vec.assign(m,{});G.suf.assign(m+1,vector<int16_t>(G.L,0));G.tot.assign(G.L,0);G.tgt.assign(G.L,(int16_t)t);G.tgt[0]=t+n;
  vector<vector<int16_t>> mx(m,vector<int16_t>(G.L,0));
  for(int p=0;p<m;p++){int j=G.ord[p];auto&V=G.vec[p];V.resize(G.cand[p].size()*G.L);
    for(size_t q=0;q<G.cand[p].size();q++){const Blk&b=BL[K[k][j]][G.cand[p][q]];int16_t*w=&V[q*G.L];
      for(int d=0;d<4;d++)w[d]=b.sc[d];
      for(size_t a=0;a<G.prev.size();a++){int i=G.prev[a];int cc[7];if(K[i][j])corr(XB(i,j),b.x,cc);else memset(cc,0,sizeof cc);for(int d=0;d<7;d++)w[4+7*a+d]=cc[d];}
      for(int l=0;l<G.L;l++)mx[p][l]=max(mx[p][l],w[l]);}}
  for(int p=m-1;p>=0;p--)for(int l=0;l<G.L;l++)G.suf[p][l]=G.suf[p+1][l]+mx[p][l];
  G.hpos=m;long long prod=1;
  while(G.hpos>1){long long np=prod*(long long)G.cand[G.hpos-1].size();if(np>TAILLIM)break;prod=np;G.hpos--;}
  if(prod<64)G.hpos=m;       // tiny tail: plain DFS
  G.tail.clear();
  if(G.hpos<m){int h=m-G.hpos;vector<int> q(h);vector<int16_t> s(G.L,0);
    function<void(int)> rec=[&](int a){
      if(a==h){auto&v=G.tail[string((char*)s.data(),G.L*2)];v.insert(v.end(),q.begin(),q.end());return;}
      int p=G.hpos+a;for(size_t qq=0;qq<G.cand[p].size();qq++){const int16_t*w=&G.vec[p][qq*G.L];bool ok=true;
        for(int l=0;l<G.L;l++)if(s[l]+w[l]>G.tgt[l]){ok=false;break;} if(!ok)continue;
        for(int l=0;l<G.L;l++)s[l]+=w[l];q[a]=qq;rec(a+1);for(int l=0;l<G.L;l++)s[l]-=w[l];}};
    rec(0);}
}
vector<int> rowbuf;
void genDFS(Gen&G,int p){
  if(p==m){for(int l=0;l<G.L;l++)if(G.tot[l]!=G.tgt[l])return;G.out->push_back(rowbuf);return;}
  if(p==G.hpos){vector<int16_t> r(G.L);for(int l=0;l<G.L;l++)r[l]=G.tgt[l]-G.tot[l];
    auto it=G.tail.find(string((char*)r.data(),G.L*2));if(it==G.tail.end())return;
    int h=m-p;const auto&v=it->second;for(size_t a=0;a<v.size();a+=h){for(int b=0;b<h;b++)rowbuf[G.ord[p+b]]=G.cand[p+b][v[a+b]];G.out->push_back(rowbuf);}
    return;}
  const int L=G.L;const int16_t*nx=G.suf[p+1].data();
  for(size_t q=0;q<G.cand[p].size();q++){const int16_t*w=&G.vec[p][q*L];bool ok=true;
    for(int l=0;l<L;l++){int v=G.tot[l]+w[l];if(v>G.tgt[l]||v+nx[l]<G.tgt[l]){ok=false;break;}}
    if(!ok)continue;rowbuf[G.ord[p]]=G.cand[p][q];for(int l=0;l<L;l++)G.tot[l]+=w[l];genDFS(G,p+1);for(int l=0;l<L;l++)G.tot[l]-=w[l];}
}
// all rows for row k: cell lists cand (by column), Gram exact vs prev
void genRows(int k,const vector<int>&prev,const vector<vector<int>>&cand,vector<vector<int>>&out){
  for(int j=0;j<m;j++)if(cand[j].empty())return;
  Gen G;G.k=k;G.prev=prev;G.cand=cand;G.out=&out;rowbuf.assign(m,0);prepGen(G);genDFS(G,0);
}
// per-cell base candidate list for row k: lexmin filter, column self partial sum filter
vector<int> cellBase(int k,int j){
  vector<int> v;for(int b=0;b<(int)BL[K[k][j]].size();b++){const Blk&B=BL[K[k][j]][b];if(lexf[k][j]&&!lexminRot(B.x))continue;
    bool ok=true;for(int d=0;d<7;d++)if(colS[j][j][d]+B.sc[d]>colT(j,j,d)){ok=false;break;} if(ok)v.push_back(b);}
  return v;
}
// ---------- rank bookkeeping ----------
bool reduceVec(int*v){for(int r=0;r<bdim;r++){int c=v[PIV[r]];if(c){int f=FNEG[c];for(int j=0;j<m;j++)v[j]=FA[v[j]][FM[f][BAS[r][j]]];}}
  for(int j=0;j<m;j++)if(v[j])return false;return true;}
void addBasis(int*v){int p=0;while(!v[p])p++;int f=FINV[v[p]];for(int j=0;j<m;j++)v[j]=FM[f][v[j]];
  for(int r=0;r<bdim;r++){int c=BAS[r][p];if(c){int g=FNEG[c];for(int j=0;j<m;j++)BAS[r][j]=FA[BAS[r][j]][FM[g][v[j]]];}}
  memcpy(BAS[bdim],v,sizeof(int)*m);PIV[bdim]=p;bdim++;}
// ---------- search (implementation C, v2): per row 0, list all candidates of every other row, then clique search ----------
// PT[s1][s2][b1*|BL[s2]|+b2] = corr(BL[s1][b1], BL[s2][b2]) packed in bytes d=0..6.
vector<uint64_t> PT[8][8];
uint64_t packc(const B7&a,const B7&b){int cc[7];corr(a,b,cc);uint64_t v=0;for(int d=0;d<7;d++)v|=(uint64_t)cc[d]<<(8*d);return v;}
void buildPT(int s1,int s2){if(!PT[s1][s2].empty()||BL[s1].empty()||BL[s2].empty())return;auto&P=PT[s1][s2];P.resize(BL[s1].size()*BL[s2].size());
  for(size_t a=0;a<BL[s1].size();a++)for(size_t b=0;b<BL[s2].size();b++)P[a*BL[s2].size()+b]=packc(BL[s1][a].x,BL[s2][b].x);}
uint64_t TGT7;
vector<vector<int>> CL[16];      // candidate rows for row r (given row 0)
vector<array<int,16>> CNU[16];   // their nu vectors
long long nodes=0;
// lists: for each remaining row, indices into CL[r]
void clique(vector<int> rem,vector<vector<int>> L){
  nodes++;
  int bi=0;for(size_t a=1;a<rem.size();a++)if(L[a].size()<L[bi].size())bi=a;
  int r=rem[bi];vector<int> Lr=L[bi];rem.erase(rem.begin()+bi);L.erase(L.begin()+bi);
  for(int ci:Lr){
    const auto&row=CL[r][ci];for(int j=0;j<m;j++)X[r][j]=row[j];
    bool ok=colAdd(r,1);
    int v[16];for(int j=0;j<m;j++)v[j]=CNU[r][ci][j];
    int sB[16][16],sP[16],sD=bdim;memcpy(sB,BAS,sizeof BAS);memcpy(sP,PIV,sizeof PIV);
    if(ok){ if(!reduceVec(v)){ if(bdim>=R) ok=false; else addBasis(v);} }
    if(ok&&rem.empty()){ if(colExact())output(); }
    else if(ok){
      vector<vector<int>> L2(rem.size());bool emp=false;
      for(size_t a=0;a<rem.size()&&!emp;a++){int r2=rem[a];
        const uint64_t* base[16];size_t w2[16];
        for(int j=0;j<m;j++){int s1=K[r][j],s2=K[r2][j];w2[j]=BL[s2].size();base[j]=(s1&&s2)?&PT[s1][s2][(size_t)row[j]*w2[j]]:nullptr;}
        for(int c2:L[a]){const auto&q=CL[r2][c2];uint64_t s=0;for(int j=0;j<m;j++)if(base[j])s+=base[j][q[j]];
          if(s!=TGT7)continue;
          bool g=true;for(int j=0;j<m&&g;j++){const int*sc=BL[K[r2][j]][q[j]].sc;for(int d=0;d<4;d++)if(colS[j][j][d]+sc[d]>colT(j,j,d)){g=false;break;}}
          if(!g)continue;
          if(bdim==R){int u[16];for(int j=0;j<m;j++)u[j]=CNU[r2][c2][j];if(!reduceVec(u))continue;}
          L2[a].push_back(c2);}
        if(L2[a].empty())emp=true;}
      if(!emp)clique(rem,L2);
    }
    memcpy(BAS,sB,sizeof BAS);memcpy(PIV,sP,sizeof PIV);bdim=sD;
    colAdd(r,-1);
    if(nsol>=maxsol)return;
  }
}
long long listTot=0;
void solveRow0(){
  colAdd(0,1);bdim=0;
  {int v[16];for(int j=0;j<m;j++)v[j]=BL[K[0][j]][X[0][j]].nu;if(!reduceVec(v))addBasis(v);}
  vector<int> rem;vector<vector<int>> L;listTot=0;
  for(int r=1;r<m;r++){
    vector<vector<int>> cand(m);for(int j=0;j<m;j++)cand[j]=cellBase(r,j);
    CL[r].clear();genRows(r,{0},cand,CL[r]);
    CNU[r].resize(CL[r].size());for(size_t c=0;c<CL[r].size();c++)for(int j=0;j<m;j++)CNU[r][c][j]=BL[K[r][j]][CL[r][c][j]].nu;
    listTot+=CL[r].size();
    if(CL[r].empty()){colAdd(0,-1);return;}
    rem.push_back(r);vector<int> idx(CL[r].size());iota(idx.begin(),idx.end(),0);L.push_back(idx);
  }
  if(m==1){if(colExact())output();}
  else clique(rem,L);
  colAdd(0,-1);
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage: o49c infile R W w donefile solfile [maxsol] [onlyidx]\n");return 1;}
  FILE*f=fopen(argv[1],"r");if(!f||fscanf(f,"%d %d %d %d",&m,&n,&t,&cap)!=4)return 1;
  for(int i=0;i<m;i++){char buf[64];if(fscanf(f,"%s",buf)!=1)return 1;for(int j=0;j<m;j++)K[i][j]=buf[j]-'0';}fclose(f);
  R=atoi(argv[2]);int W=atoi(argv[3]),w=atoi(argv[4]);string donef=argv[5];solf=fopen(argv[6],"a");if(argc>7)maxsol=atoll(argv[7]);
  long long only=-1;if(argc>8)only=atoll(argv[8]);
  initF();
  TGT7=0;for(int d=0;d<7;d++)TGT7|=(uint64_t)t<<(8*d);
  int mk=0;for(int i=0;i<m;i++)for(int j=0;j<m;j++)mk=max(mk,K[i][j]);
  for(int s=0;s<=mk;s++){
    for(int c0=0;c0<=cap;c0++)for(int c1=0;c1<=cap;c1++)for(int c2=0;c2<=cap;c2++)for(int c3=0;c3<=cap;c3++)for(int c4=0;c4<=cap;c4++)for(int c5=0;c5<=cap;c5++)for(int c6=0;c6<=cap;c6++){
      int c[7]={c0,c1,c2,c3,c4,c5,c6};int sum=0,xx=0;for(int i=0;i<7;i++){sum+=c[i];xx+=c[i]*(c[i]-1);}
      if(sum!=s||xx>t-1)continue;Blk b;for(int i=0;i<7;i++)b.x[i]=c[i];b.nu=nuOf(b.x);corr(b.x,b.x,b.sc);BL[s].push_back(b);}}
  for(int r=1;r<m;r++)for(int r2=1;r2<m;r2++)if(r!=r2)for(int j=0;j<m;j++)if(K[r][j]&&K[r2][j])buildPT(K[r][j],K[r2][j]);
  {int par[32];iota(par,par+32,0);function<int(int)> fd=[&](int x){return par[x]==x?x:par[x]=fd(par[x]);};
   for(int i=0;i<m;i++)for(int j=0;j<m;j++){lexf[i][j]=false;if(K[i][j]==0)continue;int a=fd(i),b=fd(16+j);if(a!=b){par[a]=b;lexf[i][j]=true;}}}
  memset(colS,0,sizeof colS);
  vector<vector<int>> row0;{vector<vector<int>> cand(m);for(int j=0;j<m;j++)cand[j]=cellBase(0,j);genRows(0,{},cand,row0);}
  sort(row0.begin(),row0.end());
  fprintf(stderr,"row0 %zu\n",row0.size());
  vector<char> keep(row0.size(),1);
  { map<vector<int>,int> pos;for(size_t r=0;r<row0.size();r++)pos[row0[r]]=r;
    vector<map<B7,int>> id(mk+1);for(int s=0;s<=mk;s++)for(int b=0;b<(int)BL[s].size();b++)id[s][BL[s][b].x]=b;
    for(size_t r=0;r<row0.size();r++)for(int u=2;u<7&&keep[r];u++){vector<int> img(m);
      for(int j=0;j<m;j++){const B7&x=BL[K[0][j]][row0[r][j]].x;B7 y;for(int c=0;c<7;c++)y[(u*c)%7]=x[c];
        if(lexf[0][j]){B7 best=y;for(int rr=1;rr<7;rr++){B7 z;for(int c=0;c<7;c++)z[c]=y[(c+rr)%7];if(z<best)best=z;}y=best;}
        img[j]=id[K[0][j]].at(y);}
      auto it=pos.find(img);if(it==pos.end()){fprintf(stderr,"multiplier image missing\n");return 2;}
      if(it->second<(int)r)keep[r]=0;}}
  size_t nk=0;for(char c:keep)nk+=c;fprintf(stderr,"after multipliers %zu\n",nk);
  set<long long> done;{FILE*df=fopen(donef.c_str(),"r");if(df){long long a;while(fscanf(df,"%lld",&a)==1)done.insert(a);fclose(df);}}
  auto T0=chrono::steady_clock::now();
  for(size_t r0=0;r0<row0.size();r0++){
    if(!keep[r0]||(long long)(r0%W)!=w||done.count(r0))continue;
    if(only>=0&&(long long)r0!=only)continue;
    for(int j=0;j<m;j++)X[0][j]=row0[r0][j];
    long long b=nsol;nodes=0;auto t1=chrono::steady_clock::now();
    solveRow0();
    double el=chrono::duration<double>(chrono::steady_clock::now()-t1).count();
    {FILE*df=fopen(donef.c_str(),"a");fprintf(df,"%zu\n",r0);fclose(df);}
    fprintf(stderr,"r0 %zu sols %lld lists %lld nodes %lld t %.2f T %.1f\n",r0,nsol-b,listTot,nodes,el,chrono::duration<double>(chrono::steady_clock::now()-T0).count());
    if(nsol>=maxsol)break;
  }
  fprintf(stderr,"END nsol %lld\n",nsol);printf("END nsol %lld\n",nsol);
}
