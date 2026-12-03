// C7-quotient search with a rank bound on the F729 reduction (agents/order49_rank.md, independent code).
// M (m x m) over Z[C7]: M_ij = sum_c x_ij(c) g^c, x in [0,cap], sum_c x_ij(c) = K_ij,
//   rows:  sum_j corr(x_ij, x_kj)[d] = t + n[i=k, d=0]   (corr(a,b)[d] = sum_c a[c] b[c+d])
//   cols:  sum_i corr(x_ij, x_ij')[d] = t + n[j=j', d=0]
// N = (nu(x_ij)) in M_m(F729), F729 = F3[z]/Phi7, nu(x) = sum_{c<6} (x_c - x_6) z^c.  Require rank N <= R.
// Normal form: row 0 blocks lexmin under rotation (column shifts); rows >= 1 lexmin under global rotation.
// Rows with dim(span) == R are generated from the span (choose R pivot columns, solve, look up blocks by nu).
// usage: q7rank infile R W w donefile solfile [maxsol]
//   infile: "m n t cap" then m lines of K (row order = search order).  Row-0 candidates with idx % W == w.
#include <bits/stdc++.h>
using namespace std;
typedef array<int8_t,7> Blk;
int m,n,t,cap,R; vector<vector<int>> K;
// ---------- F729 ----------
int ADD[729][729], MUL[729][729], NEG[729], INV[729];
int enc(const int*e){int v=0;for(int c=5;c>=0;c--)v=v*3+e[c];return v;}
void dec(int v,int*e){for(int c=0;c<6;c++){e[c]=v%3;v/=3;}}
void initF(){
  for(int a=0;a<729;a++)for(int b=0;b<729;b++){
    int ea[6],eb[6],s[6],p[12]={0};dec(a,ea);dec(b,eb);
    for(int c=0;c<6;c++)s[c]=(ea[c]+eb[c])%3; ADD[a][b]=enc(s);
    for(int i=0;i<6;i++)for(int j=0;j<6;j++)p[i+j]+=ea[i]*eb[j];
    // reduce mod Phi7: z^6 = -(1+...+z^5); z^7 = 1
    for(int k=11;k>=7;k--){p[k-7]+=p[k];p[k]=0;}
    for(int c=0;c<6;c++)p[c]-=p[6];
    int r[6];for(int c=0;c<6;c++)r[c]=((p[c]%3)+3)%3; MUL[a][b]=enc(r);
  }
  for(int a=0;a<729;a++){int e[6];dec(a,e);for(int c=0;c<6;c++)e[c]=(3-e[c])%3;NEG[a]=enc(e);}
  for(int a=1;a<729;a++)for(int b=1;b<729;b++)if(MUL[a][b]==1){INV[a]=b;break;}
}
int nuOf(const Blk&x){int e[6];for(int c=0;c<6;c++)e[c]=(((x[c]-x[6])%3)+3)%3;return enc(e);}
// ---------- blocks ----------
struct BI{Blk x;int nu;int xx;};
vector<vector<BI>> BL;              // by sum
vector<vector<vector<int>>> BYNU;    // [sum][nu] -> indices into BL[sum]
inline void corr(const Blk&a,const Blk&b,int*out){for(int d=0;d<7;d++){int s=0;for(int c=0;c<7;c++)s+=a[c]*b[(c+d)%7];out[d]=s;}}
bool lexminRot(const Blk&x){for(int r=1;r<7;r++){for(int c=0;c<7;c++){int a=x[(c+r)%7],b=x[c];if(a<b)return false;if(a>b)break;}}return true;}
// ---------- state ----------
vector<vector<int>> cur;      // cur[i][j] = block index (into BL[K[i][j]])
vector<int> rowsDone;
int basis[16][32]; int bdim=0;
int piv[16];
long long nsol=0, maxsol=1; FILE* solf;
long long nodes=0; bool collect0=false; vector<vector<int>> row0;
const Blk& B(int i,int j){return BL[K[i][j]][cur[i][j]].x;}
// reduce vector v against basis; returns true if in span
bool reduceVec(int*v){
  for(int r=0;r<bdim;r++){int c=v[piv[r]];if(c){int f=NEG[c];for(int j=0;j<m;j++)v[j]=ADD[v[j]][MUL[f][basis[r][j]]];}}
  for(int j=0;j<m;j++)if(v[j])return false;return true;
}
void addBasis(int*v){ // v already reduced, nonzero
  int p=0;while(!v[p])p++; int f=INV[v[p]];
  for(int j=0;j<m;j++)v[j]=MUL[f][v[j]];
  for(int r=0;r<bdim;r++){int c=basis[r][p];if(c){int g=NEG[c];for(int j=0;j<m;j++)basis[r][j]=ADD[basis[r][j]][MUL[g][v[j]]];}}
  memcpy(basis[bdim],v,sizeof(int)*m);piv[bdim]=p;bdim++;
}
bool colCheck(int upto,bool final){ // rows 0..upto placed
  int cc[7];
  for(int j=0;j<m;j++)for(int j2=j;j2<m;j2++){
    int s[7]={0};
    for(int i=0;i<=upto;i++){if(!K[i][j]||!K[i][j2])continue;corr(B(i,j),B(i,j2),cc);for(int d=0;d<7;d++)s[d]+=cc[d];}
    for(int d=0;d<7;d++){int tg=t+((j==j2&&d==0)?n:0); if(final? s[d]!=tg : s[d]>tg) return false;}
  }
  return true;
}
void output(){
  nsol++;
  fprintf(solf,"SOL");
  for(int i=0;i<m;i++){fprintf(solf," |");for(int j=0;j<m;j++){fprintf(solf," ");for(int c=0;c<7;c++)fprintf(solf,"%d",B(i,j)[c]);}}
  fprintf(solf,"\n");fflush(solf);
}
void rowLoop(int k);
void finishRow(int k,bool rotCheck);
// generic row: DFS over columns in order ord; each candidate has a precomputed vector
// comp = (self corr d=0..3, cross corr with rows 0..k-1, d=0..6); totals must equal targets exactly.
struct RowCtx{int k;bool firstCanon;vector<int> ord;vector<vector<int>> cand;int L;
  vector<vector<int16_t>> vec;   // per pos: cand.size()*L
  vector<vector<int16_t>> sufMax; // per pos: L (max over candidates, summed over pos..m-1)
  vector<int16_t> tot,tgt;
  int hpos; unordered_map<string,vector<int>> tail;};   // tail positions hpos..m-1 resolved by hash of their summed vector
long long TAILLIM=400000;
void prepCtx(RowCtx&C){
  int k=C.k; C.L=4+7*k; C.vec.assign(m,{}); C.sufMax.assign(m+1,vector<int16_t>(C.L,0));
  C.tot.assign(C.L,0); C.tgt.assign(C.L,(int16_t)t); C.tgt[0]=t+n;
  vector<vector<int16_t>> mx(m,vector<int16_t>(C.L,0));
  for(int pos=0;pos<m;pos++){int j=C.ord[pos];auto&V=C.vec[pos];V.resize(C.cand[pos].size()*C.L);
    for(size_t q=0;q<C.cand[pos].size();q++){const Blk&x=BL[K[k][j]][C.cand[pos][q]].x;int cc[7];
      int16_t*w=&V[q*C.L]; corr(x,x,cc); for(int d=0;d<4;d++)w[d]=cc[d];
      for(int i=0;i<k;i++){ if(K[i][j]) corr(B(i,j),x,cc); else memset(cc,0,sizeof cc); for(int d=0;d<7;d++)w[4+7*i+d]=cc[d];}
      for(int l=0;l<C.L;l++)mx[pos][l]=max(mx[pos][l],w[l]);}}
  for(int pos=m-1;pos>=0;pos--)for(int l=0;l<C.L;l++)C.sufMax[pos][l]=C.sufMax[pos+1][l]+mx[pos][l];
  // tail hash
  C.hpos=m; long long prod=1;
  while(C.hpos>1){ long long np=prod*(long long)C.cand[C.hpos-1].size(); if(np>TAILLIM)break; prod=np; C.hpos--; }
  C.tail.clear();
  if(C.hpos<m){
    int h=m-C.hpos; vector<int> q(h,0); vector<int16_t> sum(C.L);
    // DFS over tail with <= pruning
    function<void(int)> rec=[&](int a){
      if(a==h){ string key((char*)sum.data(),C.L*2); auto&v=C.tail[key]; v.insert(v.end(),q.begin(),q.end()); return; }
      int pos=C.hpos+a;
      for(size_t qq=0;qq<C.cand[pos].size();qq++){const int16_t*w=&C.vec[pos][qq*C.L];bool ok=true;
        for(int l=0;l<C.L;l++){if(sum[l]+w[l]>C.tgt[l]){ok=false;break;}} if(!ok)continue;
        for(int l=0;l<C.L;l++)sum[l]+=w[l]; q[a]=qq; rec(a+1); for(int l=0;l<C.L;l++)sum[l]-=w[l];}
    };
    for(int l=0;l<C.L;l++)sum[l]=0; rec(0);
  }
}
void genDFS(RowCtx&C,int pos){
  if(nsol>=maxsol)return;
  nodes++;
  int k=C.k;
  if(pos==m){ for(int l=0;l<C.L;l++)if(C.tot[l]!=C.tgt[l])return; if(collect0){row0.push_back(cur[0]);return;} finishRow(k,!C.firstCanon);return; }
  if(pos==C.hpos&&pos<m){
    vector<int16_t> res(C.L);for(int l=0;l<C.L;l++)res[l]=C.tgt[l]-C.tot[l];
    auto it=C.tail.find(string((char*)res.data(),C.L*2)); if(it==C.tail.end())return;
    int h=m-pos; const vector<int>&v=it->second;
    for(size_t a=0;a<v.size();a+=h){
      for(int b=0;b<h;b++)cur[k][C.ord[pos+b]]=C.cand[pos+b][v[a+b]];
      if(collect0){row0.push_back(cur[0]);continue;}
      finishRow(k,!C.firstCanon); if(nsol>=maxsol)return;
    }
    return;
  }
  int j=C.ord[pos]; const int L=C.L; const int16_t*nx=C.sufMax[pos+1].data();
  for(size_t q=0;q<C.cand[pos].size();q++){
    int bi=C.cand[pos][q];
    if(pos==0&&C.firstCanon&&!lexminRot(BL[K[k][j]][bi].x))continue;
    const int16_t*w=&C.vec[pos][q*L]; bool ok=true;
    for(int l=0;l<L;l++){int v=C.tot[l]+w[l];if(v>C.tgt[l]||v+nx[l]<C.tgt[l]){ok=false;break;}}
    if(!ok)continue;
    cur[k][j]=bi; for(int l=0;l<L;l++)C.tot[l]+=w[l];
    genDFS(C,pos+1);
    for(int l=0;l<L;l++)C.tot[l]-=w[l];
    if(nsol>=maxsol)return;
  }
}
void finishRow(int k,bool rotCheck){
  // row complete: rotation normal form (determined rows only), rank, partial column conditions
  if(k>0&&rotCheck){
    for(int r=1;r<7;r++){int cmp=0;for(int j=0;j<m&&!cmp;j++){const Blk&x=B(k,j);for(int c=0;c<7;c++){int a=x[(c+r)%7],b=x[c];if(a!=b){cmp=a<b?-1:1;break;}}}
      if(cmp<0)return;}
  }
  int v[32];for(int j=0;j<m;j++)v[j]=BL[K[k][j]][cur[k][j]].nu;
  int saveB[16][32],savePiv[16],saveD=bdim; memcpy(saveB,basis,sizeof basis); memcpy(savePiv,piv,sizeof piv);
  if(!reduceVec(v)){ if(bdim>=R) return; addBasis(v);}
  if(colCheck(k,k==m-1)){
    if(k==m-1) output(); else rowLoop(k+1);
  }
  memcpy(basis,saveB,sizeof basis);memcpy(piv,savePiv,sizeof piv);bdim=saveD;
}
void rowLoop(int k){
  vector<int> cols(m);iota(cols.begin(),cols.end(),0);
  if(bdim<R){
    RowCtx C;C.k=k;C.firstCanon=true;
    sort(cols.begin(),cols.end(),[&](int a,int b){return BL[K[k][a]].size()<BL[K[k][b]].size();});
    // first position must hold a block that is not rotation invariant-free... use a column with K not in {0,7}
    for(int q=0;q<m;q++)if(K[k][cols[q]]%7!=0){rotate(cols.begin(),cols.begin()+q,cols.begin()+q+1);break;}
    C.ord=cols;
    for(int j:cols){vector<int> v(BL[K[k][j]].size());iota(v.begin(),v.end(),0);C.cand.push_back(v);}
    prepCtx(C);genDFS(C,0);return;
  }
  // span determined: pick R pivot columns (greedy by block count) with invertible minor
  sort(cols.begin(),cols.end(),[&](int a,int b){return BL[K[k][a]].size()<BL[K[k][b]].size();});
  // basis matrix columns: choose columns increasing rank of the R x |J| submatrix
  vector<int> J; { int Mt[1][1]; int rk=0; // gaussian on column vectors
    vector<array<int,17>> colv;
    for(int j:cols){ if((int)J.size()==R)break; int v[16];for(int r=0;r<R;r++)v[r]=basis[r][j];
      // reduce v against colv (stored reduced with pivots)
      for(auto&cv:colv){int p=cv[16];int c=v[p];if(c){int f=MUL[NEG[c]][INV[cv[p]]];for(int r=0;r<R;r++)v[r]=ADD[v[r]][MUL[f][cv[r]]];}}
      int p=-1;for(int r=0;r<R;r++)if(v[r]){p=r;break;}
      if(p<0)continue; array<int,17> a{};for(int r=0;r<R;r++)a[r]=v[r];a[16]=p;colv.push_back(a);J.push_back(j);}
    (void)Mt;(void)rk;
  }
  if((int)J.size()<R){fprintf(stderr,"no pivot set?\n");return;}
  // A[r][q] = basis[r][J[q]]; need coefficients a (1xR) with a*A = nu_J. Invert A.
  int A[16][32];for(int r=0;r<R;r++){for(int q=0;q<R;q++)A[r][q]=basis[r][J[q]];for(int q=0;q<R;q++)A[r][R+q]=(r==q);}
  for(int c=0;c<R;c++){int p=c;while(!A[p][c])p++;if(p!=c)for(int q=0;q<2*R;q++)swap(A[p][q],A[c][q]);
    int f=INV[A[c][c]];for(int q=0;q<2*R;q++)A[c][q]=MUL[f][A[c][q]];
    for(int r=0;r<R;r++)if(r!=c&&A[r][c]){int g=NEG[A[r][c]];for(int q=0;q<2*R;q++)A[r][q]=ADD[A[r][q]][MUL[g][A[c][q]]];}}
  // Ainv[q][r] = A[r][R+q]... we need a = nuJ * A^{-1}: a_r = sum_q nuJ_q * Ainv[q][r], Ainv = right half
  int Ainv[16][16];for(int r=0;r<R;r++)for(int q=0;q<R;q++)Ainv[r][q]=A[r][R+q];
  // enumerate blocks on J
  vector<int> idx(R,0); vector<size_t> sz(R);for(int q=0;q<R;q++)sz[q]=BL[K[k][J[q]]].size();
  vector<int> rest;for(int j:cols)if(find(J.begin(),J.end(),j)==J.end())rest.push_back(j);
  while(true){
    if(nsol>=maxsol)return;
    int nuJ[16];for(int q=0;q<R;q++)nuJ[q]=BL[K[k][J[q]]][idx[q]].nu;
    int a[16];for(int r=0;r<R;r++){int s=0;for(int q=0;q<R;q++)s=ADD[s][MUL[nuJ[q]][Ainv[q][r]]];a[r]=s;}
    // targets
    bool ok=true; RowCtx C;C.k=k;C.firstCanon=false;
    for(int q=0;q<R;q++){C.ord.push_back(J[q]);C.cand.push_back({idx[q]});}
    vector<pair<size_t,int>> rs;
    for(int j:rest){int tg=0;for(int r=0;r<R;r++)tg=ADD[tg][MUL[a[r]][basis[r][j]]];
      const auto&L=BYNU[K[k][j]][tg]; if(L.empty()){ok=false;break;} rs.push_back({L.size(),j});}
    if(ok){sort(rs.begin(),rs.end());for(auto&p:rs){C.ord.push_back(p.second);int tg=0;for(int r=0;r<R;r++)tg=ADD[tg][MUL[a[r]][basis[r][p.second]]];C.cand.push_back(BYNU[K[k][p.second]][tg]);}
      prepCtx(C);genDFS(C,0);}
    int q=0;while(q<R){idx[q]++;if((size_t)idx[q]<sz[q])break;idx[q]=0;q++;} if(q==R)break;
  }
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 1;}
  FILE*f=fopen(argv[1],"r");if(fscanf(f,"%d %d %d %d",&m,&n,&t,&cap)!=4)return 1;K.assign(m,vector<int>(m));
  for(int i=0;i<m;i++){char buf[64];if(fscanf(f,"%s",buf)!=1)return 1;for(int j=0;j<m;j++)K[i][j]=buf[j]-'0';}fclose(f);
  R=atoi(argv[2]);int W=atoi(argv[3]),w=atoi(argv[4]);string donef=argv[5];solf=fopen(argv[6],"a");if(argc>7)maxsol=atoll(argv[7]);
  initF();
  int maxK=0;for(auto&r:K)for(int x:r)maxK=max(maxK,x);
  BL.assign(maxK+1,{});BYNU.assign(maxK+1,vector<vector<int>>(729));
  int NCODE=1;for(int i=0;i<7;i++)NCODE*=cap+1;
  for(int code=0;code<NCODE;code++){Blk x;int c2=code,s=0,xx=0;for(int c=0;c<7;c++){x[c]=c2%(cap+1);c2/=(cap+1);s+=x[c];xx+=x[c]*(x[c]-1);}
    if(s>maxK||xx>t-1)continue;BL[s].push_back({x,nuOf(x),xx});}
  for(int s=0;s<=maxK;s++)for(int i=0;i<(int)BL[s].size();i++)BYNU[s][BL[s][i].nu].push_back(i);
  cur.assign(m,vector<int>(m,0));
  // row 0 candidates: generic DFS with lexmin-rotation blocks, collect
  set<int> done;{FILE*df=fopen(donef.c_str(),"r");if(df){int a;while(fscanf(df,"%d",&a)==1)done.insert(a);fclose(df);}}
  { RowCtx C;C.k=0;C.firstCanon=false;C.ord.resize(m);iota(C.ord.begin(),C.ord.end(),0);
    for(int j=0;j<m;j++){vector<int> v;for(int bi=0;bi<(int)BL[K[0][j]].size();bi++)if(lexminRot(BL[K[0][j]][bi].x))v.push_back(bi);C.cand.push_back(v);}
    prepCtx(C);collect0=true;genDFS(C,0);collect0=false; }
  fprintf(stderr,"row0 candidates %zu\n",row0.size());
  // multiplier reduction (Aut C7 acts on all blocks; preserves Gram conditions and rank over F729)
  vector<char> keep(row0.size(),1);
  { auto code=[&](const Blk&x){int c=0;for(int i=6;i>=0;i--)c=c*(cap+1)+x[i];return c;};
    vector<unordered_map<int,int>> idxOf(BL.size());
    for(size_t s2=0;s2<BL.size();s2++)for(int i=0;i<(int)BL[s2].size();i++)idxOf[s2][code(BL[s2][i].x)]=i;
    map<vector<int>,int> pos; for(size_t r=0;r<row0.size();r++)pos[row0[r]]=r;
    for(size_t r=0;r<row0.size();r++){
      for(int u=2;u<7&&keep[r];u++){ vector<int> img(m);
        for(int j=0;j<m;j++){const Blk&x=BL[K[0][j]][row0[r][j]].x; Blk y; for(int c=0;c<7;c++)y[(u*c)%7]=x[c];
          Blk best=y; for(int rr=1;rr<7;rr++){Blk z;for(int c=0;c<7;c++)z[c]=y[(c+rr)%7]; if(z<best)best=z;}
          img[j]=idxOf[K[0][j]].at(code(best));}
        auto it=pos.find(img); if(it==pos.end()){fprintf(stderr,"multiplier image missing!\n");exit(2);}
        if(it->second<(int)r)keep[r]=0; } }
    size_t nk=0;for(char c:keep)nk+=c; fprintf(stderr,"after multipliers %zu\n",nk); }
  auto T0=chrono::steady_clock::now();
  for(size_t r0=0;r0<row0.size();r0++){
    if((int)(r0%W)!=w||done.count((int)r0)||!keep[r0])continue;
    for(int j=0;j<m;j++)cur[0][j]=row0[r0][j];
    bdim=0;long long before=nsol;nodes=0;
    finishRow(0,false);
    double el=chrono::duration<double>(chrono::steady_clock::now()-T0).count();
    FILE*df=fopen(donef.c_str(),"a");fprintf(df,"%zu\n",r0);fclose(df);
    fprintf(stderr,"r0 %zu sols %lld nodes %lld t %.1f\n",r0,nsol-before,nodes,el);
    if(nsol>=maxsol)break;
  }
  fprintf(stderr,"END nsol %lld\n",nsol);
  printf("END nsol %lld\n",nsol);
}
