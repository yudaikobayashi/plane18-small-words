// Implementation D (agents/o49r3), written independently of o49c.cpp. Same problem:
// M (m x m over Z[C7]), x_ij in [0,cap]^7, sum = K_ij, row/column Gram t + n*[same, d=0], rank_{F729} nu(M) <= R.
// Differences from C: F729 by log/exp tables of a primitive element; normal form by lexMAX
// (row 0: every block lexmax under rotation; row r >= 1: the whole row lexmax under global rotation);
// candidate rows by a split enumeration (left/right halves of the columns, right half sorted, binary search);
// static row order with forward checking using int8[7] correlation tables; rank by fresh Gaussian elimination
// of all chosen rows; column partial sums checked over all column pairs after every chosen row.
// usage: o49d infile R W w donefile solfile [maxsol]
#include <bits/stdc++.h>
using namespace std;
int m, n, t, cap, R;
vector<vector<int>> K;
// ---- F729 ----
int EXP_[1456], LOG_[729]; int PADD[729][729];
array<int,6> unp(int v){array<int,6> e;for(int i=0;i<6;i++){e[i]=v%3;v/=3;}return e;}
int pk(const array<int,6>&e){int v=0;for(int i=5;i>=0;i--)v=3*v+e[i];return v;}
array<int,6> pmul(const array<int,6>&a,const array<int,6>&b){
  int p[12]={0};for(int i=0;i<6;i++)for(int j=0;j<6;j++)p[i+j]+=a[i]*b[j];
  for(int d=11;d>=6;d--){int c=p[d]%3;p[d]=0;if(c)for(int i=0;i<6;i++)p[d-6+i]-=c;}  // z^6 = -(1+z+..+z^5)
  array<int,6> r;for(int i=0;i<6;i++)r[i]=((p[i]%3)+3)%3;return r;}
void fieldInit(){
  for(int g=3;g<729;g++){array<int,6> ge=unp(g),x=unp(1);int k=0;do{x=pmul(x,ge);k++;}while(pk(x)!=1&&k<800);
    if(k==728){array<int,6> y=unp(1);for(int i=0;i<728;i++){EXP_[i]=EXP_[i+728]=pk(y);LOG_[pk(y)]=i;y=pmul(y,ge);}break;}}
  for(int a=0;a<729;a++)for(int b=0;b<729;b++){auto x=unp(a),y=unp(b);for(int i=0;i<6;i++)x[i]=(x[i]+y[i])%3;PADD[a][b]=pk(x);}
}
inline int fm(int a,int b){return (a&&b)?EXP_[LOG_[a]+LOG_[b]]:0;}
inline int fi(int a){return EXP_[(728-LOG_[a])%728];}
inline int fneg(int a){return fm(a,EXP_[364]);}
int rankF(vector<vector<int>> A){int r=0;int rows=A.size();
  for(int c=0;c<m&&r<rows;c++){int p=-1;for(int i=r;i<rows;i++)if(A[i][c]){p=i;break;}if(p<0)continue;swap(A[p],A[r]);
    int iv=fi(A[r][c]);for(int j=0;j<m;j++)A[r][j]=fm(A[r][j],iv);
    for(int i=0;i<rows;i++)if(i!=r&&A[i][c]){int f=fneg(A[i][c]);for(int j=0;j<m;j++)A[i][j]=PADD[A[i][j]][fm(f,A[r][j])];}r++;}
  return r;}
// ---- blocks ----
typedef array<int,7> V7;
struct Bk{V7 x;int nu;int ac[7];};
vector<vector<Bk>> BS;
int cr(const V7&a,const V7&b,int d){int s=0;for(int c=0;c<7;c++)s+=a[c]*b[(c+d)%7];return s;}
V7 rt(const V7&x,int r){V7 y;for(int c=0;c<7;c++)y[c]=x[(c+r)%7];return y;}
bool isMax(const V7&x){for(int r=1;r<7;r++)if(rt(x,r)>x)return false;return true;}
int nuB(const V7&x){array<int,6> e;for(int i=0;i<6;i++)e[i]=(((x[i]-x[6])%3)+3)%3;return pk(e);}
// tables: CT[s1][s2][b1][b2] = corr vector (int8[7])
vector<vector<vector<array<int8_t,7>>>> CT;
const array<int8_t,7>& ctab(int s1,int b1,int s2,int b2){return CT[s1*8+s2][b1][b2];}
// ---- state ----
vector<vector<int>> Xr;   // chosen block indices
long long nsol=0,maxsol=1;FILE*solf;
void emit(){nsol++;fprintf(solf,"SOL");for(int i=0;i<m;i++){fprintf(solf," |");for(int j=0;j<m;j++){fprintf(solf," ");for(int c=0;c<7;c++)fprintf(solf,"%d",BS[K[i][j]][Xr[i][j]].x[c]);}}fprintf(solf,"\n");fflush(solf);}
// rows for row r: self Gram (all d) and cross Gram with row 0 (all d) exact; row r>=1 normalized: whole row lexmax
// Enumerated by halves. key = 7 self + 7 cross values.
typedef array<int8_t,14> Key;
vector<vector<int>> rowsFor(int r,bool isRow0){
  vector<vector<int>> out;
  vector<vector<int>> opts(m);int firstNZ=-1;for(int j=0;j<m;j++)if(K[r][j]){firstNZ=j;break;}
  for(int j=0;j<m;j++)for(int b=0;b<(int)BS[K[r][j]].size();b++){
    if(isRow0&&K[r][j]&&!isMax(BS[K[r][j]][b].x))continue;if(!isRow0&&j==firstNZ&&!isMax(BS[K[r][j]][b].x))continue;opts[j].push_back(b);}
  auto contrib=[&](int j,int b,Key&k){const Bk&B=BS[K[r][j]][b];for(int d=0;d<7;d++)k[d]+=B.ac[d];
    if(!isRow0&&K[0][j]){const auto&c=ctab(K[0][j],Xr[0][j],K[r][j],b);for(int d=0;d<7;d++)k[7+d]+=c[d];}};
  Key tg;for(int d=0;d<7;d++){tg[d]=t+(d==0?n:0);tg[7+d]=isRow0?0:t;}
  // column order P: by number of options; split at h minimizing max(left product, right product)
  vector<int> P(m);iota(P.begin(),P.end(),0);stable_sort(P.begin(),P.end(),[&](int a,int b){return opts[a].size()<opts[b].size();});
  int h=1;{double best=1e300;for(int hh=1;hh<m;hh++){double pl=1,pr=1;for(int q=0;q<hh;q++)pl*=opts[P[q]].size();for(int q=hh;q<m;q++)pr*=opts[P[q]].size();if(max(pl,pr)<best){best=max(pl,pr);h=hh;}}}
  if(m==1)h=1;
  typedef array<uint16_t,16> Ix; vector<pair<Key,Ix>> right;
  {Ix cur{};Key k{};function<void(int)> go=[&](int p){
      if(h+p==m){right.push_back({k,cur});return;}
      int j=P[h+p];
      for(int b:opts[j]){Key k2=k;contrib(j,b,k2);bool ok=true;for(int i=0;i<14;i++)if(k2[i]>tg[i])ok=false;if(!ok)continue;
        Key sv=k;k=k2;cur[p]=b;go(p+1);k=sv;}};if(h<m)go(0);else right.push_back({Key{},Ix{}});}
  sort(right.begin(),right.end());
  {vector<int> cur(h);Key k{};function<void(int)> go=[&](int p){
      if(p==h){Key need;for(int i=0;i<14;i++)need[i]=tg[i]-k[i];
        auto lo=lower_bound(right.begin(),right.end(),make_pair(need,Ix{}));
        for(auto it=lo;it!=right.end()&&it->first==need;++it){vector<int> row(m);for(int q=0;q<h;q++)row[P[q]]=cur[q];for(int q=h;q<m;q++)row[P[q]]=it->second[q-h];
          if(!isRow0){ // whole-row lexmax under global rotation
            vector<int> flat;for(int j=0;j<m;j++)for(int c=0;c<7;c++)flat.push_back(BS[K[r][j]][row[j]].x[c]);
            bool mx=true;for(int s=1;s<7&&mx;s++){vector<int> f2;for(int j=0;j<m;j++)for(int c=0;c<7;c++)f2.push_back(BS[K[r][j]][row[j]].x[(c+s)%7]);if(f2>flat)mx=false;}
            if(!mx)continue;}
          out.push_back(row);}
        return;}
      for(int b:opts[P[p]]){Key k2=k;contrib(P[p],b,k2);bool ok=true;for(int i=0;i<14;i++)if(k2[i]>tg[i])ok=false;if(!ok)continue;
        Key sv=k;k=k2;cur[p]=b;go(p+1);k=sv;}};go(0);}
  return out;
}
vector<int> ord;                 // rows 1..m-1 in search order
vector<vector<vector<int>>> CAND; // CAND[r] = candidate rows
int colsum[16][16][7];
bool colOK(bool exact){for(int j=0;j<m;j++)for(int j2=j;j2<m;j2++)for(int d=0;d<7;d++){int tg=t+((j==j2&&d==0)?n:0);if(exact?colsum[j][j2][d]!=tg:colsum[j][j2][d]>tg)return false;}return true;}
void colUpd(int i,int sg){for(int j=0;j<m;j++)for(int j2=j;j2<m;j2++){if(!K[i][j]||!K[i][j2])continue;const auto&c=ctab(K[i][j],Xr[i][j],K[i][j2],Xr[i][j2]);for(int d=0;d<7;d++)colsum[j][j2][d]+=sg*c[d];}}
vector<vector<vector<uint64_t>>> CP; uint64_t TG9;
bool cross(int r1,const vector<int>&a,int r2,const vector<int>&b){
  uint64_t s=0;for(int j=0;j<m;j++){if(!K[r1][j]||!K[r2][j])continue;s+=CP[K[r1][j]*8+K[r2][j]][a[j]][b[j]];}return s==TG9;}
bool crossSlow(int r1,const vector<int>&a,int r2,const vector<int>&b){
  int s[7]={0};for(int j=0;j<m;j++){if(!K[r1][j]||!K[r2][j])continue;const auto&c=ctab(K[r1][j],a[j],K[r2][j],b[j]);for(int d=0;d<7;d++)s[d]+=c[d];}
  for(int d=0;d<7;d++)if(s[d]!=t)return false;return true;}
vector<vector<int>> nuRows;
void search(int lev,vector<vector<int>>&live){ // live[q] = indices into CAND[ord[q]] for q >= lev
  int r=ord[lev];
  for(int ci:live[lev]){
    Xr[r]=CAND[r][ci];
    vector<int> nv(m);for(int j=0;j<m;j++)nv[j]=BS[K[r][j]][Xr[r][j]].nu;
    nuRows.push_back(nv);
    if(rankF(nuRows)<=R){
      colUpd(r,1);
      if(colOK(lev==(int)ord.size()-1)){
        if(lev==(int)ord.size()-1)emit();
        else{
          vector<vector<int>> nl(live.size());bool dead=false;
          for(size_t q=lev+1;q<ord.size()&&!dead;q++){for(int c2:live[q])if(cross(r,Xr[r],ord[q],CAND[ord[q]][c2]))nl[q].push_back(c2);if(nl[q].empty())dead=true;}
          if(!dead)search(lev+1,nl);
        }
      }
      colUpd(r,-1);
    }
    nuRows.pop_back();
    if(nsol>=maxsol)return;
  }
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 1;}
  {ifstream in(argv[1]);in>>m>>n>>t>>cap;K.assign(m,vector<int>(m));for(int i=0;i<m;i++){string s;in>>s;for(int j=0;j<m;j++)K[i][j]=s[j]-'0';}}
  R=atoi(argv[2]);int W=atoi(argv[3]),w=atoi(argv[4]);string donef=argv[5];solf=fopen(argv[6],"a");if(argc>7)maxsol=atoll(argv[7]);
  fieldInit();
  int mk=0;for(auto&r:K)for(int v:r)mk=max(mk,v);
  BS.assign(8,{});
  {V7 x{};function<void(int,int,int)> g=[&](int c,int s,int xx){if(s>mk||xx>t-1)return;if(c==7){Bk b;b.x=x;b.nu=nuB(x);for(int d=0;d<7;d++)b.ac[d]=cr(x,x,d);BS[s].push_back(b);return;}
    for(int v=0;v<=cap;v++){x[c]=v;g(c+1,s+v,xx+v*(v-1));}};g(0,0,0);}
  CT.assign(64,{});
  for(int s1=0;s1<=mk;s1++)for(int s2=0;s2<=mk;s2++){auto&T=CT[s1*8+s2];T.assign(BS[s1].size(),vector<array<int8_t,7>>(BS[s2].size()));
    for(size_t a=0;a<BS[s1].size();a++)for(size_t b=0;b<BS[s2].size();b++)for(int d=0;d<7;d++)T[a][b][d]=cr(BS[s1][a].x,BS[s2][b].x,d);}
  // packed copy of CT: 9-bit lanes (sums over a row pair never exceed 7t+... < 512)
  CP.assign(64,{});TG9=0;for(int d=0;d<7;d++)TG9|=(uint64_t)t<<(9*d);
  for(int q=0;q<64;q++){CP[q].assign(CT[q].size(),{});for(size_t a=0;a<CT[q].size();a++){CP[q][a].resize(CT[q][a].size());for(size_t b=0;b<CT[q][a].size();b++){uint64_t v=0;for(int d=0;d<7;d++)v|=(uint64_t)CT[q][a][b][d]<<(9*d);CP[q][a][b]=v;}}}
  Xr.assign(m,vector<int>(m,0));
  vector<vector<int>> R0=rowsFor(0,true);
  sort(R0.begin(),R0.end());
  // multipliers: keep r iff no image (u = 2..6, blockwise lexmax) has a smaller index
  vector<char> keep(R0.size(),1);
  {map<vector<V7>,int> id;for(size_t r=0;r<R0.size();r++){vector<V7> k;for(int j=0;j<m;j++)k.push_back(BS[K[0][j]][R0[r][j]].x);id[k]=r;}
   for(size_t r=0;r<R0.size();r++)for(int u=2;u<=6;u++){vector<V7> k;
     for(int j=0;j<m;j++){V7 x=BS[K[0][j]][R0[r][j]].x,y;for(int c=0;c<7;c++)y[(c*u)%7]=x[c];if(K[0][j]){V7 b=y;for(int s=1;s<7;s++)b=max(b,rt(y,s));y=b;}k.push_back(y);}
     auto it=id.find(k);if(it==id.end()){fprintf(stderr,"mult image missing\n");return 5;}if(it->second<(int)r){keep[r]=0;break;}}}
  size_t nk=0;for(char c:keep)nk+=c;fprintf(stderr,"row0 %zu kept %zu\n",R0.size(),nk);
  set<int> done;{ifstream df(donef);int a;while(df>>a)done.insert(a);}
  auto T0=chrono::steady_clock::now();
  for(size_t r0=0;r0<R0.size();r0++){
    if(!keep[r0]||(int)(r0%W)!=w||done.count(r0))continue;
    long long b=nsol;Xr[0]=R0[r0];
    memset(colsum,0,sizeof colsum);colUpd(0,1);
    nuRows.clear();{vector<int> nv(m);for(int j=0;j<m;j++)nv[j]=BS[K[0][j]][Xr[0][j]].nu;nuRows.push_back(nv);}
    CAND.assign(m,{});ord.clear();bool dead=!colOK(false);long long tot=0;
    auto tg0=chrono::steady_clock::now();
    for(int r=1;r<m&&!dead;r++){CAND[r]=rowsFor(r,false);tot+=CAND[r].size();if(CAND[r].empty())dead=true;ord.push_back(r);}
    double tgen=chrono::duration<double>(chrono::steady_clock::now()-tg0).count();
    if(!dead&&m>1){
      sort(ord.begin(),ord.end(),[&](int a,int c){return CAND[a].size()<CAND[c].size();});
      vector<vector<int>> live(ord.size());for(size_t q=0;q<ord.size();q++){live[q].resize(CAND[ord[q]].size());iota(live[q].begin(),live[q].end(),0);}
      search(0,live);
    } else if(!dead&&m==1){if(colOK(true))emit();}
    {ofstream df(donef,ios::app);df<<r0<<"\n";}
    fprintf(stderr,"r0 %zu sols %lld lists %lld gen %.2f t %.1f\n",r0,nsol-b,tot,tgen,chrono::duration<double>(chrono::steady_clock::now()-T0).count());
    if(nsol>=maxsol)break;
  }
  printf("END nsol %lld\n",nsol);fprintf(stderr,"END nsol %lld\n",nsol);
}



