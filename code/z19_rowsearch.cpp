// Orderly row search for the Z_p hyperoval orbit matrix B (p=n+1), n even.
// B: v=n-1 square; row0 = 2^h 0^(h-1) (h=n/2 secant columns first); other rows: nonneg ints,
// sum n, sumsq 2n, sec-sum h; pairwise inner product n. Rows 1.. strictly lex decreasing,
// columns lex nonincreasing within the sec block and within the pass block (doubly lexical form).
#include <bits/stdc++.h>
#include <windows.h>
using namespace std;
int n,h,v,amax; 
typedef array<int8_t,24> Row;
vector<Row> V;
long long nodes=0, sols=0, maxsols=1;
vector<Row> chosen; // chosen X rows
int colsum[24], colsq[24], colip[24][24];
bool tiev[24]; // tiev[j]: columns j and j+1 (same block) equal so far
time_t t0;
void gen(Row &r,int pos,int s,int q,int secs){
  if(pos==v){ if(s==n&&q==2*n&&secs==h) V.push_back(r); return; }
  for(int a=min(amax,n-s);a>=0;a--){
    if(q+a*a>2*n) continue;
    if(pos<h && secs+a>h) continue;
    if(pos==h-1 && secs+a!=h) continue;
    r[pos]=a; gen(r,pos+1,s+a,q+a*a,secs+(pos<h?a:0));
  }
}
inline int ip(const Row&a,const Row&b){int s=0;for(int j=0;j<v;j++)s+=a[j]*b[j];return s;}
inline bool okcols(const Row&c){ // permanent feasibility wrt current partial column data
  for(int j=0;j<v;j++){ if(colsum[j]+c[j]>n) return false; if(colsq[j]+c[j]*c[j]>2*n) return false; }
  return true;
}
int depthmax;
vector<int> leafcount;
void printsol(){
  sols++;
  printf("SOLUTION %lld\n",sols);
  for(int j=0;j<v;j++) printf("%d",j<h?2:0); printf("\n");
  for(auto&r:chosen){for(int j=0;j<v;j++)printf("%d",r[j]);printf("\n");}
  fflush(stdout);
}
bool feasible_cols(int m){ // m rows remain
  for(int j=0;j<v;j++){
    int s=n-colsum[j], q=2*n-colsq[j];
    if(s<0||q<s) return false;
    if(s>m*amax) return false;
    // min squares for s spread over m entries
    if(m>0){ int b=s/m, r=s%m; int mq=(m-r)*b*b + r*(b+1)*(b+1); if(mq>q) return false; }
    else if(s||q) return false;
  }
  for(int j=0;j<v;j++)for(int k=j+1;k<v;k++) if(colip[j][k]>n) return false;
  return true;
}
void dfs(vector<int>&cand,int d){ // d = number of X rows chosen
  nodes++;
  if((nodes&0xFFFFF)==0){fprintf(stderr,"nodes %lld depth %d t=%lds\n",nodes,d,(long)(time(0)-t0));}
  int m=v-1-d; // rows remaining
  if(m==0){ printsol(); return; }
  if((int)cand.size()<m) return;
  for(size_t ii=0; ii+m<=cand.size(); ii++){
    const Row&c=V[cand[ii]];
    // tiev check
    bool ok=true;
    for(int j=0;j+1<v;j++) if(tiev[j] && c[j]<c[j+1]){ok=false;break;}
    if(!ok) continue;
    if(!okcols(c)) continue;
    // pair ip check
    for(int j=0;j<v&&ok;j++) if(c[j]) for(int k=j+1;k<v;k++) if(colip[j][k]+c[j]*c[k]>n){ok=false;break;}
    if(!ok) continue;
    // apply
    bool savetie[24]; memcpy(savetie,tiev,sizeof tiev);
    for(int j=0;j<v;j++){colsum[j]+=c[j];colsq[j]+=c[j]*c[j];}
    for(int j=0;j<v;j++) if(c[j]) for(int k=j+1;k<v;k++) colip[j][k]+=c[j]*c[k];
    for(int j=0;j+1<v;j++) if(tiev[j] && c[j]!=c[j+1]) tiev[j]=false;
    chosen.push_back(c);
    if(feasible_cols(m-1)){
      vector<int> nc; nc.reserve(cand.size()-ii);
      for(size_t k=ii+1;k<cand.size();k++){const Row&e=V[cand[k]]; if(ip(e,c)==n && okcols(e)) nc.push_back(cand[k]);}
      if((int)nc.size()>=m-1) dfs(nc,d+1);
    }
    chosen.pop_back();
    memcpy(tiev,savetie,sizeof tiev);
    for(int j=0;j<v;j++){colsum[j]-=c[j];colsq[j]-=c[j]*c[j];}
    for(int j=0;j<v;j++) if(c[j]) for(int k=j+1;k<v;k++) colip[j][k]-=c[j]*c[k];
    if(sols>=maxsols) return;
    if(d==0){fprintf(stderr,"row1 idx %zu done, nodes %lld t=%lds\n",ii,nodes,(long)(time(0)-t0));}
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]); maxsols=argc>2?atoll(argv[2]):1; h=n/2; v=n-1;
  amax=0; while((amax+1)*amax<=n) amax++;
  SetPriorityClass(GetCurrentProcess(),IDLE_PRIORITY_CLASS); t0=time(0);
  Row r{}; gen(r,0,0,0,0);
  fprintf(stderr,"n=%d |V|=%zu amax=%d\n",n,V.size(),amax);
  // V generated in lex decreasing order already
  for(int j=0;j<v;j++){colsum[j]=j<h?2:0;colsq[j]=j<h?4:0;}
  for(int j=0;j<v;j++)for(int k=j+1;k<v;k++)colip[j][k]=(j<h&&k<h)?4:0;
  for(int j=0;j+1<v;j++) tiev[j]=(j+1!=h);
  vector<int> cand(V.size()); iota(cand.begin(),cand.end(),0);
  dfs(cand,0);
  fprintf(stderr,"done nodes=%lld sols=%lld t=%lds\n",nodes,sols,(long)(time(0)-t0));
  printf("done nodes=%lld sols=%lld\n",nodes,sols);
}
