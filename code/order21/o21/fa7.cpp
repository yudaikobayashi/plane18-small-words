// Enumerate fixed-row blocks for 7:3, flag f=7 (o21.md H3). C++ version of fa7.py.
// Rows 1..6 block vectors over 14 blocks, a0=(2,1,1,0..). Type A: one 2 four 1, dot a0 = 2.
// Type B: five 1, dot a0 = 1 (and a 3 on a private fixed column; labels irrelevant).
// Pairwise dot 2. Per block: sum a^2 <= 7, sum a <= 7 (over rows 0..6).
// Canonical form: min over row permutations and swap of blocks 1<->2 of (types, sorted columns).
#include <bits/stdc++.h>
using namespace std;
const int NB = 14;
typedef array<int8_t, NB> V;
vector<V> cand; vector<int> ctyp; vector<int> ckey;
V a0;
int dot(const V&a, const V&b){int s=0;for(int i=0;i<NB;i++)s+=a[i]*b[i];return s;}
set<vector<int>> seen; long long leaves=0;
vector<int> rows;
vector<int> canon(){
    int n=rows.size(); vector<int> p(n); iota(p.begin(),p.end(),0);
    vector<int> best;
    do{
        for(int sw=0;sw<2;sw++){
            // row keys under swap; only permutations giving nondecreasing keys are considered
            int prev=-1; bool ok=true; vector<int> key;
            for(int k=0;k<n;k++){ const V&v=cand[rows[p[k]]]; int kk=ctyp[rows[p[k]]]*1000+v[0]*100+(sw?v[2]*10+v[1]:v[1]*10+v[2]);
                if(kk<prev){ok=false;break;} prev=kk; key.push_back(kk);} if(!ok) continue;
            vector<unsigned long long> cols(NB);
            for(int b=0;b<NB;b++){ int bb=b; if(sw&&b==1)bb=2; else if(sw&&b==2)bb=1;
                unsigned long long c=a0[bb]; for(int k=0;k<n;k++) c=c*4+cand[rows[p[k]]][bb]; cols[b]=c; }
            sort(cols.begin()+1,cols.begin()+3); sort(cols.begin()+3,cols.end());
            for(auto c:cols){ key.push_back((int)(c>>16)); key.push_back((int)(c&65535)); }
            if(best.empty()||key<best) best=key;
        }
    }while(next_permutation(p.begin(),p.end()));
    return best;
}
bool okblocks(){
    for(int b=0;b<NB;b++){int s=a0[b],q=a0[b]*a0[b];for(int r:rows){s+=cand[r][b];q+=cand[r][b]*cand[r][b];} if(s>7||q>7)return false;}
    return true;
}
void rec(int used,int lastkey){
    if(rows.size()==6){ leaves++; seen.insert(canon()); if((leaves&((1<<20)-1))==0) fprintf(stderr,"leaves %lld classes %zu\n",leaves,seen.size()); return; }
    for(int c=0;c<(int)cand.size();c++){
        if(ckey[c]<lastkey) continue;
        const V&v=cand[c];
        bool ok=true; for(int r:rows) if(dot(v,cand[r])!=2){ok=false;break;} if(!ok)continue;
        vector<int> nb; for(int b=3;b<NB;b++) if(v[b]&&b>=used) nb.push_back(b);
        bool cons=true; for(size_t k=0;k<nb.size();k++) if(nb[k]!=used+(int)k) cons=false; if(!cons)continue;
        int nu = nb.empty()?used:nb.back()+1;
        rows.push_back(c); if(okblocks()) rec(nu,ckey[c]); rows.pop_back();
    }
}
int main(){
    a0.fill(0); a0[0]=2;a0[1]=1;a0[2]=1;
    // type A
    for(int t=0;t<NB;t++){ vector<int> rest; for(int b=0;b<NB;b++) if(b!=t) rest.push_back(b);
        int m=rest.size();
        for(int mask=0;mask<(1<<m);mask++){ if(__builtin_popcount(mask)!=4)continue; V v; v.fill(0); v[t]=2;
            for(int k=0;k<m;k++) if(mask>>k&1) v[rest[k]]=1;
            if(dot(v,a0)==2){cand.push_back(v);ctyp.push_back(0);} } }
    for(int mask=0;mask<(1<<NB);mask++){ if(__builtin_popcount(mask)!=5)continue; V v; v.fill(0);
        for(int k=0;k<NB;k++) if(mask>>k&1) v[k]=1;
        if(dot(v,a0)==1){cand.push_back(v);ctyp.push_back(1);} }
    for(size_t c=0;c<cand.size();c++) ckey.push_back(ctyp[c]*1000+cand[c][0]*100+cand[c][1]*10+cand[c][2]);
    fprintf(stderr,"candidates %zu\n",cand.size());
    rec(3,-1);
    fprintf(stderr,"leaves %lld classes %zu\n",leaves,seen.size());
    for(auto&k:seen){ for(int x:k) printf("%d ",x); printf("\n"); }
}


