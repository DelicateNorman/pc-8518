// Exhaustive short-edge branching and integer coefficient bounds.
// Build using g++ -std=c++17 -O3 -ftrapv, keeping assertions enabled.
#include <iostream>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstdlib>
#include <cassert>
#include <utility>
#ifndef __SIZEOF_INT128__
#error signed 128-bit integer required
#endif
#ifdef NDEBUG
#error assertions must be enabled
#endif
using namespace std;
using ll=long long;
using W=__int128;
constexpr int M=18, D=12;
constexpr ll unit=1LL<<60;
int m,n,k;
ll wgt[M*2+D+1],visits,leaves[3],misses;
struct term {
    int mask,lo,hi;
    ll c[M+1];
};
vector<int> space;
// Build the binary cycle space and close under unions of supports.
vector<term> base(int n,const vector<pair<int,int>>& e){
    vector<int> comp(n),path(n);
    iota(comp.begin(),comp.end(),0);
    space={0};
    for(int i=0;i<m;i++){
        auto [a,b]=e[i];
        int x=path[a]^path[b]^(1<<i);
        if(comp[a]==comp[b]){
            int r=space.size();
            for(int t=0;t<r;t++)space.push_back(space[t]^x);
        }else{
            int old=comp[a];
            for(int p=0;p<n;p++)if(comp[p]==old){
                path[p]^=x;
                comp[p]=comp[b];
            }
        }
    }
    assert(space.size()==1U<<k);
    vector<int> supports={0};
    vector<bool> seen(1<<m);seen[0]=true;
    for(size_t j=0;j<supports.size();j++)
        for(int v:space){
            int u=supports[j]|v;
            if(!seen[u]){seen[u]=true;supports.push_back(u);}
        }
    sort(supports.begin(),supports.end());
    // In increasing mask order subtract the smaller exact supports.
    vector<term> data;
    for(int a:supports){
        int nwords=0;
        for(int v:space)if(!(v&~a))nwords++;
        int r=__builtin_ctz(nwords);
        assert(nwords==1<<r);
        int l=__builtin_popcount(a);
        term t{a,l-r,l,{}};
        t.c[l]=1;
        for(int j=1;j<=r;j++)t.c[l-j]=-t.c[l-j+1]*(r-j+1)/j;
        for(const term& u:data)if(!(u.mask&~a)){
            int shift=l-__builtin_popcount(u.mask);
            for(int j=u.lo;j<=u.hi;j++)t.c[j+shift]-=u.c[j];
        }
        data.push_back(t);
    }
    return data;
}
// Certify |I F - 1| < 1 using the truncated reciprocal I.
bool test(const vector<term>& f,int longmask,int deg){
    assert(f[0].mask==0 && f[0].c[0]==1);
    ll inv[D+1]={1};
    for(int i=1;i<=deg;i++){
        W v=0;
        for(int j=1;j<=min(i,f[0].hi);j++)v-=W(inv[i-j])*f[0].c[j];
        if(v>unit || v< -unit)return false;
        inv[i]=v;
    }
    W left=unit;
    for(auto &t:f){
        int shift=__builtin_popcount(t.mask&longmask);
        if(!deg){
            for(int v=max(t.lo,int(t.mask==0));v<=t.hi;v++)
                left-=W(abs(t.c[v]))*wgt[v+shift];
        }else{
            for(int v=t.mask?t.lo:deg+1;v<=t.hi+deg;v++){
                W h=0;
                for(int i=max(t.lo,v-deg);i<=min(t.hi,v);i++)h+=W(t.c[i])*inv[v-i];
                if(h>unit || h< -unit)return false;
                left-=(h<0?-h:h)*wgt[v+shift];
                if(left<=0)return false;
            }
        }
        if(left<=0)return false;
    }
    return true;
}
// Substitute y_x = 1 and merge equal remaining masks.
vector<term> specialize(const vector<term>& f,int x){
    vector<term> g;
    for(auto t:f){
        if(!(t.mask&x))g.push_back(t);
        else{
            t.mask^=x;
            auto p=lower_bound(g.begin(),g.end(),t,[](auto &a,auto& b){return a.mask<b.mask;});
            if(p!=g.end()&&p->mask==t.mask){
                p->lo=min(p->lo,t.lo);
                p->hi=max(p->hi,t.hi);
                for(int j=t.lo;j<=t.hi;j++)p->c[j]+=t.c[j];
            } else g.insert(p,t);
        }
    }
    return g;
}
// A branch fixes one edge as direct or moves it into the long set.
void check(const vector<term>& f,int active,int longmask,int id){
    visits++;
    if(test(f,longmask,0)){leaves[0]++;return;}
    if(f[0].hi>0){
        int j=1;
        for(int d:{5,D}){
            if(test(f,longmask,d)){leaves[j]++;return;}
            j++;
        }
    }
    if(!active){
        cout<<"failed "<<k<<" "<<id<<" "<<longmask<<"\n";
        misses++;
        return;
    }
    int best=-1;
    W score[M]={};
    for(auto &t:f){
        int shift=__builtin_popcount(t.mask&longmask);
        W sum=0;
        for(int j=t.lo;j<=t.hi;j++)sum+=W(abs(t.c[j]))*wgt[j+shift];
        for(int r=t.mask&active;r;r&=r-1)score[__builtin_ctz(r)]+=sum;
    }
    for(int i=0;i<m;i++)if((active>>i&1) && (best<0||score[i]>score[best]))best=i;
    int x=1<<best;
    check(specialize(f,x),active^x,longmask,id);
    check(f,active^x,longmask|x,id);
}
#ifndef AUDIT
int main(int argc,char** argv){
    assert(argc==2);
    k=atoi(argv[1]);
    assert(3<=k&&k<=7);
    const int p[]={0,0,0,3,3,3,13,5},q[]={0,0,0,7,7,8,40,17};
    const int counts[]={0,0,0,4,17,118,1198,17133};
    wgt[0]=unit;
    for(int j=1;j<=M*2+D;j++)
        wgt[j]=(W(wgt[j-1])*p[k]+q[k]-1)/q[k];
    int twos=0;
    for(int id=1;id<=counts[k];id++){
        if(!(cin>>n)||n<2||n>2*k-2)return 1;
        m=n+k-1;
        vector<pair<int,int>> edges(m);
        for(auto &[u,v]:edges)
            if(!(cin>>u>>v)||u<0||u>=v||v>=n)return 1;
        if(n==2){twos++;continue;}
        auto f=base(n,edges);
        int para=0;
        for(int t=0;t<m;t++)
            if(count(edges.begin(),edges.end(),edges[t])>1)para|=1<<t;
        check(f,((1<<m)-1)^para,para,id);
    }
    cin>>ws;
    if(!cin.eof()||twos!=1||misses!=0)return 1;
    cout<<"k "<<k<<" kernels "<<counts[k]<<" nodes "<<visits<<" leaves";
    for(ll u:leaves)cout<<" "<<u;
    cout<<"\n";
}
#endif
