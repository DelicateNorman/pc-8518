// Cross-check the cycle-space computation by full subset enumeration.
#define AUDIT
#include "verify.cpp"
#include <array>
using Row=array<ll,8>;
bool direct(const vector<term>& terms,const vector<pair<int,int>>& e){
    int count=1<<m;
    vector<Row> a(count);
    for(int mask=0;mask<count;mask++){
        vector<int> c(n);
        iota(c.begin(),c.end(),0);
        int parts=n;
        for(int j=0;j<m;j++)if(mask&(1<<j)){
            int x=c[e[j].first],y=c[e[j].second];
            if(x==y)continue;
            replace(c.begin(),c.end(),x,y);
            parts--;
        }
        // Expand (1-1/z)^rank by multiplying linear factors.
        int rank=__builtin_popcount(mask)-n+parts;
        assert(0<=rank && rank<=k);
        a[mask][0]=1;
        for(int i=1;i<=rank;i++)
            for(int j=i;j>0;j--)a[mask][j]-=a[mask][j-1];
    }
    // Boolean-lattice inclusion-exclusion for every support.
    for(int bit=1;bit<count;bit*=2)
        for(int mask=0;mask<count;mask++)if(mask&bit)
            for(int j=0;j<=k;j++)a[mask][j]-=a[mask^bit][j];
    for(auto& t:terms){
        int size=__builtin_popcount(t.mask);
        for(int i=0;i<=M;i++)if(t.c[i]){
            if(i<t.lo||i>t.hi||size-i>k||size<i)return false;
            a[t.mask][size-i]-=t.c[i];
        }
    }
    for(auto &row:a)for(auto x:row)if(x)return false;
    return true;
}
int main(int argc,char **argv){
    assert(argc==2);
    k=atoi(argv[1]);
    assert(k>=3 && k<=7);
    int id=0,checked=0;
    while(cin>>n){
        id++;
        assert(n>=2 && n<=2*k-2);
        m=n+k-1;
        vector<pair<int,int>> edges(m);
        for(auto &[u,v]:edges){
            cin>>u>>v;
            assert(cin&&u>=0&&u<v&&v<n);
        }
        if(k==7&&id%97&&id>10)continue;
        auto f=base(n,edges);
        assert(direct(f,edges));
        if(id==1){
            f.back().c[f.back().lo]+=1;
            assert(!direct(f,edges));
        }
        checked++;
    }
    // An explicit polynomial with an interior zero must fail every degree test.
    wgt[0]=unit;
    for(int j=1;j<=M*2+D;j++)wgt[j]=(wgt[j-1]+3)/4;
    term bad{0,0,1,{1,-5}};
    for(int d:{0,5,D})assert(!test({bad},0,d));
    cout<<"k "<<k<<" full subset checks "<<checked<<" negative controls passed\n";
}
