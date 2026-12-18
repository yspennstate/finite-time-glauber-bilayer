// Independent enumeration by breadth-first search, z-fastest bit order.
// Each step is computed from the two outcomes for every site of the source.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using Count=std::uint64_t;
constexpr int N=1<<24, D=1048576, unit=1<<24;
static int nb[24];
static int masks[4],preferred[4],central[4];
static std::vector<unsigned char> weight(N);
static int bit(int x,int y,int z){
    return 1<<(6*x+2*y+z);
}
static void init(){
    for(int z=0;z<2;++z){
        central[0]+=bit(0,1,z);central[1]+=bit(3,1,z);
        central[2]+=bit(1,0,z)+bit(2,0,z);
        central[3]+=bit(1,2,z)+bit(2,2,z);
    }
    preferred[0]=bit(0,1,0);
    preferred[1]=bit(3,1,0);
    preferred[2]=bit(2,0,0);
    preferred[3]=bit(2,2,0);
    for(int mask=1;mask<N;++mask) weight[mask]=weight[mask/2]+mask%2;
    for(int x=0;x<4;++x)for(int y=0;y<3;++y)for(int z=0;z<2;++z){
        int b=bit(x,y,z);
        int &a=nb[6*x+2*y+z];
        a=bit(x,y,1-z);
        if(x==0)masks[0]+=b;else a+=bit(x-1,y,z);
        if(x==3)masks[1]+=b;else a+=bit(x+1,y,z);
        if(y==0)masks[2]+=b;else a+=bit(x,y-1,z);
        if(y==2)masks[3]+=b;else a+=bit(x,y+1,z);
    }
    for(int i=0;i<4;++i){
        assert((preferred[i]&masks[i])==preferred[i]);
        assert(weight[masks[i]]==(i<2?6:8));
    }
}
static bool connected(int mask){
    if(weight[mask]<8) return false;
    int q[24];
    while(mask){
        int end=0,pos=0,group=0;
        int first=__builtin_ctz((unsigned)mask);
        q[end++]=first;
        mask^=1<<first;
        while(pos<end){
            int x=q[pos++];
            group+=(1<<x);
            int open=mask&nb[x];
            mask^=open;
            while(open){
                q[end++]=__builtin_ctz((unsigned)open);
                open&=open-1;
            }
        }
        bool ok=true;
        for(int i=0;i<4;++i){
            int gap=2*weight[group&masks[i]]-weight[masks[i]];
            if(gap==0)gap=2*weight[group&central[i]]-weight[central[i]];
            if(gap<0||(gap==0&&(group&preferred[i])==0)) ok=false;
        }
        if(ok)return true;
    }
    return false;
}
int main(){
    init();
    std::vector<int> a(N),b(N);
    int count=0;
    for(int i=0;i<N;++i) if(connected(i)){a[i]=unit; ++count;}
    std::printf("good %d\n",count);
    assert(count==904310);
    constexpr int plus[6]={79543,191287,395880,652695,857288,969032};
    for(int it=0;it<=80;++it){
        std::array<Count,25> sums{};
        for(int s=0;s<N;++s)sums[weight[s]]+=a[s];
        std::printf("%d",it);
        for(auto v:sums)std::printf(" %llu",(unsigned long long)v);
        std::puts("");
        if(it==80)break;
        for(int s=0;s<N;++s){
            Count v=Count(a[s])*8*D;
            for(int i=0;i<24;++i){
                Count r=plus[weight[nb[i]&s]];
                v+=(D-r)*a[s&~(1<<i)]+r*a[s|(1<<i)];
            }
            b[s]=v/(32*D);
            assert(b[s]>=0&&b[s]<=unit);
        }
        a.swap(b);
    }
}
