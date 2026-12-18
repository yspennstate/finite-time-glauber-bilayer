// Plus boundary, 3 x 3 x 2. Supply the 19 initial masses by spin count.
// Sites are numbered x + 3*y + 9*z. Each row reports 512 column masks.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#ifdef NDEBUG
#error Build with assertions enabled
#endif

using Count=unsigned long long;
constexpr int N=1<<18;
constexpr Count unit=Count(1)<<48;
constexpr unsigned odds[6]={78,187,387,638,838,947};
constexpr int abs1(int a){return a<0?-a:a;}
constexpr int dist(int i,int j){
    return abs1(i/9-j/9)+abs1(i/3%3-j/3%3)+abs1(i%3-j%3);
}
int main(int argc,char **argv){
    assert(argc==20);
    Count ini[19]={};
    for(int k=0;k<=18;++k){
        ini[k]=std::strtoull(argv[k+1],nullptr,10);
        assert(ini[k]<=unit);
    }
    int adj[18]={};
    for(int i=0;i<18;++i)for(int j=0;j<18;++j)
        if(dist(i,j)==1)adj[i]+=1<<j;
    std::vector<Count> mass(N), buf(N);
    std::vector<unsigned short> col(N);
    std::vector<unsigned char> pop(N);
    for(int i=0;i<18;++i){
        assert(!(adj[i]&(1<<i)));
        for(int j=0;j<18;++j)assert(((adj[i]>>j)&1)==((adj[j]>>i)&1));
    }
    for(int v=1;v<N;++v){
        pop[v]=pop[v/2]+v%2;
        for(int i=0;i<9;++i)
            if((v>>i)%2 || (v>>(9+i))%2)col[v]|=1<<i;
    }
    for(int v=0;v<N;++v)mass[v]=ini[pop[v]];
    for(int j=0;;++j){
        std::array<Count,512> out{};
        Count sum=0;
        for(int v=0;v<N;++v){
            sum+=mass[v];
            assert(mass[v]<=unit && sum<=unit);
            out[col[v]]+=mass[v];
        }
        std::printf("%d",j);
        for(auto x:out)std::printf(" %llu",x);
        std::puts("");
        if(j==64)break;
        for(int v=0;v<N;++v){
            Count w=14*1024*mass[v];
            for(int i=0;i<18;++i){
                unsigned t=odds[5-pop[adj[i]&(N-1-v)]];
                if((v>>i)%2==0)t=1024-t;
                w+=t*(mass[v]+mass[v^(1<<i)]);
            }
            buf[v]=w/32768;
        }
        mass.swap(buf);
    }
}
