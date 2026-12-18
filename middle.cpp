// Exact tile recurrence. Build with a C++17 compiler and optimization.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error Build with assertions enabled
#endif
using W=std::uint64_t;
using U=std::uint32_t;
constexpr U N=1u<<24, FULL=N-1, SCALE=1u<<24, DEN=1u<<20;
constexpr U LEFT=0x111111,RIGHT=LEFT<<3,BOTTOM=0x00f00f,TOP=BOTTOM<<8;
constexpr U prob[6]={79543,191287,395880,652695,857288,969032};
inline U expand(U x){
    return (((x&~RIGHT)<<1)|((x&~LEFT)>>1)|((x&~TOP)<<4)|
            ((x&~BOTTOM)>>4)|(x<<12)|(x>>12))&FULL;
}
inline bool majority(U face,U center,U marked,U x){
    int weight=__builtin_popcount(x&face)-__builtin_popcount(face)/2;
    if(weight) return weight>0;
    int inner=__builtin_popcount(x&center)-__builtin_popcount(center)/2;
    return inner>0 || (inner==0 && (x&marked));
}
inline bool qualify(U x){
    return majority(LEFT,0x010010,1u<<4,x) &&
           majority(RIGHT,0x080080,1u<<7,x) &&
           majority(BOTTOM,0x006006,1u<<2,x) &&
           majority(TOP,0x600600,1u<<10,x);
}
bool good(U s){
    while(qualify(s)){
        U c=s&(-s);
        for(;;){
            U next=c|(expand(c)&s);
            if(next==c) break;
            c=next;
        }
        if(qualify(c)) return true;
        s^=c;
    }
    return false;
}
int main(){
    std::vector<U> v(N);
    std::vector<W> u(N);
    U count=0;
    for(U s=0;s<N;++s) if(good(s)){v[s]=SCALE; ++count;}
    std::printf("good %u\n",count);
    for(U j=0;;++j){
        std::array<std::uint64_t,25> z{};
        for(U s=0;s<N;++s) z[__builtin_popcount(s)]+=v[s];
        std::printf("%u",j);
        for(auto a:z) std::printf(" %llu",static_cast<unsigned long long>(a));
        std::printf("\n");
        std::fflush(stdout);
        if(j==80) break;
        for(U s=0;s<N;++s) u[s]=W(8)*DEN*v[s];
        for(U b=1;b<N;b<<=1){
            U adj=expand(b);
            for(U block=0;block<N;block+=2*b){
                for(U s=block;s<block+b;++s){
                    U a=prob[__builtin_popcount(s&adj)];
                    W val=W(DEN-a)*v[s]+W(a)*v[s+b];
                    u[s]+=val;
                    u[s+b]+=val;
                }
            }
        }
        for(U s=0;s<N;++s) v[s]=static_cast<U>(u[s]>>25);
    }
}
