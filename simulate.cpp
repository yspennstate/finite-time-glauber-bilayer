// Diagnostic simulation, independent of the integer recurrences.
// Compile with a C++17 compiler. This is not used to prove any inequality.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <queue>
#include <vector>

using namespace std;
using U=uint64_t;
constexpr int trials=1000000;
struct Generator{
    U state;
    U next(){
        // SplitMix64 with a fixed seed for each experiment.
        U w=(state+=UINT64_C(0x9e3779b97f4a7c15));
        w=(w^(w>>30))*UINT64_C(0xbf58476d1ce4e5b9);
        w=(w^(w>>27))*UINT64_C(0x94d049bb133111eb);
        return w^(w>>31);
    }
    double uniform(){
        return (double(next()>>12)+.5)/4503599627370496.;
    }
    int index(int n){
        // Reject the incomplete residue class.
        U k=n, v;
        do {v=next();}while(v<(-k)%k);
        return int(v%k);
    }
};

struct Tile{
    int width,size;
    int plus[24]={};
    vector<int> nb[24];
    int ext[24]={};
    double threshold[6];
    explicit Tile(int w) : width(w),size(6*w){
        for(int k=0;k<6;k++)threshold[k]=1./(1.+exp(2.5-k));
        for(int i=0;i<size;i++){
            for(int j=0;j<size;j++){
                if(abs(i/6-j/6)+abs(i/2%3-j/2%3)+abs(i%2-j%2)==1)
                    nb[i].push_back(j);
            }
            ext[i]=width==3?5-int(nb[i].size()):0;
        }
    }
    void simulate(Generator &rng,double density){
        for(int i=0;i<size;i++)plus[i]=rng.uniform()<density;
        double t=0;
        while((t-=log(rng.uniform())/size)<1){
            int i=rng.index(size);
            int k=ext[i];
            for(int j:nb[i])k+=plus[j];
            plus[i]=rng.uniform()<threshold[k];
        }
    }
    int occupied() const {
        int n=0;
        for(int i=0;i<size;i+=2)n+=plus[i]||plus[i+1];
        return n;
    }
    bool good(bool use_center) const {
        bool seen[24]={};
        int list[24];
        for(int i=0;i<size;i++){
            if(!plus[i]||seen[i])continue;
            int count=1;
            list[0]=i;
            seen[i]=true;
            int face[4]={},middle[4]={},mark[4]={};
            for(int j=0;j<count;j++){
                int v=list[j],x=v/6,y=v/2%3,z=v%2;
                for(int q:nb[v]) if(plus[q]&&!seen[q]){
                    seen[q]=true;
                    list[count++]=q;
                }
                if(x==0||x==3){
                    int k=x==0?0:1;
                    face[k]++;middle[k]+=y==1;mark[k]+=y==1&&z==0;
                }
                if(y==0||y==2){
                    int k=y==0?2:3;
                    face[k]++;middle[k]+=x==1||x==2;mark[k]+=x==2&&z==0;
                }
            }
            bool ok=true;
            for(int k=0;k<4;k++){
                int a=k<2?3:4;
                int b=k<2?1:2;
                int score=face[k]-a;
                if(score==0&&use_center)score=middle[k]-b;
                if(score==0)score=mark[k]?1:-1;
                if(score<0)ok=false;
            }
            if(ok)return true;
        }
        return false;
    }
};
int main(){
    Generator rng{20261218};
    Tile small(3),big(4);
    array<int,10> counts{};
    for(int i=0;i<trials;i++){
        small.simulate(rng,.075);
        counts[small.occupied()]++;
    }
    printf("trials %d\n",trials);
    printf("columns at 0.075");
    for(int i:counts)printf(" %d",i);
    printf("\n");
    printf("density   simple   middle   simple_only   middle_only\n");
    for(int m: {970,980,990,994,995,1000}){
        rng.state=20270000+m;
        int a=0,b=0,c=0,d=0;
        for(int i=0;i<trials;i++){
            big.simulate(rng,m/1000.);
            bool first=big.good(false);
            bool second=big.good(true);
            a+=first;b+=second;c+=first&&!second;d+=second&&!first;
        }
        assert(a+d==b+c);
        printf("%.3f %d %d %d %d\n",m/1000.,a,b,c,d);
    }
}
