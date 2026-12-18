"""Exact checks for finite-time Glauber percolation on the bilayer.

Usage: python3 -I verify.py
Run from the source directory. Requires Python 3.10+ and the five
compiled C++17 programs. No external libraries or data are needed.
"""
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, comb
from pathlib import Path
from subprocess import check_output
import sys

if not __debug__:
    raise SystemExit("Enable assertions before running this check.")
sys.setrecursionlimit(4096)


def exp_interval(t, degree):
    term = F(1)
    lower = term
    for k in range(1, degree+1):
        term = term*t/k
        lower += term
    tail = term*t/(degree+1)
    ratio = t/(degree+2)
    assert 0 <= ratio < 1
    return lower, lower+tail/(1-ratio)


def rounding():
    for k,a in enumerate((77,186,386,637,837,946)):
        lo, hi = exp_interval(F(abs(2*k-5),2),40)
        if 2*k < 5:
            assert a < 1024/(1+hi) <= 1024/(1+lo) < a+1
        else:
            assert a < 1024*lo/(1+lo) <= 1024*hi/(1+hi) < a+1
    for k,b in enumerate((79543,191287,395880,652695,857288,969032)):
        lo, hi = exp_interval(F(abs(2*k-5),2),40)
        if 2*k < 5:
            assert b <= 1048576/(1+hi) <= 1048576/(1+lo) < b+1
        else:
            assert b <= 1048576*lo/(1+lo) <= 1048576*hi/(1+hi) < b+1
    print("All twelve directed roundings verified.")


def rows(exe, *args):
    value = check_output([str(Path(exe).resolve(strict=True)), *args])
    raw = value.replace(b"\r\n", b"\n")
    print(Path(exe).name, "output SHA256", sha256(raw).hexdigest())
    return raw.decode("ascii").splitlines()


def columns(exe):
    p = F(3,40)
    q = F(111,200)
    initial = [(1<<48)*p**i*(1-p)**(18-i) for i in range(19)]
    lines = rows(exe, *[str(int(x)) for x in initial])
    assert len(lines) == 65
    a = [F(0)] * 512
    remaining = 1 << 48
    for j,line in enumerate(lines):
        index,*row = map(int,line.split())
        assert index == j and len(row)==512 and min(row)>=0
        assert remaining-2**18 <= sum(row) <= remaining
        if not j:
            assert sum(row)==sum(comb(18,k)*int(x) for k,x in enumerate(initial))
        remaining = sum(row)
        for i,x in enumerate(row):
            a[i] += x*F(32**j, factorial(j))
    a = [x/(1<<48)/EXPO for x in a]
    loss = 1-sum(a)
    assert 0 <= loss < F(217,10**9)
    a[-1] += loss
    print("Column upper law by count x 10^12, floored")
    print(*[int(sum(x for i,x in enumerate(a) if i.bit_count()==k)*10**12)
            for k in range(10)])
    assert sum(a)==1
    print("Column loss x 10^15, floored", int(loss*10**15))
    print("All occupied x 10^15, floored", int(a[-1]*10**15))
    import math
    den = math.lcm(*(x.denominator for x in a))
    assert transport(9, den, [int(x*den) for x in a],q)
    assert F(488458,10**8) < a[-1] < F(488459,10**8)
    print("Nonnegative upward flows balance all 512 states.")


def transport(m,den,a,q):
    # Surplus at a mask may move only by changing one or more zeroes to ones.
    N=1<<m
    left=a
    right=[q.numerator**k*(q.denominator-q.numerator)**(m-k)
           for k in (s.bit_count() for s in range(N))]
    D=q.denominator**m
    total=den
    diff=[l*D-r*total for l,r in zip(left,right)]
    assert sum(diff)==0
    supply=sum(x for x in diff if x>0)
    src,sink=N,N+1
    graph=[[]for _ in range(N+2)]
    def add(i,j,cap):
        f=[j,cap,None]
        b=[i,0,f]
        f[2]=b
        graph[i].append(f)
        graph[j].append(b)
    for i,x in enumerate(diff):
        if x>0:add(src,i,x)
        if x<0:add(i,sink,-x)
        for k in range(m):
            if not i&(1<<k):add(i,i+(1<<k),supply)
    def send(i,lim):
        if i==sink:return lim
        while index[i]<len(graph[i]):
            f=graph[i][index[i]]
            j,c,b=f
            if c and layer[j]==layer[i]+1:
                v=send(j,min(c,lim))
                if v:
                    b[1]+=v
                    f[1]-=v
                    return v
            index[i]+=1
        return 0
    result=0
    while result<supply:
        queue=deque([src])
        layer=[-1]*len(graph)
        layer[src]=0
        while queue:
            i=queue.popleft()
            if layer[sink]>=0 and layer[i]>=layer[sink]:break
            for j,c,_ in graph[i]:
                if c and layer[j]==-1:
                    queue.append(j)
                    layer[j]=layer[i]+1
        if layer[sink]<0:break
        index=[0]*len(graph)
        while (v:=send(src,supply)):
            result+=v
    assert result==supply
    check=diff[:]
    for i in range(N):
        for j,_,b in graph[i]:
            if i<j<N:
                assert (i|j)==j and (i^j).bit_count()==1 and b[1]>=0
                check[i]-=b[1]
                check[j]+=b[1]
    assert not any(check)
    for row in graph:
        for a in row:a[2]=None
    return result==supply



def faces(exe,alt,good,digest):
    lines = rows(exe)
    assert lines == rows(alt)
    assert sha256(("\n".join(lines)+"\n").encode()).hexdigest()==digest
    assert len(lines) == 82 and lines[0] == f'good {good}'
    a = [list(map(int,t.split())) for t in lines[1:]]
    scale = 1<<24
    assert all(len(t)==26 and t[0]==j for j,t in enumerate(a))
    assert all(0<=v<=scale*comb(24,i)
               for t in a for i,v in enumerate(t[1:]))
    assert sum(a[0][1:]) == scale*good
    # Weight the groups only once. Vary the initial density afterwards.
    coef = [sum(F(32**j*t[i+1],scale*factorial(j)) for j,t in enumerate(a))
            /EXPO for i in range(25)]
    def score(p):
        return sum(x*p**i*(1-p)**(24-i) for i,x in enumerate(coef))
    print(exe,'good sets',good)
    print("Lower bounds x 10^12, floored")
    for m in (970,980,990,994,995,1000):
        print(f"{m}/1000",int(score(F(m,1000))*10**12))
    return score(F(497,500))


if __name__ == '__main__':
    EXPO = exp_interval(F(32),120)[1]
    rounding()
    columns("columns")
    primary = faces("middle","middle_bfs",904310,
                    "48ccae2b53a87575194602d79dd042755d79a5fced601826e395739922940e07")
    simple = faces("simple","simple_bfs",923045,
                   "e026b5d24d7160ad0ac59b7eaf839bd440379e3a949b5302e80a497a87d14918")
    assert int(primary*10**12)==647025424796
    assert int(simple*10**12)==644262860023
    assert simple < F(6463,10000) < primary
    print("Both integer implementations agree. All tile comparisons verified.")
