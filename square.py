"""Independent exact replay of the square-lattice site upper bound.

Reference: D. Niedbala Giraudin, Hexagon 2611.00065v1, section 3.
Only the upper bound is used. This implementation computes its own
connectivity relations and checks both exact transportation plans.
Python 3.10 or later, standard library, no downloaded inputs.
"""
from collections import defaultdict, deque
from itertools import combinations
import sys


def square(n):
    return [(x, y) for x in range(n) for y in range(n)]


def edge(a, b, lattice):
    """L, H, S are the line graph in rotated coordinates, intermediate and square."""
    x, y = a
    u, v = b
    dx, dy = abs(x-u), abs(y-v)
    if dx+dy == 1:
        return True
    if dx != 1 or dy != 1 or lattice == "S":
        return False
    i, j = min(x,u), min(y,v)
    return i%2 == j%2 and (lattice == "L" or i%2 == 1)


def ones(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def geometry(n, shift, lattice):
    sites = [(x+shift,y+shift) for x,y in square(n)]
    local = {pt:j for j,pt in enumerate(sites)}
    adj, crossings = [], set()
    for j, (x,y) in enumerate(sites):
        mask = 0
        for dx,dy in square(3):
            dst = x+dx-1,y+dy-1
            if not edge((x,y),dst,lattice):
                continue
            if dst in local:
                mask |= 1 << local[dst]
            else:
                crossings.add((j,dst))
        adj.append(mask)
    return adj,crossings


def actions(n):
    trans = set()
    for flip in range(2):
        for turn in range(4):
            row = []
            for x,y in square(n):
                if flip:
                    x = n-1-x
                for _ in range(turn):
                    x,y = n-1-y,x
                row.append(n*x+y)
            trans.add(tuple(row))
    assert len(trans) == 8
    return sorted(trans)


def relation(adj, state, boundary, multiple):
    # Two distinct crossing ends at the same site are connected iff it is open.
    # For distinct sites all pairs of their ends share one connectivity bit.
    out = 0
    while state:
        front = state & -state
        state ^= front
        cluster = front
        while front:
            i = (front & -front).bit_length()-1
            front ^= 1 << i
            new = adj[i] & state
            state ^= new
            cluster |= new
            front |= new
        active = cluster & boundary
        for a in ones(active & multiple):
            out |= 1 << (a*len(adj)+a)
        for a,b in combinations(ones(active),2):
            out |= 1 << (a*len(adj)+b)
    return out


def orbit_masses(adj,crossings,n,numerator,denominator):
    s = n*n
    degrees = [sum(i == j for j,_ in crossings) for i in range(s)]
    boundary = sum(1<<i for i,d in enumerate(degrees) if d)
    multiple = sum(1<<i for i,d in enumerate(degrees) if d>1)
    weights = [numerator**i*(denominator-numerator)**(s-i) for i in range(s+1)]
    masses = defaultdict(int)
    for state in range(1<<s):
        masses[relation(adj,state,boundary,multiple)] += weights[state.bit_count()]
    assert sum(masses.values()) == denominator**s
    maps = []
    for perm in actions(n):
        assert all(degrees[i] == degrees[perm[i]] for i in range(s))
        maps.append([1 << (min(a,b)*s+max(a,b)) for a in perm for b in perm])
    orbits = {}
    covered = set()
    for bits,mass in sorted(masses.items(),key=lambda item:-item[0].bit_count()):
        if bits in covered:
            continue
        positions = tuple(ones(bits))
        images = {sum(lookup[i] for i in positions) for lookup in maps}
        assert images.isdisjoint(covered)
        assert all(masses.get(t) == mass for t in images)
        covered.update(images)
        orbits[bits] = mass*len(images),images
    assert len(covered) == len(masses)
    return orbits,len(masses)


def plan(left,right,total):
    # Filter comparable target representatives using intersections of bit sets.
    # Each target orientation has its own index until after intersection.
    positions = defaultdict(int)
    labels = []
    targets = list(right)
    for j, t in enumerate(targets):
        for orient in sorted(right[t][1]):
            col = 1 << len(labels)
            labels.append(j)
            for bit in ones(orient):
                positions[bit] |= col
    A,B = len(left),len(right)
    src, sink = A+B,A+B+1
    graph = [[] for _ in range(sink+1)]

    def put(i,j,cap):
        a,b = [j,cap,None],[i,0,None]
        a[2],b[2] = b,a
        graph[i].append(a)
        graph[j].append(b)

    count = 0
    for i,t in enumerate(left):
        put(src,i,left[t][0])
        ok = (1 << len(labels))-1
        for bit in ones(t):
            ok &= positions[bit]
        js = {labels[k] for k in ones(ok)}
        for j in sorted(js,reverse=True):
            put(i,A+j,total)
        count += len(js)
    for j,t in enumerate(targets):
        put(A+j,sink,right[t][0])

    def send(i,limit):
        if i == sink:
            return limit
        while index[i] < len(graph[i]):
            edge_data = graph[i][index[i]]
            j,rem,back = edge_data
            if rem and level[j] == level[i]+1:
                value = send(j,min(limit,rem))
                if value:
                    back[1] += value
                    edge_data[1] -= value
                    return value
            index[i] += 1
        return 0

    flow = 0
    while flow < total:
        level = [-1]*len(graph)
        level[src] = 0
        queue = deque([src])
        while queue:
            i = queue.popleft()
            if level[sink] >= 0 and level[i] >= level[sink]:
                break
            for j,cap,_ in graph[i]:
                if cap and level[j] < 0:
                    level[j] = level[i]+1
                    queue.append(j)
        if level[sink] < 0:
            break
        index = [0]*len(graph)
        while (added := send(src,total)):
            flow += added
    # Check the final allocation directly, independent of augmenting paths.
    received = [0]*B
    for i,x in enumerate(left):
        spent = 0
        for v,_,back in graph[i]:
            if not (A <= v < A+B):
                continue
            amount = back[1]
            if amount:
                j = v-A
                assert amount > 0
                assert any(x & bits == x for bits in right[targets[j]][1])
                spent += amount
                received[j] += amount
        assert spent <= left[x][0] and (flow < total or spent == left[x][0])
    assert sum(received) == flow
    assert all(r <= right[targets[j]][0] for j,r in enumerate(received))
    if flow == total:
        assert received == [right[t][0] for t in targets]
    for row in graph:
        for entry in row:
            entry[2] = None
    return count,total-flow


def compare(n,shift,lower,higher,a,b,den):
    adj,x = geometry(n,shift,lower)
    other,y = geometry(n,shift,higher)
    assert x == y
    left,nl = orbit_masses(adj,x,n,a,den)
    right,nr = orbit_masses(other,y,n,b,den)
    arcs,deficit = plan(left,right,den**(n*n))
    values = nl,nr,len(left),len(right),arcs
    print(lower,higher,a,b,den,*values,'deficit',deficit,flush=True)
    return values,deficit


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    sys.setrecursionlimit(10000)
    assert compare(2,1,'H','S',586668,679400,10**6)[1] > 0
    assert compare(2,1,'H','S',586668,679500,10**6)[1] == 0
    assert compare(4,0,'L','H',50001,57550,10**5) == ((16977,13823,2265,1851,300547),0)
    assert compare(4,1,'H','S',5755,6463,10**4) == ((12061,8051,1625,1105,135731),0)
    print('Both exact transports verified.')
