"""Enumerate reduced multigraphs by degree sequences and adjacency rows."""
from ears import canon
from multiprocessing import Pool
def partitions(t,k=1):
    if not t: yield ()
    for i in range(k,t+1):
        for r in partitions(t-i,i):yield (i,)+r
def extend(ds,blocks,edges,i=0):
    if min(ds,default=0)<0:return
    if not ds:
        n=max(j for i,j in edges)+1
        for v in range(n):
            seen={int(v==0)}
            for _ in range(n):
                for a,b in edges:
                    if v not in (a,b) and (a in seen or b in seen):
                        seen.update([a,b])
            if len(seen)<n-1:return
        yield edges
        return
    n=len(ds)
    if 2*ds[0]>sum(ds):return
    def rows(j,left,w):
        if j==n:
            if left==0:yield w
            return
        cap=min(ds[j],left)
        if j>=2 and blocks[j]==blocks[j-1]:cap=min(cap,w[-1])
        for x in range(cap+1):
            yield from rows(j+1,left-x,w+(x,))
    for row in rows(1,ds[0],()):
        nd=tuple(x-y for x,y in zip(ds[1:],row))
        nb=tuple((blocks[j+1],x) for j,x in enumerate(row))
        more=tuple((i,i+j+1) for j,x in enumerate(row) for _ in range(x))
        yield from extend(nd,nb,edges+more,i+1)

def by_degree(part):
    n=len(part)
    return {(n,canon(n,g)) for g in extend(tuple(x+2 for x in part),part,())}

def main():
    with Pool(4) as pool:
        for k in range(3,8):
            union=set()
            for d in pool.imap_unordered(by_degree,[p for p in partitions(2*k-2) if len(p)>1]):
                union.update(d)
            with open('g%d.txt'%k) as f:
                rows=[list(map(int,s.split())) for s in f]
            check={(s[0],tuple(zip(s[1::2],s[2::2]))) for s in rows}
            if check!=union:raise ValueError((k,'graph mismatch'))
            print('Degree sequence enumeration agrees at corank',k,'graphs',len(union),flush=True)
if __name__=='__main__':main()
