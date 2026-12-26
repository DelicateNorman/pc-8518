"""Generate reduced graphs using open ears, identifying isomorphic outputs."""
from itertools import combinations, combinations_with_replacement
from collections import Counter
def canon(n,g):
    a=[[0]*n for _ in range(n)]
    for i,j in g:
        a[i][j]+=1
        a[j][i]+=1
    def split(part):
        while True:
            new=[]
            for cell in part:
                if len(cell)==1:
                    new.append(cell)
                    continue
                sets={}
                for i in cell:
                    row=a[i]
                    key=tuple(sum(row[j] for j in c) for c in part)
                    sets.setdefault(key,[]).append(i)
                new.extend(sets[k] for k in sorted(sets))
            if len(new)==len(part):break
            part=new
        if len(part)==n:
            order=[c[0] for c in part]
            return tuple((i,j) for i in range(n) for j in range(i+1,n) for _ in range(a[order[i]][order[j]]))
        h=min((len(c),i) for i,c in enumerate(part) if len(c)>1)[1]
        return min(split(part[:h]+[[i],[j for j in part[h] if i!=j]]+part[h+1:]) for i in part[h])
    return split([list(range(n))])
def augment(n,g):
    for i,j in combinations(range(n),2):yield n,g+((i,j),)
    for u,v in set(g):
        remainder=list(g)
        remainder.remove((u,v))
        for i in range(n):
            yield n+1,tuple(remainder)+((u,n),(v,n),(i,n))
        yield n+2,tuple(remainder)+((u,n),(v,n+1),(n,n+1),(n,n+1))
    for (u,v),(a,b) in set(combinations(g,2)):
        remainder=list(g)
        remainder.remove((u,v))
        remainder.remove((a,b))
        yield n+2,tuple(remainder)+((u,n),(n,v),(a,n+1),(n+1,b),(n,n+1))
def build(start,stop):
    prev={(2,((0,1),)*3)}
    for k in range(3,stop+1):
        nxt=set()
        for n,g in sorted(prev):
            for m,h in augment(n,g):
                nxt.add((m,canon(m,h)))
        prev=nxt
        print(k,len(prev),sorted(Counter(n for n,g in prev).items()),flush=True)
        if k>=start:
            with open('g%d.txt'%k,'w') as f:
                for n,g in sorted(prev):
                    print(n,*(x for edge in g for x in edge),file=f)
if __name__=='__main__':build(3,7)
