"""Exact all-length two-vertex checks and radius comparisons."""
from math import comb,gcd
from fractions import Fraction as F

def require(ok):
    if not ok:
        raise ArithmeticError("comparison failed")

def inside(k,r):
    # Polynomial w^k + (w-1)^(k+1) after substituting w = r z.
    a,b=r.numerator,r.denominator
    c=[(((-1)**(k+1-i))*comb(k+1,i)+int(i==k))*a**i*b**(k+1-i)
       for i in range(k+2)]
    while len(c)>1:
        if abs(c[-1])<=abs(c[0]):
            return False
        v=[c[-1]*x-c[0]*y for x,y in zip(c[1:],c[-2::-1])]
        d=gcd(*v)
        c=[x//d for x in v]
    return True

def coefficient(s,t):
    # s variable edges used, t edges fixed at length two.
    out=[0]*(s+2*t+1)
    for j in range(t+1):
        u=s+j
        for v in range(u+1):
            d=max(0,v-1)
            m=comb(t,j)*comb(u,v)*(-1)**(u-v)
            for i in range(d+1):
                out[s+2*j-i]+=m*comb(d,i)*(-1)**i
    return out

def norm(k,t,r):
    f=[coefficient(s,t) for s in range(k+2-t)]
    require(f[0][0]==1)
    result=F(0)
    for s,c in enumerate(f):
        g=c[:]
        g[0]-=int(s==0)
        result+=comb(k+1-t,s)*sum(abs(x)*r**(2*s+i) for i,x in enumerate(g))
    return result

def main():
    for k,R,lo,hi in [(3,F(7,3),1963,1964),(4,F(7,3),2360,2361),
                     (5,F(8,3),2730,2731),(6,F(40,13),3082,3083),
                     (7,F(17,5),3420,3421)]:
        require(not inside(k,F(lo,1000)) and inside(k,F(hi,1000)))
        require(F(hi,1000)<R if k==3 else R<F(lo,1000))
        require(all(norm(k,t,1/R)<1 for t in range(k+1)))
        print("k",k,"theta checks passed, radius in [",lo,",",hi,") / 1000")

if __name__=='__main__':
    main()
