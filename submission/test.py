"""Direct finite-ring tests independent of the norm estimates. Standard library."""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd


def divide(a,b):
    a=a[:]
    q=[0]*(len(a)-len(b)+1)
    assert b[-1]==1
    for j in reversed(range(len(q))):
        q[j]=a[j+len(b)-1]
        for i,c in enumerate(b):a[i+j]-=q[j]*c
    return q,a[:len(b)-1]


@cache
def cyclotomic(n):
    p=[-1]+[0]*(n-1)+[1]
    for s in range(1,n):
        if n%s==0:
            p,r=divide(p,cyclotomic(s))
            assert not any(r)
    return p


def squared(n,phases):
    """Return squared absolute value in the power basis of a primitive nth root."""
    cnt=Counter(j%n for j in phases)
    v=[0]*n
    for i,x in cnt.items():
        for j,y in cnt.items():v[(i-j)%n]+=x*y
    return divide(v,cyclotomic(n))[1]


def trial(n,sign=1,scale=1):
    # Unnormalized Fourier times a diagonal chirp:
    # V[j,k] = exp(pi i (2jk+(n+1)k^2)/n).
    # Displacements are X^a Z^b, with [v,w]=v_2 w_1-v_1 w_2.
    def entries(j,k):
        return 2*j*k+(n+1)*k*k
    def F(x,y):
        return (-x-y)%n,x%n
    pts=list(product(range(n),repeat=2))
    K=sum(F(*v)==v for v in pts)
    assert K==gcd(n,3)
    trace=[entries(j,j) for j in range(n)]
    coeffs={}
    for a,b in pts:
        forward=[entries(j+a,j)-2*b*j for j in range(n)]
        reverse=[-entries(j,j+a)-2*b*j for j in range(n)]
        score=squared(2*n,forward)
        assert not any(score[1:]) and score[0] in (0,n*K*scale)
        if score[0]:
            coeffs[(a,b)]=squared(2*n,forward+reverse)
    assert len(coeffs)*K==n*n
    for x,y in pts:
        u,v=F(x,y)
        label=((u-x)%n,(v-y)%n)
        t=v*x-u*y
        assert coeffs[label]==squared(2*n,trace+[sign*2*t-z for z in trace])
    return len(pts)


def gauss(n,zero_radical=False):
    # All frequencies and all odd-order matrices of determinant one.
    pts=list(product(range(n),repeat=2))
    count=0
    for a,b,c,d in product(range(n),repeat=4):
        if (a*d-b*c-1)%n:continue
        M=(a,b,c,d)
        u,v,w,z=M
        order=1
        while (u,v,w,z)!=(1,0,0,1):
            u,v,w,z=(a*u+b*w)%n,(a*v+b*z)%n,(c*u+d*w)%n,(c*v+d*z)%n
            order+=1
        if order%2==0:continue
        K=sum((a*x+b*y-x)%n==0 and (c*x+d*y-y)%n==0 for x,y in pts)
        if K%2==0:continue
        h=[(c*x+d*y)*x-(a*x+b*y)*y for x,y in pts]
        for j in range(1,n+1):
            V=squared(n,[j*t for t in h])
            assert not any(V[1:])
            B=n*n*(1 if zero_radical else K)*gcd(j,n)**2
            assert 0<=V[0]<=B
            count+=1
    return count


def reject(f):
    try:f()
    except AssertionError:return
    raise AssertionError("failed negative control")


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    print("Weyl trace tests:",sum(trial(n) for n in range(2,25)))
    print("Quadratic sums:",sum(gauss(n) for n in range(2,13)))
    reject(lambda:trial(5,scale=2))
    reject(lambda:trial(4,sign=-1))
    reject(lambda:gauss(3,zero_radical=True))
    print("Rejected incorrect trace norm, reversed phase and omitted kernel.")
