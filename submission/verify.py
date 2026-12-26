"""Exact checks of the numerical inequalities in PC-90950."""
from fractions import Fraction as F
from math import factorial, isqrt


def arctan(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))


def rational_bounds():
    # Machin identity with alternating series enclosures.
    lo=16*arctan(F(1,5),8)-4*arctan(F(1,239),5)
    hi=16*arctan(F(1,5),9)-4*arctan(F(1,239),4)
    assert F('3.14')<lo<hi<F(22,7)
    assert sum(F(7**i,factorial(i)) for i in range(19))>1024
    assert F(7,4)**2>3 and F(31,20)**2>F(12,5)
    t=F(7,4096)
    result=t+F(31,20)*(F(100,157)+F(200,157)*t*(F(8,3)+F(1,4)))
    assert result<1
    print("Bound in (i):",result)


def below(a,b):
    # Equivalent to sqrt(a)+sqrt(b)<1 for nonnegative rationals.
    assert min(a,b)>=0 and a+b<1 and (1-a-b)**2>4*a*b


def checks():
    below(F(1,5),F(1,6))
    below(F(1,3),F(3,30))
    for c,j in [(1,2),(3,3)]:
        below(F(j,1024)**2,F(12*c,5*j*j))
        below(F(j,1024)**2,c*F(11,7)**2/j**2)
    below(F(3,18)**2,F(6,9))
    for a in [6,18]:
        below(F(3,a)**2,F(a,45))
    # Identity used at the projector boundary, degree at most two.
    for n in range(3):
        assert (2*n-1)*(3*n+5)-6*(n*(n+1)-1)==n+1
    print("Prime torsion, convex endpoints and projector boundary passed.")


def examples():
    # Display some dimensions of the two parity types in (i) with at least
    # four distinct prime factors, beyond ratios 7 or 2.3 respectively.
    def prime(q):
        return all(q%j for j in range(2,isqrt(q)+1)) and q>=2
    for A,q in [(1380,193),(1365,191),(1100,461)]:
        assert prime(q) and A>=1024
        factors=[p for p in range(2,A+1) if A%p==0 and prime(p)]
        assert len(factors)>=3 and max(factors)<q
        ratio=F(A,q)
        if A%3==0:assert 7<ratio<=F(36,5)
        else:assert F(23,10)<ratio<=F(12,5)
        if A%3==0:
            assert len(factors)==4 and F(A*q+1,A//3+q)<A//3
        print("Example d, A, q, ratio:",A*q,A,q,ratio)
    for A,Q in [(15*2**27,7**10),(21*5**47,11**32)]:
        assert A>=1024 and 7*Q<A and 5*A<36*Q
    print("One example in each infinite family checked.")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    rational_bounds()
    checks()
    examples()
