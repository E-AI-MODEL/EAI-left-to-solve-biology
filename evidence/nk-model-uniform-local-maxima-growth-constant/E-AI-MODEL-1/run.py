#!/usr/bin/env python3
"""Exact Bernstein-basis certificate for the uniform K=1 NK operator."""
from fractions import Fraction
from math import gcd, comb, factorial
import json

DIGITS = 300
STEPS = 400

def require(condition, message):
    if not condition:
        raise ValueError(message)

def image(c):
    # For p=sum c[k] B_{k,d}, q is the degree d+3 Bernstein vector
    # of 2(d+1)(d+2)(d+3) T p.
    d = len(c) - 1
    a = sum((k+1)*(k+2)*v for k,v in enumerate(c))
    b = a + 2*sum((k+1)*v for k,v in enumerate(c))
    q = [a,b,2*b-a+2*sum(c)]
    for v in reversed(c):
        q.append(3*q[-1]-3*q[-2]+q[-3]-4*v)
    return q

def elevate3(c):
    # Three elevations, retaining the positive denominator as a scale.
    e=list(c)
    for _ in range(3):
        m=len(e)
        e=[(m-j)*(e[j] if j<m else 0)+j*(e[j-1] if j else 0)
           for j in range(m+1)]
    return e

def primitive(c):
    g=gcd(*c)
    require(g>0 and min(c)>0, 'nonpositive iterate')
    return [v//g for v in c]

def verify_coefficients(c,q,lo,hi):
    e=elevate3(c)
    require(len(e)==len(q) and min(c)>0 and min(e)>0, 'positive trial required')
    require(all(v*lo.denominator >= 2*w*lo.numerator for v,w in zip(q,e)), 'lower inequality failed')
    require(all(v*hi.denominator <= 2*w*hi.numerator for v,w in zip(q,e)), 'upper inequality failed')

def value(c,x):
    d=len(c)-1
    return sum(v*comb(d,k)*x**k*(1-x)**(d-k) for k,v in enumerate(c))

def direct_integral(c,x):
    # Independent low-degree oracle: expand in monomials and integrate
    # F2(x+y) = (x+y)^2/2 - max(x+y-1,0)^2, term by term.
    d=len(c)-1
    a=[sum(c[k]*comb(d,k)*comb(d-k,j-k)*(-1)**(j-k)
           for k in range(j+1)) for j in range(d+1)]
    t=1-x
    total=Fraction(0)
    for j,v in enumerate(a):
        base=(x*x/Fraction(j+1)+2*x/Fraction(j+2)+Fraction(1,j+3))/2
        correction=(Fraction(1,j+3)*(1-t**(j+3))
                    -2*t*Fraction(1,j+2)*(1-t**(j+2))
                    +t*t*Fraction(1,j+1)*(1-t**(j+1)))
        total+=v*(base-correction)
    return total

def test_transform():
    for d in range(7):
        for c in ([k+1 for k in range(d+1)],
                  [(-1)**k*(k+2) for k in range(d+1)]):
            scale=(d+1)*(d+2)*(d+3)
            q=image(c)
            e=elevate3(c)
            for x in (Fraction(0),Fraction(1,7),Fraction(1,2),Fraction(4,5),Fraction(1)):
                require(value(q,x)==2*scale*direct_integral(c,x),'direct integral disagrees')
                require(value(e,x)==scale*value(c,x),'degree elevation disagrees')


def convolve_nonnegative(a, b):
    # Kronecker substitution: each coefficient fits in its fixed-width slot.
    require(min(a) >= 0 and min(b) >= 0, 'convolution requires nonnegative inputs')
    n = len(a) + len(b) - 1
    width = max(1, (max(a).bit_length() + max(b).bit_length()
                    + min(len(a), len(b)).bit_length() + 7) // 8)
    A = int.from_bytes(b''.join(v.to_bytes(width, 'little') for v in a), 'little')
    B = int.from_bytes(b''.join(v.to_bytes(width, 'little') for v in b), 'little')
    C = (A * B).to_bytes(width * n, 'little')
    return [int.from_bytes(C[k*width:(k+1)*width], 'little') for k in range(n)]


def rayleigh(c):
    # Exact numerator and denominator of <p,Tp>/<p,p>.
    q, e = image(c), elevate3(c)
    d, m = len(c)-1, len(q)-1
    a = [v*comb(d,i) for i,v in enumerate(c)]
    b = [v*comb(m,i) for i,v in enumerate(q)]
    z = [v*comb(m,i) for i,v in enumerate(e)]
    B, Z = convolve_nonnegative(a,b), convolve_nonnegative(a,z)
    N = d+m
    w = factorial(N)
    num = den = 0
    for k,(v,z) in enumerate(zip(B,Z)):
        num += v*w
        den += z*w
        if k < N:
            w = w*(k+1)//(N-k)
    require(den > 0, 'positive Rayleigh denominator required')
    return num, 2*den


def certificate():
    # A basic exact oracle: T1 = 1/6 + x/2 + x^2/2 - x^3/3.
    require(image([1]) == [2,4,8,10], 'constant image oracle')
    require(elevate3([1]) == [6]*4, 'constant elevation oracle')
    test_transform()
    require(convolve_nonnegative([1,2,3],[4,5]) == [4,13,22,15], 'convolution oracle')
    require(Fraction(*rayleigh([1])) == Fraction(1,2), 'constant Rayleigh oracle')
    require(Fraction(*rayleigh([1,2])) == Fraction(39,70), 'linear Rayleigh oracle')
    c=[1]
    for i in range(STEPS):
        c=primitive(image(c))
        if i+1 == STEPS//2:
            ray_num, ray_den = rayleigh(c)
    q=image(c)
    e=elevate3(c)
    require(min(q)>0 and min(e)>0, 'nonpositive final image')
    scale=10**DIGITS
    lows=[scale*v//(2*w) for v,w in zip(q,e)]
    highs=[-((-scale*v)//(2*w)) for v,w in zip(q,e)]
    low,high=min(lows),max(highs)
    require(high-low==1, 'did not isolate adjacent decimal endpoints')
    lo,hi=Fraction(low,scale),Fraction(high,scale)
    verify_coefficients(c,q,lo,hi)
    require(ray_num*lo.denominator >= ray_den*lo.numerator, 'exact Rayleigh lower bound failed')
    # Negative controls: moving either endpoint inward by one last-place
    # unit must invalidate the corresponding Bernstein inequality.
    require(any(v*hi.denominator < 2*w*hi.numerator for v,w in zip(q,e)), 'inward lower endpoint unexpectedly passes')
    require(any(v*lo.denominator > 2*w*lo.numerator for v,w in zip(q,e)), 'inward upper endpoint unexpectedly passes')
    return low,high

def as_decimal(x):
    q,r=divmod(x,10**DIGITS)
    return str(q)+'.'+str(r).zfill(DIGITS)

if __name__=='__main__':
    low,high=certificate()
    print(json.dumps({'interval':[as_decimal(low),as_decimal(high)]}))
