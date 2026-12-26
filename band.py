"""Certified upper bound for a pair of equal-cell palindromic spectra."""
from flint import arb, acb, ctx
from math import factorial
from pathlib import Path
from fractions import Fraction as Q
import sys


def ball(q):
    return arb(q.numerator)/q.denominator


def read(path):
    rows=Path(path).read_text().splitlines()
    if len(rows)!=2:
        raise ValueError('need two rows of half profiles')
    a,b=[[Q(x) for x in r.split()] for r in rows]
    if not a or len(a)!=len(b):
        raise ValueError('positive and equal cell counts required')
    for p in a,b:
        if min(p)<1 or max(p)>2:
            raise ValueError('outside [1,2]')
        if 2*sum(abs(s-t)for s,t in zip(p,p[1:]))>1:
            raise ValueError('variation above one')
    return a,b


def amplitude(p,t):
    # Input is the half-profile in order from the center to the inlet.
    # Direct complex multiplication in the flavor basis.
    y=acb(1)
    w=acb(0)
    h=4*t/5
    for v in p[::-1]+p:
        z=ball(v)-3*t/5
        m=(h*h+z*z).sqrt()
        sn,cs=(m/(2*len(p))).sin_cos()
        r=acb(0,-sn/m)
        y,w=cs*y+r*(z*y+h*w),cs*w+r*(h*y-z*w)
    assert w.real.contains(0)
    return -w.imag


def interpolate(a,b,n):
    angles=[arb.pi()*(2*j+1)/(2*n) for j in range(n)]
    points=[(3+t.cos())/2 for t in angles]
    gap=[amplitude(a,t)-amplitude(b,t) for t in points]
    coeff=[2*sum(v*(t*l).cos() for t,v in zip(angles,gap))/n for l in range(n)]
    coeff[0]/=2
    count=8192
    mesh=arb.pi()/count
    peak=arb(0)
    for i in range(count+1):
        # Clenshaw evaluation of sum c_l cos(l theta).
        x=(i*mesh).cos()
        u=v=arb(0)
        for z in coeff[:0:-1]:
            u,v=2*x*u-v+z,u
        peak=peak.max(abs(x*u-v+coeff[0]))
    # The angular derivative vanishes at extrema including the endpoints.
    curvature=sum(j*j*abs(u) for j,u in enumerate(coeff))
    return 2*(peak+curvature*mesh*mesh/8+arb(4)/(4**n*factorial(n)))


def verify(path):
    a,b=read(path)
    dist=sum(abs(x-y) for x,y in zip(a,b))/len(a)
    ctx.prec=340
    print(len(a)*2,'cells, L1',ball(dist).str(15))
    q=arb(3)/2
    pt=abs(amplitude(a,q)**2-amplitude(b,q)**2)
    print('probability difference at 3/2',pt.str(15))
    upper=interpolate(a,b,42)
    print('Chebyshev probability upper bound',upper.str(12))
    return dist,pt,upper


if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else 'pair.txt')
