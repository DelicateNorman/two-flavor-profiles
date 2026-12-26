"""Bounds on genuine spectra and local exclusion of equal-spectrum pairs."""
from fractions import Fraction as Q
from flint import arb,acb,ctx
import json,sys
from pathlib import Path


def require(v):
    if not v:
        raise ValueError('invalid profile or certificate')


def rational(s):
    require(type(s) is str)
    return Q(s)


def parse(rows):
    require(type(rows) is list and len(rows)>0)
    out=[]
    for row in rows:
        require(type(row) is list and len(row)==2)
        d,v=map(rational,row)
        require(d>0 and 1<=v<=2)
        out.append((d,v))
    require(sum(d for d,v in out)==1)
    require(sum(abs(x[1]-y[1])for x,y in zip(out,out[1:]))<=1)
    return out


def real(x):
    return arb(x.numerator)/x.denominator


def prob(stack,t):
    a,b=acb(1),acb(0)
    h=4*t/5
    for l,v in stack:
        z=real(v)-3*t/5
        w=(h*h+z*z).sqrt()
        sn,cs=(w*real(l)).sin_cos()
        r=acb(0,-sn/w)
        a,b=cs*a+r*(z*a+h*b),cs*b+r*(h*a-z*b)
    return b.real*b.real+b.imag*b.imag


def check(spec):
    require(type(spec) is dict and set(spec)=={'left','right','t','radius','bits'})
    v,w=parse(spec['left']),parse(spec['right'])
    t,r=map(rational,[spec['t'],spec['radius']])
    prec=spec['bits']
    require(type(prec) is int and prec>=96 and 1<=t<=2 and r>=0)
    with ctx.workprec(prec):
        gap=abs(prob(v,real(t))-prob(w,real(t)))
        require(gap.is_finite())
        # The same L1 radius is applied to each profile.
        return gap,bool(gap>4*real(r))


if __name__=='__main__':
    g,ok=check(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'sample.json').read_text()))
    print('center gap',g.str(15))
    print('equal spectra excluded throughout the two balls' if ok else 'inconclusive')
