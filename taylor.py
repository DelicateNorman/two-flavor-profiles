"""Independent calculation by real symmetric products and a Taylor bound."""
from math import factorial
from flint import arb,arb_series,ctx
from band import read,ball,amplitude


def response(p,t):
    # Vacuum term t*(4X-3Z)/5, material term vZ.
    a,x,z=arb(1),arb(0),arb(0)
    for v in p:
        h=4*t/5
        g=ball(v)-3*t/5
        w=(h*h+g*g).sqrt()
        u=h/w
        l=g/w
        angle=w/len(p)
        sn,cs=angle.sin(),angle.cos()
        y=u*x+l*z
        b=sn*a+(cs-1)*y
        a,x,z=cs*a-sn*y,x+u*b,z+l*b
    return x


def verify(path='pair.txt'):
    p,q=read(path)
    n=38
    ctx.prec=490
    ctx.cap=n
    t=arb_series([arb(3)/2,1],prec=n)
    f=response(p,t)-response(q,t)
    assert f.prec==n
    error=arb(2)/(2**n*factorial(n))
    count=256
    bounds=arb(0)
    for m in range(count):
        h=arb(1)/(2*count)
        a=h*(2*m+1-count)
        # Horner shift into local coordinates y in [-1,1].
        c=[f[n-1]]
        for j in range(n-2,-1,-1):
            c=[f[j]+a*c[0]]+[a*v+h*u for u,v in zip(c,c[1:])]+[h*c[-1]]
        bounds=bounds.max(sum(abs(z) for z in c))
    assert 2*(bounds+error)<arb('2.46e-44')
    print('Taylor',bounds.str(12),'tail',error.str(12),'upper',(2*(bounds+error)).str(12))
    for x in [1,arb(3)/2,2]:
        x=arb(x)
        for a in p,q:
            d=response(a,x)-amplitude(a,x)
            assert d.contains(0) and abs(d)<arb('1e-95')
    return f

if __name__=='__main__':
    verify()
