from flint import acb,arb,ctx
from fractions import Fraction as Q
from pathlib import Path
import json
from band import verify
from physical import check,real,prob


def deform(seq,t,rates):
    y,z=acb(1),acb(0)
    for j,d in seq:
        v=1+arb(j)/3
        h=t*4/5
        g=v-3*t/5
        w=(h*h+g*g).sqrt()
        sn,cs=(rates[j]*d).sin_cos()
        u=acb(0,-sn/w)
        y,z=cs*y+u*(g*y+h*z),cs*z+u*(h*y-g*z)
    return z.real*z.real+z.imag*z.imag


def lifts():
    ctx.prec=500
    s=arb(4)/5
    c=-arb(3)/5
    step=arb('1e-36')
    seq=[(j,arb(d)/29) for j,d in [(0,3),(2,1),(3,8),(0,7),(1,4),(2,6)]]
    for mask in range(1,16):
        rates=[(arb(j*3+2)/5 if mask>>j&1 else arb(0)) for j in range(4)]
        A=sum(rates[j]*d for j,d in seq)
        q=arb(0)
        L=K=acb(0)
        for j,d in seq:
            v=1+arb(j)/3
            a=rates[j]*d
            integral=a.sin()*acb(0,A-2*q-a).exp()
            L+=v*integral
            K+=integral/v
            q+=a
        p=deform(seq,1/step,rates)
        assert abs((p-(s*A.sin())**2)/step+2*s*s*c*A.sin()*L.real)<arb('1e-31')
        assert abs(deform(seq,step,rates)/step**2-(s*abs(K))**2)<arb('1e-31')
        assert deform(seq,arb(7)/5,rates).overlaps(deform(seq[::-1],arb(7)/5,rates))
    print('15 deletion masks, both limits and reversal checked')


def negative():
    d=json.loads(Path('sample.json').read_text())
    assert check(d)[1]
    for key,val in [('left',[]),('right',[['1','3']]),('left',[['1/2','1']]),
                    ('right',[['1/4','1'],['1/4','2'],['1/2','1']]),
                    ('t','0'),('radius','-1'),('bits',True),('left',[['0','1'],['1','2']])]:
        try:
            check({**d,key:val})
        except ValueError:
            continue
        raise AssertionError('invalid input accepted')
    assert not check({**d,'left':d['right']})[1]
    assert not check({**d,'left':d['right'][::-1]})[1]
    assert not check({**d,'radius':'1/10'})[1]
    print('8 bad inputs rejected, equality, reversal and wide balls inconclusive')


if __name__=='__main__':
    lifts()
    negative()
    d,pt,u=verify('pair.txt')
    assert d>Q(35,10000)
    assert pt>arb('1.16e-44') and u<arb('1.77e-44')
