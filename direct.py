"""Independent enumeration using the physical spectrum at t=3/2."""
from flint import arb,acb,ctx


def run(n):
    matrices=[]
    for j in range(4):
        # Exponentiate by FLINT's general complex matrix exponential.
        from flint import acb_mat
        z=acb(0,-(arb(1)+arb(j)/3-arb(9)/10)/n)
        x=acb(0,-arb(6)/(5*n))
        m=acb_mat([[z,x],[x,-z]]).exp()
        matrices.append((m[0,0],m[0,1],m[1,0],m[1,1]))
    vals={}
    def visit(w,y,z):
        if len(w)==n:
            p=z.real*z.real+z.imag*z.imag
            key=min(w,w[::-1])
            if key in vals:
                assert p.overlaps(vals[key])
            else:
                vals[key]=p
            return
        for j,(a,b,c,d) in enumerate(matrices):
            visit(w+str(j),a*y+b*z,c*y+d*z)
    visit('',acb(1),acb(0))
    ps=sorted(vals.values(),key=lambda a:float(a.mid()))
    gap=arb(1)
    for a,b in zip(ps,ps[1:]):
        assert a<b
        gap=gap.min(b-a)
    assert 2*len(vals)==4**n+4**((n+1)//2)
    print(n,len(vals),gap.str(8))


if __name__=='__main__':
    ctx.prec=200
    for n in range(1,9):
        run(n)
