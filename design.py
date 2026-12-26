import mpmath as m
import sys,random
n=int(sys.argv[1])
a=int(sys.argv[2]) if len(sys.argv)>2 else 123
m.mp.dps=180
R=m.mpf
s=R(4)/5
c=-R(3)/5
N=2*n
d=R(1)/(2*N)
rng=random.Random(a)
p0=m.matrix([R(3)/2+R(rng.randrange(-1000,1001))/(4000*N) for _ in range(N)])
# sandwich a symmetric product with one mirror pair
def run(p,t):
    A,x,z=R(1),R(0),R(0)
    steps=[]
    for v in p:
        H=t*s
        Z=t*c+v
        k=m.sqrt(H*H+Z*Z)
        u=H/k
        w=Z/k
        h=2*d*k
        C=m.cos(h)
        S=m.sin(h)
        y=u*x+w*z
        B=S*A+(C-1)*y
        du=-u*w/k
        dw=u*u/k
        dy=du*x+dw*z
        D=2*d*w
        db=D*(C*A-S*y)+(C-1)*dy
        steps.append((u,w,C,S,-D*(S*A+C*y)-S*dy,du*B+u*db,dw*B+w*db))
        A,x,z=C*A-S*y,x+u*B,z+w*B
    a,b,e=R(0),R(1),R(0)
    deriv=[]
    for u,w,C,S,da,dx,dz in steps[::-1]:
        deriv.append(a*da+b*dx+e*dz)
        y=u*b+w*e
        B=-a*S+(C-1)*y
        a,b,e=C*a+S*y,b+u*B,e+w*B
    return x,deriv[::-1]
ts=[R(3)/2+m.cos(m.pi*(2*i+1)/(2*n))/2 for i in range(n)]
def allx(p):
    y=[run(p,t) for t in ts]
    return m.matrix([v for v,r in y]),m.matrix([r for v,r in y])
def tv(p):
    return 2*sum(abs(p[j]-p[j-1]) for j in range(1,len(p)))
base,J=allx(p0)
def solve(A,b):
    return A.T*m.lu_solve(A*A.T,b)
u=m.matrix([rng.randrange(-20,21) for _ in range(N)])
u-=solve(J,J*u)
u=u/m.norm(u,1)*N
print('null',m.nstr(m.norm(J*u),3),float(tv(p0)),flush=True)
q=p0.copy()
for j in range(1,17):
    q+=u*R('.001')
    for it in range(9):
        v,A=allx(q)
        delta=solve(A,v-base)
        q-=delta
        if m.norm(delta)<R('1e-35'):break
    print(j,it,float(tv(q)),float(m.norm(q-p0,1)/N),float(m.norm(delta)),flush=True)
    if m.norm(delta)>R('1e-28') or tv(q)>1:break
    open(f'ex{n}_{a}.txt','w').write('\n'.join(' '.join(m.nstr(i,75) for i in L) for L in (p0,q))+'\n')
