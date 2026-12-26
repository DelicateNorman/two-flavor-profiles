"""Integer diagnostics for free phases on equal cells of four heights."""

# t=7/5, material heights (3+j)/3. Multiply H by 75.
D=(97,103,197,227)
Z=(12,37,62,87)
X=84


def step(q,j):
    a,b,c,d=q
    g=D[j]
    z=Z[j]
    return (g*a-X*b-z*d,g*b+X*a-z*c,g*c+z*b-X*d,g*d+z*a+X*c)


def checks(n):
    seen=set()
    def visit(q,left,h,word,rev,power):
        if left==0:
            if word>rev:
                return
            key=(h,q[1]**2+q[2]**2)
            if key in seen:
                raise AssertionError('inconclusive phase selection')
            seen.add(key)
            return
        for j in range(4):
            visit(step(q,j),left-1,h+(1<<(4*j)),4*word+j,rev+j*power,4*power)
    visit((1,0,0,0),n,0,0,0,1)
    assert 2*len(seen)==4**n+4**((n+1)//2)
    print(n,4**n,len(seen))


if __name__=='__main__':
    for n in range(1,11):
        checks(n)
