"""Rational certificate for the fourth-step Cesaro threshold.
No third-party modules, input files, floating point tests or network access.
Run with Python 3.10+ without -O. The CSV records counts, not proof axioms.
All decisions use integers. Real intervals are scaled by 10^42 and rounded
outwards at every operation. Complex rectangles use two real intervals.
"""
from math import comb, factorial
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import csv

if not __debug__:
    raise SystemExit("Run without -O. Assertions are part of the certificate.")
S=10**42


def interval(l,h):
    assert l<=h and type(l) is int and type(h) is int
    a=object.__new__(I)
    a.l=l
    a.h=h
    return a


def r(v):
    if isinstance(v,I):
        return v
    assert type(v) in (int,str,F)
    v=F(v)*S
    return interval(v.numerator//v.denominator, -((-v.numerator)//v.denominator))


def span(l,h):
    return interval(r(l).l,r(h).h)


def maxabs(z):
    return max(abs(z.l),abs(z.h))


def inside(x,y):
    return y.l<x.l<=x.h<y.h


def positive(x):
    assert x.l>0,x


class I:
    __slots__=('l','h')
    def __repr__(self):
        # Only for diagnostics. Exact endpoints use the common scale S.
        return f'[{self.l},{self.h}]/{S}'
    def __neg__(self):
        return interval(-self.h,-self.l)
    def __add__(a,b):
        if isinstance(b,C):return NotImplemented
        b=r(b)
        return interval(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __sub__(a,b):
        if isinstance(b,C):return NotImplemented
        return a+(-r(b))
    def __rsub__(a,b):
        return r(b)+(-a)
    def __mul__(a,b):
        if isinstance(b,C):return NotImplemented
        b=r(b)
        q=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h]
        return interval(min(q)//S,-((-max(q))//S))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=r(b)
        assert b.h<0 or b.l>0
        q=[(x*S,y) for x in (a.l,a.h) for y in (b.l,b.h)]
        return interval(min(u//v for u,v in q),max(-((-u)//v) for u,v in q))
    def __rtruediv__(a,b):
        return r(b)/a


class C:
    __slots__=('x','y')
    def __init__(self,x=0,y=0):
        self.x,self.y=r(x),r(y)
    def conj(self):return C(self.x,-self.y)
    def i(self):return C(-self.y,self.x)
    def __add__(a,b):
        if not isinstance(b,C):b=C(b)
        return C(a.x+b.x,a.y+b.y)
    __radd__=__add__
    def __neg__(a):return C(-a.x,-a.y)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,C):return C(a.x*b,a.y*b)
        return C(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x)
    __rmul__=__mul__
    def __truediv__(a,b):
        if isinstance(b,C):
            return (a*b.conj())/(b.x*b.x+b.y*b.y)
        return C(a.x/b,a.y/b)
    def __pow__(a,k):
        assert type(k) is int and k>=0
        z=C(1)
        for _ in range(k):z=z*a
        return z


def R(x):
    return C(1-x*x,2*x)/(1+x*x)


def polyprod(*terms):
    p=[r(1)]
    for g in terms:
        q=[r(0)]*(len(p)+len(g)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(g):
                q[i+j]=q[i+j]+x*y
        p=q
    return p


def coefficients(d):
    """Compute the coefficients after clearing H=60(d+1)prod_i(d+c+i).
    Rows are powers of the shifted variable X (parameter d+X).
    Directly use B_{n-k}/(k B_n), including B_0=1 separately.
    """
    c=r('0.36')
    def one(n,k):
        if k>n:return [r(0)]*5
        # For k<n the denominator has factors d+c+i, i=n-k,...,n-1.
        # For k=n the denominator includes d+1 and i=1,...,n-1.
        assert 60%k==0
        scalar=r(60//k)*(c+n-k)
        for i in range(n-k+1,n):
            scalar=scalar*(c+i)
        factors=[[scalar]]
        if k<n:factors.append([d+1,r(1)])
        for i in range(1,5):
            if not (max(1,n-k)<=i<n):
                factors.append([d+c+i,r(1)])
        p=polyprod(*factors)
        assert len(p)<=5
        return p+[r(0)]*(5-len(p))
    def rows(n):
        return list(zip(*(one(n,k) for k in range(1,6))))
    return rows(4),rows(5)


def ev(p,z,moment=0):
    return sum((c*(k**moment)*(z**k) for k,c in enumerate(p,1)),C())


def deriv(p,z):
    return sum((k*c*(z**(k-1)) for k,c in enumerate(p,1)),C())


def contact(x):
    d,t,u=x
    z,w=R(t),R(u)
    f,g=coefficients(d)
    E=ev(g[0],w)-ev(f[0],z)
    X,Y=ev(f[0],z,1),ev(g[0],w,1)
    tang=X*Y.conj()
    Ed=ev(g[1],w)-ev(f[1],z)
    Et=-X.i()*2/(1+t*t)
    Eu=Y.i()*2/(1+u*u)
    Jd=(ev(f[1],z,1)*Y.conj()+X*ev(g[1],w,1).conj()).y
    Jt=(ev(f[0],z,2)*Y.conj()).x*2/(1+t*t)
    Ju=-(X*ev(g[0],w,2).conj()).x*2/(1+u*u)
    return [E.x,E.y,tang.y],[[Ed.x,Et.x,Eu.x],[Ed.y,Et.y,Eu.y],[Jd,Jt,Ju]],tang.x


def inv_center(M):
    # Exact rational inverse of the midpoints of the intervals, then enclosure.
    n=len(M)
    A=[[F(x.l+x.h,2*S) for x in row]+[F(i==j) for j in range(n)]
       for i,row in enumerate(M)]
    for k in range(n):
        assert A[k][k]
        A[k]=[v/A[k][k] for v in A[k]]
        for i in range(n):
            if i!=k:
                A[i]=[v-A[i][k]*w for v,w in zip(A[i],A[k])]
    return [[r(v) for v in row[n:]] for row in A]


def dot(row,col):
    return sum((x*y for x,y in zip(row,col)),r(0))


def enclose():
    x0=[r(v) for v in ('1.006712518117524','0.909085349541522','0.908321806609726')]
    h=r('1e-12')
    B=[x+span('-1e-12','1e-12') for x in x0]
    v,D,_=contact(x0)
    _,J,sign=contact(B)
    positive(sign)
    M=inv_center(D)
    for i,row in enumerate(M):
        norm=sum(maxabs(int(i==j)-dot(row,col)) for j,col in enumerate(zip(*J)))
        assert norm*100<S
        assert maxabs(dot(row,v))*100<h.l
    print("PASS: 3D contraction, center shift < 1/100 radius, norm < 1/100")
    # The root is a fixed point. Two interval mean-value enclosures suffice.
    for _ in range(2):
        mid=[interval((v.l+v.h)//2,(v.l+v.h)//2) for v in B]
        val=contact(mid)[0]
        jac=contact(B)[1]
        hdiff=[x-y for x,y in zip(B,mid)]
        new=[]
        for i,row in enumerate(M):
            err=[int(i==j)-dot(row,col) for j,col in enumerate(zip(*jac))]
            new.append(mid[i]-dot(row,val)+dot(err,hdiff))
        assert all(inside(x,y) for x,y in zip(new,B))
        B=new
    print("Root enclosures at 24 digits",[(v.l//10**18,-((-v.h)//10**18)) for v in B])
    return B


def low_side(B):
    """For 1<=delta<=sigma the inverse of F at fixed G(w*) moves outwards."""
    d,t,u=B
    z,w=R(t),R(u)
    f,g=coefficients(d)
    a=deriv(f[0],z)
    rad=r('0.0015')
    e=span('-0.0015','0.0015')
    Z=z+C(e,e)
    # Taylor coefficients in X=delta-sigma avoid cancellation in the shift.
    X=span(1-d,0)
    shift=sum(((ev(g[j],w)-ev(f[j],z))/a*
               interval(-(maxabs(X)**j//(S**(j-1))+1),maxabs(X)**j//(S**(j-1))+1)
               for j in range(1,5)),C())
    assert (maxabs(shift.x)+maxabs(shift.y))*4<3*rad.l
    A,J=coefficients(span(1,d))
    dd=deriv(A[0],Z)
    change=1-dd/a
    assert 4*(maxabs(change.x)+maxabs(change.y))<S
    speed=(Z.conj()*(ev(J[1],w)-ev(A[1],Z))*dd.conj()).x
    positive(speed)
    print("PASS: lower side, inverse shift < 3/4 radius, norm < 1/4, positive radial speed")

b=r('0.999')


def add(P,k,value):
    P[k]=P.get(k,r(0))+value


def multiplier(B):
    d,t,u=B
    f,g=coefficients(d)
    w=R(u)
    tau=R(t)*w.conj()
    D=[q-p*(tau**j) for j,(p,q) in enumerate(zip(f[0],g[0]),1)]
    V=sum(D,C())
    N=(1-b*w)*sum((-k*v*(w**k) for k,v in enumerate(D)),C())
    positive(N.x)
    positive(V.x)
    positive(tau.y)
    K=(4-3*tau.x)*(N.y*V.x/N.x-V.y)/tau.y
    assert inside(K,span(3369,3370)),K
    print("PASS: tangent multiplier 3369 < K < 3370")
    return K


def trig(B):
    K=multiplier(B)
    f,g=coefficients(B[0])
    L,V=[],[]
    for i in range(5):
        # D(Z,tau) = sum_{k=1}^5 (g_k - f_k tau^k) Z^{k-1}
        left,bar={},{}
        for k in range(1,6):
            for n,v in [(0,g[i][k-1]),(k,-f[i][k-1])]:
                add(left,(k-1,n),v)
                add(left,(k,n),-b*v)
                # Conjugate of (4-3*cos(arg tau))*D(1,tau)
                add(bar,-n,4*v)
                add(bar,-n-1,-r('1.5')*v)
                add(bar,-n+1,-r('1.5')*v)
        if i==0:
            add(bar,-1,K/2)
            add(bar,1,-K/2)
        L.append(left)
        V.append(bar)
    result=[{} for _ in range(9)]
    for i,left in enumerate(L):
        for j,bar in enumerate(V):
            for (m,n),v in left.items():
                for k,y in bar.items():
                    add(result[i+j],(m,n+k),v*y)
    return [{(m,n):v for (m,n),v in row.items() if maxabs(v)>0} for row in result]


# Local chart coordinates x=tan(arg Z/2), y=tan(arg tau/2).
XBOX=span('0.90830','0.90834')
YBOX=span('0.00040','0.00044')


def local_hessian(B,Q):
    _,t,u=B
    assert inside(u,XBOX) and inside((t-u)/(1+t*u),YBOX)
    z,tau=R(XBOX),R(YBOX)
    a,c,e=r(0),r(0),r(0)
    for (m,n),v in Q.items():
        q= -v*((z**m)*((tau if n>=0 else tau.conj())**abs(n))).x
        a+=m*m*q
        c+=m*n*q
        e+=n*n*q
    positive(a)
    positive(a*e-c*c)
    print("PASS: positive angular Hessian on contact rectangle")
    print("Hessian entry enclosures",[(u.l//S,-((-u.h)//S)) for u in (a,c,e)])

def to_bernstein(a):
    # Power basis to Bernstein basis on [0,1], scaled by m!.
    m=len(a)-1
    return [sum(a[l]*comb(j,l)*factorial(l)*factorial(m-l) for l in range(j+1))
            for j in range(m+1)]


@lru_cache(None)
def chart(D,k):
    # Real, imag of (1+x^2)^D R(x)^k in the Bernstein basis times (2D)!.
    m=abs(k)
    assert m<=D
    A=[0]*(2*D+1)
    H=[0]*(2*D+1)
    for i in range(2*m+1):
        for j in range(D-m+1):
            v=comb(2*m,i)*comb(D-m,j)*(-1)**(i//2)
            if i%2==0:A[i+2*j]+=v
            else:H[i+2*j]+=v*(-1 if k<0 else 1)
    return to_bernstein(A),to_bernstein(H)


def split1(a):
    # Dyadic de Casteljau split. Both halves scaled up by 2^degree.
    m=len(a)-1
    left,right=[],[]
    for j in range(m+1):
        left.append(a[0]<<(m-j))
        right.append(a[-1]<<(m-j))
        a=[x+y for x,y in zip(a,a[1:])]
    return left,right[::-1]


def add_lower(T,v,m):
    for i,z in enumerate(m):
        T[i]+=z*(v.l if z>=0 else v.h)


def derivative_check():
    # Strictly positive real part of the logarithmic target derivative
    # for all delta>=1, by powers of delta-1, both upper semicircle charts.
    _,G=coefficients(r(1))
    out=[]
    for l,p in enumerate(G):
        for s in (1,-1):
            T=[0]*9
            for j,v in enumerate(p):
                a,_=chart(4,s*j)
                add_lower(T,v,[(j+1)*(s**j)*x for x in a])
            stack=[(T,0)]
            count=maxdepth=0
            while stack:
                coeff,k=stack.pop()
                assert k<40
                if min(coeff)>0:
                    count+=1
                    maxdepth=max(maxdepth,k)
                else:
                    stack.extend((w,k+1) for w in split1(coeff))
            out.append(['target',l,s,0,0,count,0,maxdepth])
    print('PASS: Re G prime,',sum(q[-3] for q in out),'positive intervals')
    return out


@lru_cache(None)
def product_table(m,n):
    ax,bx=chart(5,m)
    ay,by=chart(5,n)
    return [ax[i]*ay[j]-bx[i]*by[j] for i in range(11) for j in range(11)]


def patch(Q,s,t,k):
    # Z=s R(s*x), tau=t R(k*y), x,y in [0,1].
    T=[0]*121
    for (m,n),v in Q.items():
        sign=s**m*t**abs(n)
        add_lower(T,sign*v,product_table(s*m,k*n))
    return [T[j:j+11] for j in range(0,121,11)]


def cut(L):
    a,b=zip(*(split1(row) for row in L))
    return list(zip(*a)),list(zip(*b))


def cover(T,local):
    # Start with lower bounds for the tensor Bernstein coefficients.
    # The split uses positive additions and identical scale factors.
    P=[(T,0,0,0)]
    accepted=inside_local=deepest=0
    while P:
        t,x,y,l=P.pop()
        deepest=max(deepest,l)
        if all(min(row)>0 for row in t):
            accepted+=1
            continue
        if (local and x*S>=XBOX.l*(1<<l) and (x+1)*S<=XBOX.h*(1<<l)
            and y*S>=YBOX.l*(1<<l) and (y+1)*S<=YBOX.h*(1<<l)):
            inside_local+=1
            continue
        assert l<36, (x,y,l,local)
        # First split the rows in y, transposing, then split in x and restore.
        for j,Ty in enumerate(cut(t)):
            for i,Tx in enumerate(cut(Ty)):
                P.append((Tx,2*x+i,2*y+j,l+1))
    return accepted,inside_local,deepest


def check():
    B=enclose()
    low_side(B)
    rows=derivative_check()
    W=trig(B)
    local_hessian(B,W[0])
    for l,Q in enumerate(W):
        for s in (1,-1):
            for t in (1,-1):
                for k in (1,-1):
                    P=patch(Q,s,t,k)
                    n,r0,h=cover(P,(l,s,t,k)==(0,1,1,1))
                    rows.append(['angular',l,s,t,k,n,r0,h])
        last=rows[-8:]
        print(f'PASS: P{l},',sum(row[-3] for row in last),'positive leaves,',
              sum(row[-2] for row in last),'local leaves, depth',
              max(row[-1] for row in last))
    assert len(rows)==82
    return rows


if __name__=='__main__':
    rows=check()
    with Path(__file__).with_name('cesaro_fourth.csv').open('w',encoding='utf8',newline='') as out:
        w=csv.writer(out)
        w.writerow(['test','power','s','t','k','positive_leaves','local_leaves','max_depth'])
        w.writerows(rows)
    print('All rational certificate checks passed.')

