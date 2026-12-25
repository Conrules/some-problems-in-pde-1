"""Independent reconstruction of the principal positivity checks for the fourth step.

Unlike cesaro_fourth.py this file uses direct B_m recurrence at five different
parameters and polynomial interpolation. It evaluates the defining formula
on a rational grid before inverting two Bernstein evaluation matrices. All
four pairs of full half-circle charts are checked. No numerical sampling
assumption is made. These 11x11 values determine degree-(10,10) polynomials.

Only the small root box, the value of K and the contact-neighborhood Hessian
come from the first check. This cross-check is not needed for that proof.
"""
from fractions import Fraction as Fr
from math import comb,lcm
from pathlib import Path
import csv
import cesaro_fourth as orig

if not __debug__:
    raise SystemExit("Assertions must be enabled.")
D=10
T=10**28


def inverse(A):
    n=len(A)
    M=[[Fr(x) for x in row]+[Fr(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        M[i]=[v/M[i][i] for v in M[i]]
        for j in range(n):
            if j!=i:M[j]=[v-M[j][i]*u for v,u in zip(M[j],M[i])]
    return [row[n:] for row in M]


def weights(n,d):
    # Direct definition of the means, at the rational parameter d.
    c=Fr(9,25)
    B=[Fr(1),(1+d)/c]
    for j in range(2,n+1):
        B.append(B[-1]*(c+d+j-1)/(c+j-1))
    H=60*(d+1)
    for j in range(1,5):H*=d+c+j
    return [H*B[n-j]/(j*B[n]) if j<=n else Fr(0) for j in range(1,6)]


def independently_shift(n,d,K):
    nodes=range(1,6)
    V=inverse([[Fr(x)**j for j in range(5)] for x in nodes])
    w=[weights(n,x) for x in nodes]
    polys=[[sum(a*b for a,b in zip(row,col)) for col in zip(*w)] for row in V]
    assert min(min(row) for row in polys)>=0
    for x in [Fr(1,3),Fr(9,4),Fr(120)]:
        assert [sum(c*x**j for j,c in enumerate(col)) for col in zip(*polys)]==weights(n,x)
    def at(x):
        return [[sum(col[j]*comb(j,m)*x**(j-m) for j in range(m,5))
                 for col in zip(*polys)] for m in range(5)]
    lo,hi=at(Fr(d.l,orig.S)),at(Fr(d.h,orig.S))
    assert max(max(row) for row in hi)<100000
    def scaled(m,M):
        value=int((m+M)*T/2)
        assert max(abs(value-T*m),abs(value-T*M))<=T//10**23
        return value
    F=[[scaled(a,b) for a,b in zip(row,col)] for row,col in zip(lo,hi)]
    kappa=scaled(Fr(K.l,orig.S),Fr(K.h,orig.S))
    assert abs(kappa)<4000*T
    return F,kappa


def mul(x,y):
    return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def data(x,sign):
    # A unit complex number +/- R(x/5), and powers as Gaussian integers.
    denom=25+x*x
    a=[(1,0)]
    for k in range(5):
        a.append(mul(a[-1],(sign*(25-x*x),sign*10*x)))
    return denom,a


def sample(Z,Y,f,g,K):
    # L, V use common denominator factors 1000*T*A^5*B^4 and T*B^5.
    A,z=Z
    B,y=Y
    L,V=[],[]
    s=(1000*A-999*z[1][0],-999*z[1][1])
    for j in range(5):
        rx=ry=dx=dy=0
        for k in range(1,6):
            t=f[j][k-1]*B**(4-k) if k<=4 else 0
            p=g[j][k-1]*B**4-t*y[k][0]
            q=-t*y[k][1]
            u,v=mul((p,q),z[k-1])
            rx+=u*A**(5-k)
            ry+=v*A**(5-k)
            dx+=p
            dy+=q
        L.append(mul((rx,ry),s))
        fac=4*B-3*y[1][0]
        V.append((fac*dx,fac*dy+(K*y[1][1]*B**4 if j==0 else 0)))
    P=[0]*9
    for i,(a,b) in enumerate(L):
        for j,(x,y0) in enumerate(V):
            P[i+j]+=a*x+b*y0
    assert all(v%B**4==0 for v in P)
    return [v//B**4 for v in P]


def bernstein_matrix():
    A=[[comb(D,k)*i**k*(D-i)**(D-k) for k in range(D+1)] for i in range(D+1)]
    inv=inverse(A)
    scale=lcm(*(v.denominator for row in inv for v in row))
    W=[[int(v*scale) for v in row] for row in inv]
    assert all(sum(a*b for a,b in zip(W[i],col))==scale*int(i==j)
             for i in range(D+1) for j,col in enumerate(zip(*A)))
    return W


def apply(M,C):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*C)] for row in M]


def lower(M,grid,j):
    # Each input coefficient changes by <=1e-23. On the torus the coefficient
    # changes in L,V are <=2e-22, 7.1e-22 respectively, and their moduli are
    # below 2.1e6 and 7.1e6. A sum of at most five products therefore changes
    # by <1e-13. Propagate a uniform grid bound through both inverse matrices.
    A=[[v[j] for v in row] for row in grid]
    B=apply(M,list(zip(*apply(M,A))))
    norm=[sum(map(abs,row)) for row in M]
    eps=1000*T*T*50**10//10**13
    # The second application transposed the axes.
    return [[B[y][x]-eps*norm[x]*norm[y] for y in range(11)] for x in range(11)]


# Exact Bernstein restriction matrices on the left and right halves,
# scaled by 2^10. This approach does not use de Casteljau recursion.
LEFT=[[comb(i,j)*2**(D-i) if j<=i else 0 for j in range(D+1)] for i in range(D+1)]
RIGHT=[row[::-1] for row in LEFT[::-1]]
CUT=[LEFT,RIGHT]


def verify(P,local):
    # Subdivide one axis at a time, using signed chart coordinates on [-1,1].
    todo=[(P,-1,-1,1,1)]
    pos=near=height=0
    while todo:
        A,x,y,X,Y=todo.pop()
        height=max(height,X.bit_length()-1,Y.bit_length()-1)
        if min(map(min,A))>0:
            pos+=1
            continue
        if local and any(90830*X<=100000*u and 100000*(u+2)<=90834*X and
                         40*Y<=100000*v and 100000*(v+2)<=44*Y
                         for u,v in [(x,y),(-x-2,-y-2)]):
            near+=1
            continue
        assert max(X,Y)<2**32,(x,y,X,Y,local)
        if X<=Y:
            for l,W in enumerate(CUT):
                todo.append((apply(W,A),2*x+2*l,y,2*X,Y))
        else:
            for l,W in enumerate(CUT):
                todo.append((list(zip(*apply(W,list(zip(*A))))),x,2*y+2*l,X,2*Y))
    return pos,near,height


def run():
    root=orig.enclose()
    K=orig.multiplier(root)
    f,k=independently_shift(4,root[0],K)
    g,k2=independently_shift(5,root[0],K)
    assert k==k2
    W=bernstein_matrix()
    answers=[]
    for a in (1,-1):
        for b in (1,-1):
            grid=[[sample(data(x,a),data(y,b),f,g,k) for y in range(-5,6)]
                  for x in range(-5,6)]
            for m in range(9):
                P=lower(W,grid,m)
                answer=verify(P,m==0 and a==b==1)
                answers.append([a,b,m,*answer])
            print('Charts',a,b,answers[-9])
    assert len(answers)==36
    with Path(__file__).with_name('cesaro_recheck.csv').open('w',encoding='utf8',newline='') as f:
        out=csv.writer(f)
        out.writerow(['z_chart','tau_chart','power','positive_boxes','local_boxes','depth'])
        out.writerows(answers)
    print('Independent check passed:',sum(a[3] for a in answers),
          'positive and',sum(a[4] for a in answers),'local boxes.')


if __name__=='__main__':run()

