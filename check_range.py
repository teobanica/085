"""Different bases, order eight. Exact subdivision in four variables.
Python 3, SymPy and NumPy. Arrays contain arbitrary-precision integers.
"""
from functools import lru_cache
from itertools import product
from math import comb

import numpy as np
from sympy import Poly, symbols

q, t, r, w = symbols("q t r w")


def equations():
    U = 1+(1+q)*t
    V = (1+q)*(1+q+q**2)*t + 3*q**2+4*q+2
    W = (1+q)*((1+q)**2*(1+q**2)*(1+q+q**2)*t**3
               + (7*q**5+17*q**4+23*q**3+21*q**2+12*q+4)*t**2
               + (q**5+9*q**4+14*q**3+16*q**2+10*q+4)*t
               + q**4+2*q**3+7*q**2+6*q+2)
    def J(n):
        return sum(r**i for i in range(n))
    def L(n):
        return r**n+J(n)*w
    F = J(3)*L(1)*(L(2)*U-r*t)*U-L(5)*t*V
    G = (J(3)*L(1)*L(7)*W-(1+r)**2*(1+r*r)*L(2)*L(4)*t*V**2
         + r*(1+r*r)*J(3)*L(2)*L(1)**2*U**2*V)
    return F,G


def apply(a, j, m):
    """Apply the integer matrix m on axis j."""
    v = np.moveaxis(a,j,0)
    return np.moveaxis((m @ v.reshape(v.shape[0],-1)).reshape(v.shape),0,j)


def coefficients(p, top, den, deg):
    """Unnormalized Bernstein coefficients in q,t/(top/den),r,w/(1+w).
    Clear (1-v)^deg[3] for v=w/(1+w), and den^deg[1].
    """
    poly = Poly(p,q,t,r,w)
    assert all(x<=d for x,d in zip(poly.degree_list(),deg))
    a = np.zeros(tuple(d+1 for d in deg),dtype=object)
    for k,c in poly.terms():
        a[k] = int(c)*top**k[1]*den**(deg[1]-k[1])
    for j,d in enumerate(deg[:3]):
        m = [[comb(d-i,k-i) if k>=i else 0 for i in range(d+1)] for k in range(d+1)]
        a = apply(a,j,np.array(m,dtype=object))
    return a


@lru_cache(None)
def matrices(d):
    # For the left child substitute x/2 and multiply by 2^d.
    m = np.array([[comb(d-i,j-i)*2**(d-j) if i<=j else 0
                   for i in range(d+1)] for j in range(d+1)],dtype=object)
    return m, m[::-1,::-1].copy()


def separates(f,g):
    # Seek s*g + lambda*f > 0 at all nonzero pairs.
    # Compare strict lower and upper bounds by cross multiplication.
    for s in (1,-1):
        a,b,c,d = -1,0,1,0   # a/b=-infinity and c/d=+infinity
        for x,y in zip(f.flat,g.flat):
            y *= s
            if x>0:
                if -y*b>x*a:
                    a,b = -y,x
            elif x<0:
                if y*d < -x*c:
                    c,d = y,-x
            elif y<0:
                break
            if (b or d) and a*d>=c*b:
                break
        else:
            return True
    return False


def certify(f,g,depth=0,edges=((True,True),)*4):
    # Split w and r at least once. Each admissible point of a leaf is
    # supported by a basis function for at least one admissible vertex.
    if depth>=2 and separates(f,g):
        for v in product((0,-1),repeat=4):
            if edges[2][v[2]] or edges[3][v[3]]:
                continue   # r or w/(1+w) is 0 or 1
            assert f[v] or g[v]
        return 1,depth
    assert depth < 40, "unresolved box"
    j = (3,2,0,1)[depth%4]
    leaves,level = 0,0
    for side,m in enumerate(matrices(f.shape[j]-1)):
        child = list(edges)
        child[j] = (edges[j][0],False) if side==0 else (False,edges[j][1])
        n,d = certify(apply(f,j,m),apply(g,j,m),depth+1,child)
        leaves,level = leaves+n,max(d,level)
    return leaves,level


def identities():
    """Relate both cleared equations to actual moments and AW coefficients."""
    from sympy import Matrix, cancel, solve
    from check_aw import moment, aw, P, C, D
    m = [moment(n) for n in range(9)]
    H = [Matrix(n,n,lambda i,j:m[i+j]).det(method='domain-ge') for n in range(6)]
    b = [None]+[cancel(H[n+1]*H[n-1]/H[n]**2) for n in range(1,5)]
    # Parameter w=(1-r)/(1-P).
    B = [None]+[cancel(aw(n).subs({q:r,P:1-(1-r)/w})) for n in range(1,5)]
    sol = solve([B[j]-b[j] for j in (1,2)],(C,D),dict=True)[0]
    def J(n):
        return sum(r**i for i in range(n))
    def L(n):
        return r**n+J(n)*w
    F,G = equations()
    assert cancel(F - L(5)*b[2]*(B[3].subs(sol)-b[3])) == 0
    k = J(3)*L(1)*L(7)
    a = (1+r)**2*(1+r*r)*L(2)*L(4)
    d = r*(1+r*r)*J(3)*L(2)*L(1)**2
    assert cancel(k*B[4]-a*B[3]+d*B[2]) == 0
    V = (1+q)*(1+q+q**2)*t + 3*q**2+4*q+2
    assert cancel(G-b[2]*V*(k*b[4]-a*b[3]+d*b[2])) == 0
    print("Both cleared equations verified.")


def time_seven():
    """A positive root w(r) of F has G changing sign along it."""
    from sympy import Rational as R
    f,g = (p.subs({q:R(2,5),t:7}) for p in equations())
    def positive(p,v,a,b):
        u = Poly(p,v).transform(Poly(a+b*v,v),Poly(1+v,v))
        assert min(u.all_coeffs())>0
    lo,hi = R(508,1000),R(510,1000)
    positive(Poly(f,w).LC(),r,lo,hi)
    positive(-f.subs(w,R(475,1000)),r,lo,hi)
    positive(f.subs(w,R(478,1000)),r,lo,hi)
    for s,k,sgn in [(lo,47743,1),(hi,47518,-1)]:
        a,b = R(k,10**5),R(k+1,10**5)
        assert f.subs({r:s,w:a}) < 0 < f.subs({r:s,w:b})
        positive(sgn*g.subs(r,s),w,a,b)
    # P = 1-(1-r)/w,  C = (U L3 - r(1+r)t)/(1-r^2).
    low,high = R(475,1000),R(478,1000)
    assert -R(1,20)<1-(1-lo)/low<1-(1-hi)/high<0
    def L3(x,y):
        return x**3+(1+x+x**2)*y
    assert (R(54,5)*L3(lo,low)-hi*(1+hi)*7)/(1-lo**2)>6
    assert (R(54,5)*L3(hi,high)-lo*(1+lo)*7)/(1-hi**2)<8
    # D/C=7(1-Pr)/C-1-P
    assert R(7,8)-1 > -R(1,3)
    assert 7*(1+hi/20)/6-1+R(1,20) < R(1,3)
    print("A different base matching through order eight exists at t=7.")


def character_range(F,G):
    """Two direct coefficient expansions for the character range 0<t<=1."""
    J3 = 1+r+r**2
    L7 = r**7 + w*sum(r**i for i in range(7))
    V = (1+q)*(1+q+q**2)*t + 3*q**2+4*q+2
    # In the last variable these are still ordinary power coefficients in w.
    a = coefficients(G+r*J3*L7*V*F,1,1,(7,3,15,3))
    # Clear 2^3 (1+u)^3 for w=u/(2+2u), and 2^3 for w=(1+u)/2.
    left = [[2**(3-i)*comb(3-i,j-i) if i<=j else 0 for i in range(4)]
            for j in range(4)]
    right = [[2**(3-i)*comb(i,j) for i in range(4)] for j in range(4)]
    for m,n,k in [(left,1856,2),(right,2016,0)]:
        a1 = apply(a,3,np.array(m,dtype=object))
        assert a1.min() >= 0 and np.count_nonzero(a1)==n
        # The indicated monomial also proves strict positivity when
        # q and/or t is an endpoint, and at u=0 in the second chart.
        assert all(a1[i,j,0,k]>0 for i in (0,7) for j in (0,3))
    print("Two direct sign checks for the entire character range passed.")


def main():
    identities()
    time_seven()
    F,G = equations()
    character_range(F,G)
    # Multiplication by r L_7 is strictly positive in the domain.
    F *= r*(r**7+sum(r**i for i in range(7))*w)
    deg = (7,3,14,3)
    f,g = (coefficients(p,69,10,deg) for p in (F,G))
    assert type(f.flat[0]) is int and type(g.flat[0]) is int
    result = certify(f,g)
    assert result == (724,30)
    print('Leaves and maximum depth:',result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
