"""Rigorous different-base match through order 13, separated at order 14.
Run with Python 3 (no dependencies). All endpoints are integers in units 10^-60.
"""
from fractions import Fraction


S = 10**60


class I:
    """Closed intervals with outward rounding. Inputs are scaled endpoints."""

    def __init__(self, lo, hi=None):
        self.lo, self.hi = lo, (lo if hi is None else hi)

    def __add__(self, b):
        if type(b) is int:
            b = I(b*S)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if type(b) is int:
            b = I(b*S)
        p = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo*self.hi > 0
        return I(S*S//self.hi, -(-S*S//self.lo))

    def bound(self):
        return max(abs(self.lo), abs(self.hi))


class Jet:
    """Interval value and four interval partial derivatives."""

    def __init__(self, v, d=(0,)*4):
        self.v, self.d = v, d

    def __add__(self, b):
        if type(b) is int:
            b = Jet(b)
        return Jet(self.v+b.v, [x+y for x, y in zip(self.d, b.d)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, [-x for x in self.d])

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if type(b) is int:
            b = Jet(b)
        return Jet(self.v*b.v, [x*b.v+self.v*y for x,y in zip(self.d,b.d)])

    __rmul__ = __mul__

    def __truediv__(self, b):
        inv = b.v.inv()
        value = self.v*inv
        return Jet(value, [(x-value*y)*inv for x,y in zip(self.d,b.d)])


def moments(q,t):
    # e_0 = constant function, e_1 = sign function.
    # A word w needs at least len(w)+sum(w) more steps to close.
    f = {(): 1}
    m = [1]
    for j in range(1,15):
        g = {}
        def add(w,a):
            if len(w)+sum(w) <= 14-j:
                g[w] = g.get(w,0)+a
        for w,a in f.items():
            add((0,)+w,a)
            for i,k in enumerate(w):
                u = w[:i] + w[i+1:]
                if not k:
                    add(u,t*a)
                add((1-k,)+u,a)
                a *= q
        f = g
        m.append(g.get((),0))
    return m


def equations(q,t,r,P):
    # h_j is the integral of x^j times the monic polynomial w.
    m = moments(q,t)
    prev, w, h = [], [1], Jet(I(S))
    b = [0]
    for j in range(1,8):
        prev,w,old = w,[0]+w,prev
        for i,a in enumerate(old):
            w[i] -= b[-1]*a
        H = sum(a*m[j+i] for i,a in enumerate(w))
        b.append(H/h)
        h = H
    # Fit B_1, B_2 and compute b_n - B_n for n=3,...,7.
    L = (1+r)*(1-P)
    C = (t*r*L-(1+(1+q)*t)*(1-P*r*r*r))/(L*(r-1))
    D = t*(1-P*r)-C*(1+P)
    u,br = 1,1
    out=[]
    for n in range(2,8):
        u,br = r*u,1+r*br
        X = P*u*u
        B = br*(C*(1+X)+D*u)*(r-P*u)/((r-X)*(1-X*r))
        if n>=3:
            out.append(b[n]-B)
    return out,C.v,(D/C).v


def inverse(a):
    # Exact inverse of the rounded matrix, by Gauss-Jordan elimination.
    rows = [[Fraction(x.lo,S) for x in row]+eye[i] for i,row in enumerate(a)]
    for i in idx:
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in idx:
            if j != i:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    assert [row[:4] for row in rows] == eye
    return [[I(int(x*S)) for x in row[4:]] for row in rows]


idx = range(4)
eye = [[int(i==j) for j in idx] for i in idx]
center = [v*(S//10**16) for v in
          (2053560962932221, 191926283511972162, 2327603067921204, -6042333197086)]


def evaluate(rad):
    return equations(*(Jet(I(c-rad,c+rad),eye[i]) for i,c in enumerate(center)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    radius = S//10**16
    f0, _, _ = evaluate(0)
    Y = inverse([f.d for f in f0[:4]])
    f, C, A = evaluate(radius)
    for i in idx:
        residual = sum(Y[i][k]*f0[k].v for k in idx)
        row = [eye[i][j]-sum(Y[i][k]*f[k].d[j] for k in idx) for j in idx]
        assert residual.bound()*3 < radius
        assert sum(x.bound() for x in row)*200 < S
    print('Residual < radius/3 and maximum row sum < 1/200.')
    assert 19*S < C.lo <= C.hi < 20*S
    assert -25*S < 1000*A.lo <= 1000*A.hi < -23*S
    gap = f[4].v
    assert 41*S < 10**7*gap.lo <= 10**7*gap.hi < 44*S
    print('4.1e-6 < b_7 - B_7 < 4.4e-6.')
    print("Match through degree 13, separation in degree 14 certified.")
