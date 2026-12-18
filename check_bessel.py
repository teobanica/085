"""Small symbolic checks for the classical, free and interpolated laws."""
from sympy import (Matrix, Poly, Rational as R, binomial, cancel, expand, factor,
                   factorial, prod, symbols)
from check_aw import moment, aw, q, t, C, D, P


def classical():
    m = [1]
    for n in range(16):
        m.append(expand(t * sum(binomial(n, j) * m[n-j]
                                for j in range(1, n+1, 2))))
    H = [factor(Matrix(n, n, lambda i, j: m[i+j]).det(method='domain-ge'))
         for n in range(10)]
    for n in range(1, 10):
        poly = Poly(H[n], t)
        assert all(c >= 0 for c in poly.all_coeffs())
        assert poly.degree() == n*(n-1)//2
        assert min(e[0] for e in poly.monoms()) == n*n//4
        assert poly.LC() == prod(factorial(i) for i in range(n))
    h = [cancel(H[i+1]/H[i]) for i in range(9)]
    assert [a.subs(t, 1) for a in h] == [
        1, 1, 3, 15, 120, 1260, 18270, 313740, R(203530320,29)]
    E = 4*t**3+14*t**2+9*t+3
    O = 4*t**3+26*t**2+45*t+30
    E1 = 16*t**6+176*t**5+636*t**4+1032*t**3+735*t**2+360*t+90
    O1 = 16*t**6+272*t**5+1692*t**4+5160*t**3+8295*t**2+7560*t+3150
    assert cancel(h[6]-180*t**3*E1/E) == 0
    assert cancel(h[7]-1260*t**4*O1/O) == 0
    print("Classical Hankel determinants through size 9 verified.")


def associated():
    n = symbols("n")
    def ell(j, even):
        top = (3*j-1)*(3*j+2) if even else (3*j-2)*(3*j+1)
        return top/(9*(2*j-1)*(2*j+1))
    for odd in (0,1):
        alpha, beta, shift = R(-2+odd,3), R(-1,2), R(1+odd,3)
        u = n + shift
        w = 2*u + alpha + beta
        birth = (u+alpha+1)*(u+alpha+beta+1)/((w+1)*(w+2))
        death = u*(u+beta)/(w*(w+1))
        assert cancel(birth-ell(2*n+1+odd, bool(odd))) == 0
        assert cancel(death-ell(2*n+odd, not odd)) == 0
        if not odd:
            assert death.subs(n,0) == R(2,9)
    # Independent check from the ternary-tree moment determinants.
    def m(k):
        j = k//2
        return 0 if k%2 else binomial(3*j,j)/(2*j+1)
    H = [Matrix(k,k,lambda i,j:m(int(i+j))).det() for k in range(19)]
    for j in range(1,18):
        assert cancel(4*H[j+1]*H[j-1]/(27*H[j]**2)-ell(n,j%2==0).subs(n,j)) == 0
    print("Both associated Jacobi identities and the first 17 coefficients verified.")


def comparison():
    m = [moment(n) for n in range(9)]
    H = [Matrix(n,n,lambda i,j:m[i+j]).det(method='domain-ge') for n in range(6)]
    b = [None]+[cancel(H[n+1]*H[n-1]/H[n]**2) for n in range(1,5)]
    U = 1+(1+q)*t
    V = (1+q)*(1+q+q**2)*t + 3*q**2+4*q+2
    assert cancel(b[2]-U) == cancel(b[3]-t*V/U) == 0
    aa = (1+q)**2*(1+q**2)*(1+q+q**2)
    bb = 7*q**5+17*q**4+23*q**3+21*q**2+12*q+4
    cc = q**5+9*q**4+14*q**3+16*q**2+10*q+4
    dd = q**4+2*q**3+7*q**2+6*q+2
    num = (1+q)*(aa*t**3+bb*t**2+cc*t+dd)
    assert cancel(b[4]-num/(U*V)) == 0
    assert min(Poly(num-U*V, t,q).coeffs()) > 0
    u = symbols('u')
    lam = 3*t/u-2
    diff = (3*t*(lam+1)**2/((lam+2)*(lam+3))-b[3]).subs(t,(u+1)/(1-q))
    poly = (q**2+q)*u**3+(1+2*q-q**2)*u**2+(9+8*q-2*q**2)*u+9+6*q
    assert cancel(diff-(1-q)*poly/(((4-q)*u+3)*((1+q)*u+2))) == 0
    det = Matrix([aw(1),aw(2)/(1+q)]).jacobian([C,D]).det()
    assert cancel(det-(q-1)*(1-P)/((1-P*q)*(1-P*q**3))) == 0
    print("Ultraspherical comparison, Askey-Wilson determinant and b4 verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    classical()
    associated()
    comparison()
