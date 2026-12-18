"""Sharp order-eight test for the Askey-Wilson recurrence at matching base.

Run with Python 3 and SymPy. All calculations are exact.
"""
from sympy import Matrix, Poly, Rational, cancel, factor, solve
from check_aw import moment, aw, q, t, C, D, P


def one_sign(f, a, b, N):
    """Check that f has constant strict sign for a/N < q < b/N."""
    h = f.transform(Poly(a+b*q, q), Poly(N*(1+q), q))
    s = h.all_coeffs()
    assert min(s) >= 0 and max(s) > 0 or max(s) <= 0 and min(s) < 0


def main():
    m = [moment(n) for n in range(9)]
    assert [int(m[n].subs({q: 1, t: 1})) for n in range(0, 9, 2)] == [1, 1, 4, 31, 379]
    H = [factor(Matrix(n, n, lambda i, j: m[i+j]).det(method="domain-ge"))
         for n in range(6)]
    b = {n: factor(H[n-1] * H[n+1] / H[n]**2) for n in range(1, 5)}
    U = 1 + (1+q)*t
    assert b[1] == t and cancel(b[2] - U) == 0
    assert cancel(b[3] - t*(1+q+q**2) - t*(1+q)*(1+2*q)/U) == 0
    sol = solve([aw(j) - b[j] for j in (1, 2)], (C, D), dict=True)[0]
    F = {}
    for j in (3, 4):
        num, _ = cancel(aw(j).subs(sol) - b[j]).as_numer_denom()
        F[j] = Poly(num, t, P, q)
    assert [F[j].degree_list() for j in F] == [(2, 2, 8), (3, 3, 19)]

    # At P=0 the degrees in t drop. Specialize BEFORE taking the resultant.
    R0 = F[3].eval(P, 0).resultant(F[4].eval(P, 0))
    V = q**2 * (q**2-1)**2 * (2*q+1) * (2*q**4+4*q**3+7*q**2+6*q+2)
    assert R0 in (Poly(V, q), -Poly(V, q))

    # Eliminate t first, leaving a sextic in P.
    R = F[3].resultant(F[4])
    W = (2*q+1)*(q**2+q+1)**2*(q**2-1)**6 * P*(P-1)**2*(P*q**5-1)**3
    G = R.exquo(Poly(W, P, q))
    assert G.degree_list() == (6, 26)
    A = Poly(G.as_expr().coeff(P, 6), q)
    B = G.eval(P, 1)
    E = G.discriminant()
    assert [f.degree() for f in (A, B, E)] == [26, 19, 226]
    one_sign(A, 0, 1, 1)
    one_sign(B, 0, 1, 1)
    one_sign(E, 0, 49, 50)
    one_sign(E, 49, 50, 50)
    assert E.eval(Rational(49, 50)) != 0
    print("Nonvanishing of leading coefficient, boundary value and discriminant verified.")

    # Number of real roots below one at q=1/2, by the monic Sturm sequence.
    chain = G.eval(q, Rational(1, 2)).monic().sturm()
    def signs(values):
        return "".join("+" if x > 0 else "-" if x < 0 else "0" for x in values)
    left = signs(h.LC()*(-1)**h.degree() for h in chain)
    right = signs(h.eval(1) for h in chain)
    assert left == "+-++-++" and right == "++-++-+"
    print("Sturm signs", left, right, "give no root below one.")

    # Sharpness. Symmetry gives odd moments automatically.
    sample = {q: Rational(1, 2), t: Rational(14, 3), P: 0, C: 6, D: -Rational(4, 3)}
    assert all(aw(n).subs(sample) == b[n].subs(sample) for n in (1, 2, 3))
    assert aw(4).subs(sample) != b[4].subs(sample)
    print("Order seven attained, order eight impossible.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
