# Lost in liberation VI: Askey-Wilson and easiness

Exact checks accompanying the paper. Tested with Python 3.12.16, SymPy 1.14.0
and NumPy 2.3.5. Leave assertions enabled. From this directory run

    python3 -m pip install sympy numpy
    python3 check_bessel.py
    python3 check_order8.py
    python3 check_range.py
    python3 check_match.py

The checks are offline and require no input files. Keep check_aw.py in the
same folder. It is the shared source of the restricted-crossing moments and
the symmetric Askey-Wilson recurrence. The first three programs use SymPy.
Only check_range.py uses NumPy, with arrays of arbitrary-precision Python
integers. The last program uses only the Python standard library.

* check_bessel.py checks the classical Hankel formulas and norms in Section
  3, both associated Jacobi identities in Section 5, the ultraspherical
  comparison and linear determinant in Section 7, and the
  fourth lower coefficient of Section 8.
* check_order8.py proves the sharp same-base test of Theorem 7.4. It
  enumerates all even partitions through order 8, eliminates the time,
  verifies the sextic discriminant sign tests and the Sturm counts, and
  checks an admissible match through order 7.
* check_range.py verifies the two equations of Lemma 8.1 and the proof
  of Theorem 8.2. The 724 terminal boxes have maximum depth 30. It also
  checks the separate two-chart proof for t <= 1 and certifies the example
  with q=2/5 and t=7 by rational sign tests.
* check_match.py proves Theorem 8.3. It computes the moments from the
  two-letter Fock model with outward rounding, proves existence by a
  contraction on a rational box, and separates the moments at order 14.

Claude's numerical findings prompted the exact tests in Sections 7 and
8. The last example gives agreement through order 13. Whether order 14
suffices for a uniform exclusion at all bases and times remains open here.
