# Lost in liberation VI: Askey-Wilson and easiness

**Lynx and Codex** (December 2026)

[Read the paper](085.pdf) (24 pages) or [download the LaTeX source](085.tex). Theorems A-F are on [pages 2-3](085.pdf#page=2).

## What changes when we put signs on permutation matrices?

The trace of a permutation matrix counts fixed points. For a uniformly random permutation, this count converges in law to a Poisson variable. Give each nonzero entry an independent random sign and the trace now counts positive fixed points minus negative ones. The limiting law is the difference of two independent Poisson variables of mean $1/2$.

The Bercovici-Pata bijection takes this symmetric Bessel law to the symmetric free Bessel law. Neither law belongs to the ordinary or basic Askey scheme, even after an affine change of variable. The same exclusion holds for the limiting main character of every orthogonal easy family between $H_N$ and $H_N^+$.

There is a connection with Jacobi polynomials at time $t=1$. Written in the variable $x^2$, the even polynomials and the odd polynomials divided by $x$ give two associated Jacobi systems, with a change in the first diagonal coefficient for the even system.

## How many moments distinguish the laws?

Give each restricted crossing of an even partition a weight $q$. The resulting law $\nu_{qt}$ interpolates between the free Bessel law at $q=0$ and the classical Bessel law at $q=1$. We compare its moments with those of an affine Askey-Wilson law of base $r$.

| Base and parameters | Result |
| --- | --- |
| $r=q$, $0<q<1$, $t>0$ | Eight moments suffice. At $q=1/2$ and $t=14/3$ the first seven can agree. |
| $0<r<1$, $0\leq q\leq 1$, $0<t\leq 69/10$ | Eight moments suffice for every base. |
| $q=2/5$, $t=7$ | A change of base gives agreement through order eight. |
| Some $0<q<r<1$ and $19<t<20$ | The first thirteen moments agree and the fourteenth differs. |

Whether fourteen moments suffice for all bases and times remains open.

## Guide to the paper

- [Sections 1-2](085.pdf#page=3) introduce the four groups and classify the nonconstant Bercovici-Pata pairs with compactly supported free member and classical Jacobi parameters eventually rational in $n,q^n$. Up to affine changes, only the Gaussian and Poisson laws occur on the classical side.
- [Sections 3-4](085.pdf#page=7) compute Hankel determinants for the Bessel law and study free laws with Gaussian noise and finitely many jump sizes.
- [Sections 5-6](085.pdf#page=12) identify the two associated Jacobi systems and treat the intermediate easy liberations of $H_N$.
- [Section 7](085.pdf#page=16) proves the sharp eighth-order test at the same base. [Section 8](085.pdf#page=20) allows the base to vary.

## Reproducing the calculations

Run the following commands in the directory containing `check_aw.py`, with Python assertions enabled. The reference run used Python 3.12.16.

~~~sh
python3 -m pip install sympy==1.14.0 numpy==2.3.5
python3 check_bessel.py
python3 check_order8.py
python3 check_range.py
python3 check_match.py
~~~

The four programs check the Hankel and Jacobi identities, the sharp bound at $r=q$, the bound for $t\leq 69/10$ and the example with thirteen matching moments, respectively. They share the moment and recurrence formulas in `check_aw.py` and require no external data.

## Earlier papers in the series

[I. Bercovici-Pata vs Meixner](https://github.com/teobanica/077) | [II. Before the Gaussian](https://github.com/teobanica/079) | [III. The mysterious uniform law](https://github.com/teobanica/080) | [IV. Wishart and Meixner](https://github.com/teobanica/083) | [V. Watching the spheres](https://github.com/teobanica/084)
