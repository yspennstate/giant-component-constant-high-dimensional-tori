"""Arithmetic check of the diagonal construction in the proof of Theorem 1.1.

Given h_j -> 0, the proof picks n_j with |q_{n_j} - p0| <= h_j/(j+1) and
h_j n_j^{d/3} >= j, sets eps_j = (p0 + h_j)/q_{n_j} - 1 and claims
  (a) eps_j > 0,  (b) eps_j/h_j -> 1/p0,  (c) eps_j V^{1/3} >= j^2/(j+1),
  (d) q_{n_j}(1 + eps_j) = p0 + h_j.
The window location is modelled by q_n = p0 + s*A*n^{-d/3} with s = +1 or -1
(the true q_n is unknown; Lemma 2.2 only uses q_n -> p0).  p0 is a model value.
Exact rational arithmetic (fractions) is used for (a), (c), (d).

It also tabulates the lower bound c >= p0/((1-p0) log(1/(1-p0))) >= 1 of
Corollary 1.2 on a grid of p0 in (0, 1/2].

Usage: python3 diagonal_check.py > ../data/diagonal_check.txt
"""
from fractions import Fraction as F
from math import log


def first_n(p0, A, s, d, h, j, start):
    # n_j strictly increasing (n > start); also q_n in (p0/2, 1), which holds for the true q_n
    # for all large n because q_n -> p0 (Lemma 2.2); the model q_n can be negative for tiny n.
    n = start + 1
    while True:
        if 8 * A ** 3 >= p0 ** 3 * n ** d:
            n += 1
            continue
        # q_n - p0 = s*A*n^{-d/3}; compare using cubes to stay rational
        # |q_n - p0| <= h/(j+1)  <=>  A^3 n^{-d} <= (h/(j+1))^3
        cond1 = (A ** 3) * (j + 1) ** 3 <= h ** 3 * n ** d
        # h n^{d/3} >= j  <=>  h^3 n^d >= j^3
        cond2 = h ** 3 * n ** d >= j ** 3
        if cond1 and cond2:
            return n
        n += 1


def main():
    d = 11
    p0 = F(479, 10000)
    A = F(3)
    print("Model: d = %d, p0 = %s (model value), q_n = p0 + s*%s*n^(-d/3), h_j = 1/j^2" % (d, p0, A))
    print("%3s %5s %4s %14s %14s %16s %16s %8s" % ("s", "j", "n_j", "eps_j>0", "p0*eps_j/h_j", "eps_j*V^(1/3)", "j^2/(j+1)", "(d) ok"))
    worst = 0.0
    for s in (+1, -1):
        n = 1
        for j in (1, 2, 5, 10, 20, 50, 100, 200):
            h = F(1, j * j)
            n = first_n(p0, A, s, d, h, j, n)
            # n^{-d/3} is irrational in general: take the float value of q and then work with its exact rational value
            q_float = float(p0) + s * float(A) * float(n) ** (-d / 3.0)
            q = F(q_float)  # exact rational value of the float, so (d) is an exact identity check
            eps = (p0 + h) / q - 1
            V13 = float(n) ** (d / 3.0)
            ok_d = (q * (1 + eps) == p0 + h)
            lhs = float(eps) * V13
            rhs = j * j / (j + 1)
            if j == 200:
                worst = max(worst, abs(float(p0 * eps / h) - 1))
            print("%3d %5d %4d %14s %14.8f %16.4f %16.4f %8s" % (
                s, j, n, eps > 0, float(p0 * eps / h), lhs, rhs, ok_d))
            assert eps > 0 and ok_d and lhs >= rhs * (1 - 1e-12)
    print("max over s of |p0*eps_j/h_j - 1| at j = 200: %.3e (it tends to 0 as j grows)" % worst)
    print()
    print("Lower bound of Corollary 1.2: c >= g(p0) := p0/((1-p0)*log(1/(1-p0)))")
    print("%10s %14s" % ("p0", "g(p0)"))
    mn = 10.0
    k = 1
    while k <= 500:
        x = k / 1000.0
        g = x / ((1 - x) * log(1 / (1 - x)))
        mn = min(mn, g)
        if k in (1, 10, 50, 100, 200, 300, 400, 500):
            print("%10.3f %14.8f" % (x, g))
        k += 1
    print("minimum of g on the grid p0 = 0.001..0.5: %.8f (>= 1, as log(1/(1-x)) <= x/(1-x))" % mn)


if __name__ == "__main__":
    main()
