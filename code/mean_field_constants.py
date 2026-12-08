"""Mean-field illustration of the constant in Open Problem 13.2.

Model: Galton-Watson tree with Binomial(N, p) offspring (the branching-process
caricature of percolation on a graph of degree N + 1; the Erdos-Renyi graph is
the limit N -> infinity).  Here p_c = 1/N and theta(p) is the survival
probability, the root of 1 - theta = (1 - p*theta)^N in (0, 1].

The script computes, independently of closed forms,
  * theta(p_c + h)/h for small h (right derivative theta'_+(p_c)),
  * the subcritical amplitudes C1, C2 of Blanc-Renaudie--Nachmias (denoted
    A_1, A_2 in the paper), defined by
    chi(p) ~ C1 (p_c - p)^{-1} and E|C|^2 ~ C2 chi(p)^3 as p -> p_c-, from the
    exact total-progeny law (Otter-Dwass formula), and
  * compares theta'_+(p_c) with 2/(C1 C2) and p_c * theta'_+(p_c) with 2.

Closed forms (used only for comparison): theta'_+(p_c) = 2N^2/(N-1),
C1 = 1/N, C2 = 1 - 1/N, so 2/(C1 C2) = theta'_+(p_c) and
p_c theta'_+(p_c) = 2N/(N-1) -> 2.

Standard library only.  Usage: python3 mean_field_constants.py > ../data/mean_field_constants.txt
"""
from decimal import Decimal, getcontext
from math import lgamma, log, exp

getcontext().prec = 80


def theta(N, p):
    """Survival probability of the Binomial(N, p) Galton-Watson tree (Decimal bisection)."""
    p = Decimal(p)
    one = Decimal(1)

    def f(t):
        return (one - t) - (one - p * t) ** N

    lo, hi = Decimal('1e-40'), one
    if f(lo) <= 0:
        return Decimal(0)
    for _ in range(260):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def progeny_moments(N, p, tol=1e-17):
    """E T and E T^2 for the total progeny T, from P(T=k) = (1/k) P(Bin(Nk,p) = k-1)."""
    lp, lq = log(p), log(1.0 - p)
    m1 = m2 = mass = 0.0
    k = 1
    small = 0
    while True:
        n = N * k
        lpk = (lgamma(n + 1) - lgamma(k) - lgamma(n - k + 2)
               + (k - 1) * lp + (n - k + 1) * lq - log(k))
        pk = exp(lpk)
        mass += pk
        m1 += k * pk
        m2 += k * k * pk
        if k * k * pk < tol * max(m2, 1.0):
            small += 1
            if small > 200:
                break
        else:
            small = 0
        k += 1
    return mass, m1, m2, k


def main():
    print("Binomial(N,p) Galton-Watson tree, p_c = 1/N")
    print()
    print("Part 1: right derivative of theta at p_c (Decimal arithmetic, 80 digits)")
    print("%5s %10s %16s %16s %16s %14s" % ("N", "h", "theta(pc+h)/h", "Richardson", "2N^2/(N-1)", "pc*Rich."))
    results = {}
    for N in (3, 4, 14, 22, 100):
        pc = Decimal(1) / N
        prev = None
        for e in (4, 5, 6, 7, 8):
            h = Decimal(10) ** (-e)
            r = theta(N, pc + h) / h
            rich = None
            if prev is not None:
                # theta(pc+h)/h = a + b h + O(h^2): eliminate b using h and 10h
                rich = (10 * r - prev) / 9
            print("%5d %10s %16.10f %16s %16.10f %14s" % (
                N, "1e-%d" % e, float(r),
                ("%.10f" % float(rich)) if rich is not None else "-",
                2.0 * N * N / (N - 1),
                ("%.8f" % float(pc * rich)) if rich is not None else "-"))
            prev = r
        results[N] = float(rich)
    print()
    print("Part 2: subcritical amplitudes from the exact progeny law at p = p_c(1 - delta)")
    print("%5s %8s %12s %14s %14s %14s %10s" % ("N", "delta", "mass", "C1(delta)", "C2(delta)", "1/N", "1-1/N"))
    for N in (3, 4, 14, 22, 100):
        pc = 1.0 / N
        c2s = []
        for delta in (0.08, 0.04, 0.02):
            p = pc * (1 - delta)
            mass, m1, m2, K = progeny_moments(N, p)
            C1 = (pc - p) * m1
            C2 = m2 / m1 ** 3
            c2s.append((delta, C2))
            print("%5d %8.3f %12.9f %14.10f %14.10f %14.10f %10.6f" % (N, delta, mass, C1, C2, 1.0 / N, 1 - 1.0 / N))
        # C2(delta) is smooth in delta: quadratic (Lagrange) extrapolation to delta = 0
        (d0, a0), (d1, a1), (d2, a2) = c2s
        C2_0 = (a0 * d1 * d2 / ((d0 - d1) * (d0 - d2))
                + a1 * d0 * d2 / ((d1 - d0) * (d1 - d2))
                + a2 * d0 * d1 / ((d2 - d0) * (d2 - d1)))
        C1_0 = 1.0 / N  # C1(delta) is constant in delta (printed above)
        print("      extrapolated C2(0) = %.8f ; 2/(C1*C2) = %.6f ; theta'_+(p_c) (Part 1) = %.6f ; p_c*theta'_+ = %.6f"
              % (C2_0, 2 / (C1_0 * C2_0), results[N], results[N] / N))
    print()
    print("Conclusion: theta'_+(p_c) = 2/(C1 C2) = 2N^2/(N-1) (about 2N), while the")
    print("constant of the relative parametrisation p = p_c(1+eps) is p_c*theta'_+(p_c) = 2N/(N-1) -> 2.")


if __name__ == "__main__":
    main()
