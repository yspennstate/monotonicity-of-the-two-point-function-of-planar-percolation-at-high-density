"""Numbers used in the paper: the ratio R_n(q), its table, and the constants for q <= 10^-8."""
from math import exp, log, log1p, sqrt


def data(q):
    """log(r/q), K^2, (1-r^2)^2, theta_-  for 0 < q < 1/4."""
    root = 1 + sqrt(1 - 4 * q)
    r = 4 * q / root ** 2
    term = K = 1.0
    m = 0
    while term > 1e-18:
        m += 1
        term *= (2 * (2 * m - 1) / m * q) ** 2
        K += term
    d = (1 - r * r) ** 2
    return 2 * log(2 / root), K * K, d, 1 - q * q * K * K * r * r / d


def logR(n, q):
    s, K2, d, th = data(q)
    return log(2 * q * q * K2 / d / (1 + th)) + (2 * n + 4) * s - n * log1p(-q)


print('largest n with R_n(q) < 1 (floating point, not rounded)')
for q in (0.1, 0.05, 0.02, 0.01, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
    lo, hi = 0, 10 ** 12
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if logR(mid, q) < 0 else (lo, mid)
    print('  q = %-6g  n = %-12d  2 log(1/q)/(5q) = %.4g' % (q, lo, 2 * log(1 / q) / 5 / q))
print('log R_n at n = 10^6, q = 10^-8:', logR(10 ** 6, 1e-8))
q = 1e-8
rate = 2.24 * (log(27 / 4) + 0.001) + 0.24 * log(q) - log1p(-q)
print('exponent per step in the bound for the exceptional event:', rate)
print('log of 20 q^-6 exp(10^6 * rate):', log(20) - 6 * log(q) + 1e6 * rate)
