# Does the simulator's own id / fingerprint generation (the chain eid[i+1] = mix64(eid[i]), fingerprint =
# mix64(eid ^ fps) scaled to [M]) produce triple collisions among the unique elements at the Poisson rate?
# Re-implements those lines of fpdf.cpp for T independent trials at once (the trial seeds of batch c8 and on).
#   python hash_check.py [T]
import sys
import numpy as np

T = int(sys.argv[1]) if len(sys.argv) > 1 else 600
n, a, b, c = 1000000, 10000, 10000, 8.0
NA, NT = n + a, n + a + b
M = int(round(c * NA))
U64 = np.uint64


def mix64(z):
    z = z + U64(0x9e3779b97f4a7c15)
    z = (z ^ (z >> U64(30))) * U64(0xbf58476d1ce4e5b9)
    z = (z ^ (z >> U64(27))) * U64(0x94d049bb133111eb)
    return z ^ (z >> U64(31))


np.seterr(over='ignore')
seed = 45
s = np.array([(seed * 1000003 + i * 7919 + 4242) & 0xFFFFFFFFFFFFFFFF for i in range(T)], dtype=U64)
uniq = np.empty((a + b, T), dtype=U64)
for i in range(NT):
    s = mix64(s)
    if i >= n:
        uniq[i - n] = s
fps = mix64(s)
h = mix64(uniq ^ fps[None, :])
# floor(h * M / 2^64) with 128-bit precision: split h into two 32-bit halves
hi, lo = h >> U64(32), h & U64(0xFFFFFFFF)
fp = (hi * U64(M) + ((lo * U64(M)) >> U64(32))) >> U64(32)
pairs = triples = hidden = 0
t3 = []
for t in range(T):
    fa = np.sort(fp[:a, t])
    fb = np.sort(fp[a:, t])
    vals, cnt = np.unique(fp[:, t], return_counts=True)
    k3 = int((cnt >= 3).sum())
    triples += k3
    t3.append(k3)
    pairs += int((cnt == 2).sum())
    hidden += len(np.intersect1d(fa, fb))
lam = (a + b) / M
print('trials %d, M %d' % (T, M))
print('values with exactly 2 unique elements per trial: %.2f (Poisson: %.2f)' % (pairs / T, M * lam * lam / 2))
print('values with an element of each side per trial:   %.2f (Poisson: %.2f)' % (hidden / T, a * b / M))
print('values with >= 3 unique elements per trial:      %.4f (Poisson: %.4f); trials with at least one: %d of %d' % (
    triples / T, M * lam ** 3 / 6, sum(1 for x in t3 if x), T))
print('first three trials (the c8 batch):', t3[:3])
