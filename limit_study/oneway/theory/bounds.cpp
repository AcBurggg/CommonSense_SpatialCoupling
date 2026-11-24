// bounds.cpp -- information-theoretic bounds for the one-way mod-q sketch.
// x = 1_{B\A}, Bernoulli(p = d/n) (exactly d ones, Bob knows d), y = M x mod q,
// M: l rows, k ones per column, Poisson row loads (rows hashed). r = l/d.
//
//  (1) counting bound   r * H(Y mod q) >= LB/d, Y ~ Poisson(k/r)    [necessary for ANY decoder]
//  (2) Renyi-2 bound    r * H_2(Y mod q) >= LB/d                    [first moment at the typical overlap]
//  (3) first-moment bound over all Hamming distances (sufficient for MAP / "unique solution"):
//      E #{x' != x : |x'| = d, M x' = M x mod q} = sum_a C(d,a) C(n-d,a) P_a,
//      P_a = Pr[2a columns (a removed, a added, k balls each) leave every row difference = 0 mod q]
//          ~ exp( l * min_s [ log g_q(s) - 2 mu log(s/mu) - 2 mu ] ),  mu = k a / l,
//      g_q(s) = sum_{i = j mod q} s^{i+j}/(i! j!) = e^{2s} Pr[Skellam(s,s) = 0 mod q]
//      (saddle point of the multinomial with fixed ball totals; column-distinctness ignored).
//      r_1M = smallest r with phi(alpha) < 0 for all alpha = a/d in (0,1]. Union bound => MAP succeeds w.h.p.
//  All asymptotic (d -> inf at fixed n/d). Output: table rows, one per (nd, q, k).
// Build: g++ -O2 -std=c++17 -o bounds bounds.cpp
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
static double He(double x) { return (x <= 0 || x >= 1) ? 0 : -x * log(x) - (1 - x) * log1p(-x); }
// distribution of Poisson(lam) mod q (q = 0: no reduction); returns entropy (nats) and Renyi-2 (nats)
static void ent(double lam, int q, double &H, double &H2) {
  int M = (int)(lam + 40 * sqrt(lam + 1) + 60);
  vector<double> pm(q ? q : M + 1, 0.0);
  double lp = -lam;  // log pmf at 0
  for (int m = 0; m <= M; ++m) {
    if (m > 0) lp += log(lam) - log((double)m);
    double v = exp(lp);
    pm[q ? m % q : m] += v;
  }
  H = 0; double c = 0;
  for (double v : pm) if (v > 0) { H -= v * log(v); c += v * v; }
  H2 = -log(c);
}
// log Pr[Skellam(s,s) = 0 mod q], q = 0: = 0 exactly
static double logP0(double s, int q) {
  if (q == 0) {  // e^{-2s} I0(2s) = (1/2pi) int exp(-2s(1-cos th)) dth ; trapezoid (periodic => spectral)
    double x = 2 * s;
    if (x < 40) return log(std::cyl_bessel_i(0.0, x)) - x;
    return -0.5 * log(2 * M_PI * x) + log1p(1 / (8 * x) + 9 / (128 * x * x) + 225 / (3072 * x * x * x));
  }
  double acc = 0;
  for (int t = 0; t < q; ++t) acc += exp(-2 * s * (1 - cos(2 * M_PI * t / q)));
  return log(acc / q);
}
// per-row exponent min_s [ log g(s) - 2 mu log(s/mu) - 2 mu ], log g = 2s + logP0
static double rowexp(double mu, int q) {
  auto f = [&](double u) { double s = exp(u); return 2 * s + logP0(s, q) - 2 * mu * (u - log(mu)) - 2 * mu; };
  double a = log(mu) - 10, b = max(log(mu) + 6, 0.5 * log(mu) + 4);  // small mu: minimiser near sqrt(mu)
  const double g = (sqrt(5.0) - 1) / 2;
  double x1 = b - g * (b - a), x2 = a + g * (b - a), f1 = f(x1), f2 = f(x2);
  for (int it = 0; it < 70; ++it) {
    if (f1 < f2) { b = x2; x2 = x1; f2 = f1; x1 = b - g * (b - a); f1 = f(x1); }
    else { a = x1; x1 = x2; f1 = f2; x2 = a + g * (b - a); f2 = f(x2); }
  }
  return min(f1, f(log(mu)));  // never worse than the plain Poisson-row value
}
static double phimax(double r, double k, double nd, int q, double &astar) {
  double best = -1e300;
  astar = 0;
  for (int i = 0; i <= 600; ++i) {
    double al = pow(10.0, -9.0 + 9.0 * i / 600.0);
    if (al > 1) al = 1;
    double comb = He(al) + (nd - 1) * He(al / (nd - 1));
    double ph = comb + r * rowexp(k * al / r, q);
    if (ph > best) { best = ph; astar = al; }
  }
  return best;
}
int main(int argc, char **argv) {
  vector<double> nds = {101, 21};
  int qs[] = {2, 3, 4, 5, 8, 0};
  printf("# nd q k LBd_bits r_count r_renyi2 r_1M alpha*_at_r1M | raw_cost/LB at r_count r_renyi2 r_1M | entcoded_cost/LB at r_1M\n");
  for (double nd : nds) {
    double LBd = nd * He(1.0 / nd);  // nats per element of B\A
    for (int q : qs)
      for (int k = 3; k <= 12; ++k) {
        auto solve = [&](auto pred) { double lo = 0.3, hi = 60; for (int it = 0; it < 45; ++it) { double m = 0.5 * (lo + hi); if (pred(m)) hi = m; else lo = m; } return hi; };
        double rc = solve([&](double r) { double H, H2; ent(k / r, q, H, H2); return r * H >= LBd; });
        double r2 = solve([&](double r) { double H, H2; ent(k / r, q, H, H2); return r * H2 >= LBd; });
        double as;
        // first-moment: phi < 0 for all alpha; phi is (empirically) monotone decreasing in r
        double r1 = solve([&](double r) { double a; return phimax(r, k, nd, q, a) < -1e-9; });
        phimax(r1, k, nd, q, as);
        double lq = q ? log((double)q) : 0;
        double H, H2; ent(k / r1, q, H, H2);
        auto raw = [&](double r) { return q ? r * lq / LBd : NAN; };
        printf("%g %d %d %.4f %.4f %.4f %.4f %.4g | %.4f %.4f %.4f | %.4f\n", nd, q, k, LBd / log(2.0), rc, r2, r1, as,
               raw(rc), raw(r2), raw(r1), r1 * H / LBd);
        fflush(stdout);
      }
  }
}
