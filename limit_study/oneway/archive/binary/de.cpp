// de.cpp -- population-dynamics density evolution for the binary (mod 2) sketch, n -> infinity.
// Syndrome decoding of a Bernoulli(p) source with BP is equivalent (by channel symmetry) to
// decoding the all-zero codeword over a BSC(p). Column weight k, check degrees Poisson.
//   mode=unc : uncoupled ensemble with l/d = ratio      -> prints final bit error rate
//   mode=sc  : discrete coupled chain, L variable sections, smoothing w (check sections L+w-1),
//              L = w*(1/wfrac - 1) mimics the continuous window of bsim matrix=sc.
//              ratio = total rows / d (boundary rows included, as in bsim).
// Usage: ./de mode=unc k=5 ratio=12 nd=101 N=200000 iters=500
//        ./de mode=sc k=5 ratio=9.5 wfrac=0.05 w=6 N=4000 iters=3000 nd=101
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <random>
#include <string>
#include <vector>
using namespace std;
struct Rng {
  uint64_t s;
  uint64_t next() {
    uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
  uint32_t below(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
  int poisson(double lam) {  // exact (inversion by multiplication is fine for lam <= ~60 in double)
    double L = exp(-lam), p = 1;
    int k = 0;
    do { ++k; p *= uni(); } while (p > L);
    return k - 1;
  }
};
int main(int argc, char **argv) {
  string mode = "unc";
  int k = 5, N = 200000, iters = 500, w = 6;
  double ratio = 12, nd = 101, wfrac = 0.05;
  uint64_t seed = 1;
  for (int i = 1; i < argc; ++i) {
    string a = argv[i];
    size_t eq = a.find('=');
    string key = a.substr(0, eq), v = a.substr(eq + 1);
    if (key == "mode") mode = v;
    else if (key == "k") k = atoi(v.c_str());
    else if (key == "N") N = atoi(v.c_str());
    else if (key == "iters") iters = atoi(v.c_str());
    else if (key == "w") w = atoi(v.c_str());
    else if (key == "ratio") ratio = atof(v.c_str());
    else if (key == "nd") nd = atof(v.c_str());
    else if (key == "wfrac") wfrac = atof(v.c_str());
    else if (key == "seed") seed = strtoull(v.c_str(), 0, 10);
  }
  Rng R{seed};
  const double p = 1.0 / nd, L0 = log((1 - p) / p);
  auto chan = [&]() { return R.uni() < p ? -L0 : L0; };
  auto cmsg = [&](const vector<float> *pops, int npop, const int *ids, double lam) {
    int D = R.poisson(lam);
    double prod = 1;
    for (int t = 0; t < D; ++t) {
      const vector<float> &V = pops[ids ? ids[R.below(npop)] : 0];
      prod *= tanh(0.5 * V[R.below(N)]);
    }
    if (prod > 0.999999999999) prod = 0.999999999999;
    if (prod < -0.999999999999) prod = -0.999999999999;
    return (float)log((1 + prod) / (1 - prod));
  };
  if (mode == "unc") {
    // l = ratio*d rows, n = nd*d columns: mean check degree lam = n k / l
    double lam = nd * k / ratio;
    vector<float> V(N), C(N);
    for (auto &x : V) x = (float)chan();
    double ber = 1;
    int it;
    for (it = 1; it <= iters; ++it) {
      for (int i = 0; i < N; ++i) C[i] = cmsg(&V, 1, nullptr, lam);
      long err = 0;
      for (int i = 0; i < N; ++i) {
        double s = chan(), tot;
        for (int t = 0; t < k - 1; ++t) s += C[R.below(N)];
        tot = s + C[R.below(N)];
        if (s > 60) s = 60;
        if (s < -60) s = -60;
        V[i] = (float)s;
        err += tot < 0;
      }
      ber = (double)err / N;
      if (err == 0) break;
    }
    printf("{\"mode\":\"unc\",\"k\":%d,\"ratio\":%.3f,\"nd\":%.1f,\"N\":%d,\"iters\":%d,\"ber\":%.3g,\"ber_over_p\":%.4f}\n",
           k, ratio, nd, N, it > iters ? iters : it, ber, ber / p);
    return 0;
  }
  // coupled: L variable sections, check sections L+w-1
  const int L = (int)llround(w * (1.0 / wfrac - 1));
  const int Lc = L + w - 1;
  // rows: l = c * Lc, n = nps * L  => lam_bulk = nps k / c = k * nd * (Lc/L) / ratio
  const double lam = k * nd * ((double)Lc / L) / ratio;
  vector<vector<float>> V(L, vector<float>(N)), C(Lc, vector<float>(N));
  for (auto &v : V) for (auto &x : v) x = (float)chan();
  vector<vector<int>> ids(Lc);
  for (int r = 0; r < Lc; ++r)
    for (int u = 0; u < w; ++u) if (r - u >= 0 && r - u < L) ids[r].push_back(r - u);
  int it;
  double ber = 1;
  int done_sections = 0;
  for (it = 1; it <= iters; ++it) {
    for (int r = 0; r < Lc; ++r) {
      double lr = lam * ids[r].size() / w;
      for (int i = 0; i < N; ++i) C[r][i] = cmsg(V.data(), (int)ids[r].size(), ids[r].data(), lr);
    }
    long err = 0;
    done_sections = 0;
    for (int z = 0; z < L; ++z) {
      long ez = 0;
      for (int i = 0; i < N; ++i) {
        double s = chan();
        for (int t = 0; t < k - 1; ++t) s += C[z + R.below(w)][R.below(N)];
        double tot = s + C[z + R.below(w)][R.below(N)];
        if (s > 60) s = 60;
        if (s < -60) s = -60;
        V[z][i] = (float)s;
        ez += tot < 0;
      }
      err += ez;
      done_sections += (ez == 0);
    }
    ber = (double)err / ((double)N * L);
    if (it % 100 == 0) fprintf(stderr, "it %d ber %.3g done %d/%d\n", it, ber, done_sections, L);
    if (err == 0) break;
  }
  printf("{\"mode\":\"sc\",\"k\":%d,\"ratio\":%.3f,\"nd\":%.1f,\"wfrac\":%.3f,\"w\":%d,\"L\":%d,\"N\":%d,\"iters\":%d,"
         "\"ber\":%.3g,\"ber_over_p\":%.4f,\"done_sections\":%d}\n",
         k, ratio, nd, wfrac, w, L, N, it > iters ? iters : it, ber, ber / p, done_sections);
  return 0;
}
