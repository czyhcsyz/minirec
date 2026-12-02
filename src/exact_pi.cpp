// Exact inclusion probabilities for weighted sampling without replacement.
//
// Each reader draws n_read articles from its pool by successive sampling with probabilities
// proportional to the article weights (equivalently: every article arrives after an exponential
// time with rate equal to its weight; the reader sees the first n_read arrivals). For a target
// article with weight w, the probability of being seen is
//     pi = integral_0^inf  w exp(-w t) P(fewer than n_read other pool articles arrived by t) dt.
// The count of other arrivals by t is a sum of independent binomials (one per author), computed
// exactly up to n_read - 1 by dynamic programming. Below t_lo, where fewer than n_read - 1 - window
// arrivals are expected, the probability is ~1 and the integral is 1 - exp(-w t_lo); above t_hi it
// is ~0; in between, Gauss-Legendre quadrature.
//
// Quadrature panels. The paper's solvers used one panel [t_lo, t_hi]. That is accurate when the
// panel is short on the time scale of the largest weights (the paper's settings), but not when a
// small pool or widely spread weights stretch the panel over many time scales. The panel is
// therefore split wherever (i) it is long relative to 1 / w for any target weight w whose
// exponential has not yet died out, (ii) the expected number of arrivals changes by too much
// across it, or (iii) it jumps by more than 0.8 sqrt(n_read) between neighbouring nodes, which
// catches steps caused by non-target articles (e.g. a cluster of heavy ordinary authors while all
// targets are light). Every panel is then also checked against a 48-node rule and bisected until
// the two agree (the arrival criterion alone can miss a step when n_read is small: 0.8 sqrt(3) = 1.4
// arrivals per gap lets two heavy articles through). In the paper's settings at beta <= 8 no panel
// is split or bisected and the result is the same, bit for bit, as the paper's solvers; at beta = 16
// a few readers are bisected and change by at most 2e-15.
//
// Generalises the paper's solvers (exact_pi_ns.cpp, exact_pi_sep.cpp, probe_ns.cpp):
//   * readers and authors are separate sets; W is a readers x authors weight matrix;
//   * each author posts counts[k] articles that all carry the same weight for a given reader;
//   * self[r] is the author whose articles reader r never sees (its own), or -1;
//   * targets: authors whose per-article inclusion probability is returned;
//   * marginal articles (Wz, readers x Z): evaluated against the pool but not added to it.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
  x.assign(n, 0); w.assign(n, 0);
  for (int i = 0; i < (n + 1) / 2; i++) {
    double z = std::cos(M_PI * (i + 0.75) / (n + 0.5)), z1, pp;
    do {
      double p1 = 1, p2 = 0;
      for (int j = 0; j < n; j++) { double p3 = p2; p2 = p1; p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1); }
      pp = n * (z * p1 - p2) / (z * z - 1); z1 = z; z = z1 - p1 / pp;
    } while (std::fabs(z - z1) > 1e-15);
    x[i] = -z; x[n - 1 - i] = z; w[i] = w[n - 1 - i] = 2 / ((1 - z * z) * pp * pp);
  }
}

// Binomial(n, p) probabilities for 0..M-1
static void binom_pmf(int n, double p, int M, double* out) {
  for (int m = 0; m < M; m++) {
    if (m > n) { out[m] = 0; continue; }
    if (p <= 0) { out[m] = (m == 0); continue; }
    if (p >= 1) { out[m] = (m == n); continue; }
    out[m] = std::exp(std::lgamma(n + 1.0) - std::lgamma(m + 1.0) - std::lgamma(n - m + 1.0) +
                      m * std::log(p) + (n - m) * std::log1p(-p));
  }
}

// truncated convolution, first M terms
static void conv(const double* a, const double* b, int M, double* out) {
  for (int m = 0; m < M; m++) { double s = 0; for (int k = 0; k <= m; k++) s += a[k] * b[m - k]; out[m] = s; }
}

// sum_{m < M} (a * b)[m] without forming the convolution
static double conv_mass(const double* a, const double* b, int M, std::vector<double>& cb) {
  double c = 0; for (int m = 0; m < M; m++) { c += b[m]; cb[m] = c; }
  double s = 0; for (int m = 0; m < M; m++) s += a[m] * cb[M - 1 - m];
  return s;
}

// [[Rcpp::export(.exact_pi_cpp)]]
List exact_pi_cpp(NumericMatrix W, IntegerVector counts, IntegerVector self, IntegerVector targets,
                  int n_read, int nodes, double window, NumericMatrix Wz) {
  const int R = W.nrow(), A = W.ncol(), T = targets.size(), Z = Wz.ncol();
  const int M = n_read;
  if (counts.size() != A) stop("counts must have one entry per author (column of W)");
  if (self.size() != R) stop("self must have one entry per reader (row of W)");
  if (Z > 0 && Wz.nrow() != R) stop("Wz must have one row per reader");
  if (n_read < 1) stop("n_read must be at least 1");
  std::vector<int> tg(targets.begin(), targets.end()), is_target(A, -1);
  for (int s = 0; s < T; s++) {
    if (tg[s] < 0 || tg[s] >= A) stop("target index out of range");
    if (counts[tg[s]] < 1) stop("target author %d posts no articles", tg[s] + 1);
    is_target[tg[s]] = s;
  }
  for (int a = 0; a < A; a++) if (counts[a] < 0) stop("counts must be non-negative");
  // plain copies for the parallel region
  std::vector<double> w(W.begin(), W.end());          // column-major: w[r + R * k]
  std::vector<double> wz(Wz.begin(), Wz.end());
  std::vector<int> cnt(counts.begin(), counts.end()), slf(self.begin(), self.end());
  // pool size per reader (articles with positive weight, own excluded); same check as the simulator
  std::vector<int> K(R, 0);
  for (int r = 0; r < R; r++) {
    long long k = 0;
    for (int a = 0; a < A; a++) if (a != slf[r] && w[r + (size_t)R * a] > 0) k += cnt[a];
    if (k < n_read) stop("reader %d has only %d articles with positive weight, fewer than n_read = %d", r + 1, (int)k, n_read);
    K[r] = (int)k;
  }
  const int n2 = std::max(2, nodes / 2);
  std::vector<double> gx, gw, hx, hw; gauss_legendre(nodes, gx, gw); gauss_legendre(n2, hx, hw);
  const double L_SCALE = 8.0;      // max (panel width) x (weight) for live exponentials
  const double D_MU = 400.0;       // max change in expected arrivals across a panel
  const double D_STEP = 0.8 * std::sqrt((double)n_read);   // max change in expected arrivals between neighbouring nodes
  const double TOL = 1e-12;        // agreement of the 96- and 48-node rules on a panel
  const int MAX_PANELS = 20000;
  std::vector<double> pi((size_t)R * T, 0.0), piz((size_t)R * Z, 0.0);
  std::vector<int> npanels(R, 0), flag_tail(R, 0), flag_cap(R, 0), was_split(R, 0);

  #pragma omp parallel
  {
    std::vector<double> O(M), cb(M), tmp(M), wr(A), Bf((size_t)T * M), Bm((size_t)T * M),
        Pre((size_t)(T + 1) * M), Suf((size_t)(T + 1) * M), acc(T + Z), acc2(T + Z), live;
    #pragma omp for schedule(dynamic)
    for (int r = 0; r < R; r++) {
      for (int a = 0; a < A; a++) wr[a] = w[r + (size_t)R * a];
      const int me = slf[r];
      auto mu = [&](double t) { double s = 0; for (int a = 0; a < A; a++) if (a != me && wr[a] > 0) s += cnt[a] * (1 - std::exp(-wr[a] * t)); return s; };
      auto tfor = [&](double target) { double lo = 0, hi = 1; while (mu(hi) < target) hi *= 2;
        for (int it = 0; it < 200; it++) { double m = 0.5 * (lo + hi); if (mu(m) < target) lo = m; else hi = m; } return 0.5 * (lo + hi); };
      // P(at most mmax pool articles arrived by t): checks that the window brackets the integral
      auto pool_cdf = [&](double t, int mmax) {
        std::vector<double> D(mmax + 1, 0.0); D[0] = 1;
        for (int a = 0; a < A; a++) {
          if (a == me || wr[a] <= 0) continue;
          const double p = 1 - std::exp(-wr[a] * t);
          for (int c = 0; c < cnt[a]; c++) { for (int m = mmax; m >= 1; m--) D[m] = D[m] * (1 - p) + D[m - 1] * p; D[0] *= (1 - p); }
        }
        double s = 0; for (int m = 0; m <= mmax; m++) s += D[m]; return s; };
      // weight of target s and marginal article z for this reader (0 if never shown)
      auto wt_of = [&](int i) { if (i < T) { const int a = tg[i]; return (a == me) ? 0.0 : std::max(0.0, wr[a]); }
                                return std::max(0.0, wz[r + (size_t)R * (i - T)]); };

      // ---- window: the paper's, widened only where its bracketing assumption fails ----
      double tlo = tfor(std::max(1.0, (double)(n_read - 1) - window));
      if (1 - pool_cdf(tlo, M - 1) > 1e-13) tlo = 0;              // n_read arrivals already possible below t_lo
      std::vector<double> edges; edges.push_back(tlo);
      double thi = tfor(std::min((double)K[r] - 0.5, (double)(n_read - 1) + window)); edges.push_back(thi);
      {
        const int mm = (K[r] > n_read) ? M : M - 1;              // K == n_read: targets are always shown; only marginal articles need the tail
        int it = 0;
        while (pool_cdf(thi, mm) > 1e-14 && it < 60) { thi = tlo + 2 * (thi - tlo); edges.push_back(thi); it++; }
        if (it == 60 && pool_cdf(thi, mm) > 1e-14) flag_tail[r] = 1;
      }

      // ---- integral of every target and marginal article over one panel ----
      auto panel = [&](double e0, double e1, const std::vector<double>& qx, const std::vector<double>& qw, std::vector<double>& out) {
        std::fill(out.begin(), out.end(), 0.0);
        for (size_t g = 0; g < qx.size(); g++) {
          const double t = 0.5 * (e1 - e0) * qx[g] + 0.5 * (e1 + e0), wt = 0.5 * (e1 - e0) * qw[g];
          std::fill(O.begin(), O.end(), 0.0); O[0] = 1;                 // non-target authors: Poisson-binomial
          for (int a = 0; a < A; a++) {
            if (a == me || is_target[a] >= 0 || wr[a] <= 0) continue;
            const double p = 1 - std::exp(-wr[a] * t);
            for (int c = 0; c < cnt[a]; c++) { for (int m = M - 1; m >= 1; m--) O[m] = O[m] * (1 - p) + O[m - 1] * p; O[0] *= (1 - p); }
          }
          for (int s = 0; s < T; s++) {                                 // target authors: all articles (Bf), all but one (Bm)
            const int a = tg[s]; const double p = (a == me || wr[a] <= 0) ? 0.0 : 1 - std::exp(-wr[a] * t);
            binom_pmf(cnt[a], p, M, &Bf[(size_t)s * M]);
            binom_pmf(cnt[a] - 1, p, M, &Bm[(size_t)s * M]);
          }
          std::copy(O.begin(), O.end(), Pre.begin());                   // Pre[s] = O * Bf[0..s-1], Suf[s] = Bf[s..T-1]
          for (int s = 0; s < T; s++) conv(&Pre[(size_t)s * M], &Bf[(size_t)s * M], M, &Pre[(size_t)(s + 1) * M]);
          std::fill(Suf.begin() + (size_t)T * M, Suf.begin() + (size_t)(T + 1) * M, 0.0); Suf[(size_t)T * M] = 1;
          for (int s = T - 1; s >= 0; s--) conv(&Suf[(size_t)(s + 1) * M], &Bf[(size_t)s * M], M, &Suf[(size_t)s * M]);
          for (int s = 0; s < T; s++) {
            const double ws = wt_of(s); if (ws <= 0) continue;
            conv(&Pre[(size_t)s * M], &Suf[(size_t)(s + 1) * M], M, tmp.data());
            out[s] += wt * ws * std::exp(-ws * t) * conv_mass(tmp.data(), &Bm[(size_t)s * M], M, cb);
          }
          if (Z > 0) {
            double F = 0; for (int m = 0; m < M; m++) F += Pre[(size_t)T * M + m];
            for (int z = 0; z < Z; z++) { const double wzz = wt_of(T + z); if (wzz > 0) out[T + z] += wt * wzz * std::exp(-wzz * t) * F; }
          }
        }
      };

      // ---- panels: split by time scale and by arrivals, then check 96 vs 48 nodes on each ----
      live.clear(); for (int i = 0; i < T + Z; i++) { const double v = wt_of(i); if (v > 0) live.push_back(v); }
      std::sort(live.begin(), live.end());
      auto needs_split = [&](double a, double b) {
        double wmax = 0; for (double v : live) if (v * a < 40) wmax = v;        // largest weight not yet decayed at a
        if (wmax * (b - a) > L_SCALE || mu(b) - mu(a) > D_MU) return true;
        double prev = mu(a);                                                     // nodes of the panel, in order
        for (int g = 0; g < nodes; g++) { const double m = mu(0.5 * (b - a) * gx[g] + 0.5 * (b + a));
          if (m - prev > D_STEP) return true;
          prev = m; }
        return mu(b) - prev > D_STEP; };
      std::vector<std::pair<double, double>> stack, pans;
      for (size_t e = edges.size() - 1; e >= 1; e--) stack.emplace_back(edges[e - 1], edges[e]);
      bool split = false;
      while (!stack.empty()) {
        auto pr = stack.back(); stack.pop_back();
        if ((int)(pans.size() + stack.size()) < MAX_PANELS && needs_split(pr.first, pr.second)) {
          const double m = (pr.first == 0) ? pr.second / 16 : 0.5 * (pr.first + pr.second);   // geometric towards 0
          stack.emplace_back(m, pr.second); stack.emplace_back(pr.first, m); split = true;
        } else pans.push_back(pr);
      }
      std::vector<double> tot(T + Z, 0.0);
      for (int i = 0; i < T; i++) tot[i] = 1 - std::exp(-wt_of(i) * tlo);       // below the window
      for (int z = 0; z < Z; z++) tot[T + z] = 1 - std::exp(-wt_of(T + z) * tlo);
      int used = 0;
      {                                                                          // every panel: 96 against 48 nodes
        std::vector<std::pair<double, double>> q(pans.rbegin(), pans.rend());
        while (!q.empty()) {
          auto pr = q.back(); q.pop_back(); used++;
          panel(pr.first, pr.second, gx, gw, acc); panel(pr.first, pr.second, hx, hw, acc2);
          double d = 0; for (int i = 0; i < T + Z; i++) d = std::max(d, std::fabs(acc[i] - acc2[i]));
          if (d > TOL && used + (int)q.size() < MAX_PANELS && pr.second - pr.first > 1e-12 * (1 + pr.second)) {
            const double m = 0.5 * (pr.first + pr.second); q.emplace_back(m, pr.second); q.emplace_back(pr.first, m); used--;
          } else {
            if (d > TOL) flag_cap[r] = 1;
            for (int i = 0; i < T + Z; i++) tot[i] += acc[i];
          }
        }
      }
      npanels[r] = used; was_split[r] = split ? 1 : 0;
      for (int s = 0; s < T; s++) { const int a = tg[s];
        pi[r + (size_t)R * s] = (a == me || wr[a] <= 0) ? 0.0 : (K[r] == n_read ? 1.0 : tot[s]); }
      for (int z = 0; z < Z; z++) piz[r + (size_t)R * z] = wt_of(T + z) <= 0 ? 0.0 : tot[T + z];
    }
  }
  NumericMatrix PI(R, T), PIZ(R, Z);
  std::copy(pi.begin(), pi.end(), PI.begin()); std::copy(piz.begin(), piz.end(), PIZ.begin());
  int nt = 0, nc = 0; for (int r = 0; r < R; r++) { nt += flag_tail[r]; nc += flag_cap[r]; }
  return List::create(_["pi"] = PI, _["pi_marginal"] = PIZ, _["pool_size"] = IntegerVector(K.begin(), K.end()),
                      _["panels"] = IntegerVector(npanels.begin(), npanels.end()),
                      _["split"] = LogicalVector(was_split.begin(), was_split.end()),
                      _["n_tail_unconverged"] = nt, _["n_panel_unconverged"] = nc);
}
