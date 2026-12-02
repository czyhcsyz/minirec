// Random numbers addressed by (seed, day, reader, article, purpose), and draws by exponential keys.
//
// Every uniform is a hash of its address (splitmix64), not the next value of a stream. A reader
// therefore gets the same number for the same article whatever else is in the pool, however readers
// are split into blocks, and under any rule: runs with the same seed are paired automatically.
#include <Rcpp.h>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace Rcpp;

static inline uint64_t mix64(uint64_t z) {
  z += 0x9E3779B97F4A7C15ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}
static inline double unif_at(uint64_t seed, uint64_t day, uint64_t reader, uint64_t article, uint64_t purpose) {
  uint64_t h = mix64(seed);
  h = mix64(h ^ day); h = mix64(h ^ reader); h = mix64(h ^ article); h = mix64(h ^ purpose);
  return ((h >> 11) + 0.5) * (1.0 / 9007199254740992.0);   // in (0, 1), never 0 or 1
}

// [[Rcpp::export(.unif_outer)]]
NumericMatrix unif_outer(double seed, double day, NumericVector readers, NumericVector articles, int purpose) {
  const int R = readers.size(), A = articles.size();
  NumericMatrix U(R, A);
  for (int a = 0; a < A; a++) for (int r = 0; r < R; r++)
    U(r, a) = unif_at((uint64_t)seed, (uint64_t)day, (uint64_t)readers[r], (uint64_t)articles[a], (uint64_t)purpose);
  return U;
}

// [[Rcpp::export(.unif_pairs)]]
NumericVector unif_pairs(double seed, double day, NumericVector readers, NumericVector articles, int purpose) {
  const int n = readers.size();
  if (articles.size() != n) stop("readers and articles must have the same length");
  NumericVector u(n);
  for (int i = 0; i < n; i++) u[i] = unif_at((uint64_t)seed, (uint64_t)day, (uint64_t)readers[i], (uint64_t)articles[i], (uint64_t)purpose);
  return u;
}

// For each row: the n columns with the smallest keys -log(U) / W (weight 0 = never drawn); a reader's own
// articles (author == reader id) are skipped. Same distribution as drawing n articles one at a time with
// probability proportional to weight. Weights must be finite and non-negative.
// [[Rcpp::export(.draw_by_keys)]]
IntegerMatrix draw_by_keys(NumericMatrix W, NumericMatrix U, int n, IntegerVector reader_ids, IntegerVector authors) {
  const int R = W.nrow(), A = W.ncol();
  if (authors.size() != A) stop("authors must have one entry per pool article");
  IntegerMatrix out(R, n);
  std::vector<std::pair<double, int>> k; k.reserve(A);
  for (int r = 0; r < R; r++) {
    k.clear();
    for (int a = 0; a < A; a++) {
      const double w = W(r, a);
      if (!(w >= 0) || !std::isfinite(w)) stop("recommendation weight for reader %d is %f; weights must be finite and non-negative", reader_ids[r], w);
      if (w > 0 && authors[a] != reader_ids[r]) k.emplace_back(-std::log(U(r, a)) / w, a);
    }
    if ((int)k.size() < n)
      stop("reader %d has only %d articles with positive weight, fewer than n_read = %d", reader_ids[r], (int)k.size(), n);
    std::partial_sort(k.begin(), k.begin() + n, k.end());
    for (int j = 0; j < n; j++) out(r, j) = k[j].second + 1;
  }
  return out;
}
