#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
using namespace Rcpp;

// Site-marginal likelihoods at K and 2K using the exact consecutive-mass ratio.
// [[Rcpp::export]]
List site_loglik(NumericMatrix y, NumericMatrix det, NumericMatrix mu,
                 NumericVector size, IntegerVector K) {
  const int draws = mu.nrow(), sites = y.nrow();
  const bool nb = size.size() != 0;
  NumericMatrix base(draws, sites), twice(draws, sites);
  int used = 0;
  std::vector<std::vector<int>> obs(sites), columns(sites);
  for (int j = 0; j < y.ncol(); ++j)
    for (int i = 0; i < sites; ++i)
      if (!NumericVector::is_na(y(i,j))) {
        obs[i].push_back(int(y(i,j)));
        columns[i].push_back(used++);
      }
  if (used != det.ncol() || det.nrow() != draws) stop("Detection design mismatch");
  for (int i = 0; i < sites; ++i) {
    const std::vector<int>& q = obs[i];
    const int lo = *std::max_element(q.begin(), q.end()), hi = 2 * K[i];
    if (K[i] < lo) stop("Ceiling below observed counts");
    std::vector<double> log_n(hi + 1), log_obs_ratio(hi + 1);
    for (int n = lo; n < hi; ++n) {
      log_n[n] = std::log(n + 1.0);
      for (int o : q) log_obs_ratio[n] += log_n[n] - std::log(n + 1.0 - o);
    }
    for (int s = 0; s < draws; ++s) {
      const double lam = mu(s,i), k = nb ? size[s] : 1.0;
      if (!std::isfinite(lam) || lam <= 0 || k <= 0) stop("Invalid state parameter");
      double term = nb ? R::dnbinom_mu(lo, k, lam, true) : R::dpois(lo, lam, true);
      double fixed = nb ? std::log(lam) - std::log(lam + k) : std::log(lam);
      for (unsigned int t = 0; t < q.size(); ++t) {
        const double p = det(s, columns[i][t]);
        if (p <= 0 || p >= 1) stop("Detection probability on numerical boundary");
        term += R::dbinom(q[t], lo, p, true);
        fixed += std::log1p(-p);
      }
      double m = term, mass = 1.0;
      if (lo == K[i]) base(s,i) = m;
      for (int n = lo; n < hi; ++n) {
        term += fixed + log_obs_ratio[n] - log_n[n] + (nb ? std::log(n + k) : 0.0);
        if (term > m) {
          mass = mass * std::exp(m - term) + 1.0;
          m = term;
        } else {
          mass += std::exp(term - m);
        }
        if (n + 1 == K[i]) base(s,i) = m + std::log(mass);
      }
      twice(s,i) = m + std::log(mass);
    }
    Rcpp::checkUserInterrupt();
  }
  return List::create(base, twice);
}
