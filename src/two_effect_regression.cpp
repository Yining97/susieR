#include <cpp11.hpp>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace cpp11;
using std::max;
using std::min;
using Vec = std::vector<double>;

namespace {
// Read correlations from X'X without materializing a second dense matrix.
constexpr int W = 16;  // tile width affects memory access only
struct LD {
  const double* g;
  int p, m;
  Vec d;
  LD(const doubles_matrix<>& G) : g(REAL(G.data())), p(G.nrow()),
      m((p + W - 1) / W), d(p) {
    if (G.ncol() != p) stop("Expected a square cross-product matrix.");
    for (int i = 0; i < p; ++i) {
      d[i] = g[size_t(i) * p + i];
      if (d[i] == 0) d[i] = 1;  // zero columns have log prior -Inf
    }
  }
  double operator()(int i, int j) const {
    return g[size_t(i) * p + j] / std::sqrt(d[i] * d[j]);
  }
};
}

// Maximum absolute correlation in each off-diagonal tile, once per fit.
[[cpp11::register]]
writable::doubles ter_bounds_cpp(const doubles_matrix<>& G) {
  LD R(G);
  writable::doubles bounds(R.m * R.m);
  for (int a = 0; a < R.m; ++a) {
    check_user_interrupt();
    for (int b = a + 1; b < R.m; ++b) {
      double h = 0;
      for (int i = a * W; i < min(R.p, (a + 1) * W); ++i)
        for (int j = b * W; j < min(R.p, (b + 1) * W); ++j)
          h = max(h, std::abs(R(i, j)));
      bounds[a * R.m + b] = h;
    }
  }
  return bounds;
}

[[cpp11::register]]
writable::list ter_search_cpp(const doubles_matrix<>& G, const doubles& residual,
    const doubles_matrix<>& fitted, const doubles_matrix<>& old, const doubles& lp,
    double s, int active, const doubles& bounds) {
  using namespace cpp11::literals;
  LD R(G);
  const int p = R.p, m = R.m, L = fitted.ncol();
  if (residual.size() != p || lp.size() != p || fitted.nrow() != p ||
      old.nrow() != L || old.ncol() != L || bounds.size() != m*m)
    stop("Inconsistent dimensions in TER.");
  Vec x(p), w(p), prior(m, -INFINITY);
  for (int i = 0; i < p; ++i) prior[i/W] = max(prior[i/W], lp[i]);

  // Approximate conditional SER evidence for ranking row pairs only.
  auto evidence = [&](int j, double beta) {
    double top = s, peak = -INFINITY, sum = 0;
    for (int i = 0; i < p; ++i) {
      double y = x[i] - beta * R(j, i);
      top = max(top, w[i] = y*y);
    }
    for (int i = 0; i < p; ++i)
      peak = max(peak, w[i] = lp[i] + (1 - s/top) * w[i] / (2*s));
    for (double z : w) sum += std::exp(z - peak);
    return max(0., peak + std::log(sum) - 0.5 * std::log(top/s));
  };

  double best = -INFINITY;
  writable::list proposal;
  for (int a = 0; a < L - 1; ++a) for (int b = a + 1; b < L; ++b) {
    if (a < active && b > active) continue;  // exchangeable empty rows
    check_user_interrupt();
    Vec X(m);
    int lead = 0;
    auto marginal = [&](int i) { return lp[i] + x[i]*x[i] / (2*s); };
    for (int i = 0; i < p; ++i) {
      x[i] = (residual[i] + fitted(i,a) + fitted(i,b)) / std::sqrt(R.d[i]);
      X[i/W] = max(X[i/W], std::abs(x[i]));
      if (marginal(i) > marginal(lead)) lead = i;
    }

    // Seed a lower bound, then skip only tiles that cannot beat it.
    int i = -1, j = -1;
    double peak = -INFINITY;
    auto visit = [&](int k, int l) {
      double r = R(k,l), d = 1 - r*r, v = x[l] - r*x[k];
      if (d <= 0) return;
      double score = lp[k] + lp[l] + (x[k]*x[k] + v*v/d) / (2*s);
      if (score > peak || (score == peak && (k < i || (k == i && l < j)))) {
        peak = score;
        i = k;
        j = l;
      }
    };
    for (int k = 0; k < p; ++k) if (k != lead) visit(min(k,lead), max(k,lead));
    for (int u = 0; u < m; ++u) for (int v = u; v < m; ++v) {
      if (u != v) {
        double h = bounds[u*m + v], d = 1 - h*h, y = X[v] + h*X[u];
        if (d > 0 && prior[u] + prior[v] + (X[u]*X[u] + y*y/d) / (2*s) < peak)
          continue;
      }
      for (int k = u*W; k < min(p, (u+1)*W); ++k)
        for (int l = max(k+1, v*W); l < min(p, (v+1)*W); ++l) visit(k,l);
    }
    if (i < 0) continue;
    if (lp[i] - lp[j] + (x[i]*x[i] - x[j]*x[j])/(2*s) < 0) std::swap(i,j);
    double r = R(i,j), d = 1 - r*r;
    double bi = (x[i] - r*x[j])/d, bj = (x[j] - r*x[i])/d;
    double gain = evidence(j,bj) + evidence(i,bi) + r*bi*bj/s - old(a,b);
    if (gain > best) {
      best = gain;
      proposal = writable::list({"a"_nm = as_sexp(a+1), "b"_nm = as_sexp(b+1),
        "j"_nm = as_sexp(j+1), "beta"_nm = as_sexp(bj / std::sqrt(R.d[j]))});
    }
  }
  return proposal;
}
