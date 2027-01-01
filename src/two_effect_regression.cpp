#define USE_FC_LEN_T
#include <cpp11.hpp>
#include <R_ext/BLAS.h>
#ifndef FCONE
#define FCONE
#endif
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <vector>

using namespace cpp11;
using std::max;
using std::min;

namespace {
using Vec = std::vector<double>;
constexpr double eps = std::numeric_limits<double>::epsilon();
constexpr int W = 16, T = 16 * W;  // search tile and BLAS panel widths

// Read a rectangle of the correlation matrix, forming cross-products only
// for the requested columns when the input is a design matrix.
struct LD {
  SEXP input;
  doubles norm, center;
  int p, n;
  bool sparse;
  explicit LD(const list& d) : norm(d["norm"]), center(d["center"]),
      p(norm.size()), n(as_cpp<int>(d["n"])) {
    input = n ? d["X"] : d["G"];
    sparse = n && Rf_isFunction(input);
    if ((center.size() && center.size() != p) ||
        (!sparse && (!Rf_isMatrix(input) || TYPEOF(input) != REALSXP ||
                     Rf_ncols(input) != p || Rf_nrows(input) != (n ? n : p))))
      stop("Inconsistent design dimensions in TER.");
  }

  // Near rank one, 1 - |r| is half the squared distance between unit columns.
  double correlation(int i, int j, double sign) const {
    doubles pair;
    if (sparse) {
      pair = doubles(function(input)(i+1, j+1));
      if (pair.size() != R_xlen_t(2)*n) stop("Invalid column size.");
    }
    const double* x = sparse ? REAL(pair) : REAL(input) + size_t(i)*n;
    const double* y = sparse ? x + n : REAL(input) + size_t(j)*n;
    double cx = center.size() ? center[i] : 0, cy = center.size() ? center[j] : 0;
    double ss = 0;
    for (int k = 0; k < n; ++k) {
      double z = (x[k] - cx)/norm[i] - sign*(y[k] - cy)/norm[j];
      ss += z*z;
    }
    return sign * (1 - ss/2);
  }

  void block(int i, int a, int j, int b, Vec& z) const {
    z.resize(size_t(a) * b);
    const double* d = REAL(norm);
    if (!n) {
      const double* g = REAL(input) + size_t(j)*p + i;
      for (int l = 0; l < b; ++l)
        for (int k = 0; k < a; ++k)
          z[l*a+k] = g[size_t(l)*p+k] / (d[i+k] * d[j+l]);
      return;
    }
    if (sparse) {
      function prod(input);
      doubles val(prod(i+1, j+1, i+a, j+b));
      if (val.size() != R_xlen_t(a)*b) stop("Invalid cross-product size.");
      std::copy(val.begin(), val.end(), z.begin());
    } else {
      const double* x = REAL(input);
      const double one = 1, zero = 0;
      F77_CALL(dgemm)("T", "N", &a, &b, &n, &one, x + size_t(i)*n, &n,
                       x + size_t(j)*n, &n, &zero, z.data(), &a FCONE FCONE);
    }
    for (int l = 0; l < b; ++l)
      for (int k = 0; k < a; ++k) {
        double& r = z[l*a+k];
        if (center.size()) r -= n * center[i+k] * center[j+l];
        r /= d[i+k] * d[j+l];
        if (std::abs(r) >= 1 - n*eps && i+k != j+l)
          r = correlation(i+k, j+l, std::copysign(1., r));
      }
  }
};

// The same quadratic gives the tile bound at the most adverse correlation.
double joint(double x, double y, double r) {
  double z = y - r*x;
  return x*x + z*z / ((1 - r) * (1 + r));
}

// One running maximum per distinct partial residual.
struct Search {
  int a, b, i = -1, j = -1;
  double peak = -INFINITY, r = 0;
  Vec x, cap;
  Search(int a, int b, int p, int m) : a(a), b(b), x(p), cap(m) {}
  void visit(int k, int l, double rho, const double* lp, double s) {
    if (std::abs(rho) >= 1 - 2*eps) return;
    double score = lp[k] + lp[l] + joint(x[k], x[l], rho) / (2*s);
    if (score > peak || (score == peak && (k < i || (k == i && l < j)))) {
      peak = score;
      i = k;
      j = l;
      r = rho;
    }
  }
};
}

[[cpp11::register]]
writable::list ter_search_cpp(const list& design, const doubles& residual,
    const doubles_matrix<>& fitted, const doubles_matrix<>& old, const doubles& lp,
    double s, int active) {
  using namespace cpp11::literals;
  LD R(design);
  const int p = R.p, m = (p+W-1)/W, L = fitted.ncol();
  const double* log_prior = REAL(lp);
  doubles scale(design["scale"]);
  if (residual.size() != p || lp.size() != p || fitted.nrow() != p ||
      old.nrow() != L || old.ncol() != L || scale.size() != p)
    stop("Inconsistent dimensions in TER.");

  // Only lead and winning columns are needed outside the tile scan.
  std::map<int, Vec> cols;
  auto column = [&](int j) -> const Vec& {
    auto& col = cols[j];
    if (col.empty()) R.block(0, p, j, 1, col);
    return col;
  };
  Vec prior(m, -INFINITY);
  for (int i = 0; i < p; ++i) prior[i/W] = max(prior[i/W], lp[i]);
  std::vector<Search> queries;
  for (int a = 0; a < L-1; ++a) for (int b = a+1; b < L; ++b) {
    if (a < active && b > active) continue;
    queries.emplace_back(a,b,p,m);
    auto& q = queries.back();
    int lead = 0;
    double peak = -INFINITY;
    for (int i = 0; i < p; ++i) {
      q.x[i] = (residual[i] + fitted(i,a) + fitted(i,b)) / scale[i];
      q.cap[i/W] = max(q.cap[i/W], std::abs(q.x[i]));
      double score = lp[i] + q.x[i]*q.x[i] / (2*s);
      if (score > peak) { peak = score; lead = i; }
    }
    const auto& col = column(lead);
    for (int k = 0; k < p; ++k) if (k != lead)
      q.visit(min(k,lead), max(k,lead), col[k], log_prior, s);
  }

  // Share each panel across all searches. On later passes, load it only
  // if at least one of its tiles can improve an incumbent.
  bool first = Rf_isNull(design["bounds"]);
  R_xlen_t count = R_xlen_t(m)*(m-1)/2;
  writable::doubles bounds = first ? writable::doubles(count) : writable::doubles(design["bounds"]);
  if (bounds.size() != count) stop("Invalid number of search bounds.");
  const int width = first || R.sparse ? T : W;
  Vec tile;
  for (int i = 0; i < p; i += width) for (int j = i; j < p; j += width) {
    if (j == i) check_user_interrupt();
    int a = min(width, p-i), b = min(width, p-j);
    bool loaded = first;
    if (first) R.block(i, a, j, b, tile);
    for (int v = j; v < j+b; v += W) for (int u = i; u < i+a && u <= v; u += W) {
      int U = u/W, V = v/W, end = min(u+W,p), stop = min(v+W,p);
      auto corr = [&](int k,int l) { return tile[(l-j)*a+k-i]; };
      double h = 1;  // diagonal tiles cannot be pruned
      if (U != V) {
        R_xlen_t pos = R_xlen_t(V)*(V-1)/2 + U;
        if (first) {
          h = 0;
          for (int l = v; l < stop; ++l) for (int k = u; k < end; ++k)
            h = max(h, std::abs(corr(k,l)));
          bounds[pos] = h;
        } else h = bounds[pos];
      }
      for (auto& q : queries) {
        if (h < 1 && prior[U] + prior[V] + joint(q.cap[U], q.cap[V], -h)/(2*s) < q.peak)
          continue;
        if (!loaded) R.block(i, a, j, b, tile);
        loaded = true;
        for (int l = v; l < stop; ++l) for (int k = u; k < min(end,l); ++k)
          q.visit(k, l, corr(k,l), log_prior, s);
      }
    }
  }

  Vec w(p);
  double best = -INFINITY;
  writable::list proposal;
  for (const auto& q : queries) {
    if (q.i < 0) continue;
    const auto& x = q.x;
    int i = q.i, j = q.j;
    auto evidence = [&](int j, double beta) {
      const auto& col = column(j);
      double top = s, peak = -INFINITY, sum = 0;
      for (int k = 0; k < p; ++k) {
        double y = x[k] - beta * col[k];
        w[k] = std::isfinite(lp[k]) ? y*y : 0;
        top = max(top, w[k]);
      }
      for (int k = 0; k < p; ++k)
        peak = max(peak, w[k] = log_prior[k] + (1 - s/top) * w[k] / (2*s));
      for (double z : w) sum += std::exp(z - peak);
      return max(0., peak + std::log(sum) - 0.5 * std::log(top/s));
    };
    if (lp[i] - lp[j] + (x[i]*x[i] - x[j]*x[j])/(2*s) < 0) std::swap(i,j);
    double r = q.r, d = (1 - r) * (1 + r);
    double bi = (x[i] - r*x[j])/d, bj = (x[j] - r*x[i])/d;
    double gain = evidence(j,bj) + evidence(i,bi) + r*bi*bj/s - old(q.a,q.b);
    if (gain > best) {
      best = gain;
      proposal = writable::list({"a"_nm = as_sexp(q.a+1), "b"_nm = as_sexp(q.b+1),
        "i"_nm = as_sexp(i+1), "j"_nm = as_sexp(j+1), "beta"_nm = as_sexp(bj / scale[j]),
        "bounds"_nm = static_cast<SEXP>(bounds)});
    }
  }
  return proposal;
}
