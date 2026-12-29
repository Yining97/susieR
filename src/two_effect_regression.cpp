#include <cpp11.hpp>
#include <R_ext/BLAS.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

using namespace cpp11;
using std::max;
using std::min;
using Vec = std::vector<double>;

namespace {
constexpr int W = 16, T = 16 * W;  // search tile and BLAS panel widths

// Read a rectangle of the correlation matrix, forming cross-products only
// for the requested columns when the input is a design matrix.
struct LD {
  SEXP input;
  doubles norm, center;
  int p, n;
  LD(const list& d) : norm(d["norm"]), center(d["center"]),
      p(norm.size()), n(as_cpp<int>(d["n"])) {
    input = n ? d["X"] : d["G"];
    if ((center.size() && center.size() != p) ||
        (!Rf_isFunction(input) && (!Rf_isMatrix(input) || Rf_ncols(input) != p ||
                                   Rf_nrows(input) != (n ? n : p))))
      stop("Inconsistent design dimensions in TER.");
  }

  Vec block(int i, int a, int j, int b) const {
    Vec z(size_t(a)*b);
    if (!n) {
      const double* g = REAL(input);
      for (int k = 0; k < b; ++k)
        std::copy_n(g + size_t(j+k)*p + i, a, z.data() + k*a);
    } else if (Rf_isFunction(input)) {
      function prod(input);
      doubles val(prod(i+1, i+a, j+1, j+b));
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
        r /= std::sqrt(norm[i+k] * norm[j+l]);
      }
    return z;
  }
};

// One running maximum per distinct partial residual.
struct Search {
  int a, b, i = -1, j = -1;
  double peak = -INFINITY, r = 0;
  Vec x, cap;
  Search(int a, int b, int p, int m) : a(a), b(b), x(p), cap(m) {}
  void visit(int k, int l, double rho, const doubles& lp, double s) {
    double d = 1 - rho*rho, v = x[l] - rho*x[k];
    if (d <= 0) return;
    double score = lp[k] + lp[l] + (x[k]*x[k] + v*v/d) / (2*s);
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
  doubles diag(design["d"]);
  if (residual.size() != p || lp.size() != p || fitted.nrow() != p ||
      old.nrow() != L || old.ncol() != L || diag.size() != p)
    stop("Inconsistent dimensions in TER.");

  // Only lead and winning columns are needed outside the tile scan.
  std::map<int, Vec> cols;
  auto column = [&](int j) -> const Vec& {
    auto& col = cols[j];
    if (col.empty()) col = R.block(0,p,j,1);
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
    auto marginal = [&](int i) { return lp[i] + q.x[i]*q.x[i] / (2*s); };
    for (int i = 0; i < p; ++i) {
      q.x[i] = (residual[i] + fitted(i,a) + fitted(i,b)) / std::sqrt(diag[i] > 0 ? diag[i] : 1);
      q.cap[i/W] = max(q.cap[i/W], std::abs(q.x[i]));
      if (marginal(i) > marginal(lead)) lead = i;
    }
    const auto& col = column(lead);
    for (int k = 0; k < p; ++k) if (k != lead)
      q.visit(min(k,lead), max(k,lead), col[k], lp, s);
  }

  // Share each panel across all searches. On later passes, load it only
  // if at least one of its tiles can improve an incumbent.
  bool first = Rf_isNull(design["bounds"]);
  R_xlen_t count = R_xlen_t(m)*(m+1)/2;
  writable::doubles bounds = first ? writable::doubles(count) : writable::doubles(design["bounds"]);
  if (bounds.size() != count) stop("Invalid number of search bounds.");
  const int width = first || Rf_isFunction(R.input) ? T : W;
  for (int i = 0; i < p; i += width) for (int j = i; j < p; j += width) {
    if (j == i) check_user_interrupt();
    int a = min(width, p-i), b = min(width, p-j);
    Vec tile;
    auto load = [&]() { if (tile.empty()) tile = R.block(i,a,j,b); };
    for (int u = i; u < i+a; u += W) for (int v = max(j,u); v < j+b; v += W) {
      int U = u/W, V = v/W, end = min(u+W,p), stop = min(v+W,p);
      auto corr = [&](int k,int l) { return tile[(l-j)*a+k-i]; };
      R_xlen_t pos = R_xlen_t(V)*(V+1)/2 + U;
      double h = 0;
      if (first) {
        load();
        for (int l = v; l < stop; ++l) for (int k = u; k < end; ++k)
          h = max(h, std::abs(corr(k,l)));
        bounds[pos] = h;
      } else h = bounds[pos];
      double d = 1-h*h;
      for (auto& q : queries) {
        double x = q.cap[U], y = q.cap[V] + h*x;
        if (U != V && d > 0 && prior[U] + prior[V] + (x*x + y*y/d)/(2*s) < q.peak)
          continue;
        load();
        for (int l = v; l < stop; ++l) for (int k = u; k < min(end,l); ++k)
          q.visit(k,l,corr(k,l),lp,s);
      }
    }
  }

  Vec w(p);
  double best = -INFINITY;
  writable::list proposal;
  for (auto& q : queries) {
    if (q.i < 0) continue;
    const auto& x = q.x;
    int i = q.i, j = q.j;
    auto evidence = [&](int j, double beta) {
      const auto& col = column(j);
      double top = s, peak = -INFINITY, sum = 0;
      for (int k = 0; k < p; ++k) {
        double y = x[k] - beta * col[k];
        top = max(top, w[k] = y*y);
      }
      for (int k = 0; k < p; ++k)
        peak = max(peak, w[k] = lp[k] + (1 - s/top) * w[k] / (2*s));
      for (double z : w) sum += std::exp(z - peak);
      return max(0., peak + std::log(sum) - 0.5 * std::log(top/s));
    };
    if (lp[i] - lp[j] + (x[i]*x[i] - x[j]*x[j])/(2*s) < 0) std::swap(i,j);
    double r = q.r, d = 1-r*r;
    double bi = (x[i] - r*x[j])/d, bj = (x[j] - r*x[i])/d;
    double gain = evidence(j,bj) + evidence(i,bi) + r*bi*bj/s - old(q.a,q.b);
    if (gain > best) {
      best = gain;
      proposal = writable::list({"a"_nm = as_sexp(q.a+1), "b"_nm = as_sexp(q.b+1),
        "j"_nm = as_sexp(j+1), "beta"_nm = as_sexp(bj / std::sqrt(diag[j])),
        "bounds"_nm = static_cast<SEXP>(bounds)});
    }
  }
  return proposal;
}
