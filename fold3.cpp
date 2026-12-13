// Weighted box search. Input times are positive and measured from train-start.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
struct Cell {
  double z, w;
};
extern "C" void fold(int n, const double *t, const double *y, const double *w,
                     int nf, const double *periods, double duration,
                     double *out) {
  double W = 0;
  for (int j = 0; j < n; ++j)
    W += w[j];
  // Fold short segments at a central frequency, then rotate their fine
  // phase histograms for nearby frequencies. Segment drift < 0.05 duration.
  int from[64], to[64], ns = 0;
  for (int j = 0; j < n;) {
    if (ns >= 64)
      return;
    from[ns] = j;
    while (j < n && t[j] - t[from[ns]] < 30)
      ++j;
    to[ns++] = j;
  }
  const int sub = 5;
  std::vector<std::array<Cell, 16384>> hist(ns);
  for (int block = 0; block < nf;) {
    int end = block + 1;
    while (end < nf && periods[end] / periods[block] - 1 < 0.18 * duration / 30)
      ++end;
    double ref = 1 / periods[(block + end) / 2];
    int bins = std::max(16, int(3 / ref / duration + 0.5));
    int fine = sub * bins;
    if (fine * 2 + 1 > 16384)
      return;
    for (int r = 0; r < ns; ++r) {
      auto a = hist[r].data();
      std::fill_n(a, fine + 1, Cell{0, 0});
      for (int j = from[r]; j < to[r]; ++j) {
        double ph = t[j] * ref;
        int k = int((ph - std::floor(ph)) * fine);
        a[k].z += y[j];
        a[k].w += w[j];
      }
      for (int k = 0; k < fine; ++k)
        a[k + fine] = a[k];
      // Precompute the sliding sub-bin sums, using a fresh sum for each.
      for (int k = 0; k < fine; ++k) {
        for (int l = 1; l < sub; ++l) {
          a[k].z += a[k + l].z;
          a[k].w += a[k + l].w;
        }
      }
      for (int k = 0; k < fine; ++k)
        a[k + fine] = a[k];
    }
    for (int i = block; i < end; ++i) {
      double p = periods[i];
      std::array<Cell, 1648> a;
      std::fill_n(a.data(), bins, Cell{0, 0});
      for (int r = 0; r < ns; ++r) {
        double delta = (ref - 1 / p) * 0.5 * (t[from[r]] + t[to[r] - 1]);
        int k = int((delta - std::floor(delta)) * fine + .5);
        auto b = hist[r].data() + k;
        for (int j = 0; j < bins; ++j) {
          a[j].z += b[j * sub].z;
          a[j].w += b[j * sub].w;
        }
      }
      for (int j = 0; j < 6; ++j)
        a[bins + j] = a[j];
      double best = 0, bright = 0;
      int bi = 0, bw = 0;
      for (int j = 0; j < bins; ++j) {
        double z = a[j].z + a[j + 1].z, w0 = a[j].w + a[j + 1].w;
        for (int k = 2; k <= 6; ++k) {
          if (k == 4 || k == 5) {
            z += a[j + k].z;
            w0 += a[j + k].w;
            continue;
          }
          if (w0 > 0.28 * W * k / bins && w0 < 0.25 * W) {
            double q = z * z / (w0 * (1 - w0 / W));
            if (z < 0 && q > best) {
              best = q;
              bi = j;
              bw = k;
            }
            if (z > 0 && q > bright)
              bright = q;
          }
          if (k < 6) {
            z += a[j + k].z;
            w0 += a[j + k].w;
          }
        }
      }
      out[4 * i] = std::sqrt(best);
      out[4 * i + 1] = (bi + 0.5 * bw) * p / bins;
      out[4 * i + 2] = bw * p / bins;
      out[4 * i + 3] = std::sqrt(bright);
    }
    block = end;
  }
}
