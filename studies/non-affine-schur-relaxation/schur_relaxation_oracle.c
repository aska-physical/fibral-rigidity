// Standalone exact oracle for the fixed cells. No certificate or input files.
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
typedef __int128 I;
typedef struct {
  I n, d;
} Q;
static void check(bool ok) {
  if (!ok) {
    fputs("oracle check failed\n", stderr);
    exit(EXIT_FAILURE);
  }
}
static I gcd(I a, I b) {
  while (b) {
    I r = a % b;
    a = b;
    b = r;
  }
  return a < 0 ? -a : a;
}
static I product(I a, I b) {
  I c;
  check(!__builtin_mul_overflow(a, b, &c));
  return c;
}
static Q rat(I n, I d) {
  check(d != 0);
  I g = gcd(n, d);
  if (d < 0)
    g = -g;
  return (Q){n / g, d / g};
}
static Q num(I n) { return (Q){n, 1}; }
static Q plus(Q x, Q y) {
  I g = gcd(x.d, y.d), z;
  check(!__builtin_add_overflow(product(x.n, y.d / g), product(y.n, x.d / g),
                                &z));
  return rat(z, product(x.d / g, y.d));
}
static Q minus(Q x, Q y) { return plus(x, rat(y.n, -y.d)); }
static Q times(Q x, Q y) {
  I a = gcd(x.n, y.d), b = gcd(y.n, x.d);
  return rat(product(x.n / a, y.n / b), product(x.d / b, y.d / a));
}
static Q over(Q x, Q y) { return times(x, rat(y.d, y.n)); }
static void integer(I x) {
  if (x < 0) {
    putchar('-');
    x = -x;
  }
  if (x >= 10)
    integer(x / 10);
  putchar('0' + (int)(x % 10));
}
static void fraction(Q x) {
  putchar('"');
  integer(x.n);
  if (x.d != 1) {
    putchar('/');
    integer(x.d);
  }
  putchar('"');
}

enum { MAX_BARS = 24, MAX_U = 9, MAX_E = 6 };
typedef struct {
  int r, c;
  Q a[MAX_BARS][MAX_U + MAX_E];
} M;
static M zeros(int r, int c) {
  check(r <= MAX_BARS && c <= MAX_U + MAX_E);
  M m = {.r = r, .c = c};
  for (int i = 0; i < r; i++)
    for (int j = 0; j < c; j++)
      m.a[i][j] = num(0);
  return m;
}
static void matrix(M m, bool integral) {
  putchar('[');
  for (int i = 0; i < m.r; i++) {
    if (i)
      putchar(',');
    putchar('[');
    for (int j = 0; j < m.c; j++) {
      if (j)
        putchar(',');
      Q x = m.a[i][j];
      if (integral) {
        check(x.d == 1);
        integer(x.n);
      } else
        fraction(x);
    }
    putchar(']');
  }
  putchar(']');
}
static M multiply(M a, M b) {
  check(a.c == b.r);
  M m = zeros(a.r, b.c);
  for (int i = 0; i < a.r; i++)
    for (int k = 0; k < a.c; k++)
      for (int j = 0; j < b.c; j++)
        m.a[i][j] = plus(m.a[i][j], times(a.a[i][k], b.a[k][j]));
  return m;
}
// A^T diag(w) B, with identity weights when w is null.
static M gram(M a, M b, const Q *w) {
  check(a.r == b.r);
  M m = zeros(a.c, b.c);
  for (int k = 0; k < a.r; k++)
    for (int i = 0; i < a.c; i++)
      for (int j = 0; j < b.c; j++) {
        Q term = times(a.a[k][i], b.a[k][j]);
        m.a[i][j] = plus(m.a[i][j], w ? times(term, w[k]) : term);
      }
  return m;
}
static M combine(M a, M b, int sign, int volume) {
  check(a.r == b.r && a.c == b.c);
  for (int i = 0; i < a.r; i++)
    for (int j = 0; j < a.c; j++)
      a.a[i][j] =
          over(plus(a.a[i][j], times(num(sign), b.a[i][j])), num(volume));
  return a;
}
static bool equal(M a, M b) {
  if (a.r != b.r || a.c != b.c)
    return false;
  for (int i = 0; i < a.r; i++)
    for (int j = 0; j < a.c; j++)
      if (minus(a.a[i][j], b.a[i][j]).n)
        return false;
  return true;
}
enum Status { FULL, FLOPPY, INCOMPATIBLE };
static const char *const labels[] = {
    "FULL_RANK_SCHUR", "COMPATIBLE_FLOPPY_MODE", "INCOMPATIBLE_MECHANISM"};
typedef struct {
  M u, basis;
  int rank;
  Q det;
  enum Status status;
} Solution;
// Reduce [K | -L] with pivots restricted to K. Free variables are set to zero.
static Solution solve(M k, M l) {
  int n = k.r, t = l.c, pivot[MAX_U] = {0}, rank = 0;
  check(n <= MAX_U && k.c == n && l.r == n && t <= MAX_E);
  Solution s = {.u = zeros(n, t), .basis = zeros(n, n), .det = num(1)};
  for (int i = 0; i < n; i++)
    for (int j = 0; j < t; j++)
      k.a[i][n + j] = minus(num(0), l.a[i][j]);
  for (int c = 0; c < n; c++) {
    int p = rank;
    while (p < n && !k.a[p][c].n)
      p++;
    if (p == n)
      continue;
    if (p != rank) {
      for (int j = 0; j < n + t; j++) {
        Q tmp = k.a[p][j];
        k.a[p][j] = k.a[rank][j];
        k.a[rank][j] = tmp;
      }
      s.det = minus(num(0), s.det);
    }
    Q d = k.a[rank][c];
    s.det = times(s.det, d);
    for (int j = 0; j < n + t; j++)
      k.a[rank][j] = over(k.a[rank][j], d);
    for (int i = 0; i < n; i++)
      if (i != rank) {
        Q f = k.a[i][c];
        for (int j = 0; j < n + t; j++)
          k.a[i][j] = minus(k.a[i][j], times(f, k.a[rank][j]));
      }
    pivot[c] = ++rank;
  }
  s.rank = rank;
  s.status = rank == n ? FULL : FLOPPY;
  if (rank < n)
    s.det = num(0);
  for (int i = rank; i < n; i++)
    for (int j = 0; j < t; j++)
      if (k.a[i][n + j].n)
        s.status = INCOMPATIBLE;
  s.basis.r = 0;
  for (int c = 0; c < n; c++) {
    if (pivot[c]) {
      for (int j = 0; j < t; j++)
        s.u.a[c][j] = k.a[pivot[c] - 1][n + j];
    } else {
      Q *row = s.basis.a[s.basis.r++];
      row[c] = num(1);
      I scale = 1;
      for (int i = 0; i < n; i++)
        if (pivot[i]) {
          row[i] = minus(num(0), k.a[pivot[i] - 1][c]);
          scale = product(scale / gcd(scale, row[i].d), row[i].d);
        }
      int first = 0;
      while (!row[first].n)
        first++;
      if (row[first].n < 0)
        scale = -scale;
      for (int i = 0; i < n; i++)
        row[i] = times(row[i], num(scale));
    }
  }
  return s;
}
// PSD specialization of symmetric elimination. A zero pivot needs a zero row.
static int psd_rank(M m) {
  int rank = 0;
  for (int i = 0; i < m.r; i++) {
    Q d = m.a[i][i];
    check(d.n >= 0);
    for (int j = i + 1; j < m.r; j++) {
      check(!minus(m.a[i][j], m.a[j][i]).n);
      if (!d.n)
        check(!m.a[i][j].n);
    }
    if (!d.n)
      continue;
    rank++;
    for (int j = i + 1; j < m.r; j++)
      for (int k = i + 1; k < m.r; k++)
        m.a[j][k] = minus(m.a[j][k], over(times(m.a[j][i], m.a[i][k]), d));
  }
  return rank;
}

typedef struct {
  int dim, volume;
  M u, e;
  Q w[MAX_BARS];
} Cell;
static Cell cell(int d, int nodes, int volume) {
  return (Cell){.dim = d,
                .volume = volume,
                .u = zeros(MAX_BARS, d * (nodes - 1)),
                .e = zeros(MAX_BARS, d * (d + 1) / 2)};
}
// Cartesian bar vectors already include the periodic image translation.
static void bar(Cell *f, int a, int b, int x, int y, int z, Q stiffness) {
  int v[] = {x, y, z}, d = f->dim, t = 0;
  while (t < MAX_BARS && f->w[t].n)
    t++;
  check(t < MAX_BARS && stiffness.n > 0);
  f->u.r = f->e.r = t + 1;
  int norm = 0, c = d;
  for (int i = 0; i < d; i++) {
    norm += v[i] * v[i];
    for (int node = 1; node <= f->u.c / d; node++)
      f->u.a[t][(node - 1) * d + i] = num(((node == b) - (node == a)) * v[i]);
    f->e.a[t][i] = num(v[i] * v[i]);
    for (int j = i + 1; j < d; j++)
      f->e.a[t][c++] = num(v[i] * v[j]);
  }
  f->w[t] = over(stiffness, num(norm));
}
static Cell square(void) {
  Cell f = cell(2, 3, 4);
  const int bars[][5] = {{0, 1, 1, 0, 1}, {1, 0, 1, 0, 2},  {0, 2, 0, 1, 1},
                         {2, 0, 0, 1, 2}, {1, 2, -1, 1, 1}, {2, 1, 1, 1, 1},
                         {1, 2, 1, 1, 1}, {1, 1, 2, 0, 1},  {2, 2, 0, 2, 1}};
  for (int i = 0; i < 9; i++) {
    const int *r = bars[i];
    bar(&f, r[0], r[1], r[2], r[3], 0, num(r[4]));
  }
  return f;
}
static Cell kagome(Q kd) {
  Cell f = cell(2, 3, 16);
  for (int i = -1; i <= 1; i += 2) {
    bar(&f, 0, 1, -i, 2 * i, 0, num(1));
    bar(&f, 0, 2, i, 2 * i, 0, num(1));
    bar(&f, 1, 2, 2 * i, 0, 0, num(1));
  }
  if (kd.n) {
    bar(&f, 1, 1, 4, 0, 0, kd);
    bar(&f, 2, 2, 2, 4, 0, kd);
    bar(&f, 1, 2, 4, -4, 0, kd);
  }
  return f;
}
static Cell octet(void) {
  Cell f = cell(3, 4, 8);
  int p[][3] = {{0, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}};
  for (int i = 0; i < 4; i++)
    for (int j = i + 1; j < 4; j++)
      for (int a = -1; a <= 1; a += 2)
        for (int b = -1; b <= 1; b += 2) {
          int v[3] = {0}, sign = a;
          for (int k = 0; k < 3; k++)
            if (p[i][k] != p[j][k]) {
              v[k] = sign;
              sign = b;
            }
          bar(&f, i, j, v[0], v[1], v[2], num(1));
        }
  return f;
}
static Cell cliff(void) {
  Cell f = cell(2, 2, 4);
  bar(&f, 0, 1, 1, 1, 0, num((I)1 << 55));
  bar(&f, 0, 1, -1, 1, 0, num(1));
  bar(&f, 0, 1, 1, -1, 0, num(1));
  return f;
}
static M certify(Cell f, const char *name, enum Status expected, bool strict) {
  M k = gram(f.u, f.u, f.w), l = gram(f.u, f.e, f.w), h = gram(f.e, f.e, f.w);
  Solution s = solve(k, l);
  check(s.status == expected && s.status != INCOMPATIBLE);
  check(equal(combine(multiply(k, s.u), l, 1, 1), zeros(l.r, l.c)));
  M residual = combine(f.e, multiply(f.u, s.u), 1, 1);
  int v = f.volume, n = h.r;
  M zero = zeros(n, n), aff = combine(h, zero, 1, v);
  M a = combine(gram(residual, residual, f.w), zero, 1, v);
  M correction = gram(l, s.u, NULL);
  M b = combine(h, correction, 1, v);
  M drop = combine(aff, b, -1, 1);
  check(equal(a, b) && equal(drop, combine(zero, correction, -1, v)));
  int rd = psd_rank(drop), re = psd_rank(b);
  check(!strict || rd == n);
  if (name) {
    printf("{\"C_affine\":");
    matrix(aff, false);
    printf(",\"C_eff_A\":");
    matrix(a, false);
    printf(",\"C_eff_B\":");
    matrix(b, false);
    printf(",\"checks\":{\"c_a_equals_c_b\":true,\"drop_psd\":true,\"eff_psd\":"
           "true,\"equilibrium\":true,\"softening\":true},\"dim\":%d,\"drop\":",
           f.dim);
    matrix(drop, false);
    printf(",\"inertia_drop\":[%d,0,%d],\"inertia_eff\":[%d,0,%d],\"n_u\":%d,"
           "\"name\":\"%s\",\"nullity\":%d,\"nullspace_basis\":",
           rd, n - rd, re, n - re, k.r, name, s.basis.r);
    matrix(s.basis, true);
    printf(",\"rank_Kuu\":%d,\"status\":\"%s\",\"strict_softening\":%s,"
           "\"volume\":%d}",
           s.rank, labels[s.status], rd == n ? "true" : "false", v);
  }
  return b;
}
static void congruence(Cell f, M reference, int index) {
  int transforms[][4][4] = {
      {{1, 1, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 1, 1}},
      {{0, 1, 0, 0}, {1, 0, 0, 0}, {0, 0, 1, 1}, {0, 0, 0, 1}}};
  M p = zeros(4, 4);
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      p.a[i][j] = num(transforms[index][i][j]);
  Q det = solve(p, zeros(4, 0)).det;
  check(det.d == 1 && (det.n == 1 || det.n == -1));
  M k = gram(f.u, f.u, f.w), l = gram(f.u, f.e, f.w);
  f.u = multiply(f.u, p);
  check(equal(gram(f.u, f.u, f.w), gram(p, multiply(k, p), NULL)));
  check(equal(gram(f.u, f.e, f.w), gram(p, l, NULL)));
  check(equal(reference, certify(f, NULL, FULL, true)));
  printf("{\"P\":");
  matrix(p, true);
  printf(",\"det_P\":");
  integer(det.n);
  printf(",\"invariant\":true,\"status\":\"%s\"}", labels[FULL]);
}
// Nearest integer representable at binary64 precision, ties to even.
static Q rounded(Q x) {
  check(x.d == 1 && x.n > 0);
  I step = 1;
  while (x.n / step >= ((I)1 << 53))
    step *= 2;
  I q = x.n / step, r = x.n % step;
  if (2 * r > step || (2 * r == step && q % 2))
    q++;
  return num(q * step);
}
static void diagnostic(Cell f) {
  M k = gram(f.u, f.u, f.w), r = k;
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      r.a[i][j] = rounded(k.a[i][j]);
  Solution a = solve(k, zeros(2, 0)), b = solve(r, zeros(2, 0));
  check(a.rank == 2 && b.rank == 1);
  printf("{\"exact_Kuu\":");
  matrix(k, false);
  printf(",\"exact_det_Kuu\":");
  fraction(a.det);
  printf(",\"exact_rank_Kuu\":%d,\"rank_loss\":true,\"rounded_Kuu\":", a.rank);
  matrix(r, false);
  printf(",\"rounded_det_Kuu\":");
  fraction(b.det);
  printf(",\"rounded_rank_Kuu\":%d}", b.rank);
}
static void probes(void) {
  const char *names[] = {"probe_full_rank", "probe_compatible",
                         "probe_incompatible"};
  for (int t = 0; t < 3; t++) {
    M k = zeros(2, 2), l = zeros(2, 2);
    for (int i = 0; i < 2; i++)
      for (int j = 0; j < 2; j++) {
        k.a[i][j] = num(t ? 1 : 2 * (i == j));
        l.a[i][j] = num(t == 0 ? i == j : t == 1 ? j + 1 : i == 0 && j == 0);
      }
    Solution s = solve(k, l);
    check(s.status == (enum Status)t);
    if (t)
      putchar(',');
    printf("{\"name\":\"%s\",\"nullity\":%d,\"status\":\"%s\"}", names[t],
           s.basis.r, labels[s.status]);
  }
}
int main(void) {
  printf("{\"all_checks_passed\":true,\"benchmarks\":[");
  M ref = certify(square(), "braced_square_2d", FULL, true);
  putchar(',');
  certify(kagome(num(0)), "kagome_kd_0", FLOPPY, false);
  putchar(',');
  certify(kagome(num(1)), "kagome_kd_1", FULL, false);
  putchar(',');
  certify(kagome(rat(1, 1000)), "kagome_kd_1_1000", FULL, false);
  putchar(',');
  certify(octet(), "octet_3d", FULL, false);
  putchar(',');
  certify(cliff(), "stiff_soft_cliff", FULL, false);
  printf("],\"congruence_null\":[");
  congruence(square(), ref, 0);
  putchar(',');
  congruence(square(), ref, 1);
  printf("],\"float64_cliff\":");
  diagnostic(cliff());
  printf(",\"gate_probes\":[");
  probes();
  puts("],\"schema\":\"schur-relaxation-cert/1\"}");
  return fflush(stdout) == 0 && !ferror(stdout) ? 0 : 1;
}
