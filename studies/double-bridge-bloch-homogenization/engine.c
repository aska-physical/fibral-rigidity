/* Independent floating screen. Use the rational checks for sign decisions. */
#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { INTERNAL = 15, N = INTERNAL + 6, MAX_BARS = 54 };
enum family { NONE, HALF, DOUBLE, EXTRA, SPOKES };

typedef struct {
    double row[N], area, len;
} Bar;

typedef struct {
    Bar bar[MAX_BARS];
    int count;
    double volume;
} Cell;

typedef struct {
    double t, alpha, beta, bulk, hill, strength;
} Design;

static void check(int ok, const char *msg)
{
    if (!ok) {
        fprintf(stderr, "%s\n", msg);
        exit(EXIT_FAILURE);
    }
}

static double number(const char *s)
{
    char *end;
    errno = 0;
    double v = strtod(s, &end);
    check(!errno && end != s && !*end && isfinite(v), "expected a finite number");
    return v;
}

/* Sites 2i and 2i+1 are -t e_i and t e_i. Site 0 fixes translation.
   Use d.u + d' strain d, so each row carries weight A / L^3. */
static void add_bar(Cell *cell, double t, int a, int b, int si, int sj, double area)
{
    check(cell->count < MAX_BARS, "too many bars");
    Bar *bar = &cell->bar[cell->count++];
    double d[3] = {0};
    d[a/2] += 2*si - (a%2 ? t : -t);
    d[b/2] += 2*sj + (b%2 ? t : -t);
    double l2 = 0;
    for (int i = 0; i < 3; ++i) {
        l2 += d[i]*d[i];
        if (a) bar->row[3*(a-1)+i] -= d[i];
        if (b) bar->row[3*(b-1)+i] += d[i];
        bar->row[INTERNAL+i] = d[i]*d[i];
    }
    bar->row[INTERNAL+3] = d[0]*d[1];
    bar->row[INTERNAL+4] = d[0]*d[2];
    bar->row[INTERNAL+5] = d[1]*d[2];
    bar->area = area;
    bar->len = sqrt(l2);
    cell->volume += area * bar->len;
}

static void build(Cell *cell, enum family family, Design p)
{
    check(p.t >= 1e-4 && p.t <= 1-1e-4 && p.alpha >= 1e-4 && p.alpha <= 1e4
          && p.beta >= (family == NONE ? 0 : 1e-4) && p.beta <= 1e4,
          "parameters outside screen range");
    int pore = family == EXTRA || family == SPOKES;
    for (int i = 0; i < 3; ++i) {
        add_bar(cell, p.t, 2*i+1, 2*i, 1, 0, p.alpha);
        /* The central joint minimises independently in each coordinate.
           Two spokes of length t in series give one diameter of length 2t
           with the same area and total volume, for static relaxation only. */
        if (family == SPOKES)
            add_bar(cell, p.t, 2*i, 2*i+1, 0, 0, 1);
        for (int j = i+1; j < 3; ++j)
            for (int a = 2*i; a <= 2*i+1; ++a)
                for (int b = 2*j; b <= 2*j+1; ++b) {
                    int s = a%2 ? 1 : -1, r = b%2 ? 1 : -1;
                    add_bar(cell, p.t, a, b, 0, 0, 1);
                    if ((family == HALF && r == -1) || pore)
                        add_bar(cell, p.t, a, b, s, -r, p.beta);
                    if (family == DOUBLE || pore) {
                        add_bar(cell, p.t, a, b, s, 0, p.beta);
                        add_bar(cell, p.t, b, a, r, 0, p.beta);
                    }
                }
    }
}

/* Symmetric diagonal pivoting. The octahedron has three free rotations
   at Gamma, retained by the collinear pore chords. Check the expected
   rank before accepting a projected tensor. */
static void relax(const Cell *cell, enum family family, double c[6][6], double u[N])
{
    double h[N][N] = {{0}};
    for (int b = 0; b < cell->count; ++b) {
        const Bar *bar = &cell->bar[b];
        double l = bar->len;
        double w = bar->area/(l*l*l);
        for (int i = 0; i < N; ++i) {
            double factor = w * bar->row[i];
            if (!factor) continue;
            for (int j = 0; j < N; ++j)
                h[i][j] += factor * bar->row[j];
        }
    }
    int order[N];
    for (int i = 0; i < N; ++i) order[i] = i;
    double tol = 0;
    int rank = (family == NONE || family == HALF) ? INTERNAL-3 : INTERNAL;
    for (int i = 0; i < INTERNAL; ++i) {
        int imax = i;
        for (int j = i+1; j < INTERNAL; ++j)
            if (h[order[j]][order[j]] > h[order[imax]][order[imax]]) imax = j;
        int p = order[imax];
        order[imax] = order[i];
        order[i] = p;
        if (i == 0) tol = h[p][p] * 1024 * DBL_EPSILON;
        if (i >= rank) {
            check(fabs(h[p][p]) <= tol, "unexpected pivot");
            continue;
        }
        check(h[p][p] > tol, "ill-conditioned internal solve");
        for (int a = i+1; a < N; ++a) {
            int j = order[a];
            double m = h[j][p]/h[p][p];
            for (int b = i+1; b < N; ++b) {
                int k = order[b];
                h[j][k] -= m * h[p][k];
            }
        }
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            c[i][j] = h[INTERNAL+i][INTERNAL+j] / cell->volume;
            check(isfinite(c[i][j]), "nonfinite stiffness");
        }
    /* Recover relaxed displacement for unit hydrostatic shortening. */
    for (int i = 0; i < N; ++i) u[i] = (i >= INTERNAL && i < INTERNAL+3) ? -1 : 0;
    for (int i = rank-1; i >= 0; --i) {
        int p = order[i];
        for (int j = i+1; j < N; ++j)
            u[p] -= h[p][order[j]] * u[order[j]];
        u[p] /= h[p][p];
    }
}

/* K13D2U, MPa. eta=19/21 gives mid-radius / wall thickness = 10.
   Match relative density 1/20 in a cell of volume 8. */
static double pressure(const Cell *cell, const double u[N], double bulk)
{
    const double e = 562400, e2 = 8000, eta = 19.0/21;
    double gain = (1+eta*eta)/(1-eta*eta);
    double gamma = 1 - 0.901*(1-exp(-sqrt(10)/16));
    double shell = gamma * sqrt(e*e2/(3*(1-0.09*e2/e))) / 10;
    double limit = INFINITY;
    for (int b = 0; b < cell->count; ++b) {
        const Bar *bar = &cell->bar[b];
        double area = 8 * 0.05 * bar->area / cell->volume;
        double l2 = bar->len * bar->len;
        double euler = acos(-1) * e * area * gain / (4*l2);
        double shortening = 0;
        for (int i = 0; i < N; ++i) shortening -= bar->row[i]*u[i];
        if (shortening > 0)
            limit = fmin(limit, fmin(350, fmin(shell, euler)) * l2/shortening);
    }
    check(isfinite(limit) && limit > 0, "invalid compressive limit");
    return 3 * bulk * limit;
}

static void evaluate(Design *p)
{
    Cell cell = {0};
    double c[6][6], u[N];
    build(&cell, DOUBLE, *p);
    relax(&cell, DOUBLE, c, u);
    double d = c[0][0]-c[0][1], g = c[3][3];
    check(d > 0 && g > 0, "invalid shear");
    p->bulk = (c[0][0]+2*c[0][1])/3;
    p->hill = ((d + 3*g)/5 + 5*d*g/(4*g + 3*d))/2;
    p->strength = pressure(&cell, u, p->bulk);
}

static int dominates(Design a, Design b)
{
    return a.bulk >= b.bulk && a.hill >= b.hill && a.strength >= b.strength
        && (a.bulk > b.bulk || a.hill > b.hill || a.strength > b.strength);
}

static int sweep(int report, double *checksum)
{
    const double ts[] = {0.2, 0.4, 0.6, 0.8, 6.0/7};
    Design set[45];
    int n = 0;
    for (int i = 0; i < 5; ++i)
        for (int a = 1; a <= 3; ++a)
            for (int b = 0; b < 3; ++b) {
                set[n] = (Design){.t=ts[i], .alpha=a, .beta=0.5*(1<<b)};
                evaluate(&set[n]);
                ++n;
            }
    for (int i = 0; i < n; ++i) {
        Design p = set[i];
        int j = 0;
        while (j < n && !dominates(set[j], p)) ++j;
        if (j < n) continue;
        *checksum += p.bulk + p.hill + p.strength;
        if (report)
            printf("%.17g %.17g %.17g %.17g %.17g %.17g\n",
                   p.t, p.alpha, p.beta, p.bulk, p.hill, p.strength);
    }
    return n;
}

/* Bravais example. At fixed z the in-plane 2x2 block and the z
   polarisation decouple. Assemble directly from the seven bar vectors. */
static double least_eigenvalue(double x, double y, double z)
{
    const int d[][3] = {{1,0,0},{0,1,0},{0,0,1},{2,1,0},{2,-1,0},{3,1,0},{3,-1,0}};
    const double q[] = {55.0/36-1.0/1024, 2, 1, -5.0/12, -5.0/12, 0.125, 0.125};
    double xx = 0, yy = 0, xy = 0, zz = 0;
    for (int i = 0; i < 7; ++i) {
        const double a = d[i][0], b = d[i][1], c = d[i][2];
        double w = 2*(1-cos(a*x + b*y + c*z));
        double material = (2048-q[i])/(a*a+b*b+c*c);
        xx += w * (q[i] + material*a*a);
        yy += w * (q[i] + material*b*b);
        xy += w * material*a*b;
        zz += w * (q[i] + material*c*c);
    }
    return fmin(zz, (xx+yy-hypot(xx-yy,2*xy))/2);
}

static double grid(int n)
{
    double delta = 2*acos(-1)/n, best = INFINITY;
    for (int i = -n/2; i < n/2; ++i)
        for (int j = -n/2; j < n/2; ++j)
            for (int k = -n/2; k < n/2; ++k) {
                if (i == 0 && j == 0 && k == 0) continue;
                double v = least_eigenvalue(i*delta, j*delta, k*delta);
                check(isfinite(v), "nonfinite eigenvalue");
                best = fmin(best, v);
            }
    return best;
}

/* Floating interval screen on cosine coordinates. Adjacent representable
   endpoints guard each elementary operation. Keep squared ranges nonnegative. */
typedef struct { double lo, hi; } Range;

static Range scalar(double a)
{
    return (Range){a, a};
}

static Range widen(double a, double b)
{
    return (Range){nextafter(a, -INFINITY), nextafter(b, INFINITY)};
}

static Range plus(Range a, Range b)
{
    return widen(a.lo+b.lo, a.hi+b.hi);
}

static Range times(Range a, Range b)
{
    double ll = a.lo*b.lo, lh = a.lo*b.hi, hl = a.hi*b.lo, hh = a.hi*b.hi;
    return widen(fmin(fmin(ll, lh), fmin(hl, hh)), fmax(fmax(ll, lh), fmax(hl, hh)));
}

static Range square(Range a)
{
    Range r = times(a, a);
    r.lo = fmax(0, r.lo);
    return r;
}

/* Dzz/2 = (1-x) f(x) + (1-y) g(x) + 2048(1-z).
   Replacing 2048 by 1 bounds the full symbol from below, because
   the remaining axial terms are positive semidefinite. */
static Range coeff_x(Range x, double eps)
{
    return plus(square(plus(x, widen(-1.0/3, -1.0/3))), scalar(-eps));
}

static Range coeff_y(Range x)
{
    Range x2 = square(x);
    Range t2 = plus(times(scalar(2), x2), scalar(-1));
    Range t3 = times(x, plus(times(scalar(4), x2), scalar(-3)));
    /* Intersect with the exact Chebyshev range for x in [-1,1]. */
    t2.hi = fmin(1, t2.hi);
    t2.lo = fmax(-1, t2.lo);
    t3.hi = fmin(1, t3.hi);
    t3.lo = fmax(-1, t3.lo);
    return plus(scalar(2), plus(times(widen(-5.0/6, -5.0/6), t2),
                                times(scalar(0.25), t3)));
}

static Range distance_factor(Range a)
{
    Range r = widen(1-a.hi, 1-a.lo);
    r.lo = fmax(0, r.lo);
    return r;
}

static Range screen(Range x, Range y, Range z)
{
    Range ax = times(distance_factor(x), coeff_x(x, 1.0/1024));
    Range ay = times(distance_factor(y), coeff_y(x));
    Range az = times(distance_factor(z), scalar(2048));
    return times(scalar(2), plus(plus(ax, ay), az));
}

/* Find a negative zz box starting from the whole zone. Bisect along the
   largest interval contribution and visit the smaller lower bound first.
   Pruning a nonnegative zz box says nothing about in-plane stability. */
typedef struct { Range axis[3]; } Box;

static Range zz(Box b)
{
    return screen(b.axis[0], b.axis[1], b.axis[2]);
}

static int search(Box b, int depth, int *budget)
{
    if (*budget == 0) return 0;
    --*budget;
    Range r = zz(b);
    if (r.lo >= 0) return 0;
    if (r.hi < 0) {
        for (int i = 0; i < 3; ++i)
            printf("%.17g %.17g ", b.axis[i].lo, b.axis[i].hi);
        printf("%.17g %.17g\n", r.lo, r.hi);
        return 1;
    }
    if (!depth) return 0;
    Range x = b.axis[0];
    Range parts[3] = {
        times(distance_factor(x), coeff_x(x, 1.0/1024)),
        times(distance_factor(b.axis[1]), coeff_y(x)),
        times(distance_factor(b.axis[2]), scalar(2048))
    };
    int j = 0;
    for (int i = 1; i < 3; ++i)
        if (parts[i].hi-parts[i].lo > parts[j].hi-parts[j].lo) j = i;
    Box child[2] = {b, b};
    double mid = (b.axis[j].lo + b.axis[j].hi)/2;
    child[0].axis[j].hi = child[1].axis[j].lo = mid;
    int first = zz(child[1]).lo < zz(child[0]).lo;
    return search(child[first], depth-1, budget) || search(child[1-first], depth-1, budget);
}

static void zone(void)
{
    for (int n = 8; n <= 32; n *= 2)
        printf("grid %d %.17g\n", n, grid(n));
    printf("point %.17g\n", least_eigenvalue(acos(51.0/149), 0, 0));
    Range x = widen(17.0/50, 69.0/200);
    Range yz = {1-0x1p-24, 1};
    Range r = screen(x, yz, yz);
    printf("box %.17g %.17g\n", r.lo, r.hi);
    Range all = {-1,1};
    double floor = fmin(1, fmin(coeff_x(all, -1.0/1024).lo, coeff_y(all).lo));
    printf("stable %.17g\n", floor);
}

int main(int argc, char **argv)
{
    if (argc == 6 && !strcmp(argv[1], "tensor")) {
        enum family f = NONE;
        if (!strcmp(argv[2], "half")) f = HALF;
        else if (!strcmp(argv[2], "double")) f = DOUBLE;
        else if (!strcmp(argv[2], "extra")) f = EXTRA;
        else if (!strcmp(argv[2], "spokes")) f = SPOKES;
        else check(!strcmp(argv[2], "none"), "unknown family");
        Design p = {.t=number(argv[3]), .alpha=number(argv[4]), .beta=number(argv[5])};
        Cell cell = {0};
        double c[6][6], u[N];
        build(&cell, f, p);
        relax(&cell, f, c, u);
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
                printf("%.17g%c", c[i][j], i == 5 && j == 5 ? '\n' : ' ');
    } else if (argc == 2 && !strcmp(argv[1], "sweep")) {
        double checksum = 0;
        sweep(1, &checksum);
    } else if (argc == 2 && !strcmp(argv[1], "bench")) {
        double checksum = 0;
        int count = 0;
        clock_t start = clock();
        for (int i = 0; i < 1000; ++i) count += sweep(0, &checksum);
        clock_t end = clock();
        check(start != (clock_t)-1 && end > start && isfinite(checksum) && checksum > 0,
              "invalid timing or sweep");
        double seconds = ((double)end - start)/CLOCKS_PER_SEC;
        printf("%d %.8f %.3f\n", count, seconds, count/seconds);
    } else if (argc == 2 && !strcmp(argv[1], "zone")) {
        zone();
    } else if (argc == 2 && !strcmp(argv[1], "search")) {
        Box whole = {{{-1,1},{-1,1},{-1,1}}};
        int budget = 4096;
        check(search(whole, 64, &budget), "no witness within search budget");
    } else if (argc == 8 && !strcmp(argv[1], "box")) {
        Range a[3];
        for (int i = 0; i < 3; ++i) {
            a[i] = (Range){number(argv[2+2*i]), number(argv[3+2*i])};
            check(a[i].lo >= -1 && a[i].lo <= a[i].hi && a[i].hi <= 1,
                  "invalid cosine box");
        }
        Range r = screen(a[0], a[1], a[2]);
        printf("%.17g %.17g\n", r.lo, r.hi);
    } else {
        fprintf(stderr, "usage: engine tensor {none|half|double|extra|spokes} t alpha beta\n"
                        "       engine {sweep|bench|zone|search}\n"
                        "       engine box xmin xmax ymin ymax zmin zmax\n");
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
