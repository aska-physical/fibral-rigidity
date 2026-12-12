/* Independent exact replay of stress-v1 certificates.
 * gcc -std=c11 -O3 -Wall -Wextra -Werror c/stress_cert_verify.c -o stress-verify
 * All dimensions are checked before use. Arithmetic overflow rejects the proof.
 */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { MAX_N = 64, DIM = 3 * MAX_N, MAX_BYTES = 1 << 20 };
static const char *filename;

static void require(bool ok, const char *message)
{
    if (!ok) {
        fprintf(stderr, "%s: %s\n", filename, message);
        exit(1);
    }
}

/* Keep the range symmetric so that negation and absolute value are safe.
 * Every Q is in lowest terms with a positive denominator. */
typedef __int128 Int;
typedef struct { Int num, den; } Q;
static const Int LIMIT = ((unsigned __int128)-1) >> 1;
static const Q ZERO = {0, 1}, ONE = {1, 1};

static Int plus(Int a, Int b)
{
    Int c;
    require(!__builtin_add_overflow(a, b, &c) && c >= -LIMIT, "integer sum overflow");
    return c;
}

static Int times(Int a, Int b)
{
    Int c;
    require(!__builtin_mul_overflow(a, b, &c) && c >= -LIMIT, "integer product overflow");
    return c;
}

static Int gcd(Int a, Int b)
{
    if (a < 0) a = -a;
    while (b) {
        Int r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static bool equal(Q a, Q b)
{
    return a.num == b.num && a.den == b.den;
}

static Q neg(Q x)
{
    return (Q){-x.num, x.den};
}

static Q add(Q a, Q b)
{
    if (!a.num) return b;
    if (!b.num) return a;
    Int g = gcd(a.den, b.den);
    Int n = plus(times(a.num, b.den / g), times(b.num, a.den / g));
    /* Only factors in g can survive in both numerator and denominator. */
    Int f = gcd(n, g);
    return (Q){n / f, times(a.den / g, b.den / f)};
}

static Q mul(Q a, Q b)
{
    if (!a.num || !b.num) return ZERO;
    Int g = gcd(a.num, b.den), h = gcd(b.num, a.den);
    return (Q){times(a.num / g, b.num / h), times(a.den / h, b.den / g)};
}

static Q inverse(Q x)
{
    require(x.num != 0, "zero divisor");
    return x.num > 0 ? (Q){x.den, x.num} : (Q){-x.den, -x.num};
}

/* Strict ASCII token reader. The size bound includes whitespace. */
static char input[MAX_BYTES + 1], *cursor;
static const char blanks[] = " \t\n\r\v\f";

static void load(void)
{
    FILE *f = fopen(filename, "rb");
    require(f != NULL, "cannot open");
    size_t n = fread(input, 1, sizeof input, f);
    bool ok = !ferror(f) && feof(f);
    require(fclose(f) == 0 && ok && n <= MAX_BYTES, "read error or file over 1 MiB");
    require(!memchr(input, 0, n), "embedded NUL");
    input[n] = 0;
    cursor = input;
}

static char *token(void)
{
    cursor += strspn(cursor, blanks);
    require(*cursor, "truncated certificate");
    char *s = cursor;
    cursor += strcspn(cursor, blanks);
    if (*cursor) *cursor++ = 0;
    return s;
}

static void expect(const char *keyword)
{
    require(!strcmp(token(), keyword), "unexpected field");
}

static Int decimal(const char *s)
{
    require(*s && (*s != '0' || !s[1]), "empty integer or leading zero");
    Int n = 0;
    for (; *s; ++s) {
        require('0' <= *s && *s <= '9', "invalid digit");
        n = plus(times(n, 10), *s - '0');
    }
    return n;
}

static int count(const char *s)
{
    Int n = decimal(s);
    require(n <= DIM, "count too large");
    return (int)n;
}

static Q rational(void)
{
    char *s = token(), *slash = strchr(s, '/');
    Int d = 1;
    if (slash) {
        *slash = 0;
        d = decimal(slash + 1);
        require(d > 1, "invalid or redundant denominator");
    }
    bool negative = *s == '-';
    Int n = decimal(s + negative);
    require((n || !negative) && gcd(n, d) == 1, "noncanonical rational");
    return (Q){negative ? -n : n, d};
}

typedef Q Row[DIM];
typedef Row Matrix[DIM];

static void read_row(Q *v, int n)
{
    for (int j = 0; j < n; ++j) v[j] = rational();
}

static Q dot(const Q *v, const Q *u, int n)
{
    Q sum = ZERO;
    for (int j = 0; j < n; ++j)
        if (v[j].num && u[j].num) sum = add(sum, mul(v[j], u[j]));
    return sum;
}

static int rank(const Row *a, int rows, int cols)
{
    static Matrix work;
    for (int i = 0; i < rows; ++i)
        memcpy(work[i], a[i], cols * sizeof(Q));
    int r = 0;
    for (int j = 0; j < cols && r < rows; ++j) {
        int p = r;
        while (p < rows && !work[p][j].num) ++p;
        if (p == rows) continue;
        Q scale = inverse(work[p][j]);
        for (int k = j; k < cols; ++k) {
            Q x = work[p][k];
            work[p][k] = work[r][k];
            work[r][k] = mul(x, scale);
        }
        for (int i = r + 1; i < rows; ++i) {
            Q factor = neg(work[i][j]);
            if (!factor.num) continue;
            for (int k = j; k < cols; ++k)
                work[i][k] = add(work[i][k], mul(factor, work[r][k]));
        }
        ++r;
    }
    return r;
}

/* One framework at a time. Vectors are in vertex-major order. */
typedef struct { int i, j; Q shift[3]; } Edge;
static int d, n, e, h, periodic, generators;
static Edge edge[DIM];
static Row points, weights, trivial[6];
static Matrix R, modes, form, transform;
static Q omega[MAX_N][MAX_N];

static void equilibrium(const Q *w)
{
    for (int j = 0; j < h; ++j) {
        Q sum = ZERO;
        for (int k = 0; k < e; ++k)
            if (R[k][j].num) sum = add(sum, mul(w[k], R[k][j]));
        require(!sum.num, "unbalanced stress");
    }
}

static void framework(void)
{
    expect("stress-v1");
    d = count(token());
    n = count(token());
    e = count(token());
    periodic = count(token());
    require((d == 2 || d == 3) && n && n <= MAX_N && periodic <= 1,
            "invalid framework dimensions");
    h = n * d;
    expect("points");
    read_row(points, h);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) omega[i][j] = ZERO;

    expect("edges");
    bool shifted = false;
    for (int k = 0; k < e; ++k) {
        Edge *bar = &edge[k];
        int i = bar->i = count(token());
        int j = bar->j = count(token());
        require(i < j && j < n, "invalid edge endpoints");
        read_row(bar->shift, d);
        for (int l = 0; l < k; ++l) {
            if (edge[l].i != i || edge[l].j != j) continue;
            int a = 0;
            while (a < d && equal(bar->shift[a], edge[l].shift[a])) ++a;
            require(a < d, "duplicate edge");
        }
        for (int a = 0; a < h; ++a) R[k][a] = ZERO;
        bool nonzero = false;
        for (int a = 0; a < d; ++a) {
            Q diff = add(points[j*d+a], neg(points[i*d+a]));
            Q delta = add(diff, bar->shift[a]);
            R[k][i*d+a] = neg(delta);
            R[k][j*d+a] = delta;
            nonzero |= delta.num != 0;
            shifted |= bar->shift[a].num != 0;
        }
        require(nonzero, "zero-length bar");
        Q w = weights[k] = rational();
        omega[i][i] = add(omega[i][i], w);
        omega[j][j] = add(omega[j][j], w);
        omega[i][j] = omega[j][i] = add(omega[i][j], neg(w));
    }
    require(shifted == periodic, "inconsistent periodic flag");
    equilibrium(weights);
}

static int rigid_rank(void)
{
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < h; ++j) trivial[i][j] = ZERO;
    for (int j = 0; j < h; ++j) trivial[j % d][j] = ONE;
    generators = d;
    if (!periodic) {
        for (int a = 0; a < d; ++a) {
            for (int b = a + 1; b < d; ++b) {
                for (int i = 0; i < h; i += d) {
                    trivial[generators][i+a] = neg(points[i+b]);
                    trivial[generators][i+b] = points[i+a];
                }
                ++generators;
            }
        }
    }
    return rank(trivial, generators, h);
}

static void mechanism(const Q *v)
{
    int j = 0;
    while (j < h && !v[j].num) ++j;
    require(j < h, "zero mechanism");
    for (int i = 0; i < e; ++i)
        require(!dot(R[i], v, h).num, "velocity stretches a bar");
    for (int i = 0; i < generators; ++i)
        require(!dot(trivial[i], v, h).num, "rigid motion contamination");
}

static void reduction(int m)
{
    expect("omega");
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            require(equal(rational(), omega[i][j]), "stress matrix mismatch");
    expect("modes");
    for (int i = 0; i < m; ++i) {
        read_row(modes[i], h);
        mechanism(modes[i]);
    }
    require(rank(modes, m, h) == m, "dependent mechanisms");

    expect("form");
    for (int i = 0; i < m; ++i) {
        Row image;
        for (int j = 0; j < h; ++j) {
            image[j] = ZERO;
            for (int k = 0; k < n; ++k) {
                Q w = omega[j/d][k];
                if (w.num) image[j] = add(image[j], mul(w, modes[i][k*d+j%d]));
            }
        }
        for (int j = 0; j < m; ++j) {
            form[i][j] = dot(image, modes[j], h);
            require(equal(rational(), form[i][j]), "reduced form mismatch");
        }
    }
}

/* Exact congruence checks the elimination result without depending on the
 * producer's pivot choices. Singular forms and basis exchanges are allowed. */
static int inertia(int m)
{
    expect("transform");
    for (int i = 0; i < m; ++i) read_row(transform[i], m);
    require(rank(transform, m, m) == m, "singular transform");
    expect("pivots");
    int pos = 0, negs = 0;
    for (int i = 0; i < m; ++i) {
        Q pivot = rational();
        Row image;
        for (int j = 0; j < m; ++j) image[j] = dot(transform[i], form[j], m);
        for (int j = 0; j <= i; ++j)
            require(equal(dot(image, transform[j], m), i == j ? pivot : ZERO),
                    "invalid diagonal congruence");
        pos += pivot.num > 0;
        negs += pivot.num < 0;
    }
    expect("inertia");
    require(count(token()) == pos && count(token()) == negs &&
            count(token()) == m - pos - negs, "inertia mismatch");
    return pos;
}

/* For a velocity v, b[k] = ||v_j - v_i||^2. The fixed lattice has zero
 * velocity across all translates, even for shifted bars. */
static void squared_speeds(const Q *v, Q *b)
{
    mechanism(v);
    for (int k = 0; k < e; ++k) {
        b[k] = ZERO;
        for (int a = 0; a < d; ++a) {
            Q dv = add(v[edge[k].j*d+a], neg(v[edge[k].i*d+a]));
            b[k] = add(b[k], mul(dv, dv));
        }
    }
}

static const char *witness(bool positive)
{
    expect("witness");
    const char *kind = token();
    if (positive) {
        require(!strcmp(kind, "none"), "unexpected witness");
        return kind;
    }
    bool flex = !strcmp(kind, "flex");
    require(flex || !strcmp(kind, "blocked"), "missing or unknown witness");
    Row v = {0}, b = {0};
    read_row(v, h);
    squared_speeds(v, b);
    require(dot(weights, b, e).num <= 0, "positive witness energy");
    Row acceleration = {0}, separator = {0};
    read_row(acceleration, h);
    if (!flex) {
        read_row(separator, e);
        equilibrium(separator);
        require(dot(separator, b, e).num > 0, "no acceleration obstruction");
    }
    /* A blocked mode carries the exact normal-equation residual as a
     * separating stress. For a second-order flex it vanishes on every bar. */
    for (int k = 0; k < e; ++k) {
        Q residual = add(dot(R[k], acceleration, h), b[k]);
        require(equal(residual, flex ? ZERO : separator[k]), "wrong acceleration residual");
    }
    return kind;
}

/* The index-two period preserves total parity. Four copies encode either
 * a 2x2 square or an xy parity quotient doubled along z. Reduce modulo 4
 * before summing so very large integral shifts cannot overflow. */
static void periods(int cells)
{
    for (int k = 0; k < e; ++k) {
        int parity = 0;
        for (int a = 0; a < d; ++a) {
            Q s = edge[k].shift[a];
            require(s.den == 1 && s.num % 2 == 0, "non-lattice shift");
            int residue = (int)(s.num % 4);
            if (cells == 4 && (d == 2 || a == 2))
                require(!residue, "shift violates doubled period");
            parity += residue;
        }
        require(parity % 4 == 0, "shift reverses checker parity");
    }
}

static void checker(void)
{
    expect("checker");
    const char *kind = token();
    if (!strcmp(kind, "none")) return;
    int cells = count(kind);
    require(periodic && (cells == 2 || cells == 4) && n % cells == 0,
            "invalid checker dimensions");
    periods(cells);
    Row v, b, g;
    read_row(v, h);
    squared_speeds(v, b);
    int span = h / cells;
    for (int c = 1; c < cells; ++c) {
        int x = c % 2, last = c / 2;
        for (int j = 0; j < span; ++j) {
            int a = j % d, k = c * span + j;
            int offset = a == 0 ? x : (a == d - 1 ? last : 0);
            Q p = add(points[j], (Q){2 * offset, 1});
            require(equal(points[k], p), "checker motif mismatch");
            Q speed = (x + last) % 2 ? neg(v[j]) : v[j];
            if (d == 3 && last) speed = ZERO;
            require(equal(v[k], speed), "checker velocity mismatch");
        }
    }
    read_row(g, e);
    equilibrium(g);
    Q intercept = dot(weights, b, e), slope = dot(g, b, e);
    require(equal(rational(), intercept) && equal(rational(), slope),
            "checker energy mismatch");
    if (slope.num)
        require(equal(rational(), mul(neg(intercept), inverse(slope))),
                "checker threshold mismatch");
    else
        expect("flat");
}

static void verify(void)
{
    load();
    framework();
    int r = rank(R, e, h);
    int t = rigid_rank();
    int m = h - r - t;
    expect("dimensions");
    require(count(token()) == r && count(token()) == t &&
            count(token()) == m && count(token()) == e - r, "dimension mismatch");
    reduction(m);
    int pos = inertia(m);
    const char *kind = witness(pos == m);
    checker();
    expect("end");
    require(!cursor[strspn(cursor, blanks)], "trailing data");
    printf("PASS %s rank=%d mechanisms=%d stresses=%d positive=%d witness=%s\n",
           filename, r, m, e - r, pos, kind);
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s certificate ...\n", argv[0]);
        return 2;
    }
    for (int i = 1; i < argc; ++i) {
        filename = argv[i];
        verify();
    }
    return 0;
}
