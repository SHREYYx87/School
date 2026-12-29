/* usage: plot formulas.txt [xmin xmax ymin ymax] */
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <sys/ioctl.h>
#include <unistd.h>
#endif

#define MAXF 2048
#define LEN 1024
#define MAXW 400
#define MAXH 150
#define STEPS 1000

static char f[MAXF][LEN];
static unsigned char dots[MAXH][MAXW], color[MAXH][MAXW];
static int W = 80, H = 24, nf;
static double xmin, ytop, unit; /* left edge, top edge, units per braille dot */

/* expression parser */
static const char *s;
static double vx, vy, vt;
static int bad;
static double expr(void);

static void ws(void) { while (isspace((unsigned char)*s)) s++; }
static int eat(char c) { ws(); if (*s != c) return 0; s++; return 1; }
static double unary(void);

static double primary(void) {
    static const struct { const char *n; double (*fn)(double); } F[] = {
        {"sqrt", sqrt}, {"sin", sin}, {"cos", cos}, {"tan", tan},
        {"abs", fabs}, {"ln", log}, {"log", log10}, {"exp", exp}};
    ws();
    if (isdigit((unsigned char)*s) || *s == '.') {
        char *e;
        double v = strtod(s, &e);
        if (e == s) { bad = 1; return 0; }
        s = e;
        return v;
    }
    if (eat('(')) {
        double v = expr();
        if (!eat(')')) bad = 1;
        return v;
    }
    for (size_t i = 0; i < sizeof F / sizeof *F; i++) {
        size_t n = strlen(F[i].n);
        if (!strncmp(s, F[i].n, n)) { s += n; return F[i].fn(unary()); }
    }
    if (!strncmp(s, "pi", 2)) { s += 2; return 3.14159265358979323846; }
    switch (*s ? *s++ : 0) {
    case 'x': return vx;
    case 'y': return vy;
    case 't': return vt;
    case 'e': return 2.71828182845904523536;
    }
    bad = 1;
    return 0;
}

static double power(void) {
    double v = primary();
    return eat('^') ? pow(v, unary()) : v;
}

static double unary(void) { return eat('-') ? -unary() : power(); }

static double term(void) {
    double v = unary();
    for (;;) {
        if (eat('*')) v *= unary();
        else if (eat('/')) v /= unary();
        else if (isalnum((unsigned char)*s) || *s == '(' || *s == '.') v *= power();
        else return v;
    }
}

static double expr(void) {
    double v = term();
    for (;;) {
        if (eat('+')) v += term();
        else if (eat('-')) v -= term();
        else return v;
    }
}

static double eval(const char *src) { s = src; return expr(); }

/* (X(t),Y(t)) */
static int param(const char *src, double t, double *x, double *y) {
    if (*src != '(') return 0;
    vt = t;
    s = src + 1;
    int old = bad;
    *x = expr();
    if (!eat(',')) { bad = old; return 0; }
    *y = expr();
    return eat(')');
}

/* drawing */
static void dot(int px, int py, int c) {
    static const int bit[4][2] = {{1, 8}, {2, 16}, {4, 32}, {64, 128}};
    if (px < 0 || py < 0 || px >= W * 2 || py >= H * 4) return;
    dots[py / 4][px / 2] |= bit[py % 4][px % 2];
    color[py / 4][px / 2] = c;
}

static void seg(double ax, double ay, double bx, double by, int c) {
    double n = fmax(fabs(bx - ax), fabs(by - ay));
    if (!isfinite(n) || n > 4000) return;
    int steps = (int)ceil(n);
    for (int i = 0; i <= steps; i++) {
        double k = steps ? (double)i / steps : 0;
        dot((int)lround(ax + (bx - ax) * k), (int)lround(ay + (by - ay) * k), c);
    }
}

#define SX(x) (((x) - xmin) / unit)
#define SY(y) ((ytop - (y)) / unit)

static void draw(const char *src, int c) {
    double x, y, px = NAN, py = NAN;
    if (param(src, 0, &x, &y)) {
        for (int i = 0; i <= STEPS; i++) {
            param(src, (double)i / STEPS, &x, &y);
            if (i) seg(px, py, SX(x), SY(y), c);
            px = SX(x);
            py = SY(y);
        }
        return;
    }
    const char *eq = strchr(src, '=');
    const char *rhs = eq ? eq + 1 : src;
    int explicit_y = !eq;
    if (eq) {
        const char *p = src;
        while (*p == ' ') p++;
        if (*p == 'y') {
            p++;
            while (*p == ' ') p++;
            explicit_y = p == eq && !strchr(rhs, 'y');
        }
    }
    if (explicit_y) {
        for (int i = 0; i < W * 2; i++) {
            vx = xmin + i * unit;
            double q = SY(eval(rhs));
            if (isfinite(q)) {
                if (isfinite(py) && fabs(q - py) < H * 4) seg(i - 1, py, i, q, c);
                else if (q >= 0 && q < H * 4) dot(i, (int)lround(q), c);
            }
            py = q;
        }
        return;
    }
    /* implicit: mark dots where lhs-rhs changes sign */
    static double row[MAXW * 2 + 1];
    for (int j = 0; j <= H * 4; j++) {
        double left = NAN;
        for (int i = 0; i <= W * 2; i++) {
            vx = xmin + i * unit;
            vy = ytop - j * unit;
            double l = eval(src);
            double v = *s == '=' ? l - eval(rhs) : NAN;
            if ((i && (v > 0) != (left > 0) && isfinite(v + left)) ||
                (j && (v > 0) != (row[i] > 0) && isfinite(v + row[i])))
                dot(i, j, c);
            row[i] = left = v;
        }
    }
}

static int valid(const char *src) {
    double x, y;
    bad = 0;
    vx = vy = vt = 0.5;
    if (param(src, 0.5, &x, &y)) { ws(); return !bad && !*s; }
    bad = 0;
    eval(src);
    if (eat('=')) expr();
    ws();
    return !bad && !*s;
}

static void term_size(void) {
#ifdef _WIN32
    HANDLE o = GetStdHandle(STD_OUTPUT_HANDLE);
    CONSOLE_SCREEN_BUFFER_INFO i;
    DWORD m;
    if (GetConsoleScreenBufferInfo(o, &i)) {
        W = i.srWindow.Right - i.srWindow.Left + 1;
        H = i.srWindow.Bottom - i.srWindow.Top - 1;
    }
    if (GetConsoleMode(o, &m)) SetConsoleMode(o, m | 4); /* ANSI colors */
    SetConsoleOutputCP(65001);                           /* UTF-8 */
#else
    struct winsize w;
    if (!ioctl(STDOUT_FILENO, TIOCGWINSZ, &w) && w.ws_col) {
        W = w.ws_col;
        H = w.ws_row - 2;
    }
#endif
    W = W < 20 ? 20 : W > MAXW ? MAXW : W;
    H = H < 8 ? 8 : H > MAXH ? MAXH : H;
}

static void utf8(int u) {
    printf("%c%c%c", 0xE0 | u >> 12, 0x80 | (u >> 6 & 63), 0x80 | (u & 63));
}

int main(int argc, char **argv) {
    if (argc != 2 && argc != 6) {
        fprintf(stderr, "usage: %s formulas.txt [xmin xmax ymin ymax]\n", argv[0]);
        return 1;
    }
    FILE *in = fopen(argv[1], "r");
    if (!in) { perror(argv[1]); return 1; }
    char buf[LEN];
    for (int n = 1; nf < MAXF && fgets(buf, LEN, in); n++) {
        buf[strcspn(buf, "\r\n")] = 0;
        char *p = buf + strspn(buf, " \t");
        if (!*p || *p == '#') continue;
        if (valid(p)) strcpy(f[nf++], p);
        else fprintf(stderr, "line %d skipped: %s\n", n, p);
    }
    fclose(in);
    term_size();

    double a = -10, b = 10, c = -6, d = 6;
    if (argc == 6) {
        a = atof(argv[2]), b = atof(argv[3]), c = atof(argv[4]), d = atof(argv[5]);
        if (b <= a || d <= c) { fputs("bad range\n", stderr); return 1; }
    } else {
        double lx = INFINITY, hx = -INFINITY, ly = INFINITY, hy = -INFINITY, x, y;
        for (int i = 0; i < nf; i++)
            for (int k = 0; k <= 50 && param(f[i], k / 50.0, &x, &y); k++) {
                lx = fmin(lx, x), hx = fmax(hx, x);
                ly = fmin(ly, y), hy = fmax(hy, y);
            }
        if (lx <= hx) {
            double m = fmax(hx - lx, hy - ly) * 0.05 + 1e-9;
            a = lx - m, b = hx + m, c = ly - m, d = hy + m;
        }
    }
    unit = fmax((b - a) / (W * 2 - 1), (d - c) / (H * 4 - 1));
    xmin = (a + b) / 2 - unit * (W * 2 - 1) / 2;
    ytop = (c + d) / 2 + unit * (H * 4 - 1) / 2;

    for (int i = 0; i < nf; i++) draw(f[i], i % 6);

    static const int pal[] = {31, 34, 32, 35, 33, 36};
    int ax = (int)floor(SX(0) / 2), ay = (int)floor(SY(0) / 4);
    for (int r = 0; r < H; r++) {
        for (int k = 0; k < W; k++) {
            if (dots[r][k]) {
                printf("\x1b[%dm", pal[color[r][k]]);
                utf8(0x2800 + dots[r][k]);
            } else if (r == ay || k == ax) {
                printf("\x1b[90m");
                utf8(r == ay && k == ax ? 0x253C : r == ay ? 0x2500 : 0x2502);
            } else
                putchar(' ');
        }
        puts("\x1b[0m");
    }
    printf("\x1b[90mx %.4g..%.4g  y %.4g..%.4g\x1b[0m\n", xmin, xmin + unit * (W * 2 - 1),
           ytop - unit * (H * 4 - 1), ytop);
    return 0;
}
