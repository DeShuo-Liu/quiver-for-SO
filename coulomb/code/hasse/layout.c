/* Horizontal positions for a Hasse diagram whose rows are fixed (called by draw.py layout N).
   Simulated annealing on x[v], the positions of the orbits, and t[e], the place of the label on line e (0 = upper end, 1 = lower end).
   The cost counts crossings, lines that run over an orbit or a label, overlaps, and the horizontal length of the lines.
   usage : layout seed moves pull < problem
   input : n m width rowdistance h lh, then n lines "row width" and m lines "upper lower labelwidth"
   output: cost, crossings, lines over an orbit, labels touched; then x, then t */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NM 400
#define EM 900
static int n, m, row[NM], A[EM], B[EM], deg[NM], inc[NM][64], mark[EM];
static double W, sep, h, lh, w[NM], lw[EM], x[NM], t[EM], Y[NM], ya[EM], yb[EM];
static double cC = 2.0, cN = 1.5, cT = 9.0, cS = 14.0, cL = 0.35, cB = 6.0, cH = 0.8, cM = 0.0015, cV = 0.9;
static unsigned long long s0, s1;
static double U(void) { unsigned long long a = s0, b = s1; s0 = b; a ^= a << 23; s1 = a ^ b ^ (a >> 17) ^ (b >> 26); return ((s1 + b) >> 11) * (1.0 / 9007199254740992.0); }
static double G(void) { double u = U() + 1e-18, v = U(); return sqrt(-2 * log(u)) * cos(6.283185307179586 * v); }
static inline double pos(double a) { return a > 0 ? a : 0; }
static inline double at(int e, double y) { return x[A[e]] + (x[B[e]] - x[A[e]]) * (ya[e] - y) / (ya[e] - yb[e]); }
/* two edges */
static double ee(int e, int f, int *cr) {
    double top = ya[e] < ya[f] ? ya[e] : ya[f], bot = yb[e] > yb[f] ? yb[e] : yb[f]; if (top <= bot + 1e-9) return 0;
    double d1 = at(e, top) - at(f, top), d2 = at(e, bot) - at(f, bot);
    int sa = A[e] == A[f], sb = B[e] == B[f];
    if (sa || sb) { double d = sa ? fabs(d2) : fabs(d1), L = top - bot, need = 0.30 + 0.12 * L; return cN * pos(need - d) / need * 2; }
    if (d1 * d2 < 0) { if (cr) (*cr)++; double a = fabs(d1 - d2) / (top - bot); return cC + 1.2 * pos(0.5 - a); }
    double d = fabs(d1) < fabs(d2) ? fabs(d1) : fabs(d2); return cN * pos(0.28 - d) / 0.28;
}
/* edge e and node v */
static double en(int e, int v, int *thr) {
    if (v == A[e] || v == B[e]) return 0; int a = row[A[e]], b = row[B[e]], r = row[v]; if (r < a || r > b) return 0;
    double sl = fabs(x[A[e]] - x[B[e]]) / (ya[e] - yb[e]);
    if (r > a && r < b) { double g = w[v] / 2 + 0.10 + sl * h / 2 - fabs(at(e, Y[v]) - x[v]); if (g > 0) { if (thr) (*thr)++; return cT * (0.6 + g); } g += 0.18; return g > 0 ? 1.5 * g / 0.18 : 0; }
    /* neighbour in the row of an end point: keep the edge clear of its box */
    double xe = r == a ? x[A[e]] : x[B[e]], xo = r == a ? x[B[e]] : x[A[e]]; if ((x[v] - xe) * (xo - xe) <= 0) return 0;
    double d = fabs(x[v] - xe) - w[v] / 2; if (d > fabs(xo - xe) || sl < 1e-6) return 0; double clear = pos(d) / sl; return clear < 0.10 ? cT * 0.5 * (0.10 - clear) / 0.10 : 0;
}
static inline void lab(int e, double *X, double *Yy) { *X = x[A[e]] + t[e] * (x[B[e]] - x[A[e]]); *Yy = ya[e] + t[e] * (yb[e] - ya[e]); }
/* label of e against edge f */
static double le(int e, int f, int *bad) {
    if (e == f) return 0; double X, Q; lab(e, &X, &Q); double hw = lw[e] / 2 + 0.05, hh = lh / 2 + 0.03, top = Q + hh, bot = Q - hh;
    if (top > ya[f]) top = ya[f]; if (bot < yb[f]) bot = yb[f]; if (top <= bot) return 0;
    double p = at(f, top) - X, q = at(f, bot) - X; if (p * q <= 0) { if (bad) (*bad)++; return cB * 1.3; }
    double d = fabs(p) < fabs(q) ? fabs(p) : fabs(q); if (d < hw) { if (bad) (*bad)++; return cB * (0.4 + 0.9 * (hw - d) / hw); } return 0;
}
static double ln(int e, int v, int *bad) {
    double X, Q; lab(e, &X, &Q); double gx = (lw[e] + w[v]) / 2 + 0.06 - fabs(X - x[v]), gy = (lh + h) / 2 + 0.01 - fabs(Q - Y[v]); if (gx > 0 && gy > 0) { if (bad) (*bad)++; return cB * 1.6; } return 0;
}
static double ll(int e, int f, int *bad) {
    if (e == f) return 0; double X, Q, X2, Q2; lab(e, &X, &Q); lab(f, &X2, &Q2); double gx = (lw[e] + lw[f]) / 2 + 0.10 - fabs(X - X2), gy = lh + 0.04 - fabs(Q - Q2); if (gx > 0 && gy > 0) { if (bad) (*bad)++; return cB * 1.3; } return 0;
}
static double nn(int u, int v) { if (row[u] != row[v]) return 0; double g = (w[u] + w[v]) / 2 + 0.30 - fabs(x[u] - x[v]); return g > 0 ? cS * (0.3 + g) : 0; }
static double self(int e) { double d = x[A[e]] - x[B[e]], L = ya[e] - yb[e]; return cL * d * d / (L + 0.35) + cV * (fabs(d) < 0.6 ? fabs(d) : 0.6) + cH * 4 * (t[e] - 0.5) * (t[e] - 0.5); }
static double node(int v) { return cS * 3 * (pos(w[v] / 2 - x[v]) + pos(x[v] + w[v] / 2 - W)) + cM * (x[v] - W / 2) * (x[v] - W / 2); }
/* energy of everything that depends on node v */
static double local(int v) {
    double c = node(v); int i, f, u; for (u = 0; u < n; u++) if (u != v) c += nn(u, v);
    for (i = 0; i < deg[v]; i++) mark[inc[v][i]] = 1;
    for (f = 0; f < m; f++) if (!mark[f]) c += en(f, v, 0) + ln(f, v, 0);
    for (i = 0; i < deg[v]; i++) { int e = inc[v][i]; c += self(e); for (u = 0; u < n; u++) c += en(e, u, 0) + ln(e, u, 0);
        for (f = 0; f < m; f++) { if (f == e) continue; if (mark[f]) { if (e < f) c += ee(e, f, 0) + ll(e, f, 0); c += le(e, f, 0); } else c += ee(e, f, 0) + le(e, f, 0) + le(f, e, 0) + ll(e, f, 0); } }
    for (i = 0; i < deg[v]; i++) mark[inc[v][i]] = 0; return c;
}
static double locall(int e) { double c = cH * 4 * (t[e] - 0.5) * (t[e] - 0.5); int f, u; for (u = 0; u < n; u++) c += ln(e, u, 0); for (f = 0; f < m; f++) if (f != e) c += le(e, f, 0) + ll(e, f, 0); return c; }
static double total(int *cr, int *thr, int *bad) {
    double c = 0; int e, f, u, v; *cr = *thr = *bad = 0; for (v = 0; v < n; v++) { c += node(v); for (u = 0; u < v; u++) c += nn(u, v); }
    for (e = 0; e < m; e++) { c += self(e); for (v = 0; v < n; v++) c += en(e, v, thr) + ln(e, v, bad); for (f = 0; f < m; f++) { if (f < e) c += ee(e, f, cr) + ll(e, f, bad); c += le(e, f, bad); } } return c;
}
int main(int argc, char **argv) {
    long seed = atol(argv[1]); double moves = atof(argv[2]); s0 = 0x9E3779B97F4A7C15ULL * (seed + 1); s1 = 0xD1B54A32D192ED03ULL ^ (seed * 7919ULL + 13); int i, e, v; for (i = 0; i < 50; i++) U();
    if (argc > 3) cM = atof(argv[3]); if (scanf("%d %d %lf %lf %lf %lf", &n, &m, &W, &sep, &h, &lh) != 6) return 1;
    for (v = 0; v < n; v++) { if (scanf("%d %lf", &row[v], &w[v]) != 2) return 1; Y[v] = -sep * row[v]; x[v] = W / 2 + (U() - 0.5) * W * 0.7; }
    for (e = 0; e < m; e++) { if (scanf("%d %d %lf", &A[e], &B[e], &lw[e]) != 3) return 1; ya[e] = Y[A[e]] - h / 2; yb[e] = Y[B[e]] + h / 2; t[e] = 0.5; inc[A[e]][deg[A[e]]++] = e; inc[B[e]][deg[B[e]]++] = e; }
    double T0 = 12, T1 = 0.03, best = 1e18; static double bx[NM], bt[EM]; long k, M = (long)moves; int c1, c2, c3;
    for (k = 0; k < M; k++) {
        double fr = (double)k / M, T = T0 * pow(T1 / T0, fr); if (U() < 0.72) {
            v = (int)(U() * n); double r = U(); int u = -1; if (r < 0.2) { int tries = 0; do { u = (int)(U() * n); } while ((u == v || row[u] != row[v]) && ++tries < 200); if (u == v || row[u] != row[v]) u = -1; }
            if (u >= 0) { double o = local(v), a = x[v], b = x[u]; x[v] = b; double p = local(v); double o2 = local(u); x[u] = a; double q = local(u); double d = (p - o) + (q - o2); if (d > 0 && U() > exp(-d / T)) { x[v] = a; x[u] = b; } }
            else { double o = local(v), a = x[v]; x[v] = r > 0.95 ? U() * W : r > 0.75 && deg[v] ? (U() < 0.7 ? x[A[inc[v][k % deg[v]]] == v ? B[inc[v][k % deg[v]]] : A[inc[v][k % deg[v]]]] : x[(int)(U() * n)]) : a + G() * (0.08 + W * 0.22 * (1 - fr) * (1 - fr)); double d = local(v) - o; if (d > 0 && U() > exp(-d / T)) x[v] = a; }
        } else { e = (int)(U() * m); double L = ya[e] - yb[e], mn = (lh / 2 + 0.07) / L, o = locall(e), a = t[e]; if (mn > 0.5) continue; t[e] = mn + U() * (1 - 2 * mn); double d = locall(e) - o; if (d > 0 && U() > exp(-d / T)) t[e] = a; }
        if (k > 0.9 * M && k % (n * 20) == 0) { double c = total(&c1, &c2, &c3); if (c < best) { best = c; memcpy(bx, x, sizeof x); memcpy(bt, t, sizeof t); } }
    }
    double c = total(&c1, &c2, &c3); if (c > best) { memcpy(x, bx, sizeof x); memcpy(t, bt, sizeof t); c = total(&c1, &c2, &c3); }
    printf("%.3f %d %d %d\n", c, c1, c2, c3); for (v = 0; v < n; v++) printf("%.3f\n", x[v]); for (e = 0; e < m; e++) printf("%.3f\n", t[e]); return 0;
}
