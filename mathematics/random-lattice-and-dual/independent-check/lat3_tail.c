// Independent check of "Shortest vectors of a random lattice and its dual in dimension three".
// Lattices: index-p sublattices of Z^3 (Hecke points), rescaled to covolume 1.
//   mode "full":   all p^2+p+1 kernels (reproduces Table 2 rows)
//   mode "random": N kernels drawn uniformly from P^2(F_p) for a large prime p (approx. Haar samples)
// Shortest vectors: exact integer LLL (delta 0.99) + enumeration of a coefficient box.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef long long ll;
typedef __int128 i128;
typedef long double ld;

static uint64_t rs_state = 0x9E3779B97F4A7C15ULL;
static uint64_t splitmix(void) {
    uint64_t z = (rs_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static ll rnd_mod(ll p) { return (ll)(splitmix() % (uint64_t)p); }

static ll powmod(ll a, ll e, ll p) {
    i128 r = 1, b = a % p; if (b < 0) b += p;
    while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; }
    return (ll)r;
}
static i128 dot3(const ll *a, const ll *b) { return (i128)a[0]*b[0] + (i128)a[1]*b[1] + (i128)a[2]*b[2]; }

static void gs(ll B[3][3], ld mu[3][3], ld bs[3]) {
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < i; j++) {
            ld s = (ld)dot3(B[i], B[j]);
            for (int l = 0; l < j; l++) s -= mu[j][l] * mu[i][l] * bs[l];
            mu[i][j] = s / bs[j];
        }
        ld s = (ld)dot3(B[i], B[i]);
        for (int l = 0; l < i; l++) s -= mu[i][l] * mu[i][l] * bs[l];
        bs[i] = s;
    }
}
static void lll3(ll B[3][3]) {
    ld mu[3][3], bs[3];
    int k = 1, it = 0;
    while (k < 3 && it++ < 100000) {
        for (int j = k - 1; j >= 0; j--) {
            gs(B, mu, bs);
            ld m = mu[k][j];
            if (fabsl(m) > 0.5L) {
                ll q = llroundl(m);
                for (int t = 0; t < 3; t++) B[k][t] -= q * B[j][t];
            }
        }
        gs(B, mu, bs);
        if (bs[k] >= (0.99L - mu[k][k-1] * mu[k][k-1]) * bs[k-1]) k++;
        else {
            for (int t = 0; t < 3; t++) { ll x = B[k][t]; B[k][t] = B[k-1][t]; B[k-1][t] = x; }
            if (k > 1) k--;
        }
    }
}
static i128 minnorm(ll B[3][3], int K) {
    i128 best = -1;
    for (int c0 = -K; c0 <= K; c0++)
    for (int c1 = -K; c1 <= K; c1++)
    for (int c2 = -K; c2 <= K; c2++) {
        if (c0 == 0 && c1 == 0 && c2 == 0) continue;
        // count each +-pair once: first nonzero coefficient positive
        if (c0 < 0 || (c0 == 0 && (c1 < 0 || (c1 == 0 && c2 < 0)))) continue;
        ll v[3];
        for (int t = 0; t < 3; t++) v[t] = c0 * B[0][t] + c1 * B[1][t] + c2 * B[2][t];
        i128 n = dot3(v, v);
        if (best < 0 || n < best) best = n;
    }
    return best;
}

// tallies
typedef struct {
    double n;
    double rho_half, rho_one, Q, J, H, G, rho01, rho01_mid;
    double Mr[3], Ms[3];
    double side[4], quad[4];
    double max_rho, max_r, max_s;
    double mismatch;
    double tail[5];
} Tally;
static const ld Mgrid[3] = {0.5L, 0.8L, 1.0L};

static void process(ll p, ll al[3], Tally *T, int K, int checkK) {
    // normalise alpha so that some coordinate i equals 1
    int i = 0; while (al[i] % p == 0) i++;
    ll inv = powmod(al[i], p - 2, p);
    ll a[3];
    for (int t = 0; t < 3; t++) { a[t] = (ll)((i128)al[t] * inv % p); if (a[t] > p / 2) a[t] -= p; if (a[t] < -p/2) a[t] += p; }
    ll B[3][3] = {{0}}, W[3][3] = {{0}};
    // kernel: p e_i, e_j - a_j e_i
    int r = 0;
    B[r][i] = p; r++;
    for (int j = 0; j < 3; j++) if (j != i) { B[r][j] = 1; B[r][i] = -a[j]; r++; }
    // dual (scaled by p): alpha, p e_j (j != i)
    r = 0;
    for (int t = 0; t < 3; t++) W[r][t] = a[t];
    r++;
    for (int j = 0; j < 3; j++) if (j != i) { W[r][j] = p; r++; }
    lll3(B); lll3(W);
    i128 Dn = minnorm(B, K), En = minnorm(W, K);
    if (checkK) {
        if (minnorm(B, checkK) != Dn || minnorm(W, checkK) != En) T->mismatch += 1;
    }
    i128 P2 = (i128)p * p;
    ld pd = (ld)p;
    ld r2 = (ld)Dn / powl(pd, 2.0L/3.0L), s2 = (ld)En / powl(pd, 4.0L/3.0L);
    ld rr = sqrtl(r2), ss = sqrtl(s2), rho = rr * ss;
    T->n += 1;
    { static const int g[5]={1000,1050,1100,1150,1200}; for(int q=0;q<5;q++) if ((i128)1000000*Dn*En > (i128)g[q]*g[q]*P2) T->tail[q]+=1; }
    if (4 * Dn * En < P2) T->rho_half += 1;
    if (Dn * En < P2) T->rho_one += 1;
    if (100 * Dn * En < P2) {
        T->rho01 += 1;
        ld A = logl(rr) / logl(rho);
        if (A >= 1.0L/3.0L && A <= 2.0L/3.0L) T->rho01_mid += 1;
    }
    int Xle1 = (Dn * Dn <= En);             // X = D^2/E <= 1
    int Yle1 = (En * En <= P2 * Dn);         // Y = E^2/(p^2 D) <= 1
    if (Xle1 && Yle1) T->Q += 1;
    ld X = r2 * r2 / s2, Y = s2 * s2 / r2;
    if (Xle1 && Yle1) { int bx = X > 0.5L, by = Y > 0.5L; T->quad[2*bx+by] += 1; }
    if (X > 1 && X < 4.0L/3.0L && Y < 0.75L) { int b = (int)((X - 1) * 12); if (b > 3) b = 3; T->side[b] += 1; }
    for (int g = 0; g < 3; g++) { if (rr <= Mgrid[g]) T->Mr[g] += 1; if (ss <= Mgrid[g]) T->Ms[g] += 1; }
    if (rr <= 0.9L && ss <= 0.75L) T->J += 1;
    if (rr >= 1 && ss >= 1) T->H += 1;
    if (rr > 0.9L && ss <= 0.75L) T->G += 1;
    if (rho > T->max_rho) T->max_rho = rho;
    if (rr > T->max_r) T->max_r = rr;
    if (ss > T->max_s) T->max_s = ss;
}

static void report(const char *label, ll p, Tally *T) {
    double n = T->n;
#define PR(name, x, ref) printf("  %-26s %.6f  (+-%.6f)   formula %.6f\n", name, (x)/n, sqrt(((x)/n)*(1-(x)/n)/n), ref)
    printf("%s  p=%lld  lattices=%.0f  enumeration-box mismatches=%.0f\n", label, p, n, T->mismatch);
    PR("rho<1/2", T->rho_half, 0.533920);
    PR("rho<1", T->rho_one, 0.982412);
    PR("Q (X<=1,Y<=1)", T->Q, 0.831907);
    PR("J(0.9,0.75)", T->J, 0.598960);
    PR("H(1,1)", T->H, 0.011037);
    PR("G(0.9,0.75) rare", T->G, 0.000367);
    double Mref[3] = {0.205878, 0.692173, 0.979761};
    for (int g = 0; g < 3; g++) {
        char b1[64], b2[64];
        snprintf(b1, 64, "Pr(r<=%.1f)", (double)Mgrid[g]); snprintf(b2, 64, "Pr(s<=%.1f)", (double)Mgrid[g]);
        PR(b1, T->Mr[g], Mref[g]); PR(b2, T->Ms[g], Mref[g]);
    }
    double sref[4] = {0.032461, 0.017525, 0.008906, 0.002635};
    for (int b = 0; b < 4; b++) { char s[64]; snprintf(s, 64, "side bin %d (X in 1+[%d,%d]/12)", b, b, b+1); PR(s, T->side[b], sref[b]); }
    for (int q = 0; q < 4; q++) { char s[64]; snprintf(s, 64, "square quarter %d", q); PR(s, T->quad[q], 0.207977); }
    printf("  %-26s %.6f  (+-%.6f)   formula %.6f\n", "A in[1/3,2/3] | rho<0.1", T->rho01_mid / T->rho01,
           sqrt((T->rho01_mid/T->rho01)*(1-T->rho01_mid/T->rho01)/T->rho01), 0.968733);
    printf("TAIL %.0f %.0f %.0f %.0f %.0f %.0f\n", n, T->tail[0],T->tail[1],T->tail[2],T->tail[3],T->tail[4]);
    printf("  counts: G=%.0f  Q=%.0f   max rho=%.6f (BM sqrt(3/2)=1.224745)  max r=%.6f  max s=%.6f (2^(1/6)=1.122462)\n",
           T->G, T->Q, T->max_rho, T->max_r, T->max_s);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: lat3 full p | lat3 random p N [seed]\n"); return 1; }
    ll p = atoll(argv[2]);
    Tally T; memset(&T, 0, sizeof T);
    if (!strcmp(argv[1], "full")) {
        ll al[3];
        for (ll x = 0; x < p; x++) for (ll y = 0; y < p; y++) { al[0] = 1; al[1] = x; al[2] = y; process(p, al, &T, 3, 0); }
        for (ll y = 0; y < p; y++) { al[0] = 0; al[1] = 1; al[2] = y; process(p, al, &T, 3, 0); }
        al[0] = 0; al[1] = 0; al[2] = 1; process(p, al, &T, 3, 0);
        report("FULL", p, &T);
    } else {
        ll N = atoll(argv[3]);
        if (argc > 4) rs_state = strtoull(argv[4], 0, 10);
        for (ll k = 0; k < N; k++) {
            ll al[3];
            do { al[0] = rnd_mod(p); al[1] = rnd_mod(p); al[2] = rnd_mod(p); } while (!al[0] && !al[1] && !al[2]);
            process(p, al, &T, 3, k < 200000 ? 6 : 0);
        }
        report("RANDOM", p, &T);
    }
    return 0;
}
