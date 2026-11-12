// Quercus -- maximum-likelihood phylogenetic tree inference.
//   starting tree : corrected-distance neighbour joining
//   model         : GTR+G4 (DNA) / LG+G4 (protein), discrete gamma
//   search        : likelihood NNI hill-climbing + SPR, branch lengths by Brent
// Written from scratch for the phylo benchmark.  No external libraries.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cctype>
#include <string>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "model.h"

using std::vector;
using std::string;

// ------------------------------------------------------------------ globals
static int NS = 4;                 // number of states
static int NCAT = 4;               // gamma categories
static int NP = 0;                 // patterns used by the likelihood engine
static int ntax = 0, nnode = 0, root = 0, nint = 0;
static vector<string> names;
static vector<double> patw;             // pattern weights
static vector<unsigned char> tipst;     // [t*NP + p]
static vector<double> PI, EVALv, EVECv; // freqs, eigenvalues, eigenvectors (row i, col k)
static vector<double> sqpi, isqpi;
static vector<double> catr;             // category rates
static vector<double> Rsym;             // exchangeabilities, NS*NS
static double gshape = 1.0;
static vector<int> par, chv, nchv;
static vector<double> blen;
static double t_start = 0.0, deadline = 1e18;
static int nthreads = 1;
static const double BLMIN = 1e-6, BLMAX = 8.0;
static int verbose = 1;

static double now_s() {
    using namespace std::chrono;
    return duration_cast<duration<double>>(steady_clock::now().time_since_epoch()).count();
}
static double elapsed() { return now_s() - t_start; }

// ------------------------------------------------------------------- fasta
static void read_fasta(const char* path, vector<string>& nm, vector<string>& sq) {
    FILE* f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    string buf; buf.resize((size_t)sz);
    if (sz > 0 && fread(&buf[0], 1, (size_t)sz, f) != (size_t)sz) { fprintf(stderr, "read error\n"); exit(2); }
    fclose(f);
    size_t i = 0, n = buf.size();
    string cur;
    while (i < n) {
        if (buf[i] == '>') {
            if (!nm.empty()) sq.push_back(cur);
            cur.clear();
            size_t j = i + 1; while (j < n && buf[j] != '\n' && buf[j] != '\r') ++j;
            string h = buf.substr(i + 1, j - i - 1);
            size_t k = 0; while (k < h.size() && !isspace((unsigned char)h[k])) ++k;
            nm.push_back(h.substr(0, k));
            i = j;
            while (i < n && (buf[i] == '\n' || buf[i] == '\r')) ++i;
        } else {
            size_t j = i; while (j < n && buf[j] != '\n' && buf[j] != '\r' && buf[j] != '>') ++j;
            for (size_t k = i; k < j; ++k) {
                char c = buf[k];
                if (!isspace((unsigned char)c)) cur.push_back((char)toupper((unsigned char)c));
            }
            i = j;
            while (i < n && (buf[i] == '\n' || buf[i] == '\r')) ++i;
        }
    }
    if (!nm.empty()) sq.push_back(cur);
}

static const char* DNA_ORD = "ACGT";
static const char* AA_ORD  = "ARNDCQEGHILKMFPSTWYV";

// ----------------------------------------------------- 1-D minimiser (Brent)
template <class F>
static double brent_min(F f, double ax, double bx, double tol, int maxit, double* fmin) {
    const double CG = 0.3819660112501051;
    double a = ax, b = bx;
    double x = a + CG * (b - a), w = x, v = x;
    double fx = f(x), fw = fx, fv = fx;
    double d = 0.0, e = 0.0;
    for (int it = 0; it < maxit; ++it) {
        double m = 0.5 * (a + b);
        double tol1 = tol * std::fabs(x) + 1e-10;
        if (std::fabs(x - m) <= 2.0 * tol1 - 0.5 * (b - a)) break;
        double p = 0, q = 0, r = 0; bool golden = true;
        if (std::fabs(e) > tol1) {
            r = (x - w) * (fx - fv);
            q = (x - v) * (fx - fw);
            p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0) p = -p; else q = -q;
            if (std::fabs(p) < std::fabs(0.5 * q * e) && p > q * (a - x) && p < q * (b - x)) {
                golden = false; double dd = p / q; double u = x + dd;
                if (u - a < 2 * tol1 || b - u < 2 * tol1) dd = (x < m ? tol1 : -tol1);
                e = d; d = dd;
            }
        }
        if (golden) { e = (x < m ? b - x : a - x); d = CG * e; }
        double u = x + (std::fabs(d) >= tol1 ? d : (d > 0 ? tol1 : -tol1));
        double fu = f(u);
        if (fu <= fx) {
            if (u < x) b = x; else a = x;
            v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
        } else {
            if (u < x) a = u; else b = u;
            if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
            else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
        }
    }
    if (fmin) *fmin = fx;
    return x;
}

// ------------------------------------------------------------ model set-up
static void set_model() {
    // build Q from Rsym and PI, normalise to mean rate 1, symmetric eigen
    sqpi.resize(NS); isqpi.resize(NS);
    for (int i = 0; i < NS; ++i) { sqpi[i] = std::sqrt(PI[i]); isqpi[i] = 1.0 / sqpi[i]; }
    vector<double> Q((size_t)NS * NS, 0.0);
    for (int i = 0; i < NS; ++i) {
        double s = 0;
        for (int j = 0; j < NS; ++j) if (j != i) { Q[(size_t)i * NS + j] = Rsym[(size_t)i * NS + j] * PI[j]; s += Q[(size_t)i * NS + j]; }
        Q[(size_t)i * NS + i] = -s;
    }
    double mu = 0; for (int i = 0; i < NS; ++i) mu += -PI[i] * Q[(size_t)i * NS + i];
    if (mu <= 0) mu = 1;
    for (size_t k = 0; k < Q.size(); ++k) Q[k] /= mu;
    vector<double> B((size_t)NS * NS);
    for (int i = 0; i < NS; ++i)
        for (int j = 0; j < NS; ++j) B[(size_t)i * NS + j] = sqpi[i] * Q[(size_t)i * NS + j] * isqpi[j];
    // symmetrise tiny numerical asymmetry
    for (int i = 0; i < NS; ++i)
        for (int j = i + 1; j < NS; ++j) {
            double v = 0.5 * (B[(size_t)i * NS + j] + B[(size_t)j * NS + i]);
            B[(size_t)i * NS + j] = B[(size_t)j * NS + i] = v;
        }
    jacobi_eigen(B, NS, EVALv, EVECv);
    for (int k = 0; k < NS; ++k) if (EVALv[k] > 0) EVALv[k] = 0.0;
    discrete_gamma(gshape, NCAT, catr);
}

// P(t) for every category.  layout P[c*NS*NS + i*NS + j]
static void build_P(double t, vector<float>& P, bool transpose) {
    P.resize((size_t)NCAT * NS * NS);
    double ex[32];
    for (int c = 0; c < NCAT; ++c) {
        double rt = catr[c] * t;
        for (int k = 0; k < NS; ++k) ex[k] = std::exp(EVALv[k] * rt);
        float* Pc = &P[(size_t)c * NS * NS];
        for (int i = 0; i < NS; ++i) {
            for (int j = 0; j < NS; ++j) {
                double s = 0;
                for (int k = 0; k < NS; ++k) s += EVECv[(size_t)i * NS + k] * ex[k] * EVECv[(size_t)j * NS + k];
                s *= isqpi[i] * sqpi[j];
                if (s < 0) s = 0;
                if (transpose) Pc[(size_t)j * NS + i] = (float)s;
                else           Pc[(size_t)i * NS + j] = (float)s;
            }
        }
    }
}

// ------------------------------------------------------------- CLV storage
struct Arm { int tip; const float* clv; const double* S; double len; };
static vector<float>  upC;   // nint * NP*NCAT*NS
static vector<double> upS;   // nint * NP
static vector<vector<float> >  dnC;
static vector<vector<double> > dnS;
static size_t VSZ = 0;       // NP*NCAT*NS

static inline float*  UPC(int v) { return &upC[(size_t)(v - ntax) * VSZ]; }
static inline double* UPS(int v) { return &upS[(size_t)(v - ntax) * NP]; }

static const double SCL = 1e18, LSCL = 41.44653167389282;  // log(1e18)

// combine k arms into dst
static void comb(float* dC, double* dS, const Arm* arms, int k) {
    static vector<float> P[4];
    for (int a = 0; a < k; ++a) build_P(arms[a].len, P[a], arms[a].tip >= 0);
    const float* Pp[4]; const float* xc[4]; const double* xs[4]; int tp[4];
    for (int a = 0; a < k; ++a) { Pp[a] = P[a].data(); xc[a] = arms[a].clv; xs[a] = arms[a].S; tp[a] = arms[a].tip; }
    const int ns = NS, nc = NCAT, np = NP;
    const bool par_ok = ((long long)np * nc * ns * ns > 120000) && nthreads > 1;
#pragma omp parallel for schedule(static) if (par_ok)
    for (int p = 0; p < np; ++p) {
        double Sp = 0;
        for (int a = 0; a < k; ++a) if (tp[a] < 0) Sp += xs[a][p];
        float* o = dC + (size_t)p * nc * ns;
        double mx = 0.0;
        double accd[4 * 20];
        for (int c = 0; c < nc; ++c) {
            float acc[3][20];
            for (int a = 0; a < k; ++a) {
                const float* Pc = Pp[a] + (size_t)c * ns * ns;
                if (tp[a] >= 0) {
                    int st = tipst[(size_t)tp[a] * np + p];
                    if (st >= ns) { for (int i = 0; i < ns; ++i) acc[a][i] = 1.0f; }
                    else {
                        const float* row = Pc + (size_t)st * ns;   // transposed
                        for (int i = 0; i < ns; ++i) acc[a][i] = row[i];
                    }
                } else {
                    const float* x = xc[a] + (size_t)p * nc * ns + (size_t)c * ns;
                    for (int i = 0; i < ns; ++i) {
                        const float* Pr = Pc + (size_t)i * ns;
                        float s = 0; for (int j = 0; j < ns; ++j) s += Pr[j] * x[j];
                        acc[a][i] = s;
                    }
                }
            }
            double* ad = accd + (size_t)c * ns;
            if (k == 1)      for (int i = 0; i < ns; ++i) ad[i] = (double)acc[0][i];
            else if (k == 2) for (int i = 0; i < ns; ++i) ad[i] = (double)acc[0][i] * (double)acc[1][i];
            else             for (int i = 0; i < ns; ++i) ad[i] = (double)acc[0][i] * (double)acc[1][i] * (double)acc[2][i];
            for (int i = 0; i < ns; ++i) if (ad[i] > mx) mx = ad[i];
        }
        if (mx < 1e-9 && mx > 0) {
            double inv = 1.0 / mx;
            for (int q = 0; q < nc * ns; ++q) o[q] = (float)(accd[q] * inv);
            Sp += std::log(mx);
        } else {
            for (int q = 0; q < nc * ns; ++q) o[q] = (float)accd[q];
        }
        dS[p] = Sp;
    }
}

static inline Arm arm_of(int node) {
    Arm a;
    if (node < ntax) { a.tip = node; a.clv = 0; a.S = 0; }
    else { a.tip = -1; a.clv = UPC(node); a.S = UPS(node); }
    a.len = blen[node];
    return a;
}

// ------------------------------------------------------- traversal ordering
static vector<int> postord;   // internal nodes, children before parents
static vector<int> depthv;
static int maxdepth = 0;

static void build_order() {
    postord.clear();
    depthv.assign(nnode, 0);
    vector<int> stk; stk.push_back(root);
    vector<int> pre;
    depthv[root] = 0;
    while (!stk.empty()) {
        int v = stk.back(); stk.pop_back();
        pre.push_back(v);
        for (int i = 0; i < nchv[v]; ++i) {
            int c = chv[(size_t)v * 3 + i];
            depthv[c] = depthv[v] + 1;
            if (c >= ntax) stk.push_back(c);
        }
    }
    maxdepth = 0;
    for (int v = 0; v < nnode; ++v) if (depthv[v] > maxdepth) maxdepth = depthv[v];
    postord.assign(pre.rbegin(), pre.rend());
}

static void compute_up_all() {
    for (size_t i = 0; i < postord.size(); ++i) {
        int v = postord[i];
        Arm arms[3];
        for (int j = 0; j < nchv[v]; ++j) arms[j] = arm_of(chv[(size_t)v * 3 + j]);
        comb(UPC(v), UPS(v), arms, nchv[v]);
    }
}

// ---- dn CLV for every internal node (whole-tree, used by the SPR scan)
static vector<float>  dnAC;
static vector<double> dnAS;
static bool have_dnall = false;
static inline float*  DNC(int v) { return &dnAC[(size_t)(v - ntax) * VSZ]; }
static inline double* DNS(int v) { return &dnAS[(size_t)(v - ntax) * NP]; }

static void compute_dn_all() {
    for (int i = (int)postord.size() - 1; i >= 0; --i) {   // reverse post-order == pre-order
        int v = postord[i];
        if (v == root) continue;
        int u = par[v];
        Arm arms[2]; int k = 0;
        if (u != root) {
            Arm a; a.tip = -1; a.clv = DNC(u); a.S = DNS(u); a.len = blen[u];
            arms[k++] = a;
        }
        for (int j = 0; j < nchv[u]; ++j) { int c = chv[(size_t)u * 3 + j]; if (c != v) arms[k++] = arm_of(c); }
        comb(DNC(v), DNS(v), arms, k);
    }
}

static double tree_logl() {
    const float* c = UPC(root); const double* S = UPS(root);
    const int ns = NS, nc = NCAT, np = NP;
    double pc = 1.0 / nc;
    double tot = 0;
    const bool par_ok = (np > 400) && nthreads > 1;
#pragma omp parallel for schedule(static) reduction(+:tot) if (par_ok)
    for (int p = 0; p < np; ++p) {
        const float* x = c + (size_t)p * nc * ns;
        double s = 0;
        for (int cc = 0; cc < nc; ++cc) {
            double t = 0;
            for (int i = 0; i < ns; ++i) t += PI[i] * x[(size_t)cc * ns + i];
            s += pc * t;
        }
        if (s < 1e-300) s = 1e-300;
        tot += patw[p] * (std::log(s) + S[p]);
    }
    return tot;
}

// --------------------------------------------- branch likelihood via eigen
// coef[p*NCAT*NS + c*NS + k];  Soff[p]
static vector<double> coefbuf, soffbuf;
static vector<double> aTip;   // [state*NS + k] = sqpi[st]*V[st][k]; plus row NS = missing
static void prep_tip_a() {
    aTip.assign((size_t)(NS + 1) * NS, 0.0);
    for (int st = 0; st < NS; ++st)
        for (int k = 0; k < NS; ++k) aTip[(size_t)st * NS + k] = sqpi[st] * EVECv[(size_t)st * NS + k];
    for (int k = 0; k < NS; ++k) {
        double s = 0; for (int i = 0; i < NS; ++i) s += sqpi[i] * EVECv[(size_t)i * NS + k];
        aTip[(size_t)NS * NS + k] = s;
    }
}

// X side: tip index tx>=0, or clv xc/xS.  Y side: clv yc/yS (always internal).
static void make_coef(int tx, const float* xc, const double* xS,
                      const float* yc, const double* yS) {
    coefbuf.resize((size_t)NP * NCAT * NS);
    soffbuf.resize(NP);
    const int ns = NS, nc = NCAT, np = NP;
    const double* V = EVECv.data();
    const bool par_ok = ((long long)np * nc * ns * ns > 120000) && nthreads > 1;
#pragma omp parallel for schedule(static) if (par_ok)
    for (int p = 0; p < np; ++p) {
        double* o = &coefbuf[(size_t)p * nc * ns];
        const double* ap = 0;
        if (tx >= 0) {
            int st = tipst[(size_t)tx * np + p];
            ap = &aTip[(size_t)(st >= ns ? ns : st) * ns];
        }
        for (int c = 0; c < nc; ++c) {
            double a[20], b[20];
            if (tx < 0) {
                const float* x = xc + (size_t)p * nc * ns + (size_t)c * ns;
                for (int k = 0; k < ns; ++k) {
                    double s = 0; for (int i = 0; i < ns; ++i) s += sqpi[i] * x[i] * V[(size_t)i * ns + k];
                    a[k] = s;
                }
            } else {
                for (int k = 0; k < ns; ++k) a[k] = ap[k];
            }
            const float* y = yc + (size_t)p * nc * ns + (size_t)c * ns;
            for (int k = 0; k < ns; ++k) {
                double s = 0; for (int i = 0; i < ns; ++i) s += sqpi[i] * y[i] * V[(size_t)i * ns + k];
                b[k] = s;
            }
            double* oc = o + (size_t)c * ns;
            for (int k = 0; k < ns; ++k) oc[k] = a[k] * b[k];
        }
        soffbuf[p] = (tx < 0 ? xS[p] : 0.0) + yS[p];
    }
}

static double coef_logl(double t) {
    const int ns = NS, nc = NCAT, np = NP;
    double E[4 * 20];
    for (int c = 0; c < nc; ++c)
        for (int k = 0; k < ns; ++k) E[c * ns + k] = std::exp(EVALv[k] * catr[c] * t);
    double pc = 1.0 / nc, tot = 0;
    const double* cb = coefbuf.data(); const double* sb = soffbuf.data();
    const bool par_ok = ((long long)np * nc * ns > 60000) && nthreads > 1;
#pragma omp parallel for schedule(static) reduction(+:tot) if (par_ok)
    for (int p = 0; p < np; ++p) {
        const double* o = cb + (size_t)p * nc * ns;
        double s = 0;
        for (int c = 0; c < nc; ++c) {
            const double* oc = o + (size_t)c * ns; const double* Ec = E + c * ns;
            double u = 0; for (int k = 0; k < ns; ++k) u += oc[k] * Ec[k];
            s += pc * u;
        }
        if (s < 1e-300) s = 1e-300;
        tot += patw[p] * (std::log(s) + sb[p]);
    }
    return tot;
}

static double opt_t(double t0, double* bestl) {
    double f0 = -coef_logl(t0);
    double fb;
    double t = brent_min([](double x) { return -coef_logl(x < BLMIN ? BLMIN : x); },
                         BLMIN, BLMAX, 1e-3, 18, &fb);
    if (t < BLMIN) t = BLMIN;
    if (fb <= f0) { if (bestl) *bestl = -fb; return t; }
    if (bestl) *bestl = -f0;
    return t0;
}

// ------------------------------------------------------------------- newick
static void write_newick(const char* path) {
    string out;
    out.reserve((size_t)ntax * 24);
    // iterative traversal
    vector<int> stk; vector<int> state;
    stk.push_back(root); state.push_back(0);
    char nb[64];
    while (!stk.empty()) {
        int v = stk.back(); int st = state.back();
        if (v < ntax) {
            out += names[v];
            snprintf(nb, sizeof nb, ":%.6f", blen[v] < BLMIN ? BLMIN : blen[v]);
            out += nb;
            stk.pop_back(); state.pop_back();
            continue;
        }
        if (st == 0) out += '(';
        if (st < nchv[v]) {
            int c = chv[(size_t)v * 3 + st];
            if (st > 0) out += ',';
            state.back() = st + 1;
            stk.push_back(c); state.push_back(0);
        } else {
            out += ')';
            if (v != root) {
                snprintf(nb, sizeof nb, ":%.6f", blen[v] < BLMIN ? BLMIN : blen[v]);
                out += nb;
            }
            stk.pop_back(); state.pop_back();
        }
    }
    out += ";\n";
    string tmp = string(path) + ".tmp";
    FILE* f = fopen(tmp.c_str(), "wb");
    if (!f) { fprintf(stderr, "cannot write %s\n", tmp.c_str()); exit(3); }
    fwrite(out.data(), 1, out.size(), f);
    fclose(f);
    rename(tmp.c_str(), path);
}

// ------------------------------------------------------------- distance+NJ
static void nj_build(const vector<unsigned char>& dseq, int Lc, int nthr) {
    const int n = ntax;
    vector<float> D((size_t)n * n, 0.0f);
    const int ns = NS;
    double dmax = (ns == 4) ? 5.0 : 5.0;
#pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < n; ++i) {
        const unsigned char* A = &dseq[(size_t)i * Lc];
        for (int j = i + 1; j < n; ++j) {
            const unsigned char* B = &dseq[(size_t)j * Lc];
            int m = 0, v = 0;
            for (int k = 0; k < Lc; ++k) {
                int a = A[k], b = B[k];
                int ok = (a < ns) & (b < ns);
                v += ok; m += ok & (a == b);
            }
            double p = (v < 5) ? 0.75 : 1.0 - (double)m / (double)v;
            double d;
            if (ns == 4) {
                double z = 1.0 - 4.0 * p / 3.0;
                d = (z <= 0.02) ? dmax : -0.75 * std::log(z);
            } else {
                double z = 1.0 - p - 0.2 * p * p;
                d = (z <= 0.01) ? dmax : -std::log(z);
            }
            if (d > dmax) d = dmax;
            if (d < 1e-7) d = 1e-7;
            D[(size_t)i * n + j] = (float)d;
            D[(size_t)j * n + i] = (float)d;
        }
    }
    if (verbose) fprintf(stderr, "[quercus] distances done  %.1fs\n", elapsed());

    // neighbour joining with slot compaction
    nnode = 2 * n - 2;
    par.assign(nnode, -1); chv.assign((size_t)nnode * 3, -1); nchv.assign(nnode, 0);
    blen.assign(nnode, 0.1);
    vector<int> idx(n); for (int i = 0; i < n; ++i) idx[i] = i;
    vector<double> r(n, 0.0);
    for (int i = 0; i < n; ++i) { double s = 0; const float* Di = &D[(size_t)i * n]; for (int j = 0; j < n; ++j) s += Di[j]; r[i] = s; }
    int m = n, nextnode = n;
    while (m > 3) {
        double inv = 1.0 / (m - 2);
        double bestq = 1e300; int ba = -1, bb = -1;
#pragma omp parallel if (m > 64)
        {
            double lq = 1e300; int la = -1, lb = -1;
#pragma omp for schedule(static) nowait
            for (int a = 1; a < m; ++a) {
                const float* Da = &D[(size_t)a * n];
                double ua = r[a] * inv;
                double bq = lq; int bbb = -1;
                for (int b = 0; b < a; ++b) {
                    double q = (double)Da[b] - ua - r[b] * inv;
                    if (q < bq) { bq = q; bbb = b; }
                }
                if (bbb >= 0) { lq = bq; la = a; lb = bbb; }
            }
#pragma omp critical
            { if (lq < bestq) { bestq = lq; ba = la; bb = lb; } }
        }
        if (ba < 0) { ba = 1; bb = 0; }
        int a = ba, b = bb;   // a > b
        double dab = D[(size_t)a * n + b];
        double la = 0.5 * dab + 0.5 * (r[a] - r[b]) * inv;
        double lb = dab - la;
        if (la < BLMIN) la = BLMIN; if (lb < BLMIN) lb = BLMIN;
        int u = nextnode++;
        int na = idx[a], nb2 = idx[b];
        par[na] = u; par[nb2] = u; blen[na] = la; blen[nb2] = lb;
        chv[(size_t)u * 3 + 0] = na; chv[(size_t)u * 3 + 1] = nb2; nchv[u] = 2;
        // new distances into slot b (keep lower index), then remove slot a
        double rb = 0;
        float* Db = &D[(size_t)b * n];
        float* Da = &D[(size_t)a * n];
        for (int k = 0; k < m; ++k) {
            if (k == a || k == b) continue;
            double nd = 0.5 * ((double)Db[k] + (double)Da[k] - dab);
            if (nd < 1e-7) nd = 1e-7;
            r[k] += nd - (double)Db[k] - (double)Da[k];
            Db[k] = (float)nd; D[(size_t)k * n + b] = (float)nd;
            rb += nd;
        }
        Db[b] = 0.0f; r[b] = rb; idx[b] = u;
        int last = m - 1;
        if (a != last) {
            for (int k = 0; k < m; ++k) {
                float val = D[(size_t)last * n + k];
                D[(size_t)a * n + k] = val;
                D[(size_t)k * n + a] = val;
            }
            D[(size_t)a * n + a] = 0.0f;
            r[a] = r[last]; idx[a] = idx[last];
        }
        --m;
    }
    // final three
    int x = idx[0], y = idx[1], z = idx[2];
    double dxy = D[(size_t)1 * n + 0], dxz = D[(size_t)2 * n + 0], dyz = D[(size_t)2 * n + 1];
    double bx = 0.5 * (dxy + dxz - dyz), by = 0.5 * (dxy + dyz - dxz), bz = 0.5 * (dxz + dyz - dxy);
    if (bx < BLMIN) bx = BLMIN; if (by < BLMIN) by = BLMIN; if (bz < BLMIN) bz = BLMIN;
    int rt = nextnode++;
    root = rt;
    par[x] = rt; par[y] = rt; par[z] = rt;
    blen[x] = bx; blen[y] = by; blen[z] = bz;
    chv[(size_t)rt * 3 + 0] = x; chv[(size_t)rt * 3 + 1] = y; chv[(size_t)rt * 3 + 2] = z;
    nchv[rt] = 3;
    nint = n - 2;
    if (nextnode != nnode) fprintf(stderr, "[quercus] node count mismatch %d %d\n", nextnode, nnode);
}

// ----------------------------------------------------------- reroot at centroid
static void reroot_centroid() {
    // subtree sizes under current root
    build_order();
    vector<int> sz(nnode, 1);
    for (size_t i = 0; i < postord.size(); ++i) {
        int v = postord[i]; int s = 0;
        for (int j = 0; j < nchv[v]; ++j) s += sz[chv[(size_t)v * 3 + j]];
        sz[v] = s;
    }
    int best = root; long bestmax = 1L << 60;
    for (int v = ntax; v < nnode; ++v) {
        long mx = 0;
        for (int j = 0; j < nchv[v]; ++j) mx = std::max(mx, (long)sz[chv[(size_t)v * 3 + j]]);
        long outside = (long)ntax - sz[v];
        if (v != root) mx = std::max(mx, outside);
        if (mx < bestmax) { bestmax = mx; best = v; }
    }
    if (best == root) return;
    // re-root: walk path from best to old root, reversing parent links
    vector<int> path;
    for (int v = best; v != -1; v = par[v]) path.push_back(v);
    // path[0]=best ... path.back()=root
    // old root has 3 children; after rerooting it keeps 2 (loses the path child)
    for (size_t i = path.size() - 1; i > 0; --i) {
        int p = path[i], c = path[i - 1];
        // remove c from p's children
        int k = 0;
        for (int j = 0; j < nchv[p]; ++j) if (chv[(size_t)p * 3 + j] != c) chv[(size_t)p * 3 + (k++)] = chv[(size_t)p * 3 + j];
        nchv[p] = k;
        for (int j = k; j < 3; ++j) chv[(size_t)p * 3 + j] = -1;
        // add p as child of c
        chv[(size_t)c * 3 + nchv[c]] = p; nchv[c] = nchv[c] + 1;
        par[p] = c; blen[p] = blen[c];
    }
    par[best] = -1; blen[best] = 0.0;
    root = best;
    if (nchv[root] != 3) fprintf(stderr, "[quercus] reroot degree %d\n", nchv[root]);
    build_order();
}

// ------------------------------------------------------------------- sweep
struct Snap { vector<int> par, chv, nchv; vector<double> blen; int root; };
static void snap_save(Snap& s) { s.par = par; s.chv = chv; s.nchv = nchv; s.blen = blen; s.root = root; }
static void snap_load(const Snap& s) { par = s.par; chv = s.chv; nchv = s.nchv; blen = s.blen; root = s.root; }

static void ensure_dn(int d) {
    if ((int)dnC.size() <= d) { dnC.resize(d + 1); dnS.resize(d + 1); }
    if (dnC[d].empty()) { dnC[d].assign(VSZ, 0.0f); dnS[d].assign(NP, 0.0); }
}

static void compute_dn(int v, int d) {
    int u = par[v];
    Arm arms[2]; int k = 0;
    if (u == root) {
        for (int j = 0; j < nchv[u]; ++j) {
            int c = chv[(size_t)u * 3 + j];
            if (c != v) arms[k++] = arm_of(c);
        }
    } else {
        Arm a; a.tip = -1; a.clv = dnC[d - 1].data(); a.S = dnS[d - 1].data(); a.len = blen[u];
        arms[k++] = a;
        for (int j = 0; j < nchv[u]; ++j) {
            int c = chv[(size_t)u * 3 + j];
            if (c != v) arms[k++] = arm_of(c);
        }
    }
    ensure_dn(d);
    comb(dnC[d].data(), dnS[d].data(), arms, 2);
}

static vector<float> tC1, tC2;
static vector<double> tS1, tS2;

static long nni_applied = 0, nni_tried = 0, nni_max = 1L << 60;
static double nni_gain = 0.0;

// returns the subtree moved out of v (now a child of par[v]), or -1 if no move
static int try_nni(int v, int d) {
    int u = par[v];
    if (v < ntax) return -1;
    // arms: A,B = children of v ; C = first non-v child of u ; D = rest
    int A = chv[(size_t)v * 3 + 0], B = chv[(size_t)v * 3 + 1];
    int C = -1, E = -1;
    for (int j = 0; j < nchv[u]; ++j) { int c = chv[(size_t)u * 3 + j]; if (c != v) { if (C < 0) C = c; else E = c; } }
    if (C < 0) return -1;
    Arm armA = arm_of(A), armB = arm_of(B), armC = arm_of(C), armD;
    if (u == root) { if (E < 0) return -1; armD = arm_of(E); }
    else { armD.tip = -1; armD.clv = dnC[d - 1].data(); armD.S = dnS[d - 1].data(); armD.len = blen[u]; }
    ++nni_tried;
    if (u == root && getenv("QUERCUS_DEBUG")) {
        vector<int> sp = postord;
        build_order(); compute_up_all();
        double ex = tree_logl();
        postord = sp;
        make_coef(-1, UPC(v), UPS(v), dnC[d].data(), dnS[d].data());
        fprintf(stderr, "[dbgroot] v=%d exact(before) %.3f  local(before) %.3f  A=%d B=%d C=%d E=%d bl v=%.4f C=%.4f E=%.4f\n",
                v, ex, coef_logl(blen[v]), A, B, C, E, blen[v], blen[C], blen[E]);
    }
    double tc = blen[v];
    // config 0 (current): up[v] vs dn[v]
    make_coef(-1, UPC(v), UPS(v), dnC[d].data(), dnS[d].data());
    double l0; double t0 = opt_t(tc, &l0);
    blen[v] = t0;
    tC1.resize(VSZ); tS1.resize(NP); tC2.resize(VSZ); tS2.resize(NP);
    double bestl = l0; int bestcfg = 0; double bestt = t0;
    for (int cfg = 1; cfg <= 2; ++cfg) {
        Arm n1[2], n2[2];
        if (cfg == 1) { n1[0] = armA; n1[1] = armC; n2[0] = armB; n2[1] = armD; }
        else          { n1[0] = armB; n1[1] = armC; n2[0] = armA; n2[1] = armD; }
        comb(tC1.data(), tS1.data(), n1, 2);
        comb(tC2.data(), tS2.data(), n2, 2);
        make_coef(-1, tC1.data(), tS1.data(), tC2.data(), tS2.data());
        double l; double t = opt_t(t0, &l);
        if (l > bestl + 1e-6) { bestl = l; bestcfg = cfg; bestt = t; }
    }
    if (bestcfg == 0 || nni_applied >= nni_max) return -1;
    nni_gain += bestl - l0;
    // apply: swap child (cfg==1 ? B : A) of v with C (child of u)
    int mv = (bestcfg == 1) ? B : A;
    int slotv = (bestcfg == 1) ? 1 : 0;
    int slotu = -1;
    for (int j = 0; j < nchv[u]; ++j) if (chv[(size_t)u * 3 + j] == C) slotu = j;
    chv[(size_t)v * 3 + slotv] = C; par[C] = v;
    chv[(size_t)u * 3 + slotu] = mv; par[mv] = u;
    blen[v] = bestt;
    ++nni_applied;
    // refresh up[v] and dn[v]
    {
        Arm arms[2]; for (int j = 0; j < 2; ++j) arms[j] = arm_of(chv[(size_t)v * 3 + j]);
        comb(UPC(v), UPS(v), arms, 2);
    }
    compute_dn(v, d);
    if (getenv("QUERCUS_DEBUG")) {
        // structural validation + exact likelihood after this move
        vector<int> seen(nnode, 0);
        vector<int> stk2; stk2.push_back(root); int cnt = 0, bad = 0;
        while (!stk2.empty()) {
            int x = stk2.back(); stk2.pop_back();
            if (seen[x]++) { bad = 1; break; }
            ++cnt;
            for (int j = 0; j < nchv[x]; ++j) { int c = chv[(size_t)x * 3 + j]; if (par[c] != x) bad = 2; stk2.push_back(c); }
        }
        if (bad || cnt != nnode) fprintf(stderr, "[dbg] STRUCT bad=%d cnt=%d/%d\n", bad, cnt, nnode);
        vector<int> sp = postord; int sr = root;
        build_order(); compute_up_all();
        double ex = tree_logl();
        fprintf(stderr, "[dbg] nni %ld cfg%d v=%d d=%d pred %.3f exact %.3f\n", nni_applied, bestcfg, v, d, bestl, ex);
        if (u == root) {
            compute_dn(v, d);
            make_coef(-1, UPC(v), UPS(v), dnC[d].data(), dnS[d].data());
            fprintf(stderr, "[dbgroot2] fresh-local %.3f at t=%.5f ; chld(v)=%d,%d bl=%.5f,%.5f ; root chld=%d,%d,%d\n",
                    coef_logl(blen[v]), blen[v], chv[(size_t)v*3+0], chv[(size_t)v*3+1],
                    blen[chv[(size_t)v*3+0]], blen[chv[(size_t)v*3+1]],
                    chv[(size_t)root*3+0], chv[(size_t)root*3+1], chv[(size_t)root*3+2]);
        }
        postord = sp; root = sr;
    }
    return mv;
}

// pre-order sweep: branch lengths (+ optional NNI)
static void sweep(bool do_nni) {
    struct It { int node, parent, depth; };
    vector<It> stk;
    for (int j = nchv[root] - 1; j >= 0; --j) stk.push_back({chv[(size_t)root * 3 + j], root, 1});
    while (!stk.empty()) {
        It it = stk.back(); stk.pop_back();
        int v = it.node;
        if (par[v] != it.parent) continue;
        int d = it.depth;
        compute_dn(v, d);
        if (v < ntax) {
            make_coef(v, 0, 0, dnC[d].data(), dnS[d].data());
            double l; blen[v] = opt_t(blen[v], &l);
            continue;
        }
        int moved = -1;
        if (do_nni) {
            moved = try_nni(v, d);
        } else {
            make_coef(-1, UPC(v), UPS(v), dnC[d].data(), dnS[d].data());
            double l; blen[v] = opt_t(blen[v], &l);
        }
        // a subtree pushed out of v becomes a sibling at this depth: visit it after
        // v's subtree, while dn[par(v)] is still intact on the stack
        if (moved >= 0) stk.push_back({moved, par[v], d});
        for (int j = nchv[v] - 1; j >= 0; --j) stk.push_back({chv[(size_t)v * 3 + j], v, d + 1});
        if (elapsed() > deadline) { if (verbose) fprintf(stderr, "[quercus] sweep hit deadline\n"); return; }
    }
}

// --------------------------------------------------------------------- SPR
// Prune subtree(v) and score re-insertion into every edge within `maxrad`
// edges of the pruning point.  Conditional vectors on the far side of each
// candidate edge come from the stored up/dn arrays (they never contain the
// pruned subtree); the near-side vector is rebuilt incrementally as the
// search walks outward, so every score is an exact likelihood of the
// rearranged tree for the given branch lengths (pendant branch optimised,
// target edge split in half).
struct Cand { double sc; int v; int z; double pend; };
static vector<vector<float> >  towC;
static vector<vector<double> > towS;
static vector<float>  mC; static vector<double> mS;
static vector<float>  nnC; static vector<double> nnS;
static long spr_scanned = 0;
static long spr_max = 1L << 60;

static void ensure_tow(int d) {
    if ((int)towC.size() <= d) { towC.resize(d + 1); towS.resize(d + 1); }
    if (towC[d].empty()) { towC[d].assign(VSZ, 0.0f); towS[d].assign(NP, 0.0); }
}

static void neighbours(int nd, int* nb, Arm* na, int& cnt) {
    cnt = 0;
    for (int j = 0; j < nchv[nd]; ++j) { int c = chv[(size_t)nd * 3 + j]; nb[cnt] = c; na[cnt] = arm_of(c); ++cnt; }
    if (nd != root) {
        Arm a; a.tip = -1; a.clv = DNC(nd); a.S = DNS(nd); a.len = blen[nd];
        nb[cnt] = par[nd]; na[cnt] = a; ++cnt;
    }
}

static void spr_one(int v, int maxrad, double thresh, Cand& best) {
    int u = par[v];
    if (u == root) return;
    int C = -1;
    for (int j = 0; j < nchv[u]; ++j) { int c = chv[(size_t)u * 3 + j]; if (c != v) C = c; }
    if (C < 0) return;
    int pu = par[u];
    Arm vArm = arm_of(v);              // pendant subtree
    double merged = blen[C] + blen[u];
    const int POOL = 2 * maxrad + 6;
    for (int b = 0; b < POOL; ++b) ensure_tow(b);
    struct St { int nd, from, depth, buf; };
    vector<St> stk;
    vector<int> freel;
    for (int dir = 0; dir < 2; ++dir) {
        int nd = (dir == 0) ? C : pu;
        if (nd < ntax) continue;       // nothing to explore through a tip
        freel.clear();
        for (int b = POOL - 1; b >= 1; --b) freel.push_back(b);
        Arm a0;
        if (dir == 0) { a0.tip = -1; a0.clv = DNC(u); a0.S = DNS(u); a0.len = merged; }
        else          { a0 = arm_of(C); a0.len = merged; }
        comb(towC[0].data(), towS[0].data(), &a0, 1);
        stk.clear();
        stk.push_back({nd, u, 0, 0});
        while (!stk.empty()) {
            St it = stk.back(); stk.pop_back();
            int cur = it.nd, from = it.from, d = it.depth;
            int nb[3]; Arm na[3]; int cnt = 0;
            neighbours(cur, nb, na, cnt);
            for (int a = 0; a < cnt; ++a) {
                if (nb[a] == from) continue;
                int y = nb[a];
                int ob = -1;
                for (int b = 0; b < cnt; ++b) if (b != a && nb[b] != from) ob = b;
                if (ob < 0) continue;
                // near-side vector at `cur` for the edge (cur,y)
                Arm m[2];
                m[0].tip = -1; m[0].clv = towC[it.buf].data(); m[0].S = towS[it.buf].data(); m[0].len = 0.0;
                m[1] = na[ob];
                comb(mC.data(), mS.data(), m, 2);
                // candidate: split edge (cur,y) in half, hang subtree(v) there
                double ley = na[a].len;
                Arm nn[2];
                nn[0].tip = -1; nn[0].clv = mC.data(); nn[0].S = mS.data(); nn[0].len = 0.5 * ley;
                nn[1] = na[a]; nn[1].len = 0.5 * ley;
                comb(nnC.data(), nnS.data(), nn, 2);
                if (vArm.tip >= 0) make_coef(vArm.tip, 0, 0, nnC.data(), nnS.data());
                else               make_coef(-1, vArm.clv, vArm.S, nnC.data(), nnS.data());
                double sc; double pend = opt_t(blen[v], &sc);
                ++spr_scanned;
                int z = (par[y] == cur) ? y : cur;      // edge identified by its child node
                if (sc > best.sc && sc > thresh) { best.sc = sc; best.v = v; best.z = z; best.pend = pend; }
                // walk outward (own scratch buffer per stack entry)
                if (y >= ntax && d + 1 < maxrad && !freel.empty()) {
                    int bi = freel.back(); freel.pop_back();
                    Arm tr; tr.tip = -1; tr.clv = mC.data(); tr.S = mS.data(); tr.len = ley;
                    comb(towC[bi].data(), towS[bi].data(), &tr, 1);
                    stk.push_back({y, cur, d + 1, bi});
                }
            }
            if (it.buf != 0) freel.push_back(it.buf);
        }
    }
}

static bool spr_apply(const Cand& c) {
    int v = c.v, z = c.z;
    if (v == root || z == root) return false;
    int u = par[v];
    if (u < 0 || u == root || nchv[u] != 2) return false;
    // z must lie outside subtree(v) and must not be u or v
    for (int x = z; x != -1; x = par[x]) if (x == v || x == u) return false;
    int C = -1;
    for (int j = 0; j < nchv[u]; ++j) { int cc = chv[(size_t)u * 3 + j]; if (cc != v) C = cc; }
    if (C < 0 || C == z) return false;
    int pu = par[u];
    int slot = -1;
    for (int j = 0; j < nchv[pu]; ++j) if (chv[(size_t)pu * 3 + j] == u) slot = j;
    if (slot < 0) return false;
    // prune: contract u, join C directly to pu
    chv[(size_t)pu * 3 + slot] = C; par[C] = pu; blen[C] += blen[u];
    // regraft: reuse node u as the new internal node on the edge (par(z), z)
    int pz = par[z];
    int s2 = -1;
    for (int j = 0; j < nchv[pz]; ++j) if (chv[(size_t)pz * 3 + j] == z) s2 = j;
    if (s2 < 0) return false;          // cannot happen
    chv[(size_t)pz * 3 + s2] = u; par[u] = pz;
    double lz = blen[z] * 0.5;
    if (lz < BLMIN) lz = BLMIN;
    blen[u] = lz; blen[z] = lz;
    chv[(size_t)u * 3 + 0] = z; chv[(size_t)u * 3 + 1] = v; chv[(size_t)u * 3 + 2] = -1; nchv[u] = 2;
    par[z] = u; par[v] = u;
    blen[v] = c.pend < BLMIN ? BLMIN : c.pend;
    return true;
}

// one SPR pass: scan every subtree, then apply non-overlapping improving moves
static double spr_round(double L0, int maxrad, double timecap) {
    Snap snap; snap_save(snap);
    compute_up_all();
    if (dnAC.empty()) { dnAC.assign((size_t)nint * VSZ, 0.0f); dnAS.assign((size_t)nint * NP, 0.0); }
    compute_dn_all();
    mC.assign(VSZ, 0.0f); mS.assign(NP, 0.0); nnC.assign(VSZ, 0.0f); nnS.assign(NP, 0.0);
    if (verbose > 1) {
        for (size_t q = 0; q < postord.size() && q < 3; ++q) {
            int v = postord[q];
            if (v == root) continue;
            make_coef(-1, UPC(v), UPS(v), DNC(v), DNS(v));
            fprintf(stderr, "[sprchk] v=%d depth=%d dnall-branch logL %.3f (tree %.3f) S[0]=%.3f\n",
                    v, depthv[v], coef_logl(blen[v]), L0, DNS(v)[0]);
        }
    }
    vector<Cand> cl;
    spr_scanned = 0;
    double thresh = L0 + 0.01;
    for (int v = 0; v < nnode; ++v) {
        if (v == root) continue;
        Cand best; best.sc = -1e300; best.v = -1; best.z = -1; best.pend = 0.1;
        spr_one(v, maxrad, thresh, best);
        if (best.v >= 0) cl.push_back(best);
        if (elapsed() > timecap) break;
    }
    std::sort(cl.begin(), cl.end(), [](const Cand& a, const Cand& b) { return a.sc > b.sc; });
    vector<char> used(nnode, 0);
    long napp = 0;
    for (size_t i = 0; i < cl.size(); ++i) {
        const Cand& c = cl[i];
        int v = c.v, z = c.z, u = par[v];
        if (u < 0) continue;
        int pz = par[z];
        if (used[v] || used[z] || used[u] || (pz >= 0 && used[pz])) continue;
        int C = -1;
        for (int j = 0; j < nchv[u]; ++j) { int cc = chv[(size_t)u * 3 + j]; if (cc != v) C = cc; }
        int pu = par[u];
        if (C >= 0 && used[C]) continue;
        if (pu >= 0 && used[pu]) continue;
        if (napp >= spr_max) break;
        if (!spr_apply(c)) continue;
        if (verbose > 1) fprintf(stderr, "[spr] apply v=%d z=%d pred %.3f\n", c.v, c.z, c.sc);
        used[v] = used[z] = used[u] = 1;
        if (C >= 0) used[C] = 1;
        if (pu >= 0) used[pu] = 1;
        if (pz >= 0) used[pz] = 1;
        ++napp;
    }
    build_order();
    compute_up_all();
    double after = tree_logl();
    if (verbose) fprintf(stderr, "[quercus] spr: cand %zu applied %ld scanned %ld  logL %.3f -> %.3f  %.1fs\n",
                         cl.size(), napp, spr_scanned, L0, after, elapsed());
    if (after < L0 - 1e-4) {
        snap_load(snap); build_order(); compute_up_all();
        return L0;
    }
    return after;
}

// --------------------------------------------- hill climbing / perturbation
static double optimize_rounds(int maxround, double L0, double timecap, const char* tag) {
    Snap snap;
    for (int rd = 0; rd < maxround; ++rd) {
        if (elapsed() > timecap) break;
        snap_save(snap);
        nni_applied = 0; nni_tried = 0; nni_gain = 0;
        sweep(true);
        build_order();
        compute_up_all();
        double after = tree_logl();
        if (verbose > 1) fprintf(stderr, "[quercus]   %s round %d: nni %ld/%ld logL %.3f -> %.3f  %.1fs\n",
                                 tag, rd, nni_applied, nni_tried, L0, after, elapsed());
        if (after < L0 - 1e-4) {            // local evaluation misled us: keep the better tree
            snap_load(snap); build_order(); compute_up_all();
            return L0;
        }
        bool stop = (nni_applied == 0) || (after - L0 < 0.02);
        L0 = after;
        if (stop) break;
    }
    return L0;
}

static unsigned long long rngs = 88172645463325252ULL;
static inline unsigned long long xr() { rngs ^= rngs << 13; rngs ^= rngs >> 7; rngs ^= rngs << 17; return rngs; }

// apply `count` random NNIs (topology perturbation)
static void random_nni(int count) {
    int done = 0, guard = 0;
    while (done < count && guard < count * 40 + 100) {
        ++guard;
        int v = ntax + (int)(xr() % (unsigned long long)(nnode - ntax));
        if (v == root) continue;
        int u = par[v];
        int C = -1;
        for (int j = 0; j < nchv[u]; ++j) { int c = chv[(size_t)u * 3 + j]; if (c != v) { C = c; break; } }
        if (C < 0) continue;
        int slotv = (int)(xr() & 1ULL);
        int mv = chv[(size_t)v * 3 + slotv];
        int slotu = -1;
        for (int j = 0; j < nchv[u]; ++j) if (chv[(size_t)u * 3 + j] == C) slotu = j;
        if (slotu < 0) continue;
        chv[(size_t)v * 3 + slotv] = C; par[C] = v;
        chv[(size_t)u * 3 + slotu] = mv; par[mv] = u;
        ++done;
    }
}

// ------------------------------------------------------------------- main
int main(int argc, char** argv) {
    t_start = now_s();
    if (argc < 3) { fprintf(stderr, "usage: quercus msa.fasta out.nwk [threads]\n"); return 1; }
    const char* inpath = argv[1];
    const char* outpath = argv[2];
    nthreads = (argc > 3) ? atoi(argv[3]) : 1;
    if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
    omp_set_num_threads(nthreads);
    omp_set_dynamic(0);
#endif
    // conditional-vector memory budget: a fraction of what the machine has free,
    // clamped so we neither thrash nor waste a big node
    double memcap = 1.1e10;
    {
        FILE* mf = fopen("/proc/meminfo", "r");
        if (mf) {
            char line[256]; double availkb = 0, totkb = 0;
            while (fgets(line, sizeof line, mf)) {
                double v;
                if (sscanf(line, "MemAvailable: %lf kB", &v) == 1) availkb = v;
                else if (sscanf(line, "MemTotal: %lf kB", &v) == 1) totkb = v;
            }
            fclose(mf);
            double avail = (availkb > 0 ? availkb : totkb) * 1024.0;
            if (avail > 0) {
                memcap = 0.35 * avail;
                if (memcap < 1.0e9) memcap = 1.0e9;
                if (memcap > 1.2e10) memcap = 1.2e10;   // stay well inside a modest RAM allocation
            }
        }
    }
    if (const char* e = getenv("QUERCUS_MEM")) memcap = atof(e);
    if (const char* e = getenv("QUERCUS_VERBOSE")) verbose = atoi(e);
    double maxsec = -1;
    if (const char* e = getenv("QUERCUS_MAXSEC")) maxsec = atof(e);
    if (const char* e = getenv("QUERCUS_MAXNNI")) nni_max = atol(e);
    if (const char* e = getenv("QUERCUS_SPRMAX")) spr_max = atol(e);

    vector<string> nm, sq;
    read_fasta(inpath, nm, sq);
    ntax = (int)nm.size();
    if (ntax < 4) { fprintf(stderr, "need >=4 sequences\n"); return 1; }
    size_t L = sq[0].size();
    for (int i = 0; i < ntax; ++i) if (sq[i].size() != L) { fprintf(stderr, "unequal sequence lengths\n"); return 1; }
    names = nm;
    // detect data type
    long cnt_acgt = 0, cnt_let = 0;
    for (int i = 0; i < ntax; i += std::max(1, ntax / 50)) {
        for (size_t k = 0; k < L; ++k) {
            char c = sq[i][k];
            if (c >= 'A' && c <= 'Z') { ++cnt_let; if (c=='A'||c=='C'||c=='G'||c=='T'||c=='U'||c=='N') ++cnt_acgt; }
        }
    }
    bool isdna = (cnt_let == 0) || ((double)cnt_acgt / (double)cnt_let > 0.92);
    NS = isdna ? 4 : 20;
    const char* ORD = isdna ? DNA_ORD : AA_ORD;
    unsigned char mapc[256];
    for (int i = 0; i < 256; ++i) mapc[i] = (unsigned char)NS;
    for (int i = 0; i < NS; ++i) mapc[(unsigned char)ORD[i]] = (unsigned char)i;
    if (isdna) mapc[(unsigned char)'U'] = mapc[(unsigned char)'T'];
    if (maxsec < 0) maxsec = (ntax >= 4000) ? 10.2 * 3600.0 : 1.55 * 3600.0;
    deadline = maxsec;
    if (verbose) fprintf(stderr, "[quercus] %d taxa, %zu columns, %s, %d threads, cap %.0fs, mem budget %.1f GB\n",
                         ntax, L, isdna ? "DNA" : "AA", nthreads, maxsec, memcap / 1e9);

    // encoded alignment
    vector<unsigned char> enc((size_t)ntax * L);
    for (int i = 0; i < ntax; ++i) {
        const string& s = sq[i];
        unsigned char* d = &enc[(size_t)i * L];
        for (size_t k = 0; k < L; ++k) d[k] = mapc[(unsigned char)s[k]];
    }
    { vector<string> tmp; sq.swap(tmp); }

    // state frequencies (empirical, with LG prior pseudocount for AA)
    PI.assign(NS, 0.0);
    {
        vector<double> cntv(NS, 0.0);
        long step = std::max(1L, (long)((double)ntax * L / 2.0e7));
        for (size_t k = 0; k < (size_t)ntax * L; k += step) if (enc[k] < NS) cntv[enc[k]] += 1.0;
        double tot = 0; for (int i = 0; i < NS; ++i) tot += cntv[i];
        if (tot < 100) { for (int i = 0; i < NS; ++i) cntv[i] = 1.0; tot = NS; }
        for (int i = 0; i < NS; ++i) {
            double p = cntv[i] / tot;
            if (p < 1e-4) p = 1e-4;
            PI[i] = p;
        }
        double s = 0; for (int i = 0; i < NS; ++i) s += PI[i];
        for (int i = 0; i < NS; ++i) PI[i] /= s;
    }
    // exchangeabilities
    Rsym.assign((size_t)NS * NS, 1.0);
    if (!isdna) {
        int t = 0;
        for (int i = 1; i < 20; ++i)
            for (int j = 0; j < i; ++j) { double r = LG_R[t++]; Rsym[(size_t)i * 20 + j] = r; Rsym[(size_t)j * 20 + i] = r; }
    }
    gshape = 1.0;
    set_model();
    prep_tip_a();

    // ---------------- distances on a column subsample
    {
        double pairs = 0.5 * (double)ntax * (double)ntax;
        long Lcap = (long)std::max(400.0, 2.2e11 / std::max(1.0, pairs));
        if ((long)L < Lcap) Lcap = (long)L;
        int Lc = (int)Lcap;
        vector<unsigned char> dseq((size_t)ntax * Lc);
        double stepd = (double)L / (double)Lc;
        vector<int> cols(Lc);
        for (int k = 0; k < Lc; ++k) { long c = (long)(k * stepd); if (c >= (long)L) c = (long)L - 1; cols[k] = (int)c; }
#pragma omp parallel for schedule(static)
        for (int i = 0; i < ntax; ++i) {
            const unsigned char* s = &enc[(size_t)i * L];
            unsigned char* d = &dseq[(size_t)i * Lc];
            for (int k = 0; k < Lc; ++k) d[k] = s[cols[k]];
        }
        if (verbose) fprintf(stderr, "[quercus] distance columns %d\n", Lc);
        nj_build(dseq, Lc, nthreads);
    }
    if (verbose) fprintf(stderr, "[quercus] NJ done %.1fs\n", elapsed());
    reroot_centroid();
    write_newick(outpath);
    if (verbose) fprintf(stderr, "[quercus] start tree written, maxdepth %d, %.1fs\n", maxdepth, elapsed());

    // ---------------- choose pattern budget, compress patterns
    {
        size_t vecbytes = (size_t)NCAT * NS * 4 + 8;          // per pattern per vector
        size_t nvec = 2 * (size_t)nint + (size_t)maxdepth + 8;  // up + dn(all) + dn stack + temps
        long npmax = (long)(memcap / ((double)vecbytes * (double)nvec));
        if (npmax < 200) npmax = 200;
        long ncols = std::min((long)L, npmax * 2);            // compression gives some slack
        if (ncols < 1) ncols = 1;
        // pick columns by uniform stride
        vector<int> cols;
        if (ncols >= (long)L) { cols.resize(L); for (size_t k = 0; k < L; ++k) cols[k] = (int)k; }
        else {
            double stepd = (double)L / (double)ncols;
            cols.resize(ncols);
            for (long k = 0; k < ncols; ++k) { long c = (long)(k * stepd); if (c >= (long)L) c = (long)L - 1; cols[k] = (int)c; }
        }
        // compress identical columns
        std::unordered_map<unsigned long long, vector<int> > hm;
        hm.reserve(cols.size() * 2);
        vector<int> uniqcol; vector<double> wgt;
        vector<unsigned char> colbuf((size_t)ntax);
        vector<vector<unsigned char> > upat;
        for (size_t ci = 0; ci < cols.size(); ++ci) {
            int c = cols[ci];
            unsigned long long h = 1469598103934665603ULL;
            for (int i = 0; i < ntax; ++i) { unsigned char x = enc[(size_t)i * L + c]; colbuf[i] = x; h = (h ^ x) * 1099511628211ULL; }
            vector<int>& bucket = hm[h];
            int found = -1;
            for (size_t b = 0; b < bucket.size(); ++b) {
                int pid = bucket[b];
                if (memcmp(upat[pid].data(), colbuf.data(), (size_t)ntax) == 0) { found = pid; break; }
            }
            if (found >= 0) wgt[found] += 1.0;
            else { bucket.push_back((int)upat.size()); upat.push_back(colbuf); wgt.push_back(1.0); }
        }
        long nuse = (long)upat.size();
        if (nuse > npmax) {
            // keep a stride subsample of patterns (weights preserved per kept pattern)
            double stepd = (double)nuse / (double)npmax;
            vector<vector<unsigned char> > u2; vector<double> w2;
            for (long k = 0; k < npmax; ++k) {
                long id = (long)(k * stepd); if (id >= nuse) id = nuse - 1;
                u2.push_back(upat[id]); w2.push_back(wgt[id]);
            }
            upat.swap(u2); wgt.swap(w2); nuse = (long)upat.size();
        }
        NP = (int)nuse;
        patw = wgt;
        tipst.assign((size_t)ntax * NP, (unsigned char)NS);
        for (int p = 0; p < NP; ++p)
            for (int i = 0; i < ntax; ++i) tipst[(size_t)i * NP + p] = upat[p][i];
        VSZ = (size_t)NP * NCAT * NS;
        if (verbose) fprintf(stderr, "[quercus] patterns %d (cols sampled %zu of %zu), clv mem %.2f GB\n",
                             NP, cols.size(), L, (double)nvec * (double)NP * vecbytes / 1e9);
    }
    { vector<unsigned char> tmp; enc.swap(tmp); }

    upC.assign((size_t)nint * VSZ, 0.0f);
    upS.assign((size_t)nint * NP, 0.0);
    tC1.assign(VSZ, 0.0f); tS1.assign(NP, 0.0);
    tC2.assign(VSZ, 0.0f); tS2.assign(NP, 0.0);

    build_order();
    compute_up_all();
    double L0 = tree_logl();
    if (verbose) fprintf(stderr, "[quercus] initial logL %.3f  %.1fs\n", L0, elapsed());
    if (getenv("QUERCUS_CHECK")) {
        // consistency: likelihood computed at an internal branch must match the root value
        int v = chv[(size_t)root * 3 + 0];
        ensure_dn(1); compute_dn(v, 1);
        if (v < ntax) make_coef(v, 0, 0, dnC[1].data(), dnS[1].data());
        else          make_coef(-1, UPC(v), UPS(v), dnC[1].data(), dnS[1].data());
        fprintf(stderr, "[check] root %.6f  branch %.6f\n", L0, coef_logl(blen[v]));
        int v2 = -1;
        for (size_t i = 0; i < postord.size(); ++i) { int x = postord[i]; if (depthv[x] == 2) { v2 = x; break; } }
        if (v2 > 0) {
            int u = par[v2];
            ensure_dn(depthv[u]); compute_dn(u, depthv[u]);
            ensure_dn(depthv[v2]); compute_dn(v2, depthv[v2]);
            make_coef(-1, UPC(v2), UPS(v2), dnC[depthv[v2]].data(), dnS[depthv[v2]].data());
            fprintf(stderr, "[check] deep branch %.6f (depth %d)\n", coef_logl(blen[v2]), depthv[v2]);
        }
    }

    // ---------------- branch lengths, then model parameters
    sweep(false);
    compute_up_all();
    L0 = tree_logl();
    if (verbose) fprintf(stderr, "[quercus] after BL  logL %.3f  %.1fs\n", L0, elapsed());

    // alpha
    {
        double besta = gshape, bestl = L0;
        const double cand[] = {0.2, 0.35, 0.5, 0.7, 1.0, 1.5, 2.5};
        for (int i = 0; i < 7; ++i) {
            gshape = cand[i]; set_model(); prep_tip_a();
            compute_up_all();
            double l = tree_logl();
            if (l > bestl) { bestl = l; besta = cand[i]; }
            if (elapsed() > deadline * 0.25) break;
        }
        gshape = besta; set_model(); prep_tip_a(); compute_up_all();
        L0 = tree_logl();
        if (verbose) fprintf(stderr, "[quercus] alpha %.3f logL %.3f  %.1fs\n", gshape, L0, elapsed());
    }
    // GTR rates for DNA: coordinate-wise Brent (5 free params, G<->T fixed at 1)
    if (isdna) {
        int pi_[5] = {0, 0, 0, 1, 1}, pj_[5] = {1, 2, 3, 2, 3};
        for (int pass = 0; pass < 2; ++pass) {
            for (int q = 0; q < 5; ++q) {
                int i = pi_[q], j = pj_[q];
                double cur = Rsym[(size_t)i * NS + j];
                double bestv = cur, bl = L0;
                const double mult[] = {0.3, 0.55, 1.8, 3.3};
                for (int mm = 0; mm < 4; ++mm) {
                    double v = cur * mult[mm];
                    if (v < 0.02) v = 0.02; if (v > 60) v = 60;
                    Rsym[(size_t)i * NS + j] = Rsym[(size_t)j * NS + i] = v;
                    set_model(); prep_tip_a(); compute_up_all();
                    double l = tree_logl();
                    if (l > bl) { bl = l; bestv = v; }
                }
                Rsym[(size_t)i * NS + j] = Rsym[(size_t)j * NS + i] = bestv;
                L0 = bl;
                set_model(); prep_tip_a();
            }
            if (elapsed() > deadline * 0.3) break;
        }
        compute_up_all(); L0 = tree_logl();
        if (verbose) {
            fprintf(stderr, "[quercus] GTR rates");
            for (int q = 0; q < 5; ++q) fprintf(stderr, " %.3f", Rsym[(size_t)pi_[q] * NS + pj_[q]]);
            fprintf(stderr, "  logL %.3f  %.1fs\n", L0, elapsed());
        }
    }

    // ---------------- NNI hill climbing to convergence
    L0 = optimize_rounds(300, L0, deadline * 0.95, "nni");
    write_newick(outpath);
    if (verbose) fprintf(stderr, "[quercus] NNI converged logL %.3f  %.1fs\n", L0, elapsed());

    // ---------------- SPR rounds interleaved with NNI
    {
        int maxrad = (ntax >= 3000) ? 3 : 5;
        if (const char* e = getenv("QUERCUS_RAD")) maxrad = atoi(e);
        for (int it = 0; it < 40; ++it) {
            if (elapsed() > deadline * 0.82) break;
            double b = L0;
            L0 = spr_round(L0, maxrad, deadline * 0.86);
            L0 = optimize_rounds(100, L0, deadline * 0.90, "nni");
            write_newick(outpath);
            if (verbose) fprintf(stderr, "[quercus] spr+nni pass %d: logL %.3f  %.1fs\n", it, L0, elapsed());
            if (L0 - b < 0.05) break;
        }
    }

    // ---------------- stochastic perturbation + re-optimisation (keep best)
    {
        Snap best; snap_save(best); double bestL = L0;
        int pert = (int)std::min(200.0, std::max(2.0, ntax / 50.0));
        long iter = 0, acc = 0, fails = 0;
        double extra_cap = std::min(deadline * 0.90, elapsed() * 1.4 + 60.0);
        while (elapsed() < extra_cap && fails < 6) {
            ++iter;
            random_nni(pert);
            build_order(); compute_up_all();
            double cur = tree_logl();
            cur = optimize_rounds(60, cur, deadline * 0.95, "pert");
            if (cur > bestL + 1e-6) {
                bestL = cur; snap_save(best); ++acc;
                write_newick(outpath);
                if (verbose) fprintf(stderr, "[quercus] pert %ld ACCEPT logL %.3f  %.1fs\n", iter, bestL, elapsed());
                fails = 0;
            } else {
                ++fails;
                snap_load(best); build_order();
                if (verbose && (iter % 10 == 0)) fprintf(stderr, "[quercus] pert %ld (acc %ld) best %.3f  %.1fs\n", iter, acc, bestL, elapsed());
            }
        }
        snap_load(best); build_order(); compute_up_all();
        L0 = bestL;
        if (verbose) fprintf(stderr, "[quercus] perturbation: %ld iters, %ld accepted\n", iter, acc);
    }

    write_newick(outpath);
    if (verbose) fprintf(stderr, "[quercus] done logL %.3f  %.1fs\n", L0, elapsed());
    return 0;
}
