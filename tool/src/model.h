// model.h -- substitution models, discrete gamma, symmetric eigen-decomposition
// Part of Quercus (treebuild).  Self-contained; no external libraries.
#pragma once
#include <cmath>
#include <cstring>
#include <vector>
#include <algorithm>

// ---------------------------------------------------------------- gamma utils
static double lgammafn(double x) {
    static const double c[6] = {76.18009172947146,   -86.50532032941677,
                                24.01409824083091,   -1.231739572450155,
                                0.1208650973866179e-2, -0.5395239384953e-5};
    double y = x, tmp = x + 5.5, ser = 1.000000000190015;
    tmp -= (x + 0.5) * std::log(tmp);
    for (int j = 0; j < 6; ++j) ser += c[j] / ++y;
    return -tmp + std::log(2.5066282746310005 * ser / x);
}
// regularised lower incomplete gamma P(a,x)
static double gammp(double a, double x) {
    if (x <= 0) return 0.0;
    if (x < a + 1.0) {  // series
        double ap = a, sum = 1.0 / a, del = sum;
        for (int n = 1; n < 500; ++n) {
            ap += 1.0; del *= x / ap; sum += del;
            if (std::fabs(del) < std::fabs(sum) * 1e-14) break;
        }
        return sum * std::exp(-x + a * std::log(x) - lgammafn(a));
    }
    // continued fraction for Q(a,x)
    const double FPMIN = 1e-300;
    double b = x + 1.0 - a, c = 1.0 / FPMIN, d = 1.0 / b, h = d;
    for (int i = 1; i < 500; ++i) {
        double an = -i * (i - a);
        b += 2.0; d = an * d + b; if (std::fabs(d) < FPMIN) d = FPMIN;
        c = b + an / c;            if (std::fabs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d; double del = d * c; h *= del;
        if (std::fabs(del - 1.0) < 1e-14) break;
    }
    double q = std::exp(-x + a * std::log(x) - lgammafn(a)) * h;
    return 1.0 - q;
}
// quantile of Gamma(shape=a, rate=1) by bisection+Newton on gammp
static double gamma_quantile(double p, double a) {
    if (p <= 0) return 0.0;
    double lo = 0.0, hi = std::max(1.0, a) * 10.0 + 10.0;
    while (gammp(a, hi) < p && hi < 1e6) hi *= 2.0;
    for (int it = 0; it < 200; ++it) {
        double mid = 0.5 * (lo + hi);
        if (gammp(a, mid) < p) lo = mid; else hi = mid;
        if (hi - lo < 1e-12 * (1.0 + hi)) break;
    }
    return 0.5 * (lo + hi);
}
// mean rates of the K equiprobable categories of a mean-1 gamma with shape a
static void discrete_gamma(double a, int K, std::vector<double>& r) {
    r.assign(K, 1.0);
    if (K <= 1) return;
    if (a < 0.02) a = 0.02;
    if (a > 100.0) { for (int i = 0; i < K; ++i) r[i] = 1.0; return; }
    std::vector<double> cut(K + 1, 0.0);
    cut[0] = 0.0; cut[K] = 1e300;
    for (int k = 1; k < K; ++k) cut[k] = gamma_quantile((double)k / K, a) / a;  // scale to mean 1
    double prev = 0.0, sum = 0.0;
    for (int k = 0; k < K; ++k) {
        double cur = (k == K - 1) ? 1.0 : gammp(a + 1.0, a * cut[k + 1]);
        r[k] = (cur - prev) * K;
        prev = cur;
        if (r[k] < 1e-8) r[k] = 1e-8;
        sum += r[k];
    }
    for (int k = 0; k < K; ++k) r[k] *= K / sum;   // enforce mean 1
}

// -------------------------------------------------- Jacobi symmetric eigen
// A (n x n, row major, symmetric) -> eigenvalues d[], eigenvectors V (columns)
static void jacobi_eigen(std::vector<double> A, int n, std::vector<double>& d,
                         std::vector<double>& V) {
    V.assign((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) V[(size_t)i * n + i] = 1.0;
    d.assign(n, 0.0);
    for (int i = 0; i < n; ++i) d[i] = A[(size_t)i * n + i];
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) off += A[(size_t)i * n + j] * A[(size_t)i * n + j];
        if (off < 1e-26) break;
        for (int p = 0; p < n - 1; ++p)
            for (int q = p + 1; q < n; ++q) {
                double apq = A[(size_t)p * n + q];
                if (std::fabs(apq) < 1e-300) continue;
                double app = A[(size_t)p * n + p], aqq = A[(size_t)q * n + q];
                double theta = (aqq - app) / (2.0 * apq);
                double t = (theta >= 0 ? 1.0 : -1.0) /
                           (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c, tau = s / (1.0 + c);
                A[(size_t)p * n + p] = app - t * apq;
                A[(size_t)q * n + q] = aqq + t * apq;
                A[(size_t)p * n + q] = A[(size_t)q * n + p] = 0.0;
                for (int k = 0; k < n; ++k) {
                    if (k == p || k == q) continue;
                    double akp = A[(size_t)k * n + p], akq = A[(size_t)k * n + q];
                    A[(size_t)k * n + p] = A[(size_t)p * n + k] = akp - s * (akq + akp * tau);
                    A[(size_t)k * n + q] = A[(size_t)q * n + k] = akq + s * (akp - akq * tau);
                }
                for (int k = 0; k < n; ++k) {
                    double vkp = V[(size_t)k * n + p], vkq = V[(size_t)k * n + q];
                    V[(size_t)k * n + p] = vkp - s * (vkq + vkp * tau);
                    V[(size_t)k * n + q] = vkq + s * (vkp - vkq * tau);
                }
            }
    }
    for (int i = 0; i < n; ++i) d[i] = A[(size_t)i * n + i];
}

// ------------------------------------------------------------------ LG model
// Le & Gascuel (2008) exchangeabilities, PAML order ARNDCQEGHILKMFPSTWYV.
static const double LG_R[190] = {
0.425093,
0.276818,0.751878,
0.395144,0.123954,5.076149,
2.489084,0.534551,0.528768,0.062556,
0.969894,2.807908,1.695752,0.523386,0.084808,
1.038545,0.363970,0.541712,5.243870,0.003499,4.128591,
2.066040,0.390192,1.437645,0.844926,0.569265,0.267959,0.348847,
0.358858,2.426601,4.509238,0.927114,0.640543,4.813505,0.423881,0.311484,
0.149830,0.126991,0.191503,0.010690,0.320627,0.072854,0.044265,0.008705,0.108882,
0.395337,0.301848,0.068427,0.015076,0.594007,0.582457,0.069673,0.044261,0.366317,4.145067,
0.536518,6.326067,2.145078,0.282959,0.013266,3.234294,1.807177,0.296636,0.697264,0.159069,0.137500,
1.124035,0.484133,0.371004,0.025548,0.893680,1.672569,0.173735,0.139538,0.442472,4.273607,6.312358,0.656604,
0.253701,0.052722,0.089525,0.017416,1.105251,0.035855,0.018811,0.089586,0.682139,1.112727,2.592692,0.023918,1.798853,
1.177651,0.332533,0.161787,0.394456,0.075382,0.624294,0.419409,0.196961,0.508851,0.078281,0.249060,0.390322,0.099849,0.094464,
4.727182,0.858151,4.008358,1.240275,2.784478,1.223828,0.611973,1.739990,0.990012,0.064105,0.182287,0.748683,0.346960,0.361819,1.338132,
2.139501,0.578987,2.000679,0.425860,1.143480,1.080136,0.604545,0.129836,0.584262,1.033739,0.302936,1.136863,2.020366,0.165001,0.571468,6.472279,
0.180717,0.593607,0.045376,0.029890,0.670128,0.236199,0.077852,0.268491,0.597054,0.111660,0.619632,0.049906,0.696175,2.457121,0.095131,0.248862,0.140825,
0.218959,0.314440,0.612025,0.135107,1.165532,0.257336,0.120037,0.054679,5.306834,0.232523,0.299648,0.131932,0.481306,7.803902,0.089613,0.400547,0.245841,3.151815,
2.547870,0.170887,0.083688,0.037967,1.959291,0.210332,0.245034,0.076701,0.119013,10.649107,1.702745,0.185202,1.898718,0.654683,0.296501,0.098369,2.188158,0.189510,0.249313};
static const double LG_PI[20] = {
0.079066,0.055941,0.041977,0.053052,0.012937,0.040767,0.071586,0.057337,0.022355,0.062157,
0.099081,0.064600,0.022951,0.042302,0.044040,0.061197,0.053287,0.012066,0.034155,0.069147};
