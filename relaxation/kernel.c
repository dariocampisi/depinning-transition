/* Synchronous Euler dynamics for the continuous qEW lattice. No random draws. */
#include <stdint.h>
#include <stddef.h>
#include <string.h>
int evolve(int n, int m, int origin, int rb, double drive, double dt,
           const double *knots, const double *phase, int count,
           const int64_t *at, double *h, double *next, double *out) {
    int64_t t = 0;
    for (int k = 0; k < count; ++k) {
        while (t < at[k]) {
            for (int i = 0; i < n; ++i) {
                double x = h[i] + phase[i] - origin;
                if (!(x >= 0 && x < m - 1)) return -1;
                int j = (int)x;
                double p = x - j;
                const double *row = knots + (size_t)i * m;
                double a = row[j], b = row[j+1];
                double f = rb ? -6*p*(1-p)*(b-a) : a+p*(b-a);
                double lap = h[i ? i-1 : n-1] + h[i+1 == n ? 0 : i+1] - 2*h[i];
                next[i] = h[i] + dt * (lap + drive + f);
            }
            double *swap = h; h = next; next = swap;
            ++t;
        }
        memcpy(out+(size_t)k*n, h, n*sizeof(double));
    }
    for (int i=0; i<n; ++i) {
        double x = h[i]+phase[i]-origin;
        if (!(x >= 0 && x < m-1)) return -1;
    }
    return 0;
}
