/**
 * loop_transfer.c — Loop Transfer Function Implementation
 *
 * Implements rational transfer functions, polynomial operations,
 * frequency response computation, and lead/lag compensator design
 * for loop shaping.
 *
 * Theorem Foundation (L4):
 *   - Lead compensator: phi_max at omega_m = 1/(T*sqrt(alpha)),
 *     sin(phi_max) = (1-alpha)/(1+alpha). Bode (1945), Ch.13.
 *   - Lag compensator: low-freq gain boost = beta, minimal phase at high omega.
 *   - Bode gain-phase relation: for minimum-phase systems,
 *     phase(w) ≈ (pi/2) * d(log|G|)/d(log w) at w.
 *
 * Reference:
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.5-6
 *   - Ogata (2010), Ch.6-7
 *   - Astrom & Murray (2008), Ch.9
 */

#include "loop_transfer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================== */
/* L3: Polynomial Operations                                           */
/* ================================================================== */

Polynomial *poly_create(int degree)
{
    if (degree < 0) return NULL;
    Polynomial *p = (Polynomial *)malloc(sizeof(Polynomial));
    if (p == NULL) return NULL;
    int n = degree + 1;
    p->coeffs = (double *)calloc((size_t)n, sizeof(double));
    if (p->coeffs == NULL) { free(p); return NULL; }
    p->degree = degree;
    p->capacity = n;
    return p;
}

Polynomial *poly_create_from_array(const double *coeffs, int degree)
{
    if (coeffs == NULL || degree < 0) return NULL;
    Polynomial *p = poly_create(degree);
    if (p == NULL) return NULL;
    for (int i = 0; i <= degree; i++)
        p->coeffs[i] = coeffs[i];
    return p;
}

void poly_free(Polynomial *p)
{
    if (p == NULL) return;
    free(p->coeffs);
    free(p);
}

void poly_set_coeff(Polynomial *p, int index, double value)
{
    if (p == NULL || index < 0 || index >= p->capacity) return;
    p->coeffs[index] = value;
}

double poly_get_coeff(const Polynomial *p, int index)
{
    if (p == NULL || index < 0 || index >= p->capacity) return 0.0;
    return p->coeffs[index];
}

double poly_eval(const Polynomial *p, double x)
{
    if (p == NULL) return 0.0;
    double result = 0.0;
    for (int i = p->degree; i >= 0; i--)
        result = result * x + p->coeffs[i];
    return result;
}

double poly_eval_derivative(const Polynomial *p, double x)
{
    if (p == NULL || p->degree < 1) return 0.0;
    double result = 0.0;
    for (int i = p->degree; i >= 1; i--)
        result = result * x + i * p->coeffs[i];
    return result;
}

Polynomial *poly_add(const Polynomial *a, const Polynomial *b)
{
    if (a == NULL || b == NULL) return NULL;
    int max_deg = (a->degree > b->degree) ? a->degree : b->degree;
    Polynomial *r = poly_create(max_deg);
    if (r == NULL) return NULL;
    for (int i = 0; i <= max_deg; i++) {
        double va = (i <= a->degree) ? a->coeffs[i] : 0.0;
        double vb = (i <= b->degree) ? b->coeffs[i] : 0.0;
        r->coeffs[i] = va + vb;
    }
    r->degree = poly_effective_degree(r);
    return r;
}

Polynomial *poly_multiply(const Polynomial *a, const Polynomial *b)
{
    if (a == NULL || b == NULL) return NULL;
    int deg = a->degree + b->degree;
    Polynomial *r = poly_create(deg);
    if (r == NULL) return NULL;
    for (int i = 0; i <= a->degree; i++) {
        if (fabs(a->coeffs[i]) < 1e-15) continue;
        for (int j = 0; j <= b->degree; j++)
            r->coeffs[i + j] += a->coeffs[i] * b->coeffs[j];
    }
    r->degree = poly_effective_degree(r);
    return r;
}

Polynomial *poly_scale(const Polynomial *p, double factor)
{
    if (p == NULL) return NULL;
    Polynomial *r = poly_create(p->degree);
    if (r == NULL) return NULL;
    for (int i = 0; i <= p->degree; i++)
        r->coeffs[i] = p->coeffs[i] * factor;
    return r;
}

int poly_effective_degree(const Polynomial *p)
{
    if (p == NULL) return -1;
    for (int i = p->degree; i >= 0; i--)
        if (fabs(p->coeffs[i]) > 1e-15) return i;
    return 0;
}

void poly_print(const Polynomial *p, const char *varname)
{
    if (p == NULL) { printf("NULL polynomial\n"); return; }
    const char *var = (varname != NULL) ? varname : "s";
    printf("poly[deg=%d]:", p->degree);
    for (int i = p->degree; i >= 0; i--) {
        printf(" %+.4g", p->coeffs[i]);
        if (i > 0) printf("*%s", var);
        if (i > 1) printf("^%d", i);
    }
    printf("\n");
}

/**
 * poly_find_real_roots — Find real roots via Newton-Raphson with deflation.
 *
 * Searches from multiple initial guesses, uses Newton iteration,
 * then deflates the polynomial by each found root via synthetic division.
 * This is numerically adequate for low-degree polynomials (≤10).
 *
 * @return Number of real roots found.
 */
int poly_find_real_roots(const Polynomial *p, double *roots, int max_roots)
{
    if (p == NULL || roots == NULL || max_roots <= 0) return 0;
    int deg = poly_effective_degree(p);
    if (deg <= 0) return 0;

    double *c = (double *)malloc((size_t)(deg + 1) * sizeof(double));
    if (c == NULL) return 0;
    memcpy(c, p->coeffs, (size_t)(deg + 1) * sizeof(double));

    int n_found = 0, cur_deg = deg;

    while (cur_deg >= 1 && n_found < max_roots) {
        int found = 0;
        for (int gi = 0; gi < 25 && !found; gi++) {
            double x = -6.0 + 0.5 * (double)gi;

            if (cur_deg == 1) {
                if (fabs(c[1]) > 1e-15) {
                    x = -c[0] / c[1];
                    int dup = 0;
                    for (int k = 0; k < n_found; k++)
                        if (fabs(x - roots[k]) < 1e-6) { dup = 1; break; }
                    if (!dup) { roots[n_found++] = x; }
                    found = 1; cur_deg = 0;
                }
                break;
            }

            for (int iter = 0; iter < 50; iter++) {
                double f = 0.0, df = 0.0;
                for (int j = cur_deg; j >= 0; j--) {
                    f = f * x + c[j];
                    if (j >= 1) df = df * x + j * c[j];
                }
                if (fabs(df) < 1e-15) break;
                double dx = -f / df;
                x += dx;
                if (fabs(dx) < 1e-10) {
                    double fv = 0.0;
                    for (int j = cur_deg; j >= 0; j--)
                        fv = fv * x + c[j];
                    if (fabs(fv) < 1e-8) {
                        int dup = 0;
                        for (int k = 0; k < n_found; k++)
                            if (fabs(x - roots[k]) < 1e-6) { dup = 1; break; }
                        if (!dup) {
                            roots[n_found++] = x;
                            found = 1;
                            if (cur_deg >= 2) {
                                double *nc = (double *)calloc((size_t)cur_deg, sizeof(double));
                                if (nc != NULL) {
                                    nc[cur_deg - 1] = c[cur_deg];
                                    for (int j = cur_deg - 2; j >= 0; j--)
                                        nc[j] = c[j + 1] + x * nc[j + 1];
                                    memcpy(c, nc, (size_t)cur_deg * sizeof(double));
                                    free(nc);
                                }
                            }
                            cur_deg--;
                        }
                    }
                    break;
                }
            }
        }
        if (!found) break;
    }

    free(c);
    return n_found;
}
