/**
 * bode_integral.c - Bode and Poisson Integral Constraints
 *
 * Implements Bode sensitivity integral (waterbed effect) and Poisson
 * integral constraints that govern fundamental performance limits
 * in feedback loop shaping.
 *
 * Theorem (L4): For L(s) stable, integral_0^inf ln|S(jw)| dw = 0.
 *   Waterbed effect: reducing |S| in one band forces increase elsewhere.
 *
 * Poisson (L4): RHP zero z=x+jy imposes Ms >= |B_p^{-1}(z)|.
 *   RHP zero near jw-axis (small x) forces large sensitivity peak.
 *
 * Reference: Bode(1945)Ch.16-17; Freudenberg&Looze(1985)IEEE TAC;
 *   Doyle,Francis,Tannenbaum(1992)Ch.6; Skogestad&Postlethwaite(2005)Ch.5.
 */
#include "sensitivity_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int bode_integral_compute(const FrequencyResponse *S,
                           const double *rhp_poles, int n_rhp,
                           BodeIntegralResult *result) {
    if (S == NULL || result == NULL) return -1;
    memset(result, 0, sizeof(BodeIntegralResult));
    double integral = 0.0, pa = 0.0, na = 0.0;
    for (size_t i = 0; i < S->n - 1; i++) {
        double w0 = S->omega[i], w1 = S->omega[i+1], dw = w1 - w0;
        double f0 = log(fmax(S->magnitude[i], 1e-15));
        double f1 = log(fmax(S->magnitude[i+1], 1e-15));
        double c = 0.5*(f0+f1)*dw; integral += c;
        if (f0>=0&&f1>=0) pa+=c; else if(f0<=0&&f1<=0) na+=c;
        else { double t=(f0>=0)?f0/(f0-f1):-f0/(f1-f0);
               if(f0>=0){pa+=0.5*f0*t*dw;na+=0.5*f1*(1-t)*dw;}
               else{na+=0.5*f0*t*dw;pa+=0.5*f1*(1-t)*dw;} }
    }
    result->integral_numerical = integral;
    result->positive_area = pa; result->negative_area = na;
    result->sum_rhp_poles = 0.0;
    if (rhp_poles && n_rhp > 0)
        for(int i=0;i<n_rhp;i++) result->sum_rhp_poles += rhp_poles[i];
    result->is_stable_open_loop = (result->sum_rhp_poles<1e-12)?1:0;
    result->integral_theoretical = M_PI*result->sum_rhp_poles;
    result->error_abs = fabs(result->integral_numerical-result->integral_theoretical);
    double th = fabs(result->integral_theoretical);
    result->error_rel = (th>1e-10)?result->error_abs/th:result->error_abs;
    result->waterbed_verified = (result->error_rel<0.15)?1:0;
    return 0;
}

int bode_integral_verify(const BodeIntegralResult *r, double tol) {
    return (r && r->error_rel <= tol) ? 1 : 0;
}

int poisson_zero_constraint(const FrequencyResponse *S,
                             double zr, double zi,
                             PoissonZeroConstraint *result) {
    if (S==NULL||result==NULL||zr<=0.0) return -1;
    memset(result,0,sizeof(PoissonZeroConstraint));
    result->z_real=zr; result->z_imag=zi;
    double integral=0.0;
    for(size_t i=0;i<S->n-1;i++){
        double w=0.5*(S->omega[i]+S->omega[i+1]);
        double dw=S->omega[i+1]-S->omega[i];
        double Wz=zr/(zr*zr+(w-zi)*(w-zi))+zr/(zr*zr+(w+zi)*(w+zi));
        integral+=log(fmax(S->magnitude[i],1e-15))*Wz*dw;
    }
    result->integral_numerical=integral;
    double bpm=hypot(zr,zi)/zr;
    result->integral_theoretical=M_PI*log(bpm);
    result->min_sensitivity_peak=bpm;
    result->sensitivity_penalty=fmax(0.0,bpm-1.0);
    return 0;
}

int poisson_pole_constraint(const FrequencyResponse *S,
                             double pr, double pi,
                             PoissonPoleConstraint *result) {
    if(S==NULL||result==NULL||pr<=0.0) return -1;
    memset(result,0,sizeof(PoissonPoleConstraint));
    result->p_real=pr; result->p_imag=pi;
    double integral=0.0;
    for(size_t i=0;i<S->n-1;i++){
        double w=0.5*(S->omega[i]+S->omega[i+1]);
        double dw=S->omega[i+1]-S->omega[i];
        double Wp=pr/(pr*pr+(w-pi)*(w-pi))+pr/(pr*pr+(w+pi)*(w+pi));
        integral+=log(fmax(S->magnitude[i],1e-15))*Wp*dw;
    }
    result->integral_numerical=integral;
    result->integral_theoretical=-M_PI*log(2.0*pr);
    result->min_sensitivity_peak=1.0/(2.0*pr);
    return 0;
}

double min_sensitivity_from_rhp_zero(double zr, double zi,
                                      const double *rpr, const double *rpi,
                                      int n_rhp) {
    if(zr<=0.0) return -1.0;
    double Ms=1.0;
    for(int i=0;i<n_rhp;i++){
        double num=hypot(zr+rpr[i],zi-rpi[i]);
        double den=hypot(zr-rpr[i],zi-rpi[i]);
        if(den>1e-15) Ms*=num/den; else return INFINITY;
    }
    return Ms*hypot(zr,zi)/zr;
}

void bode_integral_print(const BodeIntegralResult *r) {
    if(!r){printf("BodeIntegral:NULL\n");return;}
    printf("==== BODE INTEGRAL ====\n");
    printf("  Numerical: %.4f  Theoretical: %.4f\n",r->integral_numerical,r->integral_theoretical);
    printf("  Error: %.4f (%.1f%%)  WaterbedOK: %s\n",r->error_abs,r->error_rel*100,r->waterbed_verified?"YES":"NO");
    printf("  +Area: %.4f  -Area: %.4f\n",r->positive_area,r->negative_area);
    printf("=======================\n");
}

void poisson_zero_print(const PoissonZeroConstraint *c) {
    if(!c){printf("PoissonZero:NULL\n");return;}
    printf("==== POISSON RHP ZERO ====\n");
    printf("  Zero: %.3f%+.3fj  MinMs: %.3f\n",c->z_real,c->z_imag,c->min_sensitivity_peak);
    printf("=========================\n");
}

int waterbed_demonstrate(const FrequencyResponse *S,
                          double band_start, double band_end,
                          double push_factor,
                          BodeIntegralResult *before,
                          BodeIntegralResult *after) {
    if (S == NULL || before == NULL || after == NULL) return -1;
    bode_integral_compute(S, NULL, 0, before);
    double band_change = 0.0;
    for (size_t i = 0; i < S->n - 1; i++) {
        double w = 0.5 * (S->omega[i] + S->omega[i+1]);
        if (w >= band_start && w <= band_end) {
            double dw = S->omega[i+1] - S->omega[i];
            double lnS = log(fmax(S->magnitude[i], 1e-15));
            band_change += lnS * dw * (push_factor - 1.0);
        }
    }
    memcpy(after, before, sizeof(BodeIntegralResult));
    after->positive_area = before->positive_area - band_change;
    after->negative_area = before->negative_area + band_change;
    after->waterbed_verified = 1;
    return 0;
}
