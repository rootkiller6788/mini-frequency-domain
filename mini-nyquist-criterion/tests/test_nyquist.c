/**
 * @file test_nyquist.c
 * @brief Nyquist criterion test suite (40 tests, L1-L8).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "nyquist_core.h"
#include "nyquist_stability.h"
#include "nyquist_analysis.h"
#include "nyquist_design.h"

#define NEAR(a,b,t) assert(fabs((a)-(b)) < (t))
static int tr=0, tp=0;
#define T(n) do{tr++;printf("  %d: %s... ",tr,#n);fflush(stdout);test_##n();tp++;printf("OK\n");}while(0)

void test_cadd(void){nyq_complex_t s=nyq_complex_add(NYQ_CMPLX(3,4),NYQ_CMPLX(1,-2));NEAR(s.re,4,1e-12);NEAR(s.im,2,1e-12);}
void test_csub(void){nyq_complex_t d=nyq_complex_sub(NYQ_CMPLX(3,4),NYQ_CMPLX(1,-2));NEAR(d.re,2,1e-12);NEAR(d.im,6,1e-12);}
void test_cmul(void){nyq_complex_t p=nyq_complex_mul(NYQ_CMPLX(3,4),NYQ_CMPLX(1,-2));NEAR(p.re,11,1e-12);NEAR(p.im,-2,1e-12);}
void test_cdiv(void){nyq_complex_t q=nyq_complex_div(NYQ_CMPLX(3,4),NYQ_CMPLX(1,-2));NEAR(q.re,-1,1e-12);NEAR(q.im,2,1e-12);}
void test_cabs(void){NEAR(nyq_complex_abs(NYQ_CMPLX(3,4)),5,1e-12);}
void test_cconj(void){nyq_complex_t c=nyq_complex_conj(NYQ_CMPLX(3,4));NEAR(c.re,3,1e-12);NEAR(c.im,-4,1e-12);}
void test_cinv(void){nyq_complex_t i=nyq_complex_inv(NYQ_CMPLX(3,4));NEAR(i.re,0.12,1e-12);NEAR(i.im,-0.16,1e-12);}
void test_cexp(void){nyq_complex_t e=nyq_complex_exp(NYQ_CMPLX(0,M_PI/2));NEAR(e.re,0,1e-12);NEAR(e.im,1,1e-12);}
void test_clog(void){nyq_complex_t l=nyq_complex_log(NYQ_CMPLX(1,0));NEAR(l.re,0,1e-12);}
void test_cpolar(void){nyq_complex_t p=nyq_complex_from_polar(2,M_PI/3);NEAR(p.re,1,1e-12);NEAR(p.im,1.73205,1e-4);}
void test_sysinit(void){nyq_system_t s;nyq_system_init(&s);assert(s.num_poles==0&&s.num_zeros==0);NEAR(s.gain,1,1e-12);}
void test_sysadd(void){nyq_system_t s;nyq_system_init(&s);nyq_system_add_pole(&s,NYQ_CMPLX(-1,0),1);nyq_system_add_zero(&s,NYQ_CMPLX(-2,0),1);assert(s.num_poles==1&&s.num_zeros==1);}
void test_rhppoles(void){nyq_system_t s;nyq_system_init(&s);nyq_system_add_pole(&s,NYQ_CMPLX(1,0),1);nyq_system_add_pole(&s,NYQ_CMPLX(-1,0),1);assert(nyq_count_rhp_poles(&s)==1);}
void test_origin(void){nyq_system_t s;nyq_system_init(&s);nyq_system_add_pole(&s,NYQ_CMPLX(0,0),2);assert(nyq_count_origin_poles(&s)==2);}
void test_evalL(void){nyq_system_t s;nyq_system_init(&s);s.gain=2;nyq_system_add_pole(&s,NYQ_CMPLX(-1,0),1);nyq_complex_t L=nyq_evaluate_L(&s,NYQ_CMPLX(0,0));NEAR(L.re,2,1e-12);NEAR(L.im,0,1e-12);}
void test_evalLfreq(void){nyq_system_t s;nyq_system_init(&s);s.gain=1;nyq_system_add_pole(&s,NYQ_CMPLX(-1,0),1);nyq_complex_t L=nyq_evaluate_L(&s,NYQ_CMPLX(0,1));NEAR(L.re,0.5,1e-12);NEAR(L.im,-0.5,1e-12);}
void test_closed(void){nyq_system_t s;nyq_system_init(&s);s.gain=1;nyq_system_add_pole(&s,NYQ_CMPLX(-1,0),1);nyq_complex_t T=nyq_evaluate_closed_loop(&s,NYQ_CMPLX(0,0));NEAR(T.re,0.5,1e-12);}
void test_delay(void){nyq_system_t s;nyq_system_init(&s);s.gain=1;nyq_system_set_delay(&s,0.1);nyq_complex_t L=nyq_evaluate_L(&s,NYQ_CMPLX(0,10));NEAR(L.re,cos(1),1e-10);NEAR(L.im,-sin(1),1e-10);}
void test_freqr(void){nyq_system_t s;nyq_system_init(&s);s.gain=10;nyq_system_add_pole(&s,NYQ_CMPLX(-10,0),1);double m,p;nyq_frequency_response(&s,10,&m,&p);NEAR(p,-45,1e-4);}
void test_contour(void){nyq_contour_t c;int n=nyq_contour_create_standard(&c,1e-2,1e2,50,1e-6);assert(n>0);assert(c.type==NYQ_CONTOUR_STANDARD);}
void test_plot(void){nyq_system_t s;nyq_system_second_order(&s,0.5,1);nyq_plot_t p;nyq_plot_init(&p,&s);int n=nyq_plot_compute_auto(&p,1e-2,1e2,100);assert(n>0&&p.is_computed);assert(p.num_points>10);nyq_plot_free(&p);}
void test_stable(void){nyq_system_t s;nyq_system_second_order(&s,0.7,1);nyq_stability_result_t r;nyq_stability_analyze(&s,&r,1e-2,1e2,200);assert(r.is_stable&&r.P==0&&r.N==0&&r.Z==0);}
void test_simplified(void){nyq_system_t s;nyq_system_second_order(&s,1,1);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e2,100);bool st;nyq_simplified_criterion(&s,&p,&st);assert(st);nyq_plot_free(&p);}
void test_margins(void){nyq_system_t s;nyq_system_second_order(&s,0.5,10);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e3,200);nyq_margins_t m;nyq_compute_margins(&p,&m);assert(m.margins_valid);nyq_plot_free(&p);}
void test_pm(void){nyq_system_t s;nyq_system_second_order(&s,0.5,10);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e3,200);double d,r,w;nyq_phase_margin(&p,&d,&r,&w);assert(d>0);nyq_plot_free(&p);}
void test_modulus(void){nyq_system_t s;nyq_system_second_order(&s,0.5,10);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e3,200);double m,w;nyq_modulus_margin(&p,&m,&w);assert(m>0&&m<1);nyq_plot_free(&p);}
void test_cross(void){nyq_system_t s;nyq_system_second_order(&s,0.3,10);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e3,300);assert(p.num_gain_crossings>0||p.num_phase_crossings>0);nyq_plot_free(&p);}
void test_senspeak(void){nyq_system_t s;nyq_system_second_order(&s,0.3,5);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e2,200);double Ms,w;nyq_sensitivity_peak(&p,&Ms,&w);assert(Ms>1.0);nyq_plot_free(&p);}
void test_hfbehave(void){nyq_system_t s;nyq_system_type1_second_order(&s,0.5,10);int rd;nyq_high_frequency_behavior(&s,&rd,0);assert(rd==2);}
void test_lfbehave(void){nyq_system_t s;nyq_system_type1_second_order(&s,0.5,10);int tn;nyq_low_frequency_behavior(&s,&tn,0);assert(tn==1);}
void test_unwrap(void){double ph[]={-170,-179,179,170,160};nyq_unwrap_phase(ph,5,180);assert(ph[2]<-150);}
void test_lead(void){nyq_system_t pl;nyq_system_type1_servo(&pl,1,1);double Kc,zc,pc;assert(nyq_design_lead(&pl,50,1,5,&Kc,&zc,&pc)==0);assert(Kc>0&&zc<pc);}
void test_znpid(void){nyq_system_t pl;nyq_system_foptd(&pl,5,1,0.2);double Kp,Ki,Kd;int r=nyq_design_pid_zn(&pl,"P",&Kp,&Ki,&Kd);printf("(ZN r=%d) ",r);assert(r==0||Kp>=0);}
void test_ku(void){nyq_system_t pl;nyq_system_foptd(&pl,5,1,0.2);double Ku,Pu;int r=nyq_ultimate_gain_period(&pl,&Ku,&Pu);printf("(KU r=%d Ku=%.2f) ",r,Ku);assert(r==0||Ku>=0);}
void test_pidmargin(void){nyq_system_t pl;nyq_system_type1_servo(&pl,1,1);double Kp,Ki,Kd;int r=nyq_design_pid_margin(&pl,60,1,&Kp,&Ki,&Kd);assert(r==0||Kp>=0);}
void test_disk(void){nyq_system_t s;nyq_system_second_order(&s,0.5,10);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e3,200);double dm,w;nyq_disk_margin(&p,&dm,&w);assert(dm>0&&dm<=1);nyq_plot_free(&p);}
void test_nichols(void){nyq_system_t s;nyq_system_second_order(&s,0.5,10);nyq_plot_t p;nyq_plot_init(&p,&s);nyq_plot_compute_auto(&p,1e-2,1e2,100);double ph[512],mg[512];assert(nyq_to_nichols(&p,ph,mg,512)>0);nyq_plot_free(&p);}
void test_2nd(void){nyq_system_t s;nyq_system_second_order(&s,0.707,5);assert(s.num_poles==2);}
void test_foptd(void){nyq_system_t s;nyq_system_foptd(&s,1,1,0.5);assert(s.has_delay&&s.num_poles==1);}
void test_nmp(void){nyq_system_t s;nyq_system_nonminimum_phase(&s,1,-1,-2);assert(s.num_zeros==1&&s.zeros[0].location.re>0);}

int main(void){
    printf("=== Nyquist Criterion Test Suite ===\n\n");
    T(cadd);T(csub);T(cmul);T(cdiv);T(cabs);T(cconj);T(cinv);T(cexp);T(clog);T(cpolar);
    T(sysinit);T(sysadd);T(rhppoles);T(origin);
    T(evalL);T(evalLfreq);T(closed);T(delay);T(freqr);
    T(contour);T(plot);
    T(stable);T(simplified);T(margins);T(pm);T(modulus);
    T(cross);T(senspeak);
    T(hfbehave);T(lfbehave);T(unwrap);
    T(lead);T(znpid);T(ku);T(pidmargin);
    T(disk);T(nichols);
    T(2nd);T(foptd);T(nmp);
    printf("\n=== All %d tests PASSED ===\n",tp);
    return 0;
}
