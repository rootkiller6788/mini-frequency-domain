# mini-nyquist-criterion

Nyquist Stability Criterion ¡ª the most general stability criterion in classical control theory.

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Complete (3 applications: DC motor, flexible structure, dead-time process)
- **L8**: Partial (4/5: MIMO Nyquist, describing function, sampled-data, disk margin, Nichols)
- **L9**: Partial (2 topics: fractional-order Nyquist, limit cycle detection)

### Line Count
-  + : **3703 lines** (exceeds 3000 minimum)
- All files compiled with 
- 40 tests, 3 examples

## Nine-Layer Knowledge Coverage

| Level | Name | Status | Key Topics |
|-------|------|--------|------------|
| **L1** | Definitions | Complete | Nyquist contour, plot, critical point, encirclement N, phase/gain crossover, GM/PM, modulus margin, delay margin |
| **L2** | Core Concepts | Complete | Conformal mapping, N=Z-P, simplified Nyquist, relative stability, Nyquist vs Bode |
| **L3** | Math Structures | Complete | Complex frequency response, Cauchy argument principle, winding number, S(s)/T(s), bandwidth, resonance |
| **L4** | Fundamental Laws | Complete | Nyquist stability criterion, Cauchy argument principle, GM/PM theorems, modulus margin = 1/Ms |
| **L5** | Computational Methods | Complete | Ray-casting encirclement counting, angle summation, crossover detection, Bode-Nyquist conversion |
| **L6** | Canonical Systems | Complete | 2nd-order, Type-1 servo, 3rd-order, NMP, FOPTD, conditionally stable |
| **L7** | Applications | Complete | DC motor control, flexible structure, dead-time process, lead/lag/PID design, ZN tuning |
| **L8** | Advanced Topics | Partial | MIMO generalized Nyquist (2x2), describing function, sampled-data Nyquist, disk margin, Nichols |
| **L9** | Research Frontiers | Partial | Fractional-order Nyquist, limit cycle detection |

## Core Definitions (L1)

1. **Nyquist contour**: Closed contour in s-plane enclosing RHP
2. **Nyquist plot**: Mapping of contour through L(s) = G(s)H(s)
3. **Critical point**: -1 + j0 for negative feedback
4. **N = Z - P**: Net CW encirclements = closed-loop RHP poles - open-loop RHP poles
5. **Gain margin**: GM = 1/|L(jw_pc)| at phase crossover
6. **Phase margin**: PM = 180 + arg(L(jw_gc)) at gain crossover
7. **Modulus margin**: min_w |1 + L(jw)| = 1/Ms

## Core Theorems (L4)

1. **Nyquist Stability Criterion**: Closed-loop stable iff Z = 0, i.e., N = -P
2. **Cauchy Argument Principle**: Encirclements of origin by F(s) = Z - P for F
3. **Simplified Nyquist**: For P=0, stable iff Nyquist plot does not encircle -1
4. **Equivalent Criterion**: N(L(s), -1) = N(1+L(s), 0)

## Core Algorithms (L5)

1. **Ray-Casting Encirclement Count**: Cast ray from -1 to +inf, count signed crossings
2. **Angle-Summation Winding Number**: Accumulate signed angle along Nyquist plot
3. **Crossover Detection**: Interpolate zero-crossings of Im[L] (phase) and |L|-1 (gain)
4. **GM/PM Extraction**: From real-axis crossings and unit-circle intersections
5. **Bode-to-Nyquist**: L(jw) = 10^(dB/20) * exp(j*deg*pi/180)

## Nine-School Curriculum Mapping

| School | Course | Nyquist Topics |
|--------|--------|---------------|
| **MIT** | 6.302 Feedback Systems | Nyquist criterion, stability margins, robustness |
| **Stanford** | ENGR105 Feedback Control | Frequency-domain design, Nyquist analysis |
| **Berkeley** | ME132 Dynamic Systems | Nyquist stability, gain/phase margins |
| **Caltech** | CDS 110 Intro Control | Nyquist criterion, encirclement counting |
| **ETH** | 151-0591 Control I | Nyquist plot, stability analysis |
| **Cambridge** | 3F2 Systems & Control | Nyquist criterion, positive feedback |
| **Georgia Tech** | ECE 6550 Nonlinear | Describing functions on Nyquist plot |
| **Purdue** | ECE 602 Lumped Systems | MIMO Nyquist, generalized criterion |
| **Tsinghua** | Automatic Control Theory | Complete Nyquist criterion theory |

## File Structure



## Build and Test

gcc -std=c11 -Wall -Wextra -pedantic -O2 -g -D_USE_MATH_DEFINES -Iinclude -c src/nyquist_advanced.c -o build/nyquist_advanced.o
gcc -std=c11 -Wall -Wextra -pedantic -O2 -g -D_USE_MATH_DEFINES -Iinclude -c src/nyquist_analysis.c -o build/nyquist_analysis.o
gcc -std=c11 -Wall -Wextra -pedantic -O2 -g -D_USE_MATH_DEFINES -Iinclude -c src/nyquist_analysis.c -o build/nyquist_analysis.o
gcc -std=c11 -Wall -Wextra -pedantic -O2 -g -D_USE_MATH_DEFINES -Iinclude -c src/nyquist_analysis.c -o build/nyquist_analysis.o
rm -rf build

## References

- Nyquist, H. (1932). "Regeneration Theory." Bell System Tech. J., 11(1).
- Bode, H.W. (1945). "Network Analysis and Feedback Amplifier Design."
- Ogata, K. (2010). "Modern Control Engineering", 5th ed., Ch. 8.
- Astrom, K.J. & Murray, R.M. (2021). "Feedback Systems", 2nd ed., Ch. 10.
- Skogestad, S. & Postlethwaite, I. (2005). "Multivariable Feedback Control."
- MacFarlane, A.G.J. & Postlethwaite, I. (1977). "Generalized Nyquist criterion."
