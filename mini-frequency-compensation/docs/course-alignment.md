# Course Alignment — mini-frequency-compensation

## MIT 6.302 — Feedback Systems
- **Ch.6**: Frequency response methods → `compensator_bode.c`
- **Ch.7**: Lead compensation → `lead_design.c`
- **Ch.8**: Lag compensation → `lag_design.c`
- **Ch.9**: Lead-lag and PID → `lead_lag_design.c`, `pid_freq_tuning.c`

## Stanford ENGR105 — Feedback Control
- **Week 5**: Bode plots and margins → `bode_data_compute()`, `compute_loop_margins()`
- **Week 6**: Lead compensator design → `lead_design_full()`
- **Week 7**: Lag and lead-lag design → `lag_design_full()`, `lead_lag_design_separate()`
- **Week 8**: PID frequency tuning → `pid_pm_design()`, `pid_zn_classic()`

## Cambridge 3F2 — Systems & Control
- **§5**: Frequency response analysis → `tf_frequency_response()`
- **§6**: Compensation techniques → all design functions
- **§7**: PID controller design → `pid_freq_tuning.c`

## ETH 151-0591 — Control I
- **Kapitel 8**: Frequenzgang → `FrequencyResponse`, `BodeData`
- **Kapitel 9**: Kompensator-Entwurf → lead/lag/lead-lag design
- **Kapitel 10**: PID-Regler → `pid_freq_design.h`

## Berkeley ME132 — Dynamic Systems
- **Ch.9**: Frequency domain design → `compensator_bode.c`
- **Ch.10**: Compensation → lead, lag, lead-lag designs

## Caltech CDS 110 — Introduction to Control
- **Lecture 12-14**: Bode and Nyquist → `compensator_bode.c`
- **Lecture 15-16**: Compensator design → `lead_design.c`, `lag_design.c`

## Georgia Tech ECE 6550 — Nonlinear Control
- _Frequency compensation is classical linear prerequisite_

## Purdue ME 575 — Industrial Control
- **Module 3**: PID tuning methods → `pid_freq_tuning.c` (ZN, PM methods)

## Tsinghua — 自动控制原理
- **第5章**: 频域分析法 → Bode analysis functions
- **第6章**: 校正设计 → lead/lag/lead-lag design
- **第8章**: PID参数整定 → `pid_zn_classic()`, `pid_pm_design()`
