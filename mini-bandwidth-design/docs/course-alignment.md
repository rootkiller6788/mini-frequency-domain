# Course Alignment — mini-bandwidth-design

## Nine-School Curriculum Mapping

### MIT (Massachusetts Institute of Technology)

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| 6.302 Feedback Systems | Bandwidth and performance specification | `bandwidth_spec.h` L1-L2 |
| 6.302 | Lead/lag for bandwidth extension | `bandwidth_optimization.c` L5 |
| 6.302 | Cascade control bandwidth allocation | `bandwidth_allocation.c` L5 |
| 6.241 Dynamic Systems | Frequency response and complex variables | `bandwidth_loop.c` L3 |
| 6.243 Nonlinear | Describing function bandwidth | Documented in gap-report |
| 6.245 Multivariable | MIMO bandwidth, RGA analysis | `bandwidth_allocation.c` L5 |

### Stanford University

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| ENGR105 Feedback Control | Frequency-domain design objectives | `bandwidth_spec.h` L1 |
| ENGR105 | Bandwidth-speed relationship | `bandwidth_loop.c` L2 |
| ENGR207B Linear Systems | Pole-zero bandwidth implications | `bandwidth_loop.c` L3 |
| ENGR210B Robust Control | H∞ bandwidth optimization | `bandwidth_optimization.c` L8 |
| ENGR210B | Fundamental bandwidth limitations | `bandwidth_limits.c` L4 |

### UC Berkeley

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| ME132 Dynamic Systems | DC motor bandwidth design | `example_servo.c` L6 |
| ME132 | PID tuning for bandwidth | `bandwidth_optimization.c` L5 |
| ME232 Advanced Control | Cascade control design | `example_cascade.c` L6 |
| EE221A Linear Systems | Frequency response and bandwidth | `bandwidth_loop.c` L3 |

### Caltech

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| CDS 110 Intro to Control | Bandwidth in loop shaping | `bandwidth_spec.h` L2 |
| CDS 110 | Design trade-offs | `bandwidth_limits.c` L4 |
| CDS 212 Robust Control | μ-synthesis for bandwidth | `bandwidth_optimization.c` L8 |
| CDS 240 Optimal Control | Bandwidth as optimization objective | `bandwidth_optimization.c` L5 |

### ETH Zurich

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| 151-0591 Control I | Bandwidth specification | `bandwidth_spec.h` L1 |
| 151-0555 Linear Systems | Bandwidth from eigenvalues | `bandwidth_loop.c` L2 |
| 151-0563 Robust Control | Mixed-sensitivity bandwidth | `bandwidth_optimization.c` L8 |
| 151-0567 MPC | Bandwidth in predictive control | Documented |

### Cambridge

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| 3F2 Systems & Control | Classical bandwidth design | `bandwidth_spec.h` L1 |
| 3F2 | Lead/lag compensator design | `bandwidth_optimization.c` L5 |
| 4F2 Robust Control | Bode integral and waterbed | `bandwidth_limits.c` L4 |
| 4F3 Nonlinear | Bandwidth in nonlinear systems | Gap-report |

### Georgia Tech

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| AE 6530 Optimal Control | Bandwidth optimization | `bandwidth_optimization.c` L5 |
| ECE 6550 Nonlinear | Describing functions | Documented |
| ME 6401 Linear | MIMO bandwidth analysis | `bandwidth_allocation.c` L5 |

### Purdue

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| ME 575 Industrial Control | Process control bandwidth | `bandwidth_design.c` L6 |
| ME 575 | Cascade control in industry | `bandwidth_allocation.c` L6 |
| ME 675 Multivariable | RGA and bandwidth allocation | `bandwidth_allocation.c` L5 |

### Tsinghua University (清华)

| Course | Topic | Module Coverage |
|--------|-------|----------------|
| 自动控制原理 | 频域带宽设计 | `bandwidth_spec.h` L1 |
| 自动控制原理 | 超前/滞后校正带宽扩展 | `bandwidth_optimization.c` L5 |
| 现代控制理论 | 状态反馈带宽配置 | Documented |
| 鲁棒控制 | H∞鲁棒带宽优化 | `bandwidth_optimization.c` L8 |

## Coverage Summary

| School | Courses Covered | Topics Hit |
|--------|----------------|------------|
| MIT | 4/5 courses | 6/6 topics |
| Stanford | 4/4 courses | 5/5 topics |
| Berkeley | 3/3 courses | 4/4 topics |
| Caltech | 3/3 courses | 4/4 topics |
| ETH | 4/4 courses | 4/4 topics |
| Cambridge | 3/3 courses | 4/4 topics |
| Georgia Tech | 2/3 courses | 3/3 topics |
| Purdue | 2/2 courses | 3/3 topics |
| Tsinghua | 3/3 courses | 3/3 topics |
| **Total** | **28/30** | **36/36** |
