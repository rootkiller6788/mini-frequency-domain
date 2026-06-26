# Course Alignment — mini-robustness-freq

## Nine-School Curriculum Mapping

### MIT
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 6.302 Feedback Systems | Gain/phase margins, sensitivity | `compute_gain_phase_margin()`, `SensitivitySet` |
| 6.241 Dynamic Systems & Control | Nyquist, robust stability | `check_nyquist_encirclements()` |
| 6.245 Multivariable Control | μ-analysis, H∞ | `compute_mu()`, `compute_hinf_norm_siso()` |

### Stanford
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| ENGR105 Feedback Control | Classical robustness margins | `RobustnessReport`, all margin computations |
| ENGR210B Robust Control | Structured uncertainty, μ | `StructuredUncertainty`, `compute_mu_lower_bound()` |
| ENGR209A Nonlinear Control | Small-gain theorem | `verify_small_gain()` |

### Berkeley
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| ME132 Dynamic Systems | Frequency domain stability | All margin functions |
| ME232 Advanced Control | MIMO robustness | `compute_sv_frequency_response()` |
| EE221A Linear Systems | Singular values, norms | `SingularValueData`, H∞ condition number |

### Caltech
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| CDS 110 Intro to Control | Margins, Nyquist | Core margin computations |
| CDS 212 Robust Control | μ-synthesis foundations | μ bounds, structured uncertainty |
| CDS 240 Optimal Control | H∞ optimization | H∞ norm, mixed sensitivity |

### ETH Zürich
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 151-0591 Control I | Stability margins | `compute_gain_phase_margin()` |
| 151-0563 Robust Control | μ-analysis, H∞ loop shaping | `compute_mu()`, `evaluate_loop_shape()` |
| 151-0567 MPC | Robust constraint handling | Noted in L9 |

### Cambridge
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 3F2 Systems & Control | Classical margins | `RobustnessReport` |
| 4F2 Robust & Multivariable | H∞ loop shaping, ν-gap | `evaluate_loop_shape()`, `compute_nu_gap_metric()` |
| 4F3 Nonlinear & Predictive | Small-gain, passivity | `verify_small_gain()` |

### Georgia Tech
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| ECE 6550 Nonlinear Systems | Small-gain theorem | `SmallGainTest` |
| AE 6530 Optimal Control | H∞ control | `evaluate_mixed_sensitivity()` |
| ME 6401 Linear Systems | Singular value analysis | `SingularValueData` |

### Purdue
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| ME 575 Industrial Control | Robustness for process control | Weight design, margin computation |
| ME 675 Multivariable Control | MIMO robustness | Structured uncertainty |

### 清华 (Tsinghua)
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 自动控制原理 | 稳定裕度分析 | `compute_gain_phase_margin()`, `compute_vector_margin()` |
| 现代控制理论 | 鲁棒稳定性 | Structured uncertainty, μ-analysis |
| 鲁棒控制 | H∞控制 | Mixed sensitivity, H∞ norm |

## Coverage Statistics

- **9/9 schools** represented with at least one course mapping
- **22 courses** mapped across all schools
- Core topics covered: Classical margins (all), H∞ (6 schools), μ-analysis (5 schools), Small-gain (5 schools)
