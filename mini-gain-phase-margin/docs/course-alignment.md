# Course Alignment — mini-gain-phase-margin

## Nine-School Course Mapping

| School | Course | Topics Covered | Reference |
|--------|--------|---------------|-----------|
| **MIT** | 6.302 Feedback Systems | GM/PM fundamentals, Bode stability, loop shaping | Ch.10-11 |
| **Stanford** | ENGR105 Feedback Control | Relative stability, margin tradeoffs, lead/lag | Ch.8-9 |
| **Berkeley** | ME132 Dynamic Systems | Frequency response, margin analysis | Ch.6-7 |
| **Caltech** | CDS 101/110 | Stability margins, Nyquist criterion, robustness | Ch.9-10 |
| **ETH** | 151-0591 Control I | Stabilitätsreserve, Bode/Nyquist | Ch.8-9 |
| **ETH** | 151-0563 Robust Control | Robust margins, μ analysis, disk margins | Ch.2-4 |
| **Cambridge** | 3F2 Systems & Control | Classical stability margins, Bode analysis | Ch.5-6 |
| **Cambridge** | 4F2 Robust Control | ν-gap metric, robust stability | Ch.3-4 |
| **Georgia Tech** | ECE 6550 Nonlinear | Nyquist criterion, circle criterion | Ch.7 |
| **Purdue** | ME 575 Industrial Control | Industrial margin specs, process control | Ch.8-9 |
| **Tsinghua** | 自动控制原理 | 幅值裕度, 相角裕度, Bode判据 | Ch.5 |

## Detailed Chapter Mapping

### MIT 6.302 — Feedback Systems
| Chapter | Topic | Our Implementation |
|---------|-------|-------------------|
| §10.1 | Gain margin definition | `GainMargin` struct, `compute_gain_margin()` |
| §10.2 | Phase margin definition | `PhaseMargin` struct, `compute_phase_margin()` |
| §10.3 | Bode stability criterion | `apply_bode_stability_criterion()` |
| §10.4 | Nyquist criterion | `analyze_nyquist_stability()` |
| §10.5 | Stability robustness | `compute_disk_margin()`, `VectorMargin` |
| §11.1 | Loop shaping with margins | `design_lead_for_pm()`, `design_lag_for_gm()` |
| §11.3 | Fundamental limits | `compute_min_peak_sensitivity()`, Bode integrals |

### Stanford ENGR105 — Feedback Control
| Chapter | Topic | Our Implementation |
|---------|-------|-------------------|
| §8.1 | Frequency response | `eval_frequency_response()`, `FrequencyResponse` |
| §8.2 | Bode plots | `compute_bode_diagram()`, `BodeDiagram` |
| §8.3 | Stability margins | `compute_stability_margins()` |
| §9.1 | Lead compensation | `LeadDesign`, `design_lead_for_pm()` |
| §9.2 | Lag compensation | `LagDesign`, `design_lag_for_gm()` |
| §9.4 | Robustness | `DiskMargin`, `StatisticalMargins` |

### ETH 151-0591 — Control I
| Chapter | Topic | Our Implementation |
|---------|-------|-------------------|
| §8.1 | Frequenzgang | `eval_frequency_response()`, `TransferFunction` |
| §8.3 | Bode-Diagramm | `compute_bode_diagram()`, asymptotic Bode |
| §9.1 | Nyquist-Kriterium | `analyze_nyquist_stability()` |
| §9.2 | Stabilitätsreserve | `GainMargin`, `PhaseMargin`, `StabilityMargins` |
| §9.3 | Reglerentwurf | `design_lead_for_pm()`, lead-lag |

### 清华 — 自动控制原理
| Chapter | Topic | Our Implementation |
|---------|-------|-------------------|
| §5.1 | 频率特性 | `FrequencyResponse`, TF evaluation |
| §5.2 | 幅相频率特性(Nyquist) | `NyquistAnalysis`, encirclement |
| §5.3 | 对数频率特性(Bode) | `BodeDiagram`, exact + asymptotic |
| §5.4 | 频域稳定判据 | `apply_bode_stability_criterion()` |
| §5.5 | 稳定裕度 | `GainMargin`, `PhaseMargin` |
| §5.6 | 频域性能指标 | `compute_margin_to_overshoot()`, bandwidth |
