# Course Alignment — mini-nichols-chart

## MIT
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| 6.302 | Nichols chart closed-loop analysis | `nichols_chart_compute_grid` |
| 6.302 | M-circle generation | `mcircle_compute`, `mcircle_trace` |
| 6.302 | Stability from Nichols plot | `nichols_compute_margins` |
| 6.241 | Complex mapping L→T | `nichols_compute_closed_loop` |

## Stanford
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| ENGR105 | Graphical frequency design | M/N circle tracing |
| ENGR105 | Loop shaping on Nichols | `nichols_check_specifications` |
| ENGR209A | Resonant peak analysis | `mcircle_find_resonance_peak` |

## Berkeley
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| ME132 | Nichols chart interpretation | `nichols_chart_lookup_cl_mag` |
| ME232 | Servo analysis on Nichols | `example_servo.c` |

## Caltech
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| CDS 110 | Frequency response methods | `nichols_trace_from_tf` |
| CDS 212 | Robustness on Nichols | `nichols_vector_margin` |

## ETH
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| 151-0591 | Nichols-Diagramm | Full chart generation |
| 151-0555 | Frequenzgang-Analyse | `nichols_freq_analysis.c` |

## Cambridge
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| 3F2 | Classical frequency analysis | M/N circle theory |
| 4F2 | Dead time in Nichols | `example_process_control.c` |

## Georgia Tech
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| ECE 6550 | Nichols for aerospace | `example_servo.c` (Boeing 747) |
| AE 6530 | Control design | `example_dc_motor.c` |

## Purdue
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| ME 575 | Industrial process control | `example_process_control.c` |
| ME 675 | MIMO control | Documented (L8) |

## 清华
| Course | Topic | Our Implementation |
|--------|-------|--------------------|
| 自动控制原理 | 尼科尔斯图分析 | Full Nichols chart module |
| 自动控制原理 | M圆和N圆 | `nichols_m_circles.c`, `nichols_n_circles.c` |