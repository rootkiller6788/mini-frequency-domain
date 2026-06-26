# Course Alignment — mini-loop-shaping

## MIT 6.302 Feedback Systems
- **Loop shaping philosophy**: Ch.6-7 (loop transfer design)
- **Lead/lag compensation**: Ch.6 (frequency-domain design)
- **Sensitivity functions**: Ch.5 (feedback properties)
- **Implemented**: loop_shape_design.c, compensator_design.c

## Stanford ENGR105 Feedback Control
- **Frequency-domain specifications**: Ch.8 (Bode plot design)
- **Lead, lag, lead-lag**: Ch.9 (compensator design)
- **Sensitivity and complementary sensitivity**: Ch.5
- **Implemented**: loop_shape_spec.h/c, compensator_design.c

## Berkeley ME132 Dynamic Systems
- **Root locus vs frequency response**: Ch.7-8
- **Lead-lag design**: Ch.9 (compensation)
- **DC motor control**: Ch.10 (case study)
- **Implemented**: example_dc_motor.c

## Caltech CDS 110/212
- **Fundamental limitations**: Ch.6 (Bode integral, Poisson)
- **Loop shaping**: Ch.7 (design methodology)
- **Robust loop shaping**: CDS 212 (gap metric, Hinf)
- **Implemented**: bode_integral.c, loop_shape_advanced.c

## ETH 151-0591/151-0563
- **Specification-driven design**: Control I, Ch.8
- **Mixed sensitivity**: Robust Control, Ch.9
- **Hinf loop shaping**: Robust Control, Ch.10
- **Implemented**: loop_shape_design.c, loop_shape_advanced.c

## Cambridge 3F2/4F2
- **Classical loop shaping**: 3F2, Ch.5-6
- **Bode integral and design trade-offs**: 4F2, Ch.3
- **Advanced loop shaping**: 4F2, Ch.4
- **Implemented**: bode_integral.c, sensitivity_analysis.c

## Georgia Tech AE 6530
- **Aerospace GNC**: Ch.8 (frequency-domain design)
- **Flexible structure control**: Ch.10
- **Implemented**: example_flexible_beam.c

## Purdue ME 575
- **Industrial loop shaping**: Ch.6
- **PID as loop shaper**: Ch.5
- **Implemented**: tf_create_pid(), loop_shape_design.c

## Tsinghua 自动控制原理
- **频域校正**: Ch.6 (frequency-domain compensation)
- **串联校正**: 超前/滞后/超前-滞后校正
- **Implemented**: compensator_design.c
