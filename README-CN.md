# Mini-Frequency-Domain — 频域分析与设计

> 从零开始、零依赖的 C 语言实现：经典频域控制理论 — Bode 图、Nyquist 判据、Nichols 图、鲁棒性分析

---

## 子模块

| 子模块 | 主题 | 核心课程 |
|--------|------|----------|
| [mini-bandwidth-design](mini-bandwidth-design/) | 多回路/串级控制中的带宽分配、带宽分离准则（ω_B_内环 ≥ 3~5·ω_B_外环）、RGA 配对、带宽预算（Stein 2003） | MIT 6.302, Stanford ENGR105 |
| [mini-bode-plot](mini-bode-plot/) | Bode 幅频（dB）与相频特性图、渐近线近似（折线法）、Bode 稳定判据、基于 Horner 法的频率响应计算 | MIT 6.302, Stanford ENGR105, Caltech CDS 110 |
| [mini-frequency-compensation](mini-frequency-compensation/) | 超前/滞后/超前-滞后校正器设计、PID 频域解释、陷波滤波器、相位裕度改善、稳态误差降低 | MIT 6.302, Stanford ENGR105 |
| [mini-gain-phase-margin](mini-gain-phase-margin/) | 幅值裕度（GM）、相位裕度（PM）、延迟裕度（DM）、向量裕度（模裕度）、圆盘裕度、穿越频率检测 | MIT 6.302, Stanford ENGR105, Berkeley ME132 |
| [mini-loop-shaping](mini-loop-shaping/) | 通过零极点配置设计回路传递函数 L(s)=G(s)C(s)、QFT 方法学、性能/鲁棒性/噪声权衡、灵敏度分析 | MIT 6.302, Cambridge 3F2, Stanford ENGR105 |
| [mini-nichols-chart](mini-nichols-chart/) | Nichols 图（开环 dB-相位直角坐标）、M 圆（等闭环幅值）、N 圆（等闭环相位）、由开环特性获取闭环性能 | MIT 6.302, Stanford ENGR105, Berkeley ME132 |
| [mini-nyquist-criterion](mini-nyquist-criterion/) | Nyquist 稳定判据（N=Z-P）、围线映射、Cauchy 辐角原理、环绕−1+j0 点、非最小相位与延迟系统的稳定性 | MIT 6.302, Stanford ENGR105, Caltech CDS 110, Cambridge 3F2 |
| [mini-robustness-freq](mini-robustness-freq/) | 鲁棒性度量、S/T 灵敏度函数、Bode 灵敏度积分（水床效应）、小增益定理、乘性/加性不确定性模型 | MIT 6.302, Stanford ENGR210B, ETH 151-0563 |

---

## 设计理念

1. **从零构建核心** — 本仓库的每个模块均从第一性原理出发，以纯 C 语言实现控制算法与数据结构，除 C 标准库外零外部依赖。

2. **九层知识覆盖** — 每个子模块覆盖 L1（定义/数据结构）至 L6（完整实现），并部分覆盖 L7–L9（进阶理论、研究前沿、跨领域应用）。

3. **可对照讲义阅读的代码** — 源代码结构设计为可与经典控制教材（Ogata、Franklin、Åström、Skogestad）配套阅读，头文件注释直接映射至 MIT、Stanford、Caltech、Cambridge 的课程讲义主题。

4. **极简、可移植 C** — 每个子模块在 Linux/macOS/Windows（MSYS2）上均可通过 `gcc -std=c11 -Wall -Wextra -pedantic` 编译。每个子模块提供独立的 `Makefile`，构建目标为 `lib<name>.a`。

---

## 构建

```bash
# 构建示例（第一个子模块）
cd mini-bode-plot
make

# 运行测试
make test

# 构建全部子模块
for d in mini-*/; do cd "$d" && make && cd ..; done
```

---

## 项目结构

```
mini-frequency-domain/
├── mini-bandwidth-design/           # 带宽分配、串级回路带宽、RGA、带宽预算
├── mini-bode-plot/                  # Bode 幅/相图、渐近线图、稳定判据、频率扫描
├── mini-frequency-compensation/     # 超前/滞后/超前-滞后校正器、PID 频域解释、陷波滤波器
├── mini-gain-phase-margin/          # 幅值/相位裕度、延迟裕度、向量裕度、穿越频率检测
├── mini-loop-shaping/               # 零极点配置回路设计、QFT、灵敏度权衡
├── mini-nichols-chart/              # Nichols 图（开环 dB-相位）、M/N 圆、闭环分析
├── mini-nyquist-criterion/          # Nyquist 稳定判据 N=Z-P、环绕计数、非最小相位与延迟系统
├── mini-robustness-freq/            # 鲁棒裕度、S/T 灵敏度、Bode 积分、小增益、不确定性模型
├── .gitignore                       # 构建产物、IDE 文件、操作系统文件
├── README.md                        # 本文件（英文版）
└── README-CN.md                     # 中文版
```

---

## 许可

MIT License — 详见各子模块目录。
