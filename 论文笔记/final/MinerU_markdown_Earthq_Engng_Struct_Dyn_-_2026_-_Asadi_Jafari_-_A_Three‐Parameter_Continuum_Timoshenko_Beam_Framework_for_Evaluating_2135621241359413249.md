# 基于三参数连续 Timoshenko 梁的柔性基础高层建筑高阶模态效应分析

Asadi Jafari, Zhou, Tong (2026) · [原文](../../论文/MinerU_markdown_Earthq_Engng_Struct_Dyn_-_2026_-_Asadi_Jafari_-_A_Three‐Parameter_Continuum_Timoshenko_Beam_Framework_for_Evaluating_2135621241359413249.md) · [横向对比](00_横向对比总表.md)

> **核心直觉**：针对柔性基础高层建筑的高阶地震响应评估痛点，本文建立含基础转动、平移与上部剪切刚度的三参数连续 Timoshenko 梁框架，借双谱特征值与反应谱分析，揭示剪切柔性如何重塑高阶层间位移角与内力。

> *A Three-Parameter Continuum Timoshenko Beam Framework for Evaluating Higher-Mode Effects in High-Rise Buildings With Rotational and Translational Base Flexibility*  
> 对倾角与变形监测研究而言，本文最核心的力学启示在于严格区分**位移斜率、截面转角与剪切角**：即便某高阶模态的基底剪力有效质量参与系数极小，其局部截面转角与剪切变形仍可能非常显著（图 8–9）。

## 1. 核心问题与适用场景

针对采用摇摆/隔震等基底机制的高层建筑，或可用等效线弹性弹簧表征土–结构相互作用（SSI）的柔性基础高层结构，本文系统研究基础转动约束 $R$、基础平移约束 $T$ 以及上部结构无量纲剪切刚度 $K_S$ 三者如何耦合改变高阶模态特性、层间位移角、层剪力与倾覆力矩分布。本文属于**正向结构动力学解析与反应谱分析**，不包含传感器数据反演环节。

## 2. 分析流程与输入输出定义

```mermaid
flowchart LR
    A["结构与基础参数 (EI, κGA, m, H, K_R, K_T)"] --> B["无量纲三参数 (R, T, K_S) 与截止频率 η_c"]
    B --> C["双谱空间通解与边界特征矩阵 M(η)C = 0"]
    C --> D["特征值 η_n 与解耦振型 (v_n, α_n, γ_n)"]
    D --> E["反应谱放大 S_a(T_n)/η_n 与 SRSS 振型组合"]
    E --> F["分阶及累计峰值 (位移斜率、层剪力、倾覆力矩)"]
```

- **输入参数**：等截面连续悬臂梁总高 $H$、线质量 $m$、抗弯刚度 $EI$、剪切刚度 $\kappa GA$、截面回转半径平方 $r^2=I/A$、泊松比 $\nu$、基底转动与平移弹簧刚度 $K_R, K_T$ 以及地震设计反应谱 $S_a(T_n)$。
- **输出量**：无量纲频率特征值 $\eta_n$、平动位移振型 $v_n(\xi)$、截面转角振型 $\alpha_n(\xi)$、剪切角振型 $\gamma_n(\xi)$、有效模态质量参与比，以及沿高度分布的分阶与累计响应峰值。连续位移斜率 $\partial u/\partial z$ 作为本文层间位移角（IDR）的连续代理量（行 343）。

## 3. 核心方法与数学建模

### 3.1 无量纲三参数与 Timoshenko 运动学控制方程

引入无量纲高度 $\xi=z/H$（撇号表示对 $\xi$ 求导），定义三个核心无量纲参数及 Timoshenko 梁运动学解耦关系（§2.1–2.2，式 1–2 采用偏导下标简写）：

$$
R=\frac{K_RH}{EI},\quad T=\frac{K_TH^3}{EI},\quad K_S=\frac{\kappa GAH^2}{EI},
\qquad u_z=\theta+\gamma,\quad \gamma_n=v_n'-\alpha_n .
$$

计及剪切变形与截面转动惯量的四阶自由振动偏微分控制方程为：

$$
EIu_{zzzz}+mu_{tt}
-\left(mr^2+\frac{EIm}{\kappa GA}\right)u_{zztt}
+\frac{m^2r^2}{\kappa GA}u_{tttt}=0 .
$$

### 3.2 双谱分支特征方程与边界求解

定义无量纲频率特征值 $\eta_n$ 及区分弯曲主导第一谱支与弯剪耦合第二谱支的物理截止特征值 $\eta_c$（式 3–4、7，式 4 分母括号依结论第 2 点确认）：

$$
\eta_n=\frac{m\omega_n^2H^4}{EI},\quad
\eta_c=\frac{K_S^2}{2(1+\nu)\kappa},\quad
\beta^4+g^2\beta^2-k^4=0 ,
$$

$$
\mu=\frac{\eta}{K_S},\qquad s^2=2(1+\nu)\kappa\mu,\qquad
g^2=\mu+s^2,\qquad k^4=\eta-\mu s^2 .
$$

- **第一谱支（$\eta_n < \eta_c$）**：记 $a=\bar\phi_i$（振荡波数）与 $b=\bar\phi_r$（衰减波数），由 $a,b=\sqrt{\sqrt{k^4+g^4/4}\pm g^2/2}$（依次取正、负号）给出三角–双曲混合空间通解（式 5–6）：

$$
\begin{aligned}
v(\xi)&=C_1\sin(a\xi)+C_2\cos(a\xi)+C_3\sinh(b\xi)+C_4\cosh(b\xi),\\
\alpha(\xi)&=\lambda_1[-C_1\cos(a\xi)+C_2\sin(a\xi)]
+\lambda_2[C_3\cosh(b\xi)+C_4\sinh(b\xi)] .
\end{aligned}
$$

- **第二谱支（$\eta_n > \eta_c$）**：衰减分支转为第二振荡波数 $b_*=\bar\phi_r^*=\sqrt{g^2/2-\sqrt{k^4+g^4/4}}$，式 8–9 后两项相应变为 $C_3\sin(b_*\xi)+C_4\cos(b_*\xi)$ 与 $\lambda_2^*[-C_3\cos(b_*\xi)+C_4\sin(b_*\xi)]$。

其中位移–转角耦合系数满足：

$$
\lambda_1=\frac{\mu-a^2}{a},\qquad
\lambda_2=\frac{\mu+b^2}{b},\qquad
\lambda_2^*=\frac{\mu-b_*^2}{b_*} .
$$

> [!NOTE] 校对说明：
> 原始 MinerU Markdown 第 150、164 行将后两项耦合系数排印/解析为 $\lambda_2=(\mu+\bar\phi_r^2)/\bar\phi_i$ 与 $\lambda_2^*=(\mu-\bar\phi_r^*)/\bar\phi_r^*$（存在下标误植与分子漏平方）。经由无量纲 Timoshenko 剪力平衡方程 $\alpha'(\xi)=v''(\xi)+\mu v(\xi)$ 代入式 (5)–(6) 及式 (8)–(9) 严格核验：双曲项导数满足 $\lambda_2 b=\mu+b^2\Rightarrow\lambda_2=(\mu+b^2)/b$，第二谱支振荡项满足 $\lambda_2^* b_*=\mu-b_*^2\Rightarrow\lambda_2^*=(\mu-b_*^2)/b_*$，此处已据力学平衡关系校正确认。

将顶部自由端（$\xi=1$）弯矩与剪力为零、基底（$\xi=0$）弹簧平衡的四项边界条件代入通解，得到齐次代数系统（式 10–15）：

$$
\begin{aligned}
\alpha'(1)&=0,& \alpha(1)-v'(1)&=0,\\
\alpha'(0)&=R\alpha(0),& \alpha(0)-v'(0)&=-(T/K_S)v(0),\\
\boldsymbol{M}(\eta)\boldsymbol{C}&=0,&\det\boldsymbol{M}(\eta)&=0 .
\end{aligned}
$$

数值求解时，以同基础条件 Euler–Bernoulli 特征值为各阶上界，通过 $\det\boldsymbol{M}(\eta)$ 变号检索结合最小奇异值寻优定位候选根，由最小奇异值对应的右奇异向量恢复振型系数，并要求四项边界条件的最大归一化残差严格小于 $10^{-4}$（行 209）。

### 3.3 广义模态参数与反应谱峰值组合

记无量纲转动惯量参数 $\bar r^2=r^2/H^2=\kappa/[2(1+\nu)K_S]$，各积分均在 $\xi\in[0,1]$ 上进行（式 16–23）：

$$
M_n=mH\left(\int_0^1 v_n^2\,d\xi+\bar r^2\int_0^1 \alpha_n^2\,d\xi\right),\quad
\mathcal L_n=mH\int_0^1 v_n\,d\xi,\quad
\Gamma_n=\frac{\mathcal L_n}{M_n},\quad M_n^*=\Gamma_n\mathcal L_n .
$$

$$
u(z,t)=\sum_n v_n(\xi) q_n(t),\quad
\theta(z,t)=\frac{1}{H}\sum_n \alpha_n(\xi) q_n(t),\quad
q_n(t)=\Gamma_n D_n(t),
$$

$$
\ddot D_n+2\zeta_n\omega_n\dot D_n+\omega_n^2D_n=-\ddot u_g,\qquad
D_{n,o}=\frac{mgH^4}{EI}\frac{S_a(T_n)}{\eta_n} ,
$$

其中 $g$ 为重力加速度。将式 24–29 统一写为无量纲静态振型响应向量 $\mathbf r_{n,\mathrm{st}}$（依次对应位移斜率、内剪力与倾覆弯矩；内剪力取与剪切角相反的符号）、无量纲单阶动力峰值 $\mathbf r_{n,o}$ 以及 SRSS 累计峰值：

$$
\mathbf r_{n,\mathrm{st}}=\Gamma_n
\begin{bmatrix}v_n'\\K_S(\alpha_n-v_n')\\\alpha_n'\end{bmatrix},
\qquad \mathbf r_{n,o}=\mathbf r_{n,\mathrm{st}}\frac{S_a(T_n)}{\eta_n},\qquad
R_{o,\mathrm{cum},n}\approx\sqrt{\sum_{i=1}^n R_{i,o}^2}.
$$

> [!NOTE] 校对说明：
> 原始 Markdown 式 (20) 排印为 $\theta(z,t)=\sum \alpha_n(z/H)q_n(t)$，遗漏了无量纲化尺度因子 $1/H$。核对原文广义模态质量式 (16)（$\bar r^2=r^2/H^2$ 乘以 $\alpha_n^2$）、第 393 行有量纲剪力 $\mathcal V_n=(\kappa GA/H)[\alpha_n-v_n']q_n$ 及第 435 行有量纲弯矩 $\mathcal M_n=(EI/H^2)\alpha_n' q_n$ 可确认：原文约定 $v_n$ 无量纲、$[q_n]=\text{m}$ 且 $\alpha_n=H\theta_n$，故恢复有量纲截面转角必满足 $\theta(z,t)=\frac{1}{H}\sum_n \alpha_n(\xi)q_n(t)$。此处已补充该 $1/H$ 因子以保证全篇量纲自洽。

## 4. 关键假设与局限性

- **等效线性连续体假定**：结构被理想化为沿高度均匀的线弹性连续梁，基底简化为两个独立的线性静刚度弹簧，经典阻尼仅通过阻尼反应谱隐式体现；对于真实开裂或屈服的高层建筑需另行折减等效刚度，SSI 问题也未包含频变阻抗、辐射阻尼及土体非线性。
- **SRSS 峰值近似局限**：反应谱与平方和开方（SRSS）组合仅提供各物理量沿高度的包络峰值，无法给出位移、转角与剪力之间相位一致的瞬时响应时程。
- **向离散集中质量模型迁移的注意点**：本文保留了截面转动惯量项（$\bar r^2$）；在将结论对照或迁移至采用静力凝聚消去转角自由度的九层集中质量模型（如 DynaModel）前，须核验转动惯量处理与基础边界的差异。此外，离散建筑在有限层高上的弦斜率与单层节点转角之差，不能直接等同于连续体的逐点剪切角 $\gamma(\xi)$。

## 5. 算例验证与关键结论

- **基准模型与参数空间**：算例取自 MechRV3D 基准建筑，高 $H=125\ \text{m}$、线质量 $m=324\ \text{t/m}$、抗弯刚度 $EI=1.50\times 10^7\ \text{MN}\cdot\text{m}^2$、$\nu=0.3$、$\kappa=5/6$，采用洛杉矶 MCE 水准 ASCE 7–16 设计反应谱。参数扫描覆盖 $R,T\in[10^{-6},10^6]$，以及 $K_S\in[10,10^6]$ 共 8 个档位（行 73、337）。
- **与 Euler–Bernoulli 梁基准对比**：当 $K_S=10^6$ 时退化至同基础约束的 Euler–Bernoulli 解析解；在近固结基础（$R=T=10^6$）且高剪切柔性（$K_S=10$）条件下，第 2–5 阶模态全部进入第二谱支，第 1、2 阶相对 Euler–Bernoulli 模型的**无量纲特征值 $\eta_n$ 偏差**分别为 **56.5%** 与 **29.6%**（行 166、483；需注意此偏差系特征值偏差，不可误解为频率或传感器反演误差）。
- **静态振型与动态过滤效应（图 11–16）**：低 $K_S$ 会导致高阶（3–5 阶）静态斜率与剪力振型出现强烈局部振荡尖峰，但经模态参与系数与反应谱 $S_a(T_n)/\eta_n$ 过滤后，实际工程动力需求中主要留存**二阶模态**的修正贡献。在基础控制机制上，放松转动约束 $R$ 主要改变一阶变形形态（转向刚体摇摆）并削减一阶倾覆力矩；而放松平移约束 $T$ 则能最稳定地切断传力路径，同步抑制各高阶剪力与弯矩需求。本文未涉及实测数据集或反演 RMSE 评估。
