# 柔性基础上的高层建筑，哪些高阶模态会改变层间变形？

Asadi Jafari、Zhou、Tong（2026） · [原文](../论文/MinerU_markdown_Earthq_Engng_Struct_Dyn_-_2026_-_Asadi_Jafari_-_A_Three‐Parameter_Continuum_Timoshenko_Beam_Framework_for_Evaluating_2135621241359413249.md) · [横向对比](00_横向对比总表.md)

> *A Three-Parameter Continuum Timoshenko Beam Framework for Evaluating Higher-Mode Effects in High-Rise Buildings With Rotational and Translational Base Flexibility*  
> 对倾角研究最关键的区分是位移斜率、截面转角和剪切角。即使某阶有效平动质量很小，该阶局部转角或剪切仍可能很大（图 8–9）。

## 核心问题与适用场景

针对可摇摆、滑移的高层结构，以及能用等效弹簧描述基础柔性的结构，研究基础转动约束、平移约束及上部剪切刚度如何共同改变高阶振型、层间位移角、层剪力和倾覆力矩。本文做正向动力分析，无传感器反演环节。

## 输入与输出定义

输入为等截面梁高 $H$、线质量 $m$、抗弯刚度 $EI$、剪切刚度 $\kappa GA$、截面回转半径平方 $r^2=I/A$、泊松比 $\nu$、基础弹簧 $K_R,K_T$ 和地震反应谱。输出为特征值、位移与转角振型、质量参与及沿高度的分阶和累计峰值。连续斜率是本文的 IDR 代理量（行 343）。

## 核心方法与数学建模

**三参数与运动学**（§2.1–2.2）。令 $\xi=z/H$，撇号为对 $\xi$ 求导。式 1–2 以偏导下标简写。

$$
R=\frac{K_RH}{EI},\quad T=\frac{K_TH^3}{EI},\quad K_S=\frac{\kappa GAH^2}{EI},
\qquad u_z=\theta+\gamma,\quad \gamma_n=v_n'-\alpha_n .
$$

$$
EIu_{zzzz}+mu_{tt}
-\left(mr^2+\frac{EIm}{\kappa GA}\right)u_{zztt}
+\frac{m^2r^2}{\kappa GA}u_{tttt}=0 .
$$

**双谱分支与约束**（式 3–15，式 4 的括号据结论第 2 点）。

$$
\eta_n=\frac{m\omega_n^2H^4}{EI},\quad
\eta_c=\frac{K_S^2}{2(1+\nu)\kappa},\quad
\beta^4+g^2\beta^2-k^4=0 ,
$$
$$
\mu=\eta/K_S,\qquad s^2=2(1+\nu)\kappa\mu,\qquad
g^2=\mu+s^2,\quad k^4=\eta-\mu s^2.
$$

低于截止值时，令 $a=\bar\phi_i,\ b=\bar\phi_r$，式 5–6 为

$$
\begin{aligned}
v&=C_1\sin(a\xi)+C_2\cos(a\xi)+C_3\sinh(b\xi)+C_4\cosh(b\xi),\\
\alpha&=\lambda_1[-C_1\cos(a\xi)+C_2\sin(a\xi)]
+\lambda_2[C_3\cosh(b\xi)+C_4\sinh(b\xi)] .
\end{aligned}
$$

$a,b=\sqrt{\sqrt{k^4+g^4/4}\ \pm g^2/2}$（依次取正、负号）。超过截止值时，式 8–9 的后两项分别改为 $C_3\sin(b_*\xi)+C_4\cos(b_*\xi)$ 与 $\lambda_2^*[-C_3\cos(b_*\xi)+C_4\sin(b_*\xi)]$，其中 $b_*=\sqrt{g^2/2-\sqrt{k^4+g^4/4}}$。原文行 150、164 显示 $\lambda_1=(\mu-a^2)/a$、$\lambda_2=(\mu+b^2)/a$、$\lambda_2^*=(\mu-b_*)/b_*$。后两者的分母下标或分子幂次可疑，保留转写待核。[公式解析残缺，需回看原PDF]

$$
\begin{aligned}
\alpha'(1)&=0,& \alpha(1)-v'(1)&=0,\\
\alpha'(0)&=R\alpha(0),& \alpha(0)-v'(0)&=-(T/K_S)v(0),\\
M(\eta)C&=0,&\det M(\eta)&=0 .
\end{aligned}
$$

$M(\eta)$ 是边界特征矩阵。通过行列式变号、最小奇异值搜索与右奇异向量恢复模态，四项边界最大归一化残差须小于 $10^{-4}$（行 209）。

**由振型到峰值**（式 16–29）。下列积分均在 $[0,1]$ 上，$\bar r^2=r^2/H^2$。

$$
M_n=mH\left(\int v_n^2d\xi+\bar r^2\int\alpha_n^2d\xi\right),\quad
\mathcal L_n=mH\int v_n d\xi,\quad
\Gamma_n=\mathcal L_n/M_n,\quad M_n^*=\Gamma_n\mathcal L_n .
$$

$$
u=\sum_n v_n q_n,\quad q_n=\Gamma_n D_n,\quad
\ddot D_n+2\zeta_n\omega_n\dot D_n+\omega_n^2D_n=-\ddot u_g,\quad
D_{n,o}=\frac{mgH^4}{EI}\frac{S_a(T_n)}{\eta_n}.
$$

此处 $g$ 表示重力加速度。把式 24–29 合写为三项无量纲响应，分别对应斜率、内剪力、弯矩。内剪力采用与剪切角相反的符号。

$$
\mathbf r_{n,\mathrm{st}}=\Gamma_n
\begin{bmatrix}v_n'\\K_S(\alpha_n-v_n')\\\alpha_n'\end{bmatrix},
\quad \mathbf r_{n,o}=\mathbf r_{n,\mathrm{st}}\frac{S_a(T_n)}{\eta_n},\quad
R_{o,\mathrm{cum},n}\approx\sqrt{\sum_{i=1}^n R_{i,o}^2}.
$$

尺度核查有一处疑点。式 20 显示 $\theta=\sum_n\alpha_n q_n$，而行 393、435 的有量纲内力表达含 $1/H$ 和 $1/H^2$。恢复有量纲转角前须核对归一化约定。[公式解析残缺，需回看原PDF]

## 关键假设与局限性

均匀、线弹性、两个独立线性基底弹簧，经典阻尼由阻尼谱体现。SRSS 是峰值近似，未提供相位一致的响应时程。开裂或屈服建筑须另定等效刚度。本文含截面转动惯量，将结果迁移到凝聚转角的九层模型前要检查质量建模和基础条件。有限层高的弦斜率与单个节点转角之差不能直接解释为连续点剪切角。

## 实验验证与基准

- 算例采用 125 m、324 t/m、$EI=1.50\times10^7$ MN·m²、$\nu=0.3$、$\kappa=5/6$，洛杉矶 MCE 水准 ASCE 7–16 设计谱。$R,T$ 各跨 $10^{-6}$ 至 $10^6$，$K_S$ 从 10 至 $10^6$ 取八档（行 73、337）。
- 对照为相同基础约束的 Euler–Bernoulli 梁及大 $K_S$ 极限。近固基 $R=T=10^6$、$K_S=10$ 时，第 2–5 阶在第二谱支，第 1、2 阶相对 Euler–Bernoulli 的**特征值**偏差为 56.5%、29.6%（行 166、483）。这两个百分数不能当频率或传感器误差。
- 图 11–16 显示，静态高阶斜率局部尖峰经参与系数和反应谱加权后，动态需求中主要留下二阶影响。释放转动主要改变一阶变形形态，释放平移更稳定地削弱高阶内力。无实测数据集或反演 RMSE。
