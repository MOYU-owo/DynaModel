# 稀疏倾角如何分离真实转角与惯性分量？

Shan、Wang、Lu、Zhang（2026） · [原文](../论文/MinerU_markdown_Shan_等_-_2026_-_Mechanics-informed_full-field_deformation_identification_of_flexure-dominated_high-rise_buildings_us_2134946495991205890.md) · [横向对比](00_横向对比总表.md)

> *Mechanics-informed full-field deformation identification of flexure-dominated high-rise buildings using sparse inclinometer data*  
> 这篇可直接检验 DynaModel 的倾角仪读数模型。关键实验是保留转角与平动振型的相对尺度，检查两项何时抵消、何时反相。

## 核心问题与适用场景

重力式倾角仪在振动中同时感知构件转动与水平惯性作用。本文针对弯曲主导、测点有限的高层建筑，按模态频带估计校正系数，恢复沿楼高的转角和位移。这里的“全场”指高度方向，未涵盖平面扭转（行 233）。

## 输入与输出定义

输入为各测点原始倾角 $\theta_m(z,t)$、高度、模态频率及参考转角振型。参考形状可来自有限元（FE）或应变，缺失时可用 Euler–Bernoulli（EB）近似或按加强层分段拟合。无需在线输入完整刚度阵。输出为分频带的 $k(z)$、真实转角、分离的水平加速度及高度方向位移时程。现场 GPS 和试验 NDI 用于核对。

## 核心方法与数学建模

**传感器模型**（式 1–7）。按文中正方向，令 $\psi=\omega t+\vartheta$。

$$
\begin{aligned}
\theta_m&=\theta_{\mathrm{true}}+\arctan(\ddot u/g)\approx\theta_{\mathrm{true}}+\ddot u/g,\\
u&=\ell_1W(z)\sin\psi,\qquad \ddot u=-\omega^2u,\qquad
\theta_{\mathrm{true}}=\ell_2\Theta(z)\sin\psi,\\
\theta_m&\approx[\ell_2\Theta(z)-\ell_1(2\pi f)^2W(z)/g]\sin\psi .
\end{aligned}
$$

准静态时 $\theta_m=\theta_{\mathrm{true}}$。行 109 式 8 写作 $2\pi f^2$，与式 7、17 的 $(2\pi f)^2$ 不同。[公式解析残缺，需回看原PDF] 下文直接用式 17。

**剪弯分解**（式 9–21）。均匀 Timoshenko 悬臂的自由振动方程按式 9 转写如下，最后一项的密度幂次存疑。[公式解析残缺，需回看原PDF]

$$
EIu_{zzzz}+\rho A u_{tt}
-\left(\rho I+\frac{\rho EI}{\kappa G}\right)u_{zztt}
+\frac{\rho I}{\kappa G}u_{tttt}=0 .
$$

$$
\begin{aligned}
\Phi_w&=\Phi_b+\Phi_s,\qquad
\Phi_{s,n}(z)=\int_0^z(\Phi_{w,n}'-\Phi_{b,n}')\,d\xi,\\
\Phi_{w,n}(z)&=C_1(\cosh\alpha_n z-\cos\beta_n z)
+C_2(\sinh\alpha_n z-\tfrac{a_n}{b_n}\sin\beta_n z),\\
\Phi_{b,n}'(z)&=C_1(a_n\sinh\alpha_n z+b_n\cos\beta_n z)
+C_2a_n(\cosh\alpha_n z-\cos\beta_n z),\\
a_n&=(\alpha_n^2+\rho A\omega_n^2/(\kappa GA))/\alpha_n,\quad
b_n=(\beta_n^2-\rho A\omega_n^2/(\kappa GA))/\beta_n .
\end{aligned}
$$

式 12 第一括号按行 141 保留，代入 $z=0$ 留下 $C_1b_n$，固端条件需核查。[公式解析残缺，需回看原PDF] 式 14–15 的两根按原文上下排列。

$$
\begin{bmatrix}\alpha_n^2\\\beta_n^2\end{bmatrix}
=\frac12\left(\sqrt{D_n^2+\frac{4m\omega_n^2}{EI}
(1-\frac{\rho I\omega_n^2}{\kappa GA})}\ \pm D_n\right),\quad
D_n=\omega_n^2\left(\frac{\rho I}{EI}+\frac{\rho A}{\kappa GA}\right).
$$

$$
k(z)=\frac{\theta_{\mathrm{true},1}}{\theta_{m,1}}
=\frac{\Phi_{b,1}'(z)}{\Phi_{b,1}'(z)-(2\pi f)^2\Phi_{w,1}(z)/g},
\quad f_c=\frac1{2\pi}\sqrt{\frac{g\Phi_{b,1}'(z)}{\Phi_{w,1}(z)}} .
$$

$\gamma=H^{-1}\sqrt{EI/(\kappa GA)}$ 为刚度参数，$\eta(z)=\Phi_s(z)/\Phi_w(z)$ 为剪切位移占比。$f\to0$ 时 $k\to1$，接近 $f_c$ 时分母趋零，越过临界值会反相。图 2 示例中 $\eta(H)=0.2$ 时，剪弯与纯弯系数之比约 0.8。

**从少量通道识别空间系数**（式 22–28）。按加强层划段，用局部多项式 $S_q$ 表示转角形状，接口处要求位移连续。式 22 按转写为 $S_q(z)=p_{1,q}+p_{2,q}(z-z_{p-1})+p_{3,q}(z-z_{p-1})^2+\dots+p_{\nu,q}(z-z_{p-1})^{\nu-1}$。行 228–231 的区间 $[z_{p-1},z_p]$ 与第 $q$ 段下标混用。[公式解析残缺，需回看原PDF]

多段拟合需要足够测点。稀疏方案用 Butterworth 带通分离模态，取参考通道 $r$，在峰频 $f_i$ 用互谱与自谱比求混合振型。用屋顶尺度和基底转动修正参数 $\beta$ 确定各层比例。

$$
\widehat\Phi_{{\mathrm{mix}},i}=\frac{\widehat S_{yr}(f_i)}{\widehat S_{y_ry_r}(f_i)},\quad
k(z)=k(H)\frac{\Phi_b'(z)+\beta}{\Phi_b'(H)+\beta}
\frac{\widehat\Phi_{\mathrm{mix}}(H)}{\widehat\Phi_{\mathrm{mix}}(z)} .
$$

$$
\widehat\theta_{\mathrm{true}}=k(z)\theta_m,\qquad
\widehat\theta_a=(1-k(z))\theta_m,\qquad
\widehat{\ddot u}\approx g\widehat\theta_a .
$$

**用两条位移路径约束参数**（式 29–34）。对测点转角最小二乘投影，沿高积分得到弯曲位移。另一条路径对分离出的加速度作时间双积分。粒子群（PSO）最小化两者差异，式 34 用范数而非平方范数。

$$
\begin{aligned}
\widehat c(t)&=\arg\min_c\|\widehat\theta_{\mathrm{true}}(z,t)-\Phi_b'(z)c(t)\|_2^2,\\
\widehat u_{\mathrm{ro}}(z,t)&=\widehat c(t)\int_0^z\Phi_b'(\xi)d\xi,\qquad
\widehat u_{\mathrm{acc}}(z,t)=\int_0^t\!\int_0^\tau \widehat{\ddot u}(z,s)\,ds\,d\tau,\\
(\widehat k(H),\widehat\beta)&=\arg\min_{k,\beta}
\frac1{Tm}\sum_{z=1}^m\sum_{t=0}^T
\|\widehat u_{\mathrm{ro}}(z,t)-\widehat u_{\mathrm{acc}}(z,t)\|.
\end{aligned}
$$

## 关键假设与局限性

密集模态难以分带，混合振型接近零会放大噪声。转角积分只包含弯曲部分，剪切占比升高时两条路径即使无噪也会有系统差异。该约束更适合弯曲主导结构。基础修正和分段形状可缓解局部偏差，不能保证损伤后振型不变。频谱辨识及 PSO 需要数据窗，未给出逐点实时延迟（§5）。

## 实验验证与基准

- **悬臂振动台**。5 支 100 Hz 倾角仪，18 枚应变片，NDI 成对标记给出 $\theta_r=(\nu_R-\nu_L)/b$（式 35）。三条地震波、15 工况。工况 1 采用 3–5 Hz，PSO 得 $k(H)=-0.0088,\ \beta=0.350$，网格和贝叶斯结果相近。屋顶原始峰值 0.145 rad，修正后 $1.15\times10^{-3}$ rad（行 392、409）。
- **表 2 位移 NRMSE**。1.8 m / 0.4 m 两处，本文为 2.03% / 3.87%，加速度双积分 1.93% / 4.55%，振型法 2.09% / 4.71%，直接积分原始倾角 1207.23% / 567.76%。屋顶处双积分略优。图 12 报告 15 工况位移与转角 NRMSE 均低于 0.04。
- **632 m 实楼，台风梅花**。筛选后 7 支倾角仪参与频谱分析，倾角 100 Hz、GPS 1 Hz。若直接把原始倾角代入式 36 的经验关系 $\hat u_{\mathrm{roof}}=2\theta_{\mathrm{roof}}H/3$，作者算得 3.37 m。校正后第 132 层动态位移峰值 GPS 277.66 mm、重构 262.30 mm，$R^2=0.982$。全频带结果另叠加准静态位移。约 30 m 高处存在抵消区，二阶峰值约 6.3 mm，受 GPS 精度限制（行 504–510、图 15、18–19）。
- **420.5 m 实楼，远场地震**。10 支倾角仪，主频 0.146 Hz，用第 10、86 层优化，其余留验。两条位移路径的 NRMSE 均低于 0.05，最大 RMSE 为第 72 层 0.0069 m（图 23）。这是内部一致性检验，不能等同于独立 GPS 真值误差。
