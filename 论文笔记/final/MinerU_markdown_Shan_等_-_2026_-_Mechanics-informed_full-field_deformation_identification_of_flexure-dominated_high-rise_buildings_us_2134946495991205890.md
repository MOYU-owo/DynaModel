# 力学引导的稀疏倾角全场变形识别：真实转角与惯性加速度解耦方法

Shan, Wang, Lu, Zhang (2026) · [原文](../../论文/MinerU_markdown_Shan_等_-_2026_-_Mechanics-informed_full-field_deformation_identification_of_flexure-dominated_high-rise_buildings_us_2134946495991205890.md) · [横向对比](00_横向对比总表.md)

> **核心直觉**：针对重力式倾角仪在动力振动下混入水平惯性加速度而失真反相的痛点，本文以弯曲主导力学振型耦合稀疏测点频带互谱，利用转角积分与加速度双积分的位移一致性反演校正系数，实现沿楼高全场变形重构。

> *Mechanics-informed full-field deformation identification of flexure-dominated high-rise buildings using sparse inclinometer data*  
> 本文对 DynaModel 的倾角仪量测模型具有直接检验价值：核心在于保持截面转角振型与平动位移振型的真实相对尺度，定量判定惯性项与转角项在何种频段与高度处相互抵消或发生反相。

## 1. 核心问题与适用场景

重力参考式倾角仪在结构动力响应中会同时感知构件真实截面转动与水平平动惯性加速度，导致高频共振段读数严重偏大甚至与真实转角反相。本文面向**弯曲主导、传感器布置稀疏的高层与超高层建筑**，提出按模态频带识别空间校正系数 $k(z)$ 的力学引导方法，同步解耦真实转角与水平加速度，进而重构沿建筑高度方向的全场位移时程。需要说明的是，本文所述“全场”特指沿楼高的一维空间分布，暂未覆盖楼层平面的双向扭转变形（行 233）。

## 2. 方法流程与输入输出定义

```mermaid
flowchart LR
    A["稀疏测点原始倾角 θ_m(z,t)"] --> B["Butterworth 模态分带与互谱识别混合振型 Φ_mix"]
    B --> C["结合参考转角振型 Φ_b'(z) 与参数 (k(H), β)"]
    C --> D["按校正系数 k(z) 解耦真实转角与水平加速度"]
    D --> E["路径 1: 转角空间积分得位移 u_ro"]
    D --> F["路径 2: 加速度时间双积分得位移 u_acc"]
    E --> G["PSO 最小化双路径位移残差优化 (k(H), β)"]
    F --> G
    G --> H["输出沿楼高全场转角、水平加速度与位移时程"]
```

- **输入量**：稀疏楼层布置的原始倾角时程 $\theta_m(z,t)$、测点安装高度 $z$、各主导模态频率 $f_i$ 及参考转角振型 $\Phi_b'(z)$。参考转角振型可由有限元（FE）特征值分析或应变转换获得，缺乏详图模型时可采用 Euler–Bernoulli（EB）梁解析振型或按加强层分段多项式近似，在线辨识无需输入完整结构刚度矩阵。
- **输出量**：分频带空间校正系数 $k(z)$、解耦后的真实截面转角 $\widehat\theta_{\mathrm{true}}(z,t)$、水平加速度 $\widehat{\ddot u}(z,t)$ 以及沿楼高分布的全场动位移时程。实测 GPS 与振动台 NDI 光学位移仅用于精度验证。

## 3. 核心方法与数学建模

### 3.1 重力式倾角仪动力量测模型

按文中正方向约定，记简谐相位 $\psi=\omega t+\vartheta$（$\omega=2\pi f$），单阶模态平动位移、加速度与真实转角分别为 $u=\ell_1 W(z)\sin\psi$、$\ddot u=-\omega^2 u$ 及 $\theta_{\mathrm{true}}=\ell_2\Theta(z)\sin\psi$，则重力式倾角仪的线性化输出模型为（式 1–7）：

$$
\begin{aligned}
\theta_m&=\theta_{\mathrm{true}}+\arctan(\ddot u/g)\approx\theta_{\mathrm{true}}+\frac{\ddot u}{g},\\
\theta_m&\approx\left[\ell_2\Theta(z)-\ell_1\frac{(2\pi f)^2 W(z)}{g}\right]\sin\psi .
\end{aligned}
$$

定义真实转角与原始读数之比为空间校正系数 $k(z)=\theta_{\mathrm{true}}/\theta_m$。当 $f\to 0$（准静力工况）时 $k(z)\to 1$，原始读数即真实转角（例如 600 m 级结构在 0.001 Hz 处 $k(H)=1.001$）。

> [!NOTE] 校对说明：
> 原始 Markdown 第 109 行式 (8) 分母将 $(2\pi f)^2$ 误排为 $2\pi f^2$。核对原文式 (6) 的 $\omega^2$、式 (7) 的 $(2\pi f)^2$ 以及式 (17)、(20)–(21) 均统一写作 $(2\pi f)^2$，确认式 (8) 系漏印括号，下文直接采用式 (17) 的规范形式。

### 3.2 Timoshenko 梁弯剪分解与临界反相频率

将高层建筑理想化为等截面悬臂 Timoshenko 梁以剖析剪切柔性的影响（式 9–21）。其自由振动控制方程与位移–转角振型分解为：

$$
EIu_{zzzz}+\rho A u_{tt}
-\left(\rho I+\frac{\rho EI}{\kappa G}\right)u_{zztt}
+\frac{\rho^2 I}{\kappa G}u_{tttt}=0 ,
$$

$$
\begin{aligned}
\Phi_w&=\Phi_b+\Phi_s,\qquad
\Phi_{s,n}(z)=\int_0^z(\Phi_{w,n}'-\Phi_{b,n}')\,d\xi,\\
\Phi_{w,n}(z)&=C_1(\cosh\alpha_n z-\cos\beta_n z)
+C_2\left(\sinh\alpha_n z-\frac{a_n}{b_n}\sin\beta_n z\right),\\
\Phi_{b,n}'(z)&=C_1(a_n\sinh\alpha_n z+b_n\sin\beta_n z)
+C_2a_n(\cosh\alpha_n z-\cos\beta_n z),\\
a_n&=\frac{\alpha_n^2+\rho A\omega_n^2/(\kappa GA)}{\alpha_n},\qquad
b_n=\frac{\beta_n^2-\rho A\omega_n^2/(\kappa GA)}{\beta_n},
\end{aligned}
$$

$$
\begin{bmatrix}\alpha_n^2\\\beta_n^2\end{bmatrix}
=\frac{1}{2}\left(\sqrt{D_n^2+\frac{4m\omega_n^2}{EI}
\left(1-\frac{\rho I\omega_n^2}{\kappa GA}\right)}\ \pm D_n\right),\qquad
D_n=\omega_n^2\left(\frac{\rho I}{EI}+\frac{\rho A}{\kappa GA}\right).
$$

> [!NOTE] 校对说明：
> 核查原始 Markdown 第 125 行式 (9) 与第 141 行式 (12) 发现两处原文排印笔误，已按 Timoshenko 力学方程与固端边界核正：
> 1. 式 (9) 末项原文印为 $\frac{\rho I}{\kappa G}u_{tttt}$（遗漏一个密度因子 $\rho$）；结合量纲核对（$[\frac{\rho^2 I}{\kappa G}u_{tttt}]=\text{N/m}$）及原文式 (14) 中 $m\cdot\frac{\rho I}{\kappa GA}=\frac{\rho^2 I}{\kappa G}$，确认为 $\frac{\rho^2 I}{\kappa G}u_{tttt}$。
> 2. 式 (12) 第一括号原文印为 $a_n\sinh\alpha_n z+b_n\cos\beta_n z$，代入固端 $z=0$ 会遗留非零转角 $C_1 b_n$；由式 (11) 对 $-\cos\beta_n z$ 耦合求导且满足 $\Phi_{b,n}'(0)=0$，该项应为 $b_n\sin\beta_n z$。

将一阶位移与弯曲转角振型代入量测模型，可得一阶模态校正系数与临界频率 $f_c$（式 17–21）：

$$
k(z)=\frac{\theta_{\mathrm{true},1}}{\theta_{m,1}}
=\frac{\Phi_{b,1}'(z)}{\Phi_{b,1}'(z)-(2\pi f)^2\Phi_{w,1}(z)/g},
\qquad f_c=\frac{1}{2\pi}\sqrt{\frac{g\Phi_{b,1}'(z)}{\Phi_{w,1}(z)}} .
$$

引入无量纲弯剪刚度比 $\gamma=H^{-1}\sqrt{EI/(\kappa GA)}$ 与剪切位移占比 $\eta(z)=\Phi_s(z)/\Phi_w(z)$。当振动频率 $f$ 逼近 $f_c$ 时分母趋零（出现转角与惯性抵消区）；当 $f>f_c$（高层建筑常见共振频段 $>0.1\ \text{Hz}$）时，$k(z)<0$，原始读数与真实转角**反相**。图 2 参数分析表明：在 $f>0.1\ \text{Hz}$ 时，弯剪模型与纯弯 EB 模型的校正系数比值 $k_\eta(H)/k_{\eta=0}(H)$ 近似随 $\eta(H)$ 呈斜率约为 $-1$ 的线性下降（当 $\eta(H)=0.2$ 时比值约为 0.8），故对于大高宽比弯曲主导建筑（$\eta(H)<0.2$）可用 EB 振型近似，而剪切主导结构则存在显著系统偏差。

### 3.3 稀疏通道空间校正系数识别与双路径一致优化

针对含加强层（伸臂桁架/腰桁架）导致的刚度突变，原文给出按加强层位置 $z_0=0,\dots,z_p=H$ 划段的局部多项式转角拟合形式（式 22）：

$$
S_q(z)=p_{1,q}+p_{2,q}(z-z_{q-1})+p_{3,q}(z-z_{q-1})^2+\dots+p_{\nu,q}(z-z_{q-1})^{\nu-1},\qquad z\in[z_{q-1},z_q],
$$

并要求分段接口处位移连续。

> [!NOTE] 校对说明：
> 原始 Markdown 第 228–231 行式 (22) 将总段数 $p$ 误写作当前段索引（印作 $z-z_{p-1}$ 及 $z\in[z_{p-1},z_p]$）。结合上下文定义（$q=1,2,\dots,p$ 为当前段号，$z_0=0, z_p=H$），此处已将局部展开基准与区间下标统一校核为 $q$。

由于分段多项式需密集布点，本文面向稀疏传感器提出**频带互谱 + 双路径位移一致优化**策略（式 23–34）：
1. **分带识别混合振型**：采用 Butterworth 带通滤波器分离各阶模态子带，选定参考通道 $r$，在峰值频率 $f_i$ 处通过互功率谱与自功率谱之比估计实测混合振型 $\widehat\Phi_{\mathrm{mix},i}$；
2. **双参数化空间校正系数**：引入屋顶校正系数 $k(H)$ 与基础转动修正参数 $\beta$，将各测点 $k(z)$ 统一参数化，进而解耦真实转角与水平加速度：

$$
\widehat\Phi_{\mathrm{mix},i}=\frac{\widehat S_{yr}(f_i)}{\widehat S_{y_ry_r}(f_i)},\qquad
k(z)=k(H)\frac{\Phi_b'(z)+\beta}{\Phi_b'(H)+\beta}
\frac{\widehat\Phi_{\mathrm{mix}}(H)}{\widehat\Phi_{\mathrm{mix}}(z)} ,
$$

$$
\widehat\theta_{\mathrm{true}}=k(z)\theta_m,\qquad
\widehat\theta_a=(1-k(z))\theta_m,\qquad
\widehat{\ddot u}\approx g\widehat\theta_a .
$$

3. **双路径位移一致性优化**：一方面将解耦转角最小二乘投影至弯曲转角基函数后沿高度空间积分得 $\widehat u_{\mathrm{ro}}(z,t)$；另一方面将解耦水平加速度在时间域双积分得 $\widehat u_{\mathrm{acc}}(z,t)$。利用粒子群优化（PSO）最小化两者在测点上的平均范数残差（注意式 34 目标函数取范数而非平方范数）：

$$
\begin{aligned}
\widehat c(t)&=\arg\min_c\|\widehat\theta_{\mathrm{true}}(z,t)-\Phi_b'(z)c(t)\|_2^2,\\
\widehat u_{\mathrm{ro}}(z,t)&=\widehat c(t)\int_0^z\Phi_b'(\xi)\,d\xi,\qquad
\widehat u_{\mathrm{acc}}(z,t)=\int_0^t\!\int_0^\tau \widehat{\ddot u}(z,s)\,ds\,d\tau,\\
(\widehat k(H),\widehat\beta)&=\arg\min_{k,\beta}
\frac{1}{Tm}\sum_{z=1}^m\sum_{t=0}^T
\|\widehat u_{\mathrm{ro}}(z,t)-\widehat u_{\mathrm{acc}}(z,t)\|.
\end{aligned}
$$

## 4. 关键假设与局限性

- **频带可分性与抵消区奇异性**：依赖 Butterworth 带通有效分离模态，对密集模态或强耦合模态区分能力有限；同时，当某测点高度接近临界抵消区（$\widehat\Phi_{\mathrm{mix}}(z)\to 0$）时，式 (25) 分母趋近于零会剧烈放大测量噪声。
- **弯曲主导假设的物理边界**：转角沿高度积分仅还原弯曲位移分量，而加速度双积分对应总位移（弯曲+剪切）。随着结构剪切位移占比 $\eta(z)$ 增大，即便零噪声条件下两条路径之间也存在固有系统偏差，因此该一致性约束主要适用于弯曲主导高层建筑。
- **振型时不变与离线窗口限制**：基底修正 $\beta$ 与分段形状虽可缓解部分建模误差，但无法覆盖强震损伤后的振型演化；此外，互谱估计与 PSO 优化均需完整时间窗数据，原文未讨论逐点在线实时实现的延迟问题（§5）。

## 5. 实验验证与基准结果

- **悬臂铝柱振动台试验**：沿高布置 5 支 100 Hz 倾角仪、18 枚应变片，并采用 NDI 光学双靶标测得真实转角参考 $\theta_r=(\nu_R-\nu_L)/b$（式 35）。共开展 3 条地震波、15 组工况测试。工况 1（3–5 Hz 主频带）经 PSO 辨识得 $k(H)=-0.0088$、$\beta=0.350$（与网格搜索及贝叶斯推断结果高度一致），屋顶倾角峰值由原始 0.145 rad 修正至 $1.15\times 10^{-3}$ rad（行 392、409）。
  - **表 2 位移重构 NRMSE（1.8 m 屋顶 / 0.4 m 下部）**：本文方法 **2.03% / 3.87%**；加速度双积分 1.93% / 4.55%；振型法 2.09% / 4.71%；直接积分原始倾角高达 **1207.23% / 567.76%**（屋顶处纯加速度双积分略优）。图 12 显示全部 15 组工况的位移与转角 NRMSE 均低于 0.04。
- **632 m 超高层实测（台风“梅花”）**：筛选 7 支 100 Hz 倾角仪参与频谱分析，1 Hz GPS 作为验证真值。若直接将原始屋顶倾角代入经验公式 $\hat u_{\mathrm{roof}}=2\theta_{\mathrm{roof}}H/3$（式 36），会错误推算出 3.37 m 的虚假位移；经本文校正后，第 132 层动态位移峰值重构为 **262.30 mm**（GPS 实测 **277.66 mm**，$R^2=0.982$），叠加准静力分量即可还原全频带响应。此外，实测证实约 30 m 高度处存在转角与惯性抵消区，且二阶峰值约 6.3 mm 已逼近 GPS 测量精度下限（行 504–510、图 15、18–19）。
- **420.5 m 超高层实测（远场地震）**：布置 10 支倾角仪，主频 0.146 Hz，仅用第 10、86 层数据优化参数，其余楼层留作盲验。全楼双路径位移 NRMSE 均低于 0.05，最大 RMSE 出现在第 72 层（0.0069 m，图 23）。须客观指出，该项实测检验属于无独立位移真值（如 GPS）条件下的双路径内部一致性验证。
