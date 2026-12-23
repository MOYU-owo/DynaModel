# 基于 Timoshenko 梁与异步多源融合的弯剪结构联合输入与状态估计（JISE）

Zhu, Hu, Xia, Zhu（文件名标年 2027） · [原文](../../论文/MinerU_markdown_Zhu_等_-_2027_-_Joint_input_and_state_estimation_for_shear-flexural_structures_based_on_timoshenko_beam_theory_and_a_2134946495991205891.md) · [横向对比](00_横向对比总表.md)

> **核心直觉**：针对弯剪结构外荷载未知、加速度与倾角异步采样且部分荷载处缺加速度计的痛点，本文以 Timoshenko 梁显式建模转角，结合 SVD 秩亏直通分解、异步 JISE 与 RTS 平滑，重构全场响应与等效力。

> *Joint input and state estimation for shear-flexural structures based on Timoshenko beam theory and asynchronous sensor data fusion: field application to a real high-rise building*  
> 对 DynaModel 最具价值的对照范式在于**固定同一套弯剪动力学真值，单独切换反演物理模型（Timoshenko vs Euler–Bernoulli）**；但移植使用时须严格区分本文式 (5) 假定的纯截面转角与受水平加速度惯性污染的摆式倾角原始读数。

## 1. 核心问题与适用场景

高层弯剪耦合建筑在服役期面临三大监测难题：环境激励（风荷载等）未知、加速度计（高频）与倾角仪（低频）采样异步、以及部分预设荷载作用层未安装加速度计导致观测直通矩阵秩亏。本文采用 Timoshenko 梁显式保留独立截面转角自由度，构建支持秩亏直通与异步观测的**联合输入与状态估计（JISE）**框架，并结合固定区间 Rauch–Tung–Striebel（RTS）后向平滑抑制倾角采样间隙内的低频位移漂移。

## 2. 方法流程与输入输出定义

```mermaid
flowchart LR
    A["异步量测: 高频加速度 y_acc + 低频截面转角 y_inc"] --> B["Timoshenko 降阶模型 (OMA 更新各层 EI, GA)"]
    B --> C["按时间戳切换观测块 (仅加速度/仅倾角/双源堆叠)"]
    C --> D["直通矩阵 H_k 的 SVD 分解 (分离 d_1 与延迟项 d_2)"]
    D --> E["前向异步 JISE 递推估计状态 x 与等效力 d"]
    E --> F["固定区间 RTS 后向平滑 (借后续倾角校正低频漂移)"]
    F --> G["输出全楼位移、截面转角、加速度与等效力时程"]
```

- **先验模型与参数**：已知或需预先经运行模态分析（OMA）标定降阶矩阵 $M, C, K$、等效输入位置矩阵 $S_d$、传感器选择矩阵 $S_{\mathrm{acc}}, S_{\mathrm{inc}}$ 以及过程/量测噪声统计特征。**未知量是预设作用点上的荷载时程**，荷载作用位置须事先指定。
- **传感器输入与反演输出**：输入为带时间戳的平动加速度与截面转角（允许各自独立到达，无需插值或重采样）；输出为等效力时程 $d$ 以及全楼各节点的平动位移、截面转角、速度及重构加速度。
- **实楼验证分工**：深圳 15 层 Z 楼实测中，仅将第 15 层加速度与第 7、15 层倾角送入反演；第 4、7 层加速度及屋顶 GNSS 位移留作独立验证（行 582、640–642）。

## 3. 核心方法与数学建模

### 3.1 显式转角状态空间与异步观测方程

将平动位移 $w$ 与独立截面转角 $\theta$ 合并为广义位移 $q=[w^T,\theta^T]^T$，状态向量 $x=[q^T,\dot q^T]^T$，连续与离散状态空间方程为（式 1–8、19–21）：

$$
M\ddot q+C\dot q+Kq=S_d d,\qquad
\dot x=\underbrace{\begin{bmatrix}0&I\\-M^{-1}K&-M^{-1}C\end{bmatrix}}_{A_c}x+
\underbrace{\begin{bmatrix}0\\M^{-1}S_d\end{bmatrix}}_{G_c}d ,
$$

$$
\begin{bmatrix}y_{\mathrm{inc}}\\y_{\mathrm{acc}}\end{bmatrix}
=\underbrace{\begin{bmatrix}S_{\mathrm{inc}}&0\\-S_{\mathrm{acc}}M^{-1}K&-S_{\mathrm{acc}}M^{-1}C\end{bmatrix}}_{C_c}x
+\underbrace{\begin{bmatrix}0\\S_{\mathrm{acc}}M^{-1}S_d\end{bmatrix}}_{H_c}d ,
$$

$$
x_{k+1}=A_k x_k+G_k d_k+\omega_k,\qquad
y_k=C_k x_k+H_k d_k+v_k .
$$

系统噪声 $\omega_k$ 与量测噪声 $v_k$ 满足零均值白噪声假定，协方差分别为 $\mathbb{E}[\omega_p\omega_q^T]=Q_k\delta_{pq}$ 与 $\mathbb{E}[v_p v_q^T]=R_k\delta_{pq}$。在异步融合的每一时间步 $k$，算法依到达数据动态切换观测块：仅有加速度时取下块（式 19），仅有倾角时取上块且直通阵为零（式 20），双源同步到达时垂直堆叠（式 21），全程避免信号插值失真。

> [!NOTE] 校对说明：
> 原始 MinerU Markdown 第 110 行（式 8 下方）因 OCR 错乱将 $\omega_k$ 识别为 $\delta_u\delta_k$、$v_p v_q^T$ 识别为 $u_p u_q^T$、$Q\delta_{pq}$ 识别为 $\mathbf{0}\delta_{pq}$。核查原文第 247 行明确叙述“measurement noise covariance matrix $\mathbf R_k$ represents the sensor noise level, while the system noise term $\mathbf Q_k$ refers to the system uncertainty”，已在此处准确恢复标准符号。

### 3.2 秩亏直通矩阵 SVD 分解与前向 JISE 递推

传统 GDF-II 类 JISE 算法要求输入直通矩阵 $H_k$ 列满秩（即所有未知荷载处皆需布设加速度计）。针对秩亏场景，对 $H_k$ 执行奇异值分解（$\Sigma_k$ 仅保留非零奇异值），将未知输入正交分解为直通可见分量 $d_{1,k}$（当步即时估计）与不可见分量 $d_{2,k}$（延迟一步估计）（式 9–18）：

$$
\begin{aligned}
H_k&=[U_{1,k}\ \ U_{2,k}]
\begin{bmatrix}\Sigma_k&0\\0&0\end{bmatrix}
[V_{1,k}\ \ V_{2,k}]^T,\qquad G_{i,k}=G_k V_{i,k},\\
d_k&=V_{1,k}d_{1,k}+V_{2,k}d_{2,k},\\
z_{1,k}&=C_{1,k}x_k+\Sigma_k d_{1,k}+v_{1,k},\qquad
z_{2,k}=C_{2,k}x_k+v_{2,k}.
\end{aligned}
$$

按计算依赖顺序排列前向递推步骤（保留原时标）：

$$
\begin{aligned}
\hat x_{k|k-1}&=A_{k-1}\hat x_{k-1|k-1}+G_{1,k-1}\hat d_{1,k-1},\\
\hat d_{2,k-1}&=M_{2,k}(z_{2,k}-C_{2,k}\hat x_{k|k-1}),\\
\hat d_{k-1}&=V_{1,k-1}\hat d_{1,k-1}+V_{2,k-1}\hat d_{2,k-1},\\
\hat x^*_{k|k}&=\hat x_{k|k-1}+G_{2,k-1}\hat d_{2,k-1},\\
\hat x_{k|k}&=\hat x^*_{k|k}+\widetilde L_k(z_{2,k}-C_{2,k}\hat x^*_{k|k}),\\
\hat d_{1,k}&=M_{1,k}(z_{1,k}-C_{1,k}\hat x_{k|k}).
\end{aligned}
$$

需注意正文仅给出了增益矩阵 $M_{1,k}, M_{2,k}, \widetilde L_k$ 的递推调用形式而未展开其最小方差增益推导，且直通矩阵可作 SVD 分解并不等价于任意稀疏布点皆满足系统全局可观性与输入可辨识性。

### 3.3 未知输入固定区间 RTS 后向平滑

为借用后续到达的低频倾角观测抑制前向纯加速度积分区间的低频漂移，采用未知输入条件下的固定区间 RTS 后向平滑（式 22–23）：

$$
\begin{bmatrix}\hat x_{b,k}\\\hat d_{b,k}\end{bmatrix}
=\begin{bmatrix}\hat x_{k|k}\\\hat d_k\end{bmatrix}
+J_k\left(\hat x_{b,k+1}-\hat x_{k+1|k}\right),
$$

$$
J_k=\begin{bmatrix}
P^x_{k|k}A_k^T+P_k^{xd}G_k^T\\
P_k^{dx}A_k^T+P_k^d G_k^T
\end{bmatrix}\left(\widetilde P^x_{k+1}\right)^{-1}.
$$

> [!NOTE] 校对说明：
> 原始 MinerU Markdown 第 221 行式 (22) 将增益 $J_k$ 左侧误识别为 $2\times 2$ 分块矩阵（以列分隔符 `&` 替代了加号 `+`），导致宽度变为两倍状态维度而无法右乘 $(\widetilde P^x_{k+1})^{-1}\in\mathbb R^{n_x\times n_x}$。按未知输入 RTS 平滑理论，联合向量 $[x_k^T, d_k^T]^T$ 与一步预测状态 $x_{k+1}=A_k x_k+G_k d_k+\omega_k$ 之间的互协方差确为两行单列的加和块阵 $\begin{bmatrix}P^x_{k|k}A_k^T+P_k^{xd}G_k^T \\ P_k^{dx}A_k^T+P_k^d G_k^T\end{bmatrix}\in\mathbb R^{(n_x+n_d)\times n_x}$，此处已依据维度一致性与协方差定义补全。

### 3.4 Timoshenko 梁单元与实楼降阶模型（ROM）更新

在附录 A 数值算例中，梁单元节点自由度按 $q^e=[w_e,\theta_e,w_{e+1},\theta_{e+1}]^T$ 排列（与式 1 全局分组次序不同，编程组装与观测选择须统一排列），剪切系数 $\Phi=12EI/(\kappa AGL^2)$（式 38–41）：

$$
k^e=\frac{EI}{(1+\Phi)L^3}
\begin{bmatrix}
12&6L&-12&6L\\
6L&(4+\Phi)L^2&-6L&(2-\Phi)L^2\\
-12&-6L&12&-6L\\
6L&(2-\Phi)L^2&-6L&(4+\Phi)L^2
\end{bmatrix},\qquad
m^e=\frac{\rho L}{6}\begin{bmatrix}
2A&0&A&0\\0&2I&0&I\\A&0&2A&0\\0&I&0&2I
\end{bmatrix},
$$

$$
K^{\mathrm{full}}=\sum_e L_e^T k_e L_e,\qquad M^{\mathrm{full}}=\sum_e L_e^T m_e L_e .
$$

阻尼采用 Rayleigh 阻尼 $C=\alpha M+\beta K$，令前两阶阻尼比 $\xi_1=\xi_2=2\%$（式 42–45）：

$$
\alpha=2\omega_1\omega_2\frac{\omega_2\xi_1-\omega_1\xi_2}{\omega_2^2-\omega_1^2},\qquad
\beta=2\frac{\omega_2\xi_2-\omega_1\xi_1}{\omega_2^2-\omega_1^2}.
$$

> [!NOTE] 校对说明：
> 原始 Markdown 第 754 行式 (45) 排印为 $\beta=2\frac{\omega_1\xi_2-\omega_2\xi_1}{\omega_1^2-\omega_2^2}$。在本文算例等阻尼条件（$\xi_1=\xi_2=2\%$）下，该式分子分母同时反向恰好抵消为正确的正值 $\beta=\frac{2\xi}{\omega_1+\omega_2}$；但在一般不等阻尼（$\xi_1\neq\xi_2$）情形下，其分子下标与标准 Rayleigh 阻尼解存在倒置错误，此处已按标准 Rayleigh 公式 $\beta=2\frac{\omega_2\xi_2-\omega_1\xi_1}{\omega_2^2-\omega_1^2}$ 校核给出。

**实楼降阶与模型更新（式 26–37）**：针对深圳 15 层 Z 楼，质量阵固定为集中楼层平动质量与面内转动惯量对角阵 $\mathbf M_{\mathrm{ROM}}=\operatorname{diag}(m_1,J_1,\dots,m_N,J_N)$。初始刚度由精细有限元逐层固结下层并在上层施加单位水平力求得——分别释放上层转角得 $\delta_i^f$、约束上层转角得 $\delta_i^g$（统一层高记为 $L_i$）：

$$
\begin{aligned}
\delta_i^f&=\frac{L_i^3}{3(EI)_i}+\frac{L_i}{(GA)_i},&
\delta_i^g&=\frac{L_i^3}{12(EI)_i}+\frac{L_i}{(GA)_i},\\
(EI)_i^0&=\frac{L_i^3}{4(\delta_i^f-\delta_i^g)},&
(GA)_i^0&=\frac{L_i}{\delta_i^g-L_i^3/[12(EI)_i^0]} .
\end{aligned}
$$

随后利用现场实测前三阶 X 向 OMA 模态，通过 200 粒子 PSO 优化更新各层参数 $\boldsymbol\theta=[(EI)_1,\dots,(EI)_N,(GA)_1,\dots,(GA)_N]^T$（1–3 层限初值 $\pm 2\%$，其余层限 $\pm 10\%$，$\alpha=0.5$）：

$$
\min_{\boldsymbol\theta}\frac{1}{n_m}\sum_{r=1}^{n_m}
\left[\alpha\frac{f_r^{\mathrm{ROM}}(\boldsymbol\theta)-f_r^{\mathrm{OMA}}}{f_r^{\mathrm{OMA}}}
+(1-\alpha)(1-\mathrm{MAC}_r)\right],
$$

其中 $\mathrm{MAC}=(a^T b)^2/[(a^T a)(b^T b)]$。需提醒的是，原文式 (37) 频率相对误差项未取绝对值或平方，工程复现时宜改为绝对值/平方形式以防正负频差相互抵消。

## 4. 关键假设与局限性

- **线性时不变与单向平面假定**：方法假定分析时段内 $M,C,K$ 时不变，主要适用于运营期风振或中小震响应；对强震屈服、刚度退化或显著三维双向扭转耦合结构需扩展为非线性或三维模型。
- **理想纯转角观测假定**：式 (5) 将倾角仪读数直接建模为纯截面转角 $S_{\mathrm{inc}}q$，未显式纳入重力摆式倾角仪在高频动力下混入的水平惯性加速度项 $\ddot u/g$，这是工程实测中高频频带融合时必须警惕的物理简化。
- **噪声定标与平滑延迟**：数值与现场算例均叙述按动态响应标准差的 5% 设置噪声协方差矩阵，标准差与方差（平方）之间的具体换算细节在原文中略显含糊。前向 JISE 支持在线递推，而 RTS 平滑引入固定区间延迟；§4.4 仅提及在普通 CPU 的 MATLAB 环境下运行，未报告单步耗时。

## 5. 实验验证与基准结果

文章以真值极差归一化均方根误差（NRMSE，式 24–25）作为统一评价指标：

- **短粗 Timoshenko 钢悬臂数值基准**：梁长 0.5 m、截面 $0.2\ \text{m}\times 0.2\ \text{m}$（长细比 2.5，剪切参数 0.5），划分为 10 单元。在单元 5、10 分别施加幅值 10 kN、频带 0.01–5 Hz 与 0.1–10 Hz 的未知随机力，并在两处同步布置 100 Hz 加速度计与 2 Hz 倾角仪。在无传感器的第 9 单元处，RTS 平滑将位移 NRMSE 从 **17.1%** 降至 **6.22%**，转角 NRMSE 为 **5.64%**；两处未知荷载反演 NRMSE 分别为 **5.25%** 与 **3.04%**（行 238–294）。
- **结构模型失配敏感性对照**：保持 Timoshenko 梁生成的弯剪真值不变，分别以 Timoshenko 梁与 Euler–Bernoulli 梁作为反演模型，全楼平均加速度 NRMSE 分别为 **~5.0%** 与 **101.9%**，第 10 单元荷载 NRMSE 分别为 **3.0%** 与 **24.22%**（Rayleigh 梁仅参与模态频率对比，图 6–8）。需注意该短粗梁属极端强剪切算例，不可直接外推为所有细长高层的误差排序。
- **深圳 15 层 Z 楼实测验证**：OMA 模型更新后，前三阶频率最大相对误差降至 **3.24%**（一至三阶依次为 0.12%、0.92%、3.24%），MAC 最低为 **0.938**（表 2），Timoshenko 降阶模型目标函数值达 $10^{-5}$ 量级（远优于纯剪切与 EB 模型的 $10^{-1}$）。在仅使用 15F 加速度与 7F、15F 倾角的异步反演中，分别以 50 Hz（15F）与 0.125 Hz（7F）恢复等效力；屋顶 30 min 平均位移估计为 **2.079 mm**，与屋顶 GNSS 实测 **2.145 mm** 仅差 **3.08%**（考虑到两测点不共址本身带来约 2.8% 的空间差异，该结果主要验证准静态趋势一致性，且现场缺乏独立荷载真值；行 598–646）。
