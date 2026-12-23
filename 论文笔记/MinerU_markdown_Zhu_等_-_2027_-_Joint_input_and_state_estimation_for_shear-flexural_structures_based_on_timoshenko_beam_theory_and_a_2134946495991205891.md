# 异步加速度与截面转角怎样联合反演未知荷载和结构状态？

Zhu、Hu、Xia、Zhu（文件名标年 2027） · [原文](../论文/MinerU_markdown_Zhu_等_-_2027_-_Joint_input_and_state_estimation_for_shear-flexural_structures_based_on_timoshenko_beam_theory_and_a_2134946495991205891.md) · [横向对比](00_横向对比总表.md)

> *Joint input and state estimation for shear-flexural structures based on Timoshenko beam theory and asynchronous sensor data fusion: field application to a real high-rise building*  
> 对 DynaModel 最有价值的对照是保持同一套剪弯真值，单独改变反演模型。还要区分论文式 5 假设的截面转角和受水平加速度污染的原始摆式倾角。

## 核心问题与适用场景

剪弯耦合建筑的环境输入未知，加速度高频、倾角低频且异步，部分荷载位置没有加速度计。作者以 Timoshenko 梁显式保留转角，通过联合输入与状态估计（JISE）恢复未测层响应，并用后向平滑抑制两次倾角量测之间的漂移。

## 输入与输出定义

- 已知或须先标定 $M,C,K$、等效输入位置矩阵 $S_d$、量测选择矩阵 $S_{\mathrm{acc}},S_{\mathrm{inc}}$ 和噪声统计。**未知的是选定位置上的力时程**，位置本身预设。
- 输入为有时间戳的平动加速度和截面转角，可各自独立到达。输出是等效力 $d$、全场位移、转角、相应速度与恢复的加速度。
- 现场仅第 15 层加速度进入反演，第 7、15 层供倾角。第 4、7 层加速度与屋顶 GNSS 用于验证（行 582、640–642）。

## 核心方法与数学建模

### 状态和观测（式 1–8、19–21）

$$
q=[w^T,\theta^T]^T,\quad M\ddot q+C\dot q+Kq=S_dd,\quad
x=[q^T,\dot q^T]^T,\qquad
\dot x=\underbrace{\begin{bmatrix}0&I\\-M^{-1}K&-M^{-1}C\end{bmatrix}}_{A_c}x+
\underbrace{\begin{bmatrix}0\\M^{-1}S_d\end{bmatrix}}_{G_c}d .
$$

$$
\begin{bmatrix}y_{\mathrm{inc}}\\y_{\mathrm{acc}}\end{bmatrix}
=\underbrace{\begin{bmatrix}S_{\mathrm{inc}}&0\\-S_{\mathrm{acc}}M^{-1}K&-S_{\mathrm{acc}}M^{-1}C\end{bmatrix}}_{C_c}x
+\underbrace{\begin{bmatrix}0\\S_{\mathrm{acc}}M^{-1}S_d\end{bmatrix}}_{H_c}d .
$$

$$
x_{k+1}=A_kx_k+G_kd_k+\omega_k,\qquad
y_k=C_kx_k+H_kd_k+v_k .
$$

仅加速度时取下块，仅倾角时取上块且无直通项，两者同时有则堆叠，不插值或重采样。式 8 后行 110 噪声协方差符号错乱，行 247 将 $R_k,Q_k$ 分别解释为传感器和系统不确定性。[公式解析残缺，需回看原PDF]

### 秩亏直通矩阵与前向递推（式 9–18）

对 $H_k$ 做 SVD，$\Sigma_k$ 只含非零奇异值。直通可见分量当步估，另一分量延迟估计。

$$
\begin{aligned}
H_k&=[U_{1,k}\ U_{2,k}]
\begin{bmatrix}\Sigma_k&0\\0&0\end{bmatrix}
[V_{1,k}\ V_{2,k}]^T,\quad G_{i,k}=G_kV_{i,k},\\
d_k&=V_{1,k}d_{1,k}+V_{2,k}d_{2,k},\\
z_{1,k}&=C_{1,k}x_k+\Sigma_kd_{1,k}+v_{1,k},\qquad
z_{2,k}=C_{2,k}x_k+v_{2,k}.
\end{aligned}
$$

按依赖顺序重排前向式，不变更时标。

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

正文将 $M_1,M_2,\widetilde L$ 称为估计增益，未在这组式子中展开求法。不能从直通矩阵可分解推断任意布点均可辨识。

### 固定区间 RTS（式 22–23）

$$
\begin{bmatrix}\hat x_{b,k}\\\hat d_{b,k}\end{bmatrix}
=\begin{bmatrix}\hat x_{k|k}\\\hat d_k\end{bmatrix}
+J_k(\hat x_{b,k+1}-\hat x_{k+1|k}).
$$

行 221 式 22 转写为
$$
J_k=\begin{bmatrix}
P^x_{k|k}A_k^T&P_k^{xd}G_k^T\\
P_k^{dx}A_k^T&P_k^dG_k^T
\end{bmatrix}(\widetilde P^x_{k+1})^{-1}.
$$
左侧块阵按当前排版有两列状态宽度，无法直接右乘单个预测状态协方差逆阵。[公式解析残缺，需回看原PDF] 不自行合并分块。平滑借用后续倾角，改善此前低频漂移。

### 梁单元与实楼降阶（附录 A，式 26–37、38–46）

数值梁按 $q^e=[w_e,\theta_e,w_{e+1},\theta_{e+1}]^T$，$\Phi=12EI/(\kappa AGL^2)$。与式 1 的分组次序不同，组装和观测要使用同一排列。

$$
k^e=\frac{EI}{(1+\Phi)L^3}
\begin{bmatrix}
12&6L&-12&6L\\
6L&(4+\Phi)L^2&-6L&(2-\Phi)L^2\\
-12&-6L&12&-6L\\
6L&(2-\Phi)L^2&-6L&(4+\Phi)L^2
\end{bmatrix}.
$$

式 40 的等价合写为
$$
m^e=\frac{\rho L}{6}\begin{bmatrix}
2A&0&A&0\\0&2I&0&I\\A&0&2A&0\\0&I&0&2I
\end{bmatrix},\quad
K^{\mathrm{full}}=\sum_e L_e^Tk_eL_e,\quad M^{\mathrm{full}}=\sum_e L_e^Tm_eL_e .
$$

数值算例 $C=\alpha M+\beta K$，前两阶阻尼比 2%。式 45 的 $\beta$ 分母为 $\omega_1^2-\omega_2^2$，与式 44 的频率顺序相反，等阻尼时符号可疑。[公式解析残缺，需回看原PDF]

实楼改用固定的 $\operatorname{diag}(m_1,J_1,\dots,m_N,J_N)$。逐层固结下层，在上层施加单位水平力，分别释放和约束上层转角。统一式 29–32 的层高为 $L_i$。

$$
\begin{aligned}
\delta_i^f&=\frac{L_i^3}{3(EI)_i}+\frac{L_i}{(GA)_i},&
\delta_i^g&=\frac{L_i^3}{12(EI)_i}+\frac{L_i}{(GA)_i},\\
(EI)_i^0&=\frac{L_i^3}{4(\delta_i^f-\delta_i^g)},&
(GA)_i^0&=\frac{L_i}{\delta_i^g-L_i^3/[12(EI)_i^0]} .
\end{aligned}
$$

对前三阶 X 向模态，用运行模态分析（OMA）校准。记实测与计算振型为 $a,b$，$\mathrm{MAC}=(a^Tb)^2/[(a^Ta)(b^Tb)]$。式 37 按原文保留有符号频差，未加绝对值或平方。

$$
\min_{\boldsymbol\theta}\frac1{n_m}\sum_{r=1}^{n_m}
\left[\alpha\frac{f_r^{\mathrm{ROM}}(\boldsymbol\theta)-f_r^{\mathrm{OMA}}}{f_r^{\mathrm{OMA}}}
+(1-\alpha)(1-\mathrm{MAC}_r)\right].
$$

此处 $\boldsymbol\theta$ 为各层 $EI,GA$ 参数，$\alpha=0.5$。200 粒子搜索，1–3 层限初值上下 2%，其余上下 10%。有符号频差可能相互抵消，复现宜核对原式。

## 关键假设与局限性

线性时不变、单方向，适合运行期或中小振动。扭转、局部模态、屈服退化须另外建模。式 5 直接用 $S_{\mathrm{inc}}q$，未描述动态摆式传感器的水平惯性偏转。数值及现场均提到按信号标准差的 5% 设置噪声，标准差和协方差的换算细节需核实。前向可在线，RTS 具有固定延迟。§4.4 报告普通 CPU 上 MATLAB 实现，未给每步耗时。

## 实验验证与基准

式 24–25 用真值极差归一化 RMSE。

- **数值**。0.5 m 短粗钢悬臂，截面 0.2 m × 0.2 m，10 单元。第 5、10 处各施加 10 kN 带限随机力（0.01–5、0.1–10 Hz），同时测 100 Hz 加速度、2 Hz 倾角。第 9 处无传感器，平滑使位移 NRMSE 从 17.1% 降至 6.22%，转角为 5.64%。两输入 NRMSE 报为 5.25%、3.04%（行 238–294）。
- **模型失配**。真值由 Timoshenko 梁生成。Timoshenko 与 Euler–Bernoulli 反演的全层平均加速度 NRMSE 约 5.0% 与 101.9%，第 10 处荷载为 3.0% 与 24.22%。Rayleigh 梁只参加频率对照（图 6–8）。这是强剪切算例，不能据此给所有建筑排序。
- **深圳 15 层 Z 楼**。更新后前三阶最大频差 3.24%，MAC 最低 0.938（表 2）。15 层等效力按 50 Hz、7 层按 0.125 Hz 恢复。屋顶 30 min 均位移估计 2.079 mm，GNSS 2.145 mm，相差 3.08%。测点不共址本身产生约 2.8% 差异，故仅支持准静态一致性，未获得现场荷载真值（行 598–646）。
