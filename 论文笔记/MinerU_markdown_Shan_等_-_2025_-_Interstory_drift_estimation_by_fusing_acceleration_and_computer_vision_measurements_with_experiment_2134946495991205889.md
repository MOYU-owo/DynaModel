# 低帧率视频与加速度融合，如何保留残余层间位移？

Shan、Zhang、Zhang（2025） · [原文](../论文/MinerU_markdown_Shan_等_-_2025_-_Interstory_drift_estimation_by_fusing_acceleration_and_computer_vision_measurements_with_experiment_2134946495991205889.md) · [横向对比](00_横向对比总表.md)

> *Interstory drift estimation by fusing acceleration and computer vision measurements with experiment validation*  
> 视觉量测补足慢变与永久偏移，加速度补足两帧之间的快速变化。倾角有两个不同用途，分别校正相机姿态与扣除下层刚体转动。

## 核心问题与适用场景

风致响应含超低频成分，震后又可能有残余变形。加速度双积分的高通校正常会削弱这两部分，低帧率视频则可能漏峰。作者针对能在相邻楼板间跟踪目标的单层测段，融合两类数据，并在剪弯耦合下估计与本层变形有关的“有害”层间位移（§2.1、图 1–3）。

## 输入与输出定义

- 高频输入 $a$ 来自上下楼板水平加速度的相对运动。低频观测 $z$ 来自相机跟踪标记并换算到工程单位的层间位移。先插值到共同时间格，用双积分位移与视觉位移的互相关峰确定时差（行 70–81、438）。
- 状态 $X_k=[x_k,\dot x_k]^T$ 为层间位移和速度。输出包括融合名义位移 $\Delta u_{if}$ 和扣除下层转动的 $\Delta\widetilde u_i$，二者均是长度量。
- 剪弯工况另测相机所在楼板倾角 $\alpha$ 与柱底转角 $\theta_{i-1}$。试验中 M1、M2 分别测楼板和柱，NDI 位移仅供验证。

## 核心方法与数学建模

**多速率滤波**（式 1–7、10–12）。记 $d=\Delta t_a$，位移采样间隔为 $d$ 的整数倍。省略估计量上的帽号。

$$
X_k=AX_{k-1}+Ba_{k-1}+Bw_{k-1},\quad z_k=HX_k+\nu_k,
\quad A=\begin{bmatrix}1&d\\0&1\end{bmatrix},\
B=\begin{bmatrix}d^2/2\\d\end{bmatrix},\ H=[1\ \ 0].
$$

$$
Q=q\begin{bmatrix}d^3/3&d^2/2\\d^2/2&d\end{bmatrix},\qquad R=r/d .
$$

$q,r$ 分别表征加速度与位移噪声方差。预测及有视觉观测时的更新为

$$
\begin{aligned}
X_k^-&=AX_{k-1}^++Ba_{k-1},&P_k^-&=AP_{k-1}^+A^T+qBB^T,\\
K_k&=P_k^-H^T(HP_k^-H^T+R)^{-1},\\
X_k^+&=X_k^-+K_k(z_k-HX_k^-),&P_k^+&=(I-K_kH)P_k^- .
\end{aligned}
$$

**复现时必须核对的三处**（行 102–162）。式 5 的 $Q$ 与式 7 的 $qBB^T$ 形式不同。仅有加速度时式 8–9 转写为 $X_k^-=X_{k-1}^+,\ P_k^-=P_{k-1}^+$，与式 6–7 的传播关系冲突。作者再从 $N-1$ 到 0 做 RTS 后向平滑，式 13 在 Markdown 中显示为

$$
\widehat X(k\mid N)=\widehat X_{k-1}^+
+P_{k-1}^+ A^T P_k^-
[\widehat X(k+1\mid N)-\widehat X_{k-1}^+] .
$$

式 8–9、13 的时标和式 13 增益中的逆运算存疑。[公式解析残缺，需回看原PDF] 上式仅记录所见，不能作为已核准的实现式。

**噪声辨识**（式 14–16）。用小波变换、阈值处理、逆变换分离信号，利用残差估计噪声方差。

$$
u=W(Z),\quad\tilde u=D(u,th),\quad\tilde z=W^{-1}(\tilde u),\quad
t_i(k+1)=t_i(k)-\mu_i\Delta t_i(k),
$$
$$
\eta_s(z,t)=
\begin{cases}
0,&|z|<t,\\
\operatorname{sgn}(z)\left(|z|-\dfrac{t}{1+\alpha(|z|-t)}\right),&|z|\ge t .
\end{cases}
$$

此处 $\alpha$ 为阈值调节参数。下面的 $\alpha$ 表示相机转角。

**两次几何修正**（式 17–18）。先从视觉表观位移 $\Delta$ 去除相机转动，再融合加速度，最后扣除柱底随下层转动产生的位移。

$$
\Delta u_i=\Delta-\alpha h_i,\qquad
\Delta\widetilde u_i=\Delta u_{if}-\theta_{i-1}h_i .
$$

在作者的纯剪切示意下名义位移即有害位移。式 18 采用下端转角，不能用上端转角代换，也不能把该量直接视为 Timoshenko 梁某点的剪切角。

## 关键假设与局限性

无需结构刚度、质量或恢复力模型。依赖目标可见性、像素尺度、时钟对齐、小转角几何及白噪声近似。试验用刚性梁柱节点假设解释 M2。前向更新可递推，全文精度含依赖未来样本的 RTS。真实非线性建筑残余位移仍缺充分实测验证（行 452、547）。

## 实验验证与基准

式 19–20 令 $p(x)=\max_i|x_i|$，$\mathrm{APVE}=|p(\hat x)-p(x)|/p(x)$，$\mathrm{NRMSE}=\sqrt{\sum_i(\hat x_i-x_i)^2/n}/(\max x-\min x)$。

| 场景与参照 | 融合 NRMSE | 对照 NRMSE |
|---|---:|---:|
| 42 层 RC 剪力墙 OpenSees，Davenport 风，第 20 层，有限元真值（图 5） | 0.0222 | 双积分 0.2004 |
| 同楼 Chi-Chi 强非线性，第 6 层，200/20 Hz（图 8） | 0.0066 | 双积分 0.1249，峰值低估约 27.5% |
| 两层木框架振动台，Northridge 0.4 g，NDI 参照（表 3） | 0.0230 | 单视觉 0.0464 |
| 同试验 Northridge 0.8 g | 0.0225 | 单视觉 0.0203 |

- 参数试验另用 Imperial Valley 记录。采样率比至 100 时代表楼层 NRMSE 仍低于 1%。比值 10、20 dB 时第 42 层约 0.7%（图 10–11）。风算例行 261 写 10/1 Hz，行 360 却称比值为 5，须核对。
- 振动台加速度、倾角与 NDI 为 200 Hz，视频由 60 降至 10 Hz。三种地震波共六工况。表 3 工况 2、3 的融合 NRMSE 高于单视觉，且若干 APVE 带负号，与式 19 绝对值不符。图 16 中有害位移占比随 PGA 增大而降低，仅是该试件趋势。
