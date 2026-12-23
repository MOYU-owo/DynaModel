# 融合加速度与低帧率视觉量测的全频段层间位移及有害变形估计

Shan, Zhang, Zhang (2025) · [原文](../../论文/MinerU_markdown_Shan_等_-_2025_-_Interstory_drift_estimation_by_fusing_acceleration_and_computer_vision_measurements_with_experiment_2134946495991205889.md) · [横向对比](00_横向对比总表.md)

> **核心直觉**：针对加速度双积分丢失风致超低频与震后残余位移、低帧率视频易漏峰的痛点，本文以多速率卡尔曼滤波与 RTS 平滑融合两类数据，结合自适应小波噪声辨识与倾角几何修正，实现全频段有害层间位移估计。

> *Interstory drift estimation by fusing acceleration and computer vision measurements with experiment validation*  
> 视觉量测负责锚定慢变趋势与永久残余偏移，高频加速度负责补全视频帧间的瞬态峰值；倾角仪在本文中承担两项独立几何任务——分别用于消除相机自身转动误差与扣除下层刚体转动引起的“无害位移”。

## 1. 核心问题与适用场景

高层建筑在风荷载下包含显著的超低频准静力响应，在强震非线性变形后又会产生永久残余位移。传统的加速度双积分基线校正（高通滤波）会一并滤除这两类低频成分，而低帧率监控视频则容易遗漏高频动力峰值。针对相邻楼板间具备视觉通视条件的单层测段，本文提出无模型（model-free）的异构数据融合框架，并在弯剪耦合变形机制下进一步分离与结构损伤直接相关的“有害”层间位移（§2.1、图 1–3）。

## 2. 方法流程与输入输出定义

```mermaid
flowchart LR
    A["高频层间相对加速度 a + 低频视觉位移 Δ"] --> B["互相关时钟对齐 + 倾角 α 扣除相机转动"]
    B --> C["自适应小波去噪估计噪声方差 (q, r)"]
    C --> D["多速率卡尔曼滤波 + RTS 后向平滑"]
    D --> E["融合名义层间位移 Δu_if"]
    E --> F["扣除下层柱底转角 θ_{i-1}h_i 得有害层间位移 Δũ_i"]
```

- **异构输入与对齐**：高频输入 $a$ 取自上下相邻楼板（天棚与楼板）水平加速度之差；低频观测 $z$ 取自相机跟踪固定靶标并标定至工程单位的层间位移。针对两套采集系统时钟不同步的问题，先对两类信号插值至统一时间网格，再通过加速度双积分位移与视觉位移的互相关峰值确定时延并对齐（行 70–81、438）。
- **状态量与输出**：状态向量定义为单层相对层间位移与层间速度 $X_k=[x_k,\dot x_k]^T$；输出包括融合后的名义层间位移 $\Delta u_{if}$ 以及扣除下层刚体转动后的有害层间位移 $\Delta\widetilde u_i$（二者均为长度量）。
- **弯剪工况附加倾角输入**：另行量测相机所在楼板转角 $\alpha$ 与柱底转角 $\theta_{i-1}$。振动台试验中，倾角仪 M1、M2 分别监测楼板与柱底转角，NDI 光学位移追踪系统仅作为验证真值。

## 3. 核心方法与数学建模

### 3.1 多速率卡尔曼滤波与 RTS 后向平滑

记加速度采样间隔为 $d=\Delta t_a$，视觉位移采样间隔 $\Delta t_d$ 为 $d$ 的整数倍。省去估计量帽号，离散运动学状态空间方程与噪声协方差矩阵为（式 1–5）：

$$
X_k=AX_{k-1}+Ba_{k-1}+Bw_{k-1},\qquad z_k=HX_k+\nu_k,
$$

$$
A=\begin{bmatrix}1&d\\0&1\end{bmatrix},\qquad
B=\begin{bmatrix}d^2/2\\d\end{bmatrix},\qquad H=[1\ \ 0],
$$

$$
Q=q\begin{bmatrix}d^3/3&d^2/2\\d^2/2&d\end{bmatrix},\qquad R=\frac{r}{d},
$$

其中 $q,r$ 分别表征加速度与视觉位移的噪声方差。时间预测步与视觉量测到达时的观测更新步为（式 6–7、10–12）：

$$
\begin{aligned}
X_k^-&=AX_{k-1}^++Ba_{k-1},& P_k^-&=AP_{k-1}^+A^T+qBB^T,\\
K_k&=P_k^-H^T(HP_k^-H^T+R)^{-1},\\
X_k^+&=X_k^-+K_k(z_k-HX_k^-),& P_k^+&=(I-K_kH)P_k^- .
\end{aligned}
$$

为消除视觉帧间隙内纯积分漂移（尤其在采样率比值较大时），作者对 $[0, N]$ 区间进一步执行 Rauch–Tung–Striebel（RTS）后向平滑。原文 Markdown 中式 (8)–(9)（无视觉量测步）与式 (13)（RTS 平滑步）的排印如下（行 102–162）：

$$
\widehat{\boldsymbol{x}}_k^-=\widehat{\boldsymbol{x}}_{k-1}^+,\qquad \widehat{\boldsymbol{P}}_k^-=\widehat{\boldsymbol{P}}_{k-1}^+,
$$

$$
\widehat{\boldsymbol{X}}(k\mid N)=\widehat{\boldsymbol{X}}_{k-1}^+
+\boldsymbol{P}_{k-1}^+ \boldsymbol{A}^T \boldsymbol{P}_k^-
\left[\widehat{\boldsymbol{X}}(k+1\mid N)-\widehat{\boldsymbol{X}}_{k-1}^+\right],\qquad k=N-1,N-2,\dots,0 .
$$

> [!NOTE] 校对说明：
> 经逐行核查原始 MinerU Markdown（行 116–162），确认上述三处不自洽系**原论文排印错误**（非 OCR 缺失），工程复现时须按标准多速率滤波理论修正：
> 1. **过程噪声协方差一致性**：式 (5) 列出的是连续白噪声积分形式的 $Q$，而式 (7) 实际使用了与式 (1) 中 $Bw_{k-1}$ 对应的离散常值噪声形式 $qBB^T$，二者在编程实现中需保持统一。
> 2. **无视觉观测步的更新式 (8)–(9)**：当第 $k$ 步仅有加速度而无视觉帧时，应先按式 (6)–(7) 完成先验预测，再直接令后验等于先验（$\widehat{\boldsymbol{x}}_k^+=\widehat{\boldsymbol{x}}_k^-,\ \widehat{\boldsymbol{P}}_k^+=\widehat{\boldsymbol{P}}_k^-$），而非原文所印的冻结状态 $\widehat{\boldsymbol{x}}_k^-=\widehat{\boldsymbol{x}}_{k-1}^+$。
> 3. **RTS 平滑式 (13)**：原文存在时间下标偏移、缺失矩阵逆及创新项错写三处笔误，标准 RTS 后向递推应为 $\widehat{\boldsymbol{X}}(k\mid N)=\widehat{\boldsymbol{X}}_k^+ + \boldsymbol{G}_k\left[\widehat{\boldsymbol{X}}(k+1\mid N)-\widehat{\boldsymbol{X}}_{k+1}^-\right]$，其中平滑增益 $\boldsymbol{G}_k=\boldsymbol{P}_k^+\boldsymbol{A}^T(\boldsymbol{P}_{k+1}^-)^{-1}$。

### 3.2 自适应小波噪声方差辨识

针对现场监测难以获取静置标定数据以确定 $q, r$ 的问题，本文采用自适应阈值小波去噪分离信号与噪声残差，再由残差统计量反算滤波噪声方差（式 14–16）：

$$
u=W(Z),\qquad \tilde u=D(u,th),\qquad \tilde z=W^{-1}(\tilde u),\qquad
t_i(k+1)=t_i(k)-\mu_i\Delta t_i(k),
$$

$$
\eta_s(z,t)=
\begin{cases}
0,&|z|<t,\\
\operatorname{sgn}(z)\left(|z|-\dfrac{t}{1+\alpha(|z|-t)}\right),&|z|\ge t .
\end{cases}
$$

此处 $\alpha$ 为小波阈值调节因子（与下文几何修正中的相机转角 $\alpha$ 符号重用，注意区分）。

### 3.3 弯剪耦合下的两步倾角几何修正

当结构呈现弯剪耦合变形时，楼板与柱发生独立转动，相机与柱轴线不再保持正交。算法依次执行两步小转角几何修正（式 17–18）：先从视觉表观位移 $\Delta$ 中扣除相机随楼板转动引起的虚假侧移，得到名义视觉层间位移 $\Delta u_i$；完成与加速度的滤波融合得到 $\Delta u_{if}$ 后，再扣除下层柱底刚体转动产生的无害位移 $\theta_{i-1}h_i$，从而获得有害层间位移 $\Delta\widetilde u_i$：

$$
\Delta u_i=\Delta-\alpha h_i,\qquad
\Delta\widetilde u_i=\Delta u_{if}-\theta_{i-1}h_i .
$$

在纯剪切变形示意下名义位移即有害位移（$\Delta\widetilde u_i=\Delta u_i$）。需要明确的是，式 (18) 严格采用**下端转角** $\theta_{i-1}$，不可用上端转角代换，且 $\Delta\widetilde u_i/h_i$ 反映的是扣除下层刚体转动后的层间净变形角，不能直接等同于连续 Timoshenko 梁某截面的局部剪切角。

## 4. 关键假设与局限性

- **无物理模型依赖，但受传感与几何条件约束**：算法无需结构质量、刚度或非线性恢复力模型，对强非线性震害具有天然适应性；但其精度高度依赖视觉靶标可见性、像素标定精度、异构时钟对齐、小转角线性几何假定以及高斯白噪声近似。此外，试验中依赖刚性梁柱节点假定来解释柱端倾角仪 M2 的读数。
- **准实时性约束**：前向多速率卡尔曼滤波支持在线递推，但全文展示的高精度基准均依赖引入未来时刻信息的离线/窗口化 RTS 后向平滑。
- **强非线性实测验证尚缺**：永久残余位移的识别能力仅在 42 层 OpenSees 数值模型上得到验证，振动台木框架试验并未产生显著残余变形，真实强非线性建筑的残余位移实测仍有待检验（行 452、547）。

## 5. 实验验证与基准结果

文章采用绝对峰值误差（APVE）与归一化均方根误差（NRMSE）量化评估性能（式 19–20，记 $p(x)=\max_i|x_i|$）：

$$
\mathrm{APVE}=\left|\frac{p(\hat x)-p(x)}{p(x)}\right|,\qquad
\mathrm{NRMSE}=\frac{\sqrt{\frac{1}{n}\sum_{i=1}^n(\hat x_i-x_i)^2}}{\max x-\min x}.
$$

| 验证场景与基准参照 | 融合法 NRMSE | 基准对照 NRMSE |
|---|---:|---:|
| 42 层 RC 剪力墙 OpenSees，Davenport 风荷载，第 20 层，有限元真值（图 5） | 0.0222 | 加速度双积分 0.2004 |
| 同模型 Chi-Chi 强非线性地震（0.5 g），第 6 层，200/20 Hz（图 8） | 0.0066 | 加速度双积分 0.1249（峰值低估约 27.5%） |
| 两层木框架振动台，Northridge 0.4 g，NDI 光学真值（表 3 工况 1） | 0.0230 | 单纯视觉 0.0464 |
| 同振动台试验，Northridge 0.8 g（表 3 工况 3） | 0.0225 | 单纯视觉 0.0203 |

- **风振与参数鲁棒性**：风致响应中仅融合法成功保留了 0.009766 Hz 的准静力低频成分，30 个最大峰值回归 $R^2=0.995$。在 Imperial Valley（0.1 g）参数敏感性分析中，即使加速度与位移采样率比值高达 100（位移降至 2 Hz），代表楼层 NRMSE 仍低于 1%；在比值 10、信噪比降至 20 dB 时，第 42 层 NRMSE 约 0.7%（图 10–11）。需注意原文风振算例存在一处叙述矛盾：行 261 写采样率为 10 Hz / 1 Hz（比值 10），但行 360 却称风荷载工况比值为 5，引用时宜核查。
- **振动台实测表现与数据核查**：两层木框架（层高 2 m，一阶频率约 4.2 Hz）试验中，加速度、倾角与 NDI 采样率均为 200 Hz，视频由 60 Hz 降采样至 10 Hz，覆盖 Northridge、El Centro、Tohoku 共 6 个工况。表 3 显示工况 2（Northridge 0.6 g，融合 0.0235 vs 单视觉 0.0223）与工况 3（Northridge 0.8 g）的融合 NRMSE 略高于单视觉结果，且表 3 中若干 APVE 数值带负号（如 -0.0326、-0.1964），与式 (19) 的绝对值定义不符。图 16 表明该试件随着 PGA 增大，一层转角贡献上升导致二层有害层间位移占比呈下降趋势（该趋势系特定试件的弯剪响应特征）。
