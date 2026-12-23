# 从少量倾角通道恢复全楼转角与位移的时空图网络

Wang、Shan、Lu、Zhang（2026） · [原文](../论文/MinerU_markdown_wang-et-al-2026-structural-spatiotemporal-full-field-deformation-reconstruction-for-high-rise-building-using-physical_2135621241359413248.md) · [横向对比](00_横向对比总表.md)

> *Structural Spatiotemporal Full-Field Deformation Reconstruction for High-Rise Building Using Physical-Enhanced DL Model with Real-World Validation*  
> 论文把空间补点和幅值校准分开。历史振型告诉网络哪些楼层可以相互传递信息，训练时的加速度帮助校准动态倾角幅值。两者对应的消融试验值得分别复现。

## 核心问题与适用场景

在以弯曲为主的高层，倾角仪稀疏或部分失效，缺少各层位移标签。目标是同时补齐楼层和频带，保留慢变侧移与动态峰值。正文的主要输出为整体转角、平动位移，未建立逐构件损伤识别模型（行 27–52、223）。

## 输入与输出定义

| 阶段 | 所需数据 | 输出或用途 |
|---|---|---|
| 先验辨识 | 历史监测数据，随机子空间辨识 SSI 或数值振型 | 转角振型、参与因子、物理邻接矩阵 |
| 离线训练 | 本楼滑窗动态倾角、有限加速度通道、层高 | 学习 STIDL 网络与系统尺度 $\alpha$，无逐层位移标签 |
| 在线推断 | 稀疏倾角、已标定网络及图 | 动态转角场、积分位移，与准静态位移叠加 |

加速度预先高通处理。倾角用经验模态分解（EMD）分出最低频 IMF，准静态支路采用带自由端转角斜率惩罚的最小二乘拟合。动态支路使用下述网络。实楼台风取低于 0.001 Hz 的准静态分量，数值地震取低于 0.1 Hz，切分随场景变化（行 56–62、599、670）。

## 核心方法与数学建模

**图和输入**（式 1–4、11–13）。楼层为节点，$\Theta\in\mathbb R^{N\times T}$，未观测节点零填充，已测节点训练时还会随机遮蔽。$\theta_i^{\mathrm{norm}}=\theta_i/\theta_{\max}$，分母为已测楼层最大绝对值。链图只连 $|i-j|\le1$，物理图则用转角模态幅值差和参与因子。

$$
(A_p)_{ij}=
\begin{cases}
1,&i=j,\\
\sum_{s=1}^{K}\Gamma_s
\exp(-\|\phi_{s,i}-\phi_{s,j}\|_2/\sigma^2),&i\ne j .
\end{cases}
$$

令 $f_i$ 表示时间卷积隐藏特征在节点 $i$ 的切片。动态图依窗口变化，与物理图按同一节点对拼接融合。

$$
(A_d)_{ij}=\frac{\exp(f_i^Tf_j)}{\sum_{j'=1}^{N}\exp(f_i^Tf_{j'})},\quad
A=\operatorname{FC}(A_d\Vert A_p),\quad
F_{\mathrm{gcn}}=\sum_{m=1}^{M}A^mF_lW .
$$

**时空交互和解码**（式 5–10、14–17）。编码器为二叉树，沿时间奇偶拆分 $F_o,F_e$。$\mathrm{TC}(F)=\mathrm{Conv2D}^{(2)}(\mathrm{Pad0}(F))$。为简写令 $G_j=\mathrm{PEGCN}\circ\mathrm{TC}_j$。两路先互相门控，再残差交换。

$$
\begin{aligned}
F_{o,t}&=\tanh(G_1(F_e))\odot F_o,& F_{e,t}&=\tanh(G_2(F_o))\odot F_e,\\
F_{e,1}&=F_{e,t}+G_3(F_{o,t}),&F_{o,1}&=F_{o,t}+G_4(F_{e,t}).
\end{aligned}
$$

重新对齐、投影得到 $F'$，门控线性单元和残差解码后再校准。下式 $\mathrm{Conv}$ 表示二维卷积。

$$
\begin{aligned}
F_{\mathrm{glu}}&=\mathrm{Conv}(F')\odot\mathrm{Sigmoid}(\mathrm{Conv}(F')),\\
F_{\mathrm{dec}}&=F_{\mathrm{glu}}+F',\quad
\widehat\theta_{\mathrm{raw}}=\mathrm{FC}(\mathrm{ReLU}(F_{\mathrm{dec}})),\quad
\widehat\theta_{\mathrm{pred}}=\alpha\widehat\theta_{\mathrm{raw}}.
\end{aligned}
$$

**空间积分和动力一致性**（式 18–24）。有全楼振型节点时，按原文 $h_0=0$。

$$
\widehat X_{\mathrm{pred}}=\Lambda\widehat\theta_{\mathrm{pred}},\qquad
\Lambda_{j,k}=\begin{cases}
(h_{k-1}+h_k)/2,&k<j,\\
h_k/2,&k=j,\\
0,&k>j .
\end{cases}
$$

振型仅在部分节点可得时，用二次 B 样条拟合后积分。

$$
s(z)=\sum_{r=0}^{Q+2}c_rB_r^{(2)}(z),\quad
\min_{\{c_r\}}\sum_{j=1}^{N_{\mathrm{ide}}}[\hat\theta_j-s(z_j)]^2,\qquad
\hat X(z)=\int_0^z s(\xi)d\xi .
$$

时间算子 $\mathcal J$ 每行依次平移 $[1,-2,1]/\Delta t^2$。行 213–219 的式 23–24 将输出写为单点导数 $\hat{\dot x}_i=\mathcal J\hat x_i$，文字及式 27 则使用加速度，公式编号也分离。[公式解析残缺，需回看原PDF]

**半监督目标**（式 25–29）。以下 $\widehat\theta$ 为校准后输出，前两项分别只在对应传感器位置计算。

$$
\begin{aligned}
\mathcal L_\theta&=\frac1{N_\theta T}\sum_{i,t}
(\widehat\theta_i(t)/\alpha-\theta_{i,m}(t))^2,\\
\mathcal L_a&=\frac1{N_aT}\sum_{i,t}(\widehat{\ddot x}_i(t)-\ddot x_i(t))^2,\\
\mathcal L_{\mathrm{lap}}&=\frac1T\sum_t\widehat\theta(t)^T(D-A_p)\widehat\theta(t),\\
\mathcal L_{\mathrm{sum}}&=\eta_\theta\mathcal L_\theta+
\eta_a\mathcal L_a+\eta_{\mathrm{lap}}\mathcal L_{\mathrm{lap}}.
\end{aligned}
$$

$D$ 是物理图度矩阵。倾角损失除去尺度，$\alpha$ 主要由加速度损失识别。Adam 训练先冻结尺度再释放，算例采用 50 个冻结轮次，$\sigma$ 建议范围 0.3–2.0（行 314–318）。

## 关键假设与局限性

依赖历史振型和同楼校准。单个系统尺度难以表达逐层、逐频带的惯性抵消与反相。二阶差分会放大局部波动，观测点少于 4 个时学习可能不稳。宽频地震下 EMD 有模态混叠及端点效应，损伤后空间关系改变可能要重训。模型支持滑窗推断，重叠预测取平均，端到端延迟还受分频和窗口影响（行 60、149、541–555、625、848、858）。

## 实验验证与基准

**42 层 PEER TBI Building 2B**。OpenSees，前三频率 0.25、0.98、2.08 Hz。Davenport 风下把动态倾角人为放大到真值的 3 倍并加 20 dB 白噪声，用屋顶加速度标定得到 $\alpha=0.345$（行 270–318）。此放大试验未逐层模拟真实惯性耦合。

| 传感器间隔 5，表 2 | 转角 NRMSE | 位移 NRMSE |
|---|---:|---:|
| 样条积分，带尺度 | 2.47% | 15.79% |
| Kriging 积分，带尺度 | 2.45% | 15.47% |
| 多速率 Kalman，逐层加速度 | 未列 | 2.04% |
| 本文 | 1.40% | 2.23% |

同一间隔的转角 NRMSE，去物理图升至 21.80%，去动态图为 1.89%，去随机遮蔽为 3.15%，STGCN 为 2.12%（表 3）。式 30 的乘性扰动 $\varepsilon_{\mathrm{shape}}=\varrho\Phi_\theta\odot z,\ z\sim\mathcal N(0,I)$ 增至 20% 时，两阶图 NRMSE 从 1.40% 增至 4.70%（表 1）。风训模型另测四组地震，Northridge 残余位移约 0.08 m（图 11）。

**632 m 实楼**。台风梅花记录仅取 150 s 训练，33、47 层人为留验，95、105 层实际失效，后两层缺少同期真值。第 132 层动态位移与 GPS 的 $R^2=0.972$，长记录 RMSE 0.0032 m。16,000 s 分 20 组独立训练，平均 $\alpha=0.127$。迁移到地震时峰值 0.0219 m，GPS 为 0.0224 m，约 0.3 Hz 的二阶谱峰略放大（行 678–682、721–733、848）。
