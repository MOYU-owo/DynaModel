# 物理增强时空图网络（STIDL）：稀疏倾角全楼时空变形重构方法

Wang, Shan, Lu, Zhang (2026) · [原文](../../论文/MinerU_markdown_wang-et-al-2026-structural-spatiotemporal-full-field-deformation-reconstruction-for-high-rise-building-using-physical_2135621241359413248.md) · [横向对比](00_横向对比总表.md)

> **核心直觉**：针对高层建筑倾角仪稀疏或失效且缺乏逐层位移标签的痛点，本文用历史转角振型构建物理图并融入动态时空交互网络补齐未测楼层，再借少量加速度通道的二阶差分一致性校准动态倾角幅值，重构全楼全频段变形。

> *Structural Spatiotemporal Full-Field Deformation Reconstruction for High-Rise Building Using Physical-Enhanced DL Model with Real-World Validation*  
> 本文的核心工程巧思在于将**空间补点**与**幅值校准**解耦：历史模态构建的物理图负责引导跨楼层空间信息传递，训练阶段引入的有限楼层加速度则负责锚定重力式倾角仪的动态幅值尺度。两项机制对应的消融试验极具复现与借鉴价值。

## 1. 核心问题与适用场景

在以弯曲变形为主导的高层及超高层建筑中，实际监测往往面临倾角仪布点稀疏、部分通道失效以及缺乏各层位移真值标签的三重困境。本文旨在提出一种半监督、物理增强的深度学习框架，同步实现**空间上由稀疏测点向全楼未测层外推**、**频带上兼顾准静态慢变与高频动态峰值**的全场变形重构。正文聚焦整体楼层转角与平动位移重构，暂未延伸至逐构件损伤识别（行 27–52、223）。

## 2. 方法流程与输入输出定义

```mermaid
flowchart LR
    A["稀疏倾角观测 (未测与随机遮蔽楼层置零)"] --> B["EMD 分离准静态分量与动态分量"]
    B --> C["准静态支路: 自由端斜率惩罚最小二乘拟合积分"]
    B --> D["动态支路: 历史振型物理图 A_p + 动态特征图 A_d"]
    D --> E["二叉树时空交互编码器 (PEGCN+TC) 与 GLU 解码"]
    E --> F["可学习系统尺度 α 校准 + 空间积分 (矩阵 Λ 或 B 样条)"]
    F -.-> G["训练期物理损失: 少数加速度二阶差分一致 + 图拉普拉斯平滑"]
    C --> H["叠加输出全楼全频段转角与平动位移时程"]
    F --> H
```

| 阶段 | 所需输入数据 | 核心输出或工程用途 |
|---|---|---|
| 先验辨识 | 历史监测数据（随机子空间辨识 SSI）或有限元数值振型 | 转角振型 $\phi_s$、模态参与因子 $\Gamma_s$ 与物理邻接矩阵 $A_p$ |
| 离线训练 | 本楼滑窗动态倾角、少量楼层高通加速度、层高信息 | 联合学习 STIDL 网络权重与系统尺度 $\alpha$（无需逐层位移真值标签） |
| 在线推断 | 稀疏楼层原始倾角、已训练网络及物理图 | 全楼动态转角场与积分位移，与准静态支路叠加得全频带位移 |

**双频带预处理**：加速度信号预先执行高通滤波；倾角信号通过经验模态分解（EMD）分离最低频本征模态函数（IMF）。准静态支路采用带自由端转角斜率惩罚的最小二乘曲线拟合与积分，动态支路送入下述时空图网络。分频截止频率随激励类型调整：实楼台风工况取 0.001 Hz 以下为准静态分量，数值地震工况取 0.1 Hz 以下（行 56–62、599、670）。

## 3. 核心方法与数学建模

### 3.1 物理先验图与动态自适应图融合

以建筑各楼层为图节点构建输入张量 $\Theta\in\mathbb R^{N\times T}$：未布点楼层置零作为占位符，训练期还对已测节点施加随机遮蔽（random masking）以模拟传感器缺失；输入按已测楼层最大绝对值归一化 $\theta_i^{\mathrm{norm}}=\theta_i/\theta_{\max}$。区别于仅连接相邻层（$|i-j|\le 1$）的链式图，本文依据前 $K$ 阶转角振型幅值差与模态参与因子 $\Gamma_s$ 构建物理邻接矩阵 $A_p$，并与窗口自适应动态图 $A_d$ 按节点对拼接融合后执行高阶图卷积（式 1–4、11–13）：

$$
(A_p)_{ij}=
\begin{cases}
1,&i=j,\\
\sum_{s=1}^{K}\Gamma_s
\exp\!\left(-\|\phi_{s,i}-\phi_{s,j}\|_2/\sigma^2\right),&i\ne j ,
\end{cases}
$$

$$
(A_d)_{ij}=\frac{\exp(f_i^T f_j)}{\sum_{j'=1}^{N}\exp(f_i^T f_{j'})},\qquad
A=\operatorname{FC}(A_d\Vert A_p),\qquad
F_{\mathrm{gcn}}=\sum_{m=1}^{M}A^m F_l W ,
$$

其中 $f_i$ 为节点 $i$ 经时间卷积后的隐藏特征切片。

### 3.2 二叉树时空交互编解码与系统尺度校准

编码器采用二叉树层级结构，在时间维将特征奇偶拆分为 $F_o, F_e$ 两支。记时间卷积模块 $\mathrm{TC}(F)=\mathrm{Conv2D}^{(2)}(\mathrm{Pad0}(F))$，物理增强图卷积与时间卷积复合算子 $G_j=\mathrm{PEGCN}\circ\mathrm{TC}_j$，奇偶两支先交叉门控再残差交互（式 5–10）：

$$
\begin{aligned}
F_{o,t}&=\tanh(G_1(F_e))\odot F_o,& F_{e,t}&=\tanh(G_2(F_o))\odot F_e,\\
F_{e,1}&=F_{e,t}+G_3(F_{o,t}),& F_{o,1}&=F_{o,t}+G_4(F_{e,t}).
\end{aligned}
$$

重排对齐并投影得到融合特征 $F'$ 后，经门控线性单元（GLU）残差解码输出未标定转角 $\widehat\theta_{\mathrm{raw}}$，再乘以可学习系统级尺度因子 $\alpha$ 补偿重力式倾角仪的动态惯性偏差（式 14–17，下式 $\mathrm{Conv}$ 均指二维卷积）：

$$
\begin{aligned}
F_{\mathrm{glu}}&=\mathrm{Conv}(F')\odot\mathrm{Sigmoid}(\mathrm{Conv}(F')),\\
F_{\mathrm{dec}}&=F_{\mathrm{glu}}+F',\qquad
\widehat\theta_{\mathrm{raw}}=\mathrm{FC}(\mathrm{ReLU}(F_{\mathrm{dec}})),\qquad
\widehat\theta_{\mathrm{pred}}=\alpha\widehat\theta_{\mathrm{raw}}.
\end{aligned}
$$

### 3.3 空间积分与二阶时间差分动力学一致性

- **全楼振型节点完备（$N_{\mathrm{ide}}=N$）**：采用基于层高 $h_k$（约定 $h_0=0$）的梯形传递矩阵 $\Lambda\in\mathbb R^{N\times N}$ 线性积分重构位移（式 18–19）：

$$
\widehat X_{\mathrm{pred}}=\Lambda\widehat\theta_{\mathrm{pred}},\qquad
\Lambda_{j,k}=\begin{cases}
(h_{k-1}+h_k)/2,&k<j,\\
h_k/2,&k=j,\\
0,&k>j .
\end{cases}
$$

- **仅部分节点具有振型（$N_{\mathrm{ide}}<N$）**：先用二次 B 样条最小二乘拟合连续转角剖面 $s(z)$，再沿楼高解析积分得到位移（式 20–22）：

$$
s(z)=\sum_{r=0}^{Q+2}c_r B_r^{(2)}(z),\qquad
\min_{\{c_r\}}\sum_{j=1}^{N_{\mathrm{ide}}}\left[\hat\theta_j-s(z_j)\right]^2,\qquad
\hat X(z)=\int_0^z s(\xi)\,d\xi .
$$

在训练阶段，对已布加速度计楼层的重构位移时程 $\hat x_i$ 施加二阶中心时间差分矩阵 $\mathcal J$（每行依次右移 $[1,-2,1]/\Delta t^2$），导出对应楼层的估算水平加速度（式 23–24）：

$$
\mathcal J=\frac{1}{\Delta t^2}
\begin{bmatrix}
1&-2&1&0&\dots&0\\
0&1&-2&1&\dots&0\\
\vdots&\ddots&\ddots&\ddots&\ddots&\vdots\\
0&\dots&0&1&-2&1
\end{bmatrix},\qquad
\widehat{\ddot x}_i=\mathcal J\cdot\hat x_i .
$$

> [!NOTE] 校对说明：
> 原始 MinerU Markdown 第 213–219 行将式 (23)–(24) 合并渲染且将式 (24) 左侧解析为单点一阶导数 $\hat{\dot x}_i=\mathcal J\cdot\hat x_i$。核查紧邻前文说明（“The acceleration at the $i$th floor $\hat{\ddot x}_i$ can be approximated using the finite-difference operator”）、二阶差分算子 $\frac{1}{\Delta t^2}[1,-2,1]$ 以及下文加速度损失式 (27) 中的 $\hat{\ddot x}_i(t)$，确认为二阶导数加速度 $\widehat{\ddot x}_i=\mathcal J\cdot\hat x_i$，此处已据上下文补正。

### 3.4 半监督多目标物理损失与两阶段训练

总损失函数联合倾角保真项、加速度物理一致项与物理图拉普拉斯平滑正则项（式 25–29，其中 $\widehat\theta$ 为校准后预测值，$D$ 为物理图度矩阵）：

$$
\begin{aligned}
\mathcal L_\theta&=\frac{1}{N_\theta T}\sum_{i,t}
\left(\frac{\widehat\theta_i(t)}{\alpha}-\theta_{i,m}(t)\right)^2,\\
\mathcal L_a&=\frac{1}{N_a T}\sum_{i,t}\left(\widehat{\ddot x}_i(t)-\ddot x_i(t)\right)^2,\\
\mathcal L_{\mathrm{lap}}&=\frac{1}{T}\sum_t\widehat\theta(t)^T(D-A_p)\widehat\theta(t),\\
\mathcal L_{\mathrm{sum}}&=\eta_\theta\mathcal L_\theta+
\eta_a\mathcal L_a+\eta_{\mathrm{lap}}\mathcal L_{\mathrm{lap}}.
\end{aligned}
$$

在 $\mathcal L_\theta$ 中主动除以 $\alpha$ 以消除尺度耦合，使 $\alpha$ 主要受实测加速度损失 $\mathcal L_a$ 驱动更新。采用 Adam 优化器两阶段训练：前 50 个 epoch 冻结尺度 $\alpha$ 先稳定学习时空表征，随后解冻联合优化；高斯核宽度 $\sigma$ 推荐取 0.3–2.0（行 314–318）。

## 4. 关键假设与局限性

- **单一全局尺度 $\alpha$ 的物理近似**：采用标量 $\alpha$ 对全楼动态倾角做统一幅值校准，难以精细表征真实建筑中不同楼层、不同模态频带的惯性抵消与局部反相现象。
- **二阶差分噪声敏感与稀疏下限**：有限差分求加速度易放大重构位移的高频毛刺；当全楼有效倾角观测点少于 4 个时，半监督训练收敛稳定性显著下降。
- **场景依赖与在线延迟**：方法强依赖目标建筑的历史振型先验与本楼校准，若强震后结构刚度退化导致空间模态改变，需重新辨识与微调。此外，宽频地震激励下 EMD 易出现模态混叠与端点效应；滑窗重叠平均推断的端到端延迟仍受分频与窗长制约（行 60、149、541–555、625、848、858）。

## 5. 实验验证与基准结果

### 5.1 42 层数值建筑算例（PEER TBI Building 2B）

采用 OpenSees 建立 42 层建筑模型（前三阶自振频率 0.25、0.98、2.08 Hz）。在 Davenport 脉动风荷载下，将动态倾角人为放大至真实转角的 3 倍并叠加 20 dB 高斯白噪声以模拟动态偏差（需注意该简化放大未逐层模拟真实的转角–加速度惯性耦合），仅凭屋顶单点加速度标定得到 $\alpha=0.345$（行 270–318）。

| 方法对比（传感器间隔 5 层，表 2） | 转角 NRMSE | 位移 NRMSE |
|---|---:|---:|
| B 样条积分（含尺度校准） | 2.47% | 15.79% |
| Kriging 插值积分（含尺度校准） | 2.45% | 15.47% |
| 多速率卡尔曼滤波（需逐层加速度） | 未报告 | 2.04% |
| 本文 STIDL 模型 | **1.40%** | **2.23%** |

- **消融与鲁棒性验证**：在相同间隔（5 层）下，移除物理先验图 $A_p$ 后转角 NRMSE 由 **1.40%** 恶化至 **21.80%**，移除动态图 $A_d$ 升至 **1.89%**，移除随机遮蔽升至 **3.15%**，经典 STGCN 基线为 **2.12%**（表 3）。当对先验转角振型施加式 (30) 乘性噪声 $\varepsilon_{\mathrm{shape}}=\varrho\Phi_\theta\odot z\ (z\sim\mathcal N(0,I))$ 且扰动强度 $\varrho$ 增至 20% 时，两阶物理图的转角 NRMSE 仅从 1.40% 上升至 4.70%（表 1）。
- **跨工况地震泛化**：仅用风振数据训练的模型直接测试 4 组地震波，成功重构了强非线性残余位移（Northridge 工况约 0.08 m，图 11）。

### 5.2 632 m 实际超高层建筑验证

在台风“梅花”实测记录中，仅截取 **150 s** 数据用于训练，人为留出第 33、47 层作盲测验证，并重构实际故障失效的第 95、105 层（失效层无同期真值）。第 132 层动态位移与 1 Hz GPS 实测的相关系数 $R^2=0.972$，长时程 RMSE 仅 **0.0032 m**；将 16,000 s 记录划分为 20 组独立训练，辨识均值 $\alpha=0.127$。直接迁移至实测远场地震事件时，重构位移峰值 **0.0219 m** 与 GPS 实测 **0.0224 m** 高度吻合，仅在约 0.3 Hz 的二阶谱峰处出现轻微放大（行 678–682、721–733、848）。
