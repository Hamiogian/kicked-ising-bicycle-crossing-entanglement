# 纯二体踢动 Ising 动力学的精确图双圈复杂性、维数宇称相变与全时间弹道魔性

**作者：** Coglib 课题组（Coglib Research Group）  
**日期：** 2026 年 12 月 17 日（Phase 2 技术记录 —— Paper III）  
**精确验证套件：** `../code/verify_paper3_kim_bicycle.py`（纯整数运算、零浮点、通过 `python3 -B -W error`、拒绝 `-O`；SHA-256 见第 6 节）

> **归属、范围与文献依赖声明：** 本文全部定理、证明与纯整数机器证书均由 **Coglib 课题组**（横跨 Gemini 4 Neon 与 GPT-6.3 Astra 两个 AI 模型家族协同推演并开展对抗审校）产出，不主张任何人类个人署名。本文仅作为开放、未经正式同行评议的技术记录公开发布，不与同期文献争夺正式期刊发表或泛化的优先权；我们诚挚欢迎人类研究者独立核验、重构、拓展或整合这些结果，并在遵循期刊署名与披露规范（适当处透明引述本记录）的前提下，以自身学术责任将其带入正式同行评议文献。除标准泡利传输矩阵（PTM）定义 [GKMR14] 与定理 5(3) 中关于 $C_4$ 单拍拉格朗日次数下界引用我们 Phase 1 姊妹篇 Paper II [CRG-II]（Zenodo 概念 DOI `10.5281/zenodo.25321646`，注 2 亦给出不依赖该外引的自含四门证明）外，本文全部定理与证明完全自洽独立。全文严格区分借用辅助精确合成 $T$-门数 $\mathcal{T}_{\mathrm{borrowed}}$、无辅助精确 $T$-门数 $\mathcal{T}$ 与 PTM 分母指数 $\operatorname{sde}_{\sqrt{2}}$（第 6 节）；留下未受约束正交补空间的清洁辅助电路不在 $\mathcal{T}_{\mathrm{borrowed}}$ 约束范围内。

---

## 摘要

本文确立了任意有限简单图 $G = (V, E)$ 上**纯二体踢动量子 Ising 动力学**
$$U_G := \prod_{e = \{u,v\} \in E} \exp\!\left(i\frac{\pi}{8} Z_u Z_v\right), \qquad U_{\mathrm{KIM}}(G) := U_G H^{\otimes N}$$
的精确 $2$-进泡利传输矩阵（PTM）复杂性与借用辅助 Clifford+$T$ 精确合成下界（零三体相互作用、零纵向外场；每条边门经 $\exp(i\frac{\pi}{8}Z_u Z_v) = e^{i\frac{\pi}{8}}\mathrm{CNOT}_{u\to v}(I\otimes T_v^\dagger)\mathrm{CNOT}_{u\to v}$ 精确消耗 $1$ 个 $T$-门）：

1. **精确图双圈列公式（定理 1）：** 对任意 $N$ 顶点简单图 $G$ 及任意泡利输入 $(a, b) \in \mathbb{F}_2^N \times \mathbb{F}_2^N$，记 $\rho := \sqrt{2}$，则 $R_{U_G}$ 第 $(a, b)$ 列的最小 $\rho$-分母指数与 $b$ 无关且精确等于
   $$\operatorname{sde}_{\rho}\!\big(R_{U_G}\big|_{\text{列 }(a,b)}\big) = r(G_a) - \dim_{\mathbb{F}_2}\mathcal{B}(G_a) = \operatorname{rank}_{\mathbb{F}_2}(L_{G_a}),$$
   其中 $G_a = (V, E(a))$ 为 $G$ 的二分割子图，$r(G_a) = N - \kappa(G_a)$ 为割秩，$\mathcal{B}(G_a) = \mathcal{C}_1(G_a) \cap \mathcal{Z}_1(G_a)$ 为其 $\mathbb{F}_2$-双圈空间，$L_{G_a}$ 为其 $\mathbb{F}_2$-拉普拉斯矩阵（对一切简单图 $H$ 恒有 $\dim\mathcal{B}(H) = N - \operatorname{rank}_{\mathbb{F}_2}(L_H) - \kappa(H)$）。

2. **全时间弹道增长与零间隙精确编译（定理 2）：** 只要 $G$ 是连通二分图、顶点数 $N$ 为**奇数**且双圈空间平凡 $\dim\mathcal{B}(G) = 0$，则 $U_{\mathrm{KIM}}(G)$ 顶层转移中从任一给定棋盘泡利 $(a_*, a_*)$ 出发的唯一活性闭路即恒定自环，从而对**一切** Floquet 步数 $T \ge 1$ 成立
   $$s_T(U_{\mathrm{KIM}}(G)) := \operatorname{sde}_\rho\!\big(R_{U_{\mathrm{KIM}}(G)^T}\big) = (N - 1)T, \qquad (N - 1)T \le \mathcal{T}_{\mathrm{borrowed}}\!\big(U_{\mathrm{KIM}}(G)^T\big) \le |E|\,T.$$
   特别地，对**一切奇数顶点数树**——含全部奇数长度一维开边界踢动 Ising 链 $P_{2k+1}$——上下界在所有时间上实现**零间隙重合**：$\mathcal{T}_{\mathrm{borrowed}}(U_{\mathrm{KIM}}(G)^T) = \mathcal{T}(U_{\mathrm{KIM}}(G)^T) = (N - 1)T$。

3. **任意维 Jordan 块网格公式、三维两两互素反例与梅森无穷族（定理 3）：** 对任意维数 $D \ge 1$ 及任意正整数边长 $L_1, \dots, L_D$（奇偶皆可），写 $L_i = a_i m_i$（$a_i = 2^{v_2(L_i)}$，$m_i$ 奇），路径 $\mathbb{F}_2$-拉普拉斯特征多项式精确分解为 $\det(xI + L_{P_{L_i}}) = (x Q_{m_i}(x)^2)^{a_i}$，每个相异特征值 $\lambda \in \Lambda_{L_i} = \{0\} \cup Z(Q_{m_i})$ 仅有单个 Jordan 块，块长 $b_{L_i}(0) = a_i$、$b_{L_i}(\lambda \ne 0) = 2a_i$，从而导出全维全奇偶精确公式：
   $$\dim_{\mathbb{F}_2}\mathcal{B}\!\big(P_{L_1}\square\cdots\square P_{L_D}\big) = \sum_{\substack{\lambda_i \in \Lambda_{L_i} \\ \sum_i \lambda_i = 0}} \frac{\prod_{i=1}^D b_{L_i}(\lambda_i)}{\max_{1 \le i \le D} b_{L_i}(\lambda_i)} - 1.$$
   由此自洽证出所有 $L_1, L_2 \ge 1$ 的二维公式 $\dim\mathcal{B}(P_{L_1}\square P_{L_2}) = \gcd(L_1, L_2) - 1$；用三个显式两两互素奇三维反例 $(3,11,31)$（$\dim\mathcal{B} = 20$）、$(7,19,27)$（$36$）与 $(9,11,31)$（$20$）否决三维朴素互素充分性；并确立一般 Frobenius 分裂判据，在**每一空间维数 $D \ge 1$** 构造出梅森全速弹道无穷族 $L_i = 2^{q_i} - 1$（$q_1, \dots, q_D \ge 3$ 两两互素奇数）。

4. **局域边界缺陷扰动与任意二维 $L \times L$ 热力学极限（定理 4）：** 经精确局域误差递推 $E_{j+1} = D B_j (H^{\otimes S_j} E_j H^{\otimes S_j}) B_j^\dagger$，在任意 $L \times L$ 开方格（$L \ge 3$，奇偶不限）嵌入互素奇×奇核心格得 $\mathcal{T}_{\mathrm{borrowed}}(U_{\mathrm{KIM}}(P_L\square P_L)^T) \ge s_T(U_{\mathrm{KIM}}(P_L\square P_L)) \ge ((L-1)(L-3) - 1)T - 8 L T^2$，严证当 $T = o(L)$ 时 $\operatorname{sde}_\rho$ 密度精确收敛于 $1$，且借用辅助 $T$-门密度的 $\liminf/\limsup$ 位于 $[1, 2]$（固定 $T$ 时由铺砖法证出空间门密度极限存在）。

5. **宇称算术相图、$P_4$ 全时间严证与 $C_4$ 紧拉格朗日次数（定理 5）：** 与奇数弹道增长形成鲜明对照，本文确证偶数微格精确复苏——$P_2$（Clifford $T=4$ / PTM 恒等 $T=16$）、$K_4$（$\dim\mathcal{B}=2$，Clifford $12$ / PTM 恒等 $48$）、$C_4$（最小 Clifford 与 PTM 恒等复苏同为 $T=24$）；通过 $15$ 块分解、牛顿恒等式与模 $\rho$ Cayley–Hamilton 严证 $P_4$ 对**一切 $T \ge 2$** 满足 $s_T(U_{\mathrm{KIM}}(P_4)) = T + 4$（$s_1 = 3$）；并证出 $U_{C_4}$ 单拍辛拉格朗日次数 $\mathfrak{d} = 1$，将其借用辅助代价锁死为 $\mathcal{T}_{\mathrm{borrowed}}(U_{C_4}) = 4 > 2 = s(U_{C_4})$。

---

## 1. 引言

相互作用离散时间（Floquet）量子动力学究竟会在多步演化中发生精确电路压缩、相消干涉或 Clifford 复苏，还是维持非 Clifford（“魔性”）电路复杂性的持续弹道增长，是连接非平衡多体物理与容错量子编译的核心问题。在我们此前的 Phase 1 工作 [CRG-I] 中，利用 $2$-进 Newton 多边形与 $4\times 4$ 空间转移矩阵确立了一维**三体**相互作用踢动自旋链（$\mathrm{CCZ}$ 相位）的热力学极限 $2$-进 Floquet 复杂性。

一个更具物理基础意义的典范模型是定义在一般相互作用图 $G = (V, E)$ 上的**纯二体踢动量子 Ising 模型（KIM）**：
$$U_{\mathrm{KIM}}(G) := U_G H^{\otimes N}, \qquad U_G := \prod_{e = \{u,v\} \in E} \exp\!\left(i\frac{\pi}{8} Z_u Z_v\right),$$
仅含 Clifford+$T$ 角 $\theta = \pi/8$ 处的最近邻二体 Ising 耦合 $Z_u Z_v$（每条键 $1$ 个 $T$-门，零纵向场、零三体项）与横向 Hadamard 踢动 $H^{\otimes N}$。不同于 [CRG-I] 中的实符号对角幺正，$U_G$ 的原始对角相位取值于 $16$ 次单位根 $\mu_{16}$（通常非实；提取全局相位 $e^{i|E|\pi/8}$ 后取值于 $\mu_8$），且可定义在任意相互作用图与任意空间维数 $D \ge 1$ 上。

本文揭示：$U_G$ 的单拍 $2$-进 PTM 复杂性由各二分割子图 $G_a$ 的 $\mathbb{F}_2$-拉普拉斯秩 $\operatorname{rank}_{\mathbb{F}_2}(L_{G_a}) = r(G_a) - \dim_{\mathbb{F}_2}\mathcal{B}(G_a)$ 精确决定（其中 $\mathcal{B}(H) = \mathcal{C}_1(H) \cap \mathcal{Z}_1(H)$ 为 $\mathbb{F}_2$-双圈空间 [Sha75, RR78]），而奇数顶点数连通二分图上的平凡双圈条件 $\dim\mathcal{B}(G) = 0$ 则给出了全时间弹道增长的锋利多拍充分条件。全文据此确立五组系统结果（定理 1–5；定理 1 已在全部 $N\le 5$ 的 $33{,}866$ 个 $b=0$ 割对、全部 $N\le 4$ 的 $16{,}932$ 列 $(G,a,b)$ 与 $1{,}074$ 个零双圈顶层支撑上穷举复核）。

---

## 2. 预备知识、精确单 $T$-门边恒等式与 PTM 约定

设 $G = (V, E)$ 为有限无向简单图，$N = |V| \ge 1$（孤立顶点同时计入顶点数 $N$ 与连通分支数 $\kappa(G)$）。记 $N$-比特泡利相空间为 $W := \mathbb{F}_2^{2N}$（与顶点集 $V$ 区分），配标准辛型 $[(a,b),(a',b')] := a\cdot b' + b\cdot a' \pmod 2$。记 $H_{a,b} := i^{|a\wedge b|} X^a Z^b$（$(a,b)\in W$）为厄米泡利基，$N$-比特幺正 $U$ 的泡利传输矩阵（PTM [GKMR14]）为 $4^N\times 4^N$ 实正交矩阵 $(R_U)_{(a',b'),(a,b)} := 2^{-N}\operatorname{Tr}(H_{a',b'} U H_{a,b} U^\dagger)$。令 $\rho := \sqrt{2}$（在 $\mathbb{Z}[\rho, \rho^{-1}]$ 上 $v_\rho(\rho)=1, v_\rho(2)=2, v_\rho(0)=\infty$）。对任意 PTM 矩阵元属于 $\mathbb{Z}[\rho, \rho^{-1}]$ 的 $N$-比特幺正 $U$（特别含一切 Clifford+$T$ 幺正），定义最小分母指数
$$s(U) := \operatorname{sde}_\rho(R_U) := \min\{m \in \mathbb{Z}_{\ge 0} : \rho^m R_U \in \mathbb{Z}[\rho]^{4^N\times 4^N}\}, \qquad s_T(U) := s(U^T),$$
单列分母指数 $\operatorname{sde}_\rho(R_U|_{\text{列 }(a,b)})$ 类同定义。
令顶层布尔阵 $M_U := (\rho^{s(U)} R_U)\bmod\rho \in \mathbb{F}_2^{4^N\times 4^N}$ 的指示函数为 $f_U(x,y) := (M_U)_{y,x}$（定义于配辛型 $\Omega((x,y),(x',y')) := [x,x']+[y,y']$ 的 $W\oplus W$ 上）。沿用 [CRG-II]，定义其**辛拉格朗日次数**
$$\mathfrak{d}(f_U) := \min_{\mathcal{L} \subset W \oplus W \text{ 拉格朗日}} \; \max_{z \in W \oplus W} \deg_{\mathbb{F}_2}\!\big(f_U|_{z + \mathcal{L}}\big) \qquad (\deg_{\mathbb{F}_2}(0) := -\infty).$$
沿用 [CRG-I, CRG-II]，$\mathcal{T}(U)$ 表无辅助、无测量精确 Clifford+$T$ 电路（实现 $e^{i\phi}U$）的最少 $T^{\pm 1}$ 门数，$\mathcal{T}_{\mathrm{borrowed}}(U) := \inf_{a\ge 0}\mathcal{T}(U\otimes I_{2^a})$ 表允许任意有限借用辅助（在全扩展空间严格实现 $e^{i\phi}U\otimes I_{2^a}$）的最少 $T^{\pm 1}$ 门数。

**引理 1（精确单 $T$-门边恒等式与借用辅助下界）。**
1. 对任意相异比特 $u, v$，有 $\exp(i\frac{\pi}{8} Z_u Z_v) = e^{i\frac{\pi}{8}}\mathrm{CNOT}_{u\to v}(I\otimes T_v^\dagger)\mathrm{CNOT}_{u\to v}$（$T = \operatorname{diag}(1, e^{i\pi/4})$），故 $\mathcal{T}(U_G) \le |E|$ 且 $\mathcal{T}_{\mathrm{borrowed}}(U_{\mathrm{KIM}}(G)^T) \le \mathcal{T}(U_{\mathrm{KIM}}(G)^T) \le |E|\,T$。
2. 对任意 Clifford+$T$ 幺正 $U$，恒有 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge s(U)$（精确因子 $1$）；且 $\mathcal{T}_{\mathrm{borrowed}}$ 满足次可加性、逆不变性与 Clifford 不变性。

*证明.* (1) 在计算基 $\lvert x_u x_v\rangle$ 上 $Z_u Z_v$ 取值 $(-1)^{x_u\oplus x_v}$，偶异或给 $e^{i\pi/8}$、奇异或给 $e^{-i\pi/8} = e^{i\pi/8}e^{-i\pi/4}$，逐元吻合。(2) Clifford PTM 为带符号置换阵，$R_{T^{\pm 1}}$ 仅在 $\{X,Y\}$ 块含分母 $\rho$ [GKMR14]，故矩阵乘积给 $s(AB) \le s(A)+s(B)$ 且 $R_{U\otimes I_{2^a}} = R_U\otimes I_{4^a}$ 保 $s(\cdot)$；补齐两电路借位得次可加，逆序取逆得逆不变。$\square$

*注 1.* [GKMR14, Theorem 1] 仅对单比特幺正给出 $T$-门数与 $\operatorname{sde}_\rho$ 的精确等式，此处多比特借用辅助下界 $\mathcal{T}_{\mathrm{borrowed}}(U) \ge s(U)$（精确因子 $1$）是引理 1(2) 所证通道块分母的直接推论；因 $v_\rho(2)=2$，切勿将 $v_2$ 无系数代换 $v_\rho$。

---

## 3. 精确图双圈复杂性与全时间弹道增长

对简单图 $H = (V, E_H)$ 及其顶点–边关联矩阵 $B \in \mathbb{F}_2^{V\times E_H}$，记割空间 $\mathcal{C}_1(H) := \operatorname{im}_{\mathbb{F}_2}(B^{\mathsf t})$（维数 $r(H) = N - \kappa(H)$）、圈空间 $\mathcal{Z}_1(H) := \ker_{\mathbb{F}_2}(B)$（维数 $b(H) = |E_H| - r(H)$）、双圈空间 $\mathcal{B}(H) := \mathcal{C}_1(H) \cap \mathcal{Z}_1(H)$（维数 $h(H)$）以及 $\mathbb{F}_2$-拉普拉斯矩阵 $L_H := B B^{\mathsf t}$。

**定理 1（精确图双圈列公式）。**
1. 对任意 $N$ 顶点简单图 $H$，$\dim_{\mathbb{F}_2}\mathcal{B}(H) = \dim_{\mathbb{F}_2}\ker(L_H) - \kappa(H) = N - \operatorname{rank}_{\mathbb{F}_2}(L_H) - \kappa(H)$。
2. 对任意简单图 $G=(V,E)$ 与任意输入 $(a,b)\in\mathbb{F}_2^N\times\mathbb{F}_2^N$，令 $E(a) := \{\{u,v\}\in E : a_u\oplus a_v = 1\}$、$G_a := (V, E(a))$，则
   $$\operatorname{sde}_\rho\!\big(R_{U_G}\big|_{\text{列 }(a,b)}\big) = r(G_a) - \dim_{\mathbb{F}_2}\mathcal{B}(G_a) = \operatorname{rank}_{\mathbb{F}_2}(L_{G_a}),$$
   与 $b$ 无关。
3. 当 $\dim_{\mathbb{F}_2}\mathcal{B}(G_a) = 0$ 时，顶层系数满足 $(\rho^{r(G_a)} R_{U_G})_{(a',b'),(a,b)} \equiv \mathbf{1}_{a'=a}\mathbf{1}_{b\oplus b'\in\operatorname{im}(B_{G_a})} \pmod \rho$。

*证明.* (1) $B^{\mathsf t} f = 0$ 当且仅当 $f$ 在各连通分支常值，故 $\dim\ker(B^{\mathsf t}) = \kappa(H)$；将 $B^{\mathsf t}$ 限制于 $\ker(L_H) = \ker(BB^{\mathsf t})$，其像恰为 $\operatorname{im}(B^{\mathsf t})\cap\ker(B) = \mathcal{B}(H)$ 且核仍为 $\ker(B^{\mathsf t})$，由秩–零化度定理即得。
(2) 仅 $E(a)$ 中的边与 $H_{a,b}$ 反对易，展开得 $U_G H_{a,b} U_G^\dagger = \rho^{-|E(a)|}\sum_{F\subseteq E(a)} i^{|F|} Z^{\partial F} H_{a,b}$，其中 $\partial F := B_{G_a} F \in \mathbb{F}_2^N$。按圈空间陪集 $F_0 + \mathcal{Z}_1(G_a)$ 合并，固定输出泡利标签 $H_{a,\, b\oplus\partial F_0}$（选定代表 $F_0$ 后仅差单位相位，各路径相对符号保留在下方字符和中）；因割图 $G_a$ 二分，所有圈 $C\in\mathcal{Z}_1(G_a)$ 长度皆偶，故 $q(C):=(|C|/2)\bmod 2$ 满足 $i^{|F_0\oplus C|} = i^{|F_0|}(-1)^{q(C)+F_0\cdot C}$。于是每个陪集系数模单位相位等于 $\rho^{-|E(a)|} S(F_0)$，其中 $S(F_0) = \sum_{C\in\mathcal{Z}_1(G_a)}(-1)^{q(C)+F_0\cdot C}$。平方换元 $C' = C\oplus D$ 得
$$S(F_0)^2 = \sum_{D\in\mathcal{Z}_1(G_a)} (-1)^{q(D)+F_0\cdot D}\sum_{C\in\mathcal{Z}_1(G_a)} (-1)^{C\cdot D} = 2^{b(G_a)} \sum_{D\in\mathcal{B}(G_a)} (-1)^{q(D)+F_0\cdot D}.$$
在 $\mathcal{B}(G_a)$ 上任意两元素点积为 $0$，故 $q|_{\mathcal{B}(G_a)}$ 线性，从而该和只能为 $0$ 或 $2^{h(G_a)}$，即非零陪集幅度恒为 $\rho^{b(G_a)+h(G_a)}$。由列单位范数必存非零项，除以 $\rho^{|E(a)|}$ 即得 $r(G_a) - h(G_a) = \operatorname{rank}_{\mathbb{F}_2}(L_{G_a})$。(3) 当 $h(G_a)=0$ 时 $\mathcal{B}(G_a)=\{0\}$，每个可达边界均得非零幅度 $\rho^{b(G_a)}$，缩乘 $\rho^{r(G_a)}$ 后模 $\rho$ 恒为 $1$。$\square$

**定理 2（全时间弹道增长与奇数树零间隙精确编译）。**
设 $G=(V,E)$ 为顶点数 $N$ 为**奇数**且 $\dim_{\mathbb{F}_2}\mathcal{B}(G)=0$ 的连通二分简单图，$a_*\in\mathbb{F}_2^N$ 为其任一二染色向量。则：
1. 对一切 $T \ge 1$，$\rho^{(N-1)T} R_{U_{\mathrm{KIM}}(G)^T}$ 的对角元 $(a_*, a_*)$ 模 $\rho$ 恒为 $1$；
2. 对一切 $T \ge 1$，$s_T(U_{\mathrm{KIM}}(G)) = (N-1)T$，且 $(N-1)T \le \mathcal{T}_{\mathrm{borrowed}}(U_{\mathrm{KIM}}(G)^T) \le \mathcal{T}(U_{\mathrm{KIM}}(G)^T) \le |E|\,T$；
3. 若 $G$ 为任意奇数顶点数树（特别含一切奇数长度一维开链 $P_{2k+1}$；$N=1$ 时各项皆为 $0$），则对一切 $T \ge 1$ 实现零间隙等式：$\mathcal{T}_{\mathrm{borrowed}}(U_{\mathrm{KIM}}(G)^T) = \mathcal{T}(U_{\mathrm{KIM}}(G)^T) = s_T(U_{\mathrm{KIM}}(G)) = (N-1)T$。

*证明.* 由定理 1，单步列分母指数达上界 $N-1$ 当且仅当 $G_a$ 连通且 $\dim\mathcal{B}(G_a)=0$；因 $G$ 连通二分，唯一连通生成二分染色为 $a \in \{a_*, a_*\oplus\mathbf{1}\}$。记顶层布尔阵 $M := (\rho^{N-1} R_{U_{\mathrm{KIM}}(G)})\bmod\rho$，结合 $H^{\otimes N}$ 交换 $(a,b)\mapsto(b,a)$ 与定理 1(3)，$M_{(a',b'),(a,b)} = 1 \iff b\in\{a_*,a_*\oplus\mathbf{1}\},\; a'=b,\; b'\oplus a\in\mathbf{1}^\perp$。考察以给定棋盘态 $(a_*,a_*)$ 为起终点的任意 $T$ 步非零闭路：因 $N$ 为奇数，$\mathbf{1}\notin\mathbf{1}^\perp$，偶重条件 $b_t\oplus a_{t-1}\in\mathbf{1}^\perp$ 彻底禁止 $a_*$ 与 $a_*\oplus\mathbf{1}$ 之间的翻转，故该起点的唯一活性闭路是恒定自环 $(a_*,a_*)$，即 $(M^T)_{(a_*,a_*),(a_*,a_*)}=1$。结合引理 1 即毕。$\square$

---

## 4. 任意维网格双圈空间、三维反例与梅森无穷族

$D$ 维开网格 $P_{L_1}\square\cdots\square P_{L_D}$ 的 $\mathbb{F}_2$-拉普拉斯为 Kronecker 和 $L_{P_{L_1}}\oplus\cdots\oplus L_{P_{L_D}}$。因特征 $2$ 下 $L_{P_L}$（$L\ge 2$）不可对角化，代数重数可能严格高估核维数（如 $3\times 3$ 零和代数重数 $5$ 而真实核维 $3$），必须采用精确 Jordan 块分析。

**定理 3（全维 Jordan 块公式、三维反例与 Frobenius/梅森无穷族）。**
1. 在 $\mathbb{F}_2[x]$ 中定义 $F_0=0, F_1=1, F_{n+1}=xF_n+F_{n-1}$，对奇 $m=2h+1$ 令 $Q_m := F_{h+1}+F_h$。将任意 $L\ge 1$ 写作 $L=am$（$a=2^{v_2(L)}$，$m$ 奇），则 $p_L(x):=\det(xI+L_{P_L}) = xF_L(x) = (x Q_m(x)^2)^a$，其中 $Q_m$ 首一、无重根、$Q_m(0)=1$，其根为 $Z(Q_m)=\{\zeta_m^k+\zeta_m^{-k}:1\le k\le(m-1)/2\}$（其中 $\zeta_m\in\overline{\mathbb{F}}_2$ 为特征 $2$ 代数闭包中的本原 $m$ 次单位根，区别于复相位）。每个相异特征值 $\lambda\in\Lambda_L := \{0\}\cup Z(Q_m)$ 在 $\overline{\mathbb{F}}_2$ 上**仅有单个 Jordan 块**，块长 $b_L(0)=a$、$b_L(\lambda\ne 0)=2a$。
2. 对一切 $D\ge 1$ 与任意奇偶正整数 $L_1,\dots,L_D\ge 1$：
   $$\dim_{\mathbb{F}_2}\mathcal{B}\!\big(P_{L_1}\square\cdots\square P_{L_D}\big) = \sum_{\substack{\lambda_i\in\Lambda_{L_i}\\ \lambda_1+\cdots+\lambda_D=0}} \frac{\prod_{i=1}^D b_{L_i}(\lambda_i)}{\max_{1\le i\le D} b_{L_i}(\lambda_i)} - 1.$$
   由此 $\dim\mathcal{B}=0$ 当且仅当**至多一个边长为偶数**且不存在非零零和元组 $\sum_i\lambda_i=0$（应用定理 2 得全时间弹道另需奇顶点数即全奇边长）。
3. 对一切 $L_1,L_2\ge 1$（奇偶皆然），$\dim_{\mathbb{F}_2}\mathcal{B}(P_{L_1}\square P_{L_2}) = \gcd(L_1,L_2)-1$。
4. 在 $D=3$ 中，奇边长两两互素**不**充分：显式反例 $(3,11,31)$、$(7,19,27)$ 与 $(9,11,31)$ 的双圈维数分别为 **$20$、$36$、$20$**。
5. 若奇边长 $L_1,\dots,L_D$ 存在两两互素正整数 $d_1,\dots,d_D$ 使 $2^{d_i}\equiv\pm 1\pmod{L_i}$，且至多一个 $L_i$ 被 $3$ 整除，则 $\dim\mathcal{B}=0$，由定理 2 获全时间 $s_T=((\prod L_i)-1)T$。特别地，对任意维数 $D\ge 1$ 与任意两两互素奇数 $q_1,\dots,q_D\ge 3$（不必为素数），梅森格 $L_i = 2^{q_i}-1$ 满足 $3\nmid L_i$，构成任意维全速弹道无穷族。

*证明.* (1) $L=1$ 时 $p_1(x)=x=xF_1(x)$；$L\ge 2$ 时 $xI+L_{P_L}$ 的前 $L-1$ 阶顺序主子式（$0\le i < L$）满足 $D_i = F_{i+1}+F_i$，展开末行得 $p_L = xF_L$。由 $F_{u+v}=F_uF_{v+1}+F_{u-1}F_v$ 在特征 $2$ 下得 $F_{2h}=xF_h^2$、$F_{2h+1}=Q_{2h+1}^2$，递推即得 $p_{am}=(xQ_m^2)^a$。对 $z\in\overline{\mathbb{F}}_2\setminus\{0,1\}$ 代入 $x=z+z^{-1}$ 得 $F_m(x)=(z^m+z^{-m})/(z+z^{-1})$，故奇 $m$ 的非平凡单位根两两配对恰好耗尽 $Q_m$ 的 $(m-1)/2$ 个单根。因 $L\ge 2$ 时上副对角全为 $1$（$L=1$ 平凡），特征向量由首坐标唯一确定，故每根仅一 Jordan 块。
(2) 扩域不改秩；和不为零的块可逆，和为零的块等价于代数 $A = \overline{\mathbb{F}}_2[y_1,\dots,y_D]/(y_i^{b_i})$ 上的乘 $u=\sum y_i$。取最大块 $b_r$ 并令 $J=(y_i^{b_i}:i\ne r)$；因各 $b_i\mid b_r$ 皆为 $2$ 的幂，故 $u^{b_r} = y_r^{b_r} + \sum_{i\ne r} y_i^{b_r} \equiv y_r^{b_r} \pmod J$，即理想 $(y_r^{b_r}, J) = (u^{b_r}, J)$（在 $A$ 内 $u^{b_r}=0$），配逆代换 $y_r = u + \sum_{i\ne r} y_i$ 保持截断关系，核由 $u^{b_r-1}\prod_{i\ne r}y_i^{e_i}$ 张成，维数 $(\prod b_i)/\max b_i$；求和减 $\kappa=1$ 即证。
(3) 二维 $\lambda_1=\lambda_2$，记 $g=\gcd(m_1,m_2)$，零元组给 $\min(a_1,a_2)$，$(g-1)/2$ 个公共非零根各给 $2\min(a_1,a_2)$，总核维 $g\min(a_1,a_2)=\gcd(L_1,L_2)$。
(4) 在 $\mathbb{F}_{32}=\mathbb{F}_2[t]/(t^5+t^4+t^2+t+1)$ 中设 $\alpha=t$，有 $Q_{11}(\alpha)=0$、$\beta=\alpha+1$ 为 $x^5+x^2+1\mid Q_{31}$ 的根，$1+\alpha+\beta=0$ 及其含本身在内长度 $5$ 的 Frobenius 轨道各贡献 $4$ 得 $\dim\mathcal{B}=20$；三例均经全图 GF(2) 消元与分裂域双路复核（表 1）。
(5) $D=1$ 为树立即成立（空 $\operatorname{lcm}=1$）。$D\ge 2$ 时 $2^{d_i}\equiv\pm 1\pmod{L_i}$ 使 $z^{2^{d_i}}=z^{\pm 1}$ 固定 $z+z^{-1}$，故 $\Lambda_{L_i}\subseteq\mathbb{F}_{2^{d_i}}$。由 $\sum\lambda_j=0$ 及 $d_j$ 两两互素得 $\lambda_i\in\mathbb{F}_{2^{d_i}}\cap\mathbb{F}_{2^{\operatorname{lcm}_{j\ne i}d_j}}=\mathbb{F}_2$；而 $1\in\Lambda_{L_i}\iff 3\mid L_i$，至多一个 $1$ 无法凑零，故全零。对梅森数 $L_i=2^{q_i}-1$（奇 $q_i\ge 3$），$L_i\equiv 1\pmod 3$。$\square$

| 三维 / 四维网格 | 顶点数 $N$ | 直接 $\operatorname{rank}_{\mathbb{F}_2}(L)$ | 分裂域 / 判据 | 非零零和元组数 | $\dim_{\mathbb{F}_2}\mathcal{B}$ | 弹道 $s_T$ |
|---|---:|---:|---|---:|---:|---|
| $(3,11,31)$ | $1{,}023$ | $1{,}002$ | $\mathbb{F}_{2^5}$ ($x^5+x^4+x^2+x+1$) | $5$（每组 $\times 4$） | **$20$** | 非全速（共振） |
| $(7,19,27)$ | $3{,}591$ | $3{,}554$ | $\mathbb{F}_{2^9}$ ($x^9+x^4+1$) | $9$（每组 $\times 4$） | **$36$** | 非全速（共振） |
| $(9,11,31)$ | $3{,}069$ | $3{,}048$ | $\mathbb{F}_{2^{15}}$ ($x^{15}+x+1$，继承 $3\mid 9$) | $5$（每组 $\times 4$） | **$20$** | 非全速（共振） |
| $(3,5,7)$ | $105$ | $104$ | 定理 3(5), $d=(1,2,3)$ | $0$ | **$0$** | $104\,T$（$\forall T\ge 1$） |
| $(3,7,31)$ | $651$ | $650$ | 定理 3(5), $d=(1,3,5)$ | $0$ | **$0$** | $650\,T$（$\forall T\ge 1$） |
| $(5,7,31)$ | $1{,}085$ | $1{,}084$ | 定理 3(5), $d=(2,3,5)$ | $0$ | **$0$** | $1{,}084\,T$（$\forall T\ge 1$） |
| $(7,31,127,2047)$ | $56{,}413{,}273$ | （代数证书） | 梅森 $q=(3,5,7,11)$ | $0$ | **$0$** | $(N-1)T$（$\forall T\ge 1$） |

*表 1：三维两两互素奇反例与 Frobenius/梅森零双圈全速弹道盒对照表。*

---

## 5. 边界缺陷扰动、二维热力学极限与宇称相图

### 5.1 局域边界缺陷递推与任意二维 $L \times L$ 极限

**定理 4（局域边界缺陷递推与任意二维 $L\times L$ 热力学极限）。**
1. 设 $G=(V, E_{\mathrm{core}}\sqcup F)$，缺边数 $m=|F|$，端点集 $A=V(F)$。记 $U_0 = U_{G_{\mathrm{core}}}H^{\otimes N}$、$D=\prod_{e\in F}\exp(i\frac{\pi}{8}Z_e)$、$U=DU_0$ 及 $E_j := U^j U_0^{-j}$。令 $S_0=\varnothing$、$S_{j+1} = A\cup N_{\mathrm{core}}[S_j]$（其中闭邻域 $N_{\mathrm{core}}[S]:=S\cup\{v:\exists u\in S,\{u,v\}\in E_{\mathrm{core}}\}$）、触边集 $E_{\mathrm{core}}(S_j):=\{e\in E_{\mathrm{core}}:e\cap S_j\ne\varnothing\}$ 及 $B_j = \prod_{e\in E_{\mathrm{core}}(S_j)}\exp(i\frac{\pi}{8}Z_e)$，则 $\operatorname{supp}(E_j)\subseteq S_j$ 且
   $$E_{j+1} = D \cdot B_j\big(H^{\otimes S_j} E_j H^{\otimes S_j}\big) B_j^\dagger, \qquad \mathcal{T}_{\mathrm{borrowed}}(U^T) \ge s_T(U) \ge s_T(U_0) - Tm - 2\sum_{j=0}^{T-1}|E_{\mathrm{core}}(S_j)|.$$
2. 对任意开边界二维方格 $P_L\square P_L$（$L\ge 3$，奇偶皆可），取 $w=L$（$L$ 奇）或 $w=L-1$（$L$ 偶）、$h=w-2$，记 $U_L := U_{\mathrm{KIM}}(P_L\square P_L)$，则
   $$\mathcal{T}_{\mathrm{borrowed}}(U_L^T) \ge s_T(U_L) \ge (wh-1)T - 8LT^2 \ge \big((L-1)(L-3)-1\big)T - 8LT^2.$$
   从而沿任意 $T = o(L)$ 序列，$\lim s_T(U_L)/(L^2 T) = 1$，且借用辅助门密度满足 $1 \le \liminf \le \limsup \le 2$；对任意固定 $T \ge 1$，空间门密度极限 $\lim_{L\to\infty}\mathcal{T}_{\mathrm{borrowed}}(U_L^T)/(L^2 T) \in [1, 2]$ 存在。

*证明.* (1) $E_{j+1} = D U_0 E_j U_0^\dagger$；先以 $H^{\otimes N}$ 共轭消去外部 Hadamard 得 $X_j = H^{\otimes S_j} E_j H^{\otimes S_j}$（支撑仍在 $S_j$），再分拆 $U_{G_{\mathrm{core}}} = B_j C_j$ 使 $[C_j, X_j]=[C_j, B_j]=0$ 即得精确递推。由引理 1 累加得 $\mathcal{T}_{\mathrm{borrowed}}(E_T) \le Tm + 2\sum_{j=0}^{T-1}|E_{\mathrm{core}}(S_j)|$，再由 $U_0^T = E_T^\dagger U^T$、$s(E_T^\dagger)=s(E_T)$ 与 $s$ 次可加性即证。
(2) 保留角部 $w\times h$ 互素奇核（外围孤点仅受 $H$ 作用）：奇 $L$ 删 $2$ 行（$m=4L-2$ 边），偶 $L$ 删 $1$ 列 $3$ 行（$m=8L-10$ 边）；核心顶点集 $V_{\mathrm{core}}$（不含外围孤点）内至多两条宽 $j$ 的边条，每条平行与垂直触边各 $\le jL$，故 $|E_{\mathrm{core}}(S_j)| \le 4jL$，总损 $\le 8LT + 4LT(T-1) \le 8LT^2$。结合定理 2、定理 3(3) 及上界 $s_1 \le L^2-1$、$|E|<2L^2$ 即得密度极限。固定 $T$ 时以 $b\times b$ 块铺砖删去 $O(L^2/b + bL)$ 边，由最大度 $4$ 与反向应用 (1) 得 $\mathcal{T}_{\mathrm{borrowed}}(U_L^T)/(L^2 T) \le \mathcal{T}_{\mathrm{borrowed}}(U_b^T)/(b^2 T) + O_T(1/b + b/L)$，先令 $L\to\infty$ 再沿下极限子列令 $b\to\infty$ 即证极限存在。$\square$

### 5.2 宇称相图、$P_4$ 全时间严证与 $C_4$ 紧 $\mathfrak{d}=1$ 界

**定理 5（偶数微格复苏、$P_4$ 全时间严证与 $C_4$ 紧拉格朗日次数）。**
1. 精确 $\mathbb{Z}[\rho]$ PTM 演化证得：$P_2$（$\dim\mathcal{B}=0$）最小 Clifford / PTM 恒等复苏为 $4 / 16$；$K_4$（$\dim\mathcal{B}=2$）为 $12 / 48$；$C_4$（$2\times 2$ 方格，$\dim\mathcal{B}=1$）的 $T=1..28$ 轨迹为 $2,4,6,6,6,6,6,6,6,4,4,2,4,4,6,6,6,6,6,6,6,4,2,0,2,4,6,6$，**最小 Clifford 与最小 PTM 恒等复苏同为 $T=24$**（$R_{U^{24}}=I_{256}$）。
2. 对 $4$-比特开链 $P_4$，$s_1(U_{\mathrm{KIM}}(P_4))=3$，且对**一切 $T\ge 2$** 精确成立 $s_T(U_{\mathrm{KIM}}(P_4)) = T + 4$。
3. 对一切连通二分零双圈图 $G$，单拍 $U_G$（以及经辛置换 $H^{\otimes N}$ 作用的 $U_{\mathrm{KIM}}(G)$）顶层为仿射拉格朗日子空间，故 $\mathfrak{d}(f_{U_G}) = \mathfrak{d}(f_{U_{\mathrm{KIM}}(G)}) = 0$（已在 $2\times 3$ 与 $3\times 5$ 穷举复验）；相反在 $C_4$（$\dim\mathcal{B}=1, s=2$）上约化顶层支撑含 $56$ 点、周期空间仅 $1$ 维给出 $\mathfrak{d}\ge 1$，而提升拉格朗日叶给出 $\mathfrak{d}\le 1$，故 $\mathfrak{d}(f_{U_{C_4}}) = \mathfrak{d}(f_{U_{\mathrm{KIM}}(C_4)}) = 1$，结合 [CRG-II, Theorem 1 & Proposition 1]（及注 2 自含证明）得紧等式 $\mathcal{T}_{\mathrm{borrowed}}(U_{C_4}) = \mathcal{T}(U_{C_4}) = 4 > 2 = s(U_{C_4})$。

*证明.* (1) 见 `verify_paper3_kim_bicycle.py` Part D（注：实际幺正 $U$ 的 PTM 若矩阵元落入 $\mathbb{Z}[\rho]$ 且 $s=0$，则必为 Clifford——列元 $a_i+b_i\rho$ 的单位范数常数项满足 $\sum_i(a_i^2+2b_i^2)=1$，迫使 $R$ 为正规化泡利群的带符号置换阵）。(2) 将 $R_{U_{\mathrm{KIM}}(P_4)}$ 的 $256$ 个泡利态划分为 $15$ 个闭块（大小 $\{1,1,2,8,8,8,8,12,12,16,16,32,36,48,48\}$），设 $A=\rho R$、$D_j=4A^j=\rho^{j+4}R^j$。逐块验证 $D_0,\dots,D_r\in\mathbb{Z}[\rho]^{r\times r}$ 并经牛顿恒等式 $4kc_k=-\sum_{i=1}^k c_{k-i}\operatorname{Tr}(D_i)$ 求得 $\mathbb{Z}[\rho]$-整系数首一特征多项式；先在分式域 $\mathbb{Q}(\rho)$ 对 $A$ 用 Cayley–Hamilton 并乘 $4A^j$ 得 $\mathbb{Z}[\rho]$-整递推 $D_{j+r}=-\sum_{k=1}^r c_k D_{j+r-k}$，证出所有 $T\ge 0$ 皆有 $s_T\le T+4$；再在含 $(a,b)=(0,5)$ 的 $36$ 维见证块上把整递推模 $\rho$ 约化，由 $D_2,\dots,D_{36}\not\equiv 0\pmod\rho$ 且 $\chi_A(x)\equiv x^{36}+x^{35}\pmod\rho$ 得 $D_{j+36}\equiv D_{j+35}\pmod\rho$，归纳即证一切 $T\ge 2$ 皆有 $s_T = T+4$。(3) 商掉余各向同性子空间 $C := \{a'=a\}\subset W\oplus W$ 的根基 $\{(0,b,0,b)\}$ 后，零双圈顶层的**方向空间** $\langle\mathbf{1}\rangle\times\mathbf{1}^\perp$ 满半维且等方，故原像为仿射拉格朗日平面、$\mathfrak{d}=0$；而 $C_4$ 约化周期空间仅 $1$ 维（原空间完整周期维 $\le 1+4=5 < 8$），故 $\mathfrak{d}\ge 1$。为证上界 $\mathfrak{d}\le 1$，取 $C$ 内 $\langle\mathbf{1}\rangle\times\mathbf{1}^\perp$ 的 $8$ 维完全原像拉格朗日空间 $\mathcal{L}_0$：与 $C$ 不交、$c=b\oplus b'$ 奇重或非峰 $a$ 的叶截面均为空；其余各叶上 $a$ 与 $a\oplus\mathbf{1}$ 诱导出同一割图，$b\in\mathbb{F}_2^4$ 自由（$4$ 维），仅 $c$ 因子受限于 $3$ 维空间 $\mathbf{1}^\perp$ 内的一个 $2$ 维子空间（$4$ 点）——对 $12$ 个两边割为无圈边界像 $\operatorname{im}(B_{G_a})$，对 $2$ 个四边割（$G_a=C_4$）因 $q(E(C_4))=0$，圈陪集和 $1+(-1)^{|F|}$ 恰保留 $3$ 维偶基数边空间 $D := \{F\subseteq E(C_4) : |F| \text{ 偶}\}$（$\ker(\partial|_D)=\langle E(C_4)\rangle$），其顶点空间像 $\partial(D)\cong D/\langle E(C_4)\rangle$ 为 $2$ 维子空间（循环顶点掩码 $\{0,5,10,15\}$）。因此整叶非空交集为 $8$ 维叶内的 $(1+4+2)=7$ 维仿射超平面，指示函数次数 $\le 1$，故 $\mathfrak{d}(f_{U_{C_4}})=1$；结合 $4$-门实现得 $4 \ge \mathcal{T}_{\mathrm{borrowed}}(U_{C_4}) \ge 2+1+1 = 4$。$\square$

*注 2（不依赖外引的 $\mathcal{T}_{\mathrm{borrowed}}(U_{C_4}) \ge 4$ 自含证明）。* 若 $U_{C_4}\otimes I_{2^a}$ 可用 $t\le 3$ 枚 $T^{\pm 1}$ 门实现，经 Clifford 共轭改写为 $t$ 个泡利轴 $\pi/8$ 旋转接末尾 Clifford（记其辛作用为 $S$）：若诸轴张成维数 $r\le 2$，其公共中心化子 $Q\subset\mathbb{F}_2^{2(4+a)}$ 维数为 $8+2a-r \ge 6+2a$，每个 $q\in Q$ 与全部旋转对易，故经电路共轭把 $H_q\mapsto\pm H_{Sq}$（非零 PTM 项相位比为实单位），从而 $\{(q, Sq) : q\in Q\}$ 构成顶层支撑的 $8+2a-r \ge 6+2a$ 维单射平移周期子空间，与精确完整周期维 $5+2a$ 矛盾；若 $t=3$ 且三轴线性无关，辛非退化保证存在与三轴均反对易的输入泡利，不翻转支幅度为 $\pm\rho^{-3}$ 且线性无关排除其余支碰撞至同一输出，与 $s(U_{C_4})=2$ 矛盾。

| 图 $G$ | 顶点数 $N$ | $\dim_{\mathbb{F}_2}\mathcal{B}(G)$ | $s_T(U_{\mathrm{KIM}}(G))$ 或已证界 | Clifford / PTM 恒等周期 | 动力学相 |
|---|---:|---:|---|---|---|
| $P_2$ | $2$ | $0$ | $1,2,1,0,\dots$ | $4$ / $16$ | 偶数精确复苏 |
| $C_4$（$2\times 2$） | $4$ | $1$ | 有界 $\le 6$ | $24$ / $24$ | 精确 PTM 恒等复苏（$\mathfrak{d}=1$） |
| $K_4$ | $4$ | **$2$** | 有界 $\le 6$ | $12$ / $48$ | 非二分精确复苏 |
| $P_4$ | $4$ | $0$ | $s_1=3$；$T+4$（$\forall T\ge 2$） | $\infty$ | 偶数减斜率弹道（全时间严证） |
| 奇数树（$N > 1$） | 奇 $> 1$ | $0$ | $(N-1)T$（$\forall T\ge 1$） | $\infty$ | **零间隙精确编译** $\mathcal{T}_{\mathrm{borrowed}}=\mathcal{T}=(N-1)T$ |
| 互素奇二维格（$N > 1$） | 奇 $> 1$ | $0$ | $(L_1 L_2 - 1)T$（$\forall T\ge 1$） | $\infty$ | 全速二维弹道 |
| 梅森 $D$ 维盒（定理 3(5)） | 奇 $> 1$ | $0$ | $(N-1)T$（$\forall T\ge 1$） | $\infty$ | 全速任意维弹道 |
| 任意二维方格 $P_L\square P_L$（$L\ge 3$） | $L^2$ | $L-1$ | $\ge((L-1)(L-3)-1)T-8LT^2$ | 未决（下界严格正时无复苏，含沿任意 $T=o(L)$ 序列最终无复苏） | 精确 $\operatorname{sde}_\rho$ 密度 $\to 1$（$T=o(L)$） |

*表 2：纯二体踢动 Ising 动力学 $U_{\mathrm{KIM}}(G)$ 算术相图。*

---

## 6. 范围边界、开放问题与精确整数验证证书

- 本文所有界控制**精确** PTM 分母指数 $s_T$ 及**精确**借用/无辅助 Clifford+$T$ 门数，不直接给出非零误差近似合成或近似稳定子秩 $\chi_\delta$（单步纯二体 Ising 淬火的 $\chi_\delta$ 见 [CRG-I, §5.3]），亦不覆盖未约束正交块的清洁辅助电路；$R_{U^m}=I$ 证得幺正模全局相位复苏 $U^m = e^{i\phi}I$。
- **开放问题：** (1) 收窄二维方格借用辅助门密度区间 $[1,2]$；(2) 确定更长偶数链 $P_{2k}$（$k\ge 3$）的精确斜率；(3) 将定理 4 推广至任意 $D\ge 3$ 立方盒 $P_L^{\square D}$。
- **精确整数验证套件：** 独立零浮点标准库脚本 `../code/verify_paper3_kim_bicycle.py` 核验以下有限实例与代数证书：
  - **SHA-256：** `beadb2b2fab310cb2e0eb5179245d75dc144069410c2a471e049bc704c00a167`
  - **运行命令：** `python3 -B -W error verify_paper3_kim_bicycle.py`（耗时约 $4.3\text{ s}$；拒绝 `-O`；对本版脚本作静态 AST 筛查确认零浮点/复数字面量、零真除法 `/`、仅限精确整数导入〔`math` 仅引 `gcd`〕）。
  - **核验覆盖：** Part A（$\mathbb{Z}[\zeta_{16}]$ 穷举 $64$ 对基乘法、多项卷积/相消校验与单 $T$ 边恒等式 + 单边 PTM 符号锚点与正交性 + 全部 $N\le 5$ 简单图 $b=0$ 共 $33{,}866$ 个 $(G,a)$ 割对与定理 1 秩公式一致性校验，及全部 $N\le 4$ 独立空间交、带全边边界审计与精确集合锁定的 $16{,}932$ 列全图边 $(G,a,b)$ 不变性与 $1{,}074$ 个零双圈顶层支撑检验）；Part B（$64$ 条路径多项式 + $324$ 个二维格直接对照 GF(2) 秩检验定理 3(3) $\gcd-1$ 公式 + $343$ 个三维格与 $8$ 个全新 3D/4D 混合奇偶与边界格〔$7$ 个混合奇偶 + $1$ 个全奇四维〕检验定理 3(2)）；Part C（三组三维反例双路校验 + 零双圈三维格直接秩 + 显式锁定 $q\in\{3,5,7,9,11\}$ 全部五项梅森 $\mathbb{F}_2[x]$ 证书含合数奇指数 $q=9$）；Part D（$P_3$ 全 PTM $T=1..12$、全部三类 $5$ 顶点树棋盘列 $T=1..10$ 含对角奇常数项、$P_2(4/16)$、$K_4(\dim\mathcal{B}=2, 12/48)$、$C_4(T=1..28, 24/24)$ 与 $P_4$ $15$-块全时间证书）；Part E（$C_4$ 配核心 $C_4\setminus\{e\}=P_4$ $256\times 256$ 逐列缺陷递推 $j=1..4$、二维精确未触及矩形等式及 $|E_{\mathrm{core}}(S_j)|\le 4jL$〔$L=3..20, j=0..6$〕、$C_4, 2\times 3, 3\times 5$ 单拍拉格朗日周期检验，以及 $C_4$ 全 $14$ 峰二维仿射平面 $c$-截面与 $\partial(D)=\{0,5,10,15\}$ 的 $\mathfrak{d}\le 1$ 校验）。

## 参考文献

- **[CRG-I]** Coglib Research Group, *Exact Thermodynamic-Limit $2$-Adic Floquet Complexity and Volume-Law Approximate Stabilizer Rank of Interacting Spin Systems*, Companion Paper I, Dec. 17, 2026, Zenodo Concept DOI `10.5281/zenodo.25321646`, `https://github.com/Hamiogian/floquet-magic-symplectic-synthesis`.
- **[CRG-II]** Coglib Research Group, *Symplectic Lagrangian Degree, Coisotropic Reduction, Universal Degree-$3$ Short-Word Exclusion, and Dual-Embedding Minor Bounds for Clifford+$T$ Synthesis*, Companion Paper II, Dec. 17, 2026, Zenodo Concept DOI `10.5281/zenodo.25321646`.
- **[GKMR14]** D. Gosset, V. Kliuchnikov, M. Mosca, and V. Russo, *An algorithm for the $T$-count*, Quantum Inf. Comput. **14**(15–16), 1261–1276 (2014), arXiv:1308.4134.
- **[RR78]** P. Rosenstiehl and R. C. Read, *On the principal edge tripartition of a graph*, Ann. Discrete Math. **3**, 195–226 (1978).
- **[Sha75]** H. Shank, *The theory of left-right paths*, in *Combinatorial Mathematics III*, Lecture Notes in Math. **452**, Springer (1975), pp. 42–54.
