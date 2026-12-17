# 任意维无条件有限保真度交叉纠缠下界与精确的 $3 \to \sqrt{5} \to 2 \to \sqrt{3}$ 支数相变阶梯

**作者：** Coglib 课题组（Coglib Research Group）  
**日期：** 2026 年 12 月 17 日（Phase 2 技术记录 —— Paper IV）  
**精确验证套件：** `../code/verify_paper4_crossing_entanglement.py`（纯整数与向外舍入 `Fraction` 有理区间运算、零浮点、通过 `python3 -B -W error`、拒绝 `-O`；SHA-256 见第 5 节）

> **归属、范围与文献依赖声明：** 本文全部定理、证明与精确有理/组合证书均由 **Coglib 课题组**（横跨 Gemini 4 Neon 与 GPT-6.3 Astra 两个 AI 模型家族协同推演并开展对抗审校）产出，不主张任何人类个人署名。本文仅作为开放、未经正式同行评议的技术记录公开发布，不与同期文献争夺正式期刊发表或泛化的优先权；我们诚挚欢迎人类研究者独立核验、重构、拓展或整合这些结果，并在遵循期刊署名与披露规范（适当处透明引述本记录）的前提下，以自身学术责任将其带入正式同行评议文献。**明确外部文献依赖：** 本文显式依赖 OpenAI 的 *Euclidean geometry in the asymptotic spectrum of tensors* [ETG26]（二元对角平均宽度定价 `thm:flatlaw`、普通张量和定价不等式 `eq:price-ordinary-sum` 与偏移交叉分解 `thm:crossing`）以及 *Arithmetic tensor geometry* [ATG26]（任意正整数维数 $d$ 模谱 $d$-平坦的无条件存在性 `modular:thm:flat`〔第 15 节 L5102–5532 闭合归纳〕与共享标签相关性界 `modular:thm:hyperedge`）四组（五个来源结果）引用输入。在接受上述外部输入的前提下，本文全部结果对一切有限维数 $d \ge 2$ 无条件成立，无需任何未决平坦存在性猜想。

---

## 摘要

跨不相容二分割的张量网络态线性叠加（“交叉纠缠”）能够绕开标准单割施密特秩论证。结合欧氏谱定价体系 [ETG26] 与算术张量几何的共享标签相关性定理及任意维模谱平坦无条件存在性 [ATG26]，本文确立了任意维数 $d \ge 2$ 下 $K$-支交叉纠缠叠加的显式、非渐近、有限保真度下界，并对交叉多胞体族与三均衡通道族（定理 2 与定理 4）通过递归偏移交叉上界匹配其渐近主项指数：

1. **主几何有限保真度下界（定理 1）：** 对任意中心对称单位终端集 $S = \{\pm v_1, \dots, \pm v_M\} \subset \mathbb{S}^{d-1} \subset \mathbb{R}^d$（$M \ge 2$）、对跖贝尔通道目标态 $|Y\rangle = \bigotimes_{j=1}^M |\Phi^+\rangle_{v_j, -v_j}^{\otimes t_j}$（$t_j \in \mathbb{Z}_{>0}, s := \sum_j t_j$）及非空有限过原点开半空间对跖割族 $\mathcal{C}$（最小合成向量范数 $a := \min_{r\in\mathcal{C}}\|\sum_{j=1}^M t_j \sigma_{r,j} v_j\|_2 > 0$），任何归一化 $K$-支叠加态 $|X\rangle = \sum_{k=1}^K |T_k\rangle$（各支无需归一或正交、允许零支与相消），只要每支在某个 $r_k \in \mathcal{C}$ 上的展平秩不超过 $R$ 且平方保真度 $F := |\langle X | Y\rangle|^2 > 0$，必满足
   $$\log_2 R \;\ge\; \max\!\Big\{0,\; a - \sqrt{s\,\Delta(S)\,\log_2(K/F)}\Big\},$$
   其中 $\Delta(S) = \sqrt{2\pi}\,\mathbb{E}_{g\sim\mathcal{N}(0,I_d)}[\max_{v\in S}\langle g, v\rangle]$ 为归一化高斯宽度。证明借助全区间 $c\in[-1,1]$ 成立的精确二次根式上界 $\sqrt{1-2\epsilon c+\epsilon^2} \le 1-\epsilon c+\epsilon^2/2$。

2. **任意维交叉多胞体与递归渐近最优性（定理 2）：** 在 $d$ 维正交交叉多胞体 $S_d = \{\pm e_1, \dots, \pm e_d\}$ 及全部 $2^{d-1}$ 个对跖卦限割上，
   $$\log_2 R \;\ge\; \max\!\Big\{0,\; \|t\|_2 - \sqrt{\Delta_d\,\|t\|_1\,\log_2(K/F)}\Big\}, \qquad \Delta_2 = 2\sqrt{2}, \qquad \Delta_3 = \frac{12\sqrt{2}}{\pi}\arctan\!\left(\frac{1}{\sqrt{2}}\right) = \frac{6\sqrt{2}}{\pi}\arccos\!\left(\frac{1}{3}\right) \approx 3.324759.$$
   递归迭代 $\delta=0$ 偏移交叉分解 [ETG26, `thm:crossing`] 仅用 $K = 2^{d-1}$ 支即在精确保真度 $F = 1$ 下匹配渐近主项指数：对**一切**固定 $d \ge 2$、任意 $t \in \mathbb{Z}_{>0}^d$、固定 $F_0 \in (0, 1]$ 及固定 $K \ge 2^{d-1}$，恒有 $\lim_{m\to\infty} m^{-1}\log_2 R_K^{(d)}(mt; F_0) = \|t\|_2$。

3. **平面正 $2M$-边形与分圆精确性（定理 3）：** 在平面正 $2M$-边形及其 $M$ 条直径半平面割（$j=1,\dots,M, r=0,\dots,M-1$；$\sigma_{r,j}=-1 \iff 1\le j\le r$）上，精确高斯宽度等于半周长 $\Delta_{2M}^{\mathrm{poly}} = 2M\sin(\frac{\pi}{2M})$；均衡权重 $t_1 = \cdots = t_M = m$ 借 $\mathbb{Z}[z]/(z^M+1)$ 中 $(1-z)\sum_{j=1}^M \sigma_{r,j}z^{j-1} = 2z^r$ 在全部 $M$ 条割上给出精确主项 $a_r = m/\sin(\frac{\pi}{2M})$。对正六边形（$M=3, \Delta_6^{\mathrm{poly}}=3$），有向半圆夹角 $(60^\circ, 60^\circ, 120^\circ)$ 给出均衡下界 $\log_2 R \ge \max\{0, 2m - 3\sqrt{m\log_2(K/F)}\}$。对任意三条相异对跖割，在无秩约束的一切 $3\times 3$ 半正定相关阵（$G\succeq 0, \operatorname{diag}(G)=\mathbf{1}$）上，$\max_{G\succeq 0,\, \operatorname{diag}(G)=\mathbf{1}}\min_{i\in\{1,2,3\}}\|V_i\|_2^2 = 4m^2$，且对每一固定维数 $d\ge 2$ 的单位向量放置同达 $4m^2$（固定有标号割后最优 Gram 阵唯一且秩 $2$，有序三元组 $(w_1,w_2,w_3)\in(\mathbb{S}^{d-1})^3$ 在 $O(d)$ 正交等价意义下唯一，由平面正六边形实现）。

4. **三均衡贝尔通道的完整零间隙支数相变阶梯（定理 4）：** 允许三通道 $|Y_3(m)\rangle$ 的**全部四条**对跖二分割，带符号置换群 $B_3$ 的传递性将任意 $L \in \{1, 2, 3, 4\}$ 条相异见证割精准对应至四类典范欧氏多胞体见证——一维区间（$L=1$）、二维十字（$L=2$）、正六边形（$L=3$）与三维八面体（$L=4$）——并在每一级均由显式 $F = 1$ 偏移交叉构造闭合渐近主项：对**一切**固定 $F_0 \in (0, 1]$ 与**一切**固定 $K \ge 1$，
   $$\lim_{m \to \infty} \frac{\log_2 R_K^{\mathrm{antipodal}}(m, m, m;\, F_0)}{m} \;=\; \begin{cases} 3, & K = 1, \\ \sqrt{5}, & K = 2, \\ 2, & K = 3, \\ \sqrt{3}, & K \ge 4. \end{cases}$$
   命题 1 同时给出初等单割换侧基准界 $\log_2 R \ge \max\{0, s - 2\max_B p(A,B) - \log_2(K/F)\}$，并证明定理 2–4 对一切全割族均衡情形（$d \ge 2$ 或 $M \ge 2$）严格改善其**渐近主项斜率**（同时给出小 $m$ 反例说明有限参数处并非无条件占优）。

---

## 1. 引言与外部文献输入

如何界定跨不相容二分割的 $K$-支张量网络叠加态 $|X\rangle = \sum_{k=1}^K |T_k\rangle$ 以有限保真度 $F = |\langle X | Y\rangle|^2 > 0$ 逼近多体纠缠态 $|Y\rangle$ 所需的公共展平秩 $R$，是张量网络与量子多体复杂性的核心问题。[ETG26, §6.1 Cor. 6.2] 曾对其 $\delta=0$ 构造所供对数维数 $nt+o(n), nu+o(n)$ 给出平面精确保真度（$F=1$）双割叠加的渐近下界 $\log_2 R \ge n\sqrt{t^2+u^2}-o(n)$；[ATG26] 则确立了任意正整数维数 $d$ 模谱 $d$-平坦的无条件存在性与有限保真度共享标签相关性界。结合显式 $\epsilon$ 优化与偏移交叉递归，只要几何固定且 $\Delta(S)\log_2(K/F)=o(s)$，本文有限保真度罚项即保持次线性 $o(s)$。

对正直径有限点集 $S \subset \mathbb{R}^d$ 与标准高斯 $g \sim \mathcal{N}(0, I_d)$，定义归一化高斯宽度 $\Delta(S) = \delta(S) = W(S) := \sqrt{2\pi}\,\mathbb{E}_{g\sim\mathcal{N}(0,I_d)}[\max_{v\in S}\langle g, v\rangle]$。（[ETG26, `ew.tex` L161–166, `hilbert.tex` L105–119] 在 $\operatorname{span}(S-a)$ 上对 $v-a$ 取高斯；正交投影不改标准高斯分布且平移线性项均值为零，故与 [ATG26, `spatial:thm:flatlaw` / `modular:eq:modwidth` L819–826] 全维归一化完全一致。）本文显式引用如下四组（五个来源结果）外部输入：
1. **任意维欧氏谱 $d$-平坦与连线定价**（[ETG26, `ew.tex` L161–166, `hilbert.tex` L105–119, `prices.tex` L44–48]；[ATG26, `modular:thm:flat` L1279–1281 与第 15 节 L5102–5532 闭合归纳]）：每个正整数 $d$ 存在带模比较的普通欧氏谱 $d$-平坦；谱点 $H$（零张量 $H(0)=-\infty$）上维数 $q$ 的连线定价 $\|x-y\|_2\log_2 q$，局域线性映射满足单调性，辅助点缩并满足价格次可加。
2. **普通张量和定价不等式**（[ETG26, `prices.tex` L118–131 `eq:price-ordinary-sum`]）：同一正直径输出点集 $S$ 上的同格式张量和满足 $H(\sum_{k=1}^K T_k) \le \max_k H(T_k) + \Delta(S)\log_2 K$（辅助点不并入 $S$）。
3. **共享标签相关性界**（[ATG26, `main.tex` L2013–2022 及定理 8.3 `modular:thm:hyperedge` L2381–2418]）：设 $Y$ 为点集 $S\subset\mathbb{R}^d$ 上总权重 $w(Y)=\sum_\nu\Delta(P_\nu)\log_2 q_\nu$ 的共享标签张量乘积（满足 $\#P_\nu \ge 2$、$q_\nu \ge 2$，此处二点连线 $q_j = 2^{t_j}\ge 2$ 自然满足），$X$ 为任意同格式非零复张量，平方绝对 Frobenius 余弦 $\gamma^2 := |\langle X,Y\rangle|^2/(\|X\|_2^2\|Y\|_2^2) > 0$，则在整个普通欧氏谱 $d$-平坦上取上确界满足 $\sup_H H(X) + \Delta(S)\log_2(\gamma^{-2}) \ge w(Y)$（对目标连线乘积归一后 $\gamma^2 = F$，无额外因子 $2$）。
4. **偏移交叉恒等式**（[ETG26, `curvature.tex` L21–38 `thm:crossing`]）：对任意 $t,u>0, S=t^2+u^2, |\delta|<S$，存在整系数分解 $E_{X_+X_-}(d_X)E_{Y_+Y_-}(d_Y)=T_++T_-$（$\log_2 d_X = nt+o(n), \log_2 d_Y = nu+o(n)$），$T_+$ 在 $X_+Y_+\mid X_-Y_-$ 上、$T_-$ 在 $X_+Y_-\mid X_-Y_+$ 上展平秩分别至多 $2^{n\sqrt{S+\delta}+o(n)}$ 与 $2^{n\sqrt{S-\delta}+o(n)}$。

---

## 2. 主几何有限保真度叠加下界

**引理 1（全区间二次根式上界）。** 对一切 $c \in [-1, 1]$ 与 $\epsilon \in [0, 1]$：(1) $1 - \epsilon c + \frac{\epsilon^2}{2} \ge \frac{1}{2} > 0$（当且仅当 $c = \epsilon = 1$ 取等）；(2) $\sqrt{1 - 2\epsilon c + \epsilon^2} \le 1 - \epsilon c + \frac{\epsilon^2}{2}$（当且仅当 $\epsilon = 0$ 或 $c = \epsilon/2$ 取等）。

*证明.* 显然 $1-\epsilon c + \epsilon^2/2 \ge \frac{1}{2} + \frac{1}{2}(1-\epsilon)^2 \ge \frac{1}{2}$，且 $(1-\epsilon c + \epsilon^2/2)^2 - (1-2\epsilon c+\epsilon^2) = \epsilon^2(c-\epsilon/2)^2 \ge 0$。$\square$

*注 1.* 全区间 $c\in[-1,1]$ 不可或缺——在正六边形 $(+,+,+)$ 割配权 $(4,1,1)$ 上，未归一化点积 $\langle v_3, 4v_1+v_2+v_3\rangle = -1/2 < 0$，除正范数后 $c_{r,3} < 0$。

**定理 1（主有限保真度交叉纠缠下界）。** 设 $S = \{\pm v_1, \dots, \pm v_M\} \subset \mathbb{S}^{d-1}$（$M\ge 2$，相异单位向量），目标态 $|Y\rangle = \bigotimes_{j=1}^M |\Phi^+\rangle_{v_j,-v_j}^{\otimes t_j}$（$t_j\in\mathbb{Z}_{>0}, s=\sum t_j$），$\mathcal{C}$ 为非空有限**过原点开半空间**对跖割族：每条割 $r\in\mathcal{C}$ 将 $S$ 分为 $A_r\mid(-A_r)$，$A_r=\{u_{r,1},\dots,u_{r,M}\}$（$u_{r,j}=\sigma_{r,j}v_j, \sigma_{r,j}\in\{\pm 1\}$），存在法向 $h_r\in\mathbb{R}^d$ 使 $\langle h_r, u_{r,j}\rangle > 0$（$\forall j$），保证 $V_r := \sum_{j=1}^M t_j u_{r,j} \ne 0$、$a_r := \|V_r\|_2 > 0$，令 $a := \min_{r\in\mathcal{C}} a_r$。对任意归一化 $K$-支叠加态 $|X\rangle = \sum_{k=1}^K |T_k\rangle$（各支在某个 $r_k\in\mathcal{C}$ 上展平秩 $\le R$，保真度 $F = |\langle X|Y\rangle|^2 > 0$），恒有
$$\log_2 R \;\ge\; \max\!\Big\{0,\; a - \sqrt{s\,\Delta(S)\,\log_2(K/F)}\Big\}.$$

*证明.* 任取平坦上谱点 $H$ 与 $\epsilon\in(0,1]$。零支 $H(0)=-\infty$ 自动满足上界；对非零支 $T_k$（割 $r$），令 $z_r=V_r/a_r$、$c_{r,j}=\langle u_{r,j}, z_r\rangle\in[-1,1]$，将分解中心置于 $\pm\epsilon z_r$（内连线长 $2\epsilon$、维数 $\le R$；外连线长 $\sqrt{1-2\epsilon c_{r,j}+\epsilon^2}$；辅助点与端点重合时就地合并）。由连线定价、局域映射单调性与引理 1 得 $H(T_k) \le 2s - 2\epsilon(a-\log_2 R) + s\epsilon^2$。合并 `eq:price-ordinary-sum` 与 `modular:thm:hyperedge`（$w(Y)=2s, C:=\Delta(S)\log_2(K/F)$）得 $\log_2 R \ge a - \frac{s\epsilon}{2} - \frac{C}{2\epsilon}$。对 $C=0$ 取 $\epsilon\to 0^+$，对 $0<C\le s$ 取 $\epsilon=\sqrt{C/s}\in(0,1]$，对 $C>s$ 注意 $a-\sqrt{sC} < 0 \le \log_2 R$ 即证。$\square$

---

## 3. 任意维交叉多胞体与递归渐近最优性

**引理 2（维数衔接交叉原语）。** 对任意 $t,u>0, |\delta|<S=t^2+u^2$ 与正整数序列 $D_X(m), D_Y(m)\ge 1$（$\log_2 D_X(m)=mt+o(m), \log_2 D_Y(m)=mu+o(m)$），存在对**一切 $m\ge 1$** 成立的精确分解 $E_{X_+X_-}(D_X(m))E_{Y_+Y_-}(D_Y(m))=T_+(m)+T_-(m)$，两支在 $X_+Y_+\mid X_-Y_-$ 与 $X_+Y_-\mid X_-Y_+$ 上的展平秩分别至多 $2^{m\sqrt{S+\delta}+o(m)}$ 与 $2^{m\sqrt{S-\delta}+o(m)}$。

*证明.* 对每个整数 $h\ge 1$ 取 $\eta_h := 1/h$ 与 $n_h(m) := \lceil(1+\eta_h)m\rceil$。固定 $h$ 时 [ETG26, `thm:crossing`] 给出两维均支配目标（$\log_2 d_X - \log_2 D_X = (t/h)m+o(m)$、$\log_2 d_Y - \log_2 D_Y = (u/h)m+o(m)$）且两支秩的上界指数分别至多为 $(1+1/h)m\sqrt{S\pm\delta}+o(m)$。递归选取严格递增**整数**阈值 $1\le M_1 < M_2 < \cdots$，使凡 $m\ge M_h$ 皆有 $d_X(n_h(m))\ge D_X(m)$、$d_Y(n_h(m))\ge D_Y(m)$ 且第 $h$ 级超出伸长主项 $(1+1/h)m\sqrt{S\pm\delta}$ 之外的 $o(m)$ 余项 $\le m/h$。对一切 $m\ge M_1$ 令 $h(m):=\max\{h\ge 1: M_h\le m\}$（于是 $h(m)\to\infty$），在第 $h(m)$ 级分解两端施坐标投影 $\Pi_X, \Pi_Y$（有限前缀 $m<M_1$ 用平凡精确分解 $(E(D_X)E(D_Y), 0)$）；由 $(\Pi_X\otimes\Pi_X)E(d_X)=E(D_X)$ 且局域投影不增割秩，全序列额外秩指数开销至多 $((\sqrt{S+|\delta|}+1)/h(m))m+O(1)=o(m)$。$\square$

**定理 2（任意维交叉多胞体下界与递归渐近最优性）。** 在 $d\ge 2$ 维交叉多胞体 $S_d = \{\pm e_1, \dots, \pm e_d\}\subset\mathbb{R}^d$ 上置目标态 $|Y_d(t)\rangle = \bigotimes_{j=1}^d |\Phi^+\rangle_{e_j,-e_j}^{\otimes t_j}$（$t\in\mathbb{Z}_{>0}^d$）并允许全部 $2^{d-1}$ 个对跖卦限割：
1. 对一切 $K\ge 1, F\in(0,1]$，$\log_2 R \ge \max\{0, \|t\|_2 - \sqrt{\Delta_d \|t\|_1 \log_2(K/F)}\}$，其中 $\Delta_d = \sqrt{2\pi}\int_0^\infty(1-\operatorname{erf}(x/\sqrt2)^d)\,dx$；特别地 $\Delta_2 = 2\sqrt{2}$ 且
   $$\Delta_3 = \frac{12\sqrt{2}}{\pi}\arctan\!\left(\frac{1}{\sqrt{2}}\right) = \frac{6\sqrt{2}}{\pi}\arccos\!\left(\frac{1}{3}\right) \in (3.3247585438,\; 3.3247585439).$$
2. 记 $R_K^{(d)}(mt; F_0)$ 为以 $K$ 支（允许零支）对跖卦限割叠加达到保真度 $\ge F_0$ 的最小公共秩上限。对一切固定 $d\ge 2$、$t\in\mathbb{Z}_{>0}^d$、固定 $F_0\in(0,1]$ 与固定 $K\ge 2^{d-1}$，$\lim_{m\to\infty} m^{-1}\log_2 R_K^{(d)}(mt; F_0) = \|t\|_2$（上界在 $F=1$、$K=2^{d-1}$ 支即已达成，多余支补零）。

*证明.* (1) 独立性给一般尾积分；$d=2$ 由 $\max(|g_1|,|g_2|)=\frac12(|g_1+g_2|+|g_1-g_2|)$ 得 $\mathbb{E}=2/\sqrt\pi \implies \Delta_2=2\sqrt2$；$d=3$ 分部积分得 $\Delta_3 = 12\sqrt{2/\pi}\int_0^\infty e^{-x^2}\operatorname{erf}(x/\sqrt2)\,dx$，令 $J(a)=\int_0^\infty e^{-x^2}\operatorname{erf}(ax)\,dx$，控制收敛求导得 $J'(a) = \frac{1}{\sqrt\pi(1+a^2)} \implies J(a)=(\arctan a)/\sqrt\pi$，由半角公式 $\cos(2\arctan(1/\sqrt2))=1/3$ 得精确闭式。
(2) 下界直接由 (1) 给出。上界设 $a_j = (\sum_{i=1}^j t_i^2)^{1/2}$ 对 $j=1,\dots,d$ 归纳：基例 $j=1$ 为单线 $E_1(2^{mt_1})$；对 $j\ge 2$，当前 $2^{j-2}$ 个父支 $\{T_\sigma\}$ 和为 $\bigotimes_{i=1}^{j-1} E_i(2^{mt_i})$ 且满足归纳假设 $\operatorname{rank}_\sigma(T_\sigma) \le 2^{m a_{j-1} + o(m)}$，取公共填充维数 $r_{j-1}(m) := \max(\lceil 2^{ma_{j-1}}\rceil, \max_\sigma \operatorname{rank}_\sigma T_\sigma)$（固定 $d$ 下有限个 $o(m)$ 的最大值仍为 $o(m)$，故 $\log_2 r_{j-1}(m) = ma_{j-1}+o(m)$）。将低秩或零支零填充写作 $T_\sigma = (L_\sigma\otimes R_\sigma)E(r_{j-1}(m))$，对 $E(r_{j-1}(m))\otimes E_j(2^{mt_j})$ 以 $(a_{j-1}, t_j, \delta=0)$ 用引理 2 拆为两子支（秩至多 $2^{ma_j+o(m)}$），接回完全位于新割各侧内部的 $L_\sigma, R_\sigma$ 得两子支之和为 $T_\sigma\otimes E_j(2^{mt_j})$，再对全部 $2^{j-2}$ 个父支求和即精确恢复 $\bigotimes_{i=1}^j E_i(2^{mt_i})$。终步归一得 $F=1$。$\square$

---

## 4. 正 $2M$-边形与完整的 $3 \to \sqrt{5} \to 2 \to \sqrt{3}$ 支数相变阶梯

### 4.1 平面正 $2M$-边形与正六边形半正定最优性

**定理 3（平面正 $2M$-边形与正六边形半正定最优性）。**
在平面单位圆上置 $S_{2M} = \{\pm v_1, \dots, \pm v_M\}$（$v_j = (\cos\frac{(j-1)\pi}{M}, \sin\frac{(j-1)\pi}{M}), j=1,\dots,M, M\ge 2$），配 $M$ 条直径半平面割 $\mathcal{C}_r$（$r=0,\dots,M-1$；$\sigma_{r,j}=-1$ 当且仅当 $1\le j\le r$，否则 $+1$）：
1. 平面正 $2M$-边形高斯宽度精确等于半周长 $\Delta_{2M}^{\mathrm{poly}} = 2M\sin(\frac{\pi}{2M})$；均衡权重 $t_1=\cdots=t_M=m$ 下借 $\mathbb{Z}[z]/(z^M+1)$ 中 $(1-z)\sum_{j=1}^M \sigma_{r,j}z^{j-1} = 2z^r$ 得 $\|V_r\|_2 = m/\sin(\frac{\pi}{2M})$，从而 $\log_2 R \ge \max\{0, m/\sin(\frac{\pi}{2M}) - \sqrt{2M^2\sin(\frac{\pi}{2M})m\log_2(K/F)}\}$。
2. 对正六边形（$M=3, \Delta_6^{\mathrm{poly}}=3$），半圆三向量 $0^\circ, 60^\circ, 120^\circ$ 在割 $(+,+,+), (-,+,+), (-,-,+)$ 上给出精确范数平方 $D+t_1t_2+t_2t_3-t_1t_3$、$D-t_1t_2+t_2t_3+t_1t_3$、$D+t_1t_2-t_2t_3+t_1t_3$（$D=\sum_i t_i^2$，例如 $(2,3,5)\mapsto(49,57,39)$），均衡下界 $\log_2 R \ge \max\{0, 2m - 3\sqrt{m\log_2(K/F)}\}$。对均衡 $(m,m,m)$ 通道的**任意三条相异对跖割**，在无秩约束的一切 $3\times 3$ 相关阵 $G\succeq 0$（$\operatorname{diag}(G)=\mathbf{1}$）上，$\max_{G\succeq 0,\, \operatorname{diag}(G)=\mathbf{1}}\min_{i\in\{1,2,3\}} \|V_i\|_2^2 = 4m^2$，且对每一固定维数 $d\ge 2$ 的单位向量放置 $(w_1,w_2,w_3)\in(\mathbb{S}^{d-1})^3$ 同达 $4m^2$（$d=1$ 时对跖符号最小值至多 $m^2$ 且六相异端点不可行）；固定有标号三割后最优 Gram 阵唯一（秩 $2$），且对每个固定 $d\ge 2$ 有序三元组 $(w_1,w_2,w_3)\in(\mathbb{S}^{d-1})^3$ 在 $O(d)$ 正交等价意义下唯一，由平面正六边形实现。

*证明.* (1) 极坐标扇区积分得 $\Delta_{2M}^{\mathrm{poly}} = \frac12(2M)\int_{-\pi/(2M)}^{\pi/(2M)}\cos\theta\,d\theta = 2M\sin(\frac{\pi}{2M})$；令 $z=e^{i\pi/M}$ 则 $v_j=z^{j-1}$，裂项即得 $(1-z)\sum_{j=1}^M\sigma_{r,j}z^{j-1}=2z^r$，取模并代定理 1 即毕。(2) 直接展开得三式（$(2,3,5)\mapsto(49,57,39)$）。为证均衡（记 $S_i:=\|V_i\|_2^2/m^2$，对应重标后的三割）半正定最优性，先经带符号重标把任意三条相异对跖割（等价于将唯一被省略的那条对跖割映至 $(+,+,-)\equiv(-,-,+)$）化为标准三元组 $\{(+,+,+),(-,+,+),(+,-,+)\}$：特别地，交换通道 $2, 3$（$w=(v_1,v_3,v_2)$）把正六边形三割 $\{(+,+,+),(-,+,+),(-,-,+)\}$ 映至 $\{(+,+,+),(-,+,+),(+,-,+)\}$（因 $(-,+,-)\equiv(+,-,+)$），并将 $G_{\mathrm{hex}}$ 化为 $G_{\mathrm{rel}}$（非对角元 $(a,b,c)=(-\frac12,\frac12,\frac12)$）。对任意相关阵 $G=\bigl(\begin{smallmatrix}1&a&b\\a&1&c\\b&c&1\end{smallmatrix}\bigr)\succeq 0$（$\operatorname{diag}(G)=\mathbf{1}$），三式为 $S_1=3+2(a+b+c)$、$S_2=3+2(-a-b+c)$、$S_3=3+2(-a+b-c)$。取非零证书向量 $u=(1,1,-1)^{\mathsf t}$（等号时的核向量），由 $u^{\mathsf t}Gu = 3+2a-2b-2c \ge 0$ 得 $S_1+S_2+S_3 = 12 - u^{\mathsf t}Gu \le 12$，故 $\min(S_1,S_2,S_3)\le 4$。取等必有 $S_1=S_2=S_3=4$，相减得 $4(a+b)=4(a+c)=0\implies b=c=-a$，代回 $S_1=3-2a=4$ 唯一解出 $a=-\frac12, b=c=\frac12$，即 $G=G_{\mathrm{rel}}=\frac12(3I-uu^{\mathsf t})$（特征值 $\frac32,\frac32,0$），从而 Gram 阵唯一；对固定 $d\ge 2$，由等 Gram 阵保一切线性组合范数（$\|Wx\|_2^2=x^{\mathsf t}Gx=\|W'x\|_2^2$），有序三元组 $(w_1,w_2,w_3)\in(\mathbb{S}^{d-1})^3$ 在 $O(d)$ 作用下唯一。$\square$

### 4.2 完整的 $3 \to \sqrt{5} \to 2 \to \sqrt{3}$ 支数相变阶梯

**定理 4（三均衡贝尔通道的完整零间隙支数相变阶梯）。** 对三均衡通道 $|Y_3(m)\rangle$ 允许全部四条对跖割 $\{(+,+,+), (-,+,+), (+,-,+), (-,-,+)\}$，设归一化 $K$-支叠加态 $|X\rangle = \sum_{k=1}^K |T_k\rangle$ 的每个非零支在所指派的见证割上展平秩 $\le R$、保真度 $F = |\langle X|Y_3(m)\rangle|^2 > 0$，且诸非零支共使用 $L \in \{1,2,3,4\}$ 条相异见证割（$L\le\min(K,4)$，可随 $m$ 变化）：
1. 对一切 $m\ge 1, K\ge 1, F\in(0,1]$，有限保真度下界分别由带符号置换群 $B_3$ 传递性（作用于四割为全对称群 $S_4$，轨道大小 $4,6,4,1$）归约为：
   - $L=1$：$\log_2 R \ge \max\{0,\; 3m-\log_2(K/F)\}$（单割 $A$ 上 $\operatorname{rank}_A X \le KR$，对 $2^{3m}$ 个相等施密特系数用 Cauchy–Schwarz 得 $2^{3m}F\le KR$）；
   - $L=2$：$\log_2 R \ge \max\{0,\; \sqrt{5}m - \sqrt{6\sqrt2\,m\log_2(K/F)}\}$（二维十字 $(2m,m)$）；
   - $L=3$：$\log_2 R \ge \max\{0,\; 2m - 3\sqrt{m\log_2(K/F)}\}$（正六边形）；
   - $L=4$：$\log_2 R \ge \max\{0,\; \sqrt{3}m - \sqrt{3\Delta_3\,m\log_2(K/F)}\}$（三维八面体）。
2. 记 $R_K^{\mathrm{antipodal}}(m,m,m; F_0)$ 为 $K$ 支（允许零支）对跖割叠加达保真度 $\ge F_0$ 的最小公共秩上限。对一切固定 $F_0\in(0,1]$ 与固定 $K\ge 1$，
   $$\lim_{m \to \infty} \frac{\log_2 R_K^{\mathrm{antipodal}}(m, m, m;\, F_0)}{m} = \begin{cases} 3, & K = 1,\\ \sqrt{5}, & K = 2,\\ 2, & K = 3,\\ \sqrt{3}, & K \ge 4,\end{cases}$$
   *证明：* 固定 $(K, F_0)$ 时 $L(m)\le\min(K,4)$，四档罚项一致为 $O(\sqrt{m})$ 且主项斜率严格递减 $3>\sqrt5>2>\sqrt3$，故由 (1) 立得匹配 $\liminf$ 下界。对应 $F=1$ 匹配上界：$K=1$ 平凡（秩 $2^{3m}$）；$K=2$ 合并同向两通道配 $(2,1,0)$ 用引理 2 拆割后局域拆回；$K=3$ 先以 $(1,1,-1)$ 拆 $1,3$ 通道得 $A+B$（同向支 $A$ 秩 $\le 2^{m+o(m)}$，故 $T_1:=A\otimes E_2(2^m)$ 在 $(+,+,+)$ 上秩 $\le 2^{2m+o(m)}$；反向支 $B$ 在 $(1^-,3^+)\mid(1^+,3^-)$ 上秩 $\le 2^{\sqrt3 m+o(m)}$，按定理 2(2) 规则零填充至公共维数 $r(m):=\max(\lceil 2^{\sqrt3 m}\rceil, \operatorname{rank}_{\mathrm{opp}}(B))$ 使精确满足 $\log_2 r(m)=\sqrt3 m+o(m)$ 并写作 $B=(L\otimes R')E(r(m))$），再对 $E(r(m))\otimes E_2(2^m)=B_1+B_2$ 用 $(\sqrt3,1,0)$ 施引理 2 拆割并置 $T_2:=(L\otimes R'\otimes I_{2^\pm})B_1, T_3:=(L\otimes R'\otimes I_{2^\pm})B_2$（$L,R'$ 完整留在 $(-,+,+)$ 与 $(-,-,+)$ 各自半侧内，三支和恒等于目标乘积，终步归一得 $F=1$）；$K\ge 4$ 由定理 2(2) 给出（多余支补零）。$\square$

| 相异见证割数 $L$（首次达到该主项的 $K$） | 典范多胞体见证 | 宽度 $\Delta$ | 有限保真度下界（$\log_2 R$） | 精确渐近极限 |
|---|---|---:|---|---:|
| $L=1$（$K=1$） | 一维区间 | — | $\max\{0,\; 3m - \log_2(K/F)\}$ | **$3$** |
| $L=2$（$K=2$） | 二维十字 $(2m, m)$ | $2\sqrt{2}$ | $\max\{0,\; \sqrt{5}\,m - \sqrt{6\sqrt{2}\,m\log_2(K/F)}\}$ | **$\sqrt{5} \approx 2.2361$** |
| $L=3$（$K=3$） | 平面正六边形 | $3$ | $\max\{0,\; 2m - 3\sqrt{m\log_2(K/F)}\}$ | **$2$** |
| $L=4$（$K\ge 4$） | 三维八面体 | $\frac{6\sqrt{2}}{\pi}\arccos(1/3)$ | $\max\{0,\; \sqrt{3}\,m - \sqrt{3\Delta_3\,m\log_2(K/F)}\}$ | **$\sqrt{3} \approx 1.7321$** |

*表 1：三均衡贝尔通道 $|Y_3(m)\rangle$ 的完整零间隙支数相变阶梯。*

---

## 5. 单割换侧基准、开放问题与精确验证证书

**命题 1（初等单割换侧基准界）。** 固定允许割 $A\in\mathcal{C}$，记 $p(A,B)\le s/2$ 为 $A,B$ 间换侧通道的最小总权（模全局翻号），则任何满足每支在允许割上秩 $\le R$ 且保真度 $F>0$ 的归一化 $K$-支叠加态满足 $\log_2 R \ge \max\{0,\; s - 2\max_{B\in\mathcal{C}} p(A,B) - \log_2(K/F)\}$。*证明：* 两侧各移维数 $2^{p(A,B)}$ 的腿使割 $B$ 上秩 $R$ 的支在割 $A$ 上秩至多 $R\cdot 2^{2p(A,B)}$，求和得 $\operatorname{rank}_A X \le KR\cdot 2^{2\max_B p(A,B)}$，与 $|Y\rangle$ 的 $2^s$ 个相等施密特系数做 Cauchy–Schwarz 即得。在全割族均衡 $d$ 维交叉多胞体与正 $2M$-边形上（固定 $K$ 且 $F \ge F_0 > 0$），$\max p = \lfloor d/2\rfloor m$（或 $\lfloor M/2\rfloor m$），故偶 $d$/偶 $M$ 渐近主项斜率为 $0$，奇 $d$/奇 $M$ 渐近主项斜率为 $1$（主项 $m$；有限参数处仅在 $m > \log_2(K/F)$ 时非零）。$\square$

**渐近占优与小 $m$ 边界说明：** 对固定 $(K, F_0)$ 及一切全割族均衡情形（$d\ge 2$ 或 $M\ge 2$），定理 2–4 均严格改善命题 1 的**渐近主项斜率**（偶 $d$/偶 $M$ 斜率 $0$、奇 $d$/奇 $M$ 斜率 $1$〔主项 $m$〕）；而在极小 $m$ 处，扣减次线性罚项后的几何下界可能低于换侧界（例如正六边形 $m=5, K=2, F=1$ 时几何下界为 $10-\sqrt{45}\approx 3.292 < 4$，换侧界为 $4$）。中等规模如 $m=100, F=1/16$ 时：3D 八面体（$K=4, \log_2(K/F)=6$）由定理 2(1) 给出 $\log_2 R \ge B_{\mathrm{oct}} := 100\sqrt{3} - \sqrt{1800\,\Delta_3}$，其中 $95.845 < B_{\mathrm{oct}} < 95.846$（严格 $>95.8$ 比特）；正六边形（$K=3, K/F=48<64$）保守取 $q=6$ 给出 $\log_2 R \ge B_{\mathrm{hex}} := 200 - 3\sqrt{600} > 126.515$ 比特，同时超过精确换侧界 $100-\log_2 48\approx 94.415$ 比特与放宽换侧界 $94$ 比特逾 $32$ 比特。

**开放问题：** (1) 判定 $M\ge 4$ 正 $2M$-边形下界 $m/\sin(\frac{\pi}{2M})$ 是否渐近紧（如 $M=4$ 正八边形指数 $\sqrt{4+2\sqrt2}\approx 2.6131$）；(2) 建立四均衡贝尔通道（$L\in\{1,\dots,8\}$）的完整支数相变阶梯；(3) 给出具显式次线性开销的有限 $m$ 构造性上界。

**精确有理与组合验证套件：** 独立零浮点标准库脚本 `../code/verify_paper4_crossing_entanglement.py` 核验以下有限实例、向外舍入有理区间与代数/组合证书：
- **SHA-256：** `d2b24e7f5b8ba6af1b4c6b2206a6d3247aaddf68402def10e541630f11ef0b12`
- **运行命令：** `python3 -B -W error verify_paper4_crossing_entanglement.py`（耗时约 $1.5\text{ s}$；拒绝 `-O`；对本版脚本作静态 AST 筛查确认零浮点/复数字面量与零 `Decimal`/`math` 导入；运行时以显式 `TypeError`/`ValueError` 保护 `sin_bounds` 与 `sqrt_rat_bounds` 的类型与单调域）。
- **核验覆盖：** Part A（单点与非退化 $\pi/(2M)$ 区间〔$M=2..8$〕交替级数严格嵌套检验——含 $20$ 项严格嵌套包围 $22$ 项非退化区间以阻断 `atan`/`sqrt2*atan`/`sin` 内缩误差、有效上边界 $x_{\mathrm{hi}}=1$ 单点与区间校验、显式 `TypeError`/`ValueError` 拒跑检验含零阶与负阶、`sqrt_rat_bounds` 精确格点与极小正数校验、Machin $\pi$、半角恒等式 $(1-1/2)/(1+1/2)=1/3$ 与 $\Delta_2, \Delta_3, \Delta_{2M}^{\mathrm{poly}}$〔$M=2,3,4$〕向外舍入有理包围）；Part B（定次数网格上的二次根式多项式恒等式、六边形负未归一化点积见证 $(4,1,1)$、$1$-基 $M=2..16$ 分圆恒等式、六边形 Gram 范数 $(2,3,5)\mapsto(49,57,39)$、通道置换桥至 $G_{\mathrm{rel}}=\frac12(3I-uu^{\mathsf t})$ 特征多项式、$3\times 3$ 精确行列式〔$\det=-32\ne 0$〕/ Cramer 法则与直接作用于 $M_{\mathrm{lin}}$ 的独立符号行差消元唯一性证明，以及定次数网格上的对偶仿射恒等式）；Part C（$B_3$ 作用 $S_4$ 与轨道大小 $4/6/4/1$、规范化前强制检验严格 $3:3$ 对跖成员资格的显式 $6$-端点 $K=2$ 合并/拆回与 $K=3$〔含首支参数推导〕，以及非均衡与均衡双组权重 $d=2..6$ 递归割兼容校验）；Part D（$d, M=2..8$ 换侧主项斜率对照、无截断锁定小 $m$ 实例 $(m,K,F)=(5,2,1)$ 断言 $(4,10,45)$ 与 $36<45$，以及 $m=100, F=1/16$ 下界表达式 $B_{\mathrm{oct}}, B_{\mathrm{hex}}$ 有理包围）。

## 参考文献

- **[ATG26]** OpenAI, *Arithmetic tensor geometry*, Dec. 11, 2026（本地源文 `01_arithmetic_tensor_geometry/main.tex`：`spatial:thm:flatlaw` / `modular:eq:modwidth` L819–826、`modular:thm:flat` L1279–1281 与第 15 节 L5102–5532、权重 L2013–2022、定理 8.3 `modular:thm:hyperedge` L2381–2418）。
- **[ETG26]** OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors*, Nov. 24, 2026（本地源文 `00_euclidean_tensor_geometry/build/`：`ew.tex` L161–166 `thm:flatlaw`、`hilbert.tex` L105–183 / §6.1 Cor. 6.2、`prices.tex` L44–48 与 L118–131 `eq:price-ordinary-sum`、`curvature.tex` L21–38 `thm:crossing`）。
