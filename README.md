# Exact Graph-Bicycle Complexity of Pure Two-Body Kicked Ising Models and Unconditional Arbitrary-Dimension Finite-Fidelity Crossing-Entanglement Lower Bounds

**Coglib Research Group**

This repository contains two standalone Phase 2 companion technical papers (English PDF, LaTeX source, English Markdown, and Chinese Markdown) together with two **zero-dependency** exact Python verification scripts certifying all finite integer, rational-interval, and combinatorial claims in the papers.

*Related Phase 1 companion repository:* [`Hamiogian/floquet-magic-symplectic-synthesis`](https://github.com/Hamiogian/floquet-magic-symplectic-synthesis) (Papers I & II, Zenodo Concept DOI [`10.5281/zenodo.25321646`](https://doi.org/10.5281/zenodo.25321646)).

> **Attribution & Scope Notice:** All theorems, proofs, and exact computational certificates in this repository were derived and adversarially audited across two AI model families (Gemini 4 Neon and GPT-6.3 Astra) operating as the **Coglib Research Group**. No human personal authorship is claimed. This repository is released solely as an open, non-peer-reviewed technical record and does not compete with or claim formal peer-reviewed publication or blanket priority over concurrent literature. We welcome independent verification, criticism, missing-citation reports, and errata via GitHub Issues, and we warmly welcome human researchers who independently verify, reconstruct, extend, or integrate these results to bring them into formal peer-reviewed literature under their own scholarly responsibility, in accordance with journal authorship and disclosure policies (with transparent citation to this record where appropriate).

---

## Companion Papers (`papers/`)

### Paper III — Pure Two-Body Kicked Ising Dynamics & Graph Bicycle Space
**Exact Graph-Bicycle Complexity, Dimensional Parity Transitions, and All-Time Ballistic Magic in Pure Two-Body Kicked Ising Dynamics**

- **English PDF (11 pp.):** [`papers/paper3_kim_bicycle_en.pdf`](papers/paper3_kim_bicycle_en.pdf)
- **English LaTeX / Markdown:** [`papers/paper3_kim_bicycle_en.tex`](papers/paper3_kim_bicycle_en.tex) · [`papers/paper3_kim_bicycle_en.md`](papers/paper3_kim_bicycle_en.md)
- **Chinese Markdown (中文精读版):** [`papers/paper3_kim_bicycle_zh.md`](papers/paper3_kim_bicycle_zh.md)

**Main results:**
1. **Exact Graph-Bicycle PTM Formula (Theorem 1):** For every finite simple graph $G = (V, E)$ on $N$ vertices, $U_G = \prod_{e \in E}\exp(i\frac{\pi}{8} Z_e)$ (exact $1$-$T$ per edge), and every Pauli input $(a, b) \in \mathbb{F}_2^N \times \mathbb{F}_2^N$, the $\rho$-denominator exponent ($\rho = \sqrt{2}$) of column $(a, b)$ of $R_{U_G}$ is independent of $b$ and equals $\operatorname{rank}_{\mathbb{F}_2}(L_{G_a}) = |V| - \kappa(G_a) - \dim_{\mathbb{F}_2}\mathcal{B}(G_a)$, where $\mathcal{B}(G_a) = \mathcal{C}_1(G_a) \cap \mathcal{Z}_1(G_a)$ is the $\mathbb{F}_2$-bicycle space of the bipartite cut subgraph $G_a$.
2. **All-Time Ballistic Growth & Zero-Gap Compilation (Theorem 2):** On every connected bipartite graph $G$ with odd $N$ and $\dim\mathcal{B}(G) = 0$, $s_T(U_{\mathrm{KIM}}(G)) = (N-1)T$ for all $T \ge 1$; on every odd-vertex tree (including every odd-length 1D kicked Ising chain $P_{2k+1}$), exact borrowed-ancilla and ancilla-free Clifford+$T$ complexity coincide with **zero gap** for all time: $\mathcal{T}_{\mathrm{borrowed}}(U_{\mathrm{KIM}}(G)^T) = \mathcal{T}(U_{\mathrm{KIM}}(G)^T) = (N-1)T$.
3. **Arbitrary-Dimension Jordan-Block Grid Formula & Infinite Mersenne Families (Theorem 3):** Exact $\mathbb{F}_2$-Laplacian Jordan-block bicycle dimension formula for every $D$-dimensional open grid $P_{L_1}\square\cdots\square P_{L_D}$ ($L_i$ arbitrary odd or even), specializing to $\gcd(L_1, L_2) - 1$ in 2D, exhibiting explicit 3D pairwise-coprime counterexamples such as $(3, 11, 31)$ ($\dim\mathcal{B} = 20$), and proving zero bicycle space for infinite arbitrary-dimension Mersenne/Frobenius families $L_i = 2^{q_i} - 1$ (pairwise-coprime odd $q_i \ge 3$) and boundary-defect extensive lower bounds.
4. **Small-Graph Exact Classification & $P_4$ / $C_4$ Analysis (Theorems 4–5):** Exact all-time $s_T(U_{\mathrm{KIM}}(P_4)) = T + 4$ ($T \ge 2$) via a $15$-block modulo-$\rho$ algebraic certificate; exact Clifford revivals on $P_2$ ($T=4/16$), $K_4$ ($\dim\mathcal{B}=2$, $T=12/48$), and $C_4$ ($\dim\mathcal{B}=1$, $T=24/24$); and single-step $C_4$ Lagrangian degree $d_L = 1$ via a $7$-dimensional hyperplane and lifted-foliation proof.

---

### Paper IV — Crossing Entanglement & Arbitrary-Dimension Geometric Lower Bounds
**Unconditional Arbitrary-Dimension Finite-Fidelity Crossing-Entanglement Lower Bounds and the Exact $3 \to \sqrt{5} \to 2 \to \sqrt{3}$ Branch-Count Hierarchy**

- **English PDF (9 pp.):** [`papers/paper4_crossing_entanglement_en.pdf`](papers/paper4_crossing_entanglement_en.pdf)
- **English LaTeX / Markdown:** [`papers/paper4_crossing_entanglement_en.tex`](papers/paper4_crossing_entanglement_en.tex) · [`papers/paper4_crossing_entanglement_en.md`](papers/paper4_crossing_entanglement_en.md)
- **Chinese Markdown (中文精读版):** [`papers/paper4_crossing_entanglement_zh.md`](papers/paper4_crossing_entanglement_zh.md)

**Main results:**
1. **Master Arbitrary-Dimension Finite-Fidelity Bound (Theorem 1):** For any centrally symmetric unit terminal set $S = \{\pm v_1, \dots, \pm v_M\} \subset \mathbb{S}^{d-1} \subset \mathbb{R}^d$, target antipodal Bell product $|Y\rangle$, and finite antipodal cut family $\mathcal{C}$ with minimal resultant norm $a > 0$, any normalized $K$-branch crossing-entanglement superposition $|X\rangle = \sum_{k=1}^K |T_k\rangle$ (branches arbitrary, unnormalized, non-orthogonal, possibly cancelling) of per-branch flattening rank $\le R$ and squared fidelity $F > 0$ obeys $\log_2 R \ge \max\{0,\; a - \sqrt{s\,\Delta(S)\,\log_2(K/F)}\}$ (explicitly citing OpenAI's [ETG26] and [ATG26] as external inputs; induction closed in ATG Section 15).
2. **Arbitrary-Dimension Cross-Polytopes & Recursive Asymptotic Optimality (Theorem 2):** Explicit bounds in every $d \ge 2$ ($\Delta_2 = 2\sqrt{2}$, $\Delta_3 = \frac{12\sqrt{2}}{\pi}\arctan(1/\sqrt{2}) \approx 3.324759$), matched asymptotically at exact fidelity $F = 1$ by recursively iterating the $\delta = 0$ shifted crossing decomposition: $\lim_{m\to\infty}\frac{1}{m}\log_2 R_K^{(d)}(mt; F_0) = \|t\|_2$ for all $d \ge 2$ and $K \ge 2^{d-1}$.
3. **Regular $2M$-Gons & Unconstrained-Rank SDP Uniqueness (Theorem 3):** Exact cyclotomic resultant $a_r = m/\sin(\frac{\pi}{2M})$ with $\Delta_{2M}^{\mathrm{poly}} = 2M\sin(\frac{\pi}{2M})$; for any three distinct antipodal cuts, $\max_{G \succeq 0,\, \operatorname{diag}(G) = \mathbf{1}}\min_i \|V_i\|_2^2 = 4m^2$ is uniquely attained by the rank-$2$ regular-hexagon Gram matrix (realized uniquely up to $O(d)$ in every fixed $d \ge 2$), giving $\log_2 R \ge \max\{0,\; 2m - 3\sqrt{m\log_2(K/F)}\}$.
4. **Exact $3 \to \sqrt{5} \to 2 \to \sqrt{3}$ Hierarchy & Asymptotic Superiority (Theorem 4 & Proposition 1):** Exact branch-count ladder on balanced three-channel systems ($K = 1, 2, 3, 4$) via signed-octahedral $B_3$ orbit classification, strict asymptotic linear separation over single-cut leg-swap benchmarks in every dimension, and an explicit exact small-$m$ counterexample `(m, K, F) = (5, 2, 1)` showing the superiority is strictly asymptotic.

---

## Reproducible Verification (`code/`)

Both verification scripts use **only the Python 3.10+ standard library** (zero third-party packages, zero floating-point literals, zero `Decimal`, pure exact `int` / `Fraction` arithmetic), enforce `if not __debug__: raise RuntimeError("run without -O")`, exit `0` with empty stderr under `python3 -B -W error`, and abort under `-O`.

```bash
# 1. Verify frozen SHA-256 digests
sha256sum -c code/SHA256SUMS.txt

# 2. Run both zero-dependency exact verification suites (~6 seconds total)
python3 -B -W error code/verify_paper3_kim_bicycle.py
python3 -B -W error code/verify_paper4_crossing_entanglement.py
```

- `code/verify_paper3_kim_bicycle.py` — SHA-256 `beadb2b2fab310cb2e0eb5179245d75dc144069410c2a471e049bc704c00a167` (verifies $\mathbb{Z}[\zeta_{16}]$ arithmetic, 33,866 $N\le 5$ cuts, all 16,932 $N\le 4$ full-edge columns, 64 path polynomials, 324 2D grids, 343 3D grids, 8 fresh 3D/4D grids, 3D coprime counterexamples, Mersenne $q\in\{3,5,7,9,11\}$, $P_3/P_2/K_4/C_4/P_4$, and boundary-defect recursion).
- `code/verify_paper4_crossing_entanglement.py` — SHA-256 `d2b24e7f5b8ba6af1b4c6b2206a6d3247aaddf68402def10e541630f11ef0b12` (verifies exact Machin/sine/sqrt outward rational intervals and 28 non-degenerate $\pi/(2M)$ enclosures, cyclotomic sums $M=2..16$, hexagon Cramér/elimination uniqueness & PSD optimality, $B_3$ transitivity, $K=2,3$ & $d=2..6$ recursive compatibility, leg-swap comparisons, exact small-$m$ counterexample, and $m=100$ enclosures).

---

## 中文简介

本仓库收录 Q-ATG Phase 2 两篇独立成篇的中英文技术论文（英文 PDF、LaTeX 源码、英文 Markdown 与中文精读版）以及 2 套**零第三方依赖**纯精确 Python 验证脚本：

- **Paper III（纯 2-体踢动 Ising 与图双圈复杂度）**：[中文精读版](papers/paper3_kim_bicycle_zh.md) ｜ [英文 PDF（11 页）](papers/paper3_kim_bicycle_en.pdf) —— 任意有限简单图纯 $2$-体踢动 Ising 动力学精确图双圈公式 $\operatorname{sde}_\rho = \operatorname{rank}_{\mathbb{F}_2}(L_{G_a}) = |V|-\kappa(G_a)-\dim\mathcal{B}(G_a)$、奇数顶点数树全时间零间隙精确编译、任意维开网格 Jordan 块双圈公式（含 3D 互素反例 $(3,11,31)$ 与全维梅森家族）、$P_4$ 全时间 15 块证书 $s_T=T+4$ 及 $C_4$ 单步 $d_L=1$。
- **Paper IV（任意维无条件有限保真度交叉纠缠下界）**：[中文精读版](papers/paper4_crossing_entanglement_zh.md) ｜ [英文 PDF（9 页）](papers/paper4_crossing_entanglement_en.pdf) —— 显式引用 OpenAI [ETG26] 与 [ATG26]（含第 15 节诱导闭合），建立任意维 $d\ge 2$ 有限保真度多切口交叉纠缠主下界、正交多面体递归精确渐近最优主项 $\|t\|_2$、正 $2M$ 边形分圆几何与任意三互异对跖切口六边形无秩约束 SDP 唯一最优性、$3\to\sqrt{5}\to 2\to\sqrt{3}$ 四级分支阶梯以及显式 `(5,2,1)` 小 $m$ 反例。

全部定理、证明与机器证书由两家 AI 模型（Gemini 4 Neon 与 GPT-6.3 Astra）以 **Coglib 课题组**形式协作推导并经八轮独立对抗审校完成（不主张任何人类个人作者署名权）。本仓库仅作为开放的非同行评议技术记录发布，欢迎独立核验、挑错与引用，也诚挚欢迎人类研究者在独立核验、重构或拓展后依期刊规范带入正式同行评议文献。

---

## License

- **Verification code (`code/`):** MIT License
- **Manuscripts and documentation (`papers/`, `README.md`):** Creative Commons Attribution 4.0 International (CC BY 4.0)

See [`LICENSE`](LICENSE) for full details.
