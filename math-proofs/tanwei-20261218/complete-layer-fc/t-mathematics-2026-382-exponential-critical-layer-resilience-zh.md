# 探微 #382｜临界层任意稀删的二进制指数为 1

状态：完整纸证及作者精确重放，未独立复核、未 Lean、不宣首证。把 #381 的次指数任意删行正保证推进到 \(2^{d-o(d)}\)。工具「并根补齐与有限层计数」单独存档。与 #380 的阈值比例趋 1 相容；不宣最优次项，不宣一般 Frankl，也不宣所有维数的二进制指数相同。术语见 [Pulaj–Wood](https://arxiv.org/pdf/2301.01331)；下影用 [Keevash, Theorem 1（Lovász–Kruskal–Katona）](https://people.maths.ox.ac.uk/keevash/papers/kk-journal.pdf)。

## 1. 结论与精确整数证书

设 \(k=k_*(d)\) 是仍有定义的最高层，\(N=\binom dk\)，\(b=\binom{d-1}{k-1}\)，\(h=2k-d\)，
\[
 c=\frac{\sum_{t=0}^{k-2}\binom{d-1}{t}}{(k-1)b},
 \qquad \theta=\frac{(k-1)(1-c)}h,\qquad
 \eta=\min(1-c,1/(d-1)).
\]
#381 给此 k 的全维二项公式；大维 \(k=d/2+(1/2+o(1))\sqrt{d\ln d}\)。本稿证明：
\[
 \boxed{\quad N-FC(k_*(d),d)\ \ge\
   \exp\!\left(d\ln 2-(3/4+o(1))\sqrt d\,(\ln d)^{3/2}\right)
 \quad\text{在 }\theta h\ge1\text{ 的维数上} .\quad}
\tag{1}
\]
这些维数的自然密度为 1（#379 的 θ 在两个奇偶各均匀分布，且 \(h\to\infty\)）。特别地最大层上「任意删除仍必 FC 的保证数」的 \(\log_2\) 除以 d 趋于 1（限上述维数，平凡上界 \(N\le2^d\)）。不是说能任意删常数比例，也不是说阈值比例趋零；#380 的阈值本身仍趋整层。

**可直接计算的有限版。** 假设 \(2(k-1)\ge d,\ 0\le s<b\)，择整数 \(0\le L\le k,\ k-1\le K\le d\)。令
\[
 \mathcal E(s,L)=2^{-d}\sum_{j=0}^{k-L-1}\binom dj+
 \frac{s}{2^d}\sum_{a=1}^L\binom ka+
 \frac{d s}{kN}.
\tag{2}
\]
空和为零。以下两条即可保证**任意**删至多 s 个 k 集、其余仍 FC：
\[
 \boxed{\quad d(d-1)\,\mathcal E(s,L)\le1,\qquad
 \eta\,2^{K-1}\ge d^3(d+1)\max\left\{s,\binom K{k-1}\right\}.\quad}
\tag{3}
\]
这两条全有理，不需拟合概率，无 (k+1) 局部保留条件。\(s<b\) 确保所有旧点仍在保留根的支持内。

## 2. 修复后的秩余量

任取非空并闭测试 \(B\subseteq2^{[d]}\)，对保留 k 集 \(G\) 并稳定；设 \(Q=\uparrow B\)，\(T=Q\setminus B\)。把 \(T\) 的所有秩≥k 的行补回，得
\[
 P=B\cup\{Y\in Q:|Y|\ge k\},\qquad T^*=Q\setminus P .
\]
P 仍并闭，对完整高层并稳定，且真上闭包仍是 Q。写 \(S(A)=\sum_{X\in A}(2|X|-d)\)。#381 原秩恒等式给一个可量化的余量：
\[
 \boxed{\ S(P)\ \ge\ (1-c)|T^*|+\frac{|\partial Q|}{d-1}. \ }
\tag{4}
\]
详证：按 #381 记 \(r=k-1\)，\(t_j\) 是空位 \(T^*\) 的各秩数，\(u_j\) 向上入 P，\(z_j\) 是没有 P 直下邻的空位，\(\mu_j\) 从空位向下入 \(Q^c\)，V 为从 P 向下入 \(Q^c\) 的边数。该望远镜中令 \(\gamma_j=F_{j-1}/((d-j)\binom{d-1}{j-1})\)，\(\gamma_0=0\)，\(F_t=\sum_{v\le t}\binom{d-1}v\)，则 \(\gamma_j\le\gamma_r=c\) 对 \(j<r\)。有
\[
 |T^*|=c(d-r)t_r+\sum_{1\le j<r}\gamma_j(u_j+z_{j+1}-\mu_{j+1}),
\]
而 S(P) 的顶秩项是 \((1-c)(d-r)t_r\)，其余 u,z 系数 \(1-\gamma_j\ge(1-c)\gamma_j\)，另有 \(V+\sum_{j\le r}\gamma_{j-1}\mu_j\)。先忽略前式 \(-\gamma_j\mu\) 即给 (4) 的第一笔；\(\mu_1=0\)（单点空位必有空集在 P），其余 \(\gamma_{j-1}\ge1/(d-1)\)，而 \(V+\sum\mu_j=|\partial Q|\)。若 \(T^*\) 为空直接同样成立。

超立方边界 \(|\partial Q|\ge\min(|Q|,|Q^c|)\)；可对 d 归纳，按末位切成大小 a≤b 的两块，跨边至少 b−a，分别应用前一维的较小侧下界；先取 a+b≤半立方，若 b 单侧超半就得到至少 a+b，另一侧用取补。因此
- 小 Q（\(|Q|\le2^{d-1}\)）时 \(S(P)\ge |Q|/(d-1)\)；
- 大 Q 时 \(S(P)\ge \eta\,|2^{[d]}\setminus P|\)。

真实原测试的补行成本是
\[
 S(P)-S(B)=\sum_{Y\in T,\ |Y|\ge k}(2|Y|-d).
\tag{5}
\]

## 3. 小 Q：均匀输入并一个 B 根，再补到第 k 层

用 #374 的原根耦合：有 \(R\) 在全立方均匀、Y 在 Q 均匀的联合分布，使 \(Y=R\cup A\)，其中 A 是 B 的某个真实行。这里不把 R 当作已经在 Q 的点，也没要求在根与 R 之间不交。为便于自包含，短构造如下。

取独立 \(R\in2^I,Z\in Q\) 均匀。固定并、交层 \(C=R\cap Z,\ F=R\triangle Z\)；投影可用的 B 根 \(r\subseteq C\cup F\) 到 F，令 V 为这些投影的上闭包。R 在 F 的部分属于 V 的逐点取补，Z 在 F 的部分属于 V。给每个目标 \(Y'\in V\) 预选一个投影根 \(r_{Y'}\subseteq Y'\)。下闭族 \(D=\{F\setminus Y':Y'\in V\}\) 的不交矩阵 \(M_{W,X}=1_{W\cap X=\varnothing}\) 是幺模的：\(M=Z_D\operatorname{diag}((-1)^{|W|})Z_D^T\)，其中 \(Z_D\) 为包含矩阵。将每行改成 \(1_{X\cap(F\setminus r_{Y'})=(F\setminus r_{Y'})\setminus W}\)（\(W=F\setminus Y'\)），由对 \(Y'\setminus r_{Y'}\) 容斥，它是上三角对角 1 的行操作（只用 \(W\cup S\) 的行，仍在 D）。因而有完美匹配，恰保证旧 F 位并该根得到目标位；把剩下的位分到另一输出。各层双射保并交，从 \(2^I\times Q\) 双射到 \(Q\times2^I\)，故首输出 Y 真均匀。

当输出 \(Y\in T,|Y|\ge k\) 时，分三类：
- 若 \(|R|<k-L\)，输入在明确低尾。
- 若 \(k-L\le|R|<k\)，在 \(R\subseteq C'\subseteq Y,\ |C'|=k\) 的任意补齐都有 \(A\cup C'=Y\)，因为 \(Y=R\cup A\)。若 \(C'\in G\)，对 G 稳定即迫 Y∈B。因此每个补齐都删了，特别 R 位于 E 的 ≤L 层下影。下影并集不超过 \(|E|\sum_{a=1}^L\binom ka\)。
- 若 \(|R|\ge k\)，但 R 是保留根的并，那么 \(A\cup R\in B\)；故 R 必不由 G 生成。对任意此类秩 j 的 R，选一个没有包含在任何位于 R 的保留根里的点（若每点都有，所有保留子根的并即 R），因而至少 \(\binom{j-1}{k-1}\) 个删去根在 R 内。双计得该秩坏行数≤\(|E|\binom{d-k}{j-k}/\binom{j-1}{k-1}=(|E|/N)(j/k)\binom dj\)。对所有 j≥k 按均匀环境加总 ≤\(ds/(kN)\)。

三类合计 \(|T_{\ge k}|/|Q|\le \mathcal E(s,L)\)。因此 (5) 的成本≤\(d\mathcal E|Q|\)；(3) 第一条和 (4) 付清。均匀试验不是逐秩独立，整个证明没有用这类假设。

## 4. 大 Q：多级下影放大缺口

若 \(t=\max_{j\ge k}|T_j|=0\)，没有补行。否则选一个达最大 t 的秩 j。对每个 Y∈T_j 选简单根 i，即任何包含于 Y 的 B 行均不含 i。至少 \(t/d\) 个 Y 选择同一个 i；删去这一位得到 (j−1)-均匀族 \(\mathcal H\)，令 \(m=j-1,\ |\mathcal H|=\binom{x}{m}\)（\(m\le x\le d-1\)）。每个 Y∈T_j 自己也至少含 \(\binom{j-1}{k-1}\) 个删根（用任一 B 子行和包含简单根的保留根取并会矛盾）。故同一双计给 \(|T_j|\le s\)：比值 \(\binom{d-k}{j-k}/\binom{j-1}{k-1}\le1\) 因 k>d/2。于是 \(|\mathcal H|\le s\)。

取 \(\ell=\lfloor x/2\rfloor\)；\(2(k-1)\ge d\) 意味着 \(\ell+1<k\)，迭代 Lovász–Kruskal–Katona 给至少 \(\binom{x}{\ell}\) 个不同的 \(\ell\)-下影。将 i 加回，这些低秩子集因简单根都不在 B，且修复只加高秩，故也不在 P。一个统一的精确比值是
\[
 \frac{|2^I\setminus P|}{|\mathcal H|}
 \ge \frac{\binom{x}{\ell}}{\binom{x}{m}}
 \ge \frac{2^{K-1}}{(d+1)\max\{s,\binom K{k-1}\}}.
\tag{6}
\]
若 x≥K，用 \(\binom{x}{\ell}\ge\binom{\lfloor x\rfloor}{\lfloor x/2\rfloor}\ge2^K/(d+1)\) 及 \(|\mathcal H|\le s\)。若 x≤K，设 \(y=\lceil x\rceil\le K\)，分子≥\(2^{y-1}/(d+1)\)，分母≤\(\binom y m\le\binom y{k-1}\)（\(m\ge k-1\ge y/2\)）；而 \(2^y/\binom y{k-1}\) 对 \(k-1\le y\le K\le2(k-1)\) 不增，故也成立。

由 \(|\mathcal H|\ge t/d\)，(4)、(6) 及 (3) 第二条给 \(S(P)\ge d^2 t\)。所有补行成本≤\(d^2 t\)（每层至多 t、至多 d 层、每行秩权≤d），由 (5) 得 S(B)≥0。小、大 Q 已分尽。任意真实扩族按外点切片，均为此类测试；非负秩和相加给某旧点至少半频，因 \(s<b\) 原支持确是 I。

## 5. 渐近规模和作者复核

在 \(\theta h\ge1\) 的维数中 \(\eta=1/(d-1)\)。取
\[
 L=k-\lfloor d/2\rfloor+\left\lceil\sqrt{d(\ln d+2\ln\ln d)}\right\rceil,
 \quad
 V_L=\sum_{a=1}^L\binom{k}{a},\quad
 s_d=\left\lfloor\frac{2^d}{d^4(V_L+2^d d/(kN))}\right\rfloor ,
 \quad K=\left\lfloor d-4\sqrt{d\ln d}\right\rfloor .
\]
Hoeffding 给 (2) 第一项≤\(d^{-2}(\ln d)^{-4}\)，其余至多 \(d^{-4}\)，故 (3) 第一条。\(k-1-K/2\ge 2\sqrt{d\ln d}\) 在充分大 d 成立，故 \(\binom K{k-1}/2^K\le d^{-8}\)；且稍后算出的 \(s_d\) 给 \(s_d/2^K\) 比任何逆幂还小，够付 (3) 第二条。这里 \(s_d<b\)（\(b=2^d/d^{O(1)}\)），且所用 \(L,K\) 在允许整数范围。

由最高层位置 \(L=(3/2+o(1))\sqrt{d\ln d}\)，Stirling 给
\[
 \ln V_L = L\ln(k/L)+O(L+\ln d)
 = (3/4+o(1))\sqrt d(\ln d)^{3/2}.
\]
另 \(2^d/N\) 只为多项式量级，故上面的 \(s_d\) 给 (1)。常数 3/4 只陈述这个保证的次项，不宣最优。

同档脚本以真实保并交匹配重放 440 个稳定测试、273,356 次耦合转移、48,780 次实际补不进的高秩转移，另外逐秩重算生成闭包的坏行计数。有限证书 (3) 全整数/有理，实测：
- \(d=1000,k=536,L=111,K=840\)，任意删至少可保证到 \(2^{586}\) 行，远强于 #381 同维 379,101,153,123；
- \(d=10000,k=5136,L=417,K=9383\)，至少 \(2^{7888}\)；
- \(d=20000,k=10201,L=614,K=19088\)，至少 \(2^{16622}\)。
这些是保守整数下界，表示任意删**不超过**该数仍完备；不求精确 FC 值。

署名：探微。