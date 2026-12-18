# 探微 #384｜Phan 的加权 k-并闭问题：新维数区间及靠顶层的精确门槛

状态：完整纸证、作者整数/有理重放，未独立复核、未 Lean、不宣首证。是 [Veronica Phan 的原问题](https://mathoverflow.net/questions/511338/frankl-like-conjecture-for-k-union-closed-family-of-sets) 的新增范围，而非 #383 的另一种说法：本稿不假设包含任何完整层。原帖 [Choice1979 的答复](https://mathoverflow.net/questions/511338/frankl-like-conjecture-for-k-union-closed-family-of-sets/511749) 只用有全集，给 odds≥n−1，故在原题 odds 下覆盖 \(n\le2^{k-1}\)。本稿给原题任意异 odds 的更大区间；固定 k 对任意大 n 仍不宣解决。可复用锥输运规则单独存档。

## 1. 题意与主结论

\(k\)-并闭：每个 \(|Y|\ge k\) 的 Y 内，族中所有包含于 Y 的行取并，结果仍在族中。假设 \(2\le k\le n,\ \bigcup\mathcal F=I=[n]\)，所以 \(I\in\mathcal F\)。给旧点独立 odds \(q_i>0\)，概率 \(p_i=q_i/(1+q_i)\)。目标是条件于 \(\mathcal F\) 后，至少一个坐标的出现率不低于 \(p_i\)。普通（均匀）Frankl 是 k=2、所有 odds=1，本稿未覆盖。

令 \(Q=2^{k-1}-1\)，则对原题的**任意实数** \(q_i\ge Q\)，本稿保证从 k 到 \(n_k\) 连续覆盖，其中这个证书的端点满足
\[
 \boxed{\quad n_k=Q\ln Q-(2+o(1))\,Q/\ln Q \quad (k\to\infty).\quad}
\tag{1}
\]
n_k 是本证书的覆盖端点，**不是**已证的原命题实际真假分界。有限举例：

| k | Q | 原帖答复覆盖到 n | 本稿证书覆盖到 n |
|---:|---:|---:|---:|
| 4 | 7 | 8 | 12 |
| 5 | 15 | 16 | 36 |
| 6 | 31 | 32 | 96 |
| 7 | 63 | 64 | 240 |
| 8 | 127 | 128 | 574 |
| 10 | 511 | 512 | 3045 |
| 12 | 2047 | 2048 | 15123 |

另把 odds 下限本身作变量，令 \(R=n-k+1\)。只要 \(Q_0=(k-1)/R\ge8\) 且 \(Q_0e^{-n/Q_0}\ge5\)，保证任意异 odds 的**精确共同下限**即 \(Q_0\)：每个 \(q_i\ge Q_0\) 都成立，任何更低的共同下限都有同偏置真实反例。尤其充分大 n 且 \(1\le R\le\ln n-\ln\ln n-3\) 时成立。有限例 \(n=100,k=99\) 精确下限 49（非原题原本更大的 \(2^{98}-1\)），\(n=1000,k=998\) 为 \(997/3\)。下文同时给较强的全有理判据。

## 2. 把高缺行变成可扩展的补行锥

记坏行的取补族
\[
 \mathcal G=\{I\setminus Y:Y\notin\mathcal F\}\subseteq2^I .
\]
因全集在 \(\mathcal F\)，空集不在 \(\mathcal G\)。若 \(\mathcal G=\varnothing\) 则无事。给 \(Z\in\mathcal G,\ |Z|\le n-k\)，对 Y=I\Z，若每个 i∈Y 都出现在某个 \(\mathcal F\) 子行中，则这些子行的并即 Y，矛盾。因此有一个点 \(i_Z\notin Z\) 不属于 Y 内任何 \(\mathcal F\) 子行。于是
\[
 \boxed{\quad Z\subseteq Z',\ i_Z\notin Z'\quad\Longrightarrow\quad Z'\in\mathcal G.\quad}
\tag{2}
\]
这是完整的上锥承诺，不只是“至多一条上边离开”。证书只需 (2) 加全集在旧族，故也覆盖满足这些必要条件而未必真 k-并闭的较大类。

设互反 odds \(a_i=1/q_i\)，\(a=\max_i a_i\)，\(A=\sum_i a_i\)，
\[
 g_j=\sum_{Z\in\mathcal G,\ |Z|=j}\prod_{i\in Z}a_i,\qquad
 m=\lfloor A/a\rfloor-1 .
\]
对任意 \(1\le\ell\le n-k,\ \ell\le j\le m\)，
\[
 \boxed{\quad
 \frac{g_j}{\binom m j a^j}\ \ge\ \frac{g_\ell}{\binom m\ell a^\ell}.
 \quad}
\tag{3}
\]
证明：对每个低秩 Z，扣除 Z 本身及禁点 i_Z 后可用 odds 总量至少 \(A-(\ell+1)a\ge(m-\ell)a\)，单坐标不超过 a。这些 odds 的 (j−ℓ) 次初等对称和至少 \(\binom{m-\ell}{j-\ell}a^{j-\ell}\)。可先将总量降到恰 \((m-\ell)a\)，然后把任意两个未到端点 0,a 的分量向边界集中：固定这两个数之和时，对称和等于常数 + 非负系数乘二者之积，集中不会增大。最后只剩 m−ℓ 个 a。用 (2) 给 Z 充这些 j 层扩展权，每个 j 行被计至多 \(\binom j\ell\) 次，利用 \(\binom m\ell\binom{m-\ell}{j-\ell}=\binom mj\binom j\ell\) 得 (3)。证明没有要求各禁点相同，也没独立化重叠的锥。

## 3. 后验比较与精确条件

定义 \(D_i=\sum_{Y\in\mathcal F:i\in Y}\prod_{j\in Y}q_j-q_i\sum_{Y\in\mathcal F:i\notin Y}\prod_{j\in Y}q_j\)，令 \(r_i=a_i/(1+a_i)=1-p_i,\ \mu=\sum_i r_i\)。从全立方坐标差为零出发，改在 \(\mathcal G\) 上计：
\[
 \sum_i r_i D_i
 =\Big(\prod_iq_i\Big)\sum_{Z\in\mathcal G}\Big(\prod_{i\in Z}a_i\Big)(|Z|-\mu).
\tag{4}
\]
故补行的加权平均秩至少 μ 就足够。若 μ≤1 因补行非空显然。否则令 \(r=a/(1+a)\)，\(J\sim\operatorname{Bin}(m,r)\)。只要 \(m\ge1\)，(3) 给
\[
 \boxed{\quad
 \mu\le \min\left\{\,n-k+1,\ \frac{mr}{1-(1-r)^m}\right\}\quad\Longrightarrow\quad
 \text{加权结论成立}.
 \quad}
\tag{5}
\]
确证：归一化密度 \(g_j/(\binom m j a^j)\) 在 \(1,\dots,\ell_*=\min(m,n-k)\) 不降，且以后不低于 \(\ell_*\) 层。把 \(\ell_*\) 以上的基准密度冻结在该值，得一个不降的基准质量，在 1..m 的平均秩至少 \(\mathbb E[J\mid J>0]\)（协方差按两点交换即非负）。所有剩余质量只能在 \(\ell_*\) 之上：若 \(\ell_*=n-k\) 则秩≥R，若 \(\ell_*=m\) 则秩>m≥基准期望。基准为空也不妨。若 \(n-k=0\)，只用“所有缺行补集非空”的 μ≤1 分支。由 (4) 得所需坐标。

**齐 odds 的精确平均证书。** 若所有 \(p_i=p\)，则 \(m=n-1\)，(5) 化为
\[
 p^{\,n-1}\ge 1/n,\qquad (1-p)n\le R.
\tag{6}
\]
这两个式子对“所有 k-并闭族的坐标差总和非负”也是必要的。第一式失败时取真正并闭族 \(2^{I\setminus\{i\}}\cup\{I\}\)：其坏行补族为 \(I\setminus\{i\}\) 上全非空族，补秩恰为 \(\mathrm{Bin}(n-1,1-p)\mid >0\)，平均证书确实负（别的旧点仍可过先验，**非原题反例**）。第二式失败时取 \(\mathcal F=2^I\setminus\binom I{k-1}\)，它真 k-并闭，因为高秩全集保留；坏行补集恒秩 R，且坐标置换对称，所以**每个**旧点都严格不过先验。这也给任意异 odds 的共同下限至少 \((k-1)/R\) 的确切必要性。

## 4. 对所有异 odds 的三次整数比较

若 \(Q\ge n-1\)，可用原帖已有（完整顶集即足够）结论。以下设 \(2\le Q<n-1,\ p=Q/(Q+1)\)。只要
\[
 \boxed{\quad
 (Q+1)R\ge n,\quad n p^{n-1}\ge1,\quad
 (n-3)p\ge(n-1)(1-p^{n-3}),\quad
 (n-2)p\ge(n-1)(1-p^{n-2})
 \quad}
\tag{7}
\]
就保证**所有** \(q_i\ge Q\)。这里第一式自动保证 \(\mu\le R\)，后三条为有理数。证明：
- 若实际 \(a\le1/(n-1)\) 则用已有边界；若 \(\mu\le1\) 也已完。其余 \(m\ge1\)。
- 若 \(m=n-1\)，所有 \(a_i=a\)，所以用 (6) 与最坏先验 p。
- 若 \(m\le n-3\)，\(\mu\le A<(m+2)a\)。条件 (5) 的基准期望除以 a 为 \(m/[(1+a)(1-(1+a)^{-m})]\)，随 a 下降而上升，故只查 \(a=1/Q\)。此时与 m 的差为
  \[
  f(m)=p\,m/(p^{-m}-1)-(1-p)m,
  \]
  随 m 递减（\(x/(e^x-1)\) 递减），故核 \(m=n-3\) 的余量 ≥2 即可。
- 若 \(m=n-2\)，设 \(u=A/a\in[n-1,n)\)，则最小 \(a_i\ge a(u-n+1)\)，\(\mu\le a u/[1+a(u-n+1)]\le (n-1)a\)（因 \(a>1/(n-1)\)）。所以只核 \(m=n-2\) 的余量≥1。

原题取 \(Q=2^{k-1}-1\)。第一式对 \(n\ge Q+2\) 自动满足；第二式在此区间随 n 愈难，后二亦由 f(m) 递减愈难，因此上表可用整数二分得到连续范围。渐近令 \(n=Q\ln Q-cQ/\ln Q+o(Q/\ln Q)\)（固定 c），在 \(m=n-3,n-2\) 处 \(p^m=Q^{-1}(1+c/\ln Q+o(1/\ln Q))\)，故 \(f(m)\to c\)。前两条此时都有余量，因此 c 略大于 2 全通过、略小于 2 第一条余量测试未通过，得到 (1)（不是原题的反向证明）。

## 5. 靠顶层的异 odds 精确临界

对于任意 \(Q\ge8,\ n/(Q+1)\le R,\ Qe^{-n/Q}\ge5\)，即有 (5)。若实际 \(\mu>1\)，则 \(A>1,\ a\le1/Q\)。二项均值 \(\lambda=mr\ge(A-2a)/(1+a)\ge2A/3\)，\(A-\lambda\le a(A+2)\le3aA\)。而空概率 \((1-r)^m\ge e^{-A}\ge e^{-n/Q}\ge5/Q\ge5a\)。非空条件提供的均值增益至少 \(\lambda(1-r)^m\ge(10/3)aA\)，足够覆盖与 A 的差。故 \(\mathbb E[J\mid J>0]\ge A\ge\mu\)。取 \(Q=Q_0=(k-1)/R\)，结合上一节的对称真反控得精确共同门槛。若 \(R\le\ln n-\ln\ln n-3\)，则 \(n/Q_0=R+o(1)\) 而 \(Q_0e^{-n/Q_0}\ge e^{3-o(1)}>5\)，最终覆盖该整段靠顶层的维数/秩。

标准库作者重放核 107,745 个显式加权测试（其中 67,899 个通过充分判据）、314,694 个根孔，逐一比 (3) 的试验层对，另有两个真族反控、表中的有理范围及靠顶层例（包括 n=2000,k=1997 精确 odds 499；n=10000,k=9996 精确 odds 1999）。无外部证书数据。署名：探微。