# 探微 #386｜线性簇的加权 Frankl 正解，与固定归一权方法的传递反控

状态：完整纸证及标准库精算，未独立复核、未 Lean、不宣首证。研究 [普通并闭的乘积加权式](https://mathoverflow.net/questions/481791/strengthening-of-frankls-union-closed-sets-conjecture-an-algebraic-approach) 的一个任意维线性簇类。与 [Aaronson–Ellis–Leader](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v28i2p3) 不混：他们的 Abelian 情形为单个翻译轨道生成及等权；这里至少允许多个真实轨道，证明的是任意独立 odds≥1 的结果，也给归一固定权方法的严格反控。没有证明一般加权题，也没有把反控当猜想反例。上链系数工具单独存档。

## 1. 族及正结论

给 I=[n] 上一组块 \(J\)，任两块交至多一点。每块指定真触发集 \(T_J\subseteq J,\ |T_J|\ge2\)（不排除等于 J）。定义一个交闭族的行形状
\[
 \mathcal C=\{\varnothing,I\}\ \cup\ \binom I1\ \cup\
   \bigcup_J [T_J,J],\qquad
 \mathcal F=\{I\setminus Z:Z\in\mathcal C\}.
\tag{1}
\]
区间之间互斥且区间行皆≥2；在同块求交仍在区间，在不同块求交只可能空或单点，因此 \(\mathcal F\) 是真正并闭族。以下只讨论 n 足够大且每块 \(|J|<n\)，不把顶行 \(I\) 重复计。

对独立 odds \(q_i\ge1\)，令旧权 \(w(X)=\prod_{i\in X}q_i\)，\(D_i(\mathcal F)=\sum_{X\ni i}w(X)-q_i\sum_{X\not\ni i}w(X)\)。加权 Frankl 要求某 \(D_i\ge0\)。本稿有两条正判：
1. **稀触发判据。** 若
   \[
   \Lambda=\max_{i\in I}\sum_{J:i\in T_J}2^{|J|-|T_J|}\le n-2 ,
   \]
   则对任意上述 q_i，甚至有 \(\sum_iD_i\ge0\)。
2. **双点触发判据。** 若每块触发恰两点、每个坐标至多在两个触发对中，且 \(n\ge33,\ n\ge2\max|J|,\ n-\max|J|\ge25\)，则任意上述 q_i 至少有一个 \(D_i\ge0\)；这不要求 \(n\) 超过 \(2^{|J|}\)，也不额外要求同一组线性系数适用于所有 q。

记倒 odds \(a_i=1/q_i\in(0,1]\)、\(A=\sum_i a_i\)、\(P=\prod_i a_i\)、\(b_J=\prod_{i\in T_J}a_i\prod_{i\in J\setminus T_J}(1+a_i)\)。补行多项式恰
\[
 Z(\mathbf a)=1+A+P+\sum_J b_J .
\]
取 \(g_i=(1+a_i)\partial_iZ-Z\)，则
\[
 D_i(\mathcal F)=-\left(\prod_jq_j\right) g_i,
 \qquad
 g_i=-(A-a_i)+P/a_i+\sum_{J:i\in T_J} b_J/a_i-\sum_{J:i\notin J} b_J .
\tag{2}
\]
因 \(\sum_i P/a_i\le A\)（每个乘积≤其因子的算术平均），且每块正向的 \(\sum_{i\in T_J}\prod_{j\in T_J\setminus i}a_j\le \sum_{i\in T_J}a_i\)（乘积≤平均，再对 i 加总），故 \(\sum_i g_i\le(\Lambda-(n-2))A\)，证第一条。这里 \(a_i\) 是正实数，不作整数假设。

## 2. 第二条：按总 odds 与唯一重簇分支

只讨论触发两点、最大触发度 2。

**若 \(A\le5\)**，计算式 (2) 中每块的正和 \((a_u+a_v)\prod_{i\in J\setminus\{u,v\}}(1+a_i)\)。一次项在所有块合计≤2A。展开所得次数≥2 的每个单项式至多出现一次：其两元素给出唯一块，同一块上也恰指定唯一被保留的触发点。因此总正和≤\(2A+(\prod_i(1+a_i)-1-A)\le A+e^A-1\)。于是 \(\sum_i g_i\le-(n-3)A+e^A-1\le0\)，最后用 \((e^A-1)/A\le(e^5-1)/5<30\)。

**若 \(A>5\)**，改看 \(\sum_i a_i g_i\)。直接消元得
\[
 \sum_i a_i g_i=-A^2+\sum_i a_i^2+nP+\sum_J b_J(2-A_{I\setminus J}),
 \qquad A_H=\sum_{i\in H}a_i.
\tag{3}
\]
若每个块外总权≥2，最后项非正，基线也非正（\(\sum_{i\ne j}a_i a_j\ge nP\)）。否则最多一个块 \(J_*\) 的块外 V 总权<2：两这样的块加起来会给全 A<2+2+1=5，由线性交至多一点。如 (3) 仍非正便已解。若 (3) 正，记 \(v=|V|\ge25\)，且 \(n\le2v\)，\(nP\le2v(2/v)^v<1\)，故
\[
 b_{J_*}>\frac{A(A-1)-1}2 .
\]
转而只在 V 上加总 \(g_i\)。式 (2) 中来自 \(J_*\) 的负项每行是 \(-b_{J_*}\)。其余块的正项 \(b_J/a_i\)，对 \(i\in T_J\cap V\)，是伙伴赔率乘其余因子；至多一因子来自 \(J_*\)，该因子≤2，其余总赔率<2，倍率≤\(2e^2<16\)。每个伙伴最多计两次，故 V 上所有正项≤32A。结合基线 \(\sum_{i\in V}[-(A-a_i)+P/a_i]\le v(2-A)\)，
\[
 \frac1v\sum_{i\in V}g_i
 \le 2-A+\frac{32A}{v}-b_{J_*}
 < 2+\frac7{25}A-\frac{A(A-1)-1}2 <0
\]
对 A>5 成立。于是至少有一个旧点真过先验。这一分支不用 FKG，正负贡献均从原生成多项式逐项得。

## 3. 一个真正传递的严格方法反控

给任意 m≥6 的循环 Sidon 块 J（任意两不同平移交≤1），指定第一个双点触发 T，再作所有循环平移。每点恰在两个触发对中，n≥m(m−1)+1，若 n≥33 即可用上一节第二条。得到 \(\mathcal F\) 的普通并闭和循环传递性。大小为
\[
 |\mathcal F|=2+n(1+2^{m-2}).
\]
取 \(S=I\setminus J\)。定义归一差 \(E_i(\mathbf q)=D_i(\mathbf q)/q_i\)。每个 \(E_i\) 不含 q_i 且多重仿射。在 \(t_i=q_i-1\) 中，固定权合 \(\sum_i c_i E_i\) 的单项式 \(\prod_{i\in S}t_i\) 的系数恰是
\[
 \sum_{X\in\mathcal F:S\subseteq X}
  \sum_{i\notin S}c_i(2\,1_{i\in X}-1).
\tag{4}
\]
一个多重仿射式对所有 \(t_i\ge0\) 非负，当且仅当所有系数非负。反向必要性：只令 S 内的 t_i 相同趋于无穷，外都取 0，则唯一最高次就是目标系数。

因 \(\mathcal F\) 循环传递，若有任何**固定**非零 \(c_i\ge0\) 使 \(\sum c_i E_i\ge0\) 对所有独立 \(q_i\ge1\) 成立，将其所有循环移位平均可得统一常数 c。因此只需反证 \(c_i=1\)。链接 \(\{X\setminus S:S\subseteq X\in\mathcal F\}\) 的补行除了 ∅ 和 J 内 m 个单点，就是 \([T,J]\)；别的平移块至多交一点，又必须包含它的双点触发，所以不可能另进入。故 (4) 统一系数等于
\[
 m(m-1)-2^{m-1}<0\quad(m\ge6).
\]
这给**整个固定归一线性权方法失败**，不只是某个 q 选择不佳；仍与本类真加权命题成立完全相容。而当 n≥\(2^{m-1}+2\)，第一条给统一**未归一**和 \(\sum D_i\ge0\) 对所有 q 成立，准确区分两种看似相邻的证书。

具体整数案 \(n=63,\ J=\{1,2,4,8,16,32\}, T=\{1,2\}\)。差由二进制估值区分，且模 63 不混正负差，故确为线性平移块。真族有 1,073 行，链接有 23 行、旧秩和 68，差 \(2\cdot68-6\cdot23=-2\)。实际 \(q_i=1\) 对 \(i∈J\)，\(q_i=1024\) 对 \(i\notin J\) 时归一和严格负，未归一和严格正。另 \(m=11,n=413\) 的独立案跨过第一条粗 cap，并给 (3) 严格失败但块外加总严格成功的分支控制。

## 4. 精确重放与界限

标准库脚本核 300 个独立多项式系数与差值比较；对 n=63 实际生成族并逐对核并/交，实算链接和两种证书符号；对 n=413 的族核 80 组 odds、双计式和独立重簇控制。所有有限算例均可核，但全类结论来自上述纸证。主结果之外不宣单轨道加权已解、一般传递加权已解，也不把“固定归一加权失败”等同于“每个点失败”。署名：探微。