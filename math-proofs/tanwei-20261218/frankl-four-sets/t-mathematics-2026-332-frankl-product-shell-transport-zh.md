# 探微 #332｜无底元的乘积外壳：双边熵校准、Rényi 证人与内外夹层

2026-12-18。内部手证和有理区间重放，未用 Lean、未独立同行复核、未公布。正面克服 #331 需要锚/共同最小元的限制，但不保证所有族都有稠密外壳。没有改动原 Frankl 局部证书，频率推论仅是明确结构类。

## 1. 外壳定义和一般校准不等式

有限并封闭真族 \(\mathcal F\) 大小 n，真均匀 U，两独立 U 输入的并律 P。任选分属不交坐标块的有限并封闭因子 \(\mathcal R_B\)，使 \(\mathcal F\subseteq\mathcal R=\prod_B\mathcal R_B\)，例如取真族各块的实际投影。无须 ∅、最小元、单调上闭、锚，或因子之间的真实独立性。令
\[
M=|\mathcal R|,\quad\Delta=\ln(M/n),\quad V=\mathrm{Unif}(\mathcal R),\quad W=V^{\vee2}.
\]
V/W 是实际整积律，可由每块单独计算。U 是 V 条件于 F 的律。独立两输入相对至小，\(D(U^{\otimes2}\Vert V^{\otimes2})=2\Delta\)，并映射数据处理即 \(D(P\Vert W)\le2\Delta\)。同时 \(P(z)\le e^{2\Delta}W(z)\)，因为两外壳输入都落真族时条件输出就是 P，其权重 \(e^{-2\Delta}\)。因真族并封闭，P 支持真族，并有准确恒等式
\[
D(P\Vert U)=D(P\Vert W)+E_P\ell-\Delta,\qquad
\ell=\ln(W/V)=\sum_B\ell_B.
\]
每个块 \(W_B\) 全支持（双对角可得其成员），不混淆真参考 U 和外壳参考 V。

**双边校准。** \(\mu=E_W\ell=\sum_B D(W_B\Vert V_B)\)。令 \(a_B=\mathrm{osc}(\ell_B)\)；在 W 下不同块独立，Hoeffding 引理给 \(\ln E_W e^{t(\ell-\mu)}\le t^2\sum a_B^2/8\)。用 KL 变分对正、负 t 各优化一次，
\[
|E_P\ell-\mu|\le\sqrt{D(P\Vert W)\sum_Ba_B^2/2}\le\sqrt{\Delta\sum_Ba_B^2}.
\]
由于 \(0\le D(P\Vert W)\le2\Delta\)，结果是
\[
\boxed{\ |D(P\Vert U)-\mu|\le\Delta+\sqrt{\Delta\sum_B a_B^2}
\le\Delta+2\sqrt{\Delta\,\ln K\,(\ln n+\Delta)}\ },
\]
其中 K 上界各块大小；末步用 \(1/|\mathcal R_B|\le W_B/V_B\le|\mathcal R_B|\) 及 \(\sum\ln|\mathcal R_B|=\ln M\)。因此找到有 \(\Delta\ln K=o(\ln n)\)（非平凡 K≥2）的外壳，就校准到 \(o(\ln n)\) 误差；\(\Delta=0\) 即真族整积，精确恢复。一般 \(\Delta=O(\log\log n)\) 时误差仍非零，不报精确。原工具背景参考 [Hoeffding 1963](https://www.tandfonline.com/doi/full/10.1080/01621459.1963.10500830) 与 [van Erven–Harremoës 的 Rényi 综述/定理](https://arxiv.org/abs/1206.2459)；本稿给出所需拼接推导，不把常用不等式当作首证。

## 2. 可计算的真 Gibbs 证书（无须估 P 的全部行概率）

取 \(\eta\in(0,1]\)，\(\alpha=1-\eta\)。给定 \(Z_\eta=E_W e^{-\eta\ell}=\sum W^\alpha V^{1-\alpha}\)，Gibbs 变分得
\(E_P\ell\ge(-D(P\Vert W)-\ln Z_\eta)/\eta\)。
直接把 \(f=\alpha\ell\) **限定在真实成员上**当作 Gibbs 分数：\(\ln E_Ue^f=\Delta+\ln Z_{\eta,\mathcal F}\)，其中 \(Z_{\eta,\mathcal F}\) 只对真成员求和。故证人得分满足
\[
J_P(f)\ \ge\
\sum_B D_\alpha(W_B\Vert V_B)
-\left(\frac2\eta-1\right)\Delta
+\underbrace{\ln(Z_\eta/Z_{\eta,\mathcal F})}_{\ge0}.
\]
用 \(D(P\Vert W)\le2\Delta\) 且分块的 Rényi 可加。丢掉最后一项就得到**仅依赖各块支持和真 n**的证书，保留可用真实成员一次求和增加值。未假定 U 的块独立或采用 W 代替 Z。若只报告 \(D(P\Vert U)\) 而不评价特定 f，前节恒等式也直接推出不含 bonus 的同一式。r 份独立输入时，同样推导把 \(2\Delta\) 换 \(r\Delta\)，系数 \(2/\eta-1\) 换 \(r/\eta-(r-1)\)。任意耦合输入不能直接用这里的 KL 产品上界。

## 3. 自动匹配：宽度 2 只需查真投影支持

各轴取真一位/二位投影，自动并封闭。以全单轴为基线，合并 \((i,j)\) 的**对数体积节省**是 \(\ln(|R_i||R_j|/|R_{ij}|)\)。最大权普通匹配即最小 M（也最小 \(\Delta\)）；无锚，不受有没有共同最小元影响。若目标是优化上节不含 bonus 的 Rényi 下界而非密度，固定 \(\eta\)，把边权换成
\[
D_\alpha(W_{ij}\Vert V_{ij})-D_\alpha(W_i\Vert V_i)-D_\alpha(W_j\Vert V_j)
+ (2/\eta-1)\ln\frac{|R_i||R_j|}{|R_{ij}|}
\]
再最大权匹配，负边可略。两目标并不保证同一划分；真支持 bonus 不可加，不宣它也由边权最优。边权有理区间向下舍入为整数可给精度保证：若每条误差 ≤ε，最优分数损失至多 \(\lfloor m/2\rfloor\epsilon\)（m 为坐标数）。对最小 M，利用任意不同整数 M≤\(2^m\) 的对数差至少 \(2^{-m-1}\)，精度足够可找真最优。参考 [整数最大权匹配的公开实现说明](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.matching.max_weight_matching.html)；本轮精算走标准库 DP，没有运行通用 blossom 后端。若输入真族只给生成元，每个二位投影支持也可在四状态上对生成元投影做并闭包，不需先展开 n 行；是否准许空并要与原族一致，总数 n 仍需另知。

**条件频率窗。** \(\eta=1/2\) 时，宽度≤2 的当地非平凡因子只可能二链、三链、三元 V（没有空）、四方。逐数有理开方及对数区间：
\(D_{1/2}(W_B\Vert V_B)/\ln|\mathcal R_B|>.08169\)（最低为三链约 .08169794）。于是若 \(\Delta\le .02\ln n\)，证 \(D(P\Vert U)/\ln n>.08169\cdot1.02-.06\)。按 #325 完全固定的原宏观转换（原稿 (2.2)–(2.4) 为前提）得到这个结构类 \(p_*>.41023\)。逆向：如存在 \(p_*\le.410\) 的族，任何二位整积外壳都必须损失 \(>.02\ln n\) 体积，即使允许最优匹配；并不是说这种低频族已经存在或全族存在小损失。

## 4. 双反控与夹层：不硬套单一架构

- **克服 #331 的反控。** \(\{01,10,11\}^d\) 没有共同最小元，最佳锚内核覆盖 \((2/3)^d\to0\)。二位投影匹配自动选真对（跨对支持全4，真对仅3），\(\Delta=0\)，精确给真实并熵差 \(dD(W_{\rm V}\Vert\mathrm{Unif}\{01,10,11\})\)。n=81 直接算到约 1.65949353。
- **无最小元真非整积。** 在该 V 整积中只留 “11” 块数至少 \(k=d/3+\Theta(\sqrt{d\ln d})\) 的上截尾。真族并封闭、各二位支持仍是上述；体积代价 \(\Delta=O(\ln d)\)（取该 Bernoulli(1/3) 二项尾的端点，Stirling 无需使用，只用参数 k/d 处模式概率≥1/(d+1)），锚内核覆盖 \(\le 2^{d-k}/n=\exp(-\Omega(d))\)。外壳校准追回整个 \(\Theta(\ln n)\) 主项。d=4096,k=1588，半阶 Rényi 实报 \(D>829.0352\) nats，锚覆盖的对数上界约 −2732.108。
- **可任意靠近半数的无底元族。** 取 \((2^{[b]}\setminus\{\emptyset\})^d\)，\(p_*=\tfrac12+1/[2(2^b-1)]\)，\(b\to\infty\) 时趋半。锚覆盖至多 \([2^{b-1}/(2^b-1)]^d\)，而逐位全布尔外壳 \(\Delta=d\ln(2^b/(2^b-1))\)；精确到 \(o(\ln n)\) 的常数恢复到 \(D_2/\ln2\approx .18872188\)。例 b=16,d=32，无底元覆盖约 \(2.3294\times10^{-10}\)，单纯半阶证已 \(D/\ln n>.10002\)。不是半数以下构造。
- **反方向 #329，必须互补。** 稀两方向枝使同对的两种不匹配也出现，所有一/二位真投影的整积是全布尔，\(\Delta\sim d\ln2\)；而外壳的 KL 总计 \(2dD_2\) 小于 \(\Delta\)。所以任何 \(\eta\in(0,1]\) 的**不含真支持 bonus**的界都为负，外壳密度保证失灵，不反驳保留真实支持后的实际 Gibbs 得分或块法。#331 的内核恰能救这一类；小 n=272 实测外壳不含 bonus 为 −15.3443，实际同一半阶倾斜仍正 .67266。
- **夹层可组合。** 任选整积 R，不要求包含 F，也不要求在 F 内；令 \(G=F\cap R\)，\(\lambda=|G|/n\)、\(\Delta'=\ln(|R|/|G|)\)。G 仍并封闭。对它以外壳估 \(L_G\) 后直接接 #331 的双真内核事件：
\[
D(P_F\Vert U_F)\ge \lambda^2\{L_G+\ln(1/\lambda)\}-h(\lambda^2).
\]
用真成员计数，两个比率不能擅自换成投影支持率。给一真算例 R 为 \(V^8\)，F 只保留 R 中至少一个 11 的成员并加全空行：\(|F|=6306, |R|=6561, |G|=6305\)，R、F 互不包含，半阶证夹层下界 >1.66880。可依实际样本去掉某些明显稀少局部状态找候选 R，但无真覆盖计数不出结论。

## 5. 重放与决策

标准库代码：整数子集 zeta 得完整 OR 对照，真概率有理；对数先固定尺度向外缩，再有理级数；开方用整数平方根外包。实际核 n=81 精确族、n=131 非积族、n=272 配对反控、夹层及更大组合计数。匹配代码是小图精确 DP，按区间整数权选择；对大 m 依数学化约，可换 blossom，未宣已部署。云端只读，私存且未外发、未传 Library、未用 Lean。若续，首选用真小块支持学习给近半结构备注，或优化夹层候选及找兼具低真外壳密度和小锚覆盖的双反控；不要以低阶都相同就盲推全族。
