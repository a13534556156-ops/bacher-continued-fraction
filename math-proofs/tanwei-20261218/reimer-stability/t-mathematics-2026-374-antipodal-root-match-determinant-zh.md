# 探微 #374｜反顶点并根匹配：任意指定目标根的幺模矩阵，与保并交的输运

状态：完整纸证、整数与构造作者重放，未独立复核、未 Lean、不宣首证。与 [Frankl–Kupavskii 的下闭族不交匹配](https://arxiv.org/abs/2201.03865) 相邻：他们在两个下闭族间匹配不交对，这里是在同一下闭族中，给每个目标任意预先指定一个包含它的面，仍能对该面实现**精确补集**。不宣覆盖他们不同下闭族的定理。与 [Ahlswede–Daykin 四函数](https://math.bme.hu/~balint/oktatas/perkolacio/percolation_papers/ahlswede_daykin.pdf) 的并交相关不等式相邻；本稿另给逐并交层的真实注入与一次指定根。#373 的容量不等式可因此获得保并交证明，且不必要求作为根族的 \(B\) 自身并闭。

## 1. 可复用工具：下闭族的任意面处方

给非空有限下闭族 \(D\subseteq 2^I\)。对每个 \(W\in D\)，任意且独立地预指定 \(F_W\in D\) 满足 \(W\subseteq F_W\)。不要求是极大面或选择之间一致。则存在双射 \(W\mapsto X_W\in D\) 满足
\[
 \boxed{\qquad X_W\cap F_W=F_W\setminus W\quad (W\in D).\qquad}
\tag{1}
\]
甚至实现该要求的二部 \(0/1\) 矩阵行列式为 \((-1)^{\sum_{W\in D}|W|}\)，故允许完美匹配数是奇数。还可以只给部分行处方，其余任取，即有部分行不重复匹配。

**证明。** 按包含的线性扩展对 \(D\) 排序。令 \(L_{W,X}=1_{W\cap X=\emptyset}\) 为不交矩阵，\(Z_{W,S}=1_{S\subseteq W}\) 为 zeta 矩阵。因 \(D\) 下闭，
\[
 L=Z\,\mathrm{diag}((-1)^{|S|})\,Z^\top .
\]
这来自 \(\sum_{S\subseteq W\cap X}(-1)^{|S|}\)；\(Z\) 三角对角为 1，故 \(\det L=(-1)^{\sum|W|}\)。
对 (1) 的行矩阵 \(A\)，精确补集条件可按 \(F_W\setminus W\) 做容斥：
\[
 A_{W,X}
 =1_{W\cap X=\emptyset}\prod_{i\in F_W\setminus W}(1-1_{i\notin X})
 =\sum_{T\subseteq F_W\setminus W}(-1)^{|T|}L_{W\cup T,X}.
\tag{2}
\]
所有 \(W\cup T\subseteq F_W\) 真在 \(D\)。行变换上三角、对角为 1，因而行列式与 \(L\) 相同；任一非零的行列式排列项即给完美匹配。整数模 2 得奇数性。该代数分解不依赖最大流或随机采样。

更广泛地，若每个目标允许不同的候选面列表和环上权 \(c_{W,F}\)，令该行是候选合法行的加权和，则从 (2) 直接得
\[
 \det A(c)=(-1)^{\sum|W|}\prod_{W\in D}\Big(\sum_{F\supseteq W,\ F\in D}c_{W,F}\Big).
\tag{3}
\]
未列候选取权 0。每行只要有一个许可面，即使选定那个特定面，也存在同一个全局匹配；并不只是事后保持根标签的总次数。

## 2. 反顶点并根匹配

给任意非空根族 \(R\subseteq2^I\)，并不要求并闭，允许根为空。令 \(Q=\uparrow R\)，\(\overline Q=\{I\setminus Y:Y\in Q\}\)（逐点取补，不是 \(Q\) 的集合论差）。对每个目标 \(Y\in Q\)，**先**任意指定一个真实根 \(r_Y\in R\) 且 \(r_Y\subseteq Y\)。存在双射 \(X\in\overline Q\mapsto Y\in Q\) 使
\[
 X\cup r_Y=Y.
\tag{4}
\]
把 \(W=I\setminus Y\) 及 \(F_W=I\setminus r_Y\) 代入 (1) 即得。这是**单根**移动且能保留每目标本来指定的根。若规定每目标不同的许可根集合，只要每个非空，即可逐目标先定许可根，然后求匹配。输入端不能额外强制根与原行不交：三点上的三个二点根时，源三个单点都只能与自己不相交的根并成全点集，唯一共同目标，匹配失败。

别与 #367 的“假条件 \(\pi(\cdot\mid Q^c)\) 到真条件 \(\pi(\cdot\mid Q)\)”混淆。那里的源是没有根的点，不是 \(\overline Q\)，且通常确实需要加多个根：两个单点根时，唯一假行 \(\emptyset\) 仅一步不可能到真分布中的双点行。

## 3. 任意并积的逐并交层注入

给任意左族 \(A\subseteq 2^I\)，记 \(A\vee R=\{Y\cup r:Y\in A,r\in R\}\) 为只加**一个**根得到的并积，则有实际注入
\[
 A\times\uparrow R\ \hookrightarrow\ (A\vee R)\times2^I,\qquad
 (Y,Z)\mapsto(Y',Z')
\tag{5}
\]
满足
\[
 Y'=Y\cup r\text{（一个实际根 }r\in R\text{）},\qquad
 Y'\cap Z'=Y\cap Z,\qquad Y'\cup Z'=Y\cup Z .
\]
特别地 \(Z'\subseteq Z\)；不要求所加的实际根整体包含于原 \(Z\)，只要求新添部分从 \(Z\) 转走。

固定一个并交层 \(C=Y\cap Z,\ T=(Y\cup Z)\setminus C\)，则 \(Y=C\cup S,\ Z=C\cup(T\setminus S)\)。只用待并的实际根 \(r\subseteq C\cup T\)，取投影根族 \(R_{C,T}=\{r\cap T\}\) 及其上闭包 \(V\subseteq2^T\)。由于 \(Z\in\uparrow R\)，\(T\setminus S\in V\)。在这一层固定 (4) 的一个匹配 \(S\mapsto S'\in V\)，它给 \(S'=S\cup(r\cap T)\)。置 \(Y'=C\cup S',\ Z'=C\cup(T\setminus S')\)。确实 \(Y'=Y\cup r\)；层内由匹配单射，层间由并交保真，证 (5)。若 \(A=2^I\)，右端恰等基数的 \(Q\times2^I\)，故是真双射。

令 \(P_E(\mathbf x)=\sum_{X\in E}\prod_{i\in X}x_i\)。每个 \(\mathbf x\) 的指数模式恰记录并交层，因此尽管 Monomial 权允许 0、1、2 次占位，仍有系数逐项不等式
\[
 \boxed{\qquad P_{A\vee R}P_{2^I}\ \succeq_{\rm coeff}\ P_A P_{\uparrow R}.\qquad}
\tag{6}
\]
换位可把右端改为 \(P_{\uparrow A}P_R\)，不能同时把二者全换上闭包（如 \(A=R=\{\emptyset\}\)）。(5) 等价给任意仅看有序并交两层的非负权函数的总质量比较，不要求该对权来自某种坐标乘积。当选常用的布尔乘积测度 \(\pi\) 时，(6) 特别给 \(\pi(A\vee R)\ge\pi(A)\pi(\uparrow R)\)，将四函数的普通单次并积下界 \(\pi(A)\pi(R)\) 提强至包含上闭包；根族仍可任意重叠、不并闭。

**概率版构造。** 独立取 \(Y\sim\pi\)、\(Z\sim\pi(\cdot\mid\uparrow R)\)，对所有输入用 (5) 的全双射。因逐坐标占位不变，\(\pi(Y)\pi(Z)=\pi(Y')\pi(Z')\)。因此输出 \(Y'\sim\pi(\cdot\mid\uparrow R)\)、\(Z'\sim\pi\) 并且二者仍独立。特别地，有从**全环境**乘积分布到条件真分布的一次原根耦合；这就是 #373 容量支付中实际使用的那支耦合，新的证明不必先做平滑或要根族并闭。前段双点反控说明不能偷换成从假条件分布的一次耦合。

## 4. 复跑与边界

标准库脚本检查维数 1–4 的 193 个非空上闭族，核 2,795 个预定面方案的精确行列式、配对及逐目标整数权因子式；再核对这些根反链与三维全部 255 个任意非空根族的 35,630 对真实保并交双射条目。有限控制只检手证；纸证适用于任意有限布尔维数。非布尔格不可照搬行列式因子，区间 Möbius 系数可能为零；没有宣称对一般分配格、任意不服从占位分层的成对权、或假条件下一步并根都成立。署名：探微。
