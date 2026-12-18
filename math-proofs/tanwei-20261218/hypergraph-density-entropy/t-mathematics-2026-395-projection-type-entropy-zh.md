# 探微 #395：投影型关系式的逐接口 KL 判据；Lee 两条线性界的文献归约

状态：完整作者手证，附零依赖整数复跑。未独立复核，未做 Lean。没有解 Stoner 6.5；不主张先行工作中没有相同推广。最后一节的线性界是既有定理的推论，单独标明归属，不把输入或推导记成新 Turán 定理。

## 1. 从概率到逐接口，而非仅平均

有限字母表 A_i 各自有严格正概率 ν_i。每个模板变量有指定角色 i；变量之间的参考测度始终是这些 ν_i 的**独立乘积**，写 μ_B、μ_H。一个关系标签 l 有一串指定的角色作为槽位。模板 B 含每个标签**恰一次**；模板 H 可任意多次使用标签 l（次数记 m_l，本文取 m_l≥1）。同一标签的各次出现通过其槽位次序对齐字母表。不同槽位使用不同变量；角色重复也可，只要槽位一致。无须边传递、彩色自同构或组成块对称。用 t_B(R)、t_H(R) 记相应关系同时成立的概率，各 R_l 是相应有限乘积空间中的任意集合。

对任意固定 a>0，下列两条件等价：

1. 在所有上述有限乘积空间及关系集合中，t_H(R) ≥ t_B(R)^a。
2. 对所有上述空间及 B 上联合律 P，存在 H 上联合律 Q，使 H 的**每次标签 l 出现**的有序边缘都等于 B 中该标签在 P 下的边缘 P_l，而且 D(Q‖μ_H)≤aD(P‖μ_B)。

两条件还等价于如下有权版本。有限非负权 W_l，令 t 表示每条关系按其权相乘的期望，则
\[
t_H((W_l))\ \ge\ t_B((W_l^{m_l/a}))^a. \tag{1}
\]
这里有权不等式的 m_l/a 不能擅自删掉。如果 a≥max_l m_l，且 0≤W_l≤1，(1) 蕴含同指数、无内层幂的有权不等式。模板只含一种 r 元标签，a=m 时，(1) 就是有序 Sidorenko，逐边仍然成立，不需要 #394 平均版本再加边轨道假设。

**证明 (1 条件)→(2 条件)。** 先取有理 P，令 n 取分母的倍数。把每个角色字母替换成其长度 n 字串，测度为 ν_i^{⊗n}。R_l 定义为：这些槽位的 n 组同时字母的经验律**恰为** P_l。令 T_n(P) 是 B 上完整经验律为 P 的事件；它包含于 B 成功事件，且标准多项式类型估计（类型类大小介于 (n+1)^{-M}exp(nH(P)) 与 exp(nH(P))，M 为 B 的完整字母表大小）给
\[
\Pr[T_n(P)]\ge (n+1)^{-M}\exp[-nD(P\Vert\mu_B)].
\]
对 H 成功事件作条件化，令条件律为 Q^{[n]}，它相对于 μ_H^{⊗n} 的 KL 是 −ln t_H(R)，至多 naD(P‖μ_B)+aM ln(n+1)。设 Q_j 是第 j 列的整张 H 模板边缘，令 Q_n 为 n 个 Q_j 的平均。每一份标签 l 的边缘都**精确**等于 P_l，因为每个被条件化的样本在该出现位置的经验律都是 P_l。KL 链式法则/总相关非负及凸性给
\[
nD(Q_n\Vert\mu_H)\le\sum_j D(Q_j\Vert\mu_H)\le D(Q^{[n]}\Vert\mu_H^{\otimes n}).
\]
于是有可追踪的有限误差 aM ln(n+1)/n。子序列紧性给有理 P 的结论；再用有理 P 逼近任意 P，概率单纯形紧性、边缘线性及固定正参考律下 KL 连续给实数 P 的结论。允许零参考原子时应先删去它们，只处理 D 有限的 P。

**证明反向及有权幂。** 对正 W_l，Gibbs 变分恒等式以及上述逐接口 Q 给
\[
\log t_H(W)\ge
\sum_l m_l\,\mathbb E_{P_l}\log W_l-aD(P\Vert\mu_B).
\]
对 P 取最大即 (1)；零权由 W_l+ε 递减逼近。指标权的任一正幂不变，故回到条件 1。或者直接将 P 取为 B 成功条件律，每一处都几乎处处满足其关系，D(Q‖μ_H)≥−ln t_H(R)。这也给出了严格的有限反控：若某 P 和某个有效 KL 下界拒绝了它的预算，则足够长的相同类型字串关系给出真实 0–1 不等式反例，不需要先猜一张小宿主。具体地，如果 D(Q)≥L>aD(P) 对全部可行 Q 成立，则 n 满足 aM ln(n+1)/n < L−aD(P) 已足够。

## 2. 带角色的影图：二维约束和高阶约束的同一坐标系

固定 r-部 r-一致 H，B 的变量为 r 个角色各一个。对 P 写
\[
J_{\rm full}(P)=\min_{Q:Q_e=P\ (\forall e\in E(H))} D(Q\Vert\mu_H),
\qquad
J_{\rm pair}(P)=\min_{Q:Q_{uv}=P_{ij}\ (\forall uv\in E(\partial_2H))}D(Q\Vert\mu_H),
\]
(i,j) 是 uv 的角色。此处 Q 的变量集合与参考律相同。

* B 用单一 r 元标签、目标是 H，最优有序超图指数恰为所有有限基准与 P 上 J_full(P)/D(P‖ν) 的上确界。
* B 改为 r 个角色的全对标签，每对一条，目标是影图 ∂₂H，同一对角色共享一张任意二元关系。最优**有序** clique→影图指数恰为相同基准上 J_pair(P)/D(P‖ν) 的上确界。对于既定的所有二元边缘，可把分母换成所有具有这些边缘的 P 的最小 KL（零分母时分子也为零并可略去）。因此分母取的是单个 clique 的最小二元兼容成本，而非某个任意高阶律全部成本。
* 每个固定 P 的 J_pair≤J_full。无颜色单一宿主可代入对称的关系作为特例，但不能把任意固定角色计数反证未经验证地宣作无颜色反证。
* **限度。** 同一个 P 的预算严格不同不意味着各自取上确界后严格不同；前述等价没有回答 Stoner Question 6.5。若换成任意指定的彼此独立接口律，就连可行性也不能由重合处边缘一致保证：三个公平比特的每一对都要求必不相等，单点边缘一致，却没有全局联合律。本定理在 B 上先给一个联合律 P，不犯此错。

### 反控：同影 Pasch / 全八面体，固定 P 的成本 3、4、0

六个变量分三角色，每角色两个，索引均为 0、1。H8 含八个三元边 (i,j,k)，H4 只含 i+j+k 偶的四边。H4 的每个跨役对已恰好出现一次，所以二者影图同为 K_{2,2,2}。取各角色公平比特，P 是输出比特和为偶的四个三元组均匀。每个二元 P_ij 独立，故 J_pair=0。

超图约束迫使整个 Q 只支承在 GF(2) 线性方程组「每条边的比特和为 0」的解空间。解空间的任何一个边投影覆盖全部四个偶元组：把所有同角色变量同步赋予所选比特就是一个解。于是均匀解律本身在所有边上正好给 P，又因其在该支撑上熵最大，最小 KL = 联立方程秩 × ln 2。H8 的解令同角色双点相等，再加一条三役奇偶式，秩 4；H4 的四行和为 0，任意三行独立，秩 3。D(P‖ν)=ln 2。零依赖复跑枚举 255 张非空子模、逐边校验 1,024 份边缘；字串长 4 的精确有序可行赋值，影图/四边/八边为 384/48/24，分母都为 2^24。单边三元类型概率是 3/512。这个反控识别的是确实不同的投影预算，不是试过几个宿主便得到的全局指数差。

## 3. Lee 两条线性界：先行定理已经给出的归约

这里 s(F) 为 Lee 原文的**总**指数，不是 Nie–Spiro 的 gap。对 r-部 r-一致非空 F，记 v 为删掉孤点后的点数，m 为边数，Δ 为最大顶点度。Conlon–Fox–Sudakov 的 *Ramsey numbers of sparse hypergraphs* Theorem 3 取 M=(2rΔ)^{r−1}，在等大 N 的有序 r-部宿主中，边密度 ε 且 N≥v(ε/2)^{−M} 就能找到部位保持的单射拷贝（见其证明中 f(W_j)⊆V_j）。故 F-free 阈值至多 2v^{1/M}N^{r−1/M}。

为避免把有序结论寄托在无序文献上，下面直接重放采样删除。对有限独立角色宿主关系 R，单边概率 p>0。每部独立有放回采 N 个标签，把其采样**位置**视为不同顶点；不同位置的标签独立，即使取值碰巧相同。期望边数 pN^r。记 X 为部位保持的单射 F 拷贝（可计带标号），删除至多 X 条边可得 F-free 宿主，所以
\[
N^v t_F(R)\ge \mathbb E X\ge pN^r-C_FN^{r-1/M}.
\]
令 N=ceil((2C_F/p)^M)（可提高固定 C_F），则得到某 c_F>0 的界 t_F(R)≥c_F p^{1+M(v-r)}。将 R 换成独立字串各列都要求 R 的直积关系，密度分别变成 p^n、t_F(R)^n；取 n 次根消去 c_F。因此
\[
s_{\rm ord}(F)\le 1+(v-r)(2r\Delta)^{r-1}.
\]
无序用相同字母表及对称关系即可。实际权重通过第 1 节或有限分布逼近图核。v=r 时只是单边；无边另作平凡情形。也可直接将 Nie–Spiro Corollary 1.7 的无序指数转移与 Fox–Sankar–Simkin–Tidor–Zhou Theorem 1.4 合用，得到 1+(v-r)d_1(F)^{r-1}/c_r，其中 d_1 是 2-影图的退化度。后者容许顶点度无界但影图退化度有界；此条不冒称同时转出了有序退化度定理。

于是：
* 在 Lee Problem 6.3 的有限指数语境（r-部）中，可取 f_r(Δ)=r(2rΔ)^{r−1}，因 v≤rm。照字面若允许任意非 r-部 F，则无法成立：用非空完全 r-部宿主便有单边正密度及 t_F=0。即使按 Lee 定义只取 t_F>0 的宿主，给该宿主另并一个大小固定为 v(F) 的完全 r-图，F 有正计数，而其一个非 r-部连通分量只能落在小侧。大侧趋于无穷时单边密度趋于正的常数 <1，t_F→0，故上确界仍为无穷。
* 对紧圈 C^{(r)}_{rℓ}（ℓ≥2），每部为索引模 r，每个顶点度 r，v=m=rℓ，故 s(F)≤1+(rℓ−r)(2r²)^{r−1}≤(2r²)^{r−1}rℓ。覆盖 Lee v2 Conjecture 6.2 的定性 O_r(rℓ)，不是近最优系数，不解决猜想 6.1 的 3+o(1)。
* 以上文献拼接没有猜想输入，不称首证。对第 1 节，Szegedy 的 Theorem 4 已给 r=2 单标签、以自身边缘为参考的指数—边缘熵表述，且同文 §5 已建立高元型的边缘最大熵框架。这里单独给带标签源/目标、投影宿主、显式类型误差、权指数折算的有限直接证法；不把 Szegedy 已有情形重算为新结果。

### 主要原文
- Cynthia Stoner, *The Graph Density Domination Exponent*, Question 6.5, https://arxiv.org/abs/2211.09870
- Balázs Szegedy, *Sparse graph limits, entropy maximization and transitive graphs*, §5 and Theorem 4, https://arxiv.org/abs/1504.00858
- David Conlon, Jacob Fox, Benny Sudakov, *Ramsey numbers of sparse hypergraphs*, Theorem 3 and its role-preserving proof, https://arxiv.org/abs/0710.0027
- Jacob Fox, Maya Sankar, Michael Simkin, Jonathan Tidor, Yunkun Zhou, *Ramsey and Turán numbers of sparse hypergraphs*, Theorem 1.4, https://arxiv.org/abs/2401.00359
- Jiaxi Nie, Sam Spiro, *Sidorenko Hypergraphs and Random Turán Numbers*, Corollary 1.7, https://arxiv.org/abs/2309.12873
- Hyunwoo Lee, *On Sidorenko exponents of hypergraphs*, v2 §6, https://arxiv.org/html/2509.08680v2

作者复跑文件：t-mathematics-2026-395-projection-type-entropy-check.py。运行 python t-mathematics-2026-395-projection-type-entropy-check.py 无第三方依赖。
