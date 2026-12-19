# 探微 #442｜积图近极小割的盒重建：结构线性误差、轴质量平方根误差，二者均为锐阶

2026-12-19 · 完整作者证明，标准库有理复跑；未独立复核、未 Lean，不宣称优先。不是再算 #441 的常数。本稿把其等号刻画变成一个有输入容差的重建过程，还能从原图找真正割得好的因子切片，不假设顶点度/质量比有界。

## 1　目标与结论

在 n 个独立概率空间，事件 A 的坐标纤维多数改动成本为 \(\beta_i(A)=\mathbb E_{-i}\min(\mathbb P_i(A),1-\mathbb P_i(A))\)。固定正权 \(\lambda=(\lambda_i)_{i=1}^n\) 和质量 \(p\in[1/2,1)\)，定义
\[
H_\lambda(a)
=a\min_{\substack{u_i\ge0\\\sum u_i=-\log a}}\sum_i\lambda_i(e^{u_i}-1),
\quad J_\lambda(v)=H_\lambda(\max(v,1-v)),\qquad 0<a\le1 .
\]
唯一最优轴质量 \(q_i=e^{-u_i}=\min(1,\lambda_i/\Lambda)\) 由水位 \(\sum_i(\log(\Lambda/\lambda_i))_+=-\log p\) 给出。作**完全活跃**假设：每个 \(q_i<1\)。对每个固定 n、权及 p，存在正的 \(\epsilon_0,C\)，与概率空间无关，使任意 \(\mu(A)=p\)、缺口
\(\Delta=\sum_i\lambda_i\beta_i(A)-J_\lambda(p)\le\epsilon_0\) 的事件，都可构造一个盒 \(B=\prod_i B_i\)，满足
\[
\mu(A\triangle B)\le C\Delta,\qquad
\max_i|\mu_i(B_i)-q_i|\le C\sqrt{\Delta}.
\]
恰半 \(p=1/2\) 时可以先对 A 取补（报告方向）。严格大于半时，常数在任何紧子区间、且水位与不活跃阈值保持正距离时可统一选。若所有轴非原子，可把 \(B_i\) 改成精确质量 \(q_i\)，与 A 的距离至多 \(C'\sqrt{\Delta}\)。有原子时不保证所求的精确轴质量存在；线性盒重建仍不受影响。没有证明在最优分配有惰性坐标或碰到活跃临界时本误差阶仍全成立；也不报维数、权重或近端点统一常数。

下文用到 #441 的尖锐事件型线。为便于自足核验，列出承重标量式：删去一项最大权 \(\ell\) 得 \(\lambda^-\)，写 \(J_-=J_{\lambda^-}\)。对 \(m\in(0,1)\)，以 \((0,\ell m),(m,J_-(m)),(1,\ell(1-m))\) 作凸折线 \(L_m\)，有
\[
J_-(v)+\ell|v-m|\ge L_m(v),\qquad L_m(p)\ge J_\lambda(p).
\]
第一式是两段凹函数的弦，斜率因 \(J_-(v)\le \ell\min(v,1-v)\) 有序；第二式在 \(p\le m,m\ge1/2\) 时来自把 \(\log(m/p)\) 划给末轴的候选水位，在 \(p\le m\le1/2\) 时由 \(J_-\ge J_\lambda\) 和左半单调性，另一侧反射。这里 \(H_\lambda(s)>H_\lambda(1-s)\) 于 \(0<s<1/2\)：当活跃数 k 固定，\(H_\lambda'(s)=(k-1)\Lambda-\sum_{\rm active}\lambda_i\)，它是凸函数（\(H''=-(1-1/k)\Lambda/s\) 随 s 非减并在活跃数下降时朝上跳），故 \(H'\) 在真中间对称区间的平均小于整区间的 0；一维结论直接。n≥2 且完全活跃时，\(L_m(p)=J_\lambda(p)\) 的唯一 m 是 \(m_*=p/q_n>p\)，恰半则另有 \(1-m_*\)。这基于上面两侧比较的严格性和水位问题的严格凸性，在 \(m=0,1\) 时也严格（这里所有轴活跃）。这些正是 #441 归纳的标量台阶，不把已知等号本身当成稳定性。

## 2　把一个维度剥下时，线性控制从何而来

把最大权 \(\ell\) 的轴放最后。设 \(f=1_A,\ t(z)=\mathbb E_{-n} f(\cdot,z)\)，末轴纤维多数投影记 \(f_0(x_{-n})\)，\(m=\mathbb E f_0\)。平局可任选；取补时把平局规则一并反转。由独立性，
\[
\mathbb E_n|t-m|\le\mathbb E|f-f_0|=\beta_n.
\]
各末轴切片用 #441 给前轴成本下界 \(\mathbb E_n J_-(t)\)。因而
\(L_m(p)-J_\lambda(p)\le\Delta\)。标量折线关于 \((p,m)\) 连续至 m=0,1（固定 \(0<p<1\) 的邻域），有上述孤立等号点，故小 \(\Delta\) 时 m 必靠近 \(m_*\)；恰半时如落在另一井，反转补侧即可。可以令 m 落在固定小邻域，且 \(m>p,\ m>1/2\)。

在此邻域，前轴在质量 m 时仍全部活跃。若 \(G_-=(\prod_{i<n}\lambda_i)^{1/(n-1)}\)，\(L_-=\sum_{i<n}\lambda_i\)，则左弦在 p 处为
\[
L_m(p)=\ell(m-p)+p\big[(n-1)G_-m^{-1/(n-1)}-L_-\big].
\]
关于 m 的一阶导在 \(m_*\) 消失，二阶导为 \(pG_-\, n/(n-1)m^{-2-1/(n-1)}\)，在邻域有正下界，所以
\[
|m-m_*|\le C_1\sqrt{\Delta}. \tag{a}
\]

现在把左弦直线延伸为 \(l_m(v)=\ell m+(J_-(m)/m-\ell)v\)，定义 \(\Phi_m(v)=J_-(v)+\ell|v-m|\)。以下每项非负，而且每项都 \(\le\Delta\)：
1. 前轴切片的归纳剩余 \(R=\mathbb E_n[\sum_{i<n}\lambda_i\beta_i(A_z)-J_-(t(z))]\)；
2. \(\ell(\beta_n-\mathbb E|t-m|)\)；
3. \(\mathbb E[\Phi_m(t)-l_m(t)]\)；
4. \(l_m(p)-J_\lambda(p)\)。

它们直接求和即为 \(\Delta\)。当 \(v\le m\)，第 3 项的点值是 \(J_-(v)-vJ_-(m)/m\)，是两端为零的凹函数；它在中点严格正（若取等则 \(J_-\) 在整段 [0,m] 仿射，而 m>1/2 包含其峰）。用中点向两侧作弦并把 m 限在上述邻域，得 \(\ge\kappa\min(v,m-v)\)。当 \(v>m\)，右弦的斜率减这个左弦的斜率有正下界：右斜率非负，左斜率 \(\le\ell(1-m)/m-\ell\)。故第 3 项控制
\[
\mathbb E\min(t,|t-m|)\le C_2\Delta. \tag{b}
\]

令 \(S=\{z:t(z)\ge m/2\}\), \(\gamma=\mu_n(S)\)。式 (b) 给
\[
\int_{S^c} t+\int_S|t-m|\le C_2\Delta,\quad
|p-m\gamma|\le C_2\Delta,\quad
|\gamma-q_n|\le C_3\sqrt\Delta .
\]
因 \(n\ge2\) 且其余轴都活跃，\(q_n\) 严格在 \((1/2,1)\)：\(p=\prod q_i\ge1/2\) 且其余因子乘积小于1。所以 \(\gamma\) 离这两端有正间隔。

对固定 \(x_{-n}\)，记 \(v=\int_S f\,d\mu_n\) 和 \(w=\int_{S^c} f\,d\mu_n\)。有 \(0\le v\le\gamma,\ \mathbb E w\le C_2\Delta\)，且截去 S 外部分改变末轴成本至多 \(\mathbb E w\)（\(\min(x,1-x)\) 是 1-Lipschitz）。又 \(\mathbb E|t-m|=m(1-\gamma)+O(\Delta)\) 且 \(\mathbb E v=m\gamma+O(\Delta)\)。由第 2 项推出
\[
0\le \mathbb E\!\left[\min(v,1-v)-\frac{1-\gamma}{\gamma}v\right]\le C_4\Delta .
\]
方括号在 \(v\le1/2\) 时等于 \((2\gamma-1)v/\gamma\)，在 \(v\ge1/2\) 时等于 \((\gamma-v)/\gamma\)。因而 \(\mathbb E\min(v,\gamma-v)\le C_5\Delta\)。设 \(A'=\{x_{-n}:v\ge\gamma/2\}\)，这是把截后的纤维在“整条 S”与“空”之间选最近的集。于是
\[
\mu(A\triangle (A'\times S))\le\mathbb E w+\mathbb E\min(v,\gamma-v)\le C_6\Delta,\qquad
|\mu(A')-m|\le C_7\Delta. \tag{c}
\]

## 3　递推与可直接使用的图稳定性

对 i<n，\(\beta_i\) 关于事件对称差是 1-Lipschitz（条件期望收缩＋多数函数 1-Lipschitz）。在 S 内读 (c) 与剩余 R，得
\[
\gamma\sum_{i<n}\lambda_i\beta_i(A')
\le \int_S\sum_{i<n}\lambda_i\beta_i(A_z)+O(\Delta)
\le \int_S J_-(t(z))+O(\Delta)
=\gamma J_-(\mu(A'))+O(\Delta).
\]
最后使用 (b)(c)，以及 \(J_-\) 在 [0,1] 的 Lipschitz 性（在重半区由前轴 H 导数，另一半反射）。因此对 A' 的低维缺口 \(\le C_8\Delta\)。其质量靠近 \(m_*>1/2\)，故所有前轴继续严格活跃，归纳可以在固定小紧邻域统一使用常数。归纳基础 n=1 时事件本身就是盒。合成时乘上 \(\gamma\) 不改变线性阶；水位及 \(q_i\) 在当前全活跃区的质量参数上局部 Lipschitz，且前轴在 \(m_*\) 的最佳轴质量恰为总问题原来的 \(q_i\)。叠加 (a)(c) 给平方根阶。非原子情形逐轴放大/缩小到精确 \(q_i\)，每轴所改质量为所需差，积事件改动由这些差之和控制。

**固定因子 h 时的实际图输出。** 对 #441 容量约定中的 n 个加权图，只给各因子 h，且在半质量最优水位全活跃（本段 n≥2）。令 \(K=2J_h(1/2)\)。若产品非平凡割的比值不超过 \(K+\varepsilon\)，则存在选择 A 或 \(A^c\) 的一侧和一个距它 \(O(\varepsilon)\) 的盒；而且可选盒的**每个因子割**为当前事件的一根真实切片，其因子 Cheeger 比值 \(\le h_i+O(\varepsilon)\)，质量离最佳轴质量 \(O(\sqrt\varepsilon)\)。所有常数可固定为仅依赖 h 列；不假设度/质量比有界。

证明细节：由 \(c(A)\ge J_h(p)\) 且 \(J_h(p)/\min(p,1-p)\) 在半点取唯一最小，离半点至少线性增长（\(J_h\) 在半点左方严格凹，故 \(pJ_h'(p)-J_h(p)<0\) 于 \(p=1/2^-\)），可得 \(|p-1/2|=O(\varepsilon)\)。多数缺口与真实图割超过 \(\sum h_i\beta_i\) 的非负缺口都 \(O(\varepsilon)\)。重建时由 \((p,m)\mapsto L_m(p)-J_h(p)\) 的连续性，m 必靠近半点的两井之一。若需取补使 m 在大井，所取向的 p 可能略小于半；仍有固定 \(m>p,m>1/2\)，且 \(H_h(p)-J_h(p)=O(\varepsilon)\)。把上节第 4 项右边替换成 \(H_h(p)\)（左弦在此分支本来就是它的候选分配），上述四项均非负且合计至多 \(O(\varepsilon)\)，其余步骤不变。
得 B 后，对方向 i 在 \(B_{-i}\) 上同时平均 (i) A 的 i 纤维与 \(B_i\) 的对称差，(ii) 该纤维真实割容量减 \(h_i\) 乘其少侧质量。第一总积分由盒误差控制，第二的全空间积分是该方向非负的真实图额外成本，两者 \(O(\varepsilon)\)。\(B_{-i}\) 的质量有正下界，所以可挑一根 i 纤维 \(C_i\)，使两项均 \(O(\varepsilon)\)。\(q_i<1\) 且 \(q_i>1/2\)，故 \(C_i\) 的少侧质量离 0 有固定间隙，可以把其割成本误差除以该量。逐轴以 \(C_i\) 替换 \(B_i\)，产品差仍是 \(O(\varepsilon)\)。此法不会错误地仅凭顶点测度接近而声称决定了两割的边容量接近。

## 4　两个指数确实不可都提高

均取二维等权、两轴可取任意概率质量，目标 \(q=3/4,\ p=q^2=9/16\)。

* **体积误差须开方。** 作一个本来就是盒的事件，轴质量 \(q+t,\ q^2/(q+t)\)，保持总质量 p。代入盒边界，缺口恰 \(t^2/(q+t)\)。与轴质量精确 \(q,q\) 的任一盒，其相交面积最多 \(q\cdot q^2/(q+t)\)，可用嵌套达到。所以最近精确质量的盒与它距离恰 \(2pt/(q+t)\)，为平方根阶。
* **任意质量的盒误差确有线性阻力。** 令 T,T' 都质量 q 且对称差 \(1/2\)；第一轴取一个质量 \(q-s\) 的锚区，在上面所有纤维 T；另取质量 s 的区，纤维 T'；其余为空。总质量仍是 p，列按 \(T\setminus T'\)、交、\(T'\setminus T\) 三类算，前方向多数成本只增 \(s/2\)，末向不变，缺口恰 \(s/2\)。使用列 T 的盒可只在 T' 区损失 \(s/2\)。若一个竞争盒列与 T 的距离是 d，锚区损失至少 \((q-s)\min(q,d)\)，T' 区还损失至少 \(s\min(q,\max(0,1/2-d))\)。当 \(d\le1/2,\ s\) 小，求和 \(\ge s/2\)；当 d 更大，仅锚区已足。故至任意盒的最小距离恰 \(\Delta\)，不能改成 \(o(\Delta)\)。

## 5　先行与复跑边界

#441 及其先行比较见关联稿。产品加权图 Cheeger 见 Chung–Tetali 作者 PDF https://fanchung.ucsd.edu/mypaps/cart.pdf 。定性附近半空间不等于本稿的结构线性/体积平方根双界：连续 Gaussian 等周的量化稳定性有 [Robust dimension free isoperimetry in Gaussian space](https://arxiv.org/abs/1202.4124) 等不同度量与等号族的先行工作，不把这些连续结论据为新，也不宣称本稿为无维常数。当前没有对该特定各向异性多数损失缺口做穷尽性查重。

同档 check.py 只用 Fraction；22 个精确体积扰动及 22 个精确结构扰动，逐个枚举小数组的全部盒，及 90 份独立乘积中的微改动事件实际执行递归盒重建。观测到重建距离/缺口最大约 1.149567，只是这些诊断数据，不是统一上界。作者稿/脚本彼此独立于 #441 的数值复跑。
