# 探微 #468：Sinkhorn 在低温平衡附近的真实多时钟非线性动力学

状态：作者完整手证、标准库作者复跑；未独立复核，未 Lean 化，不宣称首证。#463/#465 算的是固定点的线性化谱；本稿算**已经处在平衡对数坐标的有界邻域内**时，普通 Sinkhorn 的真实非线性轨迹。它既不是 Newton 修正，也不是任意初始化的全局迭代复杂度。

## 1. 一个时钟的收敛定理

设固定有限矩形非负计划 \(X^\epsilon\)，行列边际 \(a^\epsilon,b^\epsilon\) 都收敛到严格正值，两边总量相同。它可来自低温熵运输，也可直接给定。以平衡列乘子为基准，写另一个列乘子的对数差 \(z\)。对任意 \(X=X^\epsilon\)（下式省略上标），定义
\[
 A_i(z)=\sum_j(X_{ij}/a_i)e^{z_j},\quad
 Y_{ij}(z)=X_{ij}e^{z_j}/A_i(z),\quad B_j(z)=\sum_iY_{ij}(z).
\]
一次先行后列的 Sinkhorn 更新等价于
\[
 {\cal T}_\epsilon(z)_j=z_j+\ln[b_j/B_j(z)]
      =-\ln\sum_i\frac{X_{ij}/b_j}{A_i(z)} .
\]
给一个成对的行列分区：每一块 \(A\) 同时含非空行集 \(R_A\) 和非空列集 \(S_A\)。令 \(X^\epsilon_{AB}\) 表示从 \(R_A\) 到 \(S_B\) 的合计。取时间步 \(\tau_\epsilon\downarrow0\)，假定
\[
 X^\epsilon_{AB}/\tau_\epsilon\to f_{AB}\ge0\quad(A\ne B),\qquad
 m^\epsilon_A=b^\epsilon(S_A)\to m_A>0.
\]
块内部须确实快于这个时钟：定义列图边权 \(H^\epsilon_{jk}=\sum_i X^\epsilon_{ij}X^\epsilon_{ik}/a_i^\epsilon\)（此处 \(j\ne k\)）。对任意列场 \(z\) 及其 \(b^\epsilon\)-加权块均值 \(u_A\)，设存在 \(\gamma_\epsilon/\tau_\epsilon\to\infty\) 使
\[
 \sum_A\sum_{\substack{j<k\\j,k\in S_A}} H^\epsilon_{jk}(z_j-z_k)^2
     \ge \gamma_\epsilon\sum_A\sum_{j\in S_A}b_j^\epsilon(z_j-u_A)^2 .
\]
单列块不要求内部连边，全为单列时任取 \(\gamma_\epsilon=1\) 即可。

若初始 \(z^\epsilon_0\) 距有界的块常值植入 \(u_0\) 在 sup 范数趋 0，则 \(z^\epsilon_{\lfloor t/\tau_\epsilon\rfloor}\) 在每个有限 \(t\) 区间一致收敛至下列 ODE 的块常值植入：
\[
 \boxed{m_A\dot u_A
   =\sum_{B\ne A}\{f_{AB}(e^{u_B-u_A}-1)-f_{BA}(e^{u_A-u_B}-1)\}.}
\]
更精确的误差为 \(O_T(\|z^\epsilon_0-u_0\|_\infty+\tau_\epsilon+
 \sqrt{\tau_\epsilon/\gamma_\epsilon}+\delta_\epsilon)\)，其中
\(\delta_\epsilon=\max|X^\epsilon_{AB}/\tau_\epsilon-f_{AB}|+\max|m_A^\epsilon-m_A|\)（第一最大只对 \(A\ne B\)）。常数依赖固定维数、初始有界范围和时限。

\(f\) **允许有净流**（例如 #465 的移动边际），此时 ODE 中各项的 \(-1\) 不可删掉：这是相对实际平衡而非绝对更新。若各块入流等于出流，它们在每行总和中相消。其线性化 \(m_A\dot u_A=\sum_B(f_{AB}+f_{BA})(u_B-u_A)\) 恰给此前的质量拉普拉斯，但有限振幅时一般不等于该线性轨迹。

## 2. 两个控制量使慢时间证明闭合

第一，\({\cal T}\) 单调、常量平移等变，由 \(-\ln\sum Q/A\) 直接见；故 sup 非扩张，所有迭代保持在初值的最小、最大之间。证明中可先取初值精确为 \(u_0\) 的块植入，最后用非扩张吸收任意 \(o(1)\) 初值误差。

第二，置
\[
 \Psi(z)=\sum_i a_i\ln A_i(z)-\sum_j b_j z_j .
\]
\(\Psi(0)=0\)、\(\nabla\Psi(0)=0\)、\(\Psi\) 凸，且 \(\nabla\Psi(z)=B(z)-b\)。其 Hessian 为行分布方差之和，等价于边权 \(\sum_iY_{ij}(z)Y_{ik}(z)/a_i\) 的列拉普拉斯。沿从 0 到任意有界 \(z\) 的线段，非零行概率只差有界乘法因子，Hessian 因而逐边与 \(H^\epsilon\) 可比。精确块常值初态的 \(H^\epsilon\) 能量只有 \(O(\tau_\epsilon)\)：任一行抽两次，若两列分居不同块至少有一次离开该行所在块；跨块列边权总量不超过常数乘总跨块流。Taylor 因此得 \(\Psi(z_0)=O(\tau_\epsilon)\)。

令 \(d_j=\ln(b_j/B_j(z))\)。用 \(\ln u\le u-1\)：
\[
 \Psi(z+d)-\Psi(z)
 \le\sum_i a_i\!\left(\sum_j [Y_{ij}(z)/a_i]\,b_j/B_j(z)-1\right)
    -\sum_j b_jd_j
 =-\mathcal D(b\|B(z)),
\]
其中右端 KL 用等总质量向量，正好是 \(-\sum b_j\ln(b_j/B_j)\)。所以总 KL 耗散 \(\sum_{k\ge0}\mathcal D(b\|B(z_k))\le\Psi(z_0)=O(\tau_\epsilon)\)。另一方面 Hessian 的下比较和块内快能量不等式给**所有**迭代
\[
 \|z_k-u(z_k)\|_\infty=O\!\big(\sqrt{\tau_\epsilon/\gamma_\epsilon}\big) .
\]
不是把每轮内部误差直接累加 \(\tau_\epsilon^{-1}\) 次；那样会丢掉此判据真正允许的任意快慢比。

## 3. 精确块均值账目与 Euler 约化

精确更新下，\(m^\epsilon_A(u_{A,k+1}-u_{A,k})=\sum_{j\in S_A} b_j\ln(b_j/B_j)\)。将其重写为
\[
 b(S_A)-B(S_A)+R_{A,k},\qquad
 R_{A,k}=\sum_{j\in S_A}[b_j\ln(b_j/B_j)+B_j-b_j]\ge0 .
\]
上一节使 \(\sum_{k,A}R_{A,k}\le\Psi(z_0)=O(\tau_\epsilon)\)。这消掉了内部非线性造成的均值漂移：单步不必为零，但整个慢窗的总量趋零。

基本计划 \(X\) 和当前行归一计划 \(Y\) 的行边际相同，所以
\[
 b(S_A)-B(S_A)=\sum_{B\ne A}\{Y_{AB}-X_{AB}-(Y_{BA}-X_{BA})\}.
\]
当 \(z\) 在各块离均值至多 \(\rho\) 时，对 \(i\in R_A\)，
\(A_i(z)=e^{u_A}[1+O(\rho+\tau_\epsilon)]\)：行 \(i\) 跨块概率为 \(O(\tau_\epsilon)\) 且初始振幅一致有界。因此
\(Y_{AB}=X_{AB}e^{u_B-u_A}[1+O(\rho+\tau_\epsilon)]\) 对 \(A\ne B\)，逐块成立。代入上式，取 \(\rho=O(\sqrt{\tau_\epsilon/\gamma_\epsilon})\)，块均值是上述 ODE 向量场的一次 Euler 步加上
\(O(\tau_\epsilon[\rho+\tau_\epsilon+\delta_\epsilon])+R_{A,k}/m_A^\epsilon\)。
平均场光滑且它的最大分量非增、最小分量非减，故在共同有界区间 Lipschitz。一阶 Euler 的误差递推加上总 \(R\) 界，在 \(\lfloor T/\tau_\epsilon\rfloor\) 步内用离散 Gronwall 得第 1 节速率。

该 ODE 是质量内积下的负梯度流，势能为
\(\sum_{A\ne B} f_{AB}[e^{u_B-u_A}-1-(u_B-u_A)]\)。
在每个非零流量的**弱连通**分量守恒质量均值；若初始振幅为 \(R\)，其 Hessian 至少为 \(e^{-R}\) 倍电导 \(f_{AB}+f_{BA}\) 的质量拉普拉斯。所以每个分量以至少 \(e^{-R}\lambda_2\) 的指数率趋其均值（在质量范数中；单点块本来不动）。这同时处理有源汇的有向层，不需要强连通。

## 4. 从任意收敛的有界相对初态拼出全部台阶

额外设 \(X^\epsilon\to X^0\)。以 \(X^0\) 的二分支撑分量为最细配对分区 \(P_0\)，每个分量的初值不必已常值。假设给定有限多个 \(\tau^{(1)}_\epsilon\gg\cdots\gg\tau^{(L)}_\epsilon\downarrow0\) 和严格粗化 \(P_0,\ldots,P_L\)，在第 \(\ell\) 窗用旧分区 \(P_{\ell-1}\) 满足第 1 节假设，所得 \(f^{(\ell)}\) 的弱连通合并恰是 \(P_\ell\)。例如 #463、#466、#467 的固定分层跨格首项给这样的尺度；旧块内以较早的高流量边取生成树，与零温支撑一起给 \(\gamma_\epsilon/\tau^{(\ell)}_\epsilon\to\infty\)。假设最后 \(P_L\) 是一块时可言及最终常值；分量若仍彼此分离，结论只到所给层。

若 \(z^\epsilon_0\to z^0\)，先在 \(X^0\) 的每个支撑分量运行零温矩阵上的离散 \({\cal T}_0\)，得到一个块常值 \(c_A\)。其存在可自证：在有界振幅内，\(\sum_k\mathcal D(b^0\|B^0(z_k))<\infty\)，故所有极限点为 \(\Psi_0\) 的极小点，即支撑块常值；每块的列质量和固定，块均值每步恰增 \(R_{A,k}/m_A^0\ge0\)，有界并收敛，故极限唯一。**这一步通常不是初始向量的质量平均**；例如一个内秩一块在一步后成为 \(\ln\) 加权 \(e^z\) 平均。

第一宏窗从这些 \(c_A\) 开始；以后每一宏窗从上一窗弱分量内部的质量均值开始。具体对 \(\ell\) 和 \(t>0\)，以**原始迭代计数** \(k=\lfloor t/\tau^{(\ell)}_\epsilon\rfloor\) 观察，也得到对应 ODE 的有限窗极限（可在 \(0<t_0\le t\le T\) 上一致）。如 \(k_\epsilon\tau^{(\ell)}_\epsilon\to\infty,\ k_\epsilon\tau^{(\ell+1)}_\epsilon\to0\)，所得向量趋 \(P_\ell\) 的相应常值台阶。若最后一档后 \(k_\epsilon\tau^{(L)}_\epsilon\to\infty\) 且最终只一块，则趋由这些质量平均传递得到的全局常值。

拼接证明：对固定有限步 \({\cal T}_\epsilon^k\to{\cal T}_0^k\)；以对角选取得 \(k_0^\epsilon\to\infty\) 且 \(k_0^\epsilon\tau^{(1)}_\epsilon\to0\)，状态趋 \(c_A\)。第 1 节在这一可忽略的时间偏移后给第一窗。此窗 ODE 在每个新块趋其质量平均；用固定时限收敛再作对角选取，可以挑 \(k_1^\epsilon\) 满足 \(k_1^\epsilon\tau^{(1)}_\epsilon\to\infty,\ k_1^\epsilon\tau^{(2)}_\epsilon\to0\)，迭代已趋相应新块常值。归纳。在证明任意给定的中间序列 \(k_\epsilon\) 时，将这个对角选取额外限制在 \(k_1^\epsilon\le k_\epsilon\)（两者第一档缩放时间都可趋无穷）；剩余迭代在下一窗的缩放时间趋零，用第 1 节控制。最后一窗后以 sup 非扩张兜住已经接近的全局常值。这不是说每个观察时刻恰好已完成某阶，而是对上述明确的相对时标取极限。

## 5. 非线性校验和一个带内部预处理的两阶段例

两个单位块，双向有效流 \(f_{12}=f_{21}=a\)。令 \(d=u_1-u_2\)，则
\[
 \dot d=-4a\sinh d,\qquad \tanh(d(t)/2)=e^{-4at}\tanh(d(0)/2).
\]
所以大一点的初始对数差，**不**按 \(d(0)e^{-4at}\) 运行。一般双块 \(P=f_{12},Q=f_{21}>0,\ K=1/m_1+1/m_2\)，\(y=e^d\) 满足 \(y'=-K(y-1)(P+Qy)\)，比值 \((y-1)/(P+Qy)\) 以 \(e^{-K(P+Q)t}\) 衰减，给移动边际的另一独立闭式对照。

四点例：零矩阵极限的 \(A=\{1,2\}\) 是每格 \(1/2\) 的块，两单点 \(B,C\) 对角为 1。加入对称跨流 \(1\leftrightarrow B,2\leftrightarrow B\) 各 \(\theta\)，\(1\leftrightarrow C\) 为 \(\theta^2\)，\(B\leftrightarrow C\) 为 \(2\theta^2\)，在对角按度扣回，行列质量都为 1。初始对数向量 \((2,-1,-0.4,0.9)\)，第一块先趋 \(a=\ln[(e^2+e^{-1})/2]\)，不是 \((2-1)/2=0.5\)。第一窗 \(\theta k\) 下 \(A,B\) 质量 \(2,1\)、双向有效流 2，差满足 \(d'=-6\sinh d\)。跨窗台阶 \(((2a-0.4)/3,(2a-0.4)/3,(2a-0.4)/3,0.9)\)，前三值 \(0.770293447\ldots\)。最后窗 \(\theta^2 k\) 下三点大块与 \(C\) 质量 \(3,1\)、双向有效流 3，差满足 \(d'=-8\sinh d\)。这些是独立闭式，可用全四维普通 Sinkhorn 直接检验。

## 6. 先行对照与可复验范围

[Wang 的 cold Sinkhorn](https://arxiv.org/abs/2607.00665) 研究按 \(t=\epsilon k\) 缩放、走向未正则运输最优集的分段动力学；[Berman 的 Monge–Ampère 极限](https://link.springer.com/article/10.1007/s00211-020-01127-x) 是连续/离散联合极限；[Knight 的经典局部分析](https://epubs.siam.org/doi/10.1137/060659624) 给固定点附近的线性速率。本稿结果是**固定有限图、相对平衡的对数倍率扰动保持有界**时，指数或其它分离慢窗上的真实非线性有限图 ODE 及其匹配。若物理对偶势离平衡为 \(O(1)\)，对应对数扰动可能为 \(O(1/\epsilon)\)，这里的均匀估计不覆盖它；不宣称两种冷动力学互相替代，也不穷尽先行结果。

同前缀 check.py 用 Python 3 标准库直接运行完整普通 Sinkhorn，不以块 ODE 代替迭代。作者复跑：48 个单档闭式（含不对称移动边际），40 个双档窗口/台阶，800 步均值 KL 恒等式及累计耗散检查。四点例在 \(\theta=0.0032\) 的第一窗、跨窗台阶、最后窗的最大误差分别约 0.00722、0.03544、0.00386；数值不代替上面的极限定理。
