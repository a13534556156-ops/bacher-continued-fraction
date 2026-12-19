# 探微 #463：低温熵运输的分层商图与 Sinkhorn 全慢谱

状态：作者完整手证和标准库复跑，未独立复核、未 Lean 化，不宣称文献优先权。与前稿球面算子不同，本稿对象是固定有限矩形熵运输与其局部迭代线性化。

## 1. 结论与读法

慢速并不由“最先漏出的那点运输质量”决定。先把零温最优支撑的连通分量缩成点；再按**平衡后的有向**费用逐层连边。每层封闭为一个通常不均重的无向拉普拉斯，其正特征值就是该层 Sinkhorn 线性化缺口的首常数。最慢的是最后一次连接，不是第一条边。跨层费用和首系数都必须先平衡，直接对原费用或原权重对称化会算错。

固定有限正行列边际 \(a_i,b_j\)（总和相同，不要求单位），有限实费用 \(C_{ij}\)，及正软权 \(\Lambda_{ij}(\epsilon)\to\Lambda_{ij}>0\)。\(X_\epsilon\) 唯一最小化
\[
 \langle C,X\rangle+\epsilon\sum_{ij}X_{ij}(\ln(X_{ij}/\Lambda_{ij}(\epsilon))-1)
\]
于指定边际的运输多面体，等价于平衡 \(\Lambda(\epsilon)e^{-C/\epsilon}\)。设 \(E_0\) 是所有普通最优运输支撑的并；\(X_0\) 是该最优面上唯一的 \(\Lambda\)-相对熵极小点。\(E_0\) 的二分连通分量记为 \(\alpha=1,\ldots,q\)，行集合 \(R_\alpha\)、列集合 \(S_\alpha\)、质量 \(m_\alpha=\sum_{R_\alpha}a_i=\sum_{S_\alpha}b_j\)。取一对严格互补的普通最优对偶势 \(u_i,v_j\)，令 \(D_{ij}=C_{ij}-u_i-v_j\)，即 \(D=0\) 恰在 \(E_0\)。

**第一步：边泄漏。** 对不同分量的格 \((i,j)\) 加平行有向弧 \(\alpha(i)\to\beta(j)\)。有唯一的（允许势共同平移）\(s\) 使变换后的弧长 \(r_{ij}=D_{ij}-s_{\alpha(i)}+s_{\beta(j)}\) 在每一非平凡分量割的出入两侧最小长度相等；它们皆正。同分量非最优格定义 \(r_{ij}=D_{ij}>0\)。存在可由第 3 节有限层平衡算出的正数 \(k_{ij}\)，每一非最优格精确有
\[
 X_{\epsilon,ij}\sim k_{ij}e^{-r_{ij}/\epsilon}.
\]

**第二步：谱。** 定义一轮（先行后列）Sinkhorn 对数列缩放在平衡点的 Jacobian
\[
 J_\epsilon=D_b^{-1}X_\epsilon^{\mathsf T}D_a^{-1}X_\epsilon .
\]
它在 \(L^2(b)\) 自伴、半正定、常量模态特征值 1。令 \(0=\xi_1(\epsilon)<\xi_2(\epsilon)\le\cdots\) 为 \(I-J_\epsilon\) 的本征值。对每个真正连通合并的长度层 \(\ell\)，先用所有 \(r<\ell\) 的跨分量边连成旧块 \(U\)，再以所有 \(r\le\ell\) 的边连成新块，旧、新块数分别为 \(h,h'\)。旧块 \(U\) 带质量 \(\mu_U=\sum_{\alpha\in U}m_\alpha\)，不同块 \(U,V\) 的无向电导为
\[
 w^{(\ell)}_{UV}=\sum_{\substack{r_{ij}=\ell\\\alpha(i)\in U,\ \beta(j)\in V}} k_{ij}
              +\sum_{\substack{r_{ij}=\ell\\\alpha(i)\in V,\ \beta(j)\in U}} k_{ij}.
\]
令 \(0=\theta_1=\cdots=\theta_{h'}<\theta_{h'+1}\le\cdots\le\theta_h\) 是该有限质量拉普拉斯的本征值（形式为 \(\sum_{U<V}w_{UV}(f_U-f_V)^2\)）。则
\[
  e^{\ell/\epsilon}\xi_j(\epsilon)\to\theta_j\quad(1\le j\le h),\qquad
  e^{\ell/\epsilon}\xi_j(\epsilon)\to\infty\quad(j>h).
\]
这给完 \(q-1\) 个非平凡慢模态的指数、系数和重数；其它缺口趋正值。若 \(q\ge2\)，令 \(\ell_*\) 是最后合并层，则最坏局部线性化收敛缺口 \(\xi_2\sim\theta_2^{(\ell_*)}e^{-\ell_*/\epsilon}\)。\(\ell_*\) 也等于让无向阈值图首次连通的阈值，即所有非平凡割的最小跨边长度的最大值。这里说的是**平衡点的局部线性化**，不是任意初始化达到某误差的全局迭代数；有些扰动没有最慢模态。

## 2. 基础选解和正的阈值

软权对熵目标的变化在运输多面体上一致趋零。比较 \(X_\epsilon\) 与 \(X_0\) 得普通费用差趋零，同时 \(X_\epsilon\) 的正则项不大于 \(X_0\) 的正则项。任一极限点必在最优面且熵最优，故 \(X_\epsilon\to X_0\)。\(X_0\) 在整个 \(E_0\) 正：若某一可用格为零，向包含该格的最优计划微移，新增格的 \(t\ln t\) 项以无穷负导数压过已正格的有限导数。严格互补的 \(u,v\) 可由线性规划严格互补定理选择；因为最优原变量的相对内点正坐标恰是 \(E_0\)，所以此对偶的正松弛恰是补集。

在各支撑分量内，由熵一阶条件可写 \(X_{0,ij}=\Lambda_{ij}A_i B_j\) 于 \(E_0\)，其中正因子 \(A_i,B_j\) 各分量可统一归一化。有限温同样 \(X_{\epsilon,ij}=\Lambda_{ij}(\epsilon)e^{-D_{ij}/\epsilon}A_i(\epsilon)B_j(\epsilon)e^{z_\alpha-z_\beta}\)。这里把行、列缩放因子拆成分量整体势 \(z_\alpha\) 与内部因子；在每分量固定一个行因子的归一化。沿支撑二分图的一棵树传播，由 \(X_\epsilon\to X_0\) 得 \(A_i(\epsilon)\to A_i,\ B_j(\epsilon)\to B_j\)。这个步骤没有假设对偶势收敛的速率。

分量间的 min-balance 是经典 max-balance 变号；可用下述自足存在论证。若 \(q\ge2\)，对 \(\tau>0\) 在 \(\sum s_\alpha=0\) 上极小化
\[
  \sum_{\alpha(i)\ne\beta(j)}
      \exp[-(D_{ij}-s_{\alpha(i)}+s_{\beta(j)})/\tau].
\]
强连通（此处每两分量都有两个方向），故严格凸且强制；若势跨度无界，沿最大到最小的有向路径有一弧势差趋 \(+\infty\)。极小点处每割出流等于入流；比较零势目标，任何弧的变换长度均 \(\ge\min_{\textrm{跨块}}D-\tau\ln(\#\textrm{跨块格})\)。沿路径这也给势差一致有界。取 \(\tau\downarrow0\) 的子列，对每个等流割取 \(-\tau\ln\) 得出入最小长度相同。若 \(s,s'\) 不只差常数，取 \(s'-s\) 取全局最大值的真子集，换到 \(s'\) 后该割所有出弧严格变短、入弧严格变长，不可能两个势均平衡。故唯一且 \(r\ge\min_{\textrm{跨块}}D>0\)。\(q=1\) 无需此步。

**阈值图事实。** 在每一阈值下，每条弧皆属于同阈值的有向强连通分量：给 \(u\to v\) 取从 \(v\) 沿不长于该弧的弧可达的集合；若不含 \(u\)，入侧有一条这样的弧，出侧没有，违背 min-balance。故弱连通块等于强连通块。真实合并层中，把旧块缩掉后，每个新的非单点合并块仍强连通。

## 3. 逐层平衡如何给所有边首系数

记 \(\omega_{ij}(\epsilon)=\Lambda_{ij}(\epsilon)A_i(\epsilon)B_j(\epsilon)\to\omega_{ij}>0\)，\(\delta_\alpha(\epsilon)=z_\alpha-s_\alpha/\epsilon\)。把整体常数归一到 \(\sum_\alpha\delta_\alpha=0\)。则
\[
 X_{\epsilon,ij}=\omega_{ij}(\epsilon)e^{-r_{ij}/\epsilon}
                         e^{\delta_{\alpha(i)}(\epsilon)-\delta_{\beta(j)}(\epsilon)} .
\]
分量的总行列质量相同，故 \(X_\epsilon\) 每一宏割的出入流严格相等。排序 \(\delta_\alpha\) 后在相邻两值间以差 \(g\ge0\) 切割，上侧出弧的因子至少 \(e^g\)，入弧至多 \(e^{-g}\)。因为其两侧最小 \(r\) 都是同一值 \(l\)，比较出弧中达到 \(l\) 的单项与入侧总和，得
\[
 e^{2g}\le (\#\text{跨块格})\max\omega_{ij}(\epsilon)/\min\omega_{ij}(\epsilon).
\]
故所有 \(\delta_\alpha\) 有界。取极限子列 \(d_\alpha\)；任何宏割除以 \(e^{-l/\epsilon}\) 再取极限，有仅对最小 \(r=l\) 格的加权精确出入平衡。

完成这组等式的计算不是一次矩阵对称化。开始每个单分量内部势为 0。按 \(\ell\) 递增，设此前各旧块内部势差已经确定，选任意代表势。对于每个新合并块及其旧孩子 \(U,V\)，先累加
\[
 W_{UV}=\sum_{\substack{r_{ij}=\ell\\\alpha(i)\in U,\ \beta(j)\in V}}
               \omega_{ij} e^{d_{\alpha(i)}-d_{\beta(j)}} .
\]
向各孩子加入一个整体常量 \(h_U\)，使矩阵 \(W_{UV}e^{h_U-h_V}\) 各点出入和相同；等价于极小化 \(\sum W_{UV}e^{h_U-h_V}\)，固定 \(h\) 的总和。该层商图强连通，所以严格凸且强制，解存在唯一。任何前述子列极限都必须满足该层对每个旧孩子的平衡等式：该孩子小于 \(\ell\) 无跨弧，且等 \(\ell\) 的跨弧都在同一新块内。有实际合并才需要求这些相对位移；未合并的高层内部弧不改变已确定的内部势差。归纳至全图合并，唯一确定所有 \(d_\alpha-d_\beta\)，故整列收敛。最终 \(k_{ij}=\omega_{ij}e^{d_\alpha-d_\beta}\)；同分量就是 \(\omega_{ij}\)。内部坐标或对偶规范的选取不影响实际 \(r,k\)，因为其是正流量的逐格指数与首系数。软权只改该算法中的 \(X_0,\omega,k\)，不改由 \(C\) 与最优面决定的 \(E_0,r\)；特别适用于 \(C+\epsilon B+o(\epsilon)\) 的温度尺度破同价（\(\Lambda=e^{-B}\)）。

## 4. 谱压缩证明

在固定点对一轮对数列缩放微分，行更新导数 \(-D_a^{-1}X_\epsilon\)，列更新导数 \(-D_b^{-1}X_\epsilon^\mathsf T\)；合成得 \(J_\epsilon\)。同时
\[
 \langle f,(I-J_\epsilon)f\rangle_b
   =\sum_i a_i\,\mathrm{Var}_{X_{\epsilon,ij}/a_i}(f_j)
   =\sum_{j<k}\left(\sum_i X_{\epsilon,ij}X_{\epsilon,ik}/a_i\right)(f_j-f_k)^2 .
\]
由此 \(I-J_\epsilon\) 是常量为零的无向图拉普拉斯；正性又使常量是有限温唯一零模态。零温图的连通块恰为 \(E_0\) 的列分量：任一支撑行所连的各列成团，沿支撑路径有连通；不同分量没有连边。因 \(J_\epsilon\to J_0\)，恰 \(q\) 个缺口趋 0。

固定合并层 \(\ell\)，令 \(t=e^{-\ell/\epsilon}\)。记 \(U\)（此段为子空间）为在每个旧块列上常值的场，使用 \(L^2(b)\) 正交分解。在两个不同旧块 \(A,B\) 之间，若行 \(i\) 的分量属于 \(A\)，该行的 \(A\) 内质量趋 \(a_i\)，而向 \(B\) 每格的质量是 \(O(t)\)，除以 \(t\) 后只保留恰在层 \(\ell\) 的格。行属于 \(B\) 对称。若行不属于两块，则其向两边均 \(O(t)\)，对两块列图电导只贡献 \(O(t^2)\)。因此跨块总电导除以 \(t\) 恰趋第 1 节的 \(w^{(\ell)}_{AB}\)。这同时给缩放算子在 \(U\) 上的压缩趋于质量商图；由于 \(U\) 上的场在所有内部边的差为 0，混合块也在算子范数上有界，只来自总量 \(O(t)\) 的跨块边。

反向，每个旧块内部的列可用显著强于 \(t\) 的边连成：原 \(E_0\) 内的同支撑行共列边权趋正；对每个 \(r_{ij}<\ell\) 的跨分量格，在其行内选一条 \(E_0\) 正格 \((i,k)\)，则 \((j,k)\) 的列电导至少 \(X_{\epsilon,ij}X_{\epsilon,ik}/a_i\)，远大于 \(t\)。有限生成树的离散方差界给缩放二次型在 \(U^\perp\) 上 \(\ge G_\epsilon I\)，\(G_\epsilon\to\infty\)；每块单列时相应没有自由度。设 \(A_\epsilon\) 是 \(U\) 压缩，混合块范数至多 \(M_0\)。对任意 \(u+v\) 分解，用
\(2M_0\|u\|\|v\|\le G_\epsilon^{-1/2}\|u\|^2+M_0^2G_\epsilon^{1/2}\|v\|^2\)，全矩阵下界为块对角
\[
 (A_\epsilon-G_\epsilon^{-1/2}I)\oplus (G_\epsilon-M_0^2G_\epsilon^{1/2})I .
\]
用 \(U\) 里的试验空间给前 \(h\) 个特征值反向上界（若 \(U^\perp=0\) 直接有限维收敛）。由 min–max 得谱式；商图的零空间恰是新块常值，故正值与层合并数一致。取全部层得到所有趋零的非平凡谱隙，无需先假定低温极限特征向量的层结构。

## 5. 有分支的最小算例、尺度分离及一项负对照

每行列质量为 1，软权全 1：
\[
 C_H=\begin{pmatrix}
 0&0&1&H\\0&0&1&H\\1&3&0&H+1\\H+1&H+1&H&0
 \end{pmatrix},\qquad H>3.
\]
最优支撑三块 \(A=(1,2),B=(3),F=(4)\)，\(A\) 中的非唯一零温块经熵选为 \(2\times2\) 各格 \(1/2\)，另两对角格为 1。取 \(A_i=1\)，列因子等于上述每格 \(1/2,1,1\)。原跨块弧长已经 min-balanced。第 1 层 \(A\to B\) 原权和 2、\(B\to A\) 原权和 \(1/2\)；令 \(d_B=0\)，平衡得 \(d_A=-\ln2\)，双向各 1，电导 2。块质量 \(2,1\) 给正系数 3。第 \(H\) 层，从 \(AB\) 到 \(F\) 的恰层弧均来自 \(A\)，内部调完后总权 1；反向恰层弧走 \(F\to B\)，总权也为 1。所以 \(d_F=0\)，电导 2，质量 \(3,1\) 给 \(8/3\)。因此
\[
 \langle C_H,X_\epsilon\rangle\sim 2e^{-1/\epsilon},\qquad
 \xi_3\sim3e^{-1/\epsilon},\qquad
 \xi_2\sim(8/3)e^{-H/\epsilon}.
\]
把跨格原权径直对称化却会给 \(A,B\) 电导 \(5/2\)，以及末层电导 \(3\)，两首系数均错。\(H\) 可任意大，故费用偏差的指数和最慢局部指数不可互推（用原问题的费用差够小也不等于势的所有慢模态已平衡）。

复跑还包含一个 \(4\times5\) 的非均匀边际例，改温度尺度软权后两档指数保持 \(6,1\)，而归一后的谱系数均显著移动；及一个三点有向费用例，原最小弧长 1 但平衡后的第一个也是最后一个入谱层为 2，两模态首系数皆 3。矩形例有列数多于行数，不需方阵扰动理论。

## 6. 文献边界和复跑

已有 [Cominetti–San Martín 的指数罚轨道渐近分析](https://www.ceremade.dauphine.fr/~carlier/Cominetti-SanMartin.pdf)；方阵分配的计划收敛、Puiseux 路线及平方奇异值的指数接近界见 [Sharify–Gaubert–Grigori，尤其 Prop. 3.2](https://arxiv.org/pdf/1104.3830)。有向 min-balance 的反号背景见 [Schneider–Schneider, Characterizations of max-balanced flows](https://www.sciencedirect.com/science/article/pii/0166218X9290179E)。经典局部速率与平衡矩阵的第二奇异值关系见 [Knight](https://strathprints.strath.ac.uk/19685/)；[Wang 的低温 cold Sinkhorn](https://arxiv.org/abs/2607.00665) 是在时间 \(t=\epsilon k\) 下逼近普通最优的非线性动力学，不等同于这里固定点附近最晚指数层。本文不把计划的指数收敛或局部 Jacobian 公式冒充新增。主结论是可直接从成本和边际构造的**矩形、可有非单点最优面、含软权**的完整慢谱层次和首系数；不声称缺少同结论的相关先行结果已经穷尽。

同前缀 check.py 用 Python 标准库 Decimal 做有限温独立的半对偶 Newton 解及自伴 Jacobi 求谱，不以层解作为初值。复跑六个带温度路径的实例：36 个精确有向割、72 个按理论指数缩放的谱值、46 个最终温度逐格首系数；方阵例覆盖 \(H=4,6,9\)，并检查实际费用偏差。数值只为作者复跑，不代替定理证明。
