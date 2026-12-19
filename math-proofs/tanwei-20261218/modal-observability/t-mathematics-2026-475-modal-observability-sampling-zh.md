# 探微 #475｜近合并热衰减模态的全谱首项与最弱观测最优采样

**作者完整稿，附标准库复跑。** 改做固定时间窗的单探头热模态观测。频率均已知，只观察初始模态系数；不拟合未知衰减率，也不涉及非线性动力学。

## 1. 模型、可检查的成对假设

在 \([0,T]\) 上观测
\[
y_z(t)=\sum_{i=1}^n z_i a_i(\epsilon)e^{-\lambda_i(\epsilon)t},
\qquad z\in\mathbb R^n,\quad n\ge2,\quad 0<T<\infty .
\]
采样时间设计是 Borel 概率测度 \(\nu\)：原子权为重复观测预算的比例，允许连续设计。信息矩阵
\[
G_{\epsilon,\nu}=\int f_\epsilon(t)f_\epsilon(t)^\top\,d\nu(t),\quad
f_{\epsilon,i}(t)=a_i(\epsilon)e^{-\lambda_i(\epsilon)t}.
\]
最小特征值是单位范数初始模态组合能产生的最小平均平方信号；本稿按该平方量报幂次。对于有限维实对称热算子，这正是在本征基中写一个标量探头的初值可观测 Gram；\(a_i\) 是探头与单位本征向量的内积。

假定 \(\lambda_i(\epsilon)\ge0\) 具有有限极限，\(\epsilon\downarrow0\)，而
\[
a_i(\epsilon)=a_i^0\epsilon^{b_i}(1+o(1)),\quad a_i^0\ne0,\quad b_i\ge0;\qquad
\lambda_j(\epsilon)-\lambda_i(\epsilon)=c_{ij}\epsilon^{v_{ij}}(1+o(1))
\ (i<j),\quad c_{ij}\ne0,\ v_{ij}\ge0 .
\]
不要求解析性或统一簇内间距；定义 \(c_{ji}=-c_{ij}, v_{ji}=v_{ij}\)。相同极限的指标组成根簇 \(C_g\)，共同极限 \(\ell_g\)，簇内 \(v_{ij}>0\)，跨簇 \(v_{ij}=0\)。不包含完全相同且不分裂的频率；探头若恰好正交于某模态，那个模态不可观测，不能套用正首项。

## 2. 固定设计：全谱首项与无穷小间距树

先取固定 \(\nu\)，其支撑至少有 \(n\) 个不同时间。对任意指标集 \(I\) 定义
\[
p(I)=2\sum_{i\in I}b_i+2\sum_{\{i,j\}\subset I}v_{ij},\qquad
p_k=\min_{|I|=k}p(I),\quad p_0=0 .
\]
令 \(K_{I,\nu}\) 为如下函数的 Gram 矩阵，其中每个 \(g\) 只取 \(m_g=|I\cap C_g|\) 个：
\[
\psi_{g,r}(t)=\frac{(-t)^r}{r!}e^{-\ell_g t},\qquad 0\le r<m_g .
\]
设
\[
A_I=\det K_{I,\nu}\!
  \prod_{i\in I}(a_i^0)^2
  \prod_{\substack{\{i,j\}\subset I\\v_{ij}>0}} c_{ij}^2,\quad
A_k=\sum_{\substack{|I|=k\\p(I)=p_k}}A_I,\quad A_0=1 .
\]

**定理 A。** 主子式 \(\det G_{\epsilon,\nu}[I]\sim A_I\epsilon^{p(I)}\)。对降序排列的特征值 \(\eta_1\ge\cdots\ge\eta_n\)，
\[
\eta_k\sim r_k\epsilon^{\sigma_k},\qquad \sigma_k=p_k-p_{k-1},
\]
且 \(\sigma_k\) 非降。若 \(\sigma_{p+1}=\cdots=\sigma_{p+s}\) 为一个最大同阶块，\(r_{p+1},\ldots,r_{p+s}>0\) 恰是系数由
\[
e_j(r_{p+1},\ldots,r_{p+s})=A_{p+j}/A_p,\qquad 1\le j\le s
\]
指定的降序根。\(e_j\) 是初等对称函数；块大小一时直接取比值。尤其
\[
\sigma_n=2\max_i\Bigl(b_i+\sum_{j\ne i}v_{ij}\Bigr).                 \tag{1}
\]
不是只看最近一对的距离指数。

**证明。** 在每个 \(I\cap C_g\) 固定节点顺序，由原指数列 \(\{a_i(\epsilon)e^{-\lambda_i(\epsilon)t}\}\) 作逐前缀差商，普通差商前先除探头权 \(a_i(\epsilon)\)。节点差商对 \(t\in[0,T]\) 一致趋于对应的 \(\psi_{g,r}\)：例如由实差商中值公式，值为第 \(r\) 阶导数在节点间某点的值除 \(r!\)，而该导数在紧区间一致连续。列变换逐簇三角，对角乘积的倒数是该簇所有 \(a_i\) 和所有簇内节点差的乘积。因此原 Gram 行列式恰等于差商 Gram 行列式乘这些乘积的平方。
 
极限 Gram 正定：实指数多项式族 \(\{t^r e^{-\ell_g t}:r<m_g\}\) 的非零线性组合至多有 \(\sum m_g-1\) 个不同零点。归纳证明为：选一项非零多项式簇 \(g\)，乘 \(e^{\ell_g t}\)，求 \(m_g\) 阶导数消去该簇；若尚有别簇，则其因子 \((D+\ell_g-\ell_h)^{m_g}\) 在多项式上可逆（次数三角且对角非零），不会消掉该簇。Rolle 定理结合归纳给零点界；若只有一簇直接用多项式。连续函数在 \(\nu\)-几乎处处为零则在支撑为零，故 Gram 严格正定。代入模型中的成对首项得主子式公式，跨簇没有列差商因子。
 
全谱论证不作可能相消的行列式差：\(e_k(G)\) 是所有 \(k\)-主子式之和，所以 \(e_k(G)\sim A_k\epsilon^{p_k}\)。它与前 \(k\) 大特征值的乘积相差至多 \(\binom nk\) 倍。因此 \(\eta_k/\epsilon^{p_k-p_{k-1}}\) 都被统一的正数上下夹住；降序也迫这些幂次非降。沿任意子列再取归一化值收敛子列。对大小 \(p+j\) 的初等对称和，指数最小的项必须取严格较大阶的前 \(p\) 特征值，再从同阶块取 \(j\) 个（“较大”指原特征值数量级较大、即幂次较小）。除以前 \(p\) 项积便得上述根式。同阶块有序正根唯一，所以原全列收敛。最后 \(p_n-p_{n-1}=\max_i[p([n])-p([n]\setminus\{i\})]\)，得到 (1)。

**计算幂次无需枚举子集。** 差的三角关系给 \(v_{ij}\ge\min(v_{ik},v_{kj})\)；阈值等价类形成嵌套树。一内部簇 \(C\) 的高度 \(h_C=\min_{i\ne j\in C}v_{ij}\)，孩子是 \(v_{ij}>h_C\) 的类，根此前高度 \(0\)。于是
\[
\tfrac12 p(I)=\sum_{i\in I} b_i+
 \sum_{C\ \mathrm{内部}}(h_C-h_{\mathrm{parent}})
                         \binom{|I\cap C|}{2}.                    \tag{2}
\]
对簇 \(C\) 的选数 \(k\) 最小成本，以边际增加量列表保存。叶 \(i\) 的列表是 \([b_i]\)。把孩子非降列表按序归并（并列时保持同一孩子的前缀顺序），在第 \(j\) 项加 \((j-1)(h_C-h_{\rm parent})\)，就是本簇非降列表。因为固定总数时取全体最小的 \(k\) 项可满足各孩子前缀、故达到最小孩子总成本，而父层组合惩罚只依 \(k\)。归纳说明列表确实逐项最优，且同一排序的所有前缀同时达到各 \(p_k/2\)。根列表加倍正好给 \(\sigma_1,\ldots,\sigma_n\)。这是一条树归并算法，前因子公式仍可涉及多个同阶最优集，不把该算法的效率混写给前因子。

## 3. 最弱模态的统一采样优化：保留跨簇耦合

令
\[
M_g=\max_{i\in C_g}\bigl(b_i+\sum_{j\in C_g\setminus\{i\}}v_{ij}\bigr),\quad
M=\max_g M_g,\quad
D_g=\sum_{\substack{i\in C_g:\\ b_i+\sum_{j\in C_g\setminus\{i\}}v_{ij}=M_g}}
 \frac{1}{(a_i^0)^2\prod_{j\in C_g\setminus\{i\}}c_{ij}^2}.
\]
单点簇空积为一。取全部 \(n\) 个极限函数 \(\psi_{g,r}\) 组成向量 \(\psi(t)\)。令 \(J\) 为对角矩阵，只对满足 \(M_g=M\) 的簇最高列 \(r=|C_g|-1\) 置 \(D_g\)，其余置零；至少一项正。设
\[
K_\nu=\int\psi\psi^\top\,d\nu,\quad
V(\nu)=\inf_{u^\top Ju=1}u^\top K_\nu u
      =\max\{v:K_\nu\succeq vJ\}.
\]
则
\[
\boxed{\quad
 \sup_{\nu\in\mathcal P[0,T]}\lambda_{\min}(G_{\epsilon,\nu})
 \sim \epsilon^{2M}\max_{\nu\in\mathcal P[0,T]}V(\nu).
 \quad}                                                         \tag{3}
\]
右端最大值正且可达。任何渐近最优的设计列（其归一化性能趋到右端常数）的所有弱极限都是 \(V\)-最优设计。特别注意：式 (3) 的左边允许采样时刻和权重随 \(\epsilon\) 漂移，不仅比较预先固定的设计。多个瓶颈簇时，右端是包含**全部**极限函数的联合半定矩条件，不能分簇各找一个时间设计再当作联合精确值。

**证明。** 全部簇的差商列变换记为 \(W_\epsilon\)，满足 \(K_{\epsilon,\nu}=W_\epsilon^\top G_{\epsilon,\nu} W_\epsilon\)。整个簇最高列在原坐标第 \(i\) 项为
\[
\frac{1}{a_i(\epsilon)\prod_{j\in C_g\setminus\{i\}}
                       (\lambda_i(\epsilon)-\lambda_j(\epsilon))}.
\]
低阶前缀少至少一个严格正的间距指数，故该列乘 \(\epsilon^M\) 后趋零。最高列仅在瓶颈簇保留，平方范数趋 \(D_g\)，各簇支撑不交，所以
\[
R_\epsilon=\epsilon^{2M}W_\epsilon^\top W_\epsilon\longrightarrow J .
\]
若 \(\nu_\epsilon\Rightarrow\nu\)，差商函数一致收敛，故 \(K_{\epsilon,\nu_\epsilon}\to K_\nu\)。在 Rayleigh 商中换坐标：
\[
\epsilon^{-2M}\lambda_{\min}(G_{\epsilon,\nu})
   =\inf_{u\ne0}\frac{u^\top K_{\epsilon,\nu}u}{u^\top R_\epsilon u}.
\]
逐个代入 \(u^\top Ju=1\) 的测试向量给弱极限下的上界 \(V(\nu)\)，即便 \(K_\nu\) 奇异也成立。若固定 \(\nu\) 支撑至少 \(n\)，则 \(K_\nu\succ0\)，对上式取倒数等于 \(\lambda_{\max}(K_{\epsilon,\nu}^{-1/2}R_\epsilon K_{\epsilon,\nu}^{-1/2})\)，给归一化下的准确极限 \(V(\nu)>0\)。\(V\) 是连续线性目标族的下确界，弱上半连续，故在紧设计空间有最大值。若最大设计的极限 Gram 可能奇异，将其以比例 \(\delta>0\) 混入任一支撑至少 \(n\) 的固定设计：混合后 \(V\) 至少原值的 \(1-\delta\) 倍。因此固定设计给出所需下界，再令 \(\delta\downarrow0\)；对逐 \(\epsilon\) 的近优设计取弱极限，用上述逐测试向量上界给反向不等式和极限点结论。这避免了假定极限矩阵对全部设计一致可逆。

**有限支持和常数矩阵。** 若 \(\nu\) 支撑至少 \(n\)，把 \(K_\nu\) 的行列分成非保留列 \(R\) 与保留最高列 \(B\)，\(V(\nu)\) 是下列矩阵的最小特征值：
\[
D_B^{-1/2}\bigl(K_{BB}-K_{BR}K_{RR}^{-1}K_{RB}\bigr)D_B^{-1/2}.
\]
这一步先消掉可调整的非瓶颈和低阶信号。若 \(R=\varnothing\) 则省略 Schur 项。任何 \(V(\nu)>0\) 的设计必有至少 \(n\) 个支持时刻：若 \(m<n\)，非保留族（每簇仍是连续低阶）在这 \(m\) 点的秩为 \(\min(m,|R|)\)，可由前面的零点界及选取保持连续低阶的 \(m\) 列得出；投影出去后余维小于保留列数，故有非零保留系数可被消掉，\(V=0\)。一个最优设计可选有限支撑：\(K_\nu\) 的内容只有矩 \(\int t^r e^{-\sigma t}d\nu(t)\)，\(\sigma=\ell_g+\ell_h\)，\(0\le r\le m_\sigma=\max_{\ell_g+\ell_h=\sigma}(|C_g|+|C_h|-2)\)。用矩曲线凸包的 Carathéodory 定理，支持上限为 \(1+\sum_\sigma(m_\sigma+1)\)，若其中已有常数矩则可再减一。没有声称任意多簇最优设计的显式时刻。

## 4. 单根簇：唯一极限时间设计及精确常数

若所有 \(\lambda_i\) 同趋 \(\ell\)，令 \(m=n-1\)，\(D_1\) 如上。对任意设计，
\[
V(\nu)=\frac{1}{(m!)^2D_1}
   \min_{P\text{ 首一},\,\deg P=m}\int e^{-2\ell t}P(t)^2\,d\nu(t).
\]
设 \(P_*\) 是使 \(S_*=\|e^{-\ell t}P(t)\|_{\infty,[0,T]}\) 最小的首一 \(m\) 次多项式。方程 (3) 的最佳常数是 \(S_*^2/((m!)^2D_1)\)。唯一最优极限设计支撑在 \(e^{-\ell t}P_*(t)\) 的交错等振幅极点 \(0\le t_0<\cdots<t_m\le T\)，且
\[
w_i\ \propto\ \frac{e^{\ell t_i}}{\bigl|\prod_{j\ne i}(t_i-t_j)\bigr|}.
\]
这是经典加权最小最大/最高系数设计在此已知频率模态模型中的精确系数归一化；簇内任意层级和振幅尺度只通过 \(M,D_1\) 进入，不改变最优极限时间。

为自足，略给证明。正连续权下，首一多项式最优解存在（在固定的 \(m\) 个点界住低阶系数）。若带权函数的极值符号少于 \(m\) 次交错，就在相邻的符号区块间取零点构造次数至多 \(m-1\) 的多项式、在所有极点与原函数同号，减其充分小倍数使最大绝对值下降。反之，\(m+1\) 点交错若可严格改善，则两个首一多项式的差被迫有至少 \(m\) 个零，矛盾。两个最优解的平均也最优，并在它的交错点两解必须一起取同一符号极值，所以最优多项式唯一。带权多项式导数除以正权后是次数至多 \(m\) 的非零多项式；若有超过 \(m+1\) 个极点，则至少 \(m\) 个在内部，且必有相邻俩极值同号（否则原 \(m\) 次多项式有过多零点），同号两点间还另有导数零，矛盾。因此极点恰 \(m+1\) 个。 

每个 \(\nu\) 的最小积分都不大于代 \(P_*\) 的 \(S_*^2\) 界；上列权使 \(P_*\) 在加权内积中与所有更低阶多项式正交。确实，\(\sum_i Q(t_i)/\prod_{j\ne i}(t_i-t_j)=0\) 对 \(\deg Q<m\)，这是 Lagrange 插值最高系数恒等式；必要符号与交错符号只差全局正负。故此设计达到 \(S_*^2\)。若其他设计达到，须支撑在极点、且满足同一正交方程，低阶 Vandermonde 左零核一维，归一后权唯一。由 (3) 可知整个渐近最优设计列弱收敛。

在 \(\ell=0\) 情况，\(P_*\) 为把 \(T_m(2t/T-1)\) 首一化，\(S_*=T^m/2^{2m-1}\)（\(m\ge1\)）。时刻是移缩的 Chebyshev–Lobatto 点，端点权 \(1/(2m)\)，内点权 \(1/m\)；直接代入上式亦得（在 \([-1,1]\) 上，节点多项式正比于 \((t^2-1)T_m'(t)\)，其导数端点绝对值为内点两倍）。这对任何可随 \(\epsilon\) 变化的设计给匹配上界不是仅在固定等间隔尝试中最好。

## 5. 三个可复验例

1. **层级比最近间距更坏。** \(T=1,\ a_i=1,\ \lambda=(0,\epsilon,\epsilon+\epsilon^3)\)。固定均匀时间时三特征值首项是 \(3,\ \epsilon^2/18,\ \epsilon^8/1440\)。只估最小间距 \(\epsilon^3\) 的平方，会漏掉额外 \(\epsilon^2\)。最优采样为极限时刻 \(0,1/2,1\) 配权 \(1/4,1/2,1/4\)，最弱首项 \(\epsilon^8/512\)，比均匀设计首项提升 \(45/16\)。同一频谱可在真实三点热图出现：令 \(w=(1,-1,0)/\sqrt2\)，取拉普拉斯 \(L_\epsilon=\epsilon(I-\mathbf1\mathbf1^\top/3)+\epsilon^3 ww^\top\)，小 \(\epsilon>0\) 时非对角严格负、行和零。第一点探头振幅为 \(1/\sqrt3,1/\sqrt6,1/\sqrt2\)，故最弱首项变成均匀 \(1/5760\)、最优 \(1/2048\)，仍乘 \(\epsilon^8\)。第三点探头看不到 \(w\)，此时最小特征值恒零，而不是更小幂次。
2. **两簇必须共享采样。** \(a_i=1,\ \lambda=(0,\epsilon,1,1+\epsilon)\)，\(T=3\log 2\)。两簇都是瓶颈，\(D_1=D_2=2\)，最高列为 \(-t,-te^{-t}\)，须投影掉 \(1,e^{-t}\)。在四时刻 \(t_j=j\log 2\) 均权的极限问题，两个弱特征值常数是下矩阵的两根：
\[
\frac{(\log 2)^2}{2}\begin{pmatrix}
1/10 & -3/80\\ -3/80 & 53/3680
\end{pmatrix}.
\]
矩阵分量由权 \(1/4\) 对序列 \(j,j2^{-j}\) 投影掉 \(1,2^{-j}\) 得到，是有理数；数值约 \(0.0274109223851,\ 0.0000715122425487\)，两者都乘 \(\epsilon^2\)。这是该四时刻设计的精确首项，**不说四等间隔全体最优**。单簇两点设计在四模态模型中秩不足，最弱信息为零。
3. **衰减权决定时刻不必压到右端。** \(n=2,\ T=3,\ \lambda=(1,1+\epsilon), a_i=1\)，令 \(a=e^{-1-a}\) 为唯一正根。首一最优多项式 \(t-a\) 的加权极点为 \(0,1+a\)，后一时刻约 \(1.27846454276<3\)，且最弱的最优系数 \(a^2/2\approx0.0387712507876\)，乘 \(\epsilon^2\)。由一阶导数和等振幅直接验得。

## 6. 先行工作、复跑与边界

- [Batenkov、Diederichs、Goldman、Yomdin，The spectral properties of Vandermonde matrices with clustered nodes](https://arxiv.org/abs/1909.01927) 已研究圆周部分 Fourier 的聚簇全奇异值；[Kunis、Nagel，On the smallest singular value of multivariate Vandermonde matrices with clustered nodes](https://arxiv.org/abs/1907.07119) 在聚簇圆周测量中已有节点距离积控制和一维匹配界。这里不宣“首次得到距离积”，也不把 Fourier 的分离区间结果移作实衰减模型定理。
- [Dette、Melas、Pepelyshev，Local c- and E-optimal Designs for Exponential Regression Models](https://doi.org/10.1007/s10463-006-0031-2) 已给出指数回归合并时向异方差多项式设计收敛。本文不宣该原则或经典 Chebyshev 点新；承重结论为**已知衰减率/只恢复振幅**情形的任意有限层级全谱首项、嵌套最小集树归并，以及多根瓶颈共同设计的精确极限矩条件（含随参数漂移的设计上界）。
- `t-mathematics-2026-475-modal-observability-sampling-check.py` 只用标准库：72 组整数多项式频率给 337 次精确树前缀/穷举最小值比较；用 125 位 Decimal 求原 Gram 特征值，作 138 个谱初等函数/同阶块常数对照。两簇 Schur 矩阵为分数核验。有限温度数值是作者复跑，不是区间证书；连续/优化结论由正文证明。未独立复核、未 Lean。
- 固定有限维、一个标量探头、\(T\) 固定、真实谱参数实且具有所述成对首项。无结论覆盖无限模态/可增长的窗口、未知频率的非线性估计、多探头的任意观测矩阵，或用连续设计直接替代固定整数采样预算。
