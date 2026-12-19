# 探微 #450：强猜与弱猜群的近均匀二标签相变

**冻结稿（2026-12-19）。** 完整作者证明、可复跑脚本；未独立复核、未 Lean。讨论的是任意设计的独立猜测和给定输出先验，非已给定信息实验。人可以协作设计规则，但个别猜测在无条件下相互独立。

## 1. 问题与结果

一名强猜者答对记 1，至多 \(n\) 名弱猜者答对各记至多 \(b\)。猜测相互独立，真值 \(Y\) 的二标签先验为 \((\alpha,\beta)\)，\(0<\beta\le1/2,\ \alpha=1-\beta,\ \gamma=\alpha-\beta=1-2\beta\)。比较基准是强猜全对、所有弱猜都报最常见标签；等权弱猜时基准 \(1+nb\alpha\)。记等弱权问题的最大超额为 \(V_{n,b}(\gamma)\)。是否能有严格正超额，对不等弱权只给上界 \(b\) 的问题，与 \(n\) 个等弱权 \(b\) 完全等价：删去任何负基准增量的弱猜（换为常量），把其余权重提高到 \(b\)。反向自然。这一等价只用于是否正增益，不把不等权的最优数值说成相同。

**A. 数量不限的门槛。** 记 \(b_*(\gamma)\) 是是否存在任何有限弱猜群可超过基准的临界个体权。对 \(\gamma\downarrow0\)，
\[
\boxed{b_*(\gamma)=\kappa_*\gamma+O(\gamma^2),\qquad
\kappa_*=\frac1{2x_*\varphi(x_*)}=2.469666443\ldots,\quad
\varphi(x_*)=2x_*\overline\Phi(x_*),\ \ x_*=0.612003181\ldots.}
\tag{1}
\]
斜率以下的“不可能”是精确零超额，不是只证明极限为零。任意有限多标签先验的最大两质量差若为 \(\gamma>0\)，每个弱猜权 \(\le\gamma\) 即可保证基准恰好最优，不论弱猜多少、总权多少（此多标签结论不宣称尖锐）。先验恰二标签均匀时，则有任意权的精确不同结论：恰在弱猜总权 \(>1/2\) 才有改进。

**B. 最少人数的临界尺度。** 设 \(b=\kappa\gamma\) 且 \(\kappa>\kappa_*\) 固定。最少可带来严格正超额的弱猜人数 \(N_{\min}(\gamma;\kappa)\) 有
\[
\boxed{\gamma^2 N_{\min}(\gamma;\kappa)\ \longrightarrow\ \tau_*(\kappa)\in(0,\infty).}
\tag{2}
\]
可用一维式计算 \(\tau_*\)。令 \(g(\sigma)=\mathbb E(-1-\sigma G)_+\)（\(G\) 为标准正态，\(g(0)=0\)），\(D=\sigma^2/(4\kappa^2)\)，\(U=4\kappa g(\sigma)/\sigma^2\)，\(z=\min(2,U)\)，则
\[
\tau_*(\kappa)=\inf_{\sigma>0:\,U>1}\frac{D z^2}{z-1}.
\tag{3}
\]
特别近门槛常数还满足
\[
(\kappa-\kappa_*)\tau_*(\kappa)\longrightarrow
\sigma_*^2/(4\kappa_*),\qquad \sigma_*=1/x_*.
\tag{4}
\]
这不是说临界线 \(\kappa=\kappa_*\) 本身一定能改进；在临界线，任何固定倍数的 \(\gamma^{-2}\) 人数都不够。对固定 \(\gamma>0\) 的任意 \(b,n\)，另有第 2 节的精确有限公式和 Poisson 公式，不宣称给一般不同权的多标签全解。

## 2. 精确归约：单个计数、强猜偏置、Poisson 极限

把少数标签写为 1。强猜 \(R\sim{\rm Bern}(r)\)，弱猜中报 1 的数为 \(K\)，其均值 \(\mu\)；\(R\) 独立于整个弱猜向量。对任意可积 \(W\)，记
\[
U_\beta(W)=\sup_{0\le f\le1,\ E f=\beta} E(Wf)
=\inf_\theta[\beta\theta+E(W-\theta)_+].
\tag{5}
\]
取 \(W\) 最大的 \(\beta\) 质量（分位点可分配部分）证明等号。给定猜测，输出 0 的期望分为 \(1-r+b(n-\mu)\)；改报 1 的差逐格为 \(2bK+2R-bn-1\)。减基准并用 (5)，得到固定猜测边际的最佳超额
\[
-r-\beta-b\gamma\mu+U_\beta(2b(K-\mu)+2R).
\tag{6}
\]
如需分配分位点，条件概率可由额外独立均匀变量实现，不影响猜测独立。

固定 \(\mu\)、\(r\)，弱猜偏置可同时取 \(\mu/n\)；这样 (6) 不减。理由是：在每个 \(\theta\) 下，(5) 的被积函数关于 \(K\) 凸；对两个独立 Bernoulli 参数 \(p,q\) 固定其和，条件于其余计数 \(k\)，期待值中含 \(pq\) 的项恰为 \(pq[g(k+2)-2g(k+1)+g(k)]\ge0\)，故以平均替代能提高每个分位价目标。反复均化，最后取下确界即得。又令强猜错误率为 \(e\)，任一策略的超额也可写为
\[
-e-b\gamma\mu+2b\,{\rm Cov}(K,Y).
\tag{7}
\]
由 \(\mathrm{Var}(K)\le\mu\)，正增益必有 \(0<\mu<4\alpha\beta/\gamma^2\)（\(\gamma>0\)）。于是 \(V_{n,b}(\gamma)\) 等于 (6) 对 \(r\in[0,1]\)、\(\mu\in[0,\min(n,4\alpha\beta/\gamma^2)]\) 的最大，其中 \(K\sim{\rm Bin}(n,\mu/n)\)。给定 \(\mu\) 后，\(r\) 只需查有限个节点：按 \(2bk+2x\) 排序，每一前缀质量关于 \(r\) 是仿射；达到 \(\beta\) 的交点与 \(r=0,1\) 已覆盖分段线性目标的最大点。

数量不限时，记 \(G_\gamma(b)=\sup_n V_{n,b}(\gamma)\)，它等于 (6) 在同一 \(r\)、\(0\le\mu\le C:=4\alpha\beta/\gamma^2\) 上的最大，但换 \(K\sim{\rm Pois}(\mu)\)。并且对 \(n\ge C\)，
\[
0\le G_\gamma(b)-V_{n,b}(\gamma)\le 2b C^2/n.
\tag{8}
\]
具体耦合：令 \(q=\mu/n\le1\)，先取 \(P_i\sim{\rm Pois}(q)\)，以 \(\mathbf1_{P_i\ge1}\) 为基，再在 \(P_i=0\) 时补到参数 \(q\) 的 Bernoulli。两者的期望绝对差为 \(2(q-1+e^{-q})\le q^2\)。独立耦合后计数差期望至多 \(\mu^2/n\)，而 (5) 对此是 1-Lipschitz。添一个恒猜常见标签者不改超额，所以 \(V_{n,b}\) 非减；由一致估计得 (8)。这是精确的极限与误差，不是把任意不均偏置直接当作 Poisson。由有限 \(n\) 目标连续，正增益集合为开且关于 \(b\) 单调向上（任一严格正方案的弱猜总边际增量必须正）；临界处本身没有严格正增益。

## 3. 真正零增益的证书：从多类界到排除极稀薄计数

**任意有限标签的界。** 设最大先验质量 \(\alpha=\pi_1\)，与次高差 \(\gamma>0\)。令弱猜向量决定各标签得分向量 \(W=\sum_i b_i e_{Z_i}\)，\(\bar W=EW\)，\(\rho=\sum_i b_i\Pr(Z_i\ne1)\)。先验基准损失为 \(\pi\cdot\bar W-\alpha\sum_i b_i\le-\gamma\rho\)。给定弱猜，令 \(q\) 是真值的条件分布，\(r\) 是（独立的）首猜边际，则强猜误差 \(e\ge E\mathrm{TV}(q,r)\)。因 \(E q=\pi\)，弱猜额外协方差为 \(E[(W-\bar W)\cdot(q-r)]\)。逐点评估内积，整个超额至多
\[
-\gamma\rho+E[(\operatorname{osc}(W-\bar W)-1)_+].
\]
使用 \((z-1)_+\le z^2/4\) 和 \(\operatorname{osc}(w)\le\sqrt2\|w\|_2\)，后一项 \(\le\tfrac12\sum_i b_i^2(1-\|s_i\|_2^2)\le b\rho\)，其中 \(s_i\) 是各弱猜边际，独立使交叉方差消失。故 \(b\le\gamma\) 时基准最优。

**近均匀二值时的关键定位。** 由强猜独立于 \(K\)，条件错误率至少 \(|\Pr(Y=1\mid K)-r|\)。从 (7) 得超额
\[
\Delta\le -b\gamma\mu+E[(2b|K-\mu|-1)_+]
\le -b\gamma\mu+16 b^4(\mu+3\mu^2).
\tag{9}
\]
第二步用 \((z-1)_+\le z^4\)，以及独立 Bernoulli 和的第四中心矩至多 \(\mu+3\mu^2\)（按平方配对展开，逐项四次矩至多方差），Poisson 情形等号。若 \(b=\kappa\gamma,\ 0<\kappa\le A\) 且 \(\gamma\) 足够小，严格正增益因此迫使
\[
\ell:=\gamma^2\mu>\frac1{96 A^3}.
\tag{10}
\]
事实上正增益要求 \(1<16\kappa^3(\gamma^2+3\ell)\)。与上界 \(\ell\le4\alpha\beta=1-\gamma^2\) 合用，这排除 \(\ell\to0\) 的漏网态；只有高斯数值极限无法排除此漏洞。

**恰均匀的边界作对照。** 若 \(\alpha=\beta=1/2\)，强猜误差 \(e\) 意味 \(|\Pr(X=1)-1/2|\le e\)，独立使每个弱猜正确率 \(\le1/2+2e\)。所以弱猜总权 \(T\le1/2\) 无改进。若 \(T>1/2\)，取每个弱猜独立报 1 的概率 \(q>0\) 小，只有全部弱猜报 1 才覆盖强猜，否则保持。强猜报 0 的概率取 \(1/[2(1-q^n)]\)，校准至半半真值；每个弱猜的正确增益是 \(2(1-q)e\)，故总增益为 \(e[2T(1-q)-1]>0\)。这与任意正 \(\gamma\) 的个体权证书并不冲突。

## 4. 统一高斯剖面

设 \(b=\kappa\gamma\)，\(0<\kappa\le A\)，记 \(\tau=n\gamma^2\)，在人数不限的 Poisson 公式里取 \(\tau=\infty\)。标准正态 \(G\) 令 \(\sigma=2\kappa\sqrt{\ell(1-\ell/\tau)}\)，其中无限时因子为 1。在固定 \(\ell,r\) 下，式 (6) 可一致地以 \(2b(K-\mu)\rightsquigarrow\sigma G\)、\(\beta\rightsquigarrow1/2\) 代替，误差 \(O_A(\gamma)\)；基准惩罚 \(b\gamma\mu=\kappa\ell\) 保持原样。详细：

- 一维 \(L^1\)-Berry–Esseen 误差界用于等 Bernoulli：把中心化未缩放和换同方差正态，其 \(W_1\) 至多 \(E|B-p|^3/[p(1-p)]\le1\)。退化方差时两者同为 0。Poisson 拆为 \(\lceil\mu\rceil\) 个参数不超过 1 的独立同分布 Poisson，单个三次绝对中心矩至多其参数的 15 倍，同理给一致 \(W_1\le15\)。再乘 \(2b\)，用 (5) 的期望误差界。
- 对 \(V=\sigma G+2R\)，二阶矩统一 \(\le4 A^2+4\)。\(\beta\in[1/4,1/2]\) 内，相关分位价可限制在 \(|\theta|\le2\sqrt{EV^2}\)；例如超过此界的尾质量不足 \(1/4\)，由二阶矩不等式。用 (5) 比较最优价，改 \(\beta\) 的影响为 \(O_A(\gamma)\)，\(-\beta\) 同理。

在恰半标定的正态模型，\(-r-1/2+U_{1/2}(\sigma G+2R_r)\) 关于 \(r\) 凹（容量对偶是仿射族下确界），且关于 \(r=1/2\) 对称（\(r\) 换 \(1-r\) 后，分布等于 \(2-V\)；\(U_{1/2}(2-V)=1+U_{1/2}(V)-EV\)）。故 \(r=1/2\) 达最大。中心化 \(V\) 是 \(\sigma G\) 加一个公平正负 1，其上半质量的期望由对称性为 \(\tfrac12(1+\mathbb E|1+\sigma G|)\)，代回即得 \(g(\sigma)=(\mathbb E|1+\sigma G|-1)/2\)。所以有对所有 \(n\) 一致的剖面
\[
V_{n,\kappa\gamma}(\gamma)
=\max_{0\le\ell\le \min(\tau,1-\gamma^2)}
   \left[g\!\left(2\kappa\sqrt{\ell(1-\ell/\tau)}\right)-\kappa\ell\right]
 +O_A(\gamma).
\tag{11}
\]
数量不限的 \(G_\gamma(\kappa\gamma)\) 同式取 \(\tau=\infty\)。误差是值误差；证明阈下恰无正收益仍须 (9)–(10)。

## 5. 个体权门槛与人数门槛

无限人数剖面的非零点写 \(\sigma=2\kappa\sqrt\ell\)，其值 \(g(\sigma)-\sigma^2/(4\kappa)\)。因此临界
\[
\kappa_*=\inf_{\sigma>0}\frac{\sigma^2}{4g(\sigma)}
=\frac1{4\sup_{x>0} x(\varphi(x)-x\overline\Phi(x))}.
\]
若 \(\ell\ge1\) 不会有正点，因 \(g(\sigma)\le\sigma/\sqrt{2\pi}\)；上界可见任何非负的非零点有 \(\ell\le2/\pi<1\)，所以原域 \(\ell\le1-\gamma^2\) 不截掉临界点。联系式 \(g(\sigma)=\sigma\varphi(1/\sigma)-\overline\Phi(1/\sigma)\) 由正态积分。对 \(x\) 求导，分母的最大点解 \(\varphi(x)=2x\overline\Phi(x)\)。根唯一，因为
\[
\frac{x\overline\Phi(x)}{\varphi(x)}=\int_0^\infty e^{-y-y^2/(2x^2)}\,dy
\]
从 0 严增到 1。代回即 (1) 的常数。

**误差上提到尖锐门槛。** 若 \(\kappa\le\kappa_*-C_0\gamma\) 且 \(\kappa\) 在 \(\kappa_*\) 的固定近邻，假设有正增益，则 (10) 使 \(\sigma=2\kappa\sqrt{\ell}\) 离零有统一距离。无论强猜当前偏置，极限上界比 0 至少差
\(\frac{\sigma^2}4(1/\kappa-1/\kappa_*)\ge c C_0\gamma\)；\(C_0\) 大于 (11) 误差系数的适当倍数就矛盾。若 \(\kappa=\kappa_*+C_0\gamma\)，固定 \(\sigma=\sigma_*\)、\(r=1/2\) 可得相反的严格正余量，且活动 \(\ell<1-\gamma^2\)，由 Poisson 极限 (8) 可落实到有限 \(n\)。单调性也覆盖远离该近邻的较小 \(\kappa\)。这证成 (1) 的 \(O(\gamma^2)\) 门槛误差，而不只是 \(G_\gamma\) 的 \(O(\gamma)\) 数值趋近。

**最少人数。** 对固定 \(\kappa>\kappa_*\)，定义 \(\tau_*\) 为 (11) 的极限剖面首次可严格正增益的 \(\tau\) 下确界。对任一已可行非零 \(\ell\)，增加有限 \(\tau\) 会提高 \(\sigma\) 和 \(g(\sigma)\)；若正态剖面在 \(\tau<\tau_*\) 有非零点给零，就能稍增 \(\tau\) 得正，矛盾。小 \(\tau\) 时 \(g(\sigma)\le E[(\sigma|G|-1)_+]\le3\sigma^4\le48\kappa^4\ell^2\)，所以 \(\tau_*>0\)；由无限剖面的严格正点和连续性知 \(\tau_*<\infty\)。当 \(n\gamma^2\to\tau<\tau_*\)，(10)–(11) 使任何潜在正点的极限 \(\ell\) 落在远离 0、函数严格负的紧区中，矛盾；当 \(n\gamma^2\to\tau>\tau_*\)，固定一个严格正点用 (11) 即得正。再用人数单调性，证 (2)。同理 \(\kappa=\kappa_*\) 时每个有限 \(\tau\) 的非零点都严格负（相对无限模型少了方差），所以任何固定倍数的 \(\gamma^{-2}\) 人数不够。

要显式消去 \(\ell\)，给定 \(\sigma>0\)，令 \(D=\sigma^2/(4\kappa^2)\)，可取此方差须 \(\tau=\ell^2/(\ell-D)\)；正增益另须 \(D<\ell<g(\sigma)/\kappa\)。后一要求保证 \(\ell<1\)：因为 \(\sigma\le 2\kappa\sqrt\ell\) 且 \(g\le\sigma/\sqrt{2\pi}\)。令 \(\ell=D z\)，则关于 \(z>1\) 需最小化 \(D z^2/(z-1)\)，无约束最小在 \(z=2\)，加入 \(z<U\) 给 (3)（端点按下确界）。当 \(\kappa\downarrow\kappa_*\)，所有可获利 \(\sigma\) 均趋 \(\sigma_*\)，因 \(\sigma^2/(4g(\sigma))\) 两端趋无穷、极小唯一，且 \(z-1\le\kappa/\kappa_*-1\)。用该不等式作下界、在 \(\sigma_*\) 代入作上界，即得 (4)。

## 6. 最小有理控制、来源及复跑

令 \(\beta=49/100\)，两名弱猜各权 \(2/5\)，各独立报 1 的概率 \(1/5\)；强猜以 \(15/32\) 报 1。输出强猜，唯独两名弱猜都报 1 时改报 1。直接有真值 \(Y\sim{\rm Bern}(49/100)\)，强猜错误 \(17/800\)，每名弱猜比常量猜正确多 \(3/100\)，所以严格增益为 \(11/4000\)。只有一名同权弱猜时，#448 给临界 \(51/100>2/5\) 而绝不可能有正增益。此例分开“每个人独立地不能改进”和“联合不能改进”。

先行工具：Hoeffding [On the Distribution of the Number of Successes in Independent Trials](https://repository.lib.ncsu.edu/bitstream/1840.4/2268/1/ISMS_1955_128.pdf) 的 Bernoulli 均化凸序，本稿给了所需逐对自足证明；Goldstein [Bounds on the Constant in the Mean Central Limit Theorem](https://arxiv.org/abs/0906.5145) 给本文使用的一维等分布 \(L^1\) 正态误差。探微 #443 不含权 1 强猜与弱猜群的归一化；#448 只含一个弱猜，#449 的极限变量是类别数。此记录不宣学界首证。

标准库脚本核：280 份有理凸序与精确分位运输（含 94 个强猜偏置节点案例、304 个零增益检查），180 份多标签直接概率复算，45 份 Poisson/二项误差对照，12 个普通数值正态人数格点，以及上述严格有理例。另以 Machin 公式与有理交错级数夹定唯一正态根，导出 \(\kappa_*\) 在 \((2.46966644272737,\ 2.46966644323217)\) 的有理外取舍区间；人数格点不充当一般定理证明。
