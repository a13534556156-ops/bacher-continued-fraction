# 探微 #454：大强度标记 Poisson 的尖谱极限，及删掉产品的对数原子限制

**冻结作者稿（2026-12-19）。** 固定 \(2<p<\infty\)。完整作者证明、标准库复跑；未独立复核、未 Lean。无加密对象。本篇把 #451–453 的两个窗口接起来，但使用新的“幂熵缺陷”紧性证书，不再要求最小原子对数界。

## 1. 三项结论

**标记 Poisson 高强度。** 设 \(\Pi_t\) 为均匀标记于 \([0,1]\) 的强度 \(t\) Poisson 配置，\(D_xF=F(\Pi+\delta_x)-F(\Pi)\)，
\[
\Xi_p(t)=\inf_F\frac{t\,E_t\int |D_xF|^p\,dx}{J_p(F)},\qquad
J_p(F)=\inf_{c\in\mathbb R}E|F-c|^p.
\]
允许一切可测配置函数，不先限为点数函数。令 \(\theta=(p-2)/2\)。则
\[
\boxed{\lim_{t\to\infty}t^\theta\Xi_p(t)=\lambda_p^\gamma,\qquad
\lambda_p^\gamma=\inf_h\frac{E|h'(Z)|^p}{J_p(h(Z))},\quad Z\sim N(0,1).}
\tag{1}
\]
只看点数的限制问题，经同样缩放也趋同一常数；故 #453 的小强度严格标记优势在这里不保留为首项差。不是说两者有限强度相等。

**非公平有限产品的充分条件改进。** 对每行有限独立因子记最小正原子 \(m_i\)、有效权 \(u_i>0\)、条件标准差 \(V_i(f)\)。能量 \(\sum_i u_i^{-\theta} E V_i(f)^p\)，权质量 \(\sum_i u_i\to d>0\)。只要
\[
\boxed{A_n:=\max_i u_i/m_i\longrightarrow0,}
\tag{2}
\]
其谱隙趋 \(d^{-\theta}\lambda_p^\gamma\)。也可保留一个有限成对边宏图，尾换一个高斯、宏边不变，如 #452。**完全删除** #452 中 \(\max_i(u_i/m_i)^\theta\log(e/m_i)=O(1)\) 的附加条件。例如在 \(n_j=2^{j^2}\) 个二值因子上取 \(u_i=1/n_j,\ m_i=j/n_j\)，新条件成立，而旧对数界发散为 \(j\ln2\) 量级。这仅是充分条件的增强，不声称 (2) 对每个阵列都必要；#452 已有仅满足线性 CLT 的反控仍有效。

**近最优分布与方向稳定性。** 纯连续极限中，在统一 \(p\)-中心为 0、\(J_p=1\) 并令归一化能量趋 \(\lambda_p^\gamma\) 的前提下，标记 Poisson 近最优者、以及权和为 1 的上述全分散产品近最优者，其函数值的律在 \(W_p\) 收敛到同一个高斯最优分布：即一维高斯唯一的递增归一极小函数 \(h_p\) 的律，\(h_p\) 为奇函数。并且方向上的**平方斜率**渐均匀：若 \(q=p/2\)，把 Poisson 的 \(U(x)=t|D_xF|^2\) 对均匀标记 \(x\) 平均为 \(\bar U\)，则 \(E\int|U-\bar U|^q\,dx\to0\)；产品中令 \(U_i=V_i(f)^2/u_i\)，用权 \(u_i\) 平均，同样有 \(E\sum_i u_i|U_i-\sum_j u_j U_j|^q\to0\)。只约束律和斜率大小，不宣称函数接近某个固定线性统计量。

## 2. 关键幂熵：可直接传递 \(p\) 矩，不要求对数熵有限

令 \(1<r=1+\alpha\le2\)，\(\Phi(v)=v^r\)（\(v\ge0\)），\(B_\Phi(y,x)=\Phi(y)-\Phi(x)-\Phi'(x)(y-x)\)。\(\mathrm{Ent}_\Phi(G)=E\Phi(G)-\Phi(EG)\) 对 \(G\) 作泛函为凸：正值处的二阶型为
\(E[\Phi''(G)H^2]-\Phi''(EG)(EH)^2\ge0\)，因为 \(1/\Phi''\propto G^{2-r}\) 凹，结合加权 Cauchy–Schwarz。延拓到零，按条件期望的 Jensen，得独立产品上的熵张量化。这里使用已知的 \(\Phi\)-熵机制，但给出推导以固定归一化。

我们需要以下逐点估计。对非负 \(a,b\)，
\[
B_\Phi(b^{p/r},a^{p/r})
\le C_p\big[\alpha\, a^{p-2}|b-a|^2+|b-a|^p\big].
\tag{3}
\]
若 \(|b-a|\ge a/2\)，所有幂按 \(|b-a|\) 同次控制。否则对 \(b\) 展开 \(b^p-r a^{p(r-1)/r}b^{p/r}+(r-1)a^p\)；在 \(b/a\in[1/2,3/2]\)，其二阶导是
\[
p b^{p-2}\big[(p-1)-(p/r-1)(a/b)^{p(r-1)/r}\big],
\]
绝对值 \(O_p(\alpha a^{p-2})\)：两个常系数差 \(O_p(\alpha)\)，指数同样 \(O_p(\alpha)\) 且比值在固定紧区间。该函数及一阶导在 \(b=a\) 均零，得 (3)。

### 2.1 Poisson 的单侧幂熵

在强度 \(t\) 下有
\[
\mathrm{Ent}_\Phi(G)\le tE_t\int B_\Phi(G(\Pi+\delta_x),G(\Pi))\,dx.
\tag{4}
\]
对有界 \(G\ge0\) 可直接由二值格证明，亦是标准 Poisson \(\Phi\)-熵式。均分 \(n\) 格，格占据概率 \(\rho=1-e^{-t/n}\)。条件二值可取 \(a,b\)，由 \(\Phi((1-\rho)a+\rho b)\ge\Phi(a)+\rho\Phi'(a)(b-a)\)，其熵至多 \(\rho B_\Phi(b,a)\)。张量化后，Poisson 加一积分只在空格更新，其同一项系数为 \((t/n)(1-\rho)\)；比值 \(\rho/[(t/n)(1-\rho)]\to1\)。先在有界粗格计数函数上用细格占据近似（#453 的逐配置耦合），再用逐级条件计数平均传递到一般有界 \(G\)。后一平均及加一算子在相应 \(L^r\) 图范数都收敛，各有界项可用支配。无需另假定 \(G\) 远离 0，\(r>1\) 使 \(\Phi'\) 在零连续。

令 \(G=|F|^{p/r}\)，先截断 \(F\)，用 (3)，再去截断（差的绝对值不增，右边由 Holder 可积）。定义缩放能量 \(\mathcal C_t=t^{p/2}E_t\int|D_xF|^p\)。得到
\[
E_t|F|^p-(E_t|F|^{p/r})^r
\le C_p\left[\alpha \|F\|_p^{p-2}\mathcal C_t^{2/p}
+t^{-\theta}\mathcal C_t\right].
\tag{5}
\]
注意右端末项不带一个未知的 \(\log |D F|\)。

### 2.2 有限产品去掉最小原子对数

同一 (3) 在每个条件纤维可选 \(a=|\mathbb E_i f|\)，因为
\(\mathrm{Ent}_{\Phi,i}(G)\le E_i B_\Phi(G,a^{p/r})\)（在均值点下放一根支撑线）。令 \(G=|f|^{p/r}\)。除去 \(|\,|f|-a|\le |f-\mathbb E_i f|\)，所得二次项含 \(a^{p-2}V_i^2\)。它由
\[
C_p\big[(E_i|f|^{p-2})V_i^2+E_i|f-\mathbb E_i f|^p\big]
\]
所控制：若 \(\|f-\mathbb E_i f\|_{p,i}<a/4\)，至少 \(1-2^{-p}\) 的概率有 \(|f|\ge a/2\)；反之 \(a^{p-2}V_i^2\le C_p E_i|f-\mathbb E_i f|^p\)。在含最小原子 \(m_i\) 的纤维，\(|f-\mathbb E_i f|\le V_i/\sqrt{m_i}\)，故 \(E_i|f-\mathbb E_i f|^p\le m_i^{-\theta}V_i^p\)。相加并用 Holder：若 \(\mathcal E=\sum u_i^{-\theta}E V_i^p\)、总权有界，则
\[
E|f|^p-(E|f|^{p/r})^r
\le C_{p,\sup\sum u}\,\alpha\|f\|_p^{p-2}\mathcal E^{2/p}
 +C_p A_n^\theta\mathcal E .
\tag{6}
\]
与 #452 的局部对数熵不同，此式未乘 \(\log(e/m_i)\)。

**怎样得到 \(p\) 矩紧性。** 若 \(\mathcal C_t\)（或 \(\mathcal E\)）及 \(p\) 矩有界，并取律的弱极限，进一步选子列使各 \(p\) 矩趋 \(L\)。对固定 \(\alpha>0\)，低次矩 \(p/r<p\) 能传递到极限。从 (5) 或 (6) 得极限的低次 \(p/r\)-范数的 \(p\) 次方 \(\ge L-C\alpha\)。送 \(\alpha\downarrow0\) 强制 \(\int |v|^p\,d\mu=L\)（反向由下半连续）。所以 \(p\) 矩没有逃走，可传递每个中心 \(c\) 下的矩和 \(J_p\)。亦可从同一不等式给显式尾控：归一 \(\|F\|_p=1\)，取 \(\alpha\asymp1/\log M\)，比较 \(Y^{1/r}\) 与 \(Y=|F|^p\) 在 \(Y<1\)、\(1\le Y\le M^p\)、\(Y>M^p\) 三段，得
\(E[|F|^p\mathbf1_{|F|>M}]\le C_p(1/\log M+t^{-\theta})\)
（权重版本将末项替 \(A_n^\theta\)，能量有固定上界）。因为在 \(Y>M^p\) 处有统一正比损失，在 \(Y<1\) 处补偿不超过 \(C\alpha\)。这只是紧性模数，不当作谱隙收敛速率。

## 3. 移植近似 Bobkov 及变分极限

**Poisson 函数式。** 对 \(\delta\le v\le1-\delta\) 和 \(2<a\le3\)，
\[
I(Ev)\le E\sqrt{I(v)^2+t\int |D_xv|^2dx}
+C_\delta t E\int|D_x v|^a dx.
\tag{7}
\]
使用 #452 的“二次项抵消＋\(a\) 次余差”的有限乘积 Bobkov 式（其中 \(I=\varphi\circ\Phi_N^{-1}\)，\(\Phi_N\) 是正态 CDF，不是前面的熵生成函数）。对均分格占据函数，条件方差和是 \(\rho(1-\rho)\sum_i|\Delta_i v|^2\)，加一平方积分则为 \((t/n)\sum_{i:\,\mathrm{空}}|\Delta_i v|^2\)。两者差至多常数乘 \(|n\rho(1-\rho)-t|+(t/n)K\)，期望趋零。有限式余项每轴为
\([\rho(1-\rho)^a+(1-\rho)\rho^a] E_{-i}|\Delta_i v|^a\le\rho(1-\rho)E_{-i}|\Delta_i v|^a\)，不超过对应 Poisson 空格加一项。以有界粗格计数和条件期望逼近，与 (4) 同理即可传递 (7)。

**高强度下界。** 取归一化近极小列 \(F_t\)，\(\|F_t\|_p^p=J_p=1\)（已减最优中心），能量 \(\mathcal C_t\) 有界。写 \(G_t=(t\int|D_xF_t|^2dx)^{1/2}\)；Jensen 给 \(E G_t^p\le\mathcal C_t\)。\(tE\int|D F_t|^p=t^{-\theta}\mathcal C_t\to0\)，并且二次和有界，故 \(2<a\le\min(3,p)\) 的加权跳跃和也趋零。在 \(\psi(F_t)\) 上用 (7) 时，\(\psi\) 光滑且值域先限制到 \([\delta,1-\delta]\)；余项消失。链式误差以
\(C_\psi |D F_t|\min(|D F_t|,1)\) 控制，按跳跃是否超过 \(h\) 分割，给 \(t\) 乘平方和的期望至多 \(C_\psi[h^2 tE\int |D F_t|^2+h^{2-p}tE\int |D F_t|^p]\)，先 \(t\to\infty\) 再 \(h\downarrow0\) 为 0。

沿子列取 \(F_t\) 的律 \(\mu_t\Rightarrow\mu\)，把 \(G_t\) 用 \(F_t\) 推前，余项控制后得到弱极限 \(\nu=w\mu\)，\(\int w^p\,d\mu\le\liminf E G_t^p\)，如 #451 的 Holder 对偶；再令 \(\delta\downarrow0\)。用平滑阶跃和沿水平集积分，得到共面积测度不等式 \(I(F_\mu(s))ds\le w(s)\mu(ds)\)。设 \(Q\) 为 \(\mu\) 的分位数，它给
\[
[Q(y)-Q(x)]\min_{[x,y]}I\le\int_x^y w(Q(s))ds,\quad 0<x<y<1,
\]
所以 \(H(z)=Q(\Phi_N(z))\) 的律为 \(\mu\)，导数能量 \(\le\liminf E G_t^p\)。第 2 节保证 \(J_p(H)=1\)，得到下界 \(\liminf \mathcal C_t\ge\lambda_p^\gamma\)。这里没有假设 \(F_t\) 一开始就是某个点数的函数。

**高强度上界。** 在任一一维光滑紧支撑试函数 \(h\) 上，取 \(F_t=h((K-t)/\sqrt t)\)，\(K=|\Pi_t|\)。Poisson CLT、导数一致连续及 \(D_xK=1\)，给 \(\mathcal C_t\to E|h'(Z)|^p\)、\(J_p(F_t)\to J_p(h(Z))\)。稠密逼近后得上界，同时上界已由只计数试函数取得。由此证 (1) 及其没有标记时的同首项。

**产品下界更新。** 对满足 (2) 的有限产品，#452 的耦合尾跳跃、近似 Bobkov (4)、链式余差与共同分位下界只使用 \(A_n\to0\)，此前仅 \(p\) 矩紧性用到了对数条件。替以本篇 (6) 即得新结论。保留固定有限成对边宏图时，在每个宏纤维使用 (6) 和共面积下界，各纤维用同一正态分位变量，成对宏边成本仍由单调传输不增。产品上界用标准化单坐标指标和，最大单步由 \(\max_i\sqrt{u_i/m_i}\to0\) 控制，详 #452；没有新增的原子对数要求。

## 4. 近最优分布唯一与斜率稳定性

首先，一维高斯中 \(p\)-中心 0、\(J_p=1\) 的递增极小函数存在：由上面的重排结论取极小列表紧，可从 (1) 的 Poisson 近极小者得到，或直接用高斯对数 Sobolev 及局部 Sobolev 紧性。它的唯一性可这样见到（只需**递增唯一**，不宣所有维数的函数唯一）。令 \(h\) 为一个这样的极小函数，弱 Euler 式是
\[
-(\varphi |h'|^{p-2}h')'=\lambda_p^\gamma\,\varphi |h|^{p-2}h .
\tag{8}
\]
\(p\)-中心唯一且变动连续，所以 \(J_p\) 的一阶导来自当前中心 0（先以旧中心作上界、以变动中心作下界）；普通 \(L^p\) 导数给 (8)。正态谱隙非零，例如一个 \(J_p=1\) 且能量趋零的列，由同一高斯紧性只能收敛到常数，矛盾。

通量 \(q(z)=\varphi(z)h'(z)^{p-1}\ge0\) 局部绝对连续，导数可积（由 (8)），两端极限必须 0，否则 \(\int |h'|^p\varphi\) 发散。\(h\) 在负区、正区都非空（中心条件）；由 (8) 从左端积分至负区、从右端积分至正区，可知每个有限点的通量严格正，中间若有零平台亦应有相同严格正通量，矛盾。所以严格递增，零点唯一记 \(c\)。在半线 \((c,\infty)\) 它是正 Dirichlet 第一极小函数，左边同理：能量商由 (8) 以正部/负部测试得到；对任意支撑在半线内的非负 \(\chi\)，在 (8) 用 \(\chi^p/h^{p-1}\) 作测试，Young 给 \(\lambda_p^\gamma \int\chi^p\,d\gamma\le\int|\chi'|^p\,d\gamma\)。零迹函数可先截断再平滑，故得到真正第一值。

半线第一值关于左边界严格递增：若扩张半线仍同值，把窄半线的非负极小函数零延拓，就会给宽半线一个有开零区间的非负极小函数。其通量由 (8) 非增，一旦在开零区为 0，往右不可能重新升起正值。矛盾。此处半线极小点由高斯对数 Sobolev 的 \(p\)-可积紧性、局部 Sobolev 紧性及零迹闭性取到（同 #451 方法，先作零延拓）。将左半线反射成右半线，两个同值迫使 \(c=0\)。

半线正极小函数在定 \(L^p\) 范数后唯一：给两个正最优 \(h_1,h_2\)，用 \(((h_1^p+h_2^p)/2)^{1/p}\) 插值，范数不变，能量由 Holder 不增。若能量取等，则逐处的 Holder 等号迫使 \(h'_1/h_1=h'_2/h_2\)（有符号斜率），故二者成比例。正性可由通量从右端往回积分得到。两半反射后的形状相同，\(p\)-中心约束强迫幅度相同，于是全线归一化递增极小函数唯一且奇。

现在任一纯散近最优序列，从紧性抽出的律极限都能在第 3 节重排成上面的递增极小函数，故极限律唯一，且 \(p\) 矩保持使收敛为 \(W_p\)。同时第 3 节增强地给 \(\liminf E G^p\ge\lambda_p^\gamma\)，而近最优分子与 Hölder/Jensen 给 \(\limsup E G^p\le\lambda_p^\gamma\)。斜率稳定性正是此 Jensen 差趋零：记 \(U\ge0\) 如主定理、\(\bar U\) 为条件期望，\(\|U\|_{L^{p/2}}^{p/2}\) 为能量而 \(\|\bar U\|_{L^{p/2}}^{p/2}=E G^p\)。条件期望收缩及均匀凸性（指数 \(p/2>1\)，模数与底空间无关），从这两个 \(L^{p/2}\) 范数同极限和 \(\|(U+\bar U)/2\|\ge\|\bar U\|\) 得 \(\|U-\bar U\|\to0\)。

## 5. 来源与作者复跑

\(\Phi\)-熵张量化及 Poisson 单侧式背景见 Chafaï [Entropies, convexity, and functional inequalities](https://arxiv.org/abs/math/0211103)、Wu [A new modified logarithmic Sobolev inequality for Poisson point processes](https://link.springer.com/content/pdf/10.1007/PL00008749.pdf)（对数型）；Bobkov [原公平立方体函数式](https://www-users.cse.umn.edu/~bobkov/papers/1997_AOP.pdf) 与 Gross [对数 Sobolev](https://doi.org/10.2307/2373688) 为承重标准工具。新增不是再证这些不等式，而是以贴近 1 的幂熵差控制近极小列的 \(p\) 矩，让无对数原子窗口和标记 Poisson 高强度领先尖常数可证。不宣学界首证。

标准库脚本通过 240 个幂 Bregman 检查、96 个 Poisson \(\Phi\)-熵有限计数对照、25 个占据梯度缩放检查（这些为高精度数值），以及 12 个高强度标记 Poisson \(p=4\) 精确有理矩试算（用公平正负标记的 Skellam 累积量）；试函数商趋于 #451 的 \(56335/200517\)，不是把该试算当作 \(\lambda_4^\gamma\) 真值。正文下界已覆盖任意配置函数。
