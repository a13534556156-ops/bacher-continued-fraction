# 探微 #479｜逐坐标 Wasserstein 重心下界的定量稳定性：共同秩修复及符号边精确例

**作者完整稿，附纯标准库有理复跑，未独立复核。** 换做二次 Wasserstein 重心。已有结论是共享 copula 时逐坐标分解精确；这里量化“逐坐标下界近乎取到”能否反推出原始输入接近共享同一依赖结构。允许离散、连续及混合边缘，正向修复不要求密度、最小原子间距、二阶光滑性或有界支撑。

## 1. 量的定义与结果

给定 \(m\) 个 \(\mu_s\in\mathcal P_2(\mathbb R^d)\)，权 \(\alpha_s>0\)、\(\sum_s\alpha_s=1\)。写 \(\mu_{s,i}\) 为第 \(i\) 个标量边缘，\(q_{s,i}\) 为其分位函数，\(\bar q_i=\sum_s\alpha_s q_{s,i}\)。设
\[
B=\inf_\nu\sum_s\alpha_s W_2^2(\mu_s,\nu),\qquad
B_0=\sum_i\inf_\lambda\sum_s\alpha_s W_2^2(\mu_{s,i},\lambda),\qquad
\Delta=B-B_0\ge0 .
\]
“共享 copula”在有原子时也指**存在同一**随机向量 \(U=(U_i)\)（每个 \(U_i\) 均匀于 \((0,1)\)），使输送后的每个 \(\tilde\mu_s\) 是 \((q_{s,i}(U_i))_i\) 的分布；copula 无需唯一。定义仅修复依赖、保持一切标量边缘的代价
\[
\mathcal D=\inf_{\tilde\mu_s\ {\rm 共享上述}\ U}\ 
                    \sum_s\alpha_s^2 W_2^2(\mu_s,\tilde\mu_s).
\]
令 \(V=\sum_s\alpha_s\int\|x-\int x\,d\mu_s\|^2\,d\mu_s(x)\)，
\(\alpha_{\min}=\min_s\alpha_s\)。

**主定理。**
\[
\boxed{\quad \mathcal D\le2\Delta,\qquad
\Delta\le2\sqrt{V/\alpha_{\min}}\sqrt{\mathcal D}. \quad}           \tag{1}
\]
第一式可通过任一最优多边缘方案的逐坐标**随机秩修复**构造，并有比常数二更精确的估计；若初始方案仅近优，则用其实际值减 \(B_0\) 就得到可验的修复保证。若某些对齐斜率有正下界，第 4 节把第二式加强成线性 \(\mathcal D\) 界。两侧在一般情形的**幂次**不能改善（不声称数值常数 \(2\) 最尖）。特别地 \(\Delta=0\) 当且仅当原输入可共享同一 copula；逐对共享在有原子时不够。

## 2. 把重心差化为一维和的二阶差

对联合耦合 \(\Gamma=\mathcal L(X_1,\ldots,X_m)\)，\(X_s\sim\mu_s\)，令 \(S=\sum_s\alpha_s X_s\)。由
\[
\sum_s\alpha_s\|X_s-z\|^2=\sum_s\alpha_s\|X_s-S\|^2+\|z-S\|^2
\]
及沿候选重心拼接双边最优耦合，有标准多边缘表示
\[
B=\min_{\Gamma}\left(\sum_s\alpha_s\mathbb E\|X_s\|^2-\mathbb E\|S\|^2\right).
\]
最小值可达，因为边缘固定的联合耦合紧，原非负平方偏差目标下半连续。若从任一最优重心出发拼接，其公共变量 \(z\) 与 \(S\) 必几乎处处相等（否则会产生严格的 \(\mathbb E\|z-S\|^2\)）。一维用分位耦合及逐分位平方最小化得到 \(\bar q_i\) 为第 \(i\) 个一维重心的分位函数。

对给定耦合，令 \(U_i\) 为 \(S_i\) 的随机化秩：给定 \(S_i=t\)，在其左右分布函数值之间均匀取秩，零长区间则取其共同值；可用各坐标独立辅随机数。于是 \(U_i\) 均匀，\(S_i=q_{S_i}(U_i)\) 几乎处处。令
\[
S_i^*=\bar q_i(U_i),\quad Y_{s,i}=q_{s,i}(U_i),\quad
D_i=\mathbb E (S_i^*)^2-\mathbb E S_i^2,\quad
W_i^2=\mathbb E|S_i-S_i^*|^2.
\]
如此 \(S_i^*=\sum_s\alpha_sY_{s,i}\)，而任意 \(\Gamma\) 的多边缘值减 \(B_0\) 正好是 \(\sum_i D_i\)。且 \(W_i^2\) 正是一维最优耦合的平方距离。

**\(W_i^2\le D_i\) 的短证，不需假设有原子或密度。** 略去下标。对任意随机权 \(0\le H\le1,\ \mathbb EH=u\)，有 \(\mathbb E[X_s H]\ge\int_0^u q_s(v)\,dv\)，因为把权填在最低的 \(u\) 质量（在边界原子处可分割）最小；将阈值处相同的 \(X_sH\) 和最优权相减可直接用符号验证。因此取 \(H\) 为在 \(S\) 最低 \(u\) 分位的权，得
\(\int_0^u q_{S}(v)\,dv \ge\int_0^u\bar q(v)\,dv\)。两者全积分相等。故 \(\int_u^1(\bar q-q_S)\ge0\)；对任意非降阶梯函数乘此差积分均非负（写成常数和非负的尾指示和）。用非降阶梯函数在 \(L^2\) 逼近 \(q_S\)，得 \(\int q_S(\bar q-q_S)\ge0\)。展开平方便有
\(W^2=\int(\bar q-q_S)^2=D-2\int q_S(\bar q-q_S)\le D\)。

## 3. 共同秩的定量修复

固定一坐标。由于分位函数非降，当 \(u<v\) 时
\[
0\le q_s(v)-q_s(u)\le\frac{1}{\alpha_s}(\bar q(v)-\bar q(u)).
\]
所以在 \(\bar q\) 的值域上定义 \(T_s(\bar q(u))=q_s(u)\) 无歧义，并单调且 \(1/\alpha_s\)-Lipschitz。取值域闭包，补区间线性插补，有限域外可常延，仍保持该上界。于是 \(Y_s=T_s(S^*)\)。令 \(F_s' = T_s\) 为凸原函数，则对任意 \(x,h\)，
\(F_s(x+h)\le F_s(x)+T_s(x)h+h^2/(2\alpha_s)\)；对共轭 \(F_s^*\) 的上确界选择 \(h=\alpha_s(y-T_s(x))\)，得到
\[
F_s^*(y)+F_s(x)-xy\ \ge\ \frac{\alpha_s}{2}|y-T_s(x)|^2.           \tag{2}
\]
令 \(x=S^*, y=X_s\) 求期望。因为 \(X_s,Y_s\) 同分布，且 \(F_s^*(Y_s)=S^*Y_s-F_s(S^*)\)，故
\[
\tfrac{\alpha_s}{2}\,\mathbb E|X_s-Y_s|^2
     \le \mathbb E[S^*(Y_s-X_s)] .
\]
这些期望有限：\(F_s\) 由 Lipschitz 梯度至多二次增长，\(S^*,Y_s\) 有二阶矩，且右图上的共轭值由上述恒等式可积；对 \(X_s\) 用同分布。乘 \(\alpha_s\) 求和，利用 \(\sum\alpha_s X_s=S\) 及 \(\sum\alpha_sY_s=S^*\)，得到
\[
\sum_s\alpha_s^2\mathbb E|X_s-Y_s|^2 \ \le\ 2\mathbb E[S^*(S^*-S)]
                                         \ = D+W^2 .              \tag{3}
\]
若已知 \(T_s\) 更小的正 Lipschitz 常数 \(L_s\)，同证可把对应权 \(\alpha_s^2\) 改为 \(\alpha_s/L_s\)；常值映射对应零误差项。

回到 \(d\) 维，逐轴应用 (3)。由构造，所有 \(\tilde\mu_s=\mathcal L(Y_s)\) 共享同一 \(U\) 且边缘精确保留。所选联合耦合提供的实际平方修复代价至少为对应的 \(W_2^2\)（输运可再优化）。因此对**任意**原耦合，
\[
\sum_s\alpha_s^2 W_2^2(\mu_s,\tilde\mu_s)
   \le \sum_i(D_i+W_i^2)\le 2\sum_i D_i .
\]
对最优耦合给 (1) 第一式。这是共同秩的显式输出，不只是存在性。另一个直接结果：任一真实最优重心 \(\mathcal L(S)\) 可投影到拥有所有逐坐标重心边缘的 \(\mathcal L(S^*)\)，且 \(W_2^2(\mathcal L(S),\mathcal L(S^*))=\sum_i W_i^2\le\Delta\)。精确等号是因为任何多维耦合成本至少是逐轴最优之和，而此随机秩耦合逐轴达到；投影后的 \(S^*\) 也与修复输入共用 \(U\)。

若 \(\Delta=0\)，修复代价为零，原输入自己共享同一秩向量。反向则把原输入用共同秩耦合，所有 \(D_i=0\)。对于有限原子，可以将该共同秩可行性写成**精确有限 LP**：在每一坐标把所有输入分位函数的跳点合并为公共区间格，各格坐标质量等于区间长度；未知的联合格质量须非负，且对每个输入，将其分位映射对应的格子质量求和恰等于给定原子质量。格质量可行即可在每个格内另作均匀化，得真正各坐标均匀的 \(U\)。这不是只验每一对是否有一个 copula。

## 4. 反向界及有下斜率时的线性强化

给任意共享 copula 的候选修复 \(\tilde\mu_s\)。以共同秩生 \(Y_s\)，再沿各 \(Y_s\) 通过最优 \(W_2(\tilde\mu_s,\mu_s)\) 耦合拼接出 \(X_s\)。记 \(T=\sum_s\alpha_sY_s\)、\(S=\sum_s\alpha_sX_s\)。\(T\) 的标量边缘就是逐坐标重心；所构 \(S\) 是可行但不必最优，故 \(\Delta\le\mathbb E\|T\|^2-\mathbb E\|S\|^2\)。二者均值相等，可同时居中。Jensen 给各自的均方至多 \(V\)，以及 \(\mathbb E\|T-S\|^2\le\sum_s\alpha_s W_2^2(\mu_s,\tilde\mu_s)\)。乘积差 Cauchy–Schwarz 给
\[
\Delta\le2\sqrt V \sqrt{\sum_s\alpha_s W_2^2(\mu_s,\tilde\mu_s)}
        \le 2\sqrt{V/\alpha_{\min}}\sqrt{\sum_s\alpha_s^2 W_2^2(\mu_s,\tilde\mu_s)} .
\]
取下确界即 (1) 第二式。若希望最小值可达，也可把共同秩家族视为所有固定一维共单调列分布的多列耦合的输出；紧性和固定二阶矩给乘积 \(W_2\) 紧性，但以下上界只需下确界。

**线性加强。** 若对所有非平凡坐标及 \(s\)，有斜率下界 \(\kappa_{s,i}>0\) 满足
\[
q_{s,i}(v)-q_{s,i}(u)\ge \kappa_{s,i}[\bar q_i(v)-\bar q_i(u)]\quad(u<v),
\]
则
\[
\Delta\le \Bigl(\max_{s,i}\frac{1}{\alpha_s\kappa_{s,i}}\Bigr)\mathcal D.       \tag{4}
\]
\(\bar q_i\) 常值时所有输入在该坐标均常值，贡献零，可忽略。证明沿上述拼接。\(T_{s,i}\) 沿其值域斜率至少 \(\kappa_{s,i}\)，以线性补间、有限域外用正斜率延长，可保持该下界。原函数 \(F_{s,i}\) 因而强凸。用强凸二次下界估计共轭上确界，把 (2) 反向为
\(F^*(y)+F(x)-xy\le |y-T(x)|^2/(2\kappa_{s,i})\)。代 \(x=T_i,y=X_{s,i}\)，\(T_{s,i}(T_i)=Y_{s,i}\) 与 \(X_{s,i}\) 同分布，得
\(\mathbb E[T_i(Y_{s,i}-X_{s,i})]\le \mathbb E|X_{s,i}-Y_{s,i}|^2/(2\kappa_{s,i})\)。利用
\[
\mathbb E\|T\|^2-\mathbb E\|S\|^2
=2\mathbb E\langle T,T-S\rangle-\mathbb E\|T-S\|^2
\]
并按 \(s,i\) 展开第一项，即得 (4)。

## 5. 双点边实例：逐对相容不够、两侧幂次都不能改善

给简单图，顶点 \(s\) 是输入测度，每条边 \(e=st\) 分配独立的坐标。给每条边的每一端一个正幅 \(a_{s,e}\) 与符号 \(\tau_{s,e}\in\{-1,1\}\)。输入 \(\mu_s\) 是整个向量 \(v_s,-v_s\) 上的各半质量，\((v_s)_e=\tau_{s,e}a_{s,e}\) 仅在关联边非零。给顶点符号向量 \(x\)，称边失配若 \(x_s x_t\ne\tau_{s,e}\tau_{t,e}\)。直接得到两个**不同加权**的精确值：
\[
\Delta=\min_{x\in\{\pm1\}^m}\sum_{e=st\ {\rm 失配}}
                 4\alpha_s\alpha_t a_{s,e}a_{t,e},\qquad
\mathcal D=\min_{x\in\{\pm1\}^m}\sum_{e=st\ {\rm 失配}}
                 4\min(\alpha_s^2 a_{s,e}^2,\alpha_t^2a_{t,e}^2).          \tag{5}
\]
证第一式：任意耦合都是顶点符号的联合分布；给定一次符号配置，边坐标的两点项在方向一致时达一维基线，方向相反时严格多 \(4\alpha_s\alpha_t a_{s,e}a_{t,e}\)，与该坐标其余零点项无关。取最优配置及全体翻号后的配置各半，原各边缘仍正确，故达下界。证第二式：一组共同 copula 相当于为每条边给一个共同的均匀符号 \(Y_e\)（大于一半秩取正；反向也可在半区均匀化）。将原始顶点符号与修复联合，给定顶点符号后，若边失配，至少改一端，最便宜改动的平方成本就是第二权。反过来固定最优配置，为每条边选最便宜的匹配符号，再全体翻号对称化，即给可行共同 copula 与各原到新分布的实际联合，达到下界。

任意一对顶点至多共享一条边坐标，因此**每一对单独都有共同 copula**：若共享一边只要将两顶点符号对齐该边，其余独占坐标分别由本顶点符号确定。三角形上要求边符号乘积为负时（例如两个要同号、一个要异号），无法整体验证一致，且可只错任一指定边。所有幅为 1、权 \(1/3\) 得 \(B_0=2/3,\ B=10/9,\ \mathcal D=4/9\)。让一条弱边的幅仅一端改为 \(t\in(0,1)\)，其余仍为 1，则
\(\Delta=(4/9)t,\ \mathcal D=(4/9)t^2\)，故一般情形 (1) 的反向平方根幂不能改善即使支撑有界、权固定。若该弱边的两个幅都改为 \(t\)，则 \(\Delta=\mathcal D=(4/9)t^2\)，正向线性幂也不能改为更高幂。例子的方差上界始终固定。若所有标量边缘无原子，则其表示 copula 唯一，逐对共享当然可传递；这里的反例不否定这一情形。

## 6. 先行工作、复跑与边界

- [Agueh 与 Carlier，Barycenters in the Wasserstein Space](https://doi.org/10.1137/100805741) 是重心及多边缘表示先行；[Alfonsi 与 Jourdain，A remark on the optimal transport between two probability measures sharing the same copula](https://arxiv.org/abs/1307.4249) 及 [Stochastic gradient descent for barycenters in Wasserstein space](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/stochastic-gradient-descent-for-barycenters-in-wasserstein-space/01D0E71342D6AA114FAD820FE4AD9E81) 给共享 copula 最优输运或精确逐轴重心的已知部分。本文不把该充分性主张为新。
- [Li 与 Nochetto，Quantitative Stability and Error Estimates for Optimal Transport Plans](https://arxiv.org/abs/2004.05299) 告知 Lipschitz 最优映射与近优输运的共轭稳定机制。这里承重是取**实际耦合的重心秩**，用每个坐标重心到输入的自动 \(1/\alpha_s\) 斜率上界，在不动标量边缘的前提下同时构造共同 copula，得到 (3) 的精确两项控制及相反幂次边界；不是新造 Fenchel 估计。
- `t-mathematics-2026-479-copula-barycenter-repair-check.py` 使用纯标准库，分数检查 215 个有重复秩等情况的坐标修复、108 个反向下斜率条件实例，以及符号边公式、三角形和两类参数标度。参数家族的精确值来自 (5)，不以枚举少数参数作极限证明。未独立复核或 Lean。
- 仅限 \(\mathbb R^d\) 的可分欧氏平方成本、有限个固定输入，包含具有二阶矩的非离散分布；不自动推广到 \(p\ne2\) 或非坐标可加成本。不声称在未给多边缘近似耦合时能仅凭一次独立边缘排序计算真重心，也不宣一般算法复杂度结论。
