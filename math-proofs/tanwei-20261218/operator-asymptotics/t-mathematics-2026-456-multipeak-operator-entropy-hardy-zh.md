# 探微 #456：大 p 正积分算子的多峰熵系数、黄金比例和截断 Hardy 平台

**冻结作者稿（2026-12-19）。** 正积分算子实分析，完整证明及标准库复跑，未独立复核/Lean。与 #455 单个端点峰的相对修正不同，本篇有若干最大行竞争，损失可直接出现在主前因子；也处理整段最大的平台。未作优先权声明。

## 1. 一般定理：行极限分布的熵变分

输入为有限测度空间 \((X,ds)\)（总质量正），输出为紧度量空间 \(Y\) 的有限 Borel 测度 \(dy\)（满支撑）。设 \(K(y,s)\ge0\) 可测有界，\(y\mapsto K_y\) 在 \(L^1(ds)\) 连续，\(M=\max_y m(y)>0,\ m(y)=\int K_y ds\)。定义
\[
 (Tf)(y)=\int K_y(s)f(s)\,ds,\quad
 q=\frac p{p-1},\quad A_q(y)=\int K_y^q ds,\quad
 U_p=\int A_q(y)^{p-1}dy,\quad
 d\omega_p=A_q(y)^{p-1}dy/U_p .
\]
始终有 \(\|T\|_{p\to p}^p\le U_p\)。假定行权 \(\omega_p\) 弱收敛到 \(\omega\)（沿子列成立时结论亦沿该子列）。\(\omega\) 支持于最大行集合 \(S=\{m=M\}\)。对 \(y\in S\)，记行概率密度 \(r_y=K_y/M\)；给 \(\nu\in\mathcal P(S)\)，记 \(w_\nu=\int r_y\,d\nu(y)\) 及
\[
 I(\nu)=\int\!\!\int r_y(s)\log\frac{r_y(s)}{w_\nu(s)}\,ds\,d\nu(y).
\]
则
\[
\boxed{\quad
\frac{\|T\|_{p\to p}^p}{U_p}\longrightarrow
\exp\{-\min_\nu [D(\nu\|\omega)+I(\nu)]\}.
\quad}
\tag{1}
\]
KL 不可行时取 \(+\infty\)。极小存在。若 \(u_p\ge0\) 是真实归一最优输入 \(\|u_p\|_p=1\)，则最优输出密度 \(|Tu_p|^p/\|T\|^p\) 的任何弱极限 \(\nu\) 都解 (1)，同步输入 \(p\) 次密度在 \(L^1\) 趋 \(w_\nu\)。极小唯一时无需子列。核条件保证真实最优输入存在：\(L^p\) 单位球映为一致有界、等度连续的输出（有界核与 \(L^1\) 连续给所需 \(L^q\) 连续），紧且输入反身。

**有限峰。** 若输出为 \(\mathbb R^d\) 中紧区域的 Lebesgue 测度，有限最大点 \(y_j\) 均内点，\(\log m\) 在该点的负 Hessian \(H_j>0\)，则
\[
 U_p\sim M^p(2\pi/p)^{d/2}\sum_j A_j,\quad
 A_j=\frac{\exp(\int r_j\log r_j)}{\sqrt{\det H_j}},\quad
 \alpha_j=\frac{A_j}{\sum_i A_i}.
\tag{2}
\]
(1) 是在有限概率向量 \(\nu\) 上的熵变分，行先验为 \(\alpha\)。若最大行彼此支撑不交，等效系数仅 \(\max_j A_j\)，尽管行上界会把它们全加；若各行概率密度相同，等效系数是 \(\sum_j A_j\)。对任一有正最优质量的峰，输出在该峰局部用 \(\sqrt p\) 放大后趋协方差 \(H_j^{-1}\) 的正态。也可把负 Hessian 假设换成正齐次峰 \(\log(M/m(y_j+h))=P_j(h)+o(|h|^{b_j})\)，\(P_j>0\) 于单位球、次数 \(b_j>0\) 连续齐次：只保留 \(b_j\) 最大的峰，公因子为 \(M^p p^{-d/b_{\max}}\)，把 (2) 的高斯局部积分换成 \(\int e^{-P_j}\)。

**直接可验的两个实例。**
1. 同一有界 Volterra 核有两峰、同权、内外长度比 \(1:2\) 时，等效峰数可以恰为黄金比 \(\varphi=(1+\sqrt5)/2\)，不是 1 或 2。第 4 节给显式平滑乘子。
2. 截断 Hardy \(T f(y)=y^{-1}\int_0^y f(s)ds\)，输入 \((0,b)\)，输出 \((a,b)\)，\(0<a<b\)，有整段最大行。令 \(\ell=\ln(b/a)\)，\(\Lambda_p=\|T\|_p^p\)。它的任意有限 \(p>1\) 真值可由一个标量积分求出（第 5 节）。特别 \(\Lambda_p\to Z(\ell)\in(0,e)\)，其中
   \[
   \ell=\int_1^\infty\frac{dx}{x(x/Z-\ln x)}.
   \tag{3}
   \]
   \(\ell\downarrow0\) 时 \(Z=\ell-\ell^2/4+O(\ell^3)\)，\(\ell\to\infty\) 时 \(e-Z\sim2\pi^2 e/\ell^2\)。并且若 \(p\to\infty,\ \ell/\sqrt p\to c\in(0,\infty)\)，则
   \[
   \boxed{\quad p(\Lambda_p/e-1)\longrightarrow \tfrac12-2\pi^2/c^2.\quad}
   \tag{4}
   \]
   (4) 是截止尺度与大 \(p\) 同时变动的陈述，不把两个极限草率交换。

## 2. 从正核对偶得到精确有限 p 熵目标

先只保留 \(Y_0=\{m(y)\ge M/2\}\)。其补集的 \(U_p\) 份额指数趋零：设核上界为 \(B\)，有 \(A_q^{p-1}\le B m^{p-1}\)；而 \(m>3M/4\) 的开子集有正输出测度，且 \(A_q^{p-1}\ge m^p/|X|\)。由于任何单位输入在补集的 \(p\) 输出积分至多补集行界，删去它只给 \(\|T\|^p\) 带来 \(o(U_p)\)。归一化 \(\omega_p\) 到 \(Y_0\)，仍收敛于 \(\omega\)。在 \(Y_0\) 写 \(r_{p,y}=K_y^q/A_q(y)\)，它们一致有界，且在 \(L^1\) 一致趋 \(K_y/m(y)\)。把 \(r_y\) 在本节扩展定义为 \(K_y/m(y)\) 于 \(Y_0\)。

与 #455 单峰对偶同样，根据 \(K_y=A_q(y)^{1/q}r_{p,y}^{1/q}\)，在 \(L^q\) 端写单位输出对偶 \(v=b(d\omega_p/dy)^{1/q}\)，其中 \(\int b^q d\omega_p=1\)、\(b\ge0\)。令 \(m_b=\int b\,d\omega_p\)、\(d\nu=b\,d\omega_p/m_b\)。因为 \(m_b^p=e^{-D_q(\nu\|\omega_p)}\)，得到对保留算子
\[
\frac{\|T_{Y_0}\|^p}{U_{p,Y_0}}
=\sup_{\nu\ll\omega_p} e^{-D_q(\nu\|\omega_p)} J_q(\nu)^{p-1},
\qquad
J_q(\nu)=\int\left(\int r_{p,y}(s)^{1/q}d\nu(y)\right)^qds.
\tag{5}
\]
这是 \(L^p/L^q\) 对偶恒等式，未把两个极值对调。若令 \(w=\int r_{p,y}d\nu\)，
\(I_p(\nu)=\int\int r_{p,y}\ln r_{p,y}\,ds\,d\nu-\int w\ln w\)，则对所有 \(\nu\) 一致有
\[
J_q(\nu)^{p-1}=\exp[-I_p(\nu)+o(1)] .
\tag{6}
\]
验证：记 \(\epsilon=1-1/q=1/p\)，并令 \(a=E_\nu r_{p,Y}^{1-\epsilon}\)。有界密度下，
\(a=w-\epsilon E_\nu(r_{p,Y}\ln r_{p,Y})+O(\epsilon^2)\) 逐点一致，因 \(x^{1-\epsilon}(\ln x)^2\) 在有界非负区间有统一上界。再展开 \(\int a^q =\int a+(q-1)\int a\ln a+O((q-1)^2)\)。用 \(x\ln x\) 模数 \(O(\eta\log(e/\eta))\) 将 \(a\) 替为 \(w\) 产生 \(O((q-1)^2\ln p)\)，从而 \(J_q=1-(q-1)I_p+o(q-1)\) 同样一致，证 (6)。这允许 \(r_y\) 带零集、移动支撑。

## 3. 极限、最优密度和峰内分布

对 \(Y_0\) 的任意弱收敛列 \(\nu_p\to\nu\)，有 \(I_p(\nu_p)\to I(\nu)\)。理由：\(y\mapsto r_y\) 连续进入 \(L^1\)，在紧集上可用有限连续分区统一近似；所以混合密度在 \(L^1\) 收敛。所有密度一致有界，\(\int z\ln z\) 连续；行项也同样。KL 联合弱下半连续（连续有界测试函数的变分式），且 \(D_q\ge D_1\)，故 (5)–(6) 的任何趋优子列的极限成本不小于 \(D(\nu\|\omega)+I(\nu)\)。若 \(\nu\) 不支撑 \(S\)，KL 无限。

反向恢复：有有限 KL 的 \(\nu\) 可把密度相对 \(\omega\) 截在 \([\eta,R]\)、归一化，再用 Lusin/连续近似得到有严格正上下界的连续密度，弱收敛同时 KL 收敛；\(I\) 也连续。对固定这种连续密度 \(b_0\)，取 \(d\nu_p=b_0\,d\omega_p/\int b_0d\omega_p\)，\(D_q(\nu_p\|\omega_p)\to D(\nu\|\omega)\) 而 \(I_p\to I\)。随后令逼近精度趋零，给 (1) 的反向。直接法亦保证最小值（取 \(\nu=\omega\) 给有限上界，紧性加下半连续）。因 \(I\ge0\)，最优值永不超过纯行上界。

**密度结论。** 对全算子最优输入，饱和输出对偶 \(v=(Tu/\|T\|)^{p-1}\)；\(b^q d\omega_p=|Tu|^pdy/\|T\|^p\) 是输出概率。由 (5) 全版本和 \(J_q\le1\)，最优 \(D_q\) 有界，\(m_b=1-O(1/p)\)；在 \(b\in[0,1]\)，\(0\le b-b^q\le(q-1)/e\)。故 \(b^q d\omega_p\) 与倾斜律 \(b\,d\omega_p/m_b\) 总变差趋零。截到 \(Y_0\) 后输出质量损失 \(o(1)\)（逐行上界）；归一限制后的对偶与真实 \(u\) 配对，可达全最优商的 \(1-o(1)\) 倍（按 \(p\) 次商计算，损失为被删输出质量）。所以该截得对偶的每个弱极限解 (1)，未截对偶也有同极限。另一侧的 Holder 取等给输入密度
\[
u_p(s)^p = \big(E_{\nu_p} r_{p,Y}(s)^{1/q}\big)^q/J_q(\nu_p).
                                                              
\]
在 \(Y_0\) 上用有界密度的前述展开；外部行的 \(\nu_p\) 质量趋 0，其混合 \(L^q\) 范数至多其质量。由于 \(J_q(\nu_p)\to1\)，得到输入密度 \(L^1\) 的结论。可用 \(\|a^q-b^q\|_1\le q\|a-b\|_q(\|a\|_q+\|b\|_q)^{q-1}\) 处理被删部分。

有限峰的 (2) 由 \(\log A_q=\log m+(q-1)\int r_y\ln K_y+O((q-1)^2)\) 一致地在峰邻域成立（有界核使 \(K^q(\ln K)^2\) 有界）。在峰点 \(\int r_y\ln K_y=\ln M+\int r_y\ln r_y\)。普通 Laplace 或齐次缩放给 (2) 及其扩展；\(d/b_j\) 较大的峰多一个负幂，消失。若某峰获正最优质量，用截向收缩峰邻域的近最优对偶。在离散峰质量上 KL 做条件分解，\(I_p\) 只依赖峰质量到 \(o(1)\)。最优成本已由离散成本极限达到，故各正质量峰内的条件 KL 余量趋 0，由 Pinsker 条件律等于原行 Laplace 律加 \(o(1)\) 总变差。输出密度与倾斜律的总变差亦趋 0，得局部剖面结论。

## 4. 两个嵌套均匀行的黄金比

在某个输入坐标中，设两个峰行 \(r_1,r_2\) 均匀于 \([0,B_1]\)、\([0,B_2]\)，\(\rho=B_1/B_2\in(0,1)\)，\(A_1,A_2>0\)。若第二行输出质量为 \(x\)，则
\(I=H((1-\rho)x)-xH(\rho)\)，\(H(s)=-s\ln s-(1-s)\ln(1-s)\)：给外区指示即可识别出行 2，而内区两个行的条件标记分布完全相同。加二元 KL，求导，
\[
F'(x)=\ln\frac{A_1}{A_2}+\rho\ln x-\ln(1-x)+(1-\rho)\ln(1-(1-\rho)x)+\rho\ln\rho .
\]
二阶 \(=\rho/x+1/(1-x)-(1-\rho)^2/[1-(1-\rho)x]>0\)，且边界分别趋 \(-\infty,+\infty\)。令 \(z=(1-x)/(\rho x)>0\)，唯一临界点变为
\[
z/(1+z)^{1-\rho}=A_1/A_2,\qquad
A_{\rm eff}=(A_1+A_2)e^{-\min F}
=A_1(1+z)/z=A_2(1+z)^\rho.
\tag{9}
\]
最后的目标值可由 Euler 站点的一列得到：\(\min F=\log[(1-x)/(\alpha_1(1-x+\rho x))]\)。故 \(A_{\rm eff}\) 严格在 \(\max(A_1,A_2)\) 与 \(A_1+A_2\) 之间。

实际 Volterra 例：取 \(y\in[1/2,5/2]\)，\(s\in[0,5/2]\)，
\[
K_y(s)=\frac{m(y)}{y}\mathbf1_{s\le y},\qquad
m(y)=\exp[-4^{1-y}(y-1)^2(y-2)^2].
\]
两个峰在 1 和 2，\(H_1=2,H_2=1/2\)，行密度各均匀，\(A_j=1/(y_j\sqrt{H_j})=1/\sqrt2\)。由 (9) \(z=\varphi\)，
\[
\|T\|_p^p\sim \varphi\sqrt{\pi/p},\qquad x=1/(1+\varphi/2).
\]
两峰在数量上相同，却不是两个独立常数；内外支撑的覆盖率的确进入主项。

## 5. 平台例：有限 p 的截断 Hardy 反而能精确求解

对 \(Tf(y)=y^{-1}\int_0^y f(s)ds\)（输入 \(0<s<b\)、输出 \(a<y<b\)），所有行质量均 1，\(U_p=\ln(b/a)=\ell\) 精确，\(\omega_p\) 在对数坐标均匀。这里直接求真范数，为 (1) 的连续平台提供非离散对照。

令 \(p>1,\ N=p-1,\ H_N=(1+1/N)^{N+1}\)。则 \(\Lambda=\Lambda_p\) 是唯一 \(0<\Lambda<H_N\) 满足
\[
\boxed{\displaystyle
\ell=\int_1^\infty\frac{dQ}{Q[\,Q/\Lambda -N(1-Q^{-1/N})\,]}.}
\tag{10}
\]
证明：取正最优输入 \(f\)，正常变分（令 \(\|f\|_p=1,\ g=Tf\)）给
\[
\Lambda f(s)^{p-1}=\int_{\max(a,s)}^b g(y)^{p-1}\frac{dy}{y}.
\tag{11}
\]
故 \(f\) 在 \((0,a)\) 恒定，在 \([a,b)\) 严格正且在 \(b\) 趋 0；\(g(b)>0\)。\(R=g/f\) 从 \(R(a)=1\) 出发且在末端趋无穷，使用 \(g'=(f-g)/y\) 和 (11)，令 \(Q=R^N\)，得
\(\frac{d\log Q}{d\log y}=Q/\Lambda -N(1-Q^{-1/N})\)。
右侧从正起步；若有零点，自治方程唯一性使解无法穿过，而实际解到无穷，故对 \(Q\ge1\) 处处正。最大 \(\max_{Q\ge1}N(1-Q^{-1/N})/Q=1/H_N\)，在 \(s_N=(1+1/N)^N\) 取到；于是 \(\Lambda<H_N\)。分离变量得到 (10)。其右端关于 \(\Lambda\) 严格增，从 0 到无穷（在 \(H_N\) 附近有内部二重零），故唯一。

由 \(N(1-e^{-(\ln Q)/N})\uparrow\ln Q\)，在任意固定 \(\Lambda<e\) 的区间内可支配通过，(10) 给 \(\Lambda_p\downarrow Z\) 及 (3)；严格 \(\Lambda_p<\ell\) 可由积分比 \(\int\Lambda Q^{-2}\) 严格大读出。小 \(\ell\) 端展开
\(\ell=Z\int_1^\infty Q^{-2}(1-Z\ln Q/Q)^{-1}dQ=Z+Z^2/4+O(Z^3)\)。

大 \(\ell\) 和联动证明：设 \(\delta=1/\Lambda-1/H_N>0\)，\(D_N(Q)=Q/H_N-N(1-Q^{-1/N})\)。它在 \(Q=s_N\) 为二重零、二阶导 \(1/s_N^2\)。\(N\to\infty\) 时在任一有限 \(Q\) 区间带三阶导一致收敛，到 \(D_\infty(Q)=Q/e-\ln Q\)，在 \(e\) 也为相同二重零。固定远尾 \(Q\) 足够大时 \(D_N(Q)\ge Q/(2e^2)\) 一致（以 \(\ln Q\) 夹第二项即可）；在紧区但离 \(s_N\) 固定正距时有统一正下界。因此 \(\ell\to\infty\) 必有 \(\delta\to0\)。在主邻域按 \(Q=s_N+\sqrt\delta\,v\) 放大，由
\[
D_N(s_N+\sqrt\delta\,v)+\delta(s_N+\sqrt\delta\,v)
=\delta\left[s_N+\frac{v^2}{2s_N^2}+o(1)\right]
\]
局部一致、且用统一二次下界支配，得到
\[
\ell \sim \pi\sqrt{2/(s_N\delta)},\qquad
H_N-\Lambda_p\sim \frac{2\pi^2 H_N^2}{s_N\ell^2}.
\tag{12}
\]
这对固定 \(N\) 亦成立；上面的统一估计允许 \(N\to\infty\) 同时 \(\ell\to\infty\)，也允许直接取 \(N=\infty\) 得 \(e-Z\sim2\pi^2e/\ell^2\)。最后 \(H_N=e(1+1/(2p)+O(p^{-2}))\)，代 (12) 即 (4)。这分开单纯经典上界 \(H_N\) 与真实有限对数窗口的缺口。

## 6. 来源与复跑

一般正核的对偶/行范数背景和 Hardy 正形可参见 Gord Sinnamon [Hardy operators in normal form](https://www.math.uwo.ca/faculty/sinnamon/pdf/HardyNormal.pdf)。#455 给单峰局部移动端点的一阶信息损失，未含本篇的多峰、平台或精确有限 Hardy 积分。有限峰正态引入的是普通 Laplace 工具，不把它当作算子范数已经求得。本篇不据有限查找声称独立学界首证。

标准库脚本给 7 个双峰离散求积（含输入区间精确分段及离散凹支持梯度），48 组截断 Hardy 有限 \(p\) 标量逆，5 个大 \(\ell\) 平台端测试和 12 个联动值。双峰末档 \(p=8192\) 的归一化因子约 1.61156，趋于黄金比；第二峰质量约 .55179，趋于 \(1/(1+\varphi/2)\)。离散上界在浮点舍入内可能倒数个末位，不能称连续误差认证。正文的两个精确变分/积分不依赖这些数值。
