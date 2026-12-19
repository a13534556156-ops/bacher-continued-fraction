# 探微 #455：一维高斯 p-谱隙的大 p 尖前因子与移动端点熵修正

**冻结作者稿（2026-12-19）。** 标准正态概率下的一维变分常数，研究 \(p\to\infty\)；不同于 #451–454 的固定 \(p\) 维数/强度极限，不交换这些极限。完整证明及标准库复跑，未独立复核、未 Lean。无加密对象。

## 1. 精确渐近与最优分布剖面

记
\[
\lambda_p^\gamma=\inf_{J_p(h)>0}
 \frac{\int|h'|^p\,d\gamma}{J_p(h)},\qquad
J_p(h)=\inf_c\int|h-c|^p\,d\gamma
\]
为归一于标准正态的非接地第一 \(p\)-谱隙。定义
\[
D(y)=e^{-y^2/2}\int_0^y e^{s^2/2}\,ds,\qquad y_*=1.306929727719\ldots,\qquad
y_*D(y_*)=1 .
\]
\(y_*\) 是 \(D\) 的唯一最大点。记标准正态尾 \(\overline\Phi(z)=\Pr(Z\ge z)\)，密度 \(\varphi\)，以及
\[
\mathcal H=\int_{\mathbb R}-\overline\Phi(z)\log\overline\Phi(z)\,dz
=\int_{\mathbb R}\frac{\varphi(z)^2}{\overline\Phi(z)}\,dz
=0.903197285569\ldots .
\]
则
\[
\boxed{\displaystyle
\lambda_p^\gamma=
\frac{\sqrt{ep/(2\pi)}}{y_*}
\left(\frac{y_*}{\sqrt p}\right)^p
\left(1+\frac{y_*\mathcal H}{\sqrt p}+o(p^{-1/2})\right).
}
\tag{1}
\]
相对第一修正系数 \(y_*\mathcal H=1.180415382505\ldots\)。根级只看 \(\sqrt p(\lambda_p^\gamma)^{1/p}\to y_*\) 会漏掉前因子及修正；本稿不宣再下一阶。

剖面也可定位。对任一归一的正最优 Volterra 输入 \(u_p\)（第 2 节定义，\(\int u_p^p=1\)），有
\[
u_p(s)^p\longrightarrow \frac{e^{s^2/2}}{\int_0^{y_*}e^{v^2/2}dv}\,
\mathbf1_{0<s<y_*}\quad\text{于 }L^1(ds),
\qquad
u_p(y_*+z/\sqrt p)^p\longrightarrow y_*\overline\Phi(z)
\tag{2}
\]
对每个固定实 \(z\)（取由最优方程给出的密度版本）。同一最优输出的 \(p\) 能量密度 \(|T u_p(y)|^p/\|T\|_p^p\) 在 \((y-y_*)\sqrt p\) 坐标下趋标准正态。输入突变的层形不是硬截断，而是标准正态尾。

## 2. 还原为不随 p 变的半线积分算子

依 #454 第 4 节，\(p>2\) 的递增高斯极小函数存在且奇。反之，任何半线 \(h(0)=0\) 的奇延拓都以 0 为 \(p\)-中心，商与半线相同。因此 \(\lambda_p^\gamma\) 正好是半线零迹能量商。令 \(x=\sqrt p\,y,\ g(y)=h(x)\)、\(u(y)=e^{-y^2/2}g'(y)\)，得到固定 Volterra 算子
\[
(Tu)(y)=\int_0^y K_y(s)u(s)\,ds,\qquad K_y(s)=e^{(s^2-y^2)/2}\mathbf1_{0<s<y},
\qquad
\lambda_p^\gamma=p^{-p/2}\|T\|_{L^p\to L^p}^{-p}.
\tag{3}
\]
因为可从每个 \(u\in L^p\) 积分还原有零迹的 \(g\)，而下文行范数上界保证 \(Tu\in L^p\)，所以不是把原可行集嵌入一个松弛。核非负，可择最优输入非负，已有高斯极小者保证这个最优取到。

令 \(q=p/(p-1)\)、\(N=p-1\)，以及
\[
A_q(y)=\int_0^y K_y(s)^qds=e^{-q y^2/2}B_q(y),\quad
B_q(y)=\int_0^y e^{q s^2/2}ds,\quad
U_p=\int_0^\infty A_q(y)^Ndy.
\tag{4}
\]
逐行 Hölder 得 \(\|T\|^p\le U_p\)。\(D=A_1\) 满足 \(D'=1-yD\)，且 \(D(0)=0,\ D(y)\le 2/y\)（用 \(s^2-y^2\le-y(y-s)\)）。每个临界点 \(D''=-D<0\)，所以唯一。记 \(M=D(y_*)=1/y_*\)，在该点 \((\log D)''=-1\)。另有
\[
\left.\partial_q\log A_q(y_*)\right|_{q=1}
=\frac12\left[\frac{\int_0^{y_*}s^2 e^{s^2/2}ds}{B_1(y_*)}-y_*^2\right]=-\frac12.
\]
最后一式用积分分部 \(\int s^2 e^{s²/2}ds=y_*e^{y_*^2/2}-B_1(y_*)\) 和 \(e^{y_*^2/2}/B_1(y_*)=y_*\)。

从而行上界有精确前因子
\[
U_p=M^{p-1}\sqrt{\frac{2\pi}{ep}}\,(1+O(p^{-1})).
\tag{5}
\]
说明误差阶：在 \(y_*\) 固定邻域，\(N\log A_q=N\log D+\partial_q\log A_q|_1+O(N^{-1})\)（带固定阶导数的一致估计）。取 \(z=\sqrt N(y-y_*)\)，指数主项为 \(-z^2/2-1/2\)，其 \(N^{-1/2}\) 修正仅是奇函数（三级项和振幅一次项）；在对称核心区积分为零，其余由高斯可积的多项式余项给 \(O(N^{-1})\)。可取核心 \(|z|\le N^{1/10}\)，其余在邻域内用曲率指数界；远处用唯一峰与 \(A_q\le A_1\le2/y\) 约束，远尾直接积分。换 \(N\) 为 \(p\) 只改相对 \(O(p^{-1})\)。同一论证给 \(A_q^N/U_p\) 的 \((y-y_*)\sqrt p\) 分布趋标准正态，及邻域内一致亚高斯包络。

仅用 (5) 作等号**会错过** (1) 的相对 \(p^{-1/2}\) 项：相邻行的积分上端不同，不能由一个输入同时饱和各行。

## 3. 行混合的精确对偶分析

为算这个损失，先把输出限制在
\(W_p=\{|y-y_*|\le C_0\sqrt{(\log p)/p}\}\)。
\(C_0\) 固定选足够大，使行上界的窗口外量为 \(o(p^{-1/2}U_p)\)，可由第 2 节亚高斯包络取到。记该窗口的行上界积分为 \(U_W\)，概率行权
\[
d\omega(y)= A_q(y)^N\mathbf1_{W_p}(y)\,dy/U_W,\qquad
r_y(s)=K_y(s)^q/A_q(y).
\]
\(r_y\) 是每行的最优输入 \(p\) 次密度。令正对偶输出 \(v(y)=b(y)(d\omega/dy)^{1/q}\)，其中 \(\int b^q\,d\omega=1\)，\(m=\int b\,d\omega\) 且 \(d\nu=(b/m)d\omega\)。由 \(K_y=A_q(y)^{1/q}r_y^{1/q}\) 和 \(1+p/q=p\)，
\[
\frac{\|T_{W_p}\|^p}{U_W}
=\sup_{\nu\ll\omega}\exp[-D_q(\nu\|\omega)]\,
   \left[\int\big(E_\nu r_Y(s)^{1/q}\big)^qds\right]^{p-1},
\tag{6}
\]
\(D_q=(q-1)^{-1}\log\int(d\nu/d\omega)^q\,d\omega\)。这是直接的 \(L^p\)–\(L^q\) 算子对偶，因为 \(m^p=\exp[-D_q]\)，没有交换未经证明的凸凹极值。

关键坐标 \(x=B_q(s)/B_q(y_*)\) 把 \(r_y\) 化为 \([0,L_y]\) 上的均匀密度，\(L_y=B_q(y)/B_q(y_*)\)。其 Jacobian 只依赖 \(s\)，故 (6) 中的 \(q\) 范数也等价用新密度计算。记
\[
w_\nu(x)=E_\nu[L^{-1}\mathbf1_{x<L}],\quad
J_q(\nu)=\int_0^\infty [E_\nu L^{-1/q}\mathbf1_{x<L}]^qdx,\quad
\mathcal I(\nu)=-E_\nu\log L-\int w_\nu\log w_\nu .
\]
\(\mathcal I(\nu)\) 为均匀行对混合密度的平均相对熵（非负）。窗口中 \(L=1+O(\Delta_p)\)，\(\Delta_p=\sqrt{\log p/p}\)。**对每个窗口分布 \(\nu\) 一致**，有
\[
J_q(\nu)=1-(q-1)\mathcal I(\nu)+O((q-1)^2),\qquad
J_q(\nu)^{p-1}=\exp[-\mathcal I(\nu)+O(p^{-1})].
\tag{7}
\]
确证：写 \(\epsilon=1-1/q=1/p\)，内期望为
\(w_\nu+\epsilon E_\nu[L^{-1}\log L\,\mathbf1_{x<L}]+O(\epsilon^2 w_\nu)\)，相对于 \(w_\nu\) 的余项一致（零处两边为零）。展开 \(q\) 次方后积分，新增 \((q-1)\int w_\nu\log w_\nu\)，一次振幅项积分为 \(\epsilon E_\nu\log L\)。能用一致误差是因为支撑长度有界、\(0\le w_\nu\le2\)，且 \(w|\log w|^2\) 在该区间有界；\(\epsilon=q-1+O((q-1)^2)\)。

下一节证 \(\mathcal I(\omega)=O(p^{-1/2})\)。先取 \(\nu=\omega\) 得 (6) 右端至少 \(1-O(p^{-1/2})\)。又 \(J_q(\nu)\le1\) 由 \(L^q\) Minkowski；任何接近最大到 \(o(p^{-1/2})\) 的 \(\nu\) 必有 \(D_q=O(p^{-1/2})\)。由 \(D_1\le D_q\) 及 Pinsker，\(\mathrm{TV}(\nu,\omega)=O(p^{-1/4})\)。

这个倾斜程度不改变 \(\mathcal I\) 的首项，原因是：
- \(E\log L\) 在两律间的差 \(\le C\Delta_p\,\mathrm{TV}\)。
- \(x\le1-C\Delta_p\) 时混合密度是常量 \(E L^{-1}\)，接近 1，差 \(\le C\Delta_p\,\mathrm{TV}\)，对 \(w\log w\) 同样。
- 边界区长 \(O(\Delta_p)\)，密度差 \(\le C\,\mathrm{TV}\)，函数 \(w\log w\) 在 \([0,2]\) 上的模数至多 \(C h\log(e/h)\)。外界两者俱零。
 
因此 \(|\mathcal I(\nu)-\mathcal I(\omega)|\le C\Delta_p\,\mathrm{TV}\log(e/\mathrm{TV})=o(p^{-1/2})\)。将 (7) 放回 (6)，并用 \(D_q\ge0\)，两向夹定
\[
\|T_{W_p}\|^p/U_W=\exp[-\mathcal I(\omega)+o(p^{-1/2})].
\tag{8}
\]
这一步用的是对偶概率倾斜的熵成本，不是假设一个固定的最大行试函数可饱和所有邻行。窗口外，\(\|T_{W_p}\|^p\le\|T\|^p\le\|T_{W_p}\|^p+(U_p-U_W)\)，逐输入逐行 Hölder 即得，所以 (8) 给全算子同样相对修正。

## 4. 精确算出移动端点的熵

令 \(\varepsilon=p^{-1/2}\)，\(\kappa_p=B'_q(y_*)/B_q(y_*)\to y_*\)，\(Z_p=(Y-y_*)/\varepsilon\)。在窗口行权 \(\omega\) 下 \(Z_p\Rightarrow N(0,1)\)，并有一致亚高斯尾；故 \(EZ_p\to0\) 及二阶矩有界。由 Taylor
\[
E\log L=o(\varepsilon),\qquad M_0:=E L^{-1}=1+o(\varepsilon).
\]
令 \(d\beta=L^{-1}d\omega/M_0\)，\(S(x)=\beta\{L>x\}\)，则 \(w_\omega(x)=M_0 S(x)\)（端点单点可略）。利用 \(\int w_\omega=1\)：
\[
-\int w_\omega\log w_\omega
=-\log M_0-M_0\int S(x)\log S(x)dx .
\]
以 \(x=1+\varepsilon\kappa_p z\) 缩放。由于 \(L=1+\varepsilon\kappa_p Z_p+O(\varepsilon^2 Z_p^2)\)，且倾斜 \(L^{-1}/M_0\to1\) 一致，右侧的 \(S\) 趋 \(\overline\Phi(z)\)。变换在窗口中导数上下同阶，故两侧尾包络亚高斯；在 \(z<0\) 侧用 \(-S\log S\le1-S\)，\(z>0\) 侧可用 \(C\sqrt S\)，得支配积分。于是
\[
\mathcal I(\omega)=\frac{y_*\mathcal H}{\sqrt p}+o(p^{-1/2}).
\tag{9}
\]
\(\mathcal H\) 的第二种表达由两次分部：若 \(s(z)=\overline\Phi(z)\)，则 \((-s\ln s)'=\varphi(1+\ln s)\)，先乘 \(z\) 积分分部，后用 \(z\varphi=-\varphi'\) 与 \(s'=-\varphi\)。两端边界由正态尾趋零。将 (9)、(8)、(5) 代入 (3)，完成 (1) 的带符号修正。

## 5. 最优者的输出分布与端点剖面

对全算子实际最优输入 \(u_p\)，取饱和 Holder 的输出对偶
\(v=(Tu_p/\|T\|)^{p-1}\)。用第 3 节同一分解，但取全行权 \(d\omega=A_q^N dy/U_p\)。由于 \(J_q\le1\) 及已证全算子归一化商 \(1-O(p^{-1/2})\)，其 \(\nu\) 仍满足 \(D_q=O(p^{-1/2})\)、\(\mathrm{TV}(\nu,\omega)=o(1)\)，且 \(J_q\to1\)。输出 \(p\) 次密度本身是 \(b^q\,d\omega\)。由于 \(b^q-b\) 的负部 \(\le(q-1)/e\)，有 \(\int|b^q-b|d\omega\le1-m+2(q-1)/e=o(1)\)，故输出密度同样继承行法的高斯集中。

输入端由另一侧 Holder 取等，变换到 \(x=B_q(s)/B_q(y_*)\) 后，其密度恰为
\[
\frac{[E_\nu L^{-1/q}\mathbf1_{x<L}]^q}{J_q(\nu)} .
\]
在 \(x=1+\kappa_p z/\sqrt p+o(p^{-1/2})\) 的移动端点，截断项内 \(L^{-1/q}\le x^{-1/q}\) 有界，由 \(\nu\) 与行权的总变差趋零和行的高斯极限，可将该期望换到极限 \(\overline\Phi(z)\)。再乘 Jacobian \(B_q'(s)/B_q(y_*)\to y_*\)，得到 (2) 第二式。对固定 \(s<y_*\)（且 \(s>0\)），变换坐标 \(x>0\) 固定在 1 左侧，同样期望趋 1；\(s>y_*\) 时趋 0。由于这些都是积分为 1 的密度，几乎处处收敛推广为 \(L^1(ds)\) 收敛。输入硬截断虽可做到首阶，但真实极小者具有半宽 \(p^{-1/2}\) 的正态尾层。

## 6. 对照、来源与复跑

#454 第 4 节提供所用的高斯奇递增极小者/半线归约。与 #445 固定有限图的 \(1/p\) 谱修正不同，这里连续权峰有 Laplace 宽度 \(p^{-1/2}\)，而移动积分上端在该宽度产生同阶信息损失。经典 Volterra 算子范数背景见 [Integral operators and Volterra operators](https://air.unimi.it/retrieve/81f9e815-eb4c-4b82-8e37-41b6f34e4b6c/paper-Volterra.pdf)（不同核及参数，不能引用为本常数）；不作学界优先权声明。

标准库脚本用正项级数有理尾给 \(y_*\) 的严格区间 \((1.3069297277,1.3069297279)\)，用两种积分表达复算 \(\mathcal H\)（普通数值），并在 \(p=96,192,\ldots,12288\) 的 8 个尺度以输出离散求积和输入精确行端点分段复算行上界、混合熵、离散最优商和末档 5 个尾层点；离散最优用凹泛函支持梯度给求积内数值夹，不将浮点求积间距冒充连续证明。\(p=12288\) 观测 \(\sqrt p\) 归一的信息系数约 1.17894、范数损失约 1.16909，均趋 \(1.18041538\ldots\)。
