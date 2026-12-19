# 探微 #461：紧李群带符号卷积的峰轨道、法向高斯与输入熵

状态：作者完整手证、作者标准库复跑；未独立复核，未 Lean 化，不宣称文献优先权。正文与同前缀的 check.py 独立成件。

## 1. 结论及直觉

输入必须选一个符号模板才能把输出推近绝对行和。一个模板可能同时支撑整条高维峰轨道；真正花费的是**垂直于这条轨道**的维数，而不是群的维数。轨道上绝对行的差异仍会影响输入，只是必须先平均这些行、再取熵，不能把单行熵乘上轨道体积。

设 \(G\) 是紧连通李群，配双不变黎曼度量、归一 Haar 测度 \(dx\)。实 \(k\in C^2(G)\) 非零；当有零点时假设 \(0\) 为 \(k\) 的正则值。考察实 \(L^p(dx)\) 上的相关算子 \(T_k f(g)=\int k(g^{-1}x)f(x)\,dx\)（等价于反转核的卷积）。令
\[
 M=\int|k|,\quad \sigma=\operatorname{sgn}k,\quad
 H=\{h:\ \sigma(h^{-1}x)=\chi(h)\sigma(x)\ {\rm a.e.},\ \chi(h)\in\{-1,1\}\}.
\]
\(H\) 是闭子群，\(\chi\) 是连续特征；令 \(dh\) 为归一 Haar，\(d=\operatorname{codim}H\)，\(\mathfrak n=\operatorname{Lie}(H)^\perp\)。设
\[
 r_g(x)=|k(g^{-1}x)|/M,\qquad \bar r=\int_Hr_h\,dh,\qquad \eta=\int\bar r\ln\bar r.
\]
在 \(\mathfrak n\) 的正交坐标中，以下矩阵正定：
\[
 A(X,Y)=\frac{2}{M\,\operatorname{Vol}(G)}
       \int_{k=0}\frac{(D_X k)(D_Y k)}{|\nabla k|}\,dS,\quad
 D_X k(x)=\left.\frac{d}{dt}k(\exp(tX)x)\right|_{t=0}.
\]
那么
\[
 \boxed{\quad
 \|T_k\|_{p\to p}^{\,p}
 \sim M^p p^{-d/2}\,
 \frac{\operatorname{Vol}(H)}{\operatorname{Vol}(G)}
 \frac{(2\pi)^{d/2}}{\sqrt{\det A}}\,e^\eta .\quad}
\]
离散 \(H\) 的体积是基数；\(d=0\) 时约定空行列式为 1。无零点时 \(k\) 同号，\(H=G,\bar r=1\)，公式退化成 Young 上界取等的精确 \(M\)。同号核带零点也直接有该精确值，无需正则假设。

**强稳定性。** 对任意实 \(f_p\) 满足 \(\|f_p\|_p=1\) 且 \(\|T_k f_p\|_p^p/\|T_k\|^p\to1\)，将绝对输出最大点左移到单位元并把全局符号调正。此后 \(f_p\to\sigma\) 于 \(L^2\)，而 \(|f_p|^p\to\bar r\) 于 \(L^1\)。输出概率测度 \(|T_k f_p|^p dx/\|T_k f_p\|_p^p\) 集中在 \(H\) 的管状邻域。沿各法向纤维用**该纤维的实际最大点**居中，再把法距乘 \(\sqrt p\)，在总变差中趋于 \(dh\otimes N(0,A^{-1})\)。不宣称不用居中也有该总变差极限。近极值定义是 \(p\) 次幂之比趋 1，不可改成范数之比趋 1。

## 2. 峰轨道和正则零面的 Hessian

下文先把 \(M\) 归一为 1；若显式用原 \(k\)，除以 \(M\)。闭性由左平移在 \(L^2\) 连续得到，群性和 \(\chi\) 的连续性直接由符号等式得到；用闭子群定理。正则零点的所有邻域都遇到非空的两侧开符号区。如果左移把某个严格非零点送到零点，就与几乎处处的符号等式冲突；几乎处处等式因此将两开符号区（保持或交换）和零集严格映到彼此。

冻结响应 \(R(g)=M^{-1}\langle k(g^{-1}\cdot),\sigma\rangle\) 的绝对值至多 1，取 1 当且仅当 \(g\in H\)：等号要求两符号在整行非零处一致或相反，行零集的测度为零。且 \(R(hg)=\chi(h)R(g)\)。上式的 \(A\) 是 \(-D^2 R(e)\) 的限制，也是 \(-D^2\ln R(e)\) 的限制。确实，\(D_X\) 的流保体积，分别在 \(\{k>0\},\{k<0\}\) 对 \(D_X(D_X k)\) 用散度定理：
\[
 D^2R(e)[X,X]
 =\frac{1}{M}\int \sigma D_X^2 k
 =-\frac{2}{M\operatorname{Vol}(G)}
       \int_{k=0}(D_X k)^2/|\nabla k|\,dS .
\]
零二次型等价于 \(D_X k=0\) 遍及零集，即该光滑向量场处处切向。流唯一性保证 \(\exp(tX)\) 左乘保持零集，因而每条从非零区出发的连续流线不变号；故 \(X\in\operatorname{Lie}(H)\)。反之，属于该李代数便保持零集，必切向。这样正则零面自动给出法向正定，无需额外假设 Hessian。

## 3. 移动峰的统一 Laplace 约化

记 \(L=\sup |k|/M\ge1\)，\(q=p/(p-1)\)。任何归一 \(f\) 满足厚度无关的高度上界
\[
 \sup_g |T_kf(g)/M|^p\le
  \left(\int r_e^q\right)^{p-1}\le L.
\]
先说明如下约化对任何 \(\|f_p\|_p=1,\ \|T_kf_p/M\|_\infty\to1\) 的序列成立。令 \(g_p\) 是绝对输出最大点，换 \(f_p(x)\) 为 \(\pm f_p(g_p x)\)。相关算子确实随此左移，因为变量代换 \(x=g_p y\)；此后 \(T_k f_p(e)/M\to1\)。\(f_p\) 有界于 \(L^2\)，任一弱极限 \(f\) 有 \(|f|\le1\)：对任一可测集 \(E\)，\(|\int_E f|\le\lim\mu(E)^{1-1/p}=\mu(E)\)。在单位行取等，且 \(k\ne0\) 几乎处处，故 \(f=\sigma\)；范数上界 1 及 \(\|\sigma\|_2=1\) 再给强 \(L^2\) 收敛。相关响应于是统一 \(C^2\) 收敛到 \(R\)（用各阶核的统一 \(L^2\) 界）；对后文光滑奇异例，同理可用 \(C^4\)。

足够小的管中用 \((h,v)\mapsto h\exp(v)\)，\(h\in H,v\in\mathfrak n\)。体积元为 \(\kappa J(h,v)dh\,dv\)，\(\kappa=\operatorname{Vol}(H)/\operatorname{Vol}(G)\)，\(J(h,0)=1\)。管外由于连续的 \(|R|<1\)，输出贡献指数小。管内令
\[
 u_p(h,v)=\chi(h)T_k f_p(h\exp v)/M .
\]
统一域缩小后，它为正、对 \(v\) 统一严格凹、边界值比中心小。每一纤维有唯一内点最大处 \(v_p(h)\)，随 \(h\) 连续，\(v_p\to0\) 一致。写 \(b_p(h)=u_p(h,v_p(h))\to1\) 一致，\(g_p(h)=h\exp(v_p(h))\)（与刚才全局移位点不同）。统一 Hessian 收敛、并以 \(v_p(h)\) 做 Taylor 展开，有对有界 \(z\) 一致
\[
 [u_p(h,v_p(h)+z/\sqrt p)/b_p(h)]^p
       \longrightarrow e^{-A(z,z)/2}.
\]
严格凹和高度界给统一可积高斯支配，管外指数小。因此，令 \(C_p=\int_H b_p(h)^p\,dh\)，得到
\[
 p^{d/2}\|T_k f_p/M\|_p^p =
       C_{\rm geo}\,(1+o(1))\, C_p + O(p^{d/2}\rho^p),\qquad
 C_{\rm geo}=\kappa (2\pi)^{d/2}/\sqrt{\det A},\quad \rho<1 .
\]
所需上界必须作用在**实际**移动最大点 \(g_p(h)\)，不能把未知速率的位移直接忽略。上述统一 Laplace 比值亦给归一后的管内法向分布结论，只差决定峰沿 \(h\) 的密度。

## 4. 下界、移动行熵上界，以及为何强稳定

下界：\(w_\epsilon=(\bar r+\epsilon)/(1+\epsilon)\)，取 \(f_{p,\epsilon}=\sigma w_\epsilon^{1/p}\)，范数为 1，无需重新移位。它统一接近 \(\sigma\)，故第 3 节的管状估计直接成立。由 \(\bar r\) 的 \(H\)-不变性，
\[
 u_{p,\epsilon}(h,0)^p
 =\left(\int r_h w_\epsilon^{1/p}\right)^p
 \longrightarrow \exp\left(\int\bar r\ln w_\epsilon\right)
\]
一致且不依赖 \(h\)。最大值不小于中心值，依次 \(p\to\infty,\epsilon\downarrow0\)，得到常数下界 \(C_{\rm geo}e^\eta\)。

为上界，取任意沿近极值的序列（可选范数定义的逼近者），上述下界保证其绝对最大值趋 1。依第 3 节对齐后，\(C_p\) 有正下界，定义概率密度 \(\lambda_p(h)=b_p(h)^p/C_p\)。高度上界使 \(\lambda_p\) 一致有界。第 3 节 \(g_p(h)\to h\) 一致，因而 \(r_{g_p(h)}\to r_h\) 在 \(h,x\) 一致。记
\[
 a_p=\int_H\lambda_p^{1/q},\qquad
 s_p=a_p^{-1}\int_H \lambda_p^{1/q} r_{g_p(h)}\,dh,\qquad
 s_\lambda=\int_H\lambda(h)r_h\,dh.
\]
用绝对行界及 Hölder：
\[
 C_p^{1/p}=\int_H b_p\,\lambda_p^{1/q}
       \le a_p\int s_p |f_p| \le a_p\|s_p\|_q.
\]
令 \(\operatorname{Ent}(r)=\int r\ln r\)，对有界概率密度可一致展开，因为 \(t^\alpha(\ln t)^2\) 在 \(0\le t\le C,\ \alpha\ge1/2\) 一致有界。于是
\[
 p\ln a_p=-\operatorname{Ent}(\lambda_p)+O(p^{-1}),\quad
 p\ln\|s_p\|_q=\operatorname{Ent}(s_p)+O(p^{-1}).
\]
同理 \(\|\lambda_p^{1/q}-\lambda_p\|_1=O(p^{-1})\)，故 \(\|s_p-s_{\lambda_p}\|_\infty=o(1)\)。因此
\[
 \ln C_p\le\operatorname{Ent}(s_{\lambda_p})-\operatorname{Ent}(\lambda_p)+o(1).
\]

闭式化及定量损失：对任何有界概率密度 \(\lambda\)，\(H\)-不变性给 \(\int r_h\ln\bar r=\eta\)，该积分绝对收敛（把绝对值后的积分对 \(h\) 平均即得 \(\int\bar r|\ln\bar r|\)）。所以
\[
 \operatorname{Ent}(s_\lambda)-\operatorname{Ent}(\lambda)
 =\eta-\{D(\lambda\,dh\|dh)-D(s_\lambda\,dx\|\bar r\,dx)\}.
\]
令 \(r_{\min}(x)=\min_{h\in H}r_h(x)\)，\(c=\int r_{\min}\)。所有 \(h\) 保持零集，故在其外非零连续轨道的最小值为正，\(c>0\)。每一行可写成共同的子概率 \(r_{\min}\) 加质量 \(1-c\) 的非负部分。对这部分应用数据处理（条件 Jensen）并用 KL 的共同混合凸性：
\[
 D(s_\lambda\|\bar r)\le (1-c)D(\lambda\|1).
\]
若 \(c=1\)，所有行相同直接得到该式。合起来 \(\ln C_p\le\eta-cD(\lambda_p\|1)+o(1)\)。这既完成上界，也与下界合力给任意近极值序列 \(C_p\to e^\eta\)，且由 Pinsker \(\lambda_p\to1\) 于 \(L^1\)。统一法向高斯剖面于是给所述联合输出总变差收敛。

输入方面，上述两边的 \(p\) 倍对数差趋零，故 \(f_p\) 在 Hölder 步中的 Hellinger 损失趋零。具体令 \(F_p=|f_p|^p\)，\(V_p=s_p^q/\int s_p^q\)；则
\[
 p\left(1-\int F_p^{1/p}V_p^{1-1/p}\right)\to0,
 \quad 1-\int F_p^{1/p}V_p^{1-1/p}\ge
        (2/p)\left(1-\int\sqrt{F_pV_p}\right).
\]
后一式来自亲和积分对指数参数的凸性及在指数 0 处等于 1（若有零值，以 \(0^0=1\) 设端点，其凸上界仍成立）。因 \(\lambda_p\to1\)，\(s_p\to\bar r\) 一致，故 \(V_p\to\bar r\) 于 \(L^1\)，从而输入 \(F_p\to\bar r\) 于 \(L^1\)。

## 5. 非交换且非径向的算例：同一真实常数、严格较大的逐行熵

取 \(G=SO(n),n\ge3\)，令 \(k_\epsilon(g)=g_{nn}(1+\epsilon g_{1n})\)，\(|\epsilon|<1\)。此核一般不只取决于 \(g_{nn}\)，但零面和符号不随 \(\epsilon\) 变，\(H=\{h:he_n=\pm e_n\}\) 通常非正规，余维 \(n-1\)。基准的球面推前 \(x\mapsto xe_n=u\) 是 \(S^{n-1}\) 上等概率面积测度。写 \(t=u_n,\ a=u_1\)；\(M=\mathbb E|t|\)，且 \(H\) 平均除去 \(a\)，所以 \(\bar r=|t|/M\)。冻结响应的含 \(\epsilon\) 项是球面上一个二次式乘上 \(\operatorname{sgn}t\)，在 \(u\mapsto-u\) 下为奇，积分为零。线性项正好给 \(R(g)=(ge_n)\cdot e_n\)。取使 \(SO(n)/SO(n-1)\) 为单位球面的双不变度量，故 \(A=I\)，商的两个极帽给 \(C_{\rm geo}=2(2\pi)^{(n-1)/2}/|S^{n-1}|\)。

任何 \(\epsilon\ne0\) 的逐行熵严格大于真实所需熵：
\[
 \operatorname{Ent}(r_e)-\eta=\mathbb E_{\bar r}[(1+\epsilon a)\ln(1+\epsilon a)]
 \ \ge\ \frac{\epsilon^2}{2(1+|\epsilon|)(n+1)}>0 .
\]
这里 \(\mathbb E_{\bar r}a=0\)，\(\mathbb E_{\bar r}a^2=1/(n+1)\)，且凸函数的二阶导数至少 \(1/(1+|\epsilon|)\)。共同行部分同样可直接算：在纬度 \(t\) 上最小纵向因子为 \(1-|\epsilon|\sqrt{1-t^2}\)，按 \(\bar r\) 积分得 \(c=1-|\epsilon|(n-1)/n\)。

\(\epsilon=0\) 可用一个完全不同计算验证：算子是 \(Tf(g)=(ge_n)\cdot\int (xe_n)f(x)\,dx\)，故 \(\|T\|_p^p=m_n(p)m_n(q)^{p/q}\)，其中
\[
 m_n(b)=\mathbb E|t|^b
    =\Gamma(n/2)\Gamma((b+1)/2)/(\sqrt\pi\,\Gamma((n+b)/2)).
\]
上界由旋转不变性及一次 Hölder，等号取与该轴同向的一行 Hölder 函数，并由旋转对称保证向量只有轴向分量。此等号试函数在 \(u\mapsto-u\) 下为奇，所以对所有 \(\epsilon\) 扰动项都积分为零；只给扰动算子的有限 \(p\) 下界，不宣称有限 \(p\) 范数精确不变。\(n=3\) 有 \(M=1/2\)，实际归一化首项 \(p\,\|T\|_p^p/M^p\to 2e^{-1/2}\)，不等于把逐行熵乘入的常数。基准 \(\epsilon=0\) 的居中输出径向 CDF 还可精确写成 \(1-\cos(b/\sqrt p)^{p+1}\)，\(0\le b\le\pi\sqrt p/2\)，趋于二维法向高斯的 Rayleigh CDF。

## 6. 边界：同样两个符号峰，退化零点能把指数从 1/2 改成 1/4

圆群核 \(k(t)=\cos^3t\) 的零点不正则。仍是两个符号峰 \(H=\{0,\pi\}\)，但 \(M=4/(3\pi)\)，冻结响应为 \(R(t)=(9\cos t-\cos3t)/8\)。因此 \(1-R(t)=(1-\cos t)^2(2+\cos t)/2\sim(3/8)t^4\)。用 \(f=\sigma\) 试验，得到 \(\|T\|_p^p/M^p\ge(c_0+o(1))p^{-1/4}\)，\(c_0=(2/\pi)(8/3)^{1/4}\Gamma(1/4)/4>0\)。

反向也有相同幂次。将近极值序列对齐，先前的试函数下界保证最大高度趋 1，所以响应一致 \(C^4\) 收敛到 \(R\)；在两峰附近令响应统一调正，\(u_p^{(4)}\le-\delta<0\)。高度统一至多 \(B_p=L^{1/p}\)。对任何 \(s>0\)，取 \(E_s=\{t:u_p(t)\ge B_p e^{-s/p}\}\) 限于该峰邻域。其长度至多 \(C(s/p)^{1/4}\)：从长度为 \(m\) 的集合取 5 个点，邻点相距至少 \(m/10\)（例如用测度分位点，边界取极限）；函数 \(B_p-u_p\) 在这些点位于 \([0,Ls/p]\)，故四阶差商的绝对值 \(\le C'Ls/(p\,m^4)\)，而中值定理给该差商至少 \(\delta/4!\)。积分层蛋糕 \(\int u_p^p=B_p^p\int_0^\infty e^{-s}|E_s|\,ds\)，峰外指数小，即得 \(O(p^{-1/4})\)。这给范数 \(p\) 次幂的真实阶 \(\Theta(M^p p^{-1/4})\)，**并未**求这一奇异核的最优首常数；上面的 \(c_0\) 只是冻结试函数。

## 7. 对照、复跑与边界

基础 Young 卷积界可对照 [M. E. Taylor，Lp Spaces II](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/measch9.pdf)；群卷积的不同问题对照 [Dooley–Gupta–Ricci，Asymmetry of Convolution Norms on Lie Groups](https://www.sciencedirect.com/science/article/pii/S0022123600935730)（关于不同 \(p\) 指标的有界性，并非这里的正则紧群 \(p\to\infty\) 首项）。快速文献检索未见此处的同范围结论，不能据此宣称首次。与探微 #458–459 切分：那里有限个最大行，在本题所有行的绝对行和都相同；峰轨道完全由符号稳定子决定，沿轨道的熵权律和实际法向分布需要新的均匀约化和共同密度收缩。

用 python3 运行同前缀 check.py。作者复跑：56 组球面精确矩公式与渐近值、84 个有理方向上的 40 个 \(SO(3)\) 旋转/扰动配对、10 个行熵缺口与共同部分检查、49 个精确二维输出径向分布检查、7 个四阶冻结试函数剖面检查。数值部分不代替证明。没有覆盖一般非光滑零集的首常数，也没有涵盖所有非群相关核的任意非齐性峰流形；不涉及密码分析及其数学基础。
