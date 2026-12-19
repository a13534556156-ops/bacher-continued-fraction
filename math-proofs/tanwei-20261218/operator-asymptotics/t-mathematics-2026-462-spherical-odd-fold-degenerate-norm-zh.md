# 探微 #462：球面奇单调带符号核的正折叠、退化峰精确常数及次项

状态：作者完整稿、标准库作者复跑；未独立复核，未 Lean 化，不宣称首次。正文与同前缀 check.py 可独立复验。

## 1. 结论与适用范围

关键不是把核取绝对值。先用球面重排把输入和对偶的正负区对齐到同一赤道，再把每条纬线上相反经向的贡献**先加后取范数**，正负抵消保留下来，所得核却非负。这是所有有限 \(p\) 的精确降维；然后可直接算退化峰，而不需要冻结峰移动的光滑性。

固定 \(d\ge1\)，在 \(S^d\) 上用归一面积 \(d\mu\)，实 \(L^p\)。设 \(\psi:[-1,1]\to\mathbb R\) 有界、Borel、奇且非降，\(\psi(t)>0\) 对每个 \(t>0\)。定义
\[
 (T_\psi f)(x)=\int_{S^d}\psi(x\cdot y)f(y)d\mu(y).
\]
取极轴 \(e\)，令 \(t=|e\cdot y|\) 的分布为
\[
 d\nu_d(t)=2c_d(1-t^2)^{(d-2)/2}dt,\qquad
 c_d=\frac{|S^{d-1}|}{|S^d|}=\frac{\Gamma((d+1)/2)}{\sqrt\pi\,\Gamma(d/2)}.
\]
写 \(M=\int_0^1\psi(t)d\nu_d(t)\)，\(r_0=\psi/M\)，\(\eta=\int r_0\ln r_0\,d\nu_d\)。冻结符号 \(\sigma(y)=\operatorname{sgn}(e\cdot y)\)，定义 \(R(\theta)=M^{-1}T_\psi\sigma(x)\) 于北半球 \(\angle(x,e)=\theta\in[0,\pi/2]\)。则
\[
 \boxed{\quad\|T_\psi\|_{p\to p}^p\sim M^p e^\eta J_p,\qquad
 J_p=2c_d\int_0^{\pi/2}R(\theta)^p\sin^{d-1}\theta\,d\theta.\quad}
\]
这里 \(R(\theta)\ge0\)。该比值定理不要求 \(\psi\) 连续或有有限消失阶。可有跳跃。外加各不同局部条件的显式结论：

* 若 \(\psi(t)\sim a t^m\) 在 \(t\downarrow0\)，\(a>0,m\ge0\)，则 \(\Delta=1-R\sim \kappa\theta^{m+1}\)，\(\kappa=2c_da\,\mathbb E|Z|^{m+1}/[(m+1)M]\)，此处 \(Z\) 是 \(S^{d-1}\) 上的一个坐标（\(d=1\) 为 \(\pm1\)）。因而
\[
 J_p\sim \frac{2c_d\Gamma(d/(m+1))}{(m+1)\kappa^{d/(m+1)}}p^{-d/(m+1)} .
\]
* 若 \(-\ln\psi(t)\sim a/t^\beta\)，\(a,\beta>0\)，则 \(J_p\sim (2c_d/d)(a/\ln p)^{d/\beta}\)，**不是任何固定负幂的 \(p\)**。按 \(h_p=(a/\ln p)^{1/\beta}\) 缩放极帽，冻结剖面变为单位球的硬边（径向均匀体积，而非高斯）。幂次情形按 \(p^{-1/(m+1)}\) 缩放的径向剖面则为 \(u^{d-1}e^{-\kappa u^{m+1}}du\) 的归一化。
* 纯奇整数幂 \(\psi(t)=t^m,\ m=3,5,\ldots\) 有精确首项和严格次项（第 5 节）。在圆群 \(\cos^3\) 的 #461 边界例中，现在证得
\[
  \frac{\|T_{\cos^3}\|_p^p}{(4/(3\pi))^p}
  = C\,p^{-1/4}\left(1-\frac{B}{\sqrt p}+o(p^{-1/2})\right),\quad
  C=3(8/3)^{1/4}\Gamma(1/4)e^{-5/2},
  \quad B=2\sqrt{8/3}\,\frac{\Gamma(3/4)}{\Gamma(1/4)} .
\]
数值 \(C=1.1409281829\ldots,\ B=1.1038678436\ldots\)；#461 的 \(0.7373834564\ldots\) 是固定符号试函数的首常数，并非最优值。

## 2. 有限 \(p\) 精确正折叠

\(P_{\rm odd} f(y)=(f(y)-f(-y))/2\) 是收缩；\(T_\psi=T_\psi P_{\rm odd}=P_{\rm odd}T_\psi\)。对 \(1<p<\infty\) 的范数双线性表示，故只需比较反极点奇的 \(f,g\)；也可先用有界截断，保持该奇性、再用 \(L^p,L^q\) 稠密性。令 \(q=p/(p-1)\)。双线性积分先把全局符号调到非负，然后用 Baernstein–Taylor 球面重排使 \(f,g\) 同时成为关于同一轴的非降纬向函数，范数保持且积分不减。若使用只表述为非负函数和核的版本，给三者分别加足够大的常数：\(\int\psi(x\cdot y)d\mu(x)=0\)，原奇函数和它们的重排均均值 0，故所有新增项只有常数乘积，重排前后相同。奇函数的值分布关于 0 对称，其同轴非降分位函数仍关于纬度奇，且在北半球非负（由分位函数的镜像唯一性）。

折叠后的 \(L^p(d\nu_d)\) 算子为
\[
 B_\theta(t)=\mathbb E_Z\,\psi\big(t\cos\theta+\sqrt{1-t^2}\sin\theta\,Z\big),
 \qquad (BF)(\cos\theta)=\int_0^1 B_\theta(t)F(t)d\nu_d(t).
\]
这是反极点奇纬向输入在北半球的真实响应：先用反极点奇性将南半球翻到北半球，符号抵消，北半球两倍面积正是 \(\nu_d\)。对 \(a\ge0\)，有 \(\psi(a+b)+\psi(a-b)=\psi(a+b)-\psi(b-a)\ge0\)，故 \(B_\theta(t)\ge0\)。原范数至多折叠范数，由上一段重排；反向任意 \(F\) 都可按奇纬向延拓、同范数，故**等号**。这个双线性降维不是对任意 \(\psi\) 的普遍规则：缺少奇性不能丢半球；缺少单调性则重排与正折叠均无保证。

## 3. 不需正则性的范数首项与符号错配月牙

折叠行和为 \(MR(\theta)\)。设 \(K=\|\psi\|_\infty/M\)，则其 \(p\) 次 Hölder 上包络为
\[
 \|B_\theta/M\|_q^p\le K R(\theta)^{p-1}.
\]
对 \(\theta\) 小，设 \(r_\theta=B_\theta/(MR(\theta))\)。因单调函数仅可数个不连续点、\(\nu_d\) 无原子，\(B_\theta(t)\to\psi(t)\) 几乎处处，故 \(r_\theta\to r_0\) 于 \(L^1(\nu_d)\)，且这些行密度一致有界。用均匀展开（有界 \(s\ge0\)，\(s^\alpha(\ln s)^2\) 对 \(\alpha\ge1/2\) 一致有界）
\[
 \|B_\theta/M\|_q^p=R(\theta)^p
       \exp[\operatorname{Ent}(r_\theta)+O(1/p)],\qquad
 \operatorname{Ent}(r_\theta)\to\eta.
\]
下界取纬向 \(F_{p,\epsilon}=[(r_0+\epsilon)/(1+\epsilon)]^{1/p}\)，范数为 1。记 \(w_\epsilon=(r_0+\epsilon)/(1+\epsilon)\)，有
\[
 [(BF_{p,\epsilon})(\cos\theta)/M]^p
  =R(\theta)^p \exp\left[\int r_\theta\ln w_\epsilon\,d\nu_d+O_\epsilon(1/p)\right].
\]
对固定 \(\epsilon\) 指数在 \(\theta\to0\) 趋于 \(\int r_0\ln w_\epsilon\)，再令 \(\epsilon\downarrow0\) 即 \(\eta\)；可用 \(r_0|\ln r_0|\) 有界和 dominated convergence。只要证明 \(R(0)=1\) 且离开任意小极帽时 \(R\) 一致小于 1，即可按 \(\theta\) 小邻域和补集夹出比值，因为 \(J_p\) 在任意更小邻域有比补集更大的指数率。

所需刚性和速率由以下恒等式直接给出。固定 \(x\) 与 \(e\) 的夹角 \(\theta\)，将 \(y=vx+\sqrt{1-v^2}\,\xi\)，\(v=x\cdot y\)，\(\xi\) 是 \(S^{d-1}\) 均匀方向；写 \(Z\) 为 \(\xi\) 沿 \(e\) 对 \(x^\perp\) 投影的坐标。冻结输出少的部分是 \(e\cdot y\) 与 \(x\cdot y\) 异号处的两倍绝对行质量。用反极点对称先取 \(v>0\)，再写错配条件：
\[
 \Delta(\theta)=\frac{4c_d}{M}\int_0^{\sin\theta}
   \psi(v)(1-v^2)^{(d-2)/2}
   \Pr\!\left(Z>\frac{v\cot\theta}{\sqrt{1-v^2}}\right)dv .
\]
\(\theta=0,\pi/2\) 按极限；在 \(d=1\) 的离散 \(Z\)，边界单点在积分中无影响。该式非降，\(\theta>0\) 严格正（取小 \(v>0\)，概率和 \(\psi(v)\) 都正），并连续趋 0 于 \(\theta=0\)。这完成上述夹逼。

若 \(\psi(v)\sim av^m\)，换 \(v=\theta s\) 并在 \(0\le s\le1\) 支配收敛。利用 \(\int_0^1 s^m\Pr(Z>s)ds=\mathbb E|Z|^{m+1}/[2(m+1)]\)，给第 1 节 \(\kappa\)；再做 Laplace 变量替换。若 \(-\ln\psi(v)\sim a/v^\beta\)，上界用 \(\psi(v)\le\psi(\sin\theta)\)，下界限制到 \([(1-\epsilon)\theta,(1-\epsilon/2)\theta]\)，其错配概率有固定正下界；因此 \(\theta^\beta[-\ln\Delta(\theta)]\to a\)。在 \((1-\delta)h_p\) 内 \(p\Delta\to0\) 一致，在 \((1+\delta)h_p\) 之外 \(p\Delta\ge p^b\)（充分大 \(p\)，某 \(b=b(\delta)>0\)）；两侧用 \(\Delta\) 的单调性。压 \(\delta\downarrow0\) 即得到对数尺度和硬边。上包络归一后的径向分布也遵此极限；对任何已折叠的归一近极值输入，其输出 \(p\) 密度处处不超过该包络，两者积分比趋 1，故归一输出径向律在总变差中具有相同的缩放极限。这里不宣称任意未重排的近极值者的空间近似分类。

## 4. 齐次核的维数无关冻结剖面及真正换阶窗口

令 \(\psi_j(v)=\operatorname{sgn}(v)|v|^j\)，\(j\ge0\)，且 \(\psi_j(0)=0\)。记 \(I_j=\int_0^{\pi/2}\cos^j v\,dv\)、\(M_j=\int_0^1t^j d\nu_d(t)\)。北极和 \(x\) 张成的平面内，均匀球面方向的投影极角是均匀的，与投影半径独立；齐次因子半径的 \(j\) 次幂同时出现在错配质量和 \(M_j\) 中而约去。因而各维的冻结剖面**完全一样**：
\[
 1-R_j(\theta)=I_j^{-1}\int_0^\theta \sin^j v\,dv.
\]
也可在 \(d=1\) 直接数错配的两区间并按上面的投影论证提升。\(I_j\) 由 Beta 积分，特别 \(\kappa_j=1/[(j+1)I_j]\)，\(\kappa_1=1/2,\kappa_3=3/8\)。

当 \(m>\ell\ge0\)，令 \(\psi_p=\psi_m+b_p\psi_\ell,\ b_p\ge0\)，且 \(b_p p^{(m-\ell)/(m+1)}\to b\in[0,\infty)\)。令 \(M_p=M_m+b_pM_\ell\)（归一分母必须保留**实际** \(M_p^p\)）。冻结亏损是 \([M_m(1-R_m)+b_pM_\ell(1-R_\ell)]/M_p\)，故
\[
 p^{d/(m+1)}\frac{\|T_{\psi_p}\|_p^p}{M_p^p}
 \longrightarrow 2c_d e^{\eta_m}
   \int_0^\infty u^{d-1}
      \exp[-\kappa_m u^{m+1}-b(M_\ell/M_m)\kappa_\ell u^{\ell+1}]\,du ,
 \qquad \eta_m=\operatorname{Ent}(t^m/M_m).
\]
证明：在 \(\theta=u p^{-1/(m+1)}\) 上代入亏损恒等式，纯 \(m\) 项给统一 \(e^{-c u^{m+1}}\) 支配，固定角距外指数小；因 \(\|\psi_p-\psi_m\|_\infty\to0\)，小角移动折叠行仍趋 \(t^m/M_m\) 于有界 \(L^1\)，所以第 3 节两边熵夹逼原样成立，且常数是 \(\eta_m\)。例如圆群 \(\cos^3+b_p\cos\) 的窗口是 \(b_p\sqrt p\to b\)，剖面 \(\exp[-3u^4/8-3bu^2/4]\)。

## 5. 纯奇整数幂的两项展开

令 \(m=3,5,\ldots\)，\(\kappa=\kappa_m\)，\(\alpha=1/(m+1)\)，\(m_d(a)=\int t^a d\nu_d(t)\)。设
\[
 C_{d,m}=\frac{2c_d\, e^{\eta_m}\Gamma(d\alpha)}
                    {(m+1)\kappa^{d\alpha}},\qquad
 Q_{d,m}=\left[\frac{m-d+1}{2(m+3)}-\frac{m^2}{2(m-1)}\right]
          \kappa^{-2\alpha}\frac{\Gamma((d+2)\alpha)}{\Gamma(d\alpha)} .
\]
则
\[
 \frac{\|T_{\psi_m}\|_p^p}{M_m^p}
   = C_{d,m}p^{-d\alpha}\big[1+Q_{d,m}p^{-2\alpha}
                            +o(p^{-2\alpha})\big].
\]
推导中最要紧的是上下界使用不同的熵，但它们在所需阶一致。折叠核为有限个有非负系数的纬向奇次幂之和，利用 \(\mathbb E Z^2=1/d\)，得
\[
 B_\theta(t)=t^m+\theta^2\left[-\frac m2 t^m+
                 \frac{m(m-1)}{2d}t^{m-2}(1-t^2)\right]+O(\theta^4)
\]
（余项系数在 \([0,1]\) 一致有界）。\(R(\theta)=1-O(\theta^{m+1})\) 不改 \(\theta^2\) 项。由于 \(r_\theta(t)\ge c t^m\) 对小 \(\theta\)，\(r_\theta\) 有界，其对 \(\theta^2\) 的导数同样有界（折叠的余弦及偶数正弦幂是该参数的解析函数），可以在 \(\theta^2=0\) 用 \(|\ln t|\) 支配而在熵积分中微分。于是上界 \(\operatorname{Ent}(r_\theta)\) 和下界所用 \(\int r_\theta\ln r_0\) 共享同一两项：
\[
 \eta_m - \frac{m^2}{2(m-1)}\theta^2+o(\theta^2).
\]
具体斜率：\(\int \partial_{\theta^2}r_\theta=0\)，用
\(m_d(a+2)/m_d(a)=(a+1)/(a+d+1)\) 及其对数导数，算得
\[
 \frac{m^2(m-1)}{2d}\frac{m_d(m-2)}{m_d(m)}
 \left[(\ln m_d)'(m-2)-(\ln m_d)'(m)\right]
 =-\frac{m^2}{2(m-1)} .
\]
这与可能不同阶的峰移动无关。下界直接取 \(F_p=r_0^{1/p}\)（无需 regularize）。泰勒展开
\(p\ln\int r_\theta r_0^{1/p}=\int r_\theta\ln r_0+O(1/p)\) 在小角一致，因为 \((\ln t)^2\) 可积，且行密度有界；上界的 \(O(1/p)\) 同第 3 节。由于 \(m\ge3\)，这些 \(1/p\) 项小于目标 \(p^{-2\alpha}\)。

再展开几何项：
\[
 \ln R(\theta)=-\kappa\theta^{m+1}
   +\frac{\kappa m(m+1)}{6(m+3)}\theta^{m+3}
   +O(\theta^{m+5}+\theta^{2m+2}),\quad
 \sin^{d-1}\theta=\theta^{d-1}\left[1-\frac{d-1}{6}\theta^2+O(\theta^4)\right].
\]
代入 \(\theta=u p^{-\alpha}\)，得到相对次项三部分：冻结高度、球面 Jacobian、共同熵斜率。严格逐项积分可先截去 \(u>p^\delta\)（充分小固定 \(\delta>0\)），由 \(e^{-c u^{m+1}}\) 保证指数小；截断内展开余项用同一指数乘幂支配。对归一权 \(u^{d-1}e^{-\kappa u^{m+1}}\)，分部积分给
\(\mathbb E u^{m+3}=(d+2)\mathbb E u^2/[(m+1)\kappa]\)。合并得括号 \(\frac{m(d+2)}{6(m+3)}-\frac{d-1}{6}-\frac{m^2}{2(m-1)}\)，即 \(Q_{d,m}\) 所写。上、下两边得到同样展开，故是算子范数两项，而不是某个试函数两项。

\(d=1,m=3\) 时 \(\kappa=3/8,\ \eta_3=\ln(6\pi)-5/2\)，代入得第 1 节数值。\(m=1\) 不在两项公式范围内：它的几何和一般 \(1/p\) 熵修正同阶，必须另算；它的首项仍包含于第 1 节，且可用秩 \(d+1\) 算子精确范数交叉核验。

## 6. 先行对照与复跑

唯一借用的非初等主工具为 [Baernstein–Taylor 原论文](https://doi.org/10.1215/S0012-7094-76-04322-2) 的球面双函数重排，亦可直接看 [Kevin O’Neill 的作者博士论文第 4.1 节、定理 4.1](https://escholarship.org/content/qt1298t85k/qt1298t85k.pdf#page=59)，它明确列出此处所需的假设。该工具控制双线性重排，不是本稿的正核折叠公式、错配月牙积分或退化大 \(p\) 两项。从 #461 延伸的是原来只到 \(\Theta(p^{-1/4})\) 的奇异边界和更高维同轴核，不是对所有紧李群退化零面的推广。未覆盖有开放零带导致多行平台的情况，也未覆盖非单调奇核或复输入。

作者用 Python 3 零依赖复跑：64 个精确有理折叠、80 个不同纬向积分与月牙公式交叉比较、30 个首两项的独立试函数/行 Hölder 数值夹逼、20 个对数硬边、30 个线性/三次换阶。数值不是定理证明，试函数/行包络用于检验公式，不声称算出所有有限 \(p\) 的精确范数。
