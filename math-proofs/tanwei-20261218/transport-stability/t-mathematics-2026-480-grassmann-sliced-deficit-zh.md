# 探微 #480｜Grassmann 切片 Wasserstein 的全局二次稳定性、尖锐幂次与退化分类

**作者完整稿，附独立平面工具和复跑；未独立复核。** 与 #479 的固定坐标重心下界不同，这里平均所有 \(k\) 维线性投影。核心是两份独立样本的一次交换，可将切片缺口压到角核，再用中心协方差代数消掉缩放方向；不要求 Brenier 映射或源密度。量化得平方形状误差的幂 \(2/(k+2)\)，原子旋转族证明此幂不能普遍改善。

## 1. 结果与规范

在 \(\mathbb R^d\)（\(d\ge2\)）取 \(1\le k<d\)。令 \(E\) 为 Haar 随机 \(k\) 维线性空间，\(P_E\) 为正交投影。对 \(\mu,\nu\in\mathcal P_2\) 定义
\[
\Delta_k=W_2^2(\mu,\nu)-\tfrac dk\,\mathbf E_E W_2^2((P_E)_\#\mu,(P_E)_\#\nu)\ge0 .
\]
归一化使 \((d/k)\mathbf E_E\|P_E v\|^2=\|v\|^2\)。定义
\(\Lambda_\mu=\operatorname{tr}\operatorname{Cov}(\mu)-\lambda_{\max}(\operatorname{Cov}(\mu))\)；
它正当且仅当 \(\mu\) 不集中在任一仿射直线上。令 \(D_\mu,D_\nu\) 为支撑直径。

**定理 A。** 若 \(\Lambda_\mu>0\) 且支撑有界，则
\[
\boxed{\quad
\inf_{\lambda\ge0,b\in\mathbb R^d}
 W_2^2(\nu,(\lambda\,\mathrm{Id}+b)_\#\mu)
 \ \le\
 \frac{(D_\mu D_\nu)^{\,2(k+1)/(k+2)}}{2\Lambda_\mu}
 \left(\frac{\Delta_k}{c_k}\right)^{2/(k+2)} .
\quad}                                                         \tag{1}
\]
\(c_k>0\) 只依赖 \(k\)，不依赖环境维数；正文给出一个可计算选择，不主张常数最优。有界性可改为对某个最优原耦合的矩条件（第 3 节）。平方误差的幂 \(2/(k+2)\) 在有界原子族中严格尖锐，即便源 \(\mu\) 固定为非共线三点。

**零缺口完整分类（只需二阶矩）。** \(\Delta_k=0\) 当且仅当属于下列任一情形：
1. 至少一方是点质量；
2. 双方集中在相互平行的仿射直线上；
3. 一方为另一方的正比例平移像（有意义的常数比例为正；比例零已含于 1）。
对非共线源，其任一原二次最优耦合在零缺口时都是 \(Y=\lambda X+b\)，\(\lambda\ge0\)。当双方非点质量且源共线，方向相同是必要的，直线之间任意横向平移允许；不要求沿直线的两个分布是比例像。

## 2. 一次交换得到角核

取原耦合的一对独立样本 \((X,Y),(X',Y')\)，写 \(A=X-X'\)、\(B=Y-Y'\)。在投影 \(E\) 上，若 \(A^\top P_E B<0\)，交换两个样本的 \(Y\) 端，再均匀选一个输运对，得一份新投影耦合，边缘不变。交换前后的走向成本之和之差为 \(-2 A^\top P_E B\)，所以对任意原耦合
\[
\mathbf E\|P_E(X-Y)\|^2-W_2^2((P_E)_\#\mu,(P_E)_\#\nu)
   \ge \mathbf E[-A^\top P_E B]_+ .                             \tag{2}
\]
这里只作一次交换，不认为它就是真正投影最优输运。

### 2.1 核的普适下界和精确小角首项

对单位向量 \(u,v\) 夹角 \(\phi\)，令 \(\Psi_{d,k}(\phi)=\mathbf E_E[-u^\top P_Ev]_+\)。取单位 \(w\perp u\) 与 \(v=\cos\phi\,u+\sin\phi\,w\)。对于 \(U=\|P_Eu\|\)，有
\[
P_Eu=U^2u+U\sqrt{1-U^2}\,\xi,\quad
u^\top P_Ev=U^2\cos\phi+U\sqrt{1-U^2}\sin\phi\,Z,\quad Z=w\cdot\xi .
\]
绕 \(u\) 的旋转不变性说明 \(\xi\) 在 \(u^\perp\) 的单位球面均匀且独立于 \(U\)。\(U^2\) 是 \({\rm Beta}(k/2,(d-k)/2)\)（等价于归一化独立高斯向量前 \(k\) 个分量平方和）。于是 \(U\) 在 \((0,1)\) 的密度
\(\frac2{\mathrm B(k/2,(d-k)/2)}u^{k-1}(1-u^2)^{(d-k)/2-1}\)。

写 \(s=\sin\phi\)。在
\[
s/(16\sqrt d)\le U\le s/(8\sqrt d),\qquad Z\le-1/(2\sqrt d)
\]
时 \(-u^\top P_E v\ge s^2/(64d)\)：由 \(\sqrt{1-U^2}\ge3/4\)、\(|\cos\phi|\le1\) 得括号至少 \(s/(4\sqrt d)\)。第一事件的概率至少
\[
\beta_k e^{-1/64}\,(8^{-k}-16^{-k})\,s^k/k,\quad
\beta_k:=\inf_{d\ge k+1} \frac{2d^{-k/2}}{\mathrm B(k/2,(d-k)/2)}>0 .
\]
确实对 \(u\le1/(8\sqrt d)\) 用 \(\log(1-u^2)\ge-2u^2\)；若密度末指数为负则该因子至少一。并且 \(d\ge2(k+2)\) 时 beta 积分由 \(\int_0^\infty x^{k/2-1}e^{-dx/4}dx\) 控上，余下是有限维。第二事件概率至少 \(3/32\)：\(Z\) 对称，\(\mathbb E Z^2=1/(d-1)\)，\(\mathbb E Z^4=3/[(d-1)(d+1)]\)，对 \(Z^2\) 用四分之一均值阈值的 Paley–Zygmund（\(d=2\) 时 \(Z=\pm1\)）。所以可选
\[
c_k=\frac{3\beta_k e^{-1/64}}{2048\,k^2}(8^{-k}-16^{-k})
\quad\text{使}\quad \tfrac dk\,\Psi_{d,k}(\phi)\ge c_k(\sin\phi)^{k+2}.      \tag{3}
\]
此外 Jensen 给 \((d/k)\Psi_{d,k}(\phi)\ge(-\cos\phi)_+\)，覆盖反平行的零正弦退化。

同一表达式给固定 \(d,k\) 的精确小角首项：
\[
\Psi_{d,k}(\phi)\sim
 \frac{2\,\mathbb E[(-Z)_+^{\,k+2}]}{\mathrm B(k/2,(d-k)/2)(k+1)(k+2)}
 \phi^{k+2}\qquad(\phi\downarrow0).                            \tag{4}
\]
证明在积分中让 \(U=s r\)。负区间要 \(r\le1/\cos\phi\)，所以近零可用有界支配；极限内积分为
\(\int_0^{(-Z)_+}(r(-Z)-r^2)r^{k-1}\,dr
=(-Z)_+^{k+2}/[(k+1)(k+2)]\)。
当 \(k=1\) 还可显式积掉全部方向：
\[
d\,\Psi_{d,1}(\phi)=\frac{\sin\phi-\phi\cos\phi}{\pi}.               \tag{5}
\]
取球面方向在 \(\operatorname{span}\{u,w\}\) 的极角均匀、径平方均值 \(2/d\)，角积分只在两段长度 \(\phi\) 区间，直接积分 \([-\cos\theta\cos(\theta-\phi)]_+\) 即得。平行端点由连续性给出。

## 3. 从角核到全局比例修复

选原二次最优耦合。平均 (2) 与 (3) 得
\[
\Delta_k\ge c_k\,\mathbf E
        \frac{\|A\wedge B\|^{k+2}}{(\|A\|\|B\|)^{k+1}},
\]
零分母时计零。若 \(\mathcal M=\mathbf E(\|A\|\|B\|)^{2(k+1)/k}<\infty\)，Hölder 给
\[
\mathbf E\|A\wedge B\|^2\ \le
                (\Delta_k/c_k)^{2/(k+2)}\mathcal M^{k/(k+2)}.    \tag{6}
\]
例如双方有 \(4(k+1)/k\) 阶矩即足够（Cauchy–Schwarz），有界支撑时 \(\mathcal M^{k/(k+2)}\le(D_\mu D_\nu)^{2(k+1)/(k+2)}\)。

**中心协方差回归恒等式。** 平移使 \(X,Y\) 中心化；设 \(\lambda=\mathbf E(X\cdot Y)/\mathbf E\|X\|^2\)，\(Z=Y-\lambda X\)，故 \(\mathbf E(X\cdot Z)=0\)。对任意有二阶矩的耦合，若 \(\mathbf E\|A\wedge B\|^2<\infty\)，记 \(A_0=\operatorname{Cov}X\)、\(C_0=\operatorname{Cov}Z\)、\(M_0=\mathbb E[XZ^\top]\)，则
\[
\begin{split}
\mathbf E\|A\wedge B\|^2
&=2\mathbf E\|X\wedge Z\|^2+2\|\mathbf E(X\wedge Z)\|^2\\
&\quad+2\bigl(\operatorname{tr} A_0\operatorname{tr} C_0
                  -\operatorname{tr}(A_0 C_0)+\|M_0\|_F^2\bigr)
\ \ge\ 2\Lambda_\mu\,\mathbf E\|Z\|^2 .
\end{split}                                                     \tag{7}
\]
展开为 \(X\wedge Z+X'\wedge Z'-X\wedge Z'-X'\wedge Z\)，同样本和与交叉样本和正交，因为有独立的中心化因子。两交叉平方各给 \(\operatorname{tr} A_0\operatorname{tr} C_0-\operatorname{tr}(A_0 C_0)\)；它们的内积期望为 \(\|M_0\|_F^2-(\operatorname{tr}M_0)^2\)，后项为零。交叉量有有限二阶矩（样本独立）；若需从左侧有限性推出 \(X\wedge Z\) 也有二阶矩，可用两独立同分布的该量之和属 \(L^2\)，固定一个几乎处处可行的第二副本即得。回归残差因此由楔积控制，且无需在 \(X\) 上定义输运映射。原最优耦合的 \(\mathbf E X\cdot Y\ge0\)，因为独立耦合给零协方差收益。因此 \(\lambda\ge0\)，该耦合成本自身就上界 (1) 左边；恢复平移并代 (6) 即得定理 A。

**零配对关系。** 由 (2)–(3)，若缺口为零，原耦合支撑上任两点的两端差向量必正向平行或至少一个零。这里可从“几乎处处”过渡到支撑上的每对点：楔积为零和内积非负是闭条件，若某支撑对违反，开邻域有正乘积测度。若有三个源点不共线，分别选其配对值；三条差的线性关系迫其比例完全相同。任一其他源点与这三个点中的某两点构成不退化三角形（若它自己是其中一个，用其他两个），得同一比例及平移。这还迫使同一源点的不同配对值不可能。若源在直线上且非点质量，选两个源值不同的支撑锚点；任意另一个点至少与其中一个锚点源值不同，故目标一定在同一条平行直线上，沿其方向的标量坐标以非减方式耦合。反向：比例平移和沿平行线的同秩耦合在每个投影都是二次最优（投影后的横向位移只加常数，轴向按同一秩）；点质量则及于唯一边缘耦合。于是完整分类成立。

## 4. 多边缘重心：所有投影松弛的同型结论

给定 \(\mu_s\in\mathcal P_2\) 和正权 \(\alpha_s\)（和为一），令 \(B\) 为原二次重心最小值，\(B_E\) 为该投影下**重新独立最优化**的重心最小值，写 \(\Delta_{B,k}=B-(d/k)\mathbf E_E B_E\)。这是全部投影的下界差，不是要求存在一个公共投影重心的另一种切片目标。取任一原最优多边缘耦合，写 \(S=\sum_s\alpha_s X_s\) 和 \(H_s=\sum_{t\ne s}\alpha_t X_t\)；\(S\) 是原重心变量，且 \((S,X_s)\) 本身原二次最优，否则可把各双边耦合替换、压低重心目标。

对两独立副本，在投影 \(E\) 上仅交换第 \(s\) 个端点。多边缘成本是 \(\sum_s\alpha_s\|P_E X_s\|^2-\|P_ES\|^2\)，所以平均节省
\[
\alpha_s\,\mathbf E[-(X_s-X'_s)^\top P_E(H_s-H'_s)]_+
\]
（只在括号正才交换），给原最优耦合在该投影下的成本减 \(B_E\) 的下界。楔积
\((X_s-X_s')\wedge(H_s-H_s')=(X_s-X_s')\wedge(S-S')\)。故若 \(\Lambda_{\mathcal L(S)}>0\)，按 (6)–(7) 对 \((S,X_s)\) 得每个输入距离一个重心比例像的界：
\[
\inf_{\lambda\ge0,b}W_2^2(\mu_s,(\lambda\,\mathrm{Id}+b)_\#\mathcal L(S))
 \le \frac{(D_{\mu_s}D_{H_s})^{2(k+1)/(k+2)}}{2\Lambda_{\mathcal L(S)}}
           \left(\frac{\Delta_{B,k}}{\alpha_s c_k}\right)^{2/(k+2)},
\]
其中 \(D_{H_s}\) 指该随机变量支撑直径，可由 \(\sum_{t\ne s}\alpha_tD_{\mu_t}\) 上界。这里投影内部 \(k\ge2\) 不假定各两边输运可同时优化；只交换同一多边缘方案的一个端点。

若 \(\Delta_{B,k}=0\)，每对原联合支撑上的 \(s\) 差 \(A_s\) 与余项差 \(B_s\) 正向平行或至少一项零。于是若 \(A_s\ne0\)，则 \(S-S'=\alpha_s A_s+B_s\) 非零且同向；反推 \(S=S'\) 时各 \(A_s=0\)。对每个 \((S,X_s)\) 套用上节几何得：
* 若 \(S\) 非共线，全部输入均为同一个分布的非负比例平移像（比例零允许点质量）；
* 若 \(S\) 非点但共线，全部非点输入集中在平行直线上；
* 若 \(S\) 是点，则所有输入都是点质量。
反向在同一形状用共同 \(X\) 耦合各比例像、在平行直线上用共同秩耦合各标量分布。这样的多边缘方案每一对都已达双边最优，并且投影后仍然如此；多边缘平方成本可写成所有对成本的 \(\alpha_s\alpha_t\) 加权和，所以两处都同时最优，缺口为零。

## 5. 三点旋转见证：尖锐幂及漏检角度

取边长一、均质心居中的平面等边三角形 \(\mu\)，嵌入 \(\mathbb R^d\)，令 \(\nu_\theta\) 是在其平面旋转 \(0<\theta<\pi/3\) 的像。原最优耦合为顶点配自身旋转像：配对原内积逐行最大正是该对应点（与另外两个点角距更大），且均匀权可行。因此
\[
\inf_{\lambda\ge0,b}W_2^2(\nu_\theta,(\lambda\,\mathrm{Id}+b)_\#\mu)
=\frac13\sin^2\theta.
\]
质心迫最佳平移为零，所有正比例下同一匹配最优，最小化 \( (1+\lambda^2-2\lambda\cos\theta)/3\) 得 \(\lambda=\cos\theta\)。

对任意 \(k<d\)，\(\Delta_k=\Theta_{d,k}(\theta^{k+2})\)：
* 下界选任何一条边的两个配对点作一次交换，或直接用 (2) 与 (4)；原耦合给该边两个次序的抽中概率 \(2/9\)，夹角为 \(\theta\)，边长未变。
* 上界记 \(M\) 为顶点最大位移，\(M=O(\theta)\)。若所有原三条投影边长度都大于 \(2M\)，每个投影原点到自己旋转像比到其他像近，投影匹配没有缺口。随机 \(k\) 平面对一条单位边的投影长度 \(U\) 有上述 beta 密度，故 \(U\le2M\) 的概率是 \(O_{d,k}(\theta^k)\)。即便碰上此事件，缺口不超过自己对应匹配的成本 \(O(\theta^2)\)。相乘给上界。

因此 (1) 的平方距离指数 \(2/(k+2)\) 不能普遍增加。\(k=1\) 时还可给精确常数：三边的投影反序区间在半圆中各长 \(\theta\)、互不相交（边线角间距 \(\pi/3\)），命中时恰一对反序，总排序只交换此相邻对，投影差为该对的 \((2/3)[-(P_\theta A)\cdot(P_\theta B)]_+\)（此处投影方向变量独立于旋转角）。用 (5) 及三边长一得
\[
\Delta_1(\mu,\nu_\theta)=\frac{2}{\pi}(\sin\theta-\theta\cos\theta)
                 \sim\frac{2}{3\pi}\theta^3.
\]
对给定有限组没有初始投影并列的直线方向，可以取足够小但非零的旋转，使全部这些方向的最优匹配不变、这些采样方向都报告零缺口；无穷方向真实缺口仍正。随机 \(k\) 平面检测本例的单次概率是 \(\Theta_{d,k}(\theta^k)\)：上界同小投影事件，下界用 (3) 证明中的事件给某边严格交换改进。\(k=1\) 的概率精确为 \(3\theta/\pi\)。

## 6. 先行、可用工具和证明范围

- [Bang-Xian Han，Rigidity and Quantitative Stability of the Sliced Wasserstein Deficit](https://arxiv.org/abs/2605.25453) 已给绝对连续源的一维比例刚性，以及有连通正密度区域等条件的 Grassmann 刚性（定理 2.4）；其 SPK 方法在投影 Lipschitz、谱隙及切空间条件下给更强线性平方估计。本文不把经典缺口或连续刚性称为新。区别在**无密度的完整退化分类、尺度明确而可含原子的全局 \(2/(k+2)\) 界、旋转的尖锐性**，以及仅交换一个端点给重心的桥接。
- [Bonneel、Rabin、Peyré、Pfister，Sliced and Radon Wasserstein Barycenters of Measures](https://perso.liris.cnrs.fr/nbonneel/WassersteinSliced-JMIV.pdf) 已研究切片和 Radon 重心。本稿第 4 节比较的是“每个投影允许分别取自己的最优重心”的下界，不把独立投影解宣称可总拼成一份全维模型。
- **独立副产物** `t-tool-2026-planar-sliced.py`：输入平面原子与正权，按投影并列角分块，块内用确定的一维保序输运，再解析积分 \((x\cos\theta+y\sin\theta)^2\)；也可在给定原耦合时直接积其正的投影差。标准库，不是以方向网格做积分；角定位和运算为浮点，近并列不作区间认证。
- 作者复跑 `t-mathematics-2026-480-grassmann-sliced-deficit-check.py` 依赖上述单一工具（复制同目录为 `planar_sliced.py`，或在同进程依序执行两个文件）。64 项有理楔积回归恒等、8 个三角旋转解析对照、5 个不等质原子积分对照、21 个 Grassmann 核高分辨积分对照。解析连续结论不依赖采样；未独立核、未 Lean。
- 有界性或显式矩条件只用于稳定量化，定性分类只需二阶矩。不能把本结果理解为带有限方向保证、对不含足够几何维数的源仍有统一比例估计，或对 \(p\ne2\) 的结论。
