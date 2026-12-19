# 探微 #470：多速率稀有矩的 Gaussian–Poisson 似然，以及有限 MLE 的逃逸

状态：作者完整手证和标准库复跑；未独立复核、未 Lean 化，不宣称首次。对象换为固定有限支持的**统计抽样**，不是上一稿的确定性熵优化。可用 #469 的原子主尺度直接判定样本进入哪一统计档，也可完全独立给定概率。

## 1. 结果和直觉

大量出现的原子给高斯信息，但“很多次”的含义因原子不同而异；把已被更常见原子识别的方向扣掉，剩下识别方向只按本档样本量开方。零星出现的原子不应再做高斯：它们给同一个低维参数的 Poisson 似然。还有一个更微妙的区别：某原子出现概率趋零，仍可扩大模型的凸支撑，从而让有限样本的 MLE **存在**；但估计量在基本统计尺度上可以以正概率逃去无穷。存在性和紧性不是同一个判据。

固定 \(v_1,\ldots,v_m\in\mathbb R^d\) 仿射张成全空间。第 \(n\) 行模型为
\[
 p_{n,j}(\theta)=\frac{p_{n,j}e^{\theta\cdot v_j}}{\sum_i p_{n,i}e^{\theta\cdot v_i}},
 \qquad p_{n,j}>0,\quad \sum_jp_{n,j}=1 .
\]
在真参数 0 取**定长 \(n\)** 的独立抽样，计数 \(N_j\)，\(\lambda_{n,j}=np_{n,j}\)。稀有原子分为临界 \(C:\lambda_{n,j}\to\lambda_j\in(0,\infty)\) 和消失 \(D:\lambda_{n,j}\to0\)。其余丰度原子有分离层 \(K_0,\dots,K_s\)，满足
\[
 r_{0,n}=n,\qquad r_{\ell,n}\to\infty,\quad r_{\ell+1,n}/r_{\ell,n}\to0,\qquad
 \lambda_{n,j}/r_{\ell,n}\to\pi_j>0 \ (j\in K_\ell).
\]
\(K_0\) 必非空，且 \(\sum_{K_0}\pi_j=1\)。层数和原子数固定，允许某一层不新增识别方向。成比例的丰度层合并即可；也可用相应收敛子列，未假设任何具体幂率。

选 \(j_0\in K_0\)，置 \(a_j=v_j-v_{j_0}\)。令 \(W_\ell=\operatorname{span}\{a_j:j\in K_0\cup\cdots\cup K_\ell\}\)，\(U_\ell=W_\ell\ominus W_{\ell-1}\)（\(W_{-1}=0\)），\(V=W_s^\perp\)。记 \(P_\ell,P_V\) 为相应投影，\(b_j=P_V a_j\)，参数局部化为
\[
 \theta_n(u,w)=\sum_\ell u_\ell/\sqrt{r_{\ell,n}}+w,\qquad u_\ell\in U_\ell,\quad w\in V.
\]
定义 \(I_0=\operatorname{Cov}_{j\sim\pi,K_0}(P_0a_j)\)；\(\ell>0\) 时 \(I_\ell=\sum_{j\in K_\ell}\pi_j(P_\ell a_j)(P_\ell a_j)^\mathsf T\)。它们在各自非零 \(U_\ell\) 上正定。则在每个紧参数集上一致，在分布意义下，对数似然比趋于
\[
 \boxed{\ 
 \sum_\ell[\langle u_\ell,Z_\ell\rangle-\tfrac12\langle u_\ell,I_\ell u_\ell\rangle]
   +\sum_{j\in C}[M_j\langle w,b_j\rangle-\lambda_j(e^{\langle w,b_j\rangle}-1)]
 \ },
\]
其中 \(Z_\ell\sim N(0,I_\ell)\)、\(M_j\sim\mathrm{Pois}(\lambda_j)\) **全部独立**。这使用的是多项式分配（定长样本），不是独立 Poisson 采样。固定局部替代参数下，相应极限为 \(Z_\ell\sim N(I_\ell u_\ell,I_\ell)\) 和 \(M_j\sim\mathrm{Pois}(\lambda_j e^{w\cdot b_j})\)。不宣称参数集增长时的统一 Le Cam 距离界。

## 2. 似然展开证明

在一个固定紧集写 \(s_j=\theta_n(u,w)\cdot a_j\)。若 \(j\in K_\ell\)，则 \(w\cdot a_j=0\) 且所有 \(U_k,\ k>\ell\) 对它正交；故 \(s_j=O(r_{\ell,n}^{-1/2})\)，并一致有 \(\sqrt{r_{\ell,n}}s_j\to u_\ell\cdot P_\ell a_j\)。在临界/消失原子上 \(s_j\to w\cdot b_j\) 且一致有界。设 \(A_n=\sum_j p_{n,j}(e^{s_j}-1)\)。第 0 层给 \(O(n^{-1/2})\)，慢丰度层总量为 \(O(\sqrt{r_{\ell,n}}/n)=o(n^{-1/2})\)，临界和消失原子 \(O(1/n)\)。于是
\[
 \sqrt n A_n\ \to\ \sum_{K_0}\pi_j\,u_0\cdot P_0a_j
\]
在紧集一致。展开 \(\log(1+A_n)=A_n-A_n^2/2+O(|A_n|^3)\)，丰度层再对 \(e^{s_j}\) 展开到二次，余项 \(\sum_{K_\ell}\lambda_{n,j}|s_j|^3=O(r_{\ell,n}^{-1/2})\)；临界层保留整个指数，消失层整体 \(o(1)\)。从 \(\sum N_j s_j\) 中扣出丰度层的确定一阶项，定义统计量
\[
 Z_{\ell,n}=\frac1{\sqrt{r_{\ell,n}}}
       \sum_{j\in K_\ell}(N_j-\lambda_{n,j})P_\ell a_j.
\]
该统计量捕捉全部丰度随机项：来自其它更早参数方向的影响小 \(O_P(\sqrt{r_{\ell,n}/r_{k,n}})\) 对 \(k<\ell\)，因为 \(\operatorname{Var}(N_j)\le\lambda_{n,j}\)；临界计数有限紧，消失计数全零 w.h.p.。定长抽样的归一化平方项仅在第 0 层留下协方差扣项；其它层是未中心化的二阶矩 \(I_\ell\)。

再用多项分布特征函数 \((\sum p_{n,j}e^{it_j})^n\)，对丰度原子取 \(t_j\) 为对应线性测试除以 \(\sqrt{r_{\ell,n}}\)，临界原子取固定测试角，再扣丰度中心一阶项。完全相同的对数展开给联合特征指数：丰度层各自的负二次形之和，加 \(\sum_{C}\lambda_j(e^{it_j}-1)\)。这里没有混合交叉项，故极限独立。有限个随机线性系数的联合收敛加上上述紧集一致余量，给整个似然过程在紧集的一致分布收敛。\(I_0\) 正定来自 \(K_0\) 包含参考原子 \(a_{j_0}=0\)、其差张成 \(U_0\)；其余 \(I_\ell\) 正定来自第 \(\ell\) 层投影张成 \(U_\ell\)。固定替代参数下，用极限似然比倾斜即可：有限样本非负似然比期望为 1，极限期望仍为 1，分布收敛因而保证一致可积，独立高斯及 Poisson 分别被相应指数倾斜。

## 3. 有限 MLE、局部紧性与逃逸是三个不同事件

记在 \(V\) 内的闭有限生成锥
\[
 {\cal C}_{\rm all}=\operatorname{cone}\{b_j:j\in C\cup D\},\qquad
 {\cal C}_{\rm crit}=\operatorname{cone}\{b_j:j\in C\},\qquad
 T_M=\sum_{C}M_j b_j .
\]
第一个锥张成 \(V\)（全 \(v_j\) 仿射张成），以下内部均在 \(V\)；零维空间的内部按其自身理解。丰度原子全部出现 w.h.p.，消失原子都不出现 w.h.p.。有限样本常规 MLE 存在当且仅当经验矩落在全凸支撑内部：若在边界，沿某个暴露面法向似然严格增却达不到有限极大值；若在内，任一单位方向有一致正的支持函数间隙，故负对数似然强制且严格凸。经验矩的正权原子集落在某个真面上，当且仅当暴露该面的法向可在 \(V\) 内选到（它需在所有丰度点上相等），并且该法向在所有 \(b_j\) 上非正而对已见原子之和为 0。因此
\[
 \Pr(\text{常规有限 MLE 存在})\longrightarrow
         \Pr\{T_M\in\operatorname{int}{\cal C}_{\rm all}\}.
\]
该式包含**从未被抽到**的消失原子，因为它们属于模型凸支撑，并非样本列表。

若临界投影张成 \(V\)，还可按临界构型 \(M=m\) 精细分类（在有限样本以 \(N_C=m\) 条件，概率有正极限；兼取所有丰度已见、所有消失未见并不改变极限）：

1. \(T_m\in\operatorname{int}{\cal C}_{\rm crit}\)：有限 MLE 条件概率趋 1，且在上述多尺度坐标中的估计量分布趋于
\[
  \big((I_\ell^{-1}Z_\ell)_\ell,\ \widehat w(m)\big),\qquad
  \sum_{C}\lambda_j e^{\widehat w\cdot b_j}b_j=T_m .
\]
2. \(T_m\in\operatorname{int}{\cal C}_{\rm all}\setminus\operatorname{int}{\cal C}_{\rm crit}\)：全模型的有限 MLE 条件概率仍趋 1，但它在多尺度坐标下逃离**每个紧集**。本稿不声称这个分支的全方向和速度可不看消失原子算出。
3. \(T_m\notin\operatorname{int}{\cal C}_{\rm all}\)：常规有限 MLE 条件概率趋 0。

证明前两条不只凭点态似然收敛。给定 \(m\)，丰度联合分布仍趋独立高斯：用联合收敛及计数格点单点事件（以半径小于 \(1/2\) 的开盒分隔），其分母趋正。在第 1 类，临界似然的负函数严格凸且强制：\(T_m\) 可写成对所有 \(b_j\) 同时严格正的组合（先减充分小的全列和）；从 \(\sum_j(\lambda_je^{w\cdot b_j}-c_j w\cdot b_j)\) 的逐项强制性及张成性即得。高斯部分也强制。于是紧集一致收敛、唯一极大点和凹性给局部化：取大球令球面极大值严格小于球内最优，有限样本函数也有该性质，在球外任何更好的值沿线段将使球面反超，矛盾。可在条件的联合分布表示中作几乎必然耦合再用此论证，得到分布收敛。第 2 类 \(T_m\) 在临界锥边界，有非零法向 \(d\) 对所有 \(b_j\le0\)、对 \(T_m\) 等于0，且由张成有一项严格负。极限函数沿 \(w\mapsto w+d\) 严格上升，在每个紧集有正的统一增益（此差不依赖高斯坐标）。有限样本在相应两个紧集上的一致逼近，排除 MLE 落在任一紧集。第 3 类由凸支撑条件。若临界投影不张成 \(V\)，似然和有限存在概率的主定理仍成立；不按上述第二、三层细化所有不可识别方向。

## 4. 两个可直接验算的例子

* **消失原子挽救存在性、却不能挽救紧性。** 一维统计 \((0,+1,-1)\)，真概率 \((1-(\lambda+\delta_n)/n,\lambda/n,\delta_n/n)\)，\(\delta_n=n^{-\beta}\), \(\lambda,\beta>0\)。几乎总见到 0，−1 几乎总不见；常规有限 MLE 的精确概率仍为 \(1-(\lambda/n)^n-(\delta_n/n)^n\to1\)。在 \(N_+=N_-=0\)（趋概率 \(e^{-\lambda}\)），有限解恰为 \(\widehat\theta=\tfrac12\ln(\delta_n/\lambda)=-(\beta/2)\ln n-\tfrac12\ln\lambda\)，逃向负无穷。该条件中 \(T_M=0\) 在全锥 \(\mathbb R\) 内部，却在临界锥 \([0,\infty)\) 的边界。若模型真的删除 −1， ಇದೇ样本的有限 MLE 根本不存在。对固定 \(N_+=k>0,N_-=0\) 则 \(\widehat\theta\to\ln(k/\lambda)\)。所以有限 MLE 概率趋 1 甚至不能保证局部估计量紧。
* **真正三个统计速度**：令 \(a_j=(0,0,0),(1,0,0),(1,1,0),(2,0,1),(0,0,-1)\)，四个非基准原子的真概率分别 \(0.3,\ 2/\sqrt n,\ \lambda_+/n,\ \lambda_-/n\)。有 \(\sqrt n\) 和 \(n^{1/4}\) 两个互独立的高斯方向，信息分别 \(0.21,2\)，第三坐标保留两个有符号 Poisson 计数。若两临界强度都正，全临界锥为整条直线；其估计 \(w\) 满足 \(\lambda_+e^w-\lambda_-e^{-w}=M_+-M_-\)，即
\(e^w=[c+\sqrt{c^2+4\lambda_+\lambda_-}]/(2\lambda_+)\)，\(c=M_+-M_-\)。即使较少见原子在第一方向也有分量，层间有相关统计值，重标定的结论仍是互独立，不能用按原子标签逐列分类替代方向过滤。

附一条可用的几何概率：三角形一个顶点为丰度支持，其余两极端点的临界强度为 \(x,y\)，一个真内点的临界强度为 \(\lambda\)，则常规 MLE 的极限存在概率为 \(1-e^{-\lambda}(e^{-x}+e^{-y}-e^{-(x+y)})\)。有内点即足够；无内点则须两极端均出现。该式不依赖内点的精确位置。

## 5. 对照与复跑说明

凸支撑判据的已有一般理论参见 [Geyer，Likelihood Inference in Exponential Families and Directions of Recession](https://arxiv.org/abs/0901.0455)；似然比实验的标准框架见 [van der Vaart，Limits of Experiments](https://www.cambridge.org/core/books/abs/asymptotic-statistics/limits-of-experiments/3DCF37272E376213D53F0CABB3EB9CC5)。将多项稀有计数近似为 Poisson 本身是经典现象；也可对照研究混合频数的 [Martingale limit theorems of divisible statistics in a multinomial scheme with mixed frequencies](https://www.sciencedirect.com/science/article/pii/S0167715211000903)。本稿的可独立主张是按原子张成的**识别方向**和丰度做多尺度似然分解，以及将“存在锥”与“紧性锥”分开用来判定估计和逃逸；未穷尽先行文献。固定有限原子，不推广到原子数增长的高维多项模型，不宣称统一推断或风险界。

同前缀 check.py 用标准库：112 个精确有限 \(n\) 似然与混合公式比较、28 个联合特征函数、32 个直接解三维矩方程的有限 \(n\) MLE 比较、16 个精确占据/逃逸检查。三角形例的极限常规 MLE 概率 \(0.537144803728\ldots\)，一维消失原子例的逃逸概率 \(0.246596963942\ldots\)。数值不是定理证明。
