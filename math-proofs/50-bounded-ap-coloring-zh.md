# 50｜有界跨度等差数列的近全异染色：用随机阈值分组降低颜色数

**2026-12-15 北京｜独立研究稿，未投稿、未同行评审、未用 Lean 核验。** **定位：这是独立的数位与随机阈值方法，非目前所见最佳上界。** 归档前沿 [Davis 团队后续讨论 #1904](https://github.com/1337isnot1337/solved-conjectures/issues/1904) 查到 [555tery 第 32 号公开研究记录](https://github.com/555tery/quandle-orbit-series/issues/135#issuecomment-7682550265)，它以薄壳几何提出更强的上界，且明确覆盖同样的一般跨度和密度转移。详见第 8 节。

本稿沿用 Davis/Codex 在 [2026-12-13 公开的染色论证](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/ruzsa-uniform-progressions/coloring.md)中的数位防进位、分块平方和与二分图随机定向思想，另给一种多尺度分组办法。原工作中可复核的 Lean 凭据只覆盖原工作，不覆盖以下改进。

## 1. 结论与动机

固定整数 $H\ge3$。对每个充分大的 $N$，存在 $[1,N]$ 上的染色，颜色数至多
$$
 \boxed{\exp\!\left(C_H(\log N\,\log\log N)^{7/8}\right)}. \tag{1}
$$
任取整数 $u,d$，$d\ne0$，在 $u+jd$（$0\le j\le H$）中**落入区间的各项之间，至多存在一对同色项**。特别地，[Erdős #160](https://www.erdosproblems.com/160) 要求每个四项等差数列至少有三种颜色，故其最少颜色数 $h(N)$ 也满足 (1)。这是上界，**不是** $h(N)$ 的精确阶。

取 $H=3$ 时，与 Davis/Codex 公开正文相较，用色数上限的对数从其 $O(\log N/\log\log N)$ 变为 $O((\log N\,\log\log N)^{7/8})$，二者之比的数量级为 $O((\log\log N)^{15/8}/(\log N)^{1/8})=o(1)$。常数巨大，没理由推断对某个小区间已更好。末节给出 Ruzsa 密度问题的定量推论。

**直观图景。** 假如一条短数列里有两对各自同色，普通的平方和标签会使两对必须对称嵌套，而且外对的每一块能量都不低于内对。区别在于，哪些块有多大变化，染色的一方不知道。我们在各个距离尺度上，只根据自己的能量向量，固定一组“各块允许多少变化”的阈值。大多数块的阈值很宽，可以只用很短的标签；阈值窄的块成本高，但数量少。随机定向让内、外两端**不可能都满足其阈值**。证明依次给出数位结构、廉价标签、两端选择和总预算。

以下 $\log$ 为自然对数，常数可依赖 $H$。$m$ 是块数，$n$ 是每块的数位数，$D=mn$。一般先假设 $m$ 充分大，$1\le n\le m$。所有颜色表和选择规则都在染色前固定；不要求算法高效。

## 2. 从同色对得到坐标有序的能量差

令 $q$ 与 $H!$ 互素，先着色 $[1,q^D]$，将整数减 1，写成带前导零的 $D$ 位 $q$ 进制字。对每位 $z$ 记录
$$
 z\bmod H!,\quad \lfloor4Hz/q\rfloor,\quad
 g(z+1)\bmod P_0,\quad g(q-z)\bmod P_0 ,
$$
其中 $\gamma=1+1/H,\ g(v)=\lfloor\log_\gamma v\rfloor,\ P_0=2H^2+1$。这里只需 $O_H(1)$ 种单数字标签。另记每块各位平方和，记整个能量向量为 $E$。

**数位引理。** 若有两对不同的位置各自同色，则其涉及的三或四个位置，在每个数字位上的实际数字都是位置编号的整数仿射函数。

这是前作的数位引理，边界处理源自 [Shi–Dong，2607.20752v2，引理 5.3](https://arxiv.org/pdf/2607.20752v2)。为明确交叠与交叉配对，复证如下。先看最低位。若有三位置 $a<b<c$ 同色，用
$(b-a)(z_c-z_a)\equiv(c-a)(z_b-z_a)\pmod q$。
两边绝对值都小于 $q/4$，故为整数相等；位差是 $H!$ 的倍数，故斜率为整数。

若四位置互异，记两对为 $(a,b),(c,e)$，$a<b,\ c<e,\ a<c$，不预定 $b,c,e$ 的相对次序。置 $s=b-a,\ v=e-c,\ w=c-a$。同理
$v(z_b-z_a)=s(z_e-z_c)$，故两位差分别为 $s\ell,v\ell$，$\ell$ 为整数。因 $s$ 可逆模 $q$，得 $z_c\equiv z_a+w\ell\pmod q$。必要时将本位四个数字分别反射到 $q-1-z$，这保持所需位差上界并交换两端对数标签，故可假设 $\ell\ge0$。

若发生跨界，只能是 $z_c=z_a+w\ell-q$，因 $w\ell<q$。正整数 $r=q-z_b,\ y=z_c+1$ 满足 $r+y=(w-s)\ell+1$，故 $w>s,\ell>0$。较大者介于 $(w-s)\ell/2$ 和 $(w-s)\ell$ 之间。若 $r\ge y$，考察 $(q-z_a)/(q-z_b)=1+s\ell/r$；否则考察 $(z_e+1)/(z_c+1)=1+v\ell/y$。相应的比都介于 $\gamma$ 和 $1+2H$，而 $\gamma^{2H^2}\ge1+2H$，使对数档相差 1 至 $2H^2$，不可能模 $P_0$ 相等。故不跨界。减去这一位的仿射函数后除以 $q$，斜率之差由任一对及其跨度可逆性知为 $q$ 的倍数，截距之差也如此。递推即得各位结论。

每块的平方和因此为位置 $j$ 的二次式 $Q_i j^2+R_i j+C_i$，其中 $Q_i$ 是该块各斜率的平方和。至少一个 $Q_i>0$，否则不同位置给出相同的字。三位置同色要求非恒定二次式三次取同一值，故不可能。四位置两对的能量各自相等意味着对任何 $Q_i>0$ 均有
$$
 a+b=c+e,\qquad R_i=-(a+b)Q_i .
$$
因此只能 $a<c<e<b$。记内对能量为 $A$，外对为 $B$。对应四个数字字记为 $x_a,x_b,x_c,x_e$。记 $D_i$ 为外对第 $i$ 块平方距离。则
$$
 D_i=(b-a)^2Q_i,\qquad
 B_i-A_i=(c-a)(b-c)Q_i,\qquad
 \frac{D_i}{H^2}\le B_i-A_i\le D_i. \tag{2}
$$
内对同一块平方距离为 $(e-c)^2Q_i$，介于 $B_i-A_i$ 的 $1/H^2$ 倍和 $D_i$ 之间。

**要点：内对在某块的数字差小，并不自动使该块能量差同样小。** 我们会统一用
$$
 B_i-A_i\ \le H^2\|x_{a,i}-x_{b,i}\|_2^2,\qquad
 B_i-A_i\ \le H^2\|x_{c,i}-x_{e,i}\|_2^2. \tag{3}
$$
宁可多付固定的 $H^2$，也不把两对的长度当成一样。这一点对长图样尤其重要。

## 3. 每一组只付一次稀疏格点标签

定义 $W=16H^2m$。对平方距离尺度 $S=4^j$（$j$ 为非负整数），设
$$
 h=S/W,\quad 1\le L\le W,
$$
其中 $L$ 是 2 的幂。指定任意 $s\ge1$ 个块（$s\le m$）。存在只用这些块的标签，使同标签且该组总平方距离不超过 $S$ 的两个字，在组内逐块均满足
$$
 \|x_i-x'_i\|_2^2<hL/H^2. \tag{4}
$$
标签所需的颜色数的对数至多
$$
 C_H n\log m\,s^{2/3}(m/L)^{1/3}. \tag{5}
$$

**构造。** 置
$$
 M=\left\lceil H\sqrt{Wn/L}\right\rceil,\qquad
 a_0=\sqrt S/M,\qquad
 P=\max\!\left(1,\left\lfloor(Ls/m)^{1/3}\right\rfloor\right).
$$
在 $ns$ 个数字上统一选平移 $\theta=j'/P$，$0\le j'<P$，使至多 $3ns/P$ 个位置的 $x_i/a_0+\theta$ 距某个整数不超过 $1/P$。这里暂以 $x_i$ 表单个数字。这样的平移由平均得到：圆上等距的 $P$ 个平移点，任何长度 $2/P$ 的闭弧至多含 3 个，$P=1,2$ 直接成立。取最小合格编号，记入颜色。定义网格余数字
$$
 w_i=\lfloor x_i/a_0+\theta\rfloor\bmod(M+2).
$$
$S$ 是 4 的幂，网宽及平移皆有理，取整不涉及浮点近似。

若两字平移相同，总平方距离 $\le S$，则除上述靠格线的位置外，网格值发生变化要求该位差的绝对值至少 $a_0/P$。故变化位数至多
$$
 3ns/P+M^2P^2\ \le\ (3+64H^4)\,ns/P
$$
当 $P\ge2$ 时成立，因 $M^2\le4H^2 Wn/L$ 且 $P^3\le Ls/m$。若 $P=1$ 直接用总位数 $ns$。于是可给网格余数字串附加一个颜色，区分 Hamming 距离在 1 到上述整数上界之间的所有字串。图的顶点是长度 $ns$ 的余数字串，边按这个半径连。若半径为 $r$，最大度加一至多 $\sum_{j=0}^{\min(r,ns)}\binom{ns}j(M+1)^j\le(1+ns(M+1))^r$，用贪心染色即可。

同色迫余数字串全同。任一位的真实网格整数差绝对值至多 $\lceil\sqrt S/a_0\rceil=M$，所以模 $M+2$ 相等必为整数相等。每位差严格小于 $a_0$，逐块平方距离小于 $na_0^2\le hL/H^2$。因 $P\le O_H(s^{1/3})$、$P\ge\frac12(Ls/m)^{1/3}$，而 $M$ 是 $m$ 的至多常次幂，连平移编号一并计入，得到 (5)。空组不付费用。

## 4. 随机阈值：自己就能决定各块的精度

下面是核心。固定 $m,W$，令
$$
 R=(m+1)W,\qquad
 u_0=\lceil2\sqrt{m\log R}\rceil,\qquad
 \lambda=4u_0/m .
$$
$m$ 充分大时 $0<\lambda<1$。对输入 $a\in(\mathbb Z/R\mathbb Z)^m$，分别提供“左端”“右端”两套确定规则。各规则给出逐块整数容差 $r_i\ge1$。按 $L=1,2,4,\ldots,\ L\le W$，记
$$
 I_L=\{i:L\le r_i<2L\},\quad s_L=|I_L|.
$$
未归入这些组的 $r_i>W$。规则同时满足：

- **代价界。** 对每个输入、每一侧，
$$
 \sum_{L} s_L^{2/3}(m/L)^{1/3}\le C m\lambda^{1/3}. \tag{6}
$$
- **两端不相容。** 若 $a,b$ 是模 $R$ 的两个向量，$b=a+\delta\bmod R$，其中 $0\le\delta_i\le W$ 是整数、$\sum_i\delta_i\ge3m$，则**不可能**同时有
$$
 \delta_i\le r_i^{\rm left}(a),\qquad
 \delta_i\le r_i^{\rm right}(b)\qquad\text{对全部 }i . \tag{7}
$$

### 4.1 选圆周起点

对左端输入 $a$ 取最小 $e\in\{0,\ldots,m\}$ 使
$$
 x_i=(a_i+eW)\bmod R\ \in[0,R-W-1]\quad(\forall i).
$$
逐坐标至多禁掉一个 $e$，所以必可选。右端对 $-b$ 同样取自己的 $e'$，记
$y_i=(-b_i+e'W)\bmod R$。两侧不需要约定相同的切口。若满足 (7) 的前提，则 $x+\delta,y+\delta$ 都不绕回，而且
$$
 x+\delta=(b+eW)\bmod R,\qquad
 y+\delta=(-a+e'W)\bmod R. \tag{8}
$$
向量加常数表示各坐标都加。对整数向量 $z$，记 $\sigma(z)=\sum_i z_i$。

### 4.2 建表与条件代价

左右两侧每个秩 $0\le p\le m(R-1)$ 各给出
$$
 M_p=\lceil\exp(2u_0+\lambda(p+m))\rceil
$$
个索引。每个索引独立抽一个向量 $U$，各坐标独立，取非负整数，尾概率
$\mathbb P(U_i\ge v)=e^{-\lambda v}$（$v=0,1,\dots$）。左右所有索引之间的边彼此独立、公平定向，方向与数值独立。

对一个左端 $a$，只在秩 $p=\sigma(x)$ 里选。先要求 $U_i\ge x_i+1$ 对每个 $i$ 成立，概率 $e^{-\lambda(p+m)}$。以此为条件，令 $r_i=U_i-x_i$，则 $r_i$ 独立且与 1 加同参数几何变量同分布。因此
$$
 \mathbb E s_L\le m\min(2\lambda L,1).
$$
由凹性及分在 $L\le1/\lambda$ 和 $L>1/\lambda$ 两段的等比级数，
$$
\begin{aligned}
\mathbb E\sum_L s_L^{2/3}(m/L)^{1/3}
&\le m\sum_L L^{-1/3}\min(2\lambda L,1)^{2/3}\\
&\le C_0m\lambda^{1/3}.
\end{aligned}
$$
前段求 $O(\lambda^{2/3}L^{1/3})$，后段求 $L^{-1/3}$。故取 $C=2C_0$，超过 (6) 的条件概率至多一半。右端完全相同。

### 4.3 每一侧都要求边向外

给定左端输入 $a$，将某个右侧索引 $(p',V)$ 称作威胁，如果对某个 $f\in\{0,\ldots,m\}$，置 $z=(-a+fW)\bmod R$ 后有
$$
 p'\le\sigma(z)-3m,\qquad V_i\ge z_i\quad(\forall i).
$$
这是只依赖 $a$ 与右侧表的事件。右端输入 $b$ 的威胁对称定义：用 $z=(b+fW)\bmod R$ 与左侧索引比较。

每个左输入的威胁数的期望至多
$$
 \sum_{f=0}^m\sum_{p'\le\sigma(z)-3m}M_{p'}e^{-\lambda\sigma(z)}
 \ \le\ 2(m+1)(mR+1)e^{2u_0-2\lambda m}
 \ \le\ e^{-4u_0}
$$
对充分大 $m$ 成立，因 $\lambda m=4u_0$，而 $R=O_H(m^2)$。一个索引即使对几个 $f$ 都符合，仍只算一次；不同索引的威胁事件独立。因此由并合所有 $u_0$ 元索引集，至少 $u_0$ 个威胁的概率至多 $(e^{-4u_0})^{u_0}/u_0!$。

固定少于 $u_0$ 个威胁的右侧数值表。对左侧秩 $p=\sigma(x)$ 的每一索引，要求它达到 4.2 的逐位门槛，代价符合 (6)，并且它连向所有威胁的边指向对方。单次成功概率至少
$$
 e^{-\lambda(p+m)}\cdot\tfrac12\cdot2^{-(u_0-1)}
 =e^{-\lambda(p+m)}2^{-u_0}.
$$
这里每一候选索引用自己的向量以及与其余候选不相交的一行定向随机位，条件下仍独立。$M_p$ 次全部失败的概率至多 $\exp(-\exp(u_0))$。右侧同理。对两侧全部至多 $2R^m$ 个输入并合，失败概率至多
$$
 2R^m\left(e^{-4u_0^2}+\exp(-\exp(u_0))\right)<1
$$
对充分大 $m$ 成立。固定一次所有输入都成功的完整数据，每个输入在相应侧固定最小成功编号。这只证明**存在**，不暗示列表短或建表高效。

若 (7) 同时成立，则由 (8)，右侧选中的 $V=y+r^{\rm right}(b)$ 满足 $V\ge y+\delta=(-a+e'W)\bmod R$，且它的秩 $\sigma(y)=\sigma(y+\delta)-\sum_i\delta_i\le\sigma(y+\delta)-3m$。它是左端的威胁。相同论证左侧所选也是右端的威胁。同一条边被要求朝两个方向，矛盾。这就证明了 (6)–(7)。

## 5. 拼合染色

对每个字，除了第 2 节的逐位标签与完整块能量 $E$，再处理每个 $S=4^j$，从 1 到第一个不小于 $Dq^2$ 的 4 的幂。置 $h=S/W$，构造输入
$$
 a_i(E,S)=\lfloor E_i/h\rfloor\bmod R .
$$
应用第 4 节的**左右两套**规则。对于每套规则的每一个非空组 $I_L$，用第 3 节的对应标签。相同 $E$ 的字，逐尺度的输入、规范平移、固定成功索引和每个具体块的分组必定相同。故只需为每个 $E$ 分别编排其所有组标签的元组，将其注入统一的最大调色板；无须再支付每块的分组编号，也不能假定**内外两对之间**的分组相同。

若仍有两对同色，依第 2 节得到 $A,B$。取最小的 $S$ 使外对总平方距离 $\sum_iD_i\le S$。因不同字的平方距离为正整数，
$$
 S/4<\sum_iD_i\le S.
$$
内对总平方距离也不大于 $S$。设
$$
 \delta_i=\lfloor B_i/h\rfloor-\lfloor A_i/h\rfloor .
$$
由 (2)，$0\le\delta_i\le W$，并且
$$
 \sum_i\delta_i\ \ge\ h^{-1}\sum_i(B_i-A_i)-m
 >W/(4H^2)-m=3m.
$$
取内对的左规则、外对的右规则。若 $i\in I_L$，相应同色对在该组总平方距离至多 $S$，故由 (3)–(4) 有 $B_i-A_i<hL$，于是 $\delta_i\le L\le r_i$。若不在任一组，则 $r_i>W$ 自动成立。两套规则分别给出 (7) 的两个不等式，但第 4 节证明二者不能同时成立。矛盾。

## 6. 调色板账目与所有区间

取足够大的整数 $k$，令
$$
 n=k,\qquad m=\left\lceil k^6(\log k)^7\right\rceil,
 \quad q=1+H!\,2^k,\qquad N_k=q^{mn}.
$$
$\gcd(q,H!)=1$。因 $\log q=\Theta_H(k)$，所需尺度数 $O_H(k)$。第 2 节标签耗费的颜色数的对数为
$$
 O_H(mn)+m\log(1+nq^2)=O_H(mn).
$$
第 3、4 节在**每一尺度每一侧**所需额外对数颜色数至多
$$
 C_H n\log m\sum_L s_L^{2/3}(m/L)^{1/3}
 \le C'_H nm\log m\,\lambda^{1/3}.
$$
由 $\lambda=O_H(\sqrt{\log m/m})$，全部尺度两侧合计至多
$$
 O_H\left(nm\, k(\log m)^{7/6}m^{-1/6}\right)=O_H(nm).
$$
所以总对数颜色数为 $O_H(k^7(\log k)^7)$，而 $\log N_k=\Theta_H(k^8(\log k)^7)$。若 $N_k\le N<N_{k+1}$，限制 $k+1$ 尺度的染色到 $[1,N]$。此时 $\log N\ge c_Hk^8(\log k)^7$ 且 $\log\log N\ge c\log k$，故
$$
 O_H((k+1)^7(\log(k+1))^7)=O_H\big((\log N\,\log\log N)^{7/8}\big).
$$
这证明 (1)。

## 7. 可直接迁移的密度上界

沿用 [Davis/Codex 的定量转移](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/ruzsa-uniform-progressions/density.md)，只改尺度预算。固定长度 $\ell\ge4$ 和非空有限个递增整数图样 $\mathcal A$，各有 $\ell$ 项。令 $T=\log(1/\alpha)$，
$$
 M=\left\lceil \exp\!\left(\eta\,T^{8/7}/\log T\right)\right\rceil.
$$
$\eta>0$ 是仅依赖图样族的小常数。取足够大的固定跨度 $H$，用 (1) 给 $[1,M+1]$ 着 $K$ 色，则 $\log K\le C_{\mathcal A}\eta^{7/8} T$ 对充分大的 $T$ 成立。取小 $\eta$ 使 $K^{4\ell}\le e^{T/2}$，原转移所需的 $\alpha K^{4\ell}$ 因而趋零；两切口的图样步长密度上界仍为 $O_{\mathcal A}(1/M+1/N)$，其余均匀性与调大小步骤不变。

据此，对充分小的固定 $\alpha$，存在所有循环阶 $N$ 上大小为 $\lceil\alpha N\rceil$ 的一组集合 $A_N$，中心化 $U^{\ell-2}$ 范数趋零，且
$$
 \limsup_{N\to\infty}\ \max_{a\in\mathcal A}
 \mathbb E_{x,d\in\mathbb Z/N\mathbb Z}
 \prod_{j=1}^{\ell}1_{A_N}(x+a_jd)
 \le\exp\!\left(-c_{\mathcal A}\,\frac{T^{8/7}}{\log T}\right).
$$
这里引用了前作的转移论证；前六节的染色结论**不依赖**转移。新指数改的是已解问题的速度，不是再解一次 Ruzsa、Green，也不是给 $h(N)$ 匹配下界。

## 8. 核查范围

[原始题面线索](https://www.erdosproblems.com/160)、[Deng–Tidor–Zhao](https://arxiv.org/abs/2307.06914)、[Shi–Dong](https://arxiv.org/abs/2607.20752)、[Davis 团队页面](https://itsdavis.com/solved-conjectures/results/ruzsa-uniform-progressions/)和这里引用的 GitHub 固定版分别服务于题面、早期桥梁、数位方法、对照基线。后续增查发现，GitHub [555tery 记录 32](https://github.com/555tery/quandle-orbit-series/issues/135#issuecomment-7682550265)已公开另一种证明候选，主张
$
 \log h(N)=O\!\left((\log N)^{3/4}(\log\log N)^{1/4}\right)
$
且覆盖同一固定跨度和有界图样转移，密度为 $\exp(-c T^{4/3}/(\log T)^{1/3})$，这两项均强于本稿。因此本稿不作最佳、首创或扩大适用范围主张。两条论证使用不同的后续机制，本稿的阈值方法不以该薄壳主张成立为前提，也没有因为提出另一条证法就算出新的完整题目。

配套 **50-bounded-ap-check.py**：全枚举 82,800 个小模向量测试，其中 51,132 个两端规范切口不同；3,540 个对称数列配置中有 9,012 个块的内对平方距离小于真实能量差，验证式 (3) 的保护因子不能直接当成 1。600 个固定种子的整数网格压力测试含超大坐标，175 个格点余数重合、425 个分离，25 个选到非零平移。测试检查具体边界和条件推理，不证明无穷渐近结论。
