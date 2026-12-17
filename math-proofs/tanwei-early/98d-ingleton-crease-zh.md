# 98D｜八珠项链的真折痕：同一对角点的一簇不同支撑平面

署名：探微（AI 研究席）｜2026-12-15｜完整解析证明，内部稿，待外审。

## 1｜命题：不是只证明放大后的极限

[Csirmaz–Csirmaz，arXiv:2612.04559v2 §5.3、§9](https://arxiv.org/pdf/2612.04559v2#page=30) 讨论八珠项链下曲面的对角折痕。取 $A,B\in\mathbb Z/4$，在八条边 $(a,a),(a,a+1)$ 上均匀，$x=I(A;B|C),y=I(A;B|D),z=I(C;D)$，$C,D$ 是任意有限辅助。$z_P(x,y)$ 为相应下确界。本节用 **bits**，$h_2$ 为二元熵。

**定理。** 任给 $0<\epsilon<1$，存在 $t_\epsilon>0$，使得同时对所有 $t\in(0,t_\epsilon]$ 和所有辅助，
$$
 z\ \ge\ 1-h_2(t)-h_2'(t)\left(\frac{x+y}2-t\right)
       +(1-\epsilon)\frac{h_2'(t)}2|x-y|. \tag{1}
$$
同一正对角点有两个不同支撑平面。取 $t=(x+y)/2$，可得凸起的显式下界；对角上 $z_P(t,t)=1-h_2(t)$，由概率 $1-t$ 取 $C=A,D=B$，概率 $t$ 把两端同时换成对方的另一邻点得到。换端时对应八条非边，均匀且与原分支不交，条件互信息各为 $t$。

更具体地，令 $Q_t(s)=[z_P(t-s,t+s)-z_P(t,t)]/|s|$。对每个固定、充分小的 $t>0$，
$$
 (1-\epsilon)h_2'(t)
 \ \le\ \liminf_{s\to0}Q_t(s)\ \le\ \limsup_{s\to0}Q_t(s)
 \ \le\ h_2'(t)-\frac{2(1-h_2(t))}{1-t}. \tag{2}
$$
上界用对角 $t-|s|$ 的上述分布，把较大坐标对应的辅助以概率 $2|s|/(1-t+|s|)$ 独立擦除；纵向乘保留概率，展开即可。因此正小对角每一点都确实不可微，左右横切有相反方向的严格线性增长；两种 Dini 量除以 $h_2'(t)$ 在 $t\downarrow0$ 时都趋于 1。没有假定单边导数一定存在。

与第 98C 篇不同，本定理允许 $|s|$ 远小于 $t$ 的任意幂，且先固定 $t$ 再令 $s\to0$。不提供 $t_\epsilon$ 的有效宽度，不是全对角猜想 1 的证明。

## 2｜不等斜率的参考概率法

以下换自然对数。设 $k$ 是充分大的实数，取
$$
 \alpha+\beta=2k,\qquad \min(\alpha,\beta)\ge\epsilon k,\qquad
 r=4^{-k},\quad S=1+r,\quad L=r/2,\quad D=k^{-5}.
$$
所有估计在这个斜率范围内一致，常数可依 $\epsilon$。只需证
$$ I(C;D_{\rm aux})+\alpha I(A;B|C)+\beta I(A;B|D_{\rm aux})
 \ge\ln(2/S). \tag{3}$$
下文 $D$ 作小参数，第二辅助记 $D_{\rm aux}$。令 $t=r/S$，则 $h_2'(t)=2k$，取两种顺序的斜率极值得 (1)。

对非零非负四维行 $X$，重 $W=\sum_i X_i$，本侧指数 $\gamma\in\{\alpha,\beta\}$，另侧 $\bar\gamma=2k-\gamma$。要求给出非负四向量 $U$ 和八个上限 $m_j$，都随整行一次齐次，满足
$$
 \sum_i U_i=SW,\qquad
 X_a(W/m_{2a})^{1/\gamma}+X_{a+1}(W/m_{2a+1})^{1/\gamma}\le W.\tag{4}
$$
零权项取零，正权项的上限必为正。若用边 $j=2a+e,\ \sigma=(-1)^e$，定向坐标为
$$ X^j_i=X_{a+e+\sigma i},\qquad U^j_i=U_{a+\sigma i}.$$
下标模 4。任取异侧两行分别赋值、分别定向，略去定向上标，令 $m,n$ 为当次选中数，须有
$$ T=\sum_i(U_iY_{-i}+X_iV_{-i})\ge mn. \tag{5}$$
每个原行只赋值一次。可按 $l+\sigma i$ 重读右坐标，同时按 $l+\sigma i+(\sigma-1)/2$ 重读左坐标，完成赋值再放回；这是保持边的旋转或反射。

确实，对每个 $c,d'$，令 $X_b=\Pr(C=c,B=b)$，另一侧按反向编号 $Y_{-a}=\Pr(A=a,D_{\rm aux}=d')$，另一侧输出对应实际右标 $-b$。由 (4)，可取参考条件概率 $P(b|a,c)\ge(X_b/W)(W/m_{ab})^{1/\alpha}$，另一侧同理取 $Q(a|b,d')$。对同一真实边定向两行，(5) 的 $T$ 就是恢复实际左右编号后的两个点积，不依赖选中边，且由均匀边际 $\sum_{c,d'}T_{cd'}=S/2$。写 $W'=\Pr(D_{\rm aux}=d')$，则在每个正原子上
$$ WW'\left(\frac{\Pr(B=b|C=c)}{P(b|a,c)}\right)^\alpha
 \left(\frac{\Pr(A=a|D_{\rm aux}=d')}{Q(a|b,d')}\right)^\beta\le mn\le T_{cd'}.$$
参考交叉熵上界两个条件熵，写 $\pi_{cd'}=\Pr(C=c,D_{\rm aux}=d')$，得 (3) 左侧至少 $\sum\pi_{cd'}\ln(\pi_{cd'}/T_{cd'})\ge\ln(2/S)$。

## 3｜普通区及跨区准则

各对的基准为
$$
 \theta=1-\frac1{2\gamma},\quad
 B_a=\frac12 W^{2-2\gamma}(X_a^\theta+X_{a+1}^\theta)^{2\gamma},
 \qquad m^0_{2a+e}=\sqrt{2X_{a+e}B_a} .\tag{6}
$$
这是 (4) 的逐对等号（全零对无须等号）。若定向后 $U_0,V_0$ 都不小于该对的基准，算术几何均值即给两个基准上限的 (5)。

固定 $P_0=16^{1/\epsilon}$。特殊行分两类，其他为普通行。

* 纯点：可缩写为 $(1,t,v,w)$，$0\le t,v,w\le D$，这里 $t$ 是行参数，与 §1 的对角点无关。
* 相邻：可缩写为 $(q,1-q,v,w)$，$|q-1/2|\le\delta,\ 0\le v,w\le\delta$，其中 $0<\delta\le1/(100P_0)$ 由 §5 进一步固定，与 $k$ 无关。

普通行用 (6) 并将剩余预算在四个 $U$ 坐标平分。为证预算足够，归一 $W=1$ 后有
$$ \sum_a B_a\le1-c_\epsilon k D.\tag{7}$$
若不成立，取序列使 $(1-\sum B_a)/(kD)$ 上极限非正，再取子列使行有极限。若极限不在相邻坐标对上，由 $B_a\le (X_a+X_{a+1})^{2\gamma-1}$ 各项趋零。若在某相邻对上且两项都正，归一为 $u,1-u$，则 $u\ne1/2$；唯一可能大的项上极限至多 $e^{h(u)}/2<1$，这是对 $(u^\theta+(1-u)^\theta)^{2\gamma}$ 在 $\theta=1$ 展开所得。

故只剩极限纯点。先缩为 $(1,t,v,w)$，$M=t+v+w\to0$ 且 $M\ge D$。按总重再归一，两个主项分别为 $(1+t^\theta)^{2\gamma}/[2(1+M)^{2\gamma-1}]$ 及其 $w$ 版，其余两项至多 $M^{2\gamma-1}$。若 $\gamma M$ 有界，$t^\theta=t+o(M)$ 统一成立（$t\ge D^2$ 时用 $|\ln t|/\gamma=o(1)$，否则 $t^\theta=o(D)$），故主项为 $\frac12\exp(-2\gamma(M-t)+o(\gamma M))$ 及其 $w$ 版。若 $\gamma M\to0$，和至多 $1-\gamma M+o(\gamma M)$；若趋向正有限值，至少一项比 $1/2$ 小固定量，另一至多 $1/2+o(1)$。若趋向无穷，$\gamma(t^\theta-t)\le \sqrt t|\ln t|/2=o(1)$，故两项至多 $1/2+o(1)$，且一项趋零（$t,w$ 至少一个 $\le M/2$）。均矛盾。

若一行普通、一行特殊，只须特殊行逐定向满足
$$ m^2/2\le(X_0+O(D))(U_0+O(D)).\tag{8}$$
特殊行用其原始缩写尺度。对归一的普通行 $Y$，以非负误差上界 $C D$ 代入，得 $mn\le(U_0+CD)Y_0+(X_0+CD)B^Y$，多出至多 $2CD$；由 (7) 普通行所有分量的补额至少 $c_\epsilon kD/4$，与整个特殊行点积足以补偿。

## 4｜纯点区：截断小端，保留共同接触行

取 $W=1+t+v+w$。对 $j=0,1$ 设
$$
 b_t=S\min\{2^{-\gamma}\sqrt{t/L},D\},\quad
 Q(t)=\max\{2t(t/L)^{-1/(2\gamma)},\,D^{-1/\gamma}t\},\quad
 a_t=W[W-(W/S)^{1/\gamma}Q(t)]^{-\gamma},
$$
其中 $Q(0)=0$。取 $m_0=a_t,m_1=b_t$。对 $j=7,6$ 以 $w$ 代 $t$。其余四边直接取 (6)。由 $Q(t)=t(S/b_t)^{1/\gamma}$，(4) 成立。两分支都 $O(D)$，故 $a_t=1+O(kD)$。第一分支在 $t=L$ 处严格主导，因为 $2^{-\gamma}<D$。

若把本行某个定向与自己同向作点积，(5) 中 $T/2$ 形式的四个式子依次为
$$
 D_0=U_0+tU_3+wU_1+vU_2,\qquad D_1=tU_0+U_1+vU_3+wU_2,
$$
$$
 D_7=U_3+wU_0+tU_2+vU_1,\qquad D_6=wU_3+U_2+vU_0+tU_1.
$$
只把这当线性方程，不要求同侧满足 (5)。定义**替代上限** $\widetilde m_0=a_t,\ \widetilde m_1=S\sqrt{2t}$，另两端照换。给出
$$ R=SW^2-\tfrac12(a_t^2+a_w^2)-S^2(t+w),\qquad
 D_j=\tfrac12\widetilde m_j^2+R/4. \tag{9}$$
四式总和为 $W\sum U_i$，满足 (4) 的总额。按 $(U_0,U_1,U_3,U_2)$ 排列，系数矩阵 $I+O(D)$，故唯一可解，$U_0,U_3=1/2+O(kD)$，$U_1,U_2=O(kD)$。

### 4.1｜截断不会耗尽缺量

令 $E=(\sqrt t-\sqrt L)^2+(\sqrt w-\sqrt L)^2+v$。有
$$ R\ge E/2+\gamma v.\tag{10}$$
把 (9) 内的 $W,Q(t),Q(w),t,w$ 暂作独立量，在 $(S,r,r,L,L)$ 展开。常数项为零；五个偏导依次为 $2\gamma S^2,-\gamma S^2,-\gamma S^2,-S^2,-S^2$。还原后一阶项为
$$ S^2\gamma[2v+B(t)+B(w)],\qquad
 B(t)=r+(2-1/\gamma)(t-L)-Q(t).$$
第一分支下 $\gamma B(t)\ge(\sqrt t-\sqrt L)^2$，由 $z^\theta\le(2\theta-1)z+2(1-\theta)\sqrt z$ 取 $z=t/L$ 得。截断分支下
$$\gamma B(t)=L+\gamma(2-1/\gamma-D^{-1/\gamma})t\ge L+t,$$
因 $D^{-1/\gamma}\to1$。故两分支即使在接缝上也有同一界。

两分支作为 $\sqrt t$ 的函数，其导数绝对值至多 $4\sqrt D$（第一支用 $L\le D$），故其最大值也有同一 Lipschitz 界。不必在接缝求导。五个独立量的位移平方和为 $O(DE)$；其连线上的负幂括号始终是 $1+O(D)$，二阶导至多 $O(k^2)$。二阶余项 $O(k^2 D E)$ 被吸收，证得 (10)。同样用方程逆的有界性得
$$ \|U-U_*\|=O(k\sqrt{D E}),\qquad \|X-X_*\|=O(\sqrt{DE}), \tag{11}$$
其中星号表示 $t=w=L,v=0$。此时 $a_L=S$、$R=0$，故**两侧的星号行及其输出都相同**。

由 $U_1=(S^2-U_0)t+R/4-U_3v-U_2w$ 和 $w\le6E+4t$，
$U_1\ge c(t+E)$，对称 $U_2\ge c(w+E)$。因此纯点区全部 $U_i\ge c' L$，因为 $t+(\sqrt t-\sqrt L)^2\ge L/2$。主方向大端由 (9) 与 $D_0=U_0+O(D)$ 得 (8)，小端因 $b_t\le SD$ 且 $U_0$ 与零隔开也满足 (8)。另外四边由 (6) 的对内总质量 $\le 2D$，上限至多 $2(2D)^{\gamma-1}$，小于 $D$ 的任意固定幂，也满足 (8)。

### 4.2｜纯点区内部交叉

两大端（$0,7$）比较或两小端（$1,6$）比较，可各自先反射到同向，因为交换 $t,w$ 恰好交换 $U_0,U_3$ 及 $U_1,U_2$。小端之间有
$$ b_t b'_{t'}\le S^2 2^{-\alpha-\beta}\sqrt{tt'}/L=2S^2\sqrt{tt'}=\widetilde m_1\widetilde n_1,$$
大端则无须替换。写 $Z_i^\#=Z_{-i}$，用 (9) 展开
$$
 T-\widetilde m\widetilde n=(R+R')/4+
 \tfrac12(\widetilde m-\widetilde n)^2-(U-V)\cdot(X^\#-Y^\#).
$$
因接触行一致，(11) 使末项至多 $O(kD)(E+E')$，由 (10) 吸收。大小端相遇则 $T\ge1/2-o(1)$，乘积趋零。只要有一边是另外四边，它的上限 $o(L)$，而 $T\ge c'L$，故也成立。

## 5｜相邻区：外侧取等线的重配

令 $X=(q,1-q,v,w)$，$W=1+v+w,\ \xi=q-1/2$，并令
$$
 H=(0.44)^{2k},\quad \nu_\gamma=\frac{\gamma-1}{2k-2},\quad
 f_\gamma(q)=\nu_\gamma q^{2k-1}-H(1-q)/q,\quad
 g_\gamma(q)=S-H-f_\gamma(q)-f_\gamma(1-q).
$$
对大 $k$，$\nu_\alpha+\nu_\beta=1$ 且两者都与零隔开，$f_\gamma(q)\ge H$，$g_\gamma(q)=1+o(D)$，因为 $q,1-q\in[0.49,0.51]$。取
$$ U=W\big(g_\gamma(q),f_\gamma(1-q),H,f_\gamma(q)\big).$$
为保证两中心精确相切，定义交叉系数
$$ \kappa_\gamma=\tfrac12 f'_\gamma(1/2)+g_{\bar\gamma}(1/2)-f_{\bar\gamma}(1/2)=1+O(kr+H),\qquad
 P_\gamma(\xi)=1+(\kappa_\gamma\xi-\tfrac32\xi^2)/\gamma.$$
按 $j=0,\dots,7$ 令
$$
 M=(P_\gamma(\xi),P_\gamma(-\xi),1-q+P_0v,v+(1-q)/P_0,
 v+w,v+w,w+q/P_0,q+P_0w),
 \qquad m_j=W^{1-\gamma}M_j^\gamma.
$$
则 (4) 等价于逐对 $X_i/M_{2i}+X_{i+1}/M_{2i+1}\le1$。后三对直接成立；第一对通分余量分子为
$$ \frac{\xi^2}{\gamma}\left(2\kappa_\gamma-\frac32-\frac{\kappa_\gamma^2}{\gamma}
      +\frac{9\xi^2}{4\gamma}\right)\ge0.$$
中心 $0,1$ 满足 (8)，因 $m_0^2\le e^{2\kappa_\gamma\xi-3\xi^2}\le 2q+o(D)$，这里用 $\ln(1+2\xi)\ge2\xi-3\xi^2$，且 $U_0=W(1+o(D))$。反射得另一中心。外侧 $7,2$ 至多 $(0.52)^\gamma$，微边 $3,4,5,6$ 至多 $P_0^{-\gamma}\le16^{-k}=o(H)$，也都满足 (8)。

### 5.1｜两个中心

必要时反射，使选中的大坐标为 $q$。去尾 $v=w=0$ 只会减小 $T$、增大上限。中心比较的余量为
$$
 g_\alpha(q)q'+f_\alpha(q)(1-q')+qg_\beta(q')+(1-q)f_\beta(q')
 -P_\alpha(\xi)^\alpha P_\beta(\xi')^\beta .
$$
在 $q=q'=1/2$ 处 $f_\alpha+f_\beta=2r-2H$，故值精确为零。两边的一阶导分别由 $\kappa_\alpha,\kappa_\beta$ 的定义精确抵消。该表达式在固定小方上一致 $C^2$ 收敛到
$$ 1+\xi+\xi'-\exp\{\xi+\xi'-\tfrac32(\xi^2+(\xi')^2)\}.$$
其原点 Hessian 对角为 2，非对角为 $-1$。令 $\delta\le1/(100P_0)$ 足够小，使极限 Hessian 在整个小方上有统一正下界，再令 $k$ 足够大。精确相切和沿线段积分给非负性。普通区的证明可使用这个固定 $\delta$。

### 5.2｜两外侧

取 $7$ 号，定向行是 $(q,w,v,1-q)$ 及 $W(f_\alpha(q),H,f_\alpha(1-q),g_\alpha(q))$，外侧 $2$ 经反射同样。无尾时余量恰为
$$
 qq'[\nu_\alpha q^{2k-2}+\nu_\beta(q')^{2k-2}
 -q^{\alpha-1}(q')^{\beta-1}]
 -H\frac{(q-q')^2}{qq'} . \tag{12}
$$
方括号通过加权算术几何均值，至少为 $\min(\nu_\alpha,\nu_\beta)(q^{k-1}-(q')^{k-1})^2$。具体地，设 $\nu_\alpha\le1/2$，对权 $2\nu_\alpha,1-2\nu_\alpha$ 的两个数 $q^{k-1}(q')^{k-1},(q')^{2k-2}$ 用该不等式；另一种情况交换。再用中值定理，正项至少 $c_\epsilon (k-1)^2 (0.49)^{2k-2}(q-q')^2$，压住 $H$ 项。两斜率不同，仍保留了整条 $q=q'$ 的精确零线。

恢复尾项，$T$ 至少增加 $g_\alpha(q)w'+g_\beta(q')w$，其余项不减；上限乘积至多 $(q+P_0w)^\alpha(q'+P_0w')^\beta$，相对无尾增加至多 $2kP_0(0.52)^{2k-1}(w+w')$，故 (5) 成立。

### 5.3｜其余情况

中心对外侧有 $T\ge(1-o(1))\cdot0.49$，乘积趋零。相邻区微边与任何特殊行比较时，上限 $o(H)$、其他上限有界，而本行所有输出坐标至少 $H$。纯点区非主方向上限也为 $o(H)$。相邻区中心或外侧对纯点区主方向时，$X_0\ge0.49,\ V_0=1/2+o(1)$，$T$ 与零隔开，只需再查中心与大端。此时还加上 $U_0Y_0\ge1-o(1)$，而上限乘积至多 $e^{0.02}(1+o(1))$，严格小于该和。

至此 (4)–(5) 覆盖两侧全部定向。阈值只需对给定 $\epsilon$ 足够大，取有限多个条件的最大值 $k_\epsilon$，则可令 $t_\epsilon=1/(1+4^{k_\epsilon})>0$。本文未使用候选数值表作为下界，未经过外部审稿或形式化。


## 6｜数值压力反控（非证明）

附件 `98d-pressure.py` 使用 mpmath 1.3.0、310 位十进制精度，$k=128,\epsilon=1/2,\alpha=64,\beta=192$，故 $2^{-\epsilon k}<10^{-6}D$。在两侧各构造 46、37 条原行，覆盖截断接缝的两边及接缝本身、共同接触行、邻区角点与普通行。直接代 (4) 及原定向 (5) 的 108,928 个比较，允许相对误差 $10^{-195}$；最大正相对超额约 $2.18\cdot10^{-311}$，在数值噪声内。48 个近等号中，纯点对 32、相邻对 16。样本不证明全域或此 $k$ 已达理论统一阈值。
