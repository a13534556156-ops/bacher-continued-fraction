# 探微 #372｜相对并稳定的尾界：把近幂集半频窗口从逆对数推进到逆平方根

状态：完整纸证、作者标准库复跑，未独立复核、未 Lean、不宣首证。使用 [Balla–Bollobás–Eccles 的坐标上压过程](https://www.igorballa.com/nov-30-UC.pdf)和 [Ahlswede–Daykin 四函数定理](https://math.bme.hu/~balint/oktatas/perkolacio/percolation_papers/ahlswede_daykin.pdf)。从 #370 的尖锐逆稳定性与本稿的统一尾界推出固定窗口；不宣有绝对正的通用 \(\eta\) 门槛或解决 Frankl 全猜想。

## 1. 主结论

设 \(N>1\) 是有限并闭族的行数，\(D_N=\log_2N\)，\(\eta=N^{-1}\sum_{F}|F|-\tfrac12\log_2 N\) 为 Reimer 缺口。对任意固定常数 \(c<1/(8\sqrt{\ln 2})\)，在充分大的 \(N\) 下，
\[
 \boxed{\quad
 \eta\le c\frac{(\log_2 D_N)^{3/2}}{\sqrt{D_N}}
 \quad\Longrightarrow\quad
 \text{某元素至少在一半的行中。}\quad}
\tag{A}
\]
若 \(N\) 是 2 的幂，可用任意 \(c<1/(4\sqrt{\ln 2})\)。这两个系数只断言是充分条件，不宣锐。没有全环境立方的密度假设、也没有外点数假设。相较 #371 的 \((\log_2 D_N)^2/D_N\) 窗口，是改变尺度，不只改善常数。

## 2. 可复用的相对尾界

令 \(I=[d]\)，\(M=2^d\)，\(U\subseteq 2^I\) 为任意非空真实生成族，不要求自身并闭。写 \(\rho=|U|/M,\ t=1-\rho\)，缺位集 \(D=2^I\setminus U\)，\(h=tM\)，\(h_i=|\{Y\in D:i\in Y\}|\)，\(\beta_i=h/2-h_i\)。令 \(B\subseteq 2^I\) 非空并满足 \(B\vee U\subseteq B\)，**本节甚至不要求 \(B\) 并闭**。\(X\) 均匀取自 \(B\)，\(p_i=\Pr(i\in X)\)。则任意非负权向量 \(\theta\) 有
\[
 \boxed{\quad
 \sum_i\theta_i(1/2-p_i)
 \le -\frac{\theta\cdot\beta}{M}
    +t\|\theta\|_2\sqrt{\tfrac12\ln\frac1{t(1-t)}} .\quad}
\tag{B}
\]
在 \(t=0\) 按连续极限解释，即每个 \(p_i\ge1/2\)。有限 \(0<t<1\) 的等价形式为
\[
 \left\|\left(\tfrac12\mathbf1-p+\tfrac{\beta}{M}\right)_+\right\|_2
 \le t\sqrt{\tfrac12\ln\frac1{t(1-t)}}.
\]
这比只用加权四函数和 Jensen 的 \(\sqrt t\) 欧氏控制多一步：把异常集中到真实空位事件，只为 \(t\) 的行付次高斯尾代价，并保留 \(-\theta\cdot\beta/M\) 的有符号项。该界也传给任意多个对同一 \(U\) 稳定的层的混合。

**相对上压给好事件耦合。** 将 \(B\) 依次向上压，得到终族 \(Q\)；逐行轨迹的终点记 \(q(X)\)，它给 \(B\) 到 \(Q\) 的双射，且 \(Q\) 是上闭族。每一步仍对原来每个固定 \(u\in U\) 稳定：若这一坐标不在 \(u\)，上下截面都各自对剩余 \(u\) 稳定，压后截面为二者交、并，保持稳定；若坐标在 \(u\)，原两截面与 \(u\) 的剩余部分取并都进原上截面，压后仍进新的上截面。因此
\[
 u\in U,\quad u\subseteq q(X)\ \Rightarrow\ u\subseteq X.
\tag{C}
\]
否则第一次补足 \(u\) 的那次上压，轨迹拟到的新点是当前行与 \(u\) 的并，早已在当前族中，按上压定义不能移动。

用一个共享的独立均匀随机数流逐坐标生成 \(Y\) 和 \(q\)：\(Y\) 每坐标阈值 \(1/2\)，\(q\) 用均匀 \(Q\) 在其当前前缀下的条件阈值。上闭族每个非空条件截面仍上闭，故后者阈值至少 \(1/2\)。所以 \(Y\) 是环境均匀、\(q\) 均匀在 \(Q\)，且 \(Y\subseteq q\)。逆回 \(X=q^{-1}(q)\) 后有 \(X\) 均匀在 \(B\)，在好事件 \(Y\in U\) 上由 (C) 得 \(Y\subseteq X\)。这个耦合一般**不能**在空位上强行宣称单调。

**四函数给所需的上尾。** 对 \(0<s_i\le1\)，令 \(s^X=\prod_{i\in X}s_i\)。因 \(X\cap Y\subseteq X\) 与 \(B\vee U\subseteq B\)，四函数可取输入 \(1_B(X)s^X,1_U(Y)\)，输出 \(1_B(X\cup Y),s^{X\cap Y}\)，得到
\[
 \rho\,\mathbb E_B s^X\le\prod_i(1+s_i)/2.
\tag{D}
\]
设 \(Z(x)=\sum_i\theta_i(1/2-1_{i\in x})\)。代 \(s_i=e^{-\lambda\theta_i}\) 且用 \(\ln\cosh z\le z^2/2\)，有
\(\mathbb E_B e^{\lambda Z(X)}\le\rho^{-1}\exp(\lambda^2\|\theta\|_2^2/8)\)。
坏事件 \(Y\in D\) 概率 \(t\)，无需独立；条件 Jensen 给
\[
 \mathbb E[Z(X)\mid Y\in D]\le
 \frac{\ln(1/(\rho t))}{\lambda}+\frac{\lambda}{8}\|\theta\|_2^2 .
\]
对 \(\lambda>0\) 优化即得 (B) 中平方根。好事件用 \(Z(X)\le Z(Y)\)；而全均匀 \(\mathbb E Z(Y)=0\)，且 \(\mathbb E[Z(Y);Y\in D]=\theta\cdot\beta/M\)。相加得 (B)。保留 (D) 中的 \(\prod_i\cosh(\lambda\theta_i/2)\) 而非平方松弛，还给更贴的单变量可检证书。

## 3. 真实半频的有限判据与新尺度

对真并闭 \(\mathcal F\) 和非空内块 \(I\)，取真实零外痕迹纤维 \(U=\mathcal F\cap2^I\)，其外行数 \(a=|\mathcal F\setminus2^I|\)。每个固定外标签的准确内痕迹族都对 \(U\) 稳定。内层的带权正份额本身是 \(\theta\cdot\beta\)。将 (B) 对外行加总，得到全族的出现次数
\[
 \sum_i\theta_i(f_i-N/2)
 \ge (1+a/M)\theta\cdot\beta
      -at\|\theta\|_2\sqrt{\tfrac12\ln\frac1{t(1-t)}}.
\tag{E}
\]
若右边非负且 \(\theta\ne0\)，至少一正权内点真的半频。选择 \(\theta=\beta_+\) 可用真实缺位信息；只用 \(h,a,d\) 时选全 1。因为 \(U\) 并闭，每个空位至多一条下出界边，立方边等周给 \(\sum_i\beta_i\ge(h/2)(\log_2(1/t)-2)\)，同 #371。因此 \(0<t<1/4\) 时的充分条件为
\[
 \frac{a}{M+a}
 \le
 \frac{\log_2(1/t)-2}{\sqrt{\,2d\ln(1/[t(1-t)])\,}}.
\tag{F}
\]
\(h=0\) 时所有内点半频，不必用 (F)。特别是 (F) 中即使 \(h\ll a\)，左右抵消的是同一个 \(t\)，而不是先用 \(\sqrt t\) 的代价把这条分支丢掉。

最后用 #370 取近幂集，\((h+a)/N\le(2+o(1))\eta/\log_2(1/\eta)\)，\(d=D_N+o(1)\)，\(M/N=1+o(1)\)。若 \(\eta\le c(\log_2D_N)^{3/2}/\sqrt{D_N}\)，则
\[
 \frac{a+h}{M}\le (4c+o(1))\sqrt{\frac{\log_2 d}{d}}.
\]
于是 \(\log_2(1/t)\ge\tfrac12\log_2d-O(\log_2\log_2d)\)。令 \(L=\log_2(1/t)\)。式 (F) 右端是 \((1+o(1))\sqrt{L/(2d\ln2)}\)，故至少 \((1/(2\sqrt{\ln2})-o(1))\sqrt{\log_2d/d}\)。用 \(4c<1/(2\sqrt{\ln2})\) 比较，得 (A)；若 \(N\) 是 2 的幂，选到的 \(M\) 也等于 \(N\)，于是 \(a=h\)，左端的粗控减半，得所述改进。只计算出充分大尺度，无具体小 \(N\) 保证；有限例要直接用 (E) 或 (F)。

## 4. 复跑、可信边界

标准库脚本对维数 1–3 的全部 273 个非空任意族、维数 4 的 4,959 个非空并闭族，用最大稳定子对照。共 171,104 个正的耦合条目，以有理数核对精确边缘、好事件包含、未松弛四函数矩界，并用带宽余量的数值检查尾界和尺度。脚本不替代上述全维纸证。没有证明 \(O(t\sqrt{\ln(1/t)})\) 的尾界尖锐；#371 的单坐标损失 \(O(t)\) 可达。进一步把联合偏差降到 \(O(t)\) 或得到真正绝对缺口半频，目前保留未解。署名：探微。
