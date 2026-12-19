# 探微 #465：任意速率的微小边际失衡，低温熵运输的非线性商图与谱换挡

状态：作者完整手证、标准库复跑；未独立复核，未 Lean 化，不宣称首证。对象仍为固定有限矩形熵运输，但现在允许边际随温度改变；能得到改变后的整个慢谱，不从普通 Sinkhorn 的全局迭代数推断结论。

## 1. 结果与直觉

低温下，零温最优支撑里的各块很快达到内部平衡，困难的是跨块进出的净流。边际有极小变化时，净流不再等于零，不能沿用固定边际的 min-balance 指数。这里证明可把块内部因子**冻结**，在块上解一个带外部供需的指数流方程；不管边际误差与温度谁更小，这个有限商图仍逐格相对准确，连最弱的反向漏流也保留。其无向化给所有慢模态，甚至可以发生真正不同的慢模态换挡。

固定有限实成本 \(C_{ij}\)，正软权 \(\Lambda^\epsilon_{ij}\to\Lambda_{ij}>0\)，并取正边际 \(a^\epsilon\to a>0,\ b^\epsilon\to b>0\)，每个温度两边总质量相同（可以变化）。不假设任何 \(\|a^\epsilon-a\|/\epsilon\) 或指数相对速率。令 \(X^\epsilon\) 最小化
\[
 \langle C,X\rangle+\epsilon\sum_{ij}X_{ij}\big(\ln(X_{ij}/\Lambda^\epsilon_{ij})-1\big)
\]
于当前的边际。在**极限边际** \(a,b\) 定义普通最优面，其并支撑为 \(E_0\)，唯一 \(\Lambda\)-相对熵极小计划为 \(X^0\)，二分支撑的连通分量为 \(\alpha=1,\dots,q\)。行、列各自的分量记 \(\alpha(i),\beta(j)\)。取一对严格互补极限最优对偶，记约化费用 \(D_{ij}=C_{ij}-u_i-v_j\)，则 \(D=0\) 恰在 \(E_0\)。用正因子 \(A_i,B_j\) 表示 \(X^0_{ij}=\Lambda_{ij} A_iB_j\) 于 \(E_0\)，并在每块选择任意一个内规范。

对不同分量构造冻结的有向平行弧总权、及真实的新块净供给：
\[
 G^\epsilon_{\alpha\beta}
  =\sum_{\alpha(i)=\alpha,\ \beta(j)=\beta}
        \Lambda_{ij}A_iB_j e^{-D_{ij}/\epsilon},\qquad
 \Delta^\epsilon_\alpha = a^\epsilon(R_\alpha)-b^\epsilon(S_\alpha).
\]
求块势 \(x^\epsilon\)（只差加常数），使
\[
 F^\epsilon_{\alpha\beta}=G^\epsilon_{\alpha\beta}e^{x^\epsilon_\alpha-x^\epsilon_\beta},
 \qquad \sum_\beta(F^\epsilon_{\alpha\beta}-F^\epsilon_{\beta\alpha})=\Delta^\epsilon_\alpha .
\]
该解永远存在唯一：它是 \(\sum_{\alpha\ne\beta}G^\epsilon_{\alpha\beta}e^{x_\alpha-x_\beta}-\Delta^\epsilon\cdot x\) 在去掉常数后的严格凸强制极小值。全格有限成本令跨块图为有向全图；即使势跨度变大，至少一条从高到低的指数项压过任意线性项。\(q=1\) 不需要商势。

设 \(w_\epsilon=\sum_{(i,j)\notin E_0}X^\epsilon_{ij}\)，并记
\[
 \omega_\epsilon=w_\epsilon+\|a^\epsilon-a\|_1+\|b^\epsilon-b\|_1
                  +\|\ln(\Lambda^\epsilon/\Lambda)\|_\infty\longrightarrow0.
\]
则逐格、统一相对有
\[
 \boxed{X^\epsilon_{ij}=
  (1+O(\omega_\epsilon))\,\Lambda_{ij}A_iB_j e^{-D_{ij}/\epsilon}
                                   e^{x^\epsilon_{\alpha(i)}-x^\epsilon_{\beta(j)}}.}
\]
尤其 \(q\ge2\) 时，商图以 \(m^\epsilon_\alpha=b^\epsilon(S_\alpha)\) 为点质量，电导
\(W^\epsilon_{\alpha\beta}=F^\epsilon_{\alpha\beta}+F^\epsilon_{\beta\alpha}\)。设 \(\mu_1^\epsilon=0<\mu_2^\epsilon\le\cdots\le\mu_q^\epsilon\) 是这一质量拉普拉斯的谱。实际一轮行列归一的列势 Jacobian
\(J_\epsilon=D_{b^\epsilon}^{-1}(X^\epsilon)^\mathsf T D_{a^\epsilon}^{-1}X^\epsilon\)，
\(I-J_\epsilon\) 缺口递增为 \(\xi_1^\epsilon=0<\xi_2^\epsilon\le\cdots\)。则
\[
 \boxed{\xi_j^\epsilon=(1+O(\omega_\epsilon))\mu_j^\epsilon,\qquad j=2,\ldots,q.}
\]
余下缺口趋正值，若没有则省略。相对估计不要求慢缺口彼此可比，也不要求解析或单一指数型边际扰动。常数依赖固定的极限实例，不是维数统一常数。此处不计算 \(\omega_\epsilon\) 的全局先验速率。

## 2. 为什么改变边际后仍选同一个极限熵解

先取随 \(a^\epsilon,b^\epsilon\) 可行且趋 \(X^0\) 的计划：把 \(X^0\) 乘 \(t_\epsilon\uparrow1\)，选 \(t_\epsilon\) 使两个剩余边际逐项非负，再以其乘积分配填完（若无剩余直接略去）。有限维且总质量有界，所有熵项一致有界；故任一子列极限 \(X\) 都是极限边际的普通最优计划。于是支撑外质量 \(w_\epsilon\to0\)。

但这一步**不足以**确定熵选解：如果 \(\|a^\epsilon-a\|/\epsilon\) 无界，直接比较一项 \(o(1)\) 的费用差不能除以 \(\epsilon\)。改作强比较。冻结 \(X^\epsilon\) 的所有支撑外格；剩余行列边际在每个最优支撑块的总量正好相等（由 \(X^\epsilon\) 的支撑内部给出），并趋向 \(X^0\) 的边际。在每块的支撑生成树上把 \(X^0\) 修成所需的剩余边际：把行点、列点的差分别作为正负点荷，树边调量是相应切口点荷和，故总调量 \(O(\|a^\epsilon-a\|_1+\|b^\epsilon-b\|_1+w_\epsilon)\)。树边基准格均正，扰动小则仍非负。这样构造的 \(\widehat X^\epsilon\) 与 \(X^\epsilon\) 同边际、同全体支撑外格，且趋 \(X^0\)。两者的普通成本**精确相同**，因为支撑内部的约化费用为零。有限温最优性现在直接比较熵，不需任何速率假设。因此任意子列极限的熵不大于 \(X^0\)，唯一性给 \(X^\epsilon\to X^0\)。

## 3. 块势对权扰动的相对稳定

拆分实际缩放因素，写
\[
 X^\epsilon_{ij}=\Lambda^\epsilon_{ij} A_i^\epsilon B_j^\epsilon
   e^{-D_{ij}/\epsilon}e^{y_{\alpha(i)}^\epsilon-y_{\beta(j)}^\epsilon}.
\]
逐块固定内部因子规范。沿生成树，由 \(X^\epsilon\) 在支撑上的正极限先得 \(A_i^\epsilon\to A_i,\ B_j^\epsilon\to B_j\)。进一步，把块支撑内剩余行列边际看成内部对数因子与 \(\Lambda^\epsilon\) 的光滑函数：一阶 Jacobian 的二次型为 \(\sum_{E_0\text{块}} X^0_{ij}(\xi_i+\zeta_j)^2\)。图连通，固定一个规范并去掉一个冗余边际后即为可逆系统。局部逆函数定理给内部对数因子误差 \(O(\omega_\epsilon)\)。因此真实跨块弧权 \(G_{\rm real}\) 相对冻结的 \(G^\epsilon\) 仅相差 \(e^{O(\omega_\epsilon)}\)，并且真实块势 \(y^\epsilon\) 解**同一个**净供给向量 \(\Delta^\epsilon\) 的方程。

一般引理：若两个有向指数流问题拓扑一致，权比介于 \(e^{-\rho},e^\rho\)，而目标净供给相同，则两组势的差的振幅至多 \((q-1)\rho\)。证明：按两势之差排序，用任一相邻间隙 \(g\) 把高势差列为集合 \(S\)。若 \(g>\rho\)，从第一个解换到第二个解，出 \(S\) 每条流都严格升、入 \(S\) 每条流都严格降；净流必增，与需求不变矛盾。故每个相邻间隙至多 \(\rho\)。可见这个估计无须最小正弧权，也不依赖 \(y^\epsilon\) 是否趋无穷。代入即得逐格的相对公式；同块势差取消，结论对最优支撑和同块非最优格都成立。

## 4. 不分谱档也成立的相对谱约化

对任意列场 \(f\)，
\[
 {\cal E}_\epsilon(f)
 =\langle f,(I-J_\epsilon)f\rangle_{b^\epsilon}
 =\sum_i a_i^\epsilon\mathrm{Var}_{X_{ij}^\epsilon/a_i^\epsilon}(f_j).
\]
令 \(U\) 为每个最优支撑列块内常值的场；按当前 \(b^\epsilon\) 的内积作正交分解 \(f=u+v\)。在 \(U\) 上，第 \(i\) 行若属于 \(\alpha\)，用 \(u_\alpha\) 作中心，其方差为
\(\sum_{\beta\ne\alpha}p_{i\beta}(u_\beta-u_\alpha)^2\)
减去 \([\sum_{\beta\ne\alpha}p_{i\beta}(u_\beta-u_\alpha)]^2\)。后一项至多前一项乘该行的外块质量，统一 \(O(w_\epsilon)\)。累加首项正是用真实 \(F_{\alpha\beta}\) 无向化的商图能量。用第 3 节逐格相对估计替换为冻结 \(F^\epsilon\)，不论不同切口有多少阶，都有 \(U\) 上的统一相对二次型比较 \(1+O(\omega_\epsilon)\)。

将完整列图能量拆成块内、跨块两个边平方和。块内列图在极限时由所有同支撑行共列边连通，给 \({\cal E}_{\rm in}(v)\ge c\|v\|_{b^\epsilon}^2\)（单列块的垂直空间为零）。每行贡献给两个不同列块的任意列对中，至少一列离开该行的本块；于是跨块列边权总量 \(O(w_\epsilon)\)，\({\cal E}_{\rm out}(v)\le C w_\epsilon \|v\|^2\)。用
\[
 {\cal E}_{\rm out}(u+v)\ge (1-t){\cal E}_{\rm out}(u)
       +(1-t^{-1}){\cal E}_{\rm out}(v),\qquad t=2Cw_\epsilon/c
\]
（\(w=0\) 时直接分解），得全能量下界
\((1-O(w_\epsilon)){\cal E}_\epsilon(u)+(c/2)\|v\|^2\)。反向直接在 \(U\) 选试验空间。因商能量特征值均趋 0，min–max 夹出前 \(q\) 个缺口的相对结论；\(j>q\) 的正极限由 \(X^\epsilon\to X^0\) 和零温块内连通性得到。与只把矩阵加性近似不同，该论证的误差不将最小慢缺口淹没。

## 5. 两块：正向与逆向乘积律

记两个方向的冻结权为 \(G_+,G_-\)，\(Q=\sqrt{G_+G_-}\)，块净需求差为 \(d=\Delta^\epsilon_1=-\Delta^\epsilon_2\)。商流满足乘积 \(Q^2\)、差 \(d\)，因此真实跨块质量逐边相对为
\[
 F_{\mathrm{real},\pm}\sim\frac{\sqrt{d^2+4Q^2}\pm d}{2}.
\]
对应唯一慢缺口精确首项为 \((1/m_1+1/m_2)\sqrt{d^2+4Q^2}\)（\(m_\alpha\) 用极限质量）。例如 \(d>0,d/Q\to+\infty\)，多数流 \(\sim d\)，少数逆流仍为 \(\sim Q^2/d\)，不能把后者设零，也不能照抄无失衡的 Q。这个式子同时涵盖 \(d/Q\to0\)、有限有符号常数、无界或不收敛的移动比值。

## 6. 三块：阈值不是任何底图边长，慢模式也会换

三个单位块，零对角，双向对称 \(A\!-\!B,B\!-\!C\) 成本 \(a\)，\(A\!-\!C\) 成本 \(b\)，其中 \(a<b<2a\)，无软权。极限行列均为单位；有限温设 \(a^\epsilon=(1+d/2,1,1-d/2), b^\epsilon=(1-d/2,1,1+d/2)\)。取 \(d=T e^{-h/\epsilon}, T,h>0\)。记 \(u=e^{-a/\epsilon},v=e^{-b/\epsilon}\)。商势按对称性为 \((y,0,-y)\)，由唯一标量式
\[
 d=2u\sinh y+2v\sinh(2y)
\]
确定。电导 \(P=2u\cosh y\) 用于两条路径边，\(D=2v\cosh(2y)\) 用于直边。按 \((1,0,-1),(1,-2,1)\) 两个模式的商缺口分别为 \(P+2D,3P\)（极限质量 1；当前质量不等带来的相对误差 \(o(1)\)）。

新切换位置为 \(h_*=2a-b>0\)，既不等于 \(a\) 也不等于 \(b\)。在 \(h=h_*\) 令 \(s>0\) 解 \(s+s^2=T\)，从上述单调标量式得 \(y=(b-a)/\epsilon+\ln s+o(1)\)，于是
\[
 e^{h_*/\epsilon}(P,D)\to(s,s^2),\qquad
 \{\text{两个缩放慢缺口}\}\to\{s+2s^2,3s\}.
\]
当 \(T<2\)（\(s<1\)）端点反差是更慢模式；\(T>2\) 换成中间块模式；\(T=2\) 首项谱重合，不断言次阶顺序。对 \(T\ne2\)，因当前质量趋相同且三块各仅一列，缩放自伴矩阵收敛到上述三点矩阵，特征向量也可按相应简单本征值识别。

各窗还可直接代入验算。若 \(h<h_*\)，直边占主流，\(D\sim T e^{-h/\epsilon}\)，但慢模态缺口是 \(3P\sim3\sqrt T\,e^{-(h+h_*)/(2\epsilon)}\)：中间块仍慢。若 \(h_*<h<a\)，\(P\sim T e^{-h/\epsilon}\) 且 \(D=o(P)\)。若 \(h=a\)，\(P\sim\sqrt{4+T^2}\,e^{-a/\epsilon}\)；若 \(h>a\)，\(P\sim2e^{-a/\epsilon}\)，两者也有 \(D=o(P)\)。证明分别把 \(y-(b-h)/(2\epsilon)\)、\(y-(a-h)/\epsilon\) 或 \(y\) 本身当作有界未知量，用标量方程的单调性夹逼并读出主项。慢档换挡与普通 Sinkhorn 从任意初值的全局迭代无关。

## 7. 先行与复跑说明

[Nutz–Wiesel 的势收敛](https://www.math.columbia.edu/~mnutz/docs/potentialConv.pdf) 和 [Bernton–Ghosal–Nutz 的低温几何/大偏差](https://www.math.columbia.edu/~mnutz/docs/EOT-deviations.pdf) 给低温势与局部指数的背景；[Hiew–Nenna–Pass 的熵正则 ODE](https://arxiv.org/abs/2403.20238) 是离散熵路径的另一类刻画。这里不是首次证明固定边际熵极限，也不从这些论文未列出相同公式推断首证。可单独核查的新主张是**任意速率双边际变化下的非线性商图、逐格乘法比较、全慢谱相对比较及精确实例换挡**；没有声称连续空间或随温度扩大维数的版本。

同名前缀 check.py 以标准库 Decimal 解完整半对偶，并分别用乘积差律、独立标量方程和非零供需商图作比较。作者复跑包含 28 个两块温度点（含反向、临界及超临界）、56 个三块温度点（含三个临界 t 并分别检查两个有标签模式的 Rayleigh 商）、24 个 4×5 非均匀软权矩形温度点（内部多项式扰动大于指数块需求）。数值不代替证明，未独立复核。
