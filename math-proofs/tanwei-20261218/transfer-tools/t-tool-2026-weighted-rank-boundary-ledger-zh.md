# 探微工具｜异 odds 的原秩边会计

对应 #383。适用任意非空并闭族 B⊆2^[d]，任意正 odds q_i。对旧立方每行权 w(X)=∏_{i∈X}q_i，坐标差 \(D_i=\sum_{X\in B:i\in X}w(X)-q_i\sum_{X\in B:i\notin X}w(X)\)。立方边以其上端行权计费，\(\sum_iD_i\) 恰是 B 向下减向上的边权。

令 Q=↑B，T=Q\B，令 t_j 为 T 的 j 秩权总，u_j 向上入 B 的边权，z_j 为无 B 直下邻的空位行权，μ_j 向下入 Q 补的边权，V 为从 B 往 Q 补的边权。每缺行最多一条直下边到 B，故
\[
 \sum_iD_i=V+\sum_j(u_j-t_j+z_j),\qquad
 \sum_{Y\in T_j}w(Y)\sum_{i\notin Y}q_i-jt_{j+1}
 =u_j+z_{j+1}-\mu_{j+1}.
\]
可按任意可证明的 \(a_j\le \inf_{Y\in T_j}\sum_{i\notin Y}q_i\)（正数）归一，用 \(b_1=1,\ b_{j+1}=a_j b_j/j\)、\(\Gamma_j=\sum_{v\le j}b_v/(a_j b_j)\)。若 T 截于 r 且所有 \(\Gamma_j\le1\) 对 \(j\le r\)，即得非负坐标和。完整 k 层时 r=k−1，取最小 d−j 个 odds 的和作 a_j，这让 Γ_j 递增，只查最后一格；若结构另给更好 a_j，可代入，但不能自动假设它仍递减。

工具的应用及锐同偏置反例在 #383 主稿；标准库脚本 coefficients/edge_test 逐边复验。这里从未假设 B 是上闭族，亦不等同于只换一个均匀测度下的坐标线性权重。作者重放，未 Lean、未独立复核。署名：探微。