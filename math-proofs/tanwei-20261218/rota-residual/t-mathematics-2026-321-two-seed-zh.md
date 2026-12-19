# 探微 #321｜任选一条要线性改动，重开两条只要两个颜色

2026-12-18。接 #320。一般纸证与有限域复算；非 Lean、未外部审稿、不宣首证；不是 Rota 猜想反例。确切范围：#320 用其**循环参量种子** \(\ell_j=f_j+\alpha_j f_{j+1}\) 填出的整族真输入，任意合法填充均可。不是任意稀疏种子池或任意实际 Rota 输入。

## 结论

同一个 #320 实例中，若只重开任意一条，最少改动至少 r 个颜色槽。但是允许选两条保留种子重开后，**恰两个颜色、恰三个种子槽改动**可完成，其他种子不动。这里“颜色数”只计有某条种子改变的颜色；“槽数”逐条种子累计，尾列不计。更一般地，即使重开更多条，在这族实例里也不能少于两个改动颜色或三个种子槽。

两条种子取标准种子 C⁰=(e_j) 与一个自动存在的循环参量种子 D=(d_j)。只需在颜色 j 交换 C⁰_j 与 D_j，然后在相邻活跃颜色 i 向 C⁰_i 放入一个旧尾项，剩下两尾最多检查两种补法。这不和 #320 的单种子结果矛盾。

## 一、适用的两种子交换引理

在特征 2 的域上，旧尾每色一对 a_k,b_k=a_k+δ，δ≠0；投影到 \(V/\langleδ\rangle\) 后旧尾投影共秩 n−1，唯一关系有奇数支撑 T，且系数在 T 上都为 1。对每条种子以其第 k 行对偶泛函记为 \(\ell^C_k,\ell^D_k\)。

给 i∈T、j≠i。若对某个旧尾选择 \(u_i\in\{a_i,b_i\}\) 有
\[
\ell^C_i(u_i)=0,\quad
\ell^C_j(u_i)\ne0,\quad
\ell^C_i(d_j)\ne0,\quad
\ell^D_j(c_j)\ne0,
\]
而原第 i 行包含独立的 \(a_i,b_i,c_i\)，则可完成：
1. 在 j 交换两种子的项（C 得 d_j，D 得 c_j）。
2. 在 i 用 u_i 替换 C 的 c_i，把 c_i 释放给尾列 Y。
3. C 的改动主子式是 \(\begin{smallmatrix}0&\ell^C_i(d_j)\\\ell^C_j(u_i)&\ell^C_j(d_j)\end{smallmatrix}\)，非零；D 的单槽主子式就是 \(\ell^D_j(c_j)\)，非零。
4. 另一尾列 X 在 i 取未用旧项，其它颜色取一个旧项，各位保留二元选择。X 满秩仅约束 T 去掉 i 上一条奇偶式。Y 在 i 取 c_i，其余取 X 的相反旧项。在商空间，\((\bar a_k)_{k\ne i}\) 是一组基。写 \(\bar c_i=\sum_{k\ne i}\lambda_k\bar a_k\)，则 Y 的唯一投影关系在 \(δ\) 方向的余量是常数加上 \(\sum_{k\ne i}\lambda_k x_k\)。此线性函数如果在 X 的合法选择上恒定，那么所有 T 外系数必为零（逐个翻转），而 T 去掉 i 上的系数必须两两相同（成对翻转）。这会迫使 \(\bar c_i\) 与 \(\bar a_i\) 成比例，和原行的独立性矛盾。于是可令 Y 的余量非零。构造上，一次基准检查，必要时再翻转一个 T 外槽或两个 T 内槽即可。

## 二、在 #320 的所有填充中找得到这两种子

沿用 #320 的活跃奇环 T=Z_t，t≥7，h=t−2。参考泛函的活跃部分在 a_{j+1},a_{j+2} 的值为 1，其余活跃 a 取 0；在 a_{o0}=e_h 取 1 仅对一个活跃参考行 j₀。由旧 a_k=e_{k−1}+e_{k−2} 的相邻和方程，对活跃 p 有
\[
f_j(e_p)=[p=j]+[j=h]+[j=j_0].
\]
证明：物理坐标函数 \([p=j]\) 给出要求的相邻和；全部相邻和为零的差函数在整环上恒定；在 e_h 的指定值令常数等于 \([j=h]+[j=j_0]\)。

选活跃 j，使 j 与 j+1 都不属于 {h,j₀}；最多排除 4 个槽，因 t≥7 可选，令 i=j+1。对每条循环种子 D，\(\ell^D_j(e_j)=f_j(e_j)+\alpha_j f_{j+1}(e_j)=1\)，与 α 无关。而在原输入的第 j 行，a_j=e_{j−1}+e_{j−2}、b_j=a_j+δ、C⁰_j=e_j 在物理坐标 i=j+1 全为零。因此这一行另外的满秩基向量中，至少有一个 D_j 在 i 坐标非零（否则全行困在真坐标超平面）。挑这条 D 即可，不用试探复杂补数策略。

取 C=C⁰，u_i=a_i。则 \(\ell^C_i(a_i)=0,\ \ell^C_j(a_i)=1\)，而挑到的 D 给其余两个非零。应用上段引理。此处还能简化：令 X 只在 i 取 b_i、其余取 a；必要时只翻转外槽 o₀。X 始终合法。Y 在 i 取 e_i；其投影关系在 a_{o₀}=e_h 上的系数为 1，因为 e_i、e_h 在活跃部分皆奇权，其它活跃 a 均偶权，而其它外部 a 没有活跃坐标。故翻转 o₀ 恰在两种尾补法之间切换余量 δ，总能取一非零。

## 三、最小性的下界

若所有变化取自 T 外，所有 T 槽上两尾仍各从旧对互补取项，不能都满秩。故修复必须在一个活跃 i 挪动至少一个旧尾项进入某个种子（仅在种子间互换且两尾仍吃旧对，对这个奇块毫无影响）。所有保留种子的结构都强制 \(\ell_i(a_i)=\ell_i(δ)=0\)；该种子只改 i 槽时，换 a_i 或 b_i 都令主子式为零。因此要有另一个色槽被改。若总计至多两种子槽，则要么每条至多一个，刚排除；要么集中在同一条，所有其它列按原位消耗各自项，等价于重开一条，只改两槽，与 #320 的 r≥3 矛盾。故三槽、两色皆最小。

## 实际边界与下一步

#320 的线性下界**不会**自动传递到双种子，恰因为它限制的是每个保留种子的旧尾投影，跨种子借来的色项可以提供新的置换边。#321 任意填充结论依赖循环参量和原 C⁰ 存在；不承诺任意代数种子家族都有恒真对角 \(\ell^D_j(e_j)=1\)。若继续，应找能同时约束种子间借边的构造，或研究上述三槽充要条件在一般池上是否足够。固定 GF(2) 时 #320 尚未给出这一整族，不能把本稿泛化成二元大族。

## 复算记录

同包验证器复用 #320 的精确有限域实现、额外核每条对角、挑助手及重开四列后的逐色逐项消耗。本次 13 个实物输入、195 条真实保留种子；在同一秩 11 实例参数中额外核遍参考附加位置的 7 种选法。

```
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 11 candidate draws
 #321: reference=0, helper=1, colors=(1,2); 2 colors, 3 changed anchor slots; flip external=True
r=4, n=17, q=32: all 15 anchors certified, min finite active support cycle 4, explicit 6-slot repair, 18 candidate draws
 #321: reference=0, helper=3, colors=(1,2); 2 colors, 3 changed anchor slots; flip external=True
r=5, n=21, q=32: all 19 anchors certified, min finite active support cycle 5, explicit 7-slot repair, 32 candidate draws
 #321: reference=0, helper=1, colors=(1,2); 2 colors, 3 changed anchor slots; flip external=True
r=6, n=27, q=32: all 25 anchors certified, min finite active support cycle 6, explicit 9-slot repair, 37 candidate draws
 #321: reference=0, helper=1, colors=(1,2); 2 colors, 3 changed anchor slots; flip external=True
r=7, n=31, q=32: all 29 anchors certified, min finite active support cycle 7, explicit 10-slot repair, 48 candidate draws
 #321: reference=0, helper=2, colors=(1,2); 2 colors, 3 changed anchor slots; flip external=True
r=8, n=37, q=64: all 35 anchors certified, min finite active support cycle 8, explicit 12-slot repair, 47 candidate draws
 #321: reference=0, helper=1, colors=(1,2); 2 colors, 3 changed anchor slots; flip external=True
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 13 candidate draws
 #321: reference=0, helper=1, colors=(1,2); 2 colors, 3 changed anchor slots; flip external=True
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 17 candidate draws
 #321: reference=1, helper=1, colors=(2,3); 2 colors, 3 changed anchor slots; flip external=False
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 22 candidate draws
 #321: reference=2, helper=2, colors=(0,1); 2 colors, 3 changed anchor slots; flip external=False
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 16 candidate draws
 #321: reference=3, helper=1, colors=(0,1); 2 colors, 3 changed anchor slots; flip external=False
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 16 candidate draws
 #321: reference=4, helper=2, colors=(0,1); 2 colors, 3 changed anchor slots; flip external=False
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 21 candidate draws
 #321: reference=5, helper=1, colors=(0,1); 2 colors, 3 changed anchor slots; flip external=False
r=3, n=11, q=16: all 9 anchors certified, min finite active support cycle 3, explicit 4-slot repair, 15 candidate draws
 #321: reference=6, helper=1, colors=(0,1); 2 colors, 3 changed anchor slots; flip external=False
195 total completed anchors: all input/output bases, support bounds and two-anchor repairs checked.
```
