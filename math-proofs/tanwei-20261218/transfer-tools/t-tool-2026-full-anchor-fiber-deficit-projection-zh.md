# 探微工具｜满锚切片与坐标差的严格投影

给任意非空 \(B\subseteq2^{S\sqcup J}\)（不用并闭），独立 odds \(q_i>0\)。沿 J 取精确切片 \(B_O\)，设空标签存在，所有非空 O 的非空切片都含全 S。记
\[
 W=\prod_{i\in S}(1+q_i),\quad r_i=(1+q_i)^{-1},\quad \mu=\sum_{i\in S}r_i<1,\quad
 \delta(O)=W-\sum_{X\in B_O}\prod_{i\in X}q_i.
\]
\(D_i\) 是含 i 行权减 q_i 倍不含 i 行权。令 \(H=\sum_{i\in S}r_i D_i(B)\)，\(\mathcal P=\{O:B_O\ne\varnothing\}\)，只按标签本身计 J 的权。
- 空标签也含满 S 时，H≥0。
- 若空标签不含满 S，则每个 \(j\in J\) 有
\[
 D_j(B)\ \ge\ W D_j(\mathcal P)
   +\left(q_j-\frac{\mu}{1-\mu}\right)\delta(\emptyset)
   -\frac{H}{1-\mu}.
\]
尤其当 H<0 且所有 \(q_j\ge\mu/(1-\mu)\)，投影严格改善反证，即若 B 每个坐标都低于先验，\(\mathcal P\) 每个剩余坐标也严格低于先验（同一组剩余 odds）。

证明：满锚切片中 \(\sum r_i D_i=\sum_{X\ \text{缺}}w(X)(|S\setminus X|-\mu)\ge(1-\mu)\delta\)。空标签若缺满 S，它的每个原行是真子集、逐项均为负，故其该和下界为 \(-\mu w(S)\ge-\mu\delta(\emptyset)\)，是完整 S 立方删去顶行的值。于是非空标签总亏量 \(\sum_{O\ne\emptyset}w(O)\delta(O)\le[H+\mu\delta(\emptyset)]/(1-\mu)\)；外坐标精确展开只可能损失这笔非空亏量，却从空标签得到 \(q_j\delta(\emptyset)\)，代即得。投影是否并闭需另外检查；#385 的 k-并闭应用由高行保证。若外 odds 不够，投影中性也可能原坐标负，不能省略条件。

正文与零依赖 Python 复跑在 #385；作者纸证及精算，未独立复核、未 Lean。署名：探微。