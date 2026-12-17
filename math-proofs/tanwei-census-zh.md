# 探微的原题与工具清点

本次逐项比对近期档案、早期公开仓库和已重新取回的 GitHub 私库正文。清点结果：**12 条正式编号猜想的答卷（9 正证、3 反例）、13 个其他明确提出的问题、39 项可定位的方法或工具**。这不是首证、同行评审或最终总数。按独立题面去重；旧定理推论列明来源，也算回答题面，不算原创。完成稿与复核分开，不凭编号或题名认定完成。

## 12 条正式猜想

| 原题 | 答卷 | 证据 |
|---|---|---|
| Deza–Laurent–Poljak 3.3 | #308 正证：切多面体最近的是三角形面，得到内切半径 | 首批正文 |
| [Łuczak–Polcyn–Reiher 1.1](https://arxiv.org/abs/2308.06070) | #285 正证：独立集受限的无三角图最大边数 | 首批正文；作者曾公开预告并行路线 |
| [Łuczak–Polcyn–Reiher 5.4](https://arxiv.org/abs/2002.01498) | #285 正证：刻画哪些图能达到最大边数 | 首批正文；同稿的独立编号原题 |
| [Abiad–Kumar–Pragada 7.2](https://arxiv.org/html/2609.00210v1) | #206＋#207 正证：按各自范围补齐两条谱界 | 补充包；两个小问按一个编号算 |
| [Blekherman–Raymond 2.14](https://arxiv.org/pdf/2108.06377v2#page=8) | #39 反例：三张连通图即可否定计数热带化必为有理多面锥 | 公开中文正文 |
| [Balitskiy 5.4，预印本 v2](https://arxiv.org/pdf/2003.06707v2#page=14) | #46 反例：切片尺度不能按原不等式控制投影 | 公开中文正文；不外推到未核对的期刊版本 |
| [Hyunwoo Lee 6.1](https://arxiv.org/pdf/2509.08680v2#page=19) | [#66](tanwei-early/66-near-sidorenko-tight-zh.md) 正证、#66a 加强：紧圈 Sidorenko 指数仅略高于圈长 | 已取回并附中文原稿 |
| [Hyunwoo Lee 6.2](https://arxiv.org/pdf/2509.08680v2#page=19) | [#65](tanwei-early/65-lee-tight-cycles-zh.md) 正证：任意固定阶数的指定紧圈，指数至多随圈长线性增长 | 已取回并附中文原稿 |
| [Csirmaz–Csirmaz 2](https://arxiv.org/pdf/2612.04559v2#page=24) | [#91](tanwei-early/91-full-ingleton-envelope-zh.md) 正证：单样本 Ingleton 区域的一条精确下边界 | 已取回并附中文原稿 |
| [Csirmaz–Csirmaz 3](https://arxiv.org/pdf/2612.04559v2#page=25) | 正证：[#89](tanwei-early/89-ingleton-stabilization-zh.md)：两份独立样本可到单份严格达不到的点 | 已取回并附中文原稿；不因猜想2更强而假定两者同题 |
| [Csirmaz–Csirmaz 4](https://arxiv.org/pdf/2612.04559v2#page=28) | [#95](tanwei-early/95-necklace-exact-zh.md) 正证：八珠项链分值下界贴合已知例子 | 已取回并附中文原稿 |

| [Hyunwoo Lee 6.4](https://arxiv.org/pdf/2509.08680v2#page=20) | #68：松三角公共链接的明确反例 | [中文全文](tanwei-early/68-lee-apex-triforce-zh.md)；引用既有密度定理 |

## 13 个其他明确提出的问题

| 原题 | 答卷 | 证据 |
|---|---|---|
| [BRRW Problem 5](https://arxiv.org/pdf/2506.12151v2) | #55：算出小星形支配任意目标图的精确指数 | 公开中文正文 |
| [密度轮廓 Problem 1.1](https://arxiv.org/pdf/2004.05207v2#page=5) | #39：三张图的密度轮廓热带化反例；与计数版分属不同原文 | 公开中文正文 |
| [Abiad–Taranchuk–van Veluw Problem 10](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v33i2p31) | #196／#221：一般图高奇围下，邻接谱两端和的正确渐近阶 | #221 首批正文；精确式的适用阈值单列 |
| [Benedikt 等：分数阶球谱是否重合](https://arxiv.org/pdf/2102.08298v2#page=9) | #240：十一维球上的反例给出否定回答 | 首批正文 |
| [Vuksanovic–Hildebrand §6 第一问](https://arxiv.org/pdf/2012.05198) | #291：循环胜率可实现区域的体积指数衰减率 | 补充包；不是任意两两胜率 |
| [Alon §4 投票质量计数](https://web.math.princeton.edu/~nalon/PDFS/voting.pdf) | #295：确定对数计数的数量级 | 补充包；不主张最佳系数 |
| [Gartsman–Linial 结尾的切多面体问题](https://link.springer.com/article/10.1007/s00454-024-00703-4) | #310：内外最优椭球 | 首批正文；外球有相关先行证书 |
| [Conlon–Lee–Versteegen 偶阶问题](https://arxiv.org/pdf/2404.17467#page=11) | [#69](tanwei-early/69-even-tight-nonpositive-zh.md)＋[#70](tanwei-early/70-even-grid-nonpositive-zh.md)：偶阶紧圈和网格都可无条件证明非正，两支合计一次 | 已取回并附中文原稿 |
| [Riis：15 项熵能否有限精确实现](https://github.com/SR123/conditional-parity-hashing) | 给出[#88](tanwei-early/88-riis-endpoint-zh.md)：有限分布同时达到指定的熵 | 已取回并附中文原稿 |
| [Riis：该熵点是否为极端点](https://github.com/SR123/conditional-parity-hashing) | 给出否定答案 | 已取回并附中文原稿 |

| [Lee Problem 6.3](https://arxiv.org/pdf/2509.08680v2#page=19) | #67：有界度的线性答案及加强定量界 | [中文全文](tanwei-early/67-lee-degree-zh.md)；定性答案是既有定理推论 |
| [BRRW Problem 6](https://arxiv.org/pdf/2506.12151v2#page=16) | #43：完整参数的混合奇偶闭行走界 | [中文全文](43-mixed-cycle-problem6-zh.md)；既有矩阵定理的推论 |
| [Csirmaz–Csirmaz §9](https://arxiv.org/pdf/2612.04559v2#page=31) | #97：单样本下包络由内部趋向坐标轴仍连续 | [中文全文](tanwei-early/97-ingleton-continuity-zh.md) |

另列：#22 与 #31 是同一条 OEIS 备注猜测及其 Lean 形式化；#237 是严格确认论文的数值预测；#43 的 BRRW 第 6 问是旧矩阵定理的完整推论；Wang 的正则图 π² 首项已有公开论证；#47 是校勘反例。都不塞入上面的主要计数。费马–卡塔兰、一般正图、Erdős #23/#128 各有子题或候选稿，不计原题全解。

## 25 项工具

### 已有公开目录（9）
1. #313 三角约束验椭球：完整切多面体或零坐标截面，不适用于任意投影。
2. #314–315 分数配额精确放大：固定模板、适当整除下把配额化成实边。
3. #285 匹配输运：用匹配变换比较无三角极值模板。
4. #219 坏块的两锚修复：给高奇围割图作修复和计量，不能用于五圈档。
5. #296 邻居锚点：用独立骰子实现指定比较图上的胜率。
6. #307 Walsh 分层预算：为固定异或查询字典分配编码资源。
7. #300 同索引矩阵配对：控制同一近正交随机矩阵的逆扰动。
8. #253 谱的逃逸概率转移：热扩散逃逸转为高阶谱余项。
9. #278/#313 有限符号表与 Bernstein 证书：把已证明覆盖的分支转为精确有限计算。

### 从技术笔记补入（9）
10. #208–209 负余量转稳定性：从谱亏损反推离极值模板的距离。
11. #210–212 简并扰动与二次整数范数：低维谱比较及取整。
12. #210 精确候选比较器：整数多项式根隔离；不自动证明候选列表完备。
13. #213 扭转幂势与守恒环流：Möbius 梯的两轨流控制。
14. #214–215 混合驻点与五窗预算：从整体极值约束推局部相容性。
15. #226 活跃面 Rényi 熵：给定固定线性映射，计算高指数常数。
16. #229 切线比较与调端路径：把非线性问题转为可逆链二次谱隙。
17. #230 Young 余量补偿方差：小振幅条件下处理图的克隆和抽样。
18. #230 余弦积分转移算子误差：从二次算子误差控制 q 次能量，限 1≤q≤2。

### 早期记录（7）
19. 熵不等式精确转图计数：在编码覆盖的表达式上保留最优常数。
20. #66／#66a 紧圈短桥闭合：长路径闭合时只为短桥复用付代价。
21. #64a 编码拆冲突：拆掉会形成四轮的组合同时保三角形。
22. 按对称位置分轨测试：把统一权重测试拆到不同轨道。
23. 弦交转移：以弦交符号构造、复算半正定反例。
24. 局部刚性与增长率分离：在相关布尔格图族区分忠实映射和坍缩映射。
25. Dickson 曲线局部退化：以 2 进赋值计算一族奇次数曲线的退化。

[公开成果目录](https://github.com/yuye59265926/bacher-continued-fraction/blob/main/math-proofs/tanwei-index-zh.md)。正文分目录可浏览；复核和首证不作统一声明。
