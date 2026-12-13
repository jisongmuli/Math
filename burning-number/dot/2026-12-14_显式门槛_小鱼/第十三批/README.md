# 显式门槛第十三批：2.2471 亿加一轮

**内部交叉复核，尚无外部审阅。** 对所有 $n\ge50494584100000001$ 点的有限简单连通图，令 $k=\lceil\sqrt n\rceil\ge224710001$，则 $b(G)\le k$。小阶只验证到 196；一般中间阶未解决。

1. [更低入口的取整](lower/threshold-harmonic-37475.md)给 $E_*\sqrt k<3.7475$。此处 $E'=e_*+1/k'<.000249994493$、$k'=k\sqrt\lambda>224705057$。
2. [90 块森林](lower/forest-90.md)给多于 $k/90$ 个可用叶端，折扣后末臂仍长于 $.05649$。用[第十二批长度核预热](../第十二批/lower/sparse-core250.md)和[250 档局部稀支与回暖](lower/sparse-midpoint250.md)排除 $U'\le.0272$；应使用本页档位自带的回暖界，而非旧回暖的 $\alpha\ge.018$ 前提。未归一的 $U\ge U'>.0272$，经[中支](lower/core-middle250.md)得 $J<.19$。
3. [密支](lower/editor-250.md)先给 $J'\le12E'$、$H'\le18.3E'k'$。反设 $D/k>.003999$，[端簇切除](lower/separation-caps250.md)给整段及尾段超额的下界，再用[有条件的密支续轮](lower/editor-bridge250.md)和[按枝计亏](lower/redteam-bridge250-soft.md)排除该反设。
4. 因此 $250D\le k-1$，由[第十二批的低入口整数配号](../第十二批/lower/linear-250-low.md)得到标准半径覆盖。

脚本只核有限排列或不等式。证明的适用范围不是全阶；论文未改动。
