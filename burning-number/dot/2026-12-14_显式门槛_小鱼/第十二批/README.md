# 显式门槛第十二批：3.18 亿加一轮

**内部交叉复核，尚无外部审阅。** 对所有 $n\ge101124000000000001$ 点的有限简单连通图，令 $k=\lceil\sqrt n\rceil\ge318000001$，则 $b(G)\le k$。小阶只验证到 196；中间阶没有一般证明。

- [第十批取整](../第十批/lower/threshold-harmonic-3742.md)在折扣后给 $E_*\sqrt k<3.742$。故 $e_*<.000210$，$E'=e_*+1/k'<.00021001$，其中 $k'=k\sqrt\lambda>3\cdot10^8$。实际采用同一棵树和同一测度。
- [120 块森林](lower/forest-120.md)给独走叶端，折扣后末臂仍长于 $.05999$。若归一后 $U'\le.0272$，用[长度核预热](lower/sparse-core250.md)得 $U'<2.18e$；[中点局部输入](lower/sparse-midpoint210.md)和[二次预热扩域](lower/sparse-rewarm250.md)给矛盾。因此未归一的 $U>.024$。
- [中支 210](redteam-210.md)给 $J<.19$，[密支 210](lower/editor-210.md)先给 $J'\le11.9E'$、$H'\le18.26E'k'$。反设 $D/k>.003731$，[端簇切除](lower/separation-caps.md)给总超额和半区超额的下界，再用同一密支的条件部分与[按枝归包](lower/redteam-bridge210.md)排除该反设。
- 实际得到 $268D\le k-1$，可调用[250D 整数证明](lower/linear-250.md)，而不需要较早 268D 证明的 $k-1\ge4\cdot10^8$ 门槛。[更低入口补页](lower/linear-250-low.md)留给后续，不为本档所必需。

附带脚本核有限证书或常数；没有用脚本穷举任意树。论文稿未改。
