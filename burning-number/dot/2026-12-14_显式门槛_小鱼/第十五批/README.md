# 显式门槛第十五批：1.569 亿加一轮

**内部交叉复核，尚无外部审阅。** 对所有 $n\ge24617610000000001$ 点的有限简单连通图，令 $k=\lceil\sqrt n\rceil\ge156900001$，则 $b(G)\le k$。有限验证仍只到 196，一般中间阶没有证明。

1. [第十四批的低端取整](../第十四批/lower/threshold-harmonic-3757.md)给 $E_*\sqrt k<3.757$，故 $k'=k\sqrt\lambda>156895921$、$E'=e_*+1/k'<.000299937$。
2. [74 块森林](lower/forest-74.md)给短臂或长臂两条路线。短臂在折扣后仍超过 $.05599$，用[短臂局部分析](lower/sparse-core74.md)及[多标记主体](lower/sparse74-center.md)。长臂超过 $.1855$，以森林的长块数下界代入[长臂分析](lower/redteam-long300.md)，不能以短臂数替代长臂数。结合[长度核预热](../第十四批/lower/sparse-core300.md)均给未归一的 $U>.0292$。
3. [中支 300](../第十四批/lower/core-middle300.md)、[密支 300](../第十四批/lower/editor-300.md)、[两段尾界](../第十四批/lower/separation-caps300.md)及[带条件的末轮](../第十四批/lower/editor-bridge300.md)接[归包矛盾](../第十四批/lower/redteam-bridge300.md)，得到 $D/k\le .003999$。可用[入口降为一亿的 250D 配号](../第十四批/lower/linear-250-100m.md)，不能直接调用入口 1.6 亿的旧版。

另归档[1.94 亿档整链](lower/chain-194000001.md)，以及不依赖大数门槛的[同时缩树站点判据](lower/editor-stations.md)。后者排除若干必有特定旁枝组的潜在首坏树，包括某些连续站点；尚未证明任意树都满足判据。有限核验脚本不代替全称证明，论文未改。
