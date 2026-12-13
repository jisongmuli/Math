# 显式门槛第十六批：1.29 亿加一轮

**内部交叉复核，尚无外部审阅。** 对任意 $n\ge16641000000000001$ 点的有限简单连通图，若 $k=\lceil\sqrt n\rceil\ge129000001$，则 $b(G)\le k$。小阶仍只验证到 196；一般中间阶未解决。

[整链说明](lower/chain-129000001.md)逐项列出两个尺度、每块长度、切点重复数和最后的整数接口：

- [先拆树再分配半径](lower/threshold-pieces-3401.md)共用一张半径表和一个球价函数 $M$。有 $E_*\sqrt k<3.401$；换到 $k'=k\sqrt\lambda$ 后 $E'<.000299462887$，块数 $N/k'<.000079843$。不把跨块球当作块内球收费。
- [森林端点保留](lower/forest-74-pieces.md)保留短臂和长臂两种入口；[短臂与分数等分取片](lower/sparse-core74-pieces.md)按块付端点费用，再接第十四批的预热和中支得到 $J<.19$。
- [分块密支](lower/editor-forest300.md)给 $J'<.003796$；[端簇切除](lower/separation-pieces-300.md)和[分块末桥](lower/redteam-bridge300-pieces.md)在同一批扩核上完成反证。注意末桥数值用 $Z=.00416$，回到原整数树时用 $Z_I=.004255$。
- $235D\le k-1$ 后由[已补全分案的 235D 配号](lower/linear-235.md)得到覆盖。更强的[220D 配号](lower/linear-220.md)不为本档所必需。

另有无大数门槛的[同步收缩与余点重接](lower/core-parallel.md)、[不要求站点度数的收缩](lower/editor-freestations.md)和[无直径条件的同根配对](lower/editor-station-pairs.md)。同步法能处理一个此前逐个收缩法不能处理的无限树族，但仍不足以推出任意树的完整归纳。论文未改。
