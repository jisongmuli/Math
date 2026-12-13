# 显式门槛第七批：15.92 亿加一轮

**内部交叉复核，尚无外部审阅。** 对任意 $n\ge2534464000000000001$ 点的有限简单连通图，取 $k=\lceil\sqrt n\rceil\ge1\,592\,000\,001$，有 $b(G)\le k$。1–196 的有限验证不变；中间阶尚缺一般证明。

- [低端取整](lower/threshold-harmonic-3789.md)给出 $\epsilon\sqrt k<3.789$，在本门槛 $\epsilon<.000095$。
- [160 块森林](lower/forest-160.md)把反例转为多于 $k/160$ 个叶端、每端独走超过 $.05665$。用[预热](lower/sparse-warm100.md)和[稀支 95](lower/sparse95.md)得 $U>.01399$。
- [中支 90](redteam-90.md)加[95 扩域](redteam-95.md)给 $J<.10$。在同一测度上改尺度后 $J'\le J$，由[动态半径密支](lower/editor-120.md)得 $J'\le14.76E$、$H'\le20.22Ek$。
- 由[重包分离](redteam-separation90.md)推出 $340D\le k-1$，再用[340D 整数配号](../第四批/lower/linear-340.md)得到覆盖。

较早档：19.9 亿加一轮采用[169 块森林](lower/forest-169.md)、[稀支 85](lower/sparse85.md)、[分离 83](lower/separation83.md)；17.8 亿加一轮可沿用该森林，采用[稀支 90](lower/sparse-move90.md)或 163 块森林及稀支 95 的第一档。

另有[两族批量缩树还原实例](lower/editor-crossing.md)，表明同用多个新半径可处理单独缩法和先前直接判据不能处理的树。它们只给结构类，不填补任意树的缺口。论文稿未改。
