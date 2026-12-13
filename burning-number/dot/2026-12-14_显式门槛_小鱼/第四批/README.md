# 显式门槛第四批：64 亿加一轮

**内部交叉复核，尚无外部审阅。** 令 $k=\lceil\sqrt n\rceil$。对 $k\ge6\,400\,000\,001$，即 $n\ge40960000000000000001$，有 $b(G)\le k$。小阶验证只到 196；一般中间阶尚未闭合。

- [自适应半径取整](lower/threshold-harmonic-400.md)给出 $\epsilon\sqrt k<3.998$，此处 $\epsilon<.00005$。
- [235 块森林引理](lower/forest-235.md)使失败树导出多于 $k/235$ 个独走长度超过 $.04274$ 的叶端。此引理把预备列的两个互补对夹在普通三行内；75,740 个三元组的核验只证明区间证书。
- [统一预热](lower/sparse-warm.md)、[五万分稀支](lower/sparse50.md)、[中支](redteam-50.md)给出同一测度的 $J<.10$。用[第三批归一密支](../第三批/redteam-chi.md)和[分离引理](../第三批/lower/separation55.md)得到 $D/k\le55E$，其中 $E=\epsilon+1/k<.0000501$。
- [340D 整数配号](lower/linear-340.md)用 $m=k-1\ge4\cdot10^8$、$m\ge340D$；此处两项均满足。

79 亿加一轮档还可只用[第三批 256 块森林](../第三批/lower/forest-256.md)、[四万五千分稀支](lower/sparse45.md)与[第二批 400D](../第二批/lower/linear-400-100m.md)。另档：[有符号整枝估计](lower/editor-signed.md)、[尾段平均改进](lower/chi-average.md)，不依赖它们也能证明本批门槛。实验脚本只核常数和有限证书，论文稿未改。
