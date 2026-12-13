# 显式门槛第三批：108 亿加一轮

**内部交叉复核，尚无外部审阅。** 取 $k=\lceil\sqrt n\rceil$。本批门槛为 $k\ge10\,800\,000\,001$，即 $n\ge116640000000000000001$ 时对全部有限连通图有 $b(G)\le\lceil\sqrt n\rceil$。小阶仍只验证 1–196；结论尚未覆盖一般中间阶。

| 轮数门槛 | 取整 | 森林 | 连续结构与分离 |
| ---: | --- | --- | --- |
| 27,700,000,001 | [4.824](lower/threshold-harmonic-483.md) | [360](lower/forest-360.md) | [稀支](lower/sparse29.md)、[中密支](redteam-29.md)、[分离](lower/separation2065.md) |
| 22,500,000,001 | [4.344](lower/threshold-harmonic-435.md) | 同上 | 同上 |
| 10,800,000,001 | [4.156](lower/threshold-harmonic-416.md) | [256](lower/forest-256.md) | [稀支](lower/sparse40.md)、[中支](redteam-40.md)、[归一密支加强](redteam-chi.md)、[分离](lower/separation55.md) |

最后一行取 $0<\epsilon<.00004$，$E=\epsilon+1/k<.0000401$。使用同一树、同一测度，在归一后的尺度中密支给出 $J'\le25.2E$ 和 $H'\le20.5Ek$；分离给出 $D/k\le55E$，故 $400D\le k-1$。最后用[第二批的整数半径配号](../第二批/lower/linear-400-100m.md)得到真覆盖。证书只核有限不等式，任意树归约见各数学稿。

另有两个独立于大数门槛的归纳结果：[共用旧半径的批量缩树还原](lower/editor-fork-shift.md)和[临界叉借宽度](lower/editor-fork-loan.md)。它们在各自条件下有效；目前没有证明每个首坏树都符合所需缩法。
