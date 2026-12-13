# 显式门槛第二批：372 亿加一轮

**内部交叉复核，尚无外部审阅。** 令 $k=\lceil\sqrt n\rceil$。当 $k\ge37\,200\,000\,001$ 时，可证明任意连通图满足 $b(G)\le\lceil\sqrt n\rceil$。对应 $n\ge1\,383\,840\,000\,000\,000\,000\,001$。有限阶验证仍只覆盖 1–196；中间范围没有一般证明。

| 门槛（轮） | 调和取整误差系数 | 森林块数 | 所用连续估计 | 整数半径分配 |
| ---: | ---: | --- | --- | --- |
| 94,700,000,001 | [5.231](lower/threshold-harmonic-524.md) | [550](lower/forest-550.md) | [稀支](lower/sparse17.md)、[中密支](redteam-17.md) | [400D](lower/linear-400-50.md) |
| 55,910,000,001 | [4.965](lower/threshold-harmonic-497.md) | [450](lower/forest-450.md) | [稀支](lower/sparse21.md)、[中密支](redteam-21.md) | [530D](lower/linear-530.md) |
| 37,200,000,001 | [4.819](lower/threshold-harmonic-482.md) | [390](lower/forest-390.md) | [稀支](lower/sparse2499.md)、[中密支](redteam-25.md) | [400D](lower/linear-400-100m.md) |

最小门槛的接口：$4.819/\sqrt k<.00002499$，同一测度上得到 $H/k\le21.5E$、$J\le40.305E$，其中 $E=\epsilon+1/k$。由[带核尺度的分离估计](lower/separation205.md)及[其低端适用范围](lower/sparse2499.md)，有 $D/k\le2.05J+1.77E$，从而 $400D\le k-1$。到 $D=829$ 可使用[二次小档](../01C-selfcontained.md)；随后使用 400D 配号引理。[可见弧多尺度权](lower/editor-multiscale.md)是后两档共同的输入。

本目录存新增证明片段和独立复算脚本。[第一批](../README.md)说明沿用的背景引理。脚本仅核有限不等式和常数，不代替任意树的数学论证。未改动论文稿，也没有把拟投稿稿或原始资料一并归档。
