# 显式门槛第十四批：1.94 亿加一轮

**内部交叉复核，尚无外部审阅。** 若 $k=\lceil\sqrt n\rceil\ge194000001$，即 $n\ge37636000000000001$，任意有限简单连通图有 $b(G)\le k$。有限验证仍只到 196，中间阶未闭合。

1. [低端取整](lower/threshold-harmonic-3757.md)给 $E_*\sqrt k<3.757$。换算实参数 $k'=k\sqrt\lambda>193994956$ 后，$E'=e_*+1/k'<.000269738$。
2. [82 块森林](lower/forest-82.md)给两个入口：多于 $k/82+1$ 个臂长超过 $.05599$ 的短叶端，或多于 $2\cdot.01039k-\lfloor k/82\rfloor+1$ 个臂长超过 $.1855$ 的长叶端。第二入口用其自身的计数，不替换为 $k/82$。两边均由[局部稀支](lower/sparse-midpoint270.md)得 $U'>2.18e$；结合[预热](lower/sparse-core300.md)得未归一的 $U>.0292$。
3. [中支](lower/core-middle300.md)给 $J<.19$。[密支](lower/editor-300.md)给 $J'\le12.5E'$。反设 $D/k>.003999$，[端簇尾界](lower/separation-caps300.md)给[条件密支](lower/editor-bridge300.md)的入口，再由[按长件归包的联合矛盾](lower/redteam-bridge300.md)排除该反设。
4. $250D\le k-1$，由[路径分隔后的整数配号](lower/linear-250-100m.md)得到覆盖；本档用不到一般的小阶计算。脚本只核有限证书和常数。

另补存[2.2471 亿档的整链说明](lower/chain-224710001.md)。这里是研究归档，未改论文稿。
