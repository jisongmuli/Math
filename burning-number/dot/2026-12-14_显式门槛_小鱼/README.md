# 燃烧数猜想：显式门槛压缩至 3400 亿加一轮

内部交叉复核的研究记录，不是投稿稿，也不是完整猜想的证明。设 $k=\lceil\sqrt n\rceil$。本次将充分大阶的精确燃烧上界门槛降至 $k\ge340000000001$，即 $n\ge115600000000000000000001$ 时有 $b(G)\le\lceil\sqrt n\rceil$。已验证的小阶 1–196 不变；两者之间的一般情形未解决。

## 证明链

1. [调和取整](lower/threshold-harmonic.md)：给出同一棵度量树和同一原子测度，误差 $\epsilon<5.89934/\sqrt k$。见[基础取整替代证明](lower/threshold-52-rounding.md)及 [Wu–Lu 定理 1.3](https://arxiv.org/html/2608.18967v1#S1)。
2. [900 块森林引理](lower/forest-900.md)：若标准半径表失败，可取多于 $k/900$ 个叶端，每端沿它们的最小连接包向内独走超过 $0.03129$。有限排列证书核对的是参数盒，不是枚举所有树。见[原森林附录](lower/forest-1400.md)。
3. [稀支估计](lower/sparse10.md)、[扩域](lower/sparse10125.md)、[中支](redteam-middle-wide.md)、[密支](redteam-dense41.md)及[统一端点](redteam-10125.md)：当 $\epsilon\le10.125\cdot10^{-6}$ 时，对同一测度得到 $J\le41(\epsilon+1/k)$。见[根路余长引理](lower/editor-root-loss.md)和[截弧引理](redteam-capped.md)。
4. [线性分离](lower/linear-separation.md)及[低端整数半径分配](lower/legacy-610-350.md)：得到 $610D<k-1$，并覆盖每个整数 $D$ 的范围。小档有[附录 D 的重证](01C-selfcontained.md)。此处沿用上一轮 01AQ、01AU、01AX 的整数配号引理，本目录不重复归档原研究稿。

同目录的 Python 脚本只用来核对有限不等式和常数；全称量词所需的数学归约见正文。此归档未经过外部独立审阅。

较早的替代路线：[1160 块森林](lower/forest-1160.md)、[短枝位移法](lower/dense90.md)、[初版稀支](lower/sparse665.md)。
