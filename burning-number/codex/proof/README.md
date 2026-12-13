# 燃烧数猜想的有限阶证明与复算说明

本包处理的是简单连通图的标准燃烧数。现在得到以下结果。

| 阶数 | 结论 | 证明依据 |
|---|---|---|
| $170\le n\le194$ | $b(G)\le14=\lceil\sqrt n\rceil$ | [独立的有限计算证明](证明.md)，不引用较小平方阶或充分大阶结论 |
| $n=195$ | 在下述 H 下，$b(G)\le14$ | [195 阶的证明](195阶及平方阶障碍.md)，2016 组重心记录全部排除 |
| $n=196$ | 存在生成树可由两条边切成 [清单](cuts.json) 中任一种三元组时，$b(G)\le14$ | 481 组三元组，不依赖 H。一般情形仍有缺口 |

H 指每个 $1\le h\le13$ 的 $h^2$ 点树都能用 $0,\ldots,h-1$ 覆盖。由补叶投影，H 加上本包两份证明给出所有 $1\le n\le195$ 的猜想。195 阶证明没有用 194 阶结论去代替 H。

## 与充分大阶证明的关系

对任意正整数 $k$，若能证明全部 $k^2$ 点树至多用 $k$ 轮，那么同一上界对至多 $k^2$ 点的连通图成立。因此要完成全阶证明，只需但也必须处理每一个平方阶。

原资料 Dot-Business《2026-12-12_全阶证明_双线Max》02/64 给出的门槛是 $K_0=11\,900\,000\,000\,000$ **轮**，依赖该稿列出的若干其他研究稿。本次未独立核完这些依赖。即使接受该门槛和 H，仍须证明
$$
\forall k\in\{14,\ldots,K_0-1\},\qquad \forall T,\qquad
|V(T)|=k^2\ \Longrightarrow\ b(T)\le k.
$$
第一个未解决的平方阶是 $14^2=196$。对 195 点的证明有一步允许两块重复计入一个重心。196 点时路径的总容量已经用尽，不能原样使用这一步。第二篇末尾还证明了一个适用于无穷多个偶数轮的固定等分障碍。均未得到猜想的反例。

## 本次核验

* full.log 记录了 458 项局部复算以及 194 阶整树检查。extra.log 记录补充的 124 项局部复算。两批都用 check.cpp 从头计算。
* reduction.log 记录 195 阶归并，运行中重新编译 layers.cpp 和 terminal.cpp，生成十套临时根片表。导出的 cuts.json 供查阅。归并代码从原始任务和回执重新生成切分条件，不信任 cuts.json 的内容。
* prior_inventory.log 是原 1 至 169 阶离线包的文件及回执核对。这个环节只运行了 --logs-only，未重新执行原包的 --full。原始目录 04 中的 58_s94c.log、58_s97d.log 在本次读取时缺少通过行，哈希也与清单不符。离线 ZIP 内的两份文件与清单一致，187 个文件的核对已通过。原目录未作修改。

原 1 至 169 阶离线包位于用户提供的燃烧数猜想目录下的 Dot-Business/2026-12-12_全阶证明_双线Max/03/38_标准燃烧1至169及解析至186_离线复算包.zip。SHA-256 为 5e89bd6c613b64d60a439a2f0bcb0f2db67ef04f484a3d75a76a3a2ccc6a7155。该包有自己的说明文件，在 Linux 或 WSL 下完整重算的命令为 python3 -B check.py --full --threads 4。

## 复算本包

要求 Python 3.10 以上，支持 C++17 的 GCC 或 Zig。195 阶表使用 x86-64 AVX2 指令。脚本只使用 Python 标准库。本次使用 Windows、Python 3.13 和 Zig 0.14.1。以下命令在本目录执行。第一条重算两组局部任务，第二条核验 194 阶归并，第三条重建和验证 195 阶表。

~~~powershell
python -B boundary.py --jobs 3
python -B combine.py --reuse
python -B reduce195.py --jobs 3
~~~

在本机保留的工作区中，可以使用已安装在工作区内的 Zig。进入 proof 目录后执行以下命令即可。便携压缩包不含编译器。

~~~powershell
python -B boundary.py --jobs 3 --zig ..\.localtool\ziglang\zig.exe
python -B combine.py --reuse
python -B reduce195.py --jobs 3 --zig ..\.localtool\ziglang\zig.exe
~~~

若只想快速检查现有单表、双表回执和整数切分，可用下面两条命令。它们不重算 C++ 递推，也不执行 195 阶的根片归并。

~~~powershell
python -B combine.py --reuse
python -B boundary.py --reuse
~~~

receipt.json 和 extra_receipt.json 记录输入校验值，传输时保留 check.cpp、certificate.json、extra.json 原始字节。若编辑器切换换行符，应从局部任务重新计算。

原资料的方法和代码来源在两篇证明开头列明。结论属于计算机辅助数学论证，尚未经过形式化验证或独立同行评审。
