# 窄件三分范德蒙德：$N_i\ge(28/3)p+3$ 即可

只替换 forest-235.md §F.2 的“先收窄件”。令 $k\ge10^6$, $p\le k/195$，窄件满足 $(28/3)p+3\le N_i<.66k$。与旧稿相同，尚无推进号落入 $[0,.33k+p+1]$。以下每件至多三号、实际总宽度至多 $N_i+\min(W_i,2p)$，不回退。

若现有 $c$ 件已用单号完成，且另有窄件 $W_i\ge2c+1$，就取最小未用的 $r\ge\lfloor N_i/2\rfloor$ 完成该件。所用半径在 $[p,.33k+p]$，超宽至多 $2c+1\le\min(W_i,2p)$。反复至无法进行。令 $\mathcal C$ 为这 $c$ 个单号。余下窄件共 $n$ 件，$c+n\le p$，逐件 $W_i\le2c$。若 $n=0$ 即毕。

纯路径且 $N_i$ 奇数的余件记作三号件，共 $m$ 件，余为双号件。编号 $i=0,\ldots,n-1$，先双号后全体三号；三号件依次附以指标 $I_i=0,\ldots,m-1$，双号件约定 $I_i=0$，恒有 $I_i\le i$。双号件取 $d_i=N_i$（偶）或 $N_i+1$（奇，此时 $W_i\ge1$），令 $S_i=d_i/2-1$。欲按顺序用
\[
                 X_i,\quad Z_i=S_i-X_i
\]
两号；禁集 $\mathcal B_i$ 为所有使第一刀 $2X_i+1$ 落入某个 $J_j$ 的非负整数 $X_i$，故 $|\mathcal B_i|\le W_i$。三号件令 $S_i=(N_i-3)/2$，用
\[
                 X_i,\quad Y_i,\quad Z_i=S_i-X_i-Y_i
\]
三号，不设禁位，即 $\mathcal B_i=\varnothing$。各件均有 $S_i\ge(N_i-3)/2$。三号件的 $Y_i$ 只从 $[0,I_i]\cap\mathbb Z$ 中取，不碰单号。

以 $\Delta$ 表示所有 $2n+m$ 个表达式 $X_i,Z_i$ 和三号件的 $Y_i$ 的范德蒙德行列式。置
\[
 P=\Delta\prod_i\left[\prod_{a\in\mathcal C}(X_i-a)(Z_i-a)
                  \prod_{b\in\mathcal B_i}(X_i-b)\right].
\]
记 $r=\lfloor n/6\rfloor$，头 $2r$ 件设 $\sigma_i=r$，末 $2r$ 件设 $\sigma_i=-r$，中间其余设 $\sigma_i=0$。置
\[
 D_i=2m+1+2(n-1+\sigma_i)+2c+|\mathcal B_i|.
\]
有 $i+2\sigma_i\le n-2r-1$，遂
\[
 D_i+I_i\le 5n-2r-2+4c\le (14/3)n-1/3+4c
 \le (14/3)p\le S_i .
\]
因此若 $X_i\in[0,D_i]\cap\mathbb Z$，$Y_i\in[0,I_i]\cap\mathbb Z$，则 $Z_i$ 必非负，且所有号至多 $S_i<.33k+1$。

证明 $P$ 中 $\prod_i X_i^{D_i}\prod_{i\text{ 三号}}Y_i^{I_i}$ 系数非零。目标总次等于 $\binom{2n+m}2+2cn+\sum_i|\mathcal B_i|$，只看最高次项，故可置所有 $S_i=0$，并略去禁因子中的常数。在 $\Delta$ 的排列展开中，独立的 $Y_i$ 各列用到 $m$ 个不同指数，故对 $Y$ 的总次数至少 $\binom m2$。目标恰为下限，故各 $Y_i$ 列只能分别取指数 $I_i$，且在所有 $Z_i$ 处都只能取 $-X_i$，禁因子亦然。余留的 $2n$ 列指数从 $m$ 至 $m+2n-1$ 依次用尽。提出每列 $m$ 次幂后，余式正是 $X_i,-X_i$ 的范德蒙德，故抽去 $Y$ 后所得多项式为
\[
 \pm 2^n\prod_i X_i^{2m+1+2c+|\mathcal B_i|}
                    \prod_{i<j}(X_i^2-X_j^2)^2 .
\]

只须证 $\prod_i T_i^{n-1+\sigma_i}$ 在 $\prod_{i<j}(T_i-T_j)^2$ 中系数非零。把第二个行列式的幂次顺序倒置，所求各项对应排列 $\pi,\rho$ 满足 $\pi(i)-\rho(i)=\sigma_i$；符号除固定因子外为 $\operatorname{sgn}(\pi\circ\rho^{-1})$。若 $r=0$，只能为恒等。否则 $\pi\circ\rho^{-1}$ 在 $0,\ldots,n-1$ 上的位移仅为 $0,\pm r$；按模 $r$ 分链，每条链上只能是定点与相邻对换，不能出现长圈。恰有 $2r$ 个正位移，故恒有 $2r$ 个对换，符号相同。且这样的排列存在：每链至少六点，取每链最初四点作两个相邻对换，其余固定，按正、零、负位移任取适当的编号排列 $\rho$ 即可。所求系数非零。

按 §F.2 的逐变量拉格朗日插值，前述整数格上必有 $P\ne0$。于是各号互异、避开所有单号与首刀禁位，各双号件超宽至多 $\min(1,W_i)$，三号件宽度和恰为 $N_i$。这给出所需结论。

