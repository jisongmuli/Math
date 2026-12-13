# $220D$：私格内的穿行长度与错列退额

**命题。** 设 $T$ 是至多 $k^2$ 个点的非空整数树，$m=k-1$，
\[
  \Pi(j)=\max\{|X|:\ \forall x\ne y\in X,\ d_T(x,y)\ge2(m-j)\},
  \qquad D=\min_{0\le j\le m}\{1+j+(k-\Pi(j))_+\}.
\]
若 $m\ge10^8$ 且 $m\ge220D$，则半径 $0,\ldots,m$ 各至多一枚的顶点球足以覆盖 $T$。$m\ge250D$ 用 linear-250-100m.md，以下 $m<250D$，故 $D>400000$。

下文使用 linear-530.md §§1–2、§§4–5 的核与计边，linear-280.md §§1、3 的带退号交换，linear-250-100m.md §1 的分隔路，linear-235.md §1 的开局记号与均配。不调用 $235D$ 定理结论。区间均左闭右开，所有小数均指有理数。

## 1　私格扣去打包点的连通成本

核记作 $K$，其边数 $E\le2Dk$。在核点及原标记中作半径 $R$ 的最优打包，所含非标记核点记成 $z_1,\ldots,z_T$（下文 $T$ 改表此数）。其两两距离大于 $2R$。把混色覆盖按实际半径移心后，限制在核上的球若有非空贡献，均为中心在核、半径 $\tau_i\ge2R-\rho>\xi k$ 的球，且 $R>\xi k$。从中取包含意义下极小的覆核子族。证明其球数 $P_0$ 满足
\[
                 P_0\le 4D/\xi-T/2+1 .                        \tag{1}
\]

先设子族至少两个球。将核实化，按 $d(y_i,\cdot)-\tau_i$ 最小分格，$y_i$ 为球心，平局按固定顺序。即使边内有未被覆盖的点，仍照此分配。每格含从本球心到本格任一点的全路。每条实边内来自同侧的函数斜率相同，故每侧只可能有一个获选者；各格的闭包 $C_i$ 彼此不共正长，$\sum_i|C_i|=E$。本球有仅自己覆盖的核顶点 $u_i$，所以在 $u_i$ 和 $y_i$ 严格胜出。任一与异格接触的分界点 $v$ 有异球同价，比较 $u_i$ 的严格不等式得
\[
         d(u_i,v)+d(v,y_i)>\tau_i .
\]
令 $P_i=[u_i,y_i]$，$a_i=(\tau_i-|P_i|)/2\ge0$，则分界点距 $P_i$ 至少 $a_i$。特别地 $|C_i|\ge |P_i|+a_i\ge\tau_i/2$。

若 $T\ge2$，取所有 $z_j$ 的最小连接树 $W$。从每个点沿通往另一点的路取前 $R$ 步，得 $|W|\ge TR$。令 $H_i=W\cap C_i$。对于没有分到任何 $z_j$ 的格，有
\[
                        2|C_i|-|H_i|\ge\tau_i .               \tag{2}
\]
若 $|H_i|=0$ 已知。否则 $H_i$ 每个叶均为分界点：内点处的叶必为 $W$ 的叶，即某个 $z_j$，它将分到本格。若 $H_i$ 交 $P_i$，当 $a_i>0$，取一条经过交点的两叶路，其两端在 $P_i$ 外各走至少 $a_i$；故 $|C_i|\ge|P_i|+2a_i$，$a_i=0$ 时亦然。若两树距离 $r>0$，则 $|C_i|\ge |P_i|+r+|H_i|$。当 $r<a_i$，最近点不是 $H_i$ 的叶，沿 $H_i$ 两向各走至少 $a_i-r$ 到叶；当 $r\ge a_i$，仅前两项便够。故 (2) 成立。至多 $T$ 个分到点的格仍有 $2|C_i|-|H_i|\ge\tau_i/2$。求和得
\[
         (P_0-T/2)\xi k\le 2E-|W|\le 4Dk-TR .
\]
这比 (1) 稍强。$T=0,1$ 只用 $|C_i|\ge\tau_i/2$ 即可；若只有一格，因下文 $T\le2.15D$ 亦然。

## 2　两个配号改动

本节 $B\ge10^4$。照 linear-235.md §1 的 (1)–(3)：$A=d+\gamma,\ F=B+t,\ d'=A-t,\ \Gamma=\gamma-t$，预定红号降档 $[p,p+B)$。取得 $b\le F,\ n=F-b,\ l=\max(n,2b+t+2)$ 后，仅改变开头 $U$ 组的两个低号。$b=F$ 时把红号前移到开头，实际红半径只会增大，可照常付清；以下 $n>0$。

### 2.1　$A\le 2B/3+20$

取 $t=0$，证明可使 $p\le2B,\ p+A\le4B/3+42$。当 $A\le B/3+40$，用 linear-250.md §2 第 III、IV 档。否则取
\[
 p=\lceil4B/3\rceil-A+32,\qquad X=B-p .
\]
有 $X>0,\ 3X\le B-2,\ A\ge2X+2,\ A-X\ge B/3+32$。当 $p\ge l$ 直接用基准号；当 $p<n$ 沿用 linear-235.md §2.1 的错列，只需上述前三个不等式。

若 $n\le p<l$，只在 $p\le i<l$ 的甲第一包少 $n$，共 $w=B+X-2n+2$ 处。$n\ge B/2$ 时 $w\le A-\lceil n/2\rceil$，所以取 $[n,A)$ 的单号，余下缺口从 $[0,\min(A,n))$ 顶端首尾配对足够。

下设 $n<B/2$。若 $n<X$，令 $u=p-n>n$，有 $b>p$。将 $n\le i<p$ 的甲第一号改为 $A+i-b$（负号不发），全在 $A$ 以下，腾出 $[A+n,A+p)$。将 $i=p+j,\ 0\le j<w$ 的甲第一号循环改为
\[
                      A+p+((j+u)\bmod w).
\]
前 $w-u=2X-n+2$ 处不缺，末 $u$ 处各少 $n+w-u=2X+2\le A$，腾出的号恰足。

若 $X\le n<B/2$，令 $u=b-n=B-2n>0$，则 $p\ge b$。将 $n\le i<b$ 的甲第一号改为 $A+i-b$，$b\le i<p$ 的改为 $A+n+i-b$，腾出 $[A+p-u,A+p)$。仍作上述循环。末 $u$ 处各少 $n+X+2$，腾出号最小为 $A-X+2n\ge n+X+2$。前 $s=w-u=X+2$ 处各少 $Y=n-u$，只须考虑 $Y>0$，即 $n>B/3$。此时可用 $[0,C)$，$C=A-u\ge s$。

* 若 $2C-s\ge2Y+2$，用顶端 $s$ 枚均配。
* 否则 $2n>2A-X-4\ge 2B/3+X+60$，故 $C>2s$。又 $2(C-s)-Y=2(A-X)-B+n-4>0$，故顶端 $2s$ 枚首尾互配，每对宽 $4(C-s)\ge2Y$。

以上两个动作均在连续的前 $s$ 处作，不动后 $u$ 处。

### 2.2　$2B/3+20<A\le1.20B$

取
\[
 t=\left\lfloor\frac{6A-4B-60}{13}\right\rfloor,\qquad
 X=\left\lfloor\frac{B-2t-12}{3}\right\rfloor,\qquad p=F-X .
\]
则 $1\le t<B/4,\ X>0$，有
\[
 \begin{split}
  3X+2t&\le B-12,\qquad
  A\ge\max(4t+X+4,\ 2B/3+13t/6+4,\ 2X+5t/2+4),\\
  2A&\ge B+4t+X+4,\qquad A+p\le 4B/3+23t/6+20 .            \tag{3}
 \end{split}
\]
直接代入 $2B/3+13t/6+10\le A<2B/3+13t/6+73/6$ 即得。以下 $C=A-t$。

**$p<n$。** 因 $b<X$，有 $l=n$。记 $w=n-p=X-b$。前 $p$ 个乙组第一号取 $A+i$；第 $t\le i<p$ 处第二号取 $C+p+i$，由 $p-t=B-X\ge2b+2$ 足够。第 $0\le i<t$ 处第二号以 $C+i$ 为基准，另用 $[A-2t,A-t)$ 的 $t$ 枚均配，因 $2C-t\ge2(t+2b+2)+2$。恰用尽 $[A-2t,C+2p)$。

后 $w$ 个乙组仅用 $[C+2p,C+2n)$ 和底段 $[0,A-2t)$。令 $i=p+j$。若 $2b\le X$，基准号取 $C+2p+2j,C+2p+2j+1$，少 $X-j,X+2b+1-j$；若 $2b>X$，基准号取 $C+2p+j,C+2p+w+j$，少 $X,3b+2$。与 linear-235.md §2.1 完全同缺口，且 $A-2t\ge2X+2$，故把该处补号上界由 $A$ 换成 $A-2t$ 即可。甲组仍用原两列。

**$n\le p,\ l\le p$。** 沿用 linear-235.md §§3.1–3.2。确实所有乙都在红号前，$n\le i<l$ 的甲也全在红号前，其余甲的基准号即使在红号后也足额；而 (3) 蕴含该稿的 (5)。

**$n\le p<l$。** 此时 $l=2b+t+2,\ w=l-p=2b-B+X+2>0$，故 $b\ge X+t,\ n+t\le p$。将乙第一号改为 $A+i$，占用原甲开头 $t$ 个第一号；把 $n\le i<n+t$ 的甲第一号改为 $C+i-n$，恰用乙腾出的 $[C,A)$。这些甲第一包少
\[
                   S=n+t-b=2t-w+X+2 .
\]
若 $S>0$，取 $[S,S+t)$ 补；因 $S+t+w=3t+X+2\le C$，与 $[C-w,C)$ 不交。其余早到的甲以及全部第二包均足。

尚有 $p\le i<l$ 的甲第一包各少 $n$。若 $w\le C$，用 $[C-w,C)$ 均配，因 $2C-w\ge2n+2$。若 $w>C$，则 $S\le0$，低段尚未用于补号，把这 $w$ 个甲第一号改成 $C+n+i$、乙第二号改成 $C+p+i$，只是重排了 $[C+p,C+l+n)$。现在各乙第二包少 $w$，取 $[C-2n,C)$ 首尾互配。确有 $2n+w=B+2t+X+2\le2C$，故 $2n<C$ 且每对宽 $4(C-n)\ge2w$。

## 3　统一参数

记实现 $D$ 的指标为 $h$，$a=D-1-h,\ \rho=m-h$。置
\[
\begin{gathered}
 \eta=(1+h)/D,\quad q=\lceil13.58D\rceil+1+h,\quad R=m-q,\quad
 M=\lceil2.433D\rceil,\quad U=\lceil2.737D\rceil,\\
 \xi=.8719,\quad C_q=28.161,\quad c=32.32,\quad
 \lambda=\lceil cD/220\rceil,\quad \gamma=\lambda+1,\qquad
 g=\gamma/D<\bar g=.14692 .
\end{gathered}
\]
记 $\nu_R=k-d=k-a+f$，$L_0=1+h+d=D-f,\ \beta=L_0/D$。于是 $2R-\rho>\xi k,\ 2q+1-h<C_qD$，核内打包点数 $T\le\max(1,2Dk/R)<2.15D$。沿用 linear-530.md §2，预留可取 $0\le\sigma\le2.81D$，因 $C=2q-2h+\sigma<35D<\rho-\sigma,\ S-2\sigma>C$。该稿 (3) 保留 $-h$ 项即
\[
         0\le Q-fS\le L_0 k+f(2q+1-h+\sigma).
\]
取 $\sigma=0$ 得 $\beta\ge-C_q/(220-C_q)>-.1468$，故 $L=L_0+\lambda>0$。取
\[
                   P=\lceil4.588D-T/2\rceil ;
\]
因 $4/\xi+1/D<4.588$，由 (1) 它足保核。

若 $d\ge13\gamma/7+3$，取全蓝 $B=\Gamma=0$，仍用 linear-340.md §§4–5。否则 $A=d+\gamma<.421D$，有红，取：

* 若 $A\le1.20\lfloor.294D\rfloor$，取 $B=\lfloor.294D\rfloor$，用 §2.1 或 §2.2，$t<.073D$。
* 否则 $.3527D<A<.421D$，取 $B=\lfloor.22D\rfloor,\ t=\lfloor A/4-.001D\rfloor,\ p=B+t$，用 linear-235.md §3；该稿 (5) 及 $1\le t\le.49B$ 均成立。

有红时 $0\le t<\gamma,\ 2t\le d$ 当 $t>0$，$U>4F$。令 $S_0=2L$。验证 $S_0+F+(F-A)_+\le U$：若 $F\le A$，上界为 $[2+2\bar g+.368]D$；若 $F>A$，左端除 $D$ 至多
\[
 \beta+\eta+\bar g+2B/D+2t/D\le 2+\bar g+.588<2.737,
\]
因为 $t=0$ 时 $\beta+\eta\le2$，$t>0$ 时 $\beta+\eta=2\beta-d/D$。

## 4　交换及结账

有红时以 $B_*$ 表示 $.294$ 或 $.22$。有 $p+B\le3B\le D-2$。取
\[
 (\Delta_*,\tau)=
 \begin{cases}
 (4B_*/3+23r/6,\ r),& B_*=.294,\quad r=t/D\in[0,.073],\\
 (B_*+v+v/4-.001,\ v/4-.001),&B_*=.22,\quad v=A/D\in[.3527,.421].
 \end{cases}
\]
于是 $A+p\le D\Delta_*+42,\ \Gamma/D\le g-\tau+1/D$。仍用 linear-235.md §4 十六批带退号交换，每批只用新的贪心最优分割，$B_i=\lfloor iB_*D/16\rfloor$。旧格数不超 $\nu_R=k-d\le k+1.147D$，新格数不超 $k$，路径分隔的两端预算仍为 $t_0=2\lceil\log_3(2.1k)\rceil,\ t_0/D<\omega=.000095$（$2.1k<526D$）。交换另取 $\xi_0=.8674$，因为 (X.1) 的分母是 $k-2q+p+B_i\ge k-2q>\xi_0 k$，不能直接套保核的 $\xi$。由 $D-1-p-B_i-d\ge z_iD$ 得到截至第 $i$ 批未达标时的节省数除 $D$ 的下界 $x_i$：
\[
 \begin{gathered}
 z_i=1-\Delta_*-iB_*/16+g-.000110,\qquad
 \theta_i=\frac{\xi_0(B_*/16-\omega-.000003)}
                 {1-\xi_0((i-1)B_*/16-.000003)},\\
 x_i=(1-\theta_i)x_{i-1}+\theta_i z_i-\omega,\qquad x_0=0 .
 \end{gathered}
\]
均有 $z_i>g,\ 1-z_i-\xi_0 B_{i-1}/D>0$。因 $x_{16}-g$ 随 $g$ 递减，先取 $g=\bar g$，再对仿射的 $r$ 或 $v$ 验两端。两档均有 $x_{16}-g+\tau-1/400000>.000079$。故可保留恰 $B$ 红与 $k-d-\Gamma-B$ 蓝的混色覆盖。

按 (1) 保留全部红球并补蓝至 $P$。记 $d'=d+\Gamma,\ J=q-P-B,\ e=2M+P+B-d',\ s=q+2M$。因 $T\ge f=(1-\beta)D$，有
\[
 \frac{J-e}{D}\ge 13.58+\beta+T/D-2(4.588+2.433)-4/D
                 -2B/D+\Gamma/D>.023 .
\]
末式用两有红档 $t/D<.073,.105$ 及 $g>32.32/220$，或全蓝 $B=\Gamma=0$。有 $P+B+\Gamma-f>0,\ 2B<U<e<J,\ 8.69D<J<11.1D$。

按 linear-340.md §3 先去已付标记、再固定分组。linear-530.md §4 的双向计边中用上节保留 $-h$ 的 $C_q$；又
\[
 \frac{3(P+B+\Gamma)+T+d+6}{D}-1<14.37 ,
\]
因为 $3P+T\le3\cdot4.588D+3$，有红 $d<.274D$、全蓝 $d\le D$。若合格组不足 $GD$ 个，其余普通组各收满 $n_H(L_0+w')$，故
\[
 \frac{kw'}{D^2}\le(1-\beta)C_q+(14.37+\beta+4G)(\beta+w'/D).
\]
紧组 $w'=\lambda$ 取 $G=2.885,\ w'/D\le\bar g$，松组 $w'=\lceil.4D\rceil$ 取 $G=11.1,\ w'/D\le.400003$。两次 $\sigma=2(L_0+w')\le2.81D$。在 $\beta=-.1468,1$ 两端的右侧最大值分别小于 $32.31<32.32$ 和 $83.68<.4\cdot220$，由凸性均矛盾。故紧组至少 $U+\gamma$ 个（全蓝所需，且 $S_0+2\gamma<U$），松组至少 $J$ 个。

紧组依上法支付；后面活动高号用偏移 $d'+U-B,d'+J-B$，足供松组的近对 $\Delta\le2d+.801D$、其他对 $\Delta\le2d+9.201D$，实际低号拼成 $[d'+2U,s)$。模链余表仍有 $7s<m$ 及 $.5-s/m-kD/(mM)>.00059$，按附录 D.3 覆盖。数字比较附 linear-220-check.py。

