# 归一化稀支预热：低高分账的三叉与两排内缩

只需 lower/sparse665.md 的有限度量树和非负有限原子测度，以下**统一令末半径为 $1$**。记总长 $L$，
\[
 M(s)=\max_x\mu(B(x,s)),\quad I(s)=\int_0^s M,\quad
 \Delta(S)=|S|-\mu(S),\quad U=\int_0^1(M(s)-2s)_+\,ds .
\]
仍要求 (W)，即 $0<2v\le |S|,\ v\le1$ 时 $\mu(S)\le|S|I(v)/v^2$。若
\[
 L\ge 9\cdot10^8,\quad I(1)\le1,\quad
 .000065\le e\le.000100,\quad
 \Delta(T)\le2.0005e L,\quad U<.014 ,
\]
则 $U<2.10e$。

原尺度 $R=1-\epsilon,\epsilon\le e$ 时，把所有长度除以 $R$、质量乘 $R$。$M'(s)=RM(Rs),\ I'(s)=I(Rs)$，故 (W) 不变、$U'\le U$，且在 $\mu(T)>k\ge L$ 时，$\Delta'(T)/L'=1-R^2\mu(T)/L<2e$。以下不再加撇号。这里的 $e$ 是固定上界，$\epsilon$ 无须与它同阶。

## 1　预热中也分低高半径

按 (W) 有 $I(s)\ge(1-2.0005e)s^2$，故
$M(.984)\le[1-(1-2.0005e)\cdot.984^2]/.016<2$。
照 sparse665.md (1) 切片，任取 $170\le b\le920$，因根余件亏额至少 $-2$，存在一片
\[
 b\le L'\le 2b+1,\qquad 0\le\Delta/L'\le
 \frac{2.0005e L+2}{L-b}<q:=2.001e .
\]

已知 $U<\bar U\le.014$ 时令 $\delta=2\sqrt{\bar U}$。直接在这一阶段就用 sparse60.md §2 的根前缀：
\[
 v=\bar U^{-1}\int_0^{2.25\delta}(M(s)-2s)_+ds,\quad
 c=\begin{cases}.76&v\le.0676,\\ \max(.8,\sqrt{5v}/2)&v>.0676,\end{cases}
 \quad z=c\delta,\quad\delta_+=\delta\sqrt{1-v}.
\]
该引理只需 $2.25\delta<1$；其中长至多 $2$ 的余件按长支付，长于 $2$ 的用 (W)。有 $2z+\delta_+\le2.566\delta$。

在 sparse665.md (2) 的三叉检验中改取 $f=\delta_+/\sqrt3$。只要
\[
 \alpha>2.31\delta,\qquad \alpha+1.155\delta<1 ,
\]
便有 $\alpha+z-f>2.25\delta$、$\alpha+z+f/2<1$，后式用
$c+\sqrt{1-v}/(2\sqrt3)\le\sqrt{5/4+1/12}$（常数档也满足）。
故可选 $w\in[\alpha-f,\alpha]$ 使
$M(w+z)\le 2(w+z)+f-(\alpha-w)$，否则本段和右三角在高区合计超过
$3f^2/4=(1-v)\bar U$。若有三臂各长 $\alpha$，仅保留每臂长 $w$，即得
\[
 \Delta\ \ge\ \alpha-2z-f\ \ge\ \alpha-2.31\delta . \tag{A}
\]
最后用 $2c+\sqrt{1-v}/\sqrt3\le\max(1.6+1/\sqrt3,\sqrt{5+1/3})$。
所以 $\alpha-2.31\delta>q(2b+1)$ 时全部离径枝高小于 $\alpha$。

## 2　粗片 $b=170$

下列各表在不利方向代 $e=.0001$；$q(2b+1)\le.0682341$。照 sparse665.md (3) 和 sparse-warm.md §1，每窗随机保留一个开段，取
\[
 \lambda_0\ge1-(.984-\alpha)(1-2/170-q),\qquad
 g=\frac{(1-\lambda_0-6/170)^2}{1+\lambda_0-6/170}.
\]
归一化后直接有 $U\le\int_0^1(2s-M(s))_+ds$，故 $U/e\le6.003/g$。下表和后表均有 $\alpha+1.155\delta<.889$。

| $\bar U$ | $\alpha$ | $\alpha-2.31\delta>$ | $\lambda_0$ | $g>$ | $6.003/g<$ |
|---:|---:|---:|---:|---:|---:|
| $.014$ | .615 | .06835 | .636 | .06749 | 89 |
| $89e$ | .505 | .06915 | .527 | .12843 | 47 |
| $47e$ | .385 | .06826 | .409 | .22479 | 27 |
| $27e$ | .309 | .06893 | .334 | .30629 | 20 |

照 sparse665.md (4) 取 $s\in[.83,.999]$ 作两次内缩，再用 (5)：
\[
 \lambda_{j+1}=\frac{\bar U/.169+8.004e+\alpha\lambda_j}{2(.83-\alpha)}
 \ (j=0,1),\qquad g_j=1-\lambda_0-14/170-2j\lambda_2 .
\]
本页所用 (5) 右边均指
\[
 \frac{4.002/i+2.001/i^2}{g_1}+
 \sum_{j=2}^i\frac{2.001}{g_j}\left[\frac1{(j-1)^2}-\frac1{j^2}\right].
\]
| $\bar U$ | $\alpha$ | $\alpha-2.31\delta>$ | $\lambda_0$ | $\lambda_2<$ | $i$ | $g_i>$ | (5) 小于 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $20e$ | .275 | .06838 | .300 | .032617 | 8 | .09577 | 5.5 |
| $5.5e$ | .177 | .06865 | .203 | .007255 | 35 | .20679 | 3.3 |

## 3　细片 $b=920$

另取此片，已知 $\bar U=3.3e$。取 $\alpha=.46,\ \gamma=.094$，
\[
 \alpha-2.31\delta>.37607>.3683841\ge q(2b+1),\quad
 2z+\delta_+<\gamma,\quad \gamma+\Delta<.463 .
\]
片径 $D\ge(.984-\alpha)(1-2/920-q)L'>480$。照 sparse-window2.md §§1–2 的论证取 $r=D/\lceil D/.95\rceil\in(.945,.95]$。其两排收费和邻域球仍合法，因为 $2\alpha<r$、$r+z>2.25\delta$ 且 $r+z+\delta_+/2\le r+\gamma/2<1$。特别，原文的 $\gamma$ 现在只按高区支付，所有长枝的个别物理高度仍小于 $\alpha$。故总离径长之比至多 $\gamma/.945+2q<.1$，每一挂点的 $\alpha$ 邻域所挂枝总长小于 $.463$。

两次内缩用 $s\in[.73,.999]$，即
\[
 \lambda_0=.1,\qquad
 \lambda_{j+1}=\frac{3.3e/.269+8.004e+(2\alpha+4\cdot.463)q+\gamma\lambda_j}
                       {2(.73-\gamma)},\quad j=0,1.
\]
有 $\lambda_1<.00942,\lambda_2<.002726$。两端长 $6$ 内投影的离径枝总长仍至多 $12\gamma+2\Delta$；中间取 $\lambda_2$。故
\[
 g_j=1-(14+12\gamma)/920-2q-(1+2j)\cdot.002726,\qquad i=160.
\]
此时 $g_i>.10811$，(5) 小于 $2.097578$，证毕。
