# 稀支 $.000065$ 的预热与低段余件价

**统一预热。** 沿用 lower/sparse70.md §1，取 $k\ge10^9,\ 0<\epsilon\le e=.000065$。若 $U\le.012$，则
\[
 U<2.14e=U_0 .
\]
确实，首行仍取 $.012$，其后各行的 $e$ 换为 $.000065$。原来的 $\delta_0,D_b,\lambda_j$ 上界均未增，分片比值除以 $e$ 仍小于 $2.00025$，所以先得 $U<2.19e$。再取 $b=700$ 的新片，$D_b=.182221065$。置 $\delta_0=2\sqrt{2.19e}$，取
\[
 \alpha=.25,\qquad
 \alpha-2.814\delta_0>.18285,\quad \alpha+1.407\delta_0<.284,\quad
 \lambda_0=.265>1-(.988-\alpha)(1-2/700-2.001e).
\]
四次内缩，平均半径取在 $[.85,.999]$，有
\[
 \lambda_{j+1}=\frac{2.19e/.149+8.004e+.25\lambda_j}{1.20}
 \quad(0\le j<4),\qquad
 \lambda_4<.002050 .
\]
受控投影区间为 $[10,D-10]$。同时删直径两端各长 10 的投影原像，不含内侧端点；每端分七段，$.25+5/7<.988$，十四球全收，故端部旁枝总长不超过 $8+\Delta$。连续格中心取在 $[11,D-11]$。以
\[
       g_j=1-30/700-2.001e-(1+2j)\cdot.002050
\]
代入 sparse665.md (5)，$i=225,\ g_i>.03246$，即得 $U/e<2.138587<2.14$。

**低段余件价。** 记 $\delta=2\sqrt{U_0}$，令
\[
 v=U_0^{-1}\int_0^{2.25\delta}(M(s)-2s)_+\,ds,\qquad
 Q_\beta(x)=\frac{\sqrt{x^2+4\beta\delta^2}-x}{2}.
\]
若 $v\le\beta\le1$，则任一长 $\lambda\ge x>0$ 的连通余件，质量超过 $\lambda/R^2$ 的部分至多为
\[
       Q_\beta^+(x)=\max\{Q_\beta(x),\ .234\delta\sqrt\beta\},
\]
也是关于 $x$ 的凸非增函数，故仍可用端点均值。此界可与原 $Q_1(x)$ 分别使用。以下令 $\rho=4.5$。若 $\lambda\ge2R$，(W) 直接给出；否则：

* $\lambda\le(\rho-\beta/\rho)\delta$ 时，$\lambda+Q_\beta(\lambda)\le\rho\delta$。若质量超过 $\lambda+Q_\beta(\lambda)$，由 (W) 在 $\lambda/2$ 以前的正超额严格大于 $\lambda Q_\beta(\lambda)/4$，再由整件全收至 $(\lambda+Q_\beta(\lambda))/2$ 补 $Q_\beta(\lambda)^2/4$，合计严格大于 $\beta U_0$，矛盾。
* $(\rho-\beta/\rho)\delta<\lambda<\rho\delta$ 时，在 $\lambda/2$ 单用 (W)，附加费不超 $\beta\delta^2/\lambda\le\delta\sqrt\beta/(\rho-1/\rho)<.234\delta\sqrt\beta$，若 $\beta=0$ 则为零。
* $\rho\delta\le\lambda<2R$ 时，分别在 $\rho\delta/2$ 与 $\lambda/2$ 用 (W)，附加费不超 $\min(\lambda\beta/\rho^2,\delta^2/\lambda)\le\delta\sqrt\beta/\rho$。

