# 五槽前移与近满余件收紧：密支 $11.6E$

沿用 editor-trunc.md 的第二档，令 $k\ge10^8$ 可为实数，$0<\epsilon\le e=.000160,\ E=\epsilon+1/k$，$J\le.19$。则
\[
                     J'\le11.6E,\qquad H'\le17.53Ek .                     \tag{1}
\]
上文的 $H'$ 一直指**未扩的**归一储备 2 核长。先按 editor-entry19.md 和 editor-trunc.md 第二档得到 $J'\le12.7E$。这两页原用 $10^{-9}$ 作为 $1/k$ 上限，全部改为 $10^{-8}$ 后相应两个精确核算仍通过。以下是在这之后单独增加的一轮，算式见 editor-116-check.py。

取 $j=12.7E,\ \omega=11.6E,\ K=1.009,\ \omega_0=.001857,\ R_0=1-e,\ u=2.001$。从原核重新扩，editor-trunc.md §1 的拆枝取 $(c_\xi,c_B,l_0,t,w_*)=(2.02,2.04,.00415,.90,.92)$，故每叶储备至少 $2-4.06\omega$，每外枝仍有
\[
                 \min(J',\omega)\ell\le K(f+q),\qquad q=\ell-w .          \tag{2}
\]
取 $\lambda=3.16,\ s=1-\lambda\epsilon,\ s_*=1-\lambda e,\ z=2/\lambda,\ P=2+z$。两遍共用原来的 $\chi,D,x,\Delta_\chi$。

## 1　细化近满余件的额外费用

两遍长径法均用 editor-wings.md §3 的五槽两删，单次压缩只留拓扑点以及长件中去根质量至少 $w_c=.5023$ 的挂点。于是余件含有叶储备，或至少两条这类标枝。后者总质量至少 $2w_c$，故其长度 $l$ 不小于 $l_c=1.0048$，否则由一球全收及 $1+2j/(2-l_c)<2w_c$ 矛盾。前者当然亦有 $l\ge l_c$。三色全标和连根层余件同样至少长 $l_c$。

对这些余件若 $l<2$ 且 $\mu'(V)>Dl$，则必有
\[
 (R_0^2l-1)(2-l)<2j,\qquad l>2-dE,\qquad d=25.72 .                         \tag{3}
\]
第一式因 $M'(l/2)\ge\mu'(V)$，故 $J'\ge(\mu'(V)-1)(1-l/2)$；第二式由左式凹性在 $l_c,2-dE$ 处验算。特别地，不能把全部接近 2 的余件都按原叶储备差值 $4.06\omega$ 收费。

设 $i=\mathbf 1_{\{\chi>0\}},\ t_0=1-i\lambda\epsilon$。按 editor-wings.md (2)，只在 $l<2t_0$ 时可能有正误差，且
\[
       \mu'(V)-Dl\le D\frac{(2t_0-l)^2}{4t_0-l}
                 \le\frac{[(d-2i\lambda)\epsilon+d/k]^2}{2s_*}.
\]
这样的余件至多 $k/[R_0(2-dE)]$ 个。故一槽一层的总费用上界可取
\[
 \Delta_*=\Delta_\chi+\nu_1\epsilon k+\nu_0
 \le (u+\nu_1-2x)\epsilon k+\nu_0,
 \qquad \nu_0=.055,\quad
 \nu_1=\begin{cases}.0266&i=0,\\ .0152&i=1.\end{cases}                    \tag{4}
\]
只须将平方展开，以 $e$ 放大 $\epsilon$、$10^{-8}$ 放大 $1/k$。当 $i=0$ 时同时有 $x=0$。

## 2　首遍也用五槽，不先收有符号亏额

第一遍长件门槛 $a_1=.365$，取 $T=.964,\ \tau_1=.62,\ c_1=1.14$，按 editor-120.md §1 动态取 $T<t<1$，$m=\max(1,M'(t))$。令 $m_1=1+j/(1-a_1),\ \bar m_1=m_1/R_0^2$。则
\[
 g=2m_1-\frac{\bar m_1-a_1}{t-a_1}m>.913 .
\]
这里 $a_1\le(1-\tau_1)T$，两遍的势都直接使用 editor-alpha.md §1，首遍取该节 $\alpha,\rho$ 之和，但指定顶点的**总权**取零。开边上 $\Psi=\alpha+\rho\le(1+c_1)\alpha$，顶点置零不改变权长积分。核径足够时，按 redteam-chi.md §3 消去短枝移位 $X$，因五槽在开边连同投影处的未标长件一并删除，有
\[
 gH+\sum_{\rm 长}
 \left[V_i+\frac{m_1}{D}\Psi(y_i)(D\ell_i-w_i)\right]
 \le \frac52(2+c_1)\bar m_1\Delta_*+m_1+2a_1((2+c_1)m_1-g).             \tag{5}
\]
其中 $H$ 为扩核长，$V_i$ 为该长件对沿延长核积分的 $t$ 球贡献，$y_i$ 是挂点。明确地，短枝连核的带权质量 $Y$ 的下界在原式外多出 $\sum_i\Psi(y_i)(D\ell_i-w_i)$，五槽给亏额系数 $\frac52(2+c_1)$；结合 $(t-a_1)Y\le V,\ V\ge tY-m_1X$ 及长、短球心积分合计不超过 $m(H+Z)$，即得 (5)。

方括号逐项非负：若第二项为负，则必是未标长件，$w_i<w_c,\ a_1\le\ell_i<w_c/R_0^2<t$。置 $C_1=(1+c_1)\bar m_1$；由所有半径下的下行基线，$V_i\ge\alpha(y_i)(t-\ell_i)w_i$。方括号除 $\alpha(y_i)$ 后至少
\[
       (T-\ell_i)w_i+C_1(R_0^2\ell_i-w_i)
       \ge w_c(T-C_1)+a_1(C_1R_0^2-w_c)>.00577 .
\]
故 (5) 可直接去掉整个和。核径不足 $2(t-a_1)$ 仍按三色全标整删，得 $DH\le m+3\Delta_*$。两案均给
\[
             H\le h_1\Delta_*+h_0,\qquad h_1=8.64,\ h_0=3 .               \tag{6}
\]
故 $H'\le H\le17.53Ek$，即使 $J'<\omega$ 也已取得该界。

## 3　第二遍改回短门槛，仍用同一核

以下反设 $J'\ge\omega$。外枝门槛重取 $a=.339$，核未改变。与 editor-trunc.md §3 一样，$H\le hEk,\ h=h_1(u+\nu_1)$ 给出
\[
                   \mathcal L/k\ge 1-[2+h(1+P/(s_*-a))+u]E>.985 .
\]
第二遍用 $\tau=.660,\ c=1.016,\ m_a=1+j/(1-a),\ \bar m=m_a/R_0^2$。取 $B_0=4.566,\ r=.00941$，则
\[
 \tfrac52(2+c)\bar m-3<B_0,\qquad 2-A(s_*,P)<r,\qquad W_+(s_*,P)<4 .
\]
仍有 $1+j/.75<3a,\ K(2+3\lambda)<11.6$。置 $C=(1+c)\bar m$，未标长件负号时可用
\[
              w_c(s_*-C)+a(CR_0^2-w_c)>.001216>\omega_0w_c/R_0^2.
\]
因此第二遍五槽消权和平均均与 editor-wings.md §§4–5 相同；小径则保留三色。令 $u_*=u+\nu_1,\ b=B_0+rh_1$。由 (4)–(6)，$\omega\mathcal L/K$ 的常数项和 $\epsilon k$ 系数可同由以下四项的最大值控制：
\[
 4+h_0(r+z)+(b+zh_1)\nu_0,\qquad
 u_*b+i\,\frac{(u_*h_1z-2b+u)^2}{8h_1z}+\frac{\lambda}{2R_0},
 \qquad
 \frac{(1+z)(2+z+3\nu_0)}{R_0^2},\qquad
 \frac{3u_*}{R_0^2}+u+\frac{\lambda}{R_0}.
\]
第二项在 $i=0$ 时不必取二次式极值，因为 $x=0$。$i=0,1$ 两案四项均小于 $11.28$，从而
$\omega<11.28K E/.985<11.555E$，矛盾。这就证明 (1)。

