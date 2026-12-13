# 密支 $.000300$ 条件接口：短尾平均同时限制总亏额和分离面积

在 editor-300.md 的假设下，记 $Z=.003999,\ e_0=.00030001,\ R_0=1-e_0$。已知 $E\le e_0,\ k'\ge10^8,\ J'\le12.5e_0,\ H'\le19.2e_0k'$。沿 separation-caps300.md 的记号，
\[
 g(v)=(M'(v)-1)_+=R f(Rv),\quad T_{\rm 尾}=\int_{.509}^1g,\quad
 j=J'/Z,\quad Q_b=\int_0^{.8499}(f(R-Zt)-b)_+\,dt.
\]
本页假设
\[
            T_{\rm 尾}/Z>.370+Q_{.49},\qquad j>.493+Q_{.88}.          \tag{1}
\]
第一式可放宽至 $.330+Q_{.49}$。以下推出
\[
 .493<j<.880,\qquad j-Q_{.983}<.852,\qquad
 r_0=\inf\{v:M'(v)>1\}>.61                                      \tag{2}
\]
以及末节的扩核、长件总量；不另作分包与整数配号。所有数字可用 editor-bridge300-check.py 精确核验。

## 1　两轮共用同一归一化及同一扩核

取 $\Omega=25e_0=.00750025\ge2J'$，仍写 $q_i=\ell_i-w_i,\ A_i=f_i+q_i,\ A_i^*=\min(A_i,\Omega\ell_i)$。在原归一树上按 editor-bridge250.md §1 的办法，长界 $1.012$ 改 $1.018$，即扩出所有 $A_i<\Omega\ell_i,\ w_i>1,\ \ell_i>1.018$ 的原外枝共同柄，取
\[
    (\omega_0,c_\xi,c_B,l_0,t,K,w_*)=(.00751,2.05,2.11,.018,.90,1.037,.88).
\]
仍按 editor-trunc.md §1。有 $A_i^*\ge J'\ell_i/K$，每条低损枝 $A_i<\Omega\ell_i$ 皆长不超过 $1.018$。若 $w_i\le1$，更有 $\ell_i<1/(1-\Omega)<1.008$。每叶储备至少 $2-4.16\Omega$。记扩核长 $H$。有
\[
 \sum_{\rm 全}q_{i,+}\le u e_0 k',\qquad
 \sum_{\rm 全}q_{i,-}\le H+\sum_{\rm 全}q_{i,+},\qquad u=2.001.
\]

本页所有位移用**固定上界** $e_0$，不取随原树变化的 $\epsilon$。取
\[
 \lambda=3.1,\quad s=1-\lambda e_0,\quad z=2/\lambda,\quad P=2+z,
 \quad\chi=(1-I'(s)/s^2)_+,\quad D_\chi=1-\chi,\quad x=\chi/(2e_0).
\]
由 $D_\chi\ge R_{\rm eff}^2=\lambda_{\rm disc}R^2=(1-\epsilon)^2\ge R_0^2$，有 $0\le x\le1$，且 $\Delta_\chi\le(u-2x)e_0k'$，见 redteam-chi.md §2。置
\[
 y=\left(\frac{\int_s^1 M'(v)\,dv}{1-s}-1\right)_+\in[0,1+zx].
\]
由 $R(1-s)<.8499Z$，作变量替换后，对任意 $b\ge0$ 有
\[
 Q_b\ge Z^{-1}\int_s^1(g(v)-Rb)_+\,dv
            \ge \frac{\lambda e_0}{Z}(y-b)_+.                       \tag{3}
\]

两轮分别记为 I、II。第 I 轮无额外假设，第 II 轮在已证 $M'(.509)\le1$ 后重新选阈值计算。每轮均用两遍五槽，几何与 editor-116.md §§1–3 同。取先验 $j_*=12.5e_0$（非 $j$）。两轮的首遍均为
\[
 (a_1,T,\tau_1,c_1)=(.365,.964,.62,1.14),\qquad (h_0,l_c,d)=(3.2,1.00855,25.5).
\]
余下参数为：

|轮| $w_c$ | $(a,\tau,c)$ |$(h_1,B_0,r)$| $\mathcal L/k'>$ |
|---|---:|---|---|---:|
|I|.5039|$(.34465,.6545,1.03)$|$(9.16,4.624,.018)$|.970|
|II|.50001|$(.33865,.661,1.014)$|$(9.11,4.54,.0062)$|.970|

第一轮两遍 $m_a=1+j_* /(1-a)$，第二轮两遍 $m_a=1$（首遍换用 $a_1$）。第二轮有两标枝的余件长至少 $l_c$，否则由 $M'(l_c/2)\le1<2w_c$ 矛盾。三色非叶余件均可照 editor-300.md §1 的实长凹式处理。余件长 $l\ge l_c$ 时验两个端点 $l_c,2-de_0$，超过 $2-de_0$ 者仍付二次误差。因 $e_0$ 固定，一层一槽可统一用
\[
 \Delta_*\le b_x e_0k',\qquad b_x=u+\nu-2x,\qquad
 \nu=\begin{cases}.0495&x=0,\\ .0285&x>0.\end{cases}
\]
只需验 $\nu>(d-2\lambda{\bf1}_{x>0})^2e_0/[2R_0s(2-de_0)]$。

两轮动态首遍分别 $g_{\rm 动}>.86377,.86254$，按 editor-116.md (5)–(6)，令 $h=H/(e_0k')$，有
\[
 h\le h_1 b_x+3.2/30000<18.8,\qquad H<.0057k',\quad
 \mathcal L/k'\ge1-[2+18.8(1+P/(s-a))+u]e_0>.970 .
\]
其中 $1/(e_0k')<1/30000$，$\mathcal L$ 是本轮第二遍全部长件的总长。

## 2　以实际末尾平均保留核长系数

记 $N=(e_0k')^{-1}\sum_{\rm 长}A_i^*$，$\mathcal S=e_0N/Z$。先证两种上界。在一切核径下，
\[
                    N\le yh+u+1.571 .                              \tag{4}
\]
确实，全枝恒等式 $\sum A_i=F_1(K_{\rm 核})-H+\Delta'$ 仍成立。若核长不足 1，先向全树扩至 1，仅为积分用。沿核积分半径 $v$ 的球质量，得
\[
 F_1(K_{\rm 核})\le M'(v)\max(1,H)+(1-v)\mu'(T).
\]
对 $s\le v\le1$ 均匀平均，$A_i\ge0,\ \mu'(T)\le k'/R_0$。因 $P/30000+\lambda/(2R_0)<1.571$，即得 (4)。

长径 $\,\operatorname{diam}K_{\rm 核}\ge2(s-a)$ 时，第二遍按 editor-wings.md (5) 及 editor-bridge250.md §2，逐项允许 $-\lambda e_0 q_{i,-}$ 的去权代价。确实，$K(2+\lambda)e_0<.493Z<J'$；未标低重时的替代下界分别 $>.004017,.004633$，均超过 $\omega_0w_c/R_0^2$。于是
\[
              N\le (y-1+r)h+B_0 b_x+ux+1.571 .                     \tag{5}
\]
这里球心积分上限直接用实际的 $M'(v)$，无需先截到 1；将 $A,W_+$ 的半径降至 $s$ 后，关于该质量均为仿射，在平均后再换到 $1+y$，最后以 $P$ 计算 $\bar m-s$ 所乘的质量及 $W_+$。有 $2-A(s,P)<r,\ W_+(s,P)<4$；回补 $\chi\mathcal L/(e_0k')\le ux$。其它费用为
\[
 4/30000+\lambda(18.8+u)e_0+\lambda/(2R_0)<1.571 .
\]
短径则由三色全删 $D_\chi H\le P+3\Delta_*$，因 $y\le1+zx,\ u+\nu<\lambda$，可将 (4) 的 $yh$ 直接放宽至 $6.16\min(y,1)$。

## 3　核长消去与实数域核验

以下取 $c_*=1.5712,\ b_0=u+.0495,\ b_+=u+.0285$。用 (4)(5)，有分段上界
\[
 N\le\begin{cases}
 c_*+u+\dfrac{y}{1-r}(B_0b_0-u),&0\le y\le1-r,\\[4pt]
 c_*+[B_0+(y-1+r)h_1]b_0,&1-r\le y\le1,\\
 c_*+\max\!\left\{u+6.16,\
 [B_0+(y-1+r)h_1][b_+-\lambda(y-1)]+u\lambda(y-1)/2\right\},
                         &1<y\le1+z .
 \end{cases}                                                       \tag{6}
\]
首行按 $1-y/(1-r),y/(1-r)$ 对 (4)(5) 加权。后两行将 $h$ 换成其上界，用 $x\ge (y-1)_+/z$；$y>1$ 时必有 $x>0$，故第三行用 $b_+$。核长上界中的常数余量 $(z+r)\cdot3.2/30000<.0002$ 已入 $c_*$。短径时首行斜率大于 $6.16$，且 $B_0b_+>u+6.16$。

将 (6) 乘 $e_0/Z$，对 $.970$ 等作相应除法，再减 (3) 的右端。下列上界均可按各区间与折点 $b$ 相交，再验两个端点及二次式顶点；在 $y=1$ 处两侧分别取闭端点作放宽。
\[
 \begin{array}{c|l|r}
 \text{轮}&\text{受控量}&\text{严格上界}\\\hline
 {\rm I}& 1.018\mathcal S/(2\cdot.970)-Q_{.49} &.330\\
 {\rm II}&\mathcal S&.854\\
 {\rm II}&\mathcal S/.970 &.880\\
 {\rm II}&\mathcal S/.970-Q_{.983}&.852\\
 {\rm II}&.61\mathcal S/.970-Q_{.88}&.491
 \end{array}
\]

## 4　中点排除与末端输入

若 $M'(.509)>1$，则 $r_0\le.509$。第 I 轮对任一低损长枝：

* 若 $w_i>1$，由 editor-210.md (III) 得 $A_i\ge2T_{\rm 尾}$，因 $\ell_i\le1.018$。
* 若 $w_i\le1$，由同页截尾式 $J'\ell_i\le \max(r_0,\ell_i/2)A_i\le.509 A_i$。

两案均给 $A_i^*\ge2T_{\rm 尾}\ell_i/1.018$；高损枝因 $\Omega\ge2J'$ 仍满足。于是 $1.018\mathcal S/(2\cdot.970)\ge T_{\rm 尾}/Z$，与 (1) 和第 I 轮上界矛盾。

故 $M'(.509)\le1$。所有低损枝均可由 $.509$ 球全收，故 $w_i\le1,\ \ell_i\le1.008$。现在进行第 II 轮，所有长件均有 $A_i^*\ge J'\ell_i/r_0$，故 $j\le r_0\mathcal S/.970$。按表和 (1)，若 $r_0\le.61$，则 $j-Q_{.88}<.491$，矛盾。因 $r_0\le1$，(2) 也成立。归纳末端所用的是同一扩核和第 II 轮长件：
\[
 H<.0057k',\quad \mathcal L>.970k',\quad
 \sum_{\rm 长}A_i^*<.854Zk',\qquad \sum_{\rm 全}q_{i,+}\le2.001e_0k'.
\]
