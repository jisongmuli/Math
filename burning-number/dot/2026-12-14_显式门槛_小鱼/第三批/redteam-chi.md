# 同时扣除末端积分与余件亏额：密支 $26.2E$

**命题。** 设 $k\ge10^9$，$0<\epsilon\le e=.000050,\ R=1-\epsilon,\ E=\epsilon+1/k$。设原树长 $k-2\le L<k$，非负有限原子测度 $\mu(T)>k$，满足 $I(R)\le1$ 及 (W)。则
\[
              J\le .10\quad\Longrightarrow\quad
              J\le26.2E,\qquad H\le20.5Ek .
\]
$H$ 是原树按储备长度 2 所取的中位核长。本稿调用 redteam-normalized.md §§1–2 的缩放与整枝数表、lower/editor-multiscale.md §§1–3 的核球及 redteam-dense41.md §1 的全色。不需要 $\epsilon k$ 下界。独立有理核算见 redteam-chi-check.py。

## 1　进入窄档

同 redteam-normalized.md 置距离 $d'=d/R$、测度 $\mu'=R\mu$；以下撇号均指新尺度，不是微分。于是 $L'=L/R,\ M'(v)=RM(Rv),\ I'(v)=I(Rv)$，$R^2v^2\le I'(v),\ I'(1)\le1,\ \mu'(T)\le L'<k/R,\ \Delta'=L'-\mu'(T)\le 2.001\epsilon k$，并有 $J'\le J\le J'+\epsilon$。新核 $K'$ 按新长度取储备 2，其长 $H'$ 控制原核 $H\le RH'$。新尺度整枝校准的半径缺额恰为零，不把 $I'(v)\ge v^2$ 误作前提。用 $u=2.001$。

按该稿 §3 原式重算前两轮（尚不用下节的新法）：

| $j$ | $p,a,t$ | $M_{\rm cut}<$ | $g>$ | $h$ | $\lambda$ | $F/(Ek)<$ | $\mathcal L/k>$ | $C$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
|.10|$12,.101,.785$|1.199|.0585|1450|51|243|.762|325|
|.030|$4,.279,.89$|1.108|.4946|54|10|49|.988|54|

两轮均有 $\lambda/(1-e)<\lambda+.003$，$CE<.04$，按 $(2q+f)/\ell\le CE$ 取件。宽档依次给
\[
       J'\le1.73\cdot325E<.030,\qquad J'\le1.73\cdot54E<.0055 .
\]

## 2　短尾与余件共用一个参数

固定 $s=1-2\epsilon$，$s_*=1-2e$，置
\[
 \chi=\big(1-I'(s)/s^2\big)_+,\quad D=1-\chi,\quad x=\chi/(2\epsilon).
\]
则 $R^2\le D\le1,\ 0\le x\le1$。由 $I'(s)\ge Ds^2$，
\[
 M'(s)\le \frac{1-Ds^2}{1-s}\le 2+x=:P .
\]
另一方面，对任何新尺度长至少 2 的闭连通余件 $V$，在 $1,s$ 分别用 (W) 取小，得 $\mu'(V)\le D|V|'$。同样适用于全树，故
\[
 0\le\Delta_\chi:=DL'-\mu'(T)
      \le [(1-\chi)/R-R]k\le (u-2x)\epsilon k .                 \tag{1}
\]
最后一步由 $(2-\epsilon)/(1-\epsilon)<u$ 和 $\chi/R\ge\chi$ 得到。**以下两次核球积分固定相同的 $s,D,x$**。即使第一球半径为 $t$，也对其余件使用 (1)。

以下每行均取 $p=3$，已知 $J'\le j$，令 $m_v=1+j/(1-v)$，取 $a$ 满足 $m_{1-a/2}<(1-e)^2pa$。全色的余件若长不足 2，含 $p$ 条长至少 $a$ 的完整挂枝，故其质量至多 $m_{1-a/2}<Dpa\le D|V|'$；含叶储备者已按长余件处理。部分删段证明同 redteam-dense41.md §1。因此每色删集的新长度乘 $D$ 减质量均不超过 $\Delta_\chi$。这一步不把长件外枝自身假作长至少 2。

## 3　核球公式的变化

沿用多尺度核球的 $\psi,Y,X,V$ 和虚延长 $Z$，写 $C_*=3.065,\ c=1.065$。对 $v=t,s$ 分别取球质量上界 $m=m_t,P$，皆有 $a\le .36v,\ v-a>1/2$。若核径至少 $2(v-a)$，则 $0\le Z\le2a$。由上一节逐色逐水平的账，
\[
 Y\ge D(2H'-v-cZ+X)-C_*p\Delta_\chi,\qquad
 (v-a)Y\le V\le m(H'+Z),\quad V\ge vY-m_aX .
\]
把第一式解出 $X$ 的上界，代入最后一式，得
\[
 V\ge m_a(2H'-v-cZ)-(m_a/D-v)Y-C_*p(m_a/D)\Delta_\chi.
\]
取 $\bar m=m_a/(1-e)^2\ge m_a/D$，令
\[
 A(v,m)=2m_a-(\bar m-v)m/(v-a),\quad B=C_*p\bar m,\quad
 W(v,m)=m_a+2a\{m_ac+(\bar m-v)m/(v-a)+m\}.
\]
于是供长件使用的球心积分至多
\[
 m(H'+Z)-V\le[m-A(v,m)]H'+B\Delta_\chi+W(v,m).                \tag{2}
\]
以上仅把全色亏额账改用 $D$；这里 $q_i=(\ell_i-w_i)_+$ 和 $f_i=\int(1-d'(z,K'))_+d\mu'(z)$ 仍按未加权的新尺度计，不重扣 $D$。

## 4　取极值及两轮

令 $g=A(t,m_t)-m_t$，按下表取 $h_1>\max(p/(1-e)^2,B/g)$。有 $g>0,\ \max(W(t,m_t)/g,m_t/(1-e)^2)<4$，由 (2) 在 $t$ 处得
\[
                   H'\le h_1\Delta_\chi+4\le hEk,\qquad h=u h_1 .
\]
核径不足 $2(t-a)$ 时用核与短枝并集入 $t$ 球、全色整删得 $H'\le (m_t+p\Delta_\chi)/D$，亦足。

核径至少 $2(s-a)$ 时，第二遍 (2) 可取
\[
 2-A(s_*,3)<r,\quad W(s_*,3)<4,\quad P-A(s,P)<r+x .
\]
长件深度费 $F$ 至多为剩余球心积分加 $2\epsilon\mu'(T)$。所以
\[
 \begin{split}
 F&\le(r+x)(h_1\Delta_\chi+4)+B\Delta_\chi+4+u\epsilon k\\
  &\le 4(r+1)+4+
       \big[(B_0+(r+x)h_1)(u-2x)+u\big]\epsilon k,\qquad B<B_0.
 \end{split}
\]
令 $b=B_0+r h_1$，括号系数至多
\[
                    ub+(uh_1-2b)^2/(8h_1)+u                    \tag{3}
\]
（下开口二次式在整条实线的最大值）。若核径不足 $2(s-a)$，则 $H'\le (P+p\Delta_\chi)/D$，必要时扩核至长 1，直接积分得 $F\le9/D+(9u/D+u)\epsilon k<9.001+20.012\epsilon k$。故表内的 $F/(Ek)$ 只需大于 (3)、$4(r+1)+4$、$9.001$ 和 $20.012$，无需吸收未知大小的 $\epsilon k$。

按原账 $Q=\sum q_i\le\Delta'+2\le uEk$，长件总长
\[
 \mathcal L/k\ge1-\big[2+h+3h/(s_*-a)+u\big]E.
\]
仍以长平均取 $(2.01q+1.016f)/\ell\le CE$ 的一件。数值如下：

| $j$ | $a,t$ | $g>$ | $B_0$ | $h_1$ | $r$ | (3) 小于 | $F/(Ek)<$ | $\mathcal L/k>$ | $C$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| .0055 | $.345,.960$ | .7895 | 9.28 | 11.75 | .023 | 21.319 | 21.4 | .993 | 26 |
| .0015 | $.3364,.969$ | .9008 | 9.22 | 10.24 | .0067 | 20.633 | 20.64 | .9941 | 25.2 |

两轮均有 $CE<.0015$，归一窄档给 $J'\le26E<.0015$、$J'\le25.2E$。最后 $H'\le 20.49024Ek$，原尺度 $J\le J'+\epsilon\le26.2E$，证毕。
