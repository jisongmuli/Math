# 四轮动态首半径：归一密支扩域至 $.000120$

**命题。** 沿用 redteam-normalized.md §1 的树长 $k-2\le L<k$、有限非负原子测度 $\mu(T)>k$、(W) 和 $I(R)\le1$，其中 $k\ge10^9,\ 0<\epsilon\le e=.000120,\ R=1-\epsilon,\ E=\epsilon+1/k$。则
\[
 J\le .10 \quad\Longrightarrow\quad
 J'\le14.76E,\qquad H'\le20.22Ek .
\]
撇号指按 $d'=d/R,\ \mu'=R\mu$ 归一；$J'=\int_0^R (M(v)-1/R)_+\,dv$，$H'$ 指归一长度储备 2 的中位核长。原尺度同一点集即为核长不超 $20.22Ek$、每条外枝长不超 $2R$ 的核，并有 $J\le15.76E$。只引用旧稿的几何和推导，不沿用其数值门槛。全部表数以 editor-120-check.py 复算。

## 1　动态首半径

置 $u=2.001,\ R_0=1-e$。每轮以前提 $J'\le j$ 开始，记 $m_v=1+j/(1-v)$，令 $p$ 为颜色数，$a$ 为核外长件起点， $\bar m=m_a/R_0^2$。固定
\[
 s=1-\lambda\epsilon,\quad s_*=1-\lambda e,\quad z=2/\lambda,\quad
 \chi=(1-I'(s)/s^2)_+,\quad D=1-\chi,\quad x=\chi/(2\epsilon).
\]
按 redteam-chi.md §2，$D\ge R^2,\ x\in[0,1]$，且
\[
 0\le\Delta_\chi=DL'-\mu'(T)\le(u-2x)\epsilon k,\quad
 M'(s)\le(1-Ds^2)/(1-s)\le2+zx\le P:=2+z .
\]
两次球心积分用**同一** $s,D$；首半径 $t$ 不需要先验固定，也不要求 $t<s$。每轮 $(p-2)a<2,\ m_{1-(p-2)a/2}<paR_0^2$，故 redteam-dense41.md §1 全色删段对所有长、短余件均适用 $D$ 倍长度上界。

用缩写
\[
 A(v,m)=2m_a-(\bar m-v)m/(v-a),\qquad
 W(v,m)=m_a+2a[1.065m_a+(\bar m-v)m/(v-a)+m].
\]
选择 $a+.5\le T<1,\ a\le.36T$。若
\[
             G<2m_a-\frac{2(\bar m-a)(1-T+j)}
                             {(1-T)(1+T-2a)},                    \tag{1}
\]
则存在 $T<t<1$，令 $m=M'(t)$，有
\[
             g=A(t,m)-m=2m_a-\frac{\bar m-a}{t-a}m>G.
\]
否则积分得 $\int_T^1 M'(t)dt>1-T+j$，与 $J'\le j$ 矛盾。特别地，$m<2m_a$，且 $W(t,m)=m_a+2a(3.065m_a-g)$。此处用的是实际球质量 $m$，并非点态上界 $m_t$。

第一遍取 $\tau=.64,c=1.065$。据 redteam-chi.md (2) 及其短核情形，只需
\[
 h_1>\max\left(\frac p{R_0^2},\frac{3.065p\bar m}G\right),\qquad
 h_0>\max\left(\frac{2m_a}{R_0^2},\frac{m_a+2a(3.065m_a-G)}G\right),
 \qquad h_0<uh_1,
\]
即有
\[
 H'\le h_1\Delta_\chi+h_0\le uh_1Ek,\qquad
 \mathcal L/k\ge1-[2+uh_1(1+P/(s_*-a))+u]E.                      \tag{2}
\]
$\mathcal L$ 为长件总长。末式沿用短件加核质量 $\le P\max(1,H')/(s_*-a)$、全部整枝的 $\sum q_+\le uEk$；$q=\ell-w$ 不截符号，$\ell$ 为本枝长，$w$ 为去根质量，$f=\int(1-d')_+d\mu'$ 为去根欠深。

## 2　前两轮的无符号费用

各轮参数如下，后两轮的 $\tau,c$ 仅用于第二遍。前两轮的 $F$ 表示长件的 $\sum f$；后两轮在长径时表示长件的 $\sum(f+q)$，在短径时表示全枝的同一和。

| $j$ | $p,a,T$ | $\lambda$ | $G$ | $h_1,h_0$ | $\tau,c$ | $B_0,r$ | $F/(Ek)<$ | $\mathcal L/k>$ |
|---:|---|---:|---:|---|---|---|---:|---:|
|.10|$5,.253,.753$|6|.282|$63,10$|$.64,1.065$|$17.40,.156$|60.5|.937|
|.015|$4,.265,.88$|2|.781|$16.2,3$|$.64,1.065$|$12.53,.046$|28.9|.979|
|.0044|$3,.3425,.952$|3.4|.868|$10.7,3$|$.657,1.023$|$5.14,.0158$|12.64|.986|
|.002|$3,.3375,.950$|3.4|.919|$10.1,3$|$.662,1.012$|$5.066,.0084$|12.28|.987|

所有行有 $s_*-a>1/2,\ a\le(1-\tau)s_*,\ 2-A(s_*,P)<r$。前两行 $W(s_*,P)<4,\ 3.065p\bar m<B_0$。以 $b=B_0+rh_1$，由 redteam-chi.md (2) 以 $2+zx$ 代 $2+x$，第二遍长径时
\[
 F \le 4+h_0(r+z)+
 [(b+zh_1x)(u-2x)+\lambda/R_0]\epsilon k .
\]
短径时 $H'\le(P+p\Delta_\chi)/D$，核长不足 1 时先扩至 1，直接积分。故两案均有
\[
 F/(Ek)\le\max\left\{4+h_0(r+z),\
 ub+\frac{(uzh_1-2b)_+^2}{8zh_1}+\frac\lambda{R_0},\
 \frac{P^2}{R_0^2},\ \frac{Ppu}{R_0^2}+\frac\lambda{R_0}\right\}.
\]
两轮分别以长件长度取平均，有一件达到
\[
 (2q_++f)/\ell\le69E<.04,\qquad
 (2.025q_++1.05f)/\ell\le35.2E<.0044 .
\]
首行用 redteam-normalized.md §2 宽档得 $J'\le1.73\cdot69E<.015$，第二行用下节首档得 $J'\le35.2E<.0044$。

## 3　两档整枝校准及有符号回收

调用 redteam-17.md §2 的单枝通用校准，内部半径缺额取零。以下两档的 $(c_q q_++c_f f)/\ell\le\kappa$ 均蕴含 $J'\le(c_q q_++c_f f)/\ell$，即右端系数不变：
\[
\begin{array}{c|rrrrrrrrrrrr}
 \kappa & c_q&c_f&\eta&Q_0&z_0&w_*&w_{**}&z_1&z_2&W_1&W_2&s_0\\\hline
 .0044&2.025&1.05&.009&.0044&.097&.79&.966&.010&.0091&1.189&1.015&.5094\\
 .002&2.012&1.022&.0041&.002&.066&.808&.984&.0044&.0041&1.183&1.007&.5042
\end{array}
\]
双向换段的 $q,f$ 系数分别低于 $(2.018185,1.046509)$、$(2.008209,1.020794)$。一尖、整枝径及两次换段所有中间数见有理复算。

假设已知 $J'\le\kappa$，对**每一枝**有
\[
       J'\ell\le c'_f(f+q)+(c_q-c'_f)q_+,\qquad
       c'_f=1.055,\ 1.025\quad\text{依表序}.                      \tag{3}
\]
确实，单枝校准的前提若不满足，原右端已大于 $\kappa\ell$。故 $q\ge0$ 直接成立；若 $q<0$，可先用 $J'\ell\le c_f f$。其余沿 editor-signed.md §1，对两档分别取 $\delta=.009,.0045$。若 $w\le1$ 则 $J'\ell\le f+q$；若 $w>1,\ell\le1+\delta$ 则系数取 $(1+\delta)/(1-\delta)<c'_f$。$1+\delta<\ell\le2-\delta$ 时 $f+q\ge(\ell-1)(2-\ell)>\delta(1-\delta)$ 或等于下界，而 $\delta(1-\delta)>2\kappa$。最后 $\ell>2-\delta$ 时，$(w-\ell)/(f+q)\le\delta/[2(1-\delta)]<(c'_f-c_f)/c_f$；若 $\ell=2$ 则 (W) 使 $q<0$ 不可能。故 (3) 成立。

## 4　连根层与消权

表末两行的第二遍调用 editor-alpha.md §§1–3 的分层核球。各行 $c\ge1,\ \tau(c-c^2/4)>1/2$，势函数的另两处端点 $\tau/2+\tau^2/[2(1+\tau)]>\tau-\tau^2/2$ 及 $2-\tau-\tau(2-\tau)^2/4>1$ 均成立。连根权 $\alpha$、余下开段权按旧法分别支付，$3(2+c)\bar m-4<B_0,\ W_+(s_*,P)<4$。如 $J'<13E$ 已足，否则由 $M'(.25)\le m_{.25}<3a$、(W) 得 $w\le3\ell$（长件）。因 $c_q(2+\lambda)<13$ 且 $c'_f(2+3\lambda)<13$，按 (3) 每项 $f+q-\chi\ell-(1-v)w\ge0$，故先去掉 $\alpha\ge1$ 再均匀平均 $s\le v\le1$ 合法。

仍令 $b=B_0+rh_1$。长径一案有
\[
 F\le 4+h_0(r+z)+\left[ub+\frac{(uh_1z-2b+u)^2}{8h_1z}
                                      +\frac{\lambda}{2R_0}\right]\epsilon k.
\]
短径一案全枝恒等式及 $(1+zx)(u-2x)\le u$ 给
\[
 F\le (1+z)(2+z)/R_0^2+(3u/R_0^2+u+\lambda/R_0)\epsilon k.
\]
两行主系数分别小于 $12.637812,12.277836$，常数项均小于 7。按各行实际求和的枝族总长至少 $\mathcal L$，由 (3) 有
\[
 J'\le\frac{.970u+1.055\cdot12.64}{.986}E<15.5E<.002,\qquad
 J'\le\frac{.987u+1.025\cdot12.28}{.987}E<14.76E.
\]
最终 $H'\le10.1uEk<20.22Ek$。前提只用归一尺度的 $J'\le.10$，未用任何预设的近满分离。

