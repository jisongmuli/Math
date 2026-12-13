# 有符号整枝：三色只付高于基线的部分

**接口。** 沿用 redteam-chi.md 的树、有限原子测度、(W)、$k\ge10^9,\ 0<\epsilon\le e=.000050,\ E=\epsilon+1/k,\ J\le.10$。在同一份测度上加强到
\[
 J'\le18.76E,\qquad J\le19.76E,\qquad H'\le20.5Ek .
\]
只需该稿前两轮及表末两轮的原有结论；本页不改全色、势函数常数和稀支、中支或取整。归一新尺度用撇号。参照 lower/chi-average.md 的末段平均；下文把所需形式列全。所有数值可用 editor-signed-check.py 复算。

## 1　逐枝保留符号

由原稿得 $J'\le.0015$。设新尺度完整核外枝长 $0<\ell\le2$、除根质量 $w$、欠深 $f=\int(1-d')_+\,d\mu'$（$d'$ 指枝根深度）。**不截断** $q=\ell-w$。有
\[
             J'\ell\le 1.018(f+q)+.992 q_+.                    \tag{S}
\]
若 $q\ge0$，则已知窄档给 $J'\ell\le2.01q+1.016f$；确切说，右边不超 $.0015\ell$ 用窄档，超过则由 $J'\le.0015$ 直接得。若 $q<0$，同理可先得到 $J'\ell\le1.016 f$，但需继续回收超重。

置 $b=f+w(\ell-1)$。根路积分 (G1) 给
\[
 b\ge0,\quad I'(1)\ge w-b/2,\qquad J'\le(1-w)_+ +b/2 .
\]
这里最后一式用 $I'(1)\le1$，将负部对该枝最大球的亏损作上界。又 $f+q=b+\ell(1-w)$。若 $w\le1$，用 $\ell\le2$ 立得 $J'\ell\le f+q$。若 $w>1$ 且 $\ell\le1.005$，则 $b\ge2(w-1)$，故
\[
 J'\ell\le\ell b/2\le\frac{\ell}{2-\ell}(f+q)<1.018(f+q).
\]

余下 $w>\ell>1.005$。由同一 $b\ge2(w-1)$ 得
\[
 f+q\ge(\ell-1)(2-\ell)+(2-\ell)(w-\ell).
\]
若 $\ell\le1.9965$，右边至少 $.9965\cdot.0035>.003\ge J'\ell$。若 $\ell>1.9965$，以 (W) 在 $\ell/2$ 对整枝给 $I'(\ell/2)\ge w\ell/4$，此后整枝可一球收全，故 $1\ge w(1-\ell/4)$。于是 $\ell<2$ 且
\[
 \frac{w-\ell}{f+q}
 \le\frac{(2-\ell)^2}{(4-\ell)(\ell-1)(2-\ell)}
 \le\frac{.0035}{2\cdot.9965}<.002/1.016.
\]
所以 $J'\ell\le1.016 f\le1.018(f+q)$。这就证明了 (S)。

## 2　基线不必按三色重复支付

沿用 redteam-chi.md 末行的
\[
 a=.3364,\quad s=1-2\epsilon,\quad s_*=1-2e,\quad
 D=1-\chi,\quad x=\chi/(2\epsilon)\in[0,1],\quad
 u=2.001,\quad \Delta_\chi=DL'-\mu'(T)\le(u-2x)\epsilon k .
\]
取同一新核 $K'$，长 $H'$；长件为长至少 $a$ 的核外枝，$P$ 为核及其余短枝，$S$ 为全部短枝长度。写 $\mathcal L,F,Q_s,Q_+$ 为所有长件的 $\ell,f,q,q_+$ 之和；下标 $s$ 在 $Q_s$ 表示有符号。原稿第一遍核球和未加权账已给
\[
 H'\le10.24\Delta_\chi+4\le20.5Ek,\qquad
 \mathcal L>.9941 k,\qquad Q_+\le uEk .
\]
记 $m_a=1+.0015/(1-a),\ \bar m=m_a/(1-e)^2,\ \lambda=D/m_a\le1$。

若核径至少 $2(s-a)$，任取 $v\in[s,1]$，以原稿的方式虚延径端使核径至少 $2v$，总延长 $Z\le2a+4e$。取原稿多尺度权 $\psi$，$C_*=3.065,\ c=1.065$；在原核压缩顶点处另取 $\psi=\lambda$。仍有球长下界，因为延长核中以任何点为心、半径 $r\le v$ 至少可见弧长 $r$。在开边上原权同样至少 1，故 $\psi-\lambda\ge0$。定义
\[
 Y=\int_{P}\psi(\pi y)\,d\mu'(y),\qquad
 X=\int_{P\setminus K'}\psi(\pi y)\,d|y|' ,
\]
其中 $\pi$ 为向核投影。这次连顶点纤维也计入。仅对 $\psi-\lambda$ 作三色逐层删除，亏额上限是 $3(C_*-\lambda)\Delta_\chi$。基线 $\lambda$ 不用染色，直接代恒等式
\[
 \mu'(P)=D(H'+S)-\Delta_\chi+\sum_{\rm 长}(D\ell-w).
\]
两项相加，旧核权长仍至少 $2H'-v-cZ$，故
\[
 Y\ge D(2H'-v-cZ+X)-(3C_*-2\lambda)\Delta_\chi
             +\lambda(Q_s-\chi\mathcal L).
\]
与原稿同样，$m=M'(v)$，沿延长核的球心积分中，$P$ 的贡献 $V$ 满足
$(v-a)Y\le V\le m(H'+Z)$ 和 $V\ge vY-m_a X$。解出 $X$ 的上界，利用 $\lambda m_a/D=1$，长件可用的球心积分 $V_{\rm 长}$ 满足
\[
 V_{\rm 长}+Q_s\le[m-A(v,m)]H'+B\Delta_\chi
                         +W_+(v,m)+\chi\mathcal L,              \tag{T}
\]
其中
\[
 \begin{split}
 A(v,m)&=2m_a-(\bar m-v)m/(v-a),\\
 B&=3 C_*\bar m-2<7.22,\\
 W_+(v,m)&=m_a+(2a+4e)\{m_ac+(\bar m-v)m/(v-a)+m\}.
 \end{split}
\]
注意减 2 只用在第二遍；第一遍对核长的估计仍使用原来的 $B+2$，不把 $Q_s$ 误当成非负数。

## 3　末段平均

均匀平均 $v\in[s,1]$，得 $\mathbb E m\le(1-Ds^2)/(1-s)\le2+x$。在 (T) 中先以 $s_*$ 替换 $v$，两项均仿射非降于 $m$，故 $\mathbb E[m-A(v,m)]\le x+.0067$，$\mathbb E W_+<4$。每个长件原子至少在长 $(v-d')_+$ 的核弧上可见，故从 $V_{\rm 长}$ 补到 $F$ 的平均代价至多 $\epsilon\mu'(T)\le1.0001\epsilon k$。又 $\chi\mathcal L\le ux\epsilon k$。置 $h_1=10.24,\ b=7.22+.0067h_1$，得
\[
 \begin{split}
 F+Q_s&\le4(1+.0067)+4+
    [(b+xh_1)(u-2x)+ux+1.0001]\epsilon k\\
 &\le8.027+
   \left[ub+\frac{(uh_1-2b+u)^2}{8h_1}+1.0001\right]\epsilon k
 \le16.36Ek .
 \end{split}
\]

若核径小于 $2(s-a)$，则 $DH'\le 2+x+3\Delta_\chi$。必要时扩核至长 1，在 $s$ 处直接积球心。用 $(2+x)(u-2x)\le2u$、$2/(1-e)<u$，得
\[
 F+Q_s\le 9/D+2+[6u/D+2u]\epsilon k<16.36Ek
\]
（这里 $Q_s\le Q_+\le\Delta'+2\le u\epsilon k+2$）。

最后按长件对 (S) 求和，
\[
 J'\le\frac{1.018\cdot16.36+.992u}{.9941}E<18.76E .
\]
回到原尺度加 $\epsilon$ 即得结论。
