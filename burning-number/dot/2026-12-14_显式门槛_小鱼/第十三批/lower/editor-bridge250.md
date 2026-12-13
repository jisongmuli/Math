# 密支 $.000250$ 条件末轮：以总超重替代逐枝消权

假设同 editor-250.md，令 $Z=.003999,\ g(v)=(M'(v)-1)_+$。故已知 $J'\le12E,\ H'\le18.3Ek'$。以下只用两个附加条件：
\[
                  J'\ge.54Z,\qquad \int_{.506}^{1}g\ge.373Z .          \tag{I}
\]
两者由分离失败导出的证明及整数配号不在本页。本页推出 redteam-bridge250-soft.md 的全部密支输入。见 editor-bridge250-check.py。

## 1　扩核与总超重

按 editor-210.md §2，原归一核外每枝写 $q_i=\ell_i-w_i,\ f_i=\int(1-d_i)_+\,d\mu'_i,\ A_i=q_i+f_i,\ A_i^*=\min(A_i,\Omega\ell_i)$，其中 $\Omega=21E\ge1.75J'$。对所有 $A_i<\Omega\ell_i,\ w_i>1,\ \ell_i>1.012$ 的原外枝，按 editor-trunc.md §1 将共同柄并入核，取
\[
  (\omega_0,c_\xi,c_B,l_0,t,K,w_*)=(.00526,2.05,2.08,.012,.90,1.026,.89).
\]
扩核长记作 $H$。每个新外枝有 $A_i^*\ge J'\ell_i/K$；其中每条低损枝 $A_i<\Omega\ell_i$ 有 $\ell_i\le1.012$。对于未拆而 $w_i\le1$ 的枝，此长度界也成立，因为 $\ell_i>1.012$ 时 $q_i>.012>2\Omega$。每个新叶外部储备至少 $2-4.13\Omega$。仍有
\[
    \sum_{\rm 全}q_{i,+}\le2.001Ek',\qquad
    \sum_{\rm 全}q_{i,-}\le H+\sum_{\rm 全}q_{i,+},                       \tag{1}
\]
后式由全树长不少于质量；前式照 editor-wings.md §3，保核、超重枝及补至长度 2 的整枝。

## 2　两遍五槽，允许点态小额负值

按 editor-116.md §§1–3，取先验 $j=12E$。两遍参数为
\[
\begin{gathered}
 (\lambda,w_c,l_c,d)=(3.22,.5032,1.0068,24.45),\qquad
 (\nu_0,\nu_{1,i=0},\nu_{1,i=1})=(.076,.038,.0206),\\
 (a_1,\tau_1,c_1,T)=(.365,.62,1.14,.964),\qquad
 (a,\tau,c)=(.3421,.6575,1.023),\\
 (h_1,h_0,B_0,r)=(8.92,3.3,4.596,.0144).
\end{gathered}
\]
其中 $\lambda$ 仅指半径偏移系数。近满端点长 $2-dE$；首遍 $g_{\rm 动}>.88532$，故
\[
                   H\le18.3Ek'<.00458k',\qquad \mathcal L>.976k'
\]
（$\mathcal L$ 为第二遍长件总长）。

在第二遍的长径案，令 $s=1-\lambda\epsilon\le v\le1$。对 editor-wings.md (5) 中各项，置
\[
           X_i=A_i^*-\chi\ell_i-(1-v)w_i .
\]
此前需 $X_i\ge0$；这里不再要求。由 (I) 及 $K(2+\lambda)E<8.63E<.54Z$，有
\[
 X_i\ge (2+\lambda)E\ell_i-2\epsilon\ell_i-\lambda\epsilon w_i
              \ge -\lambda\epsilon q_{i,-}.
\]
若 $\beta_i=\alpha_i$ 或 $q_i\ge\chi\ell_i$，则 (5) 左端本项至少为 $\alpha_i X_i$。因 $1\le\alpha_i\le2$，它至少为 $X_i-\lambda\epsilon q_{i,-}$。否则为未标低重件，原式正项除以 $\alpha_i$ 后下界 $>.002747>\omega_0w_c/(1-e)^2\ge A_i^*$，仍支付 $X_i$。因此先去权再平均所新增的总费用，由 (1) 至多为
\[
             \lambda\epsilon(H+2.001Ek')<.017Ek' .
\]
短径案直接对全部外枝用有符号恒等式，因 $A_i\ge0$ 与 $A_i^*\le A_i$，不需新增费用。

两案原四项的最大值分别小于 $11.342$ 和 $11.480$（按 $\chi=0$ 和 $\chi>0$ 分）。加上总超重费用得到
\[
 \sum_{\rm 长}A_i^*\le11.5Ek'<.74Zk',\qquad
                 \exists i:\quad A_i<11.79E\ell_i .                       \tag{2}
\]
这里 $11.5/.976<11.79<21$。

## 3　中点截尾

取 (2) 末式中的低损枝，略去下标。若 $w>1$，由 editor-210.md (III) 得
\[
                 A\ge2\int_{\ell/2}^1g\ge .746Z>11.79E\cdot1.012,
\]
与 $\ell\le1.012$ 矛盾。若 $w\le1$，由同稿根路引理的截尾式，
\[
     J'\le\max(r_0,\ell/2)A/\ell,\qquad r_0=\inf\{v:M'(v)>1\}.
\]
故 $r_0>.54Z/(11.79E)>.73$，即 $M'(.73)\le1$。至此 $J'\in[.54Z,.751Z)$、核长、质量、$\Omega$、低损长和 (2) 均满足 redteam-bridge250-soft.md 主张的前提（$k'\le k$）。
