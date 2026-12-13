# 连根层与有符号方向：归一密支 $14.6E$

**结论。** 在 redteam-chi.md 原命题全部假设下（$k\ge10^9,\ 0<\epsilon\le e=.000050,\ E=\epsilon+1/k,\ J\le.10$），有
\[
 J'\le14.6E,\qquad J\le15.6E,\qquad H'\le20.5Ek .
\]
调用该稿至 $J'\le.0015$ 为止、redteam-dense41.md §1 的全色、editor-signed.md §1 的逐枝 (S)。本文重写最后一次核球估计，**不用** editor-signed.md §§2–3 的数值结论。参数验算：editor-alpha-check.py。

## 1　把核球权拆成两个部分

设 $K_v$ 是直径至少 $2v$ 的有限度量树，长 $H_v$。根取直径中点 $o$，必要时在有限多个指定顶点标记。取
\[
 \tau=.663,\qquad c=1.009,\qquad C_*=2+c=3.009.
\]
在 $y\ne o$ 记下行诸方向总长 $m_y$，上行方向可见的 $r$ 球弧长为 $A_r(y)$。令
\[
 \alpha(y)=1+\min(1,m_y/v),\quad
 \rho(y)=\min\left(c,\ \min_{\tau v\le r\le v}\left(\frac{A_r(y)}r-1\right)\right),\quad
 \psi(y)=\alpha(y)+\rho(y).
\]
根处 $\alpha(o)=2$；若根在压缩开边内，$\rho(o)$ 取两侧极限之小者；各指定顶点取 $\rho=0$。上行经根另有一条完整径向，故 $\rho\ge0$，而任意半径 $0\le r\le v$ 的下行弧长至少为 $\min(r,m_y)$。于是
\[
 |B_{K_v}(y,r)|\ge r\alpha(y)\quad(0\le r\le v),\qquad
 |B_{K_v}(y,r)|\ge r\psi(y)\quad(\tau v\le r\le v).             \tag{1}
\]
根处从两侧取极限或用双径向即得。沿任一压缩开边向外时 $m_y,A_r(y)$ 均非增（上行弧长因少掉一段半径，至少损失同长的上行主路）；权在开边分侧连续。根若位于开边内部，其两侧 $\alpha$ 均从 2 开始。因此 $\rho+\theta\alpha$ 对每个 $\theta\ge0$ 在每条压缩开边上的严格上水平集均为空集或单开段。更重要的是，$\{\alpha>t\}$ 是向根封闭的集合，因为在分叉点取**全部**下行总长。

有
\[
                     \int_{K_v}\psi\,d|y|\ge 2H_v-v.          \tag{2}
\]
证明缩至 $v=1$。如 editor-multiscale.md §2，把根处方向分为两组，各含一条长至少 1 的径路；每组沿直段递进，在分叉处二分，允许零长直段。对当前子树，祖先二分时留下的兄弟树总长为 $b_i$、分叉到当前根距离为 $v_i$，记
\[
  g(x)=\sum_i\min\{b_i,(1-(v_i+x)/\tau)_+\}.
\]
对深度 $x$ 的开边点，上行主路经过大根，借另一初始组走满任意 $r\le1$；各兄弟树相互不共弧且在本初始组，每个至少另给 $\min\{b_i,(r-v_i-x)_+\}$ 可见长。故 $\rho\ge\min(c,g(x))$。

当前子树总长 $m$，取势
\[
 F(m)=\int_0^m (1-m+x)_+\,dx,\qquad
 P_0(m,g)=F(m)-\int_0^m\min(c,g(x))\,dx ,\quad P=(P_0)_+.
\]
初始直段上 $2-\psi\le(1-m+x)_+-\min(c,g(x))$；其上界被积函数非减，故截正后的势等于该上界在各初始前段上的积分最大值（含空段），走过一段并把余下势平移时仍能支付。单次分成 $a_0\le b_0$ 两子树，总长 $M_0=a_0+b_0$，记 $h=(1-x/\tau)_+$，$L_t=\min(t,h)$。子树轮廓各加 $L_{b_0}$、$L_{a_0}$。若两子树的截正势均为零，则无需证明。先设两者均正。在 $0\le x<a_0$，两子树相对父势的扣除增量至少
\[
 \min(c,g+L_{b_0})+\min(c,g+L_{a_0})-\min(c,g)
                  \ \ge\ \min(c,L_{b_0}+L_{a_0}).
\]
确实，若有一项达帽，另一项不少于原扣除；否则直接展开。$a_0\le x<b_0$ 的增量非负。$b_0\le x<M_0$ 的父扣除要特别处理：

* $b_0\ge\tau$ 时该处 $g=0$。若 $a_0\ge\tau$，上式在 $[0,\tau]$ 至少为 $\min(c,2h)$，积分 $\tau(c-c^2/4)=.50022007425>1/2$，足以支付 $F(a_0)+F(b_0)-F(M_0)$。
* $a_0<\tau,\ b_0\ge\tau$ 时，上式至少为 $\min(1,M_0)(h+\min(x,h))$：$h\le b_0$ 时用 $x\le a_0$，否则用 $L_{b_0}+L_{a_0}=M_0$，并注意 $h+\min(x,h)\le1\le c$。后一个括号在 $[0,a_0]$ 上积分至少为 $F(a_0)$。当 $a_0\le\tau/(1+\tau)$，两者之差为 $(1-1/(2\tau))a_0^2$；其后差为凹函数，在右端为 $\tau/2+\tau^2/[2(1+\tau)]-F(\tau)>.0204$。若 $M_0\ge1$，$F(a_0)$ 已够；若 $M_0<1$，则 $M_0F(a_0)\ge a_0b_0=F(a_0)+F(b_0)-F(M_0)$。

* 若 $b_0<\tau$，写 $a=a_0,b=b_0,M=M_0$，$G(x)=\min(c,g(x)),\ p=G(b)$。必有 $p<c-b$。否则在 $[0,a]$ 上 $\min(c,g+L_b)\ge c-(b-h)_+$，故其积分至少
\[
 ca-\frac{(a-\tau(1-b))_+^2}{2\tau}\ge ca-\frac{a^2b^2}{2\tau}\ge F(a),
\]
与该子树截正势为正矛盾。这里 $a\le\tau$ 给出 $(a-\tau(1-b))_+\le ab$。

在 $0\le x<\min(a,\tau-b)$，$L_b=b$，把父尾 $G(x+b)$ 配到此处，扣除净增仍至少 $b$：第一子树扣除至少 $p+b$，第二子树扣除不小于 $G(x)$，父尾不超过 $p$。其余父尾为零。在剩下的 $[\tau-b,a]$（若非空），只需 $\min(c,L_a+L_b)$ 平均至少为 $b$。若 $a\le T:=\tau(1-b/2)$，则 $h\ge b/2$，且 $a+h\ge a+h(a)\ge\tau\ge b$，逐点即足。若 $a>T$，由 $2a>2T\ge(2-\tau)b$ 及 $c>(2-\tau)b$，逐点可用下界 $\min((2-\tau)b,2h)$。它非增，故其平均至少为在 $[\tau-b,\tau]$ 上的平均，即
\[
 b\{2-\tau-\tau(2-\tau)^2/4\}>b.
\]
合计净增至少 $ab\ge F(a)+F(b)-F(M)$。

最后只一侧截正势为正。设该侧长 $z$，另一侧长 $y$。当 $z\ge\tau$，由 $F$ 非减、父尾扣除为零即得。若 $z<\tau$，置 $w=\min(y,\tau-z)>0$（零长分叉显然），$G=\min(c,g),\ p=G(z)$。在 $[0,z]$ 上 $L_y\ge w$，故 $p+w<1$，否则子势不正。该侧新增扣除
\[
 E_z=\int_0^z[\min(c,g+L_y)-G]\,dx
 \ge\frac{w}{c-p}\int_0^z(c-G)\,dx
 >\frac{w}{c-p}\left[z(c-1+z/2)+E_z\right] .
\]
首式用 $0\le c-G\le c-p$，末式用子势为正。记 $l=1-p-w>0$，由
\[
 (c-p-w)(p-1+z+w/2)=(c-1+l)(z-w/2-l)\le(c-1)z+z^2/4
\]
得 $E_z\ge w(p-1+z+w/2)$。父尾扣除不超 $wp$，而 $F(z+y)-F(z)\ge w(1-z-w/2)$，因此父势仍足以支付。

以上证得每次二分子势之和不超父势。初始两组各用 $P(m,0)\le1/2$，从而总亏损不超 1，缩回即为 (2)。截正是必要的，不能简单删掉 $b_0<\tau$ 时父段 $[b_0,a_0+b_0]$ 的原扣除。

## 2　连根水平与三色分开支付

沿用 $\chi$ 稿的归一尺度，$j=.0015,\ a=.3364,\ t=.969,\ u=2.001$，改用
\[
 \lambda=3.4,\qquad s=1-\lambda\epsilon,\quad s_*=1-\lambda e,\quad
 D=1-\chi,\quad\chi=(1-I'(s)/s^2)_+,\quad x=\chi/(2\epsilon),\quad p=2/\lambda .
\]
相同证明给 $D\ge R^2,\ x\in[0,1],\ \Delta_\chi=DL'-\mu'(T)\le(u-2x)\epsilon k$ 及
\[
 M'(s)\le\frac{I'(1)-I'(s)}{1-s}\le2+px .
\]
按长至少 $a$ 取长件，其余短件连核为 $P$。**第一遍**在 $t$ 按原 $\chi$ 稿的 $\tau=.64,c=1.065$ 及同一 $D$ 做，原式仅用 $D\ge R^2$ 和 $\Delta_\chi$，故
\[
 H'\le h_1\Delta_\chi+4,\quad h_1=10.24,\qquad
 \mathcal L/k\ge1-[2+uh_1(1+3/(s_*-a))+u]E>.9941 .
\]
这里 $\mathcal L$ 是长件总长，末式使用 $M'(s)<3$。所有枝的 $\sum q_+\le uEk$。

设核径至少 $2(s-a)$。对任意 $v\in[s,1]$，按老办法在直径两端虚延使直径至少 $2v$，记得到的核为 $K_v$，虚延总长 $Z\le2a+2\lambda e$。原核叶、分叉及长件挂点一律指定为顶点，原核上沿用 (1) 的 $\alpha,\rho,\psi$。置
\[
 m_a=1+j/(1-a),\quad\bar m=m_a/(1-e)^2,\quad\delta=D/m_a .
\]
在全部原核上取基线 $\delta\alpha$，在压缩开边上另加 $\rho+(1-\delta)\alpha$，总权记为 $\Psi$；顶点处只有基线。令
\[
 Y=\int_P\Psi(\pi y)d\mu'(y),\qquad X=\int_{P\setminus K'}\Psi(\pi y)d|y|' .
\]
投影 $\pi$ 指向原核。基线的每个严格上水平集连同**所有**投影到该集的纤维一起删。不空的水平集向根封闭，余下每个连通分量包含至少一个原核叶及其长度至少 2 的完整叶储备，故 (W) 在 $s,1$ 中取优给余件质量不超 $D$ 倍长度。开端点取闭包只增质量、不增长度，余件之间不重弧即可。若全删也直接成立。因此整层只付一次 $\Delta_\chi$；层积后基线费用至多 $2\delta\Delta_\chi$。将各长件挂点记为 $y_i$，其贡献从基线账移至右侧。

开边额外权的上水平集在每边是单开段或空，采用既有三色部分删除，合计费用至多 $3(c+2-2\delta)\Delta_\chi$。由 (2) 原核权长至少 $2H'-v-cZ$。故合并后
\[
 Y\ge D(2H'-v-cZ+X)-(3C_*-4\delta)\Delta_\chi
        +\delta\sum_{\rm 长}\alpha(y_i)(q_i-\chi\ell_i).
\]
仍取 $q_i=\ell_i-w_i$ 有符号。基线按全纤维删，额外权按开边删，两式分别对原树应用，绝不连续操作。

令 $m=M'(v)$。沿延长核作 $v$ 球心积分，$P$ 贡献 $V$ 满足
\[
 (v-a)Y\le V\le m(H'+Z),\qquad V\ge vY-m_aX
\]
因为 $a\le(1-\tau)v$，所有短枝可用 (1) 第二式。长件用 (1) 第一式，至少贡献 $\sum_i\alpha(y_i)[f_i-(1-v)w_i]$。同 editor-signed.md 解出 $X$ 后代入，则
\[
 \sum_{\rm 长}\alpha(y_i)\{f_i+q_i-\chi\ell_i-(1-v)w_i\}
 \le [m-A(v,m)]H'+B\Delta_\chi+W_+(v,m),                       \tag{3}
\]
其中
\[
 A(v,m)=2m_a-(\bar m-v)m/(v-a),\quad B=3C_*\bar m-4<5.05,\quad
 W_+=m_a+(2a+2\lambda e)\{m_ac+(\bar m-v)m/(v-a)+m\}.
\]

## 3　消去依赖于 $v$ 的挂点权

不妨假设 $J'\ge13E$，否则结论已得。每条长件 $w_i\le3\ell_i$：$\ell_i\le1/2$ 时用 $M'(.25)<3a$，否则按 (W) 及全收得 $w_i\le4/(4-\ell_i)<3\ell_i$。由 (S)，(3) 左侧每个花括号都非负：

* 若 $q_i\ge0$，则 $f_i+q_i\ge J'\ell_i/2.01>(2+\lambda)\epsilon\ell_i$；
* 若 $q_i<0$，则 $f_i+q_i\ge J'\ell_i/1.018>(2+3\lambda)\epsilon\ell_i$。

故可先去掉 $\alpha(y_i)\ge1$ 再平均，无需随 $v$ 联选权函数。均匀平均 $v\in[s,1]$ 有 $\mathbb E m\le2+px$。将 $A,W_+$ 中的 $v$ 先换成 $s_*$，再用仿射性和单调性，得 $\mathbb E W_+<4,\ \mathbb E[m-A(v,m)]<r+px$，其中 $r=.0054$。又 $\chi\mathcal L\le ux\epsilon k$，深度回补均价至多 $\lambda\epsilon k/(2R)$。令 $b=5.05+rh_1$，得
\[
 \sum_{\rm 长}(f_i+q_i)\le 4(r+p)+4+
 \left[ub+\frac{(uh_1p-2b+u)^2}{8h_1p}+\frac{\lambda}{2(1-e)}\right]\epsilon k
 <12.24Ek .
\]

若核径小于 $2(s-a)$，改对**所有**外枝求和。记 $F_1(K')=\int_T(1-d'(x,K'))_+d\mu'(x)$。有
\[
 \sum_{\rm 全}(f_i+q_i)=F_1(K')-H'+\Delta',\qquad
 F_1(K')\le(2+px)\max(1,H')+\lambda\epsilon k/R .
\]
后式在原核不足长 1 时先扩至 1 再积球心。原短核整删账给 $DH'\le 2+px+3\Delta_\chi$。用 $(1+px)(u-2x)\le u$、$\Delta'\le u\epsilon k$，上式右方合计至多 $5+(3u/R^2+u+\lambda/R)\epsilon k<5+11.41\epsilon k$。

两案均在总长至少 $.9941k$ 的枝族上对 (S) 求和，故
\[
 J'\le(1.018\cdot12.24+.992u)E/.9941<14.6E .
\]
原尺度 $J\le J'+\epsilon$，证毕。
