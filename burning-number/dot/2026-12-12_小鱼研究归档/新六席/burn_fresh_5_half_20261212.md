# 拼池分叉的另一半：分离数不超过配额的一半

第五席，2026 年 12 月 12 日。用本席 quarter 第 1–3 节的拼池费用和宽度约束，结合同席 minus 第 3 节。沿用其全部符号。这里证明不同于小缺站档的互补参数，仍非全猜想。

## 1. 命题及预算

设整数 \(m\ge128,\ h\ge1,\ k=mh,\ t=k-1,\ 0\le z<h,\ r=t-z\)。令 \(0\le\xi<h\) 为整数，满足 \(|\xi-z|\le h/(m-1)\)，并且 \(z\ge 2h/(m-1)\) 时 \(\xi=z\)。若树阶至多 \(mk\)，半径至多 \(t\)，最大两两距离严格超过 \(2r\) 的点集大小 \(b\le m/2\)，则可用
\[
 r,\quad (m-j)h+z\quad(2\le j\le m-2),\quad h+\xi,\quad z
\]
覆盖。

排除 \(z=0\) 或 \(b=1\) 的直接情形。记 \(p=m-b,\ l=p-b\ge0,\ d=m-2,\ \epsilon=1/(m-1),\ x=z/h,\ \eta=(3x-2)_+,\ B=d+\eta\)。如 quarter，按 b 个半径 r 的 Voronoi 室，将最大费用的室 0 用首 r 覆盖。令 \(u_i=(|P_i|-r-1)/h\)。有
\[
 S=pm+bx,\qquad
 \sum_{i\ne0}u_i\le \min\{S-u_0,\ S(b-1)/b\}.                \tag{1}
\]
这用室 0 最大，并不要求实际费用等于 S。

对余室分别按 quarter §2 二分，按 \(R_j=(m-1-j)h+z,\ 1\le j\le d\) 形成层级森林（第 d 张改为 \(h+\xi\)）。设逐层截路失败，否则已完成。令 \(n_j\) 为层宽， \(a=n_1-(b-1),\ U=\sum n_j=d(d+1)+g,\ g\ge0\)。首层每个新增簇收费严格超过 B，以下按 quarter (5) 及 (1) 得
\[
 \begin{aligned}
 g&\le 2p+bx-u_0-\eta a+E,\\
 g&\le (b-1)x-\eta a-pl/b+E=:V+E.                           \tag{2}
 \end{aligned}
\]
这里 \(E=0\) 除非 \(x<2\epsilon\)，且有加强界
\[
 E\le\epsilon(n_d-n_{d-1})\le (d+g)/(m-1).                  \tag{3}
\]
事实上前 d−1 层也截路失败，故前层宽和至少 \((d-1)d\)，且 \(n_{d-1}\ge d\)（若较小，可逐个末簇指派不同层的祖先）。故 \(n_d\le2d+g\)，如所求。

## 2. 只有极少数未裂室

先有 \(b\ge5\)，否则 (2) 第二行与 (3) 矛盾。又 \(u_0<2B\)：若否，(2) 第一行给
\(0\le g\le 4-2b+bx+E\)，当 \(x\ge2\epsilon\) 即为负，当 \(x<2\epsilon\) 用 \(bx\le m/(m-1)\) 和 (3) 也矛盾。因此每室至多发生一次首层分裂。特别
\[
 \delta=d-n_1=p-1-a\ge l,\qquad
 \#\{\text{余室中未裂的}\}=b-1-a=\delta-l.                     \tag{4}
\]

若 \(\delta\ge1\)，以 s 记开头等宽的层数，\(D=d-s,\ w=D-\delta\ge1\)。由 quarter (6)，
\[
 g\ge\max\left\{\frac{s\delta(\delta+1)}w,\
       w-1+\frac{(s-1)\delta(\delta+1)}w\right\}.                \tag{5}
\]
故 \(g\ge\delta\)：若 \(w\le\delta+1\) 用第一项，否则用第二项。若 \(x<2\epsilon\)，(2) 第二行和 (3) 给 \(g<2+g/(m-1)\)，即 \(g\le2\)。这与 (5) 矛盾，因为 \(w\le3,\ \delta\le2,\ s\ge d-5\)。所以小 x 时必 \(\delta=l=0\)。

以下暂设 \(x\ge2\epsilon\)，此时 \(E=0\)。作为 x 的分段线性函数，V 在 \(x=2/3\) 的值至多 \(2(b-1)/3\le d/3\)，在 \(x=1\) 的值为 \(\delta-l-pl/b\le\delta\)。由于 \(x<1\)，若 \(V>d/3\) 则 \(V<\delta\) 与 \(g\ge\delta\) 矛盾。于是 \(g\le V\le d/3\)。当 \(\delta\ge1\)，由 (5) 有
\[
 4(s-1)\delta(\delta+1)\le(g+1)^2,\qquad
 s-1\ge d-\delta-g-2\ge d/3-2.
\]
因此 \(\delta(\delta+1)\le(d/3+1)^2/[4(d/3-2)]\le d/10\)，得 \(\delta\le d/30\)。代回有 \(s-1\ge3d/5\)，再用 \((g+1)^2/g\le g+3\le2d/5\)，即
\[
 \delta\le d/30,\qquad 6\delta(\delta+1)\le g.               \tag{6}
\]
对 \(\delta=0\) 也显然，故 (6) 适用任意 x。

由 (2) 第一行又有 \(u_0\le4m/3\)。这是因为当 \(x\ge2\epsilon\) 时，\(b-3a=-m-2l+3+3\delta<0\)，故 \(bx-\eta a\le 2b/3\)，而 \(2p=m+l,\ l\le g\)。小 x 情形则 \(l=0,\ bx\le m/(m-1)\)，直接由 (2)(3) 即得。因此每个首层已分裂室的两个子簇分别满足
\[
 e_C/h\le u_0-B\le m/3+2.                                    \tag{7}
\]
这里 \(e_C\) 为到目标簇的根路并边数减最大深度。

## 3. 反配余量

置 \(M=m-2\delta-3\)。有 \(\beta\) 个未裂室满足 \(u_i>M\)，其中 \(0\le\beta\le\delta-l\)。用 \(R_1,\ldots,R_{2\beta}\) 逐室各两张：任两张之和至少 \(h(2m-2-4\beta+2x)\ge h(u_0+x)\)，由扫路法够用。

余下
\[
 n=d-\delta-\beta,\qquad q=\delta+1-\beta\ge1
\]
即 n 个首层簇，配 \(n+q=m-1-2\beta\) 张牌，按由小到大的指标写为 \(0,1,\ldots,m-2-2\beta\)，每张半径均为指标乘 h 再加 z，仅指标 1 改为 \(h+\xi\)。每簇费用 \(e'_i=e_C/h\le M\)，依 (7) 及未裂室的选取。按 (1) 扣除首层 a 笔费用与 \(\beta\) 个室，余费 F 满足
\[
 F=\sum e'_i\le S(b-1)/b-aB-\beta M
 =qm+V-2\delta-2+\beta(2\delta+3).                           \tag{8}
\]

取指标 \(0,\ldots,2q-1\) 反配成 q 对，给费用最小的 q 簇；余下依费用递增配上单牌。因 \(2q\le n+q\) 这样总能安排。每对可支付费用达 \(2q-1+x\)。大 x 时这是扫路式。小 x 时 \(\delta=0,\ q=1\)，仅需以 \(h+\xi,z\) 支付 \(e_C\le h+z\)。此时 \(h+\xi\ge3z\)，由 minus §3 的四点扫路式即足；该式对每个簇照样成立，只须用其根路并及本簇的最深点作收尾，因为本簇深差同样不超过 \(2z-1\)。

为统一估计，注意对所有 x，
\[
 V\le\min\{(b-1)x,d/3\},\qquad
 \beta(2\delta+3)\le \tfrac{5}{12}V .
\]
在 \(x\ge2\epsilon\) 时后式由 (6) 及 \(g\le V\) 得到；小 x 时 \(\beta=\delta=l=0\)，两式直接成立。若一对支付失败，则
\[
 F>(n-q+1)(2q-1+x)=(m-2\delta-2)(2q-1+x).
\]
这与 (8) 矛盾：在 \(q=1\) 时仅需 \((m-2\delta-2)x\ge (17/12)V\)，由 \(V\le mx/2\) 及 (6) 即知；每增 q 一单位右式下界斜率为 \(2(m-2\delta-2)>m\)。

若余下某单牌支付失败，以 j 记它的簇在 n 簇中从小到大的名次，其指标为 \(A=j+q-1\)。故 \(2q\le A<M\) 且
\[
 F>(n-j+1)A=(m-1-2\beta-A)A
 \ge2qM.
\]
末式因凹二次式在 \(2q\) 和 M 处均为 \(2qM\)。然而 (8) 给 \(F\le qm+17d/36<2qM\)，由 (6) 和 \(m\ge128\)。矛盾。所有余簇都已支付，命题得证。