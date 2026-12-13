# 2026-12-10 历史实验与当时输出

A、B 分别是第一小时开始时和续推时的实验。编号保留命令顺序，跳过环境查询。点击编号查看脚本。下列输出从当时的运行记录恢复，统一了换行。程序搜到的反例针对各自的额外条件。B13 只涵盖直径至多 2k 的第一版证明。

Python 3.10 以上，按脚本导入项准备 NetworkX、NumPy、SciPy。可在本目录用 `python -B B13.py` 单独复算。部分搜索耗时较长，历史记录未固定软件版本。脚本中的 `quit()` 表示提前找到例子。

## [A01](A01.py)　树心首球、从小到大连通覆盖、指定单点叶子

```text
Checked all trees of order 2 Unrefuted: ['center', 'connected_order', 'all_leaves_zero']
Checked all trees of order 3 Unrefuted: ['center', 'connected_order', 'all_leaves_zero']
Checked all trees of order 4 Unrefuted: ['center', 'connected_order', 'all_leaves_zero']
Checked all trees of order 5 Unrefuted: ['center', 'connected_order', 'all_leaves_zero']
Checked all trees of order 6 Unrefuted: ['center', 'connected_order', 'all_leaves_zero']
Checked all trees of order 7 Unrefuted: ['center', 'connected_order', 'all_leaves_zero']
Checked all trees of order 8 Unrefuted: ['center', 'connected_order', 'all_leaves_zero']
First-source at any center fails:
{'n': 9, 'k': 3, 'edges': [(0, 1), (0, 5), (1, 2), (2, 3), (3, 4), (5, 6), (6, 7), (7, 8)], 'center': [0], 'largest_ok': [1, 2, 5, 6]}
Increasing-radius connected order fails:
{'n': 9, 'k': 3, 'edges': [(0, 1), (0, 4), (0, 7), (1, 2), (2, 3), (4, 5), (5, 6), (7, 8)], 'center': None, 'largest_ok': [1, 0, 4]}
Checked all trees of order 9 Unrefuted: ['all_leaves_zero']
Checked all trees of order 10 Unrefuted: ['all_leaves_zero']
Checked all trees of order 11 Unrefuted: ['all_leaves_zero']
Checked all trees of order 12 Unrefuted: ['all_leaves_zero']
Checked all trees of order 13 Unrefuted: ['all_leaves_zero']
Checked all trees of order 14 Unrefuted: ['all_leaves_zero']
Checked all trees of order 15 Unrefuted: ['all_leaves_zero']
Checked all trees of order 16 Unrefuted: ['all_leaves_zero']
Checked all trees of order 17 Unrefuted: ['all_leaves_zero']
```

## [A02](A02.py)　同一分叉点的两臂拼接

```text
No obstruction at order 9 among 47 tested trees.
No obstruction at order 13 among 1301 tested trees.
All possible merges reduce the burning number. 14 4 [(0, 8), (0, 10), (0, 12), (1, 0), (1, 2), (1, 4), (1, 6), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11), (12, 13)] [(1, 3, 4, 3), (1, 3, 6, 3), (1, 5, 2, 3), (1, 5, 6, 3), (1, 7, 2, 3), (1, 7, 4, 3), (0, 9, 10, 3), (0, 9, 12, 3), (0, 11, 8, 3), (0, 11, 12, 3), (0, 13, 8, 3), (0, 13, 10, 3)]
```

## [A03](A03.py)　移臂至任意其他叶子

```text
No obstruction at order 9 among 47 tested trees.
No obstruction at order 13 among 1301 tested trees.
No obstruction at order 14 among 3159 tested trees.
No obstruction at order 15 among 7741 tested trees.
No obstruction at order 16 among 19320 tested trees.
No obstruction at order 17 among 7000 tested trees.
No obstruction at order 21 among 7000 tested trees.
No obstruction at order 22 among 7000 tested trees.
No obstruction at order 23 among 7000 tested trees.
No obstruction at order 24 among 7000 tested trees.
No obstruction at order 25 among 7000 tested trees.
No obstruction at order 33 among 7000 tested trees.
No obstruction at order 34 among 7000 tested trees.
No obstruction at order 35 among 7000 tested trees.
No obstruction at order 36 among 7000 tested trees.
```

## [A04](A04.py)　只向最远端移臂

```text
No obstruction at order 9 among 47 tested trees.
All possible arm grafts reduce the burning number. 13 4 [(0, 7), (1, 0), (1, 2), (1, 5), (1, 6), (2, 3), (2, 4), (7, 8), (7, 11), (7, 12), (8, 9), (8, 10)] [(1, 9, 5, 3), (1, 10, 5, 3), (1, 9, 6, 3), (1, 10, 6, 3), (2, 9, 3, 3), (2, 10, 3, 3), (2, 9, 4, 3), (2, 10, 4, 3), (7, 3, 11, 3), (7, 4, 11, 3), (7, 3, 12, 3), (7, 4, 12, 3), (8, 3, 9, 3), (8, 4, 9, 3), (8, 3, 10, 3), (8, 4, 10, 3)]
```

## [A05](A05.py)　预先指定要移的臂

```text
No obstruction at order 9 among 47 tested trees.
This arm cannot be transferred without reducing the burning number. 13 4 [(0, 8), (1, 0), (1, 2), (1, 6), (1, 7), (2, 3), (2, 4), (2, 5), (8, 9), (8, 11), (9, 10), (11, 12)] (8, 9, 10) [(3, 3), (4, 3), (5, 3), (6, 3), (7, 3), (12, 3)]
```

## [A06](A06.py)　在细分骨架中继续搜索移臂反例

```text
Weighted skeleton pass 18 total 4000
Weighted skeleton pass 19 total 8000
Weighted skeleton pass 20 total 12000
Weighted skeleton pass 21 total 16000
Weighted skeleton pass 22 total 20000
Weighted skeleton pass 23 total 24000
Weighted skeleton pass 24 total 28000
Weighted skeleton pass 25 total 32000
All possible arm grafts reduce the burning number. 28 6 [(0, 1), (0, 8), (0, 13), (1, 16), (1, 17), (2, 16), (2, 21), (2, 23), (3, 12), (4, 15), (5, 20), (6, 22), (7, 27), (8, 9), (9, 10), (10, 11), (11, 12), (13, 14), (14, 15), (17, 18), (18, 19), (19, 20), (21, 22), (23, 24), (24, 25), (25, 26), (26, 27)] [(0, 4, 8, 5), (0, 5, 8, 5), (0, 6, 8, 5), (0, 7, 8, 5), (0, 3, 13, 5), (0, 5, 13, 5), (0, 6, 13, 5), (0, 7, 13, 5), (1, 3, 17, 5), (1, 4, 17, 5), (1, 6, 17, 5), (1, 7, 17, 5), (2, 3, 21, 5), (2, 4, 21, 5), (2, 5, 21, 5), (2, 7, 21, 5), (2, 3, 23, 5), (2, 4, 23, 5), (2, 5, 23, 5), (2, 6, 23, 5)]
```

## [A07](A07.py)　从最深端按半径递减贪心

```text
Complete 2
Complete 3
Complete 4
Complete 5
Complete 6
Complete 7
Complete 8
Complete 9
Complete 10
Complete 11
Complete 12
Complete 13
Complete 14
Complete 15
All roots fail decreasing-radius deepest-first: 16 4 [(0, 9), (0, 14), (1, 0), (1, 2), (1, 7), (2, 3), (3, 4), (4, 5), (5, 6), (7, 8), (9, 10), (10, 11), (11, 12), (12, 13), (14, 15)]
```

## [A08](A08.py)　半径向量的中点

```text
Complete 4
Complete 5
Complete 6
Complete 7
Complete 8
Complete 9
Complete 10
Midpoint counterexample 11 [(0, 6), (1, 0), (1, 2), (2, 3), (2, 5), (3, 4), (6, 7), (7, 8), (7, 10), (8, 9)] (0, 4) (2, 2) (1, 3)
```

## [A09](A09.py)　分数覆盖与整数覆盖

```text
Complete 5
Complete 6
Complete 7
Complete 8
Complete 9
Complete 10
Complete 11
Complete 12
Complete 13
Complete 14
Complete 15
Complete 16
Complete 17
Complete 18
Complete 19
Complete 20
Complete 21
```

## [A10](A10.py)　分组取整模拟

```text
All 60 synthetic rounding stress checks passed; maximum number of rounding stages: 4
```

## [B00](B00.py)　允许重复半径时的前缀均值条件

```text
Complete 4 minimal candidate radius sets 1
Complete 5 minimal candidate radius sets 1
Complete 6 minimal candidate radius sets 3
Counterexample to prefix-average condition: 7 (0, 1, 1) [(0, 3), (0, 5), (1, 0), (1, 2), (3, 4), (5, 6)]
```

## [B01](B01.py)　半径互异时的前缀均值条件

```text
Complete 4 minimal candidate radius sets 1
Complete 6 minimal candidate radius sets 1
Complete 7 minimal candidate radius sets 1
Complete 8 minimal candidate radius sets 2
Complete 9 minimal candidate radius sets 2
Complete 10 minimal candidate radius sets 2
Complete 11 minimal candidate radius sets 2
Complete 12 minimal candidate radius sets 3
Counterexample to prefix-average condition: 13 (0, 2, 3) [(0, 5), (0, 9), (1, 0), (1, 2), (2, 3), (3, 4), (5, 6), (6, 7), (7, 8), (9, 10), (10, 11), (11, 12)]
```

## [B03](B03.py)　三种归约的障碍

```text
Verified 4
Verified 5
Verified 6
Verified 7
Verified 8
Verified 9
Verified 10
Verified 11
Verified 12
Verified 13
Verified 14
Verified 15
Obstruction to the three reductions: 16 3 7 [(0, 7), (0, 13), (1, 0), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (7, 8), (8, 9), (9, 10), (10, 11), (11, 12), (13, 14), (14, 15)]
```

## [B04](B04.py)　三种归约，至少两个分叉点

```text
Verified 4
Verified 5
Verified 6
Verified 7
Verified 8
Verified 9
Verified 10
Verified 11
Verified 12
Verified 13
Verified 14
Verified 15
Obstruction to the three reductions: 16 3 7 [(0, 7), (0, 13), (1, 0), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (7, 8), (8, 9), (9, 10), (10, 11), (10, 12), (13, 14), (14, 15)]
```

## [B05](B05.py)　三种归约，至少三个分叉点

```text
Verified 4
Verified 5
Verified 6
Verified 7
Verified 8
Verified 9
Verified 10
Verified 11
Verified 12
Verified 13
Verified 14
Verified 15
Obstruction to the three reductions: 16 3 7 [(0, 7), (0, 13), (1, 0), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6), (7, 8), (8, 9), (9, 10), (9, 12), (10, 11), (13, 14), (14, 15)]
```

## [B06](B06.py)　加入长链筛选

```text
Verified 4
Verified 5
Verified 6
Verified 7
Verified 8
Verified 9
Verified 10
Verified 11
Verified 12
Verified 13
Verified 14
Verified 15
Obstruction to the three reductions: 16 3 7 [(0, 7), (0, 13), (1, 0), (1, 2), (2, 3), (3, 4), (3, 6), (4, 5), (7, 8), (8, 9), (9, 10), (9, 12), (10, 11), (13, 14), (14, 15)]
```

## [B07](B07.py)　一球或两球后保留连通余树

```text
Complete 9
Complete 10
Complete 11
Complete 12
Complete 13
Complete 14
Complete 15
Complete 16
Complete 17
Complete 18
Complete 19
Complete 20
Complete 21
Complete 22
Complete 23
No 1- or 2-ball connected remainder and no shortcut 24 [(0, 9), (1, 5), (2, 18), (3, 8), (3, 17), (4, 9), (4, 11), (5, 13), (5, 15), (6, 14), (6, 21), (7, 20), (8, 18), (9, 22), (10, 14), (10, 15), (11, 21), (12, 16), (12, 20), (16, 21), (17, 21), (18, 23), (19, 22)]
```

## [B08](B08.py)　追加新叶的挂接位置

```text
No obstruction at order 2 among 1 tested trees.
No obstruction at order 3 among 1 tested trees.
No obstruction at order 4 among 2 tested trees.
No obstruction at order 5 among 3 tested trees.
No obstruction at order 6 among 6 tested trees.
No obstruction at order 7 among 11 tested trees.
No obstruction at order 8 among 23 tested trees.
No obstruction at order 9 among 47 tested trees.
No obstruction at order 10 among 106 tested trees.
No obstruction at order 11 among 235 tested trees.
No obstruction at order 12 among 551 tested trees.
No obstruction at order 13 among 1301 tested trees.
No obstruction at order 14 among 3159 tested trees.
No obstruction at order 15 among 7741 tested trees.
No obstruction at order 16 among 19320 tested trees.
No obstruction at order 17 among 7000 tested trees.
Appending a single vertex internally can be strictly harder than at every leaf 18 [(0, 14), (0, 17), (1, 2), (2, 6), (3, 13), (3, 17), (4, 7), (4, 9), (5, 8), (5, 14), (6, 17), (7, 10), (7, 16), (8, 15), (10, 14), (11, 12), (11, 16)] {0: 4, 1: 4, 2: 4, 3: 4, 4: 4, 5: 5, 6: 4, 7: 4, 8: 4, 9: 4, 10: 4, 11: 4, 12: 4, 13: 4, 14: 4, 15: 4, 16: 4, 17: 4}
```

## [B09](B09.py)　小直径下两球后的剩余顶点数

```text
Complete 3
Small-diameter two-ball obstruction 16 4 3 [(0, 6), (0, 11), (1, 0), (1, 2), (2, 3), (3, 4), (3, 5), (6, 7), (7, 8), (8, 9), (8, 10), (11, 12), (12, 13), (13, 14), (13, 15)]
```

## [B10](B10.py)　树心或其邻点加向下覆盖

```text
Complete 3
Complete 4
Complete 5
Complete 6
Complete 7
Complete 8
Complete 9
```

## [B11](B11.py)　补入直径和末端条件的筛选

```text
Verified 4
Verified 5
Verified 6
Verified 7
Verified 8
Verified 9
Verified 10
Verified 11
Verified 12
Verified 13
Verified 14
Verified 15
Obstruction to the three reductions: 16 3 7 [(0, 7), (0, 13), (1, 0), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (7, 8), (8, 9), (9, 10), (10, 11), (10, 12), (13, 14), (14, 15)]
```

## [B12](B12.py)　补入直径和末端条件，至少三个分叉点

```text
Verified 4
Verified 5
Verified 6
Verified 7
Verified 8
Verified 9
Verified 10
Verified 11
Verified 12
Verified 13
Verified 14
Verified 15
Obstruction to the three reductions: 16 3 7 [(0, 7), (0, 13), (1, 0), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6), (7, 8), (8, 9), (9, 10), (9, 12), (10, 11), (13, 14), (14, 15)]
```

## [B13](B13.py)　直径至多 2k 的构造与距离检查

```text
Constructive covers verified: {'radius': 1405, 'center': 35, 'shift': 63}
```
