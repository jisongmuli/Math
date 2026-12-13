# coding: utf-8
# 核对 187 阶五行角色分配和顶点门槛，不代替数学证明。
rows = [
    ("1234", "13", "255", "210033"),
    ("1235", "13", "246", "210204"),
    ("1245", "14", "335", "203013"),
    ("1345", "14", "236", "221004"),
    ("2345", "24", "135", "401013"),
]
for crossed, dropped, owners, expected in rows:
    counts = [2, 0, 0, 0, 0, 2]
    live = [x for x in range(1, 6) if str(x) not in dropped]
    for x in range(1, 7):
        counts[x - 1] += str(x) not in crossed
    for x, owner in zip(live, map(int, owners)):
        assert owner in (x, x+1)
        counts[owner-1] += 1
    assert "".join(map(str, counts)) == expected
    assert sum(counts) == 9 and sum(c > 0 for c in counts) == 4
    assert sorted(counts)[-2] >= 2 and max(counts) >= 3
    print(crossed, expected, "PASS")
k = 5_000_000_000_001
print("n0 =", (k-1)**2+1)
