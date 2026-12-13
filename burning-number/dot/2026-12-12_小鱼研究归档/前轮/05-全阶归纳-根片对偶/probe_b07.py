import networkx as nx, itertools as it
E=[(0, 9), (1, 5), (2, 18), (3, 8), (3, 17), (4, 9), (4, 11), (5, 13), (5, 15), (6, 14), (6, 21), (7, 20), (8, 18), (9, 22), (10, 14), (10, 15), (11, 21), (12, 16), (12, 20), (16, 21), (17, 21), (18, 23), (19, 22)]
T=nx.Graph(E)
print(nx.center(T),nx.diameter(T),[(i,T.degree(i)) for i in T if T.degree(i)!=2])
for r in range(24):
    H=set(T)-nx.ego_graph(T,r,4).nodes
    U=nx.Graph(T);U.remove_nodes_from(set(T)-set(it.chain.from_iterable(nx.shortest_path(T,u,v) for u,v in it.combinations(H,2))))
    if len(U)==17:print(r,nx.diameter(U),[(i,U.degree(i)) for i in U if U.degree(i)!=2])
