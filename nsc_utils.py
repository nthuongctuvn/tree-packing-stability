"""Shared exact-integer helpers for center-level cut verification."""

import networkx as nx


def h(s, n):
    return s * (n - s)


def greedy_values(n, p):
    values = [0] * (n + 1)
    for s in range(n - 1, -1, -1):
        values[s] = h(s, n) + values[min(s + p, n)]
    return values


def minimum_nsc(n, p):
    q, r = divmod(n - 1, p)
    base = p * q * (q + 1) // 2 + p * p * (q**3 - q) // 6
    return base + r * (q + 1) * (2 + p * q) // 2 - (q + 1 if r == 1 else 0)


def tree_profile(T):
    eccentricities = nx.eccentricity(T)
    radius = min(eccentricities.values())
    centers = [v for v, e in eccentricities.items() if e == radius]
    distance = nx.multi_source_dijkstra_path_length(T, centers)
    layers = [0] * (max(distance.values()) + 1)
    for level in distance.values():
        layers[level] += 1
    cumulative = []
    running = 0
    for count in layers:
        running += count
        cumulative.append(running)
    return centers, layers, cumulative, eccentricities


def expected_extremal_trees(n, p):
    """Construct exactly one representative of each predicted isomorphism class."""
    q, r = divmod(n - 1, p)
    if r != 1:
        T = nx.Graph()
        T.add_node(0)
        next_vertex = 1
        for arm in range(p):
            parent = 0
            for _ in range(q + (arm < r)):
                T.add_edge(parent, next_vertex)
                parent = next_vertex
                next_vertex += 1
        return [T]

    family = []
    for a in range((p + 1) // 2, p):
        T = nx.Graph([(0, 1)])
        next_vertex = 2
        for root, number_of_arms in ((0, a), (1, p - a)):
            for _ in range(number_of_arms):
                parent = root
                for _ in range(q):
                    T.add_edge(parent, next_vertex)
                    parent = next_vertex
                    next_vertex += 1
        family.append(T)
    return family
