"""Kruskal and union–find routines preserved from Theotokis Georgatos's MST.py."""
import itertools
import math

class DisjointSet:
    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, u):
        if self.parent[u] != u:
            self.parent[u] = self.find(self.parent[u])
        return self.parent[u]

    def union(self, u, v):
        root_u = self.find(u)
        root_v = self.find(v)

        if root_u != root_v:
            if self.rank[root_u] > self.rank[root_v]:
                self.parent[root_v] = root_u
            elif self.rank[root_u] < self.rank[root_v]:
                self.parent[root_u] = root_v
            else:
                self.parent[root_v] = root_u
                self.rank[root_u] += 1

def euclidean_distance(p1, p2):
    return math.sqrt((p1[0] - p2[0])**2 + (p1[1] - p2[1])**2)

def generate_edges(points):
    edges = []
    for (i, pt1), (j, pt2) in itertools.combinations(enumerate(points), 2):
        weight = euclidean_distance(pt1, pt2)
        edges.append((weight, i, j))
    return edges

def kruskal(points):
    n = len(points)
    edges = generate_edges(points)
    edges.sort()  # Sort by weight
    ds = DisjointSet(n)
    mst_coordinates = []

    for edge in edges:
        weight, u, v = edge
        if ds.find(u) != ds.find(v):
            ds.union(u, v)
            mst_coordinates.append((points[u], points[v]))

    return mst_coordinates

def mean_edge_length(mst):
    total_length = 0.0
    for p1, p2 in mst:
        dist = euclidean_distance(p1, p2)
        total_length += dist
    return total_length / len(mst) if mst else 0.0
