#pragma once

#include <vector>

class vec3;

// We'll assume vertices are labeled 0, 1, 2, ... up to (n-1).
// 'adjList[v]' is a list of the neighbors of vertex 'v'.
using Graph = std::vector<std::vector<int>>;


void addEdge(Graph& g, int u, int v);
void makeGraph(Graph& g, vec3* pos, double* R, int n);
bool isConnected(vec3* pos, double* R, int n);
